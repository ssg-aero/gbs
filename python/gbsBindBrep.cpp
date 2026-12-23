// Python bindings of the native BREP core (gbs-brep), sub-module gbs.brep.
// Design: docs/sources/design/brep_core.md § 8.2; architecture notes
// docs/sources/design/brep_pr10_python.md and step_pr10_python.md (STEP reader); exact files of a
// model: io_brep_json.md.
#include <pybind11/pybind11.h>
#include <cstdint>
#include <limits>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>
#include <pybind11/functional.h>

#include <gbs-brep/brep>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>
#include <gbs-io/brep_json.h>
#include <gbs-brep/equal.h>
#include "gbsBindBrep.h"

#include <algorithm>
#include <filesystem>
#include <ranges>
#include <sstream>
#include <string>

namespace py = pybind11;
using namespace gbs;
using namespace gbs::brep;
using gbs_bind::release_gil;
using gbs_bind::value_or_raise;

namespace
{
    using T = double;

    // gbs.brep.BRepError, for the translator of BuildFailure (a function pointer, without capture)
    py::handle brep_error_type;

    // A BuildFailure raises BRepError with its code and its entities; any other BRepError keeps the
    // class attributes (code None, no shapes).
    void translate_build_failure(std::exception_ptr p)
    {
        try
        {
            if (p)
                std::rethrow_exception(p);
        }
        catch (const BuildFailure &e)
        {
            const auto type = py::reinterpret_borrow<py::object>(brep_error_type);
            py::object err = type(e.what());
            err.attr("code") = py::cast(e.error().code);
            err.attr("shapes") = py::tuple(py::cast(e.error().shapes)); // a tuple, as the class default
            err.attr("reason") = py::cast(e.error().reason);
            err.attr("limit") = e.error().limit;
            PyErr_SetObject(type.ptr(), err.ptr());
        }
    }

    template <typename Id>
    void declare_id(py::module_ &m, const char *name)
    {
        // is_operator: a comparison with another type gives NotImplemented (== is then False), not TypeError
        py::class_<Id>(m, name, "Typed identifier of an entity of a Model (an index, owns nothing)")
            .def(py::init<>())
            .def(py::init([](std::uint32_t i) { return Id{i}; }), py::arg("index"))
            .def_readonly("index", &Id::index)
            .def("valid", &Id::valid)
            .def("__int__", [](const Id &h) { return h.index; })
            .def("__index__", [](const Id &h) { return h.index; })
            .def("__eq__", [](const Id &a, const Id &b) { return a == b; }, py::is_operator())
            .def("__lt__", [](const Id &a, const Id &b) { return a < b; }, py::is_operator())
            .def("__hash__", [](const Id &h) { return std::hash<Id>{}(h); })
            .def("__repr__", [name](const Id &h) {
                return std::string(name) + "(" + (h.valid() ? std::to_string(h.index) : std::string("invalid")) + ")";
            })
            .def(py::pickle([](const Id &h) { return py::make_tuple(h.index); },
                            [](const py::tuple &t) { return Id{t[0].cast<std::uint32_t>()}; }));
    }

    // copy.copy and copy.deepcopy of an entity or a model: the curves and surfaces stay shared, as in C++
    template <typename C, typename... Opts>
    void def_copies(py::class_<C, Opts...> &c)
    {
        c.def("__copy__", [](const C &x) { return C(x); })
            .def("__deepcopy__", [](const C &x, const py::dict &) { return C(x); }, py::arg("memo"));
    }

    // repr of a value through its Python object (lists, points, identifiers, the type of a geometry)
    std::string repr_str(const py::handle &h) { return py::repr(h).cast<std::string>(); }
    template <typename V>
    std::string repr_of(const V &v) { return repr_str(py::cast(v)); }
    template <typename G>
    std::string type_of(const std::shared_ptr<G> &g)
    {
        return g ? py::type::of(py::cast(g)).attr("__name__").template cast<std::string>() : std::string("None");
    }

    // a list member of an entity as a tuple, set by assigning a sequence: assigning an item of a
    // list converted from the vector would change a copy, silently
    template <typename C, typename V, typename... Opts>
    void def_tuple(py::class_<C, Opts...> &c, const char *name, std::vector<V> C::*member)
    {
        c.def_property(
            name,
            [member](const C &x) {
                py::tuple t((x.*member).size());
                for (std::size_t i = 0; i < (x.*member).size(); ++i)
                    t[i] = py::cast((x.*member)[i]);
                return t;
            },
            [member](C &x, std::vector<V> v) { x.*member = std::move(v); },
            "a tuple of copies, set by assigning a whole sequence (an item changed in place, or an attribute of one, is a copy "
            "changed: change a copy of the item, then assign the sequence)");
    }

    template <typename Id>
    void declare_explore(py::module_ &m, const char *name)
    {
        m.def(name, [](const Model<T> &mdl, const ShapeId &s) { return explore<Id>(mdl, s); },
              "Sub-entities of a shape by type, without duplicates", py::arg("model"), py::arg("shape"));
    }
}

void gbs_bind_brep(py::module &parent)
{
    auto m = parent.def_submodule("brep", "Native BREP core: model, builders, sewing, check, solids");

    auto &brep_error = py::register_exception<BRepError>(m, "BRepError", PyExc_RuntimeError);
    brep_error.attr("__doc__") = "Failure of an operation of the BREP kernel: code (a BuildErrc, or None), shapes (the entities involved), "
                                 "reason (a RefusalReason: what a refusal of a fillet or a chamfer comes from, RefusalReason.unspecified for "
                                 "any other failure with a code; None when code is None) and limit (the limit of the size asked when known, "
                                 "else NaN)";
    brep_error.attr("code") = py::none();
    brep_error.attr("shapes") = py::tuple();
    brep_error.attr("reason") = py::none();
    brep_error.attr("limit") = std::numeric_limits<double>::quiet_NaN();
    brep_error_type = brep_error;
    py::register_exception_translator(&translate_build_failure);

    // ---- enums --------------------------------------------------------------
    py::enum_<ShapeType>(m, "ShapeType")
        .value("Vertex", ShapeType::Vertex)
        .value("Edge", ShapeType::Edge)
        .value("Wire", ShapeType::Wire)
        .value("Face", ShapeType::Face)
        .value("Shell", ShapeType::Shell)
        .value("Solid", ShapeType::Solid)
        .value("Compound", ShapeType::Compound);
    py::enum_<Orientation>(m, "Orientation")
        .value("Forward", Orientation::Forward)
        .value("Reversed", Orientation::Reversed);
    m.def("reverse", &gbs::brep::reverse, py::arg("orientation"));

    // ---- identifiers ----------------------------------------------------------
    declare_id<VertexId>(m, "VertexId");
    declare_id<EdgeId>(m, "EdgeId");
    declare_id<WireId>(m, "WireId");
    declare_id<FaceId>(m, "FaceId");
    declare_id<ShellId>(m, "ShellId");
    declare_id<SolidId>(m, "SolidId");
    declare_id<CompoundId>(m, "CompoundId");
    m.def("shape_type", &gbs::brep::shape_type, py::arg("shape"));

    // ---- entities (plain data) -----------------------------------------------
    py::class_<Vertex<T>> vertex(m, "Vertex");
    vertex.def(py::init([](const point<T, 3> &p, T tol) { return Vertex<T>{p, tol}; }), py::arg("pnt"), py::arg("tol") = brep_default_tolerance<T>)
        .def_readwrite("pnt", &Vertex<T>::pnt)
        .def_readwrite("tol", &Vertex<T>::tol)
        .def("__repr__", [](const Vertex<T> &v) { return "Vertex(pnt=" + repr_of(v.pnt) + ", tol=" + repr_of(v.tol) + ")"; });
    py::class_<Edge<T>> edge(m, "Edge");
    edge.def_readwrite("curve", &Edge<T>::curve)
        .def_readwrite("u1", &Edge<T>::u1)
        .def_readwrite("u2", &Edge<T>::u2)
        .def_readwrite("v1", &Edge<T>::v1)
        .def_readwrite("v2", &Edge<T>::v2)
        .def_readwrite("tol", &Edge<T>::tol)
        .def_readwrite("degenerate", &Edge<T>::degenerate)
        .def_readwrite("same_parameter", &Edge<T>::same_parameter)
        .def("__repr__", [](const Edge<T> &e) {
            return "Edge(curve=" + type_of(e.curve) + ", u1=" + repr_of(e.u1) + ", u2=" + repr_of(e.u2) + ", v1=" + repr_of(e.v1) +
                   ", v2=" + repr_of(e.v2) + ", tol=" + repr_of(e.tol) + (e.degenerate ? ", degenerate=True" : "") + ")";
        });
    py::class_<CoEdge<T>> coedge(m, "CoEdge");
    coedge.def_readwrite("edge", &CoEdge<T>::edge)
        .def_readwrite("orient", &CoEdge<T>::orient)
        .def_readwrite("pcurve", &CoEdge<T>::pcurve)
        .def("__repr__", [](const CoEdge<T> &c) {
            return "CoEdge(edge=" + repr_of(c.edge) + ", orient=" + std::string(c.orient == Orientation::Forward ? "Forward" : "Reversed") +
                   ", pcurve=" + type_of(c.pcurve) + ")";
        });
    py::class_<Wire<T>> wire(m, "Wire");
    def_tuple(wire, "coedges", &Wire<T>::coedges);
    wire.def_readwrite("closed", &Wire<T>::closed)
        .def("__repr__", [](const Wire<T> &w) {
            return "Wire(coedges=" + std::to_string(w.coedges.size()) + ", closed=" + (w.closed ? "True" : "False") + ")";
        });
    py::class_<Face<T>> face(m, "Face");
    def_tuple(face, "wires", &Face<T>::wires);
    face.def_readwrite("surface", &Face<T>::surface)
        .def_readwrite("tol", &Face<T>::tol)
        .def_readwrite("natural_bounds", &Face<T>::natural_bounds)
        .def_property_readonly(
            "surface_id", [](const Face<T> &f) { return reinterpret_cast<std::uintptr_t>(f.surface.get()); },
            "Identity of the surface object: equal for faces sharing one surface (pieces of a split face)")
        .def("__repr__", [](const Face<T> &f) {
            return "Face(surface=" + type_of(f.surface) + ", wires=" + repr_of(f.wires) + ", tol=" + repr_of(f.tol) + ")";
        });
    py::class_<FaceUse> face_use(m, "FaceUse");
    face_use.def(py::init([](FaceId f, Orientation o) { return FaceUse{f, o}; }), py::arg("face"),
                 py::arg_v("orient", Orientation::Forward, "Orientation.Forward"))
        .def_readwrite("face", &FaceUse::face)
        .def_readwrite("orient", &FaceUse::orient)
        .def("__repr__", [](const FaceUse &u) {
            return "FaceUse(face=" + repr_of(u.face) + ", orient=" + std::string(u.orient == Orientation::Forward ? "Forward" : "Reversed") + ")";
        });
    py::class_<Shell> shell(m, "Shell");
    def_tuple(shell, "faces", &Shell::faces);
    shell.def_readwrite("closed", &Shell::closed)
        .def("__repr__", [](const Shell &s) {
            return "Shell(faces=" + std::to_string(s.faces.size()) + ", closed=" + (s.closed ? "True" : "False") + ")";
        });
    py::class_<Solid> solid(m, "Solid");
    def_tuple(solid, "voids", &Solid::voids);
    solid.def_readwrite("outer", &Solid::outer)
        .def("__repr__", [](const Solid &s) { return "Solid(outer=" + repr_of(s.outer) + ", voids=" + repr_of(s.voids) + ")"; });
    py::class_<Compound> compound(m, "Compound");
    def_tuple(compound, "shapes", &Compound::shapes);
    compound.def("__repr__", [](const Compound &c) { return "Compound(shapes=" + repr_of(c.shapes) + ")"; });
    def_copies(vertex);
    def_copies(edge);
    def_copies(coedge);
    def_copies(wire);
    def_copies(face);
    def_copies(face_use);
    def_copies(shell);
    def_copies(solid);
    def_copies(compound);

    // ---- model ---------------------------------------------------------------
    py::class_<IdRemap>(m, "IdRemap")
        .def("map", [](const IdRemap &r, const ShapeId &old) { return r.map(old); }, py::arg("old"));

    using M = Model<T>;
    // Getters return copies and set_* write back: a Python reference into the arena
    // would dangle as soon as an entity is added (the tables are std::vector).
    py::class_<M, std::shared_ptr<M>> model(m, "Model", "Arena owning every topological entity of a BREP model");
    def_copies(model);
    model.def(py::init<>())
        .def("vertex", [](const M &x, VertexId i) { return x.vertex(i); }, py::arg("id"), "Copy of the vertex")
        .def("edge", [](const M &x, EdgeId i) { return x.edge(i); }, py::arg("id"), "Copy of the edge")
        .def("wire", [](const M &x, WireId i) { return x.wire(i); }, py::arg("id"), "Copy of the wire")
        .def("face", [](const M &x, FaceId i) { return x.face(i); }, py::arg("id"), "Copy of the face")
        .def("shell", [](const M &x, ShellId i) { return x.shell(i); }, py::arg("id"), "Copy of the shell")
        .def("solid", [](const M &x, SolidId i) { return x.solid(i); }, py::arg("id"), "Copy of the solid")
        .def("compound", [](const M &x, CompoundId i) { return x.compound(i); }, py::arg("id"), "Copy of the compound")
        .def("set_vertex", [](M &x, VertexId i, const Vertex<T> &v) { x.vertex(i) = v; }, py::arg("id"), py::arg("vertex"))
        .def("set_edge", [](M &x, EdgeId i, const Edge<T> &v) {
                if (!v.curve && !v.degenerate)
                    throw BuildFailure({BuildErrc::NullCurve, "set_edge: an edge that is not degenerate needs a curve", {i}});
                x.edge(i) = v; }, py::arg("id"), py::arg("edge"), "Writes the edge back (one that is not degenerate needs a curve)")
        .def("set_wire", [](M &x, WireId i, const Wire<T> &v) { x.wire(i) = v; }, py::arg("id"), py::arg("wire"))
        .def("set_face", [](M &x, FaceId i, const Face<T> &v) {
                if (!v.surface)
                    throw BuildFailure({BuildErrc::NullSurface, "set_face: a face needs a surface", {i}});
                x.face(i) = v; }, py::arg("id"), py::arg("face"), "Writes the face back (it needs a surface)")
        .def("set_shell", [](M &x, ShellId i, const Shell &v) { x.shell(i) = v; }, py::arg("id"), py::arg("shell"))
        .def("set_solid", [](M &x, SolidId i, const Solid &v) { x.solid(i) = v; }, py::arg("id"), py::arg("solid"))
        .def("set_compound", [](M &x, CompoundId i, const Compound &v) { x.compound(i) = v; }, py::arg("id"), py::arg("compound"))
        .def("set_name", [](M &x, const ShapeId &s, std::string n) { x.setName(s, std::move(n)); }, py::arg("shape"), py::arg("name"),
             "Names an entity (an empty name removes it)")
        .def("name", [](const M &x, const ShapeId &s) { return std::string(x.name(s)); }, py::arg("shape"))
        .def("set_external_id", [](M &x, const ShapeId &s, std::optional<std::int64_t> id) { x.setExternalId(s, id); },
             py::arg("shape"), py::arg("id"), "Identifier in an external source, e.g. a STEP #id; None removes it")
        .def("external_id", [](const M &x, const ShapeId &s) { return x.externalId(s); }, py::arg("shape"))
        .def_property("unit_scale", &M::unitScale, &M::setUnitScale, "Length of one model unit in millimetres")
        .def("ids", [](const M &x, ShapeType t) {
            std::vector<ShapeId> r;
            auto add = [&](auto ids) { r.insert(r.end(), ids.begin(), ids.end()); };
            switch (t)
            {
            case ShapeType::Vertex: add(x.template ids<VertexId>()); break;
            case ShapeType::Edge: add(x.template ids<EdgeId>()); break;
            case ShapeType::Wire: add(x.template ids<WireId>()); break;
            case ShapeType::Face: add(x.template ids<FaceId>()); break;
            case ShapeType::Shell: add(x.template ids<ShellId>()); break;
            case ShapeType::Solid: add(x.template ids<SolidId>()); break;
            case ShapeType::Compound: add(x.template ids<CompoundId>()); break;
            }
            return r; }, py::arg("type"), "Identifiers of the live entities of a type")
        .def("alive", [](const M &x, const ShapeId &s) { return x.alive(s); }, py::arg("shape"))
        .def("count", [](const M &x, ShapeType t) { return x.count(t); }, py::arg("type"))
        .def("empty", &M::empty)
        .def("erase", [](M &x, const ShapeId &s) { x.erase(s); }, py::arg("shape"))
        .def("compact", &M::compact)
        .def("append", &M::append, py::arg("other"))
        // pickled as its exact JSON text (read_brep_text): the same entities, ids and bits
        .def(py::pickle([](const M &x) { return py::bytes(value_or_raise(io::write_brep(x))); },
                        [](const py::bytes &b) { return value_or_raise(io::read_brep<T>(std::string{b}, "pickled Model")); }))
        .def("__repr__", [](const M &mdl) {
            std::ostringstream os;
            os << "Model(vertices=" << mdl.count(ShapeType::Vertex) << ", edges=" << mdl.count(ShapeType::Edge)
               << ", wires=" << mdl.count(ShapeType::Wire) << ", faces=" << mdl.count(ShapeType::Face)
               << ", shells=" << mdl.count(ShapeType::Shell) << ", solids=" << mdl.count(ShapeType::Solid)
               << ", compounds=" << mdl.count(ShapeType::Compound) << ")";
            return os.str();
        });

    // ---- explorer and queries ------------------------------------------------
    declare_explore<VertexId>(m, "explore_vertices");
    declare_explore<EdgeId>(m, "explore_edges");
    declare_explore<WireId>(m, "explore_wires");
    declare_explore<FaceId>(m, "explore_faces");
    declare_explore<ShellId>(m, "explore_shells");
    declare_explore<SolidId>(m, "explore_solids");
    declare_explore<CompoundId>(m, "explore_compounds");

    py::class_<TopologyIndex<T>>(m, "TopologyIndex", "Upward adjacency under a root shape; invalidated by any change of the model")
        .def(py::init<const M &, const ShapeId &>(), py::arg("model"), py::arg("root"))
        .def("faces_of", [](const TopologyIndex<T> &x, EdgeId e) { return std::ranges::to<std::vector>(x.faces_of(e)); }, py::arg("edge"))
        .def("edges_of", [](const TopologyIndex<T> &x, VertexId v) { return std::ranges::to<std::vector>(x.edges_of(v)); }, py::arg("vertex"))
        .def("coedges_of", [](const TopologyIndex<T> &x, EdgeId e) {
            std::vector<std::pair<WireId, std::uint32_t>> r;
            for (const auto &c : x.coedges_of(e))
                r.emplace_back(c.wire, c.index);
            return r; }, py::arg("edge"), "(wire, index in wire.coedges) of every co-edge of the edge")
        .def("face_of", &TopologyIndex<T>::face_of, py::arg("wire"))
        .def("shells_of", [](const TopologyIndex<T> &x, FaceId f) { return std::ranges::to<std::vector>(x.shells_of(f)); }, py::arg("face"));

    m.def("is_closed", py::overload_cast<const M &, WireId>(&is_closed<T>), py::arg("model"), py::arg("wire"));
    m.def("is_closed", py::overload_cast<const M &, ShellId>(&is_closed<T>), py::arg("model"), py::arg("shell"));
    m.def("is_chained", &is_chained<T>, py::arg("model"), py::arg("wire"));
    m.def("is_manifold", &is_manifold<T>, py::arg("model"), py::arg("shell"));
    m.def("is_orientable", &is_orientable<T>, py::arg("model"), py::arg("shell"));
    m.def("free_edges", &free_edges<T>, py::arg("model"), py::arg("shell"));
    m.def("bounding_box", [](const M &mdl, const ShapeId &s, std::size_t n) {
        auto b = bounding_box(mdl, s, n);
        return std::make_pair(b.min, b.max); }, py::arg("model"), py::arg("shape"), py::arg("n_samples") = 10,
          "(min, max) corners of the sampled box, tolerances included (it may be a little smaller than the shape)");
    m.def("exact_bounding_box", [](const M &mdl, const ShapeId &s, T tol) {
        auto b = exact_bounding_box(mdl, s, tol);
        return std::make_pair(b.min, b.max); }, py::arg("model"), py::arg("shape"), py::arg("tol") = brep_default_tolerance<T>,
          "(min, max) corners of the exact box: the extrema of the coordinates on the edges and inside the faces (the default deflection of mesh is 1e-3 of its diagonal)");
    py::enum_<VolumeAccuracy>(m, "VolumeAccuracy",
                              "How signed_volume spends its work: Exact cuts its quadratures at every knot (a cost that grows with the "
                              "knots whatever n); Bounded lets n bound the work on smooth faces (the knots are breaks only where they are no "
                              "more than max(2, n / 16) in a range; a face whose relief is finer than a panel, "
                              "or where it would save less than two thirds of the work, keeps them)")
        .value("Exact", VolumeAccuracy::Exact)
        .value("Bounded", VolumeAccuracy::Bounded);
    m.def("signed_volume", &signed_volume<T>, py::arg("model"), py::arg("shell"), py::arg("n") = 64, py::arg("accuracy") = VolumeAccuracy::Exact,
          "Signed volume enclosed by a closed shell, positive when its normals point outwards, integrated about the point of "
          "the box of its vertices nearest to the origin; accuracy: VolumeAccuracy");
    m.def("uv_signed_area", py::overload_cast<const M &, WireId, std::size_t>(&uv_signed_area<T>),
          py::arg("model"), py::arg("wire"), py::arg("n_per_coedge") = 16);

    py::class_<SurfaceClosure>(m, "SurfaceClosure")
        .def_readonly("closed_u", &SurfaceClosure::closed_u)
        .def_readonly("closed_v", &SurfaceClosure::closed_v)
        .def_readonly("degenerate_u1", &SurfaceClosure::degenerate_u1)
        .def_readonly("degenerate_u2", &SurfaceClosure::degenerate_u2)
        .def_readonly("degenerate_v1", &SurfaceClosure::degenerate_v1)
        .def_readonly("degenerate_v2", &SurfaceClosure::degenerate_v2);
    m.def("surface_closure", &surface_closure<T>, py::arg("surface"), py::arg("tol"), py::arg("n_samples") = 9);

    // ---- builders ------------------------------------------------------------
    using Crv3 = std::shared_ptr<Curve<T, 3>>;
    using Crv2 = std::shared_ptr<Curve<T, 2>>;
    using Srf = std::shared_ptr<Surface<T, 3>>;
    const T dtol = brep_default_tolerance<T>;

    m.def("make_vertex", [](M &mdl, const point<T, 3> &p, T tol) { return value_or_raise(make_vertex(mdl, p, tol)); },
          py::arg("model"), py::arg("point"), py::arg("tol") = dtol);
    m.def("make_edge", [](M &mdl, Crv3 c, T tol) { return value_or_raise(make_edge(mdl, std::move(c), tol)); },
          py::arg("model"), py::arg("curve"), py::arg("tol") = dtol, "Edge on the whole range of a bounded curve");
    m.def("make_edge", [](M &mdl, Crv3 c, T u1, T u2, T tol) { return value_or_raise(make_edge(mdl, std::move(c), u1, u2, tol)); },
          py::arg("model"), py::arg("curve"), py::arg("u1"), py::arg("u2"), py::arg("tol") = dtol);
    m.def("make_edge", [](M &mdl, Crv3 c, T u1, T u2, VertexId v1, VertexId v2, T tol) { return value_or_raise(make_edge(mdl, std::move(c), u1, u2, v1, v2, tol)); },
          py::arg("model"), py::arg("curve"), py::arg("u1"), py::arg("u2"), py::arg("v1"), py::arg("v2"), py::arg("tol") = dtol);
    m.def("make_edge", [](M &mdl, const point<T, 3> &p1, const point<T, 3> &p2, T tol) { return value_or_raise(make_edge(mdl, p1, p2, tol)); },
          py::arg("model"), py::arg("p1"), py::arg("p2"), py::arg("tol") = dtol, "Straight edge between two points");
    m.def("make_edge", [](M &mdl, VertexId v1, VertexId v2, T tol) { return value_or_raise(make_edge(mdl, v1, v2, tol)); },
          py::arg("model"), py::arg("v1"), py::arg("v2"), py::arg("tol") = dtol, "Straight edge between two vertices");
    m.def("make_degenerate_edge", [](M &mdl, VertexId v, T u1, T u2) { return value_or_raise(make_degenerate_edge(mdl, v, u1, u2)); },
          py::arg("model"), py::arg("vertex"), py::arg("u1") = 0., py::arg("u2") = 1.);
    m.def("make_wire", [](M &mdl, const std::vector<EdgeId> &e, T tol) { return value_or_raise(make_wire(mdl, e, tol)); },
          py::arg("model"), py::arg("edges"), py::arg("tol") = dtol, "Wire chaining edges given in any order and sense");
    m.def("make_wire_ordered",
          [](M &mdl, const std::vector<std::pair<EdgeId, Orientation>> &ce, T tol) {
              std::vector<OrientedEdge> oe;
              for (const auto &[e, o] : ce)
                  oe.push_back({e, o});
              return value_or_raise(make_wire_ordered(mdl, oe, tol));
          },
          py::arg("model"), py::arg("coedges"), py::arg("tol") = dtol,
          "Wire of (edge, orientation) given in order; an edge may be used twice in opposite senses (seam)");

    m.def("split_edge",
          [](M &mdl, EdgeId e, T u) {
              auto r = value_or_raise(split_edge(mdl, e, u));
              return std::make_tuple(r.first, r.second, r.vertex);
          },
          py::arg("model"), py::arg("edge"), py::arg("u"),
          "Splits an edge at its parameter u: returns (first, second, vertex); every wire using it is updated");

    py::class_<MakeFaceOptions<T>>(m, "MakeFaceOptions")
        .def(py::init([](T tol, T pcurve_tol, std::size_t degree, std::size_t n_min, std::size_t n_max, Orientation sense) {
                 return MakeFaceOptions<T>{tol, pcurve_tol, degree, n_min, n_max, sense}; }),
             py::arg("tol") = dtol, py::arg("pcurve_tol") = brep_pcurve_approx_tol<T>, py::arg("pcurve_degree") = 3,
             py::arg("n_samples_min") = 9, py::arg("n_samples_max") = 1025, py::arg_v("sense", Orientation::Forward, "Orientation.Forward"))
        .def_readwrite("tol", &MakeFaceOptions<T>::tol)
        .def_readwrite("pcurve_tol", &MakeFaceOptions<T>::pcurve_tol)
        .def_readwrite("pcurve_degree", &MakeFaceOptions<T>::pcurve_degree)
        .def_readwrite("n_samples_min", &MakeFaceOptions<T>::n_samples_min)
        .def_readwrite("n_samples_max", &MakeFaceOptions<T>::n_samples_max)
        .def_readwrite("sense", &MakeFaceOptions<T>::sense, "sense in which the wires are given (places a seam between two poles)");

    m.def("make_face", [](M &mdl, Srf s, T tol) { return value_or_raise(make_face(mdl, std::move(s), tol)); },
          py::arg("model"), py::arg("surface"), py::arg("tol") = dtol, "Face on the whole parametric rectangle of the surface");
    m.def("make_face", [](M &mdl, Srf s, WireId outer, const std::vector<WireId> &holes, const MakeFaceOptions<T> &o) {
              return value_or_raise(make_face(mdl, std::move(s), outer, holes, o)); },
          py::arg("model"), py::arg("surface"), py::arg("outer"), py::arg("holes") = std::vector<WireId>{},
          py::arg_v("options", MakeFaceOptions<T>{}, "MakeFaceOptions()"), "Face bounded by free wires of 3D edges lying on the surface. A Plane, and a CylindricalSurface or ConicalSurface in v (not past "
          "the apex), are unbounded: where the wires leave their box, the face is built on a copy with a box enclosing them (the surface "
          "given is shared when its box already does). Any other surface, and the angle of a primitive, is bounded by its box: an edge "
          "beyond it raises EdgeOffSurface, 'edge beyond the bounds of the surface'");
    m.def("make_face_use", [](M &mdl, Srf s, WireId outer, const std::vector<WireId> &holes, const MakeFaceOptions<T> &o) {
              return value_or_raise(make_face_use(mdl, std::move(s), outer, holes, o)); },
          py::arg("model"), py::arg("surface"), py::arg("outer"), py::arg("holes") = std::vector<WireId>{},
          py::arg_v("options", MakeFaceOptions<T>{}, "MakeFaceOptions()"),
          "Face bounded by wires given in the sense of the face, as the FaceUse keeping those senses");
    m.def("make_face_from_pcurves", [](M &mdl, Srf s, const std::vector<Crv2> &outer, const std::vector<std::vector<Crv2>> &holes, const MakeFaceOptions<T> &o) {
              return value_or_raise(make_face(mdl, std::move(s), outer, holes, o)); },
          py::arg("model"), py::arg("surface"), py::arg("outer"), py::arg("holes") = std::vector<std::vector<Crv2>>{},
          py::arg_v("options", MakeFaceOptions<T>{}, "MakeFaceOptions()"), "Face bounded by loops of 2D curves in the surface's parametric space");

    py::class_<SewReport>(m, "SewReport")
        .def_readonly("shells", &SewReport::shells)
        .def_readonly("merged", &SewReport::merged)
        .def_readonly("free_edges", &SewReport::free_edges)
        .def_readonly("rejected", &SewReport::rejected)
        .def_readonly("ambiguous", &SewReport::ambiguous)
        .def_readonly("orientable", &SewReport::orientable);
    m.def("sew", [](M &mdl, const std::vector<FaceId> &faces, T tol, std::size_t n_samples) {
              return value_or_raise(sew(mdl, faces, SewOptions<T>{tol, n_samples})); },
          py::arg("model"), py::arg("faces"), py::arg("tol") = dtol, py::arg("n_samples") = 10,
          "Sews faces into consistently oriented shells (no edge cutting)", release_gil());
    py::class_<SewnShell>(m, "SewnShell", "A shell sewn of surfaces: its faces, one per surface in their order, and the sewing")
        .def_readonly("shell", &SewnShell::shell)
        .def_readonly("faces", &SewnShell::faces)
        .def_readonly("report", &SewnShell::report);
    m.def("sewn_shell", [](M &mdl, const std::vector<Srf> &surfaces, T tol, std::size_t n_samples) {
              return value_or_raise(sewn_shell(mdl, surfaces, SewOptions<T>{tol, n_samples})); },
          py::arg("model"), py::arg("surfaces"), py::arg("tol") = dtol, py::arg("n_samples") = 10,
          "The surfaces as natural faces sewn into one orientable shell (the pieces of a skinned blade); "
          "on failure (BRepError) the model is unchanged", release_gil());
    m.def("make_solid", [](M &mdl, ShellId outer, const std::vector<ShellId> &voids) { return value_or_raise(make_solid(mdl, outer, voids)); },
          py::arg("model"), py::arg("outer"), py::arg("voids") = std::vector<ShellId>{},
          "Solid from closed shells, outer turned outwards and cavities inwards");
    m.def("make_compound", [](M &mdl, const std::vector<ShapeId> &shapes) { return value_or_raise(make_compound(mdl, shapes)); },
          py::arg("model"), py::arg("shapes"));

    py::enum_<BuildErrc> errc(m, "BuildErrc", "Reason of a failure: BRepError.code");
    for (int i = 0; i <= static_cast<int>(BuildErrc::Cancelled); ++i)
    {
        std::string n = to_string(static_cast<BuildErrc>(i));
        std::ranges::replace(n, ' ', '_');
        std::ranges::replace(n, '-', '_');
        errc.value(n.c_str(), static_cast<BuildErrc>(i));
    }

    py::enum_<RefusalReason> reason(m, "RefusalReason", "What a refusal of a fillet or a chamfer comes from: BRepError.reason");
    for (int i = 0; i <= static_cast<int>(RefusalReason::Geometry); ++i)
    {
        std::string n = to_string(static_cast<RefusalReason>(i));
        std::ranges::replace(n, ' ', '_');
        reason.value(n.c_str(), static_cast<RefusalReason>(i));
    }

    // ---- check ---------------------------------------------------------------
    py::enum_<Issue> issue(m, "Issue");
    for (int i = 0; i <= static_cast<int>(Issue::VoidOutsideOuter); ++i)
    {
        std::string n = to_string(static_cast<Issue>(i));
        std::ranges::replace(n, ' ', '_');
        std::ranges::replace(n, '-', '_');
        issue.value(n.c_str(), static_cast<Issue>(i));
    }
    py::class_<CheckEntry>(m, "CheckEntry")
        .def_readonly("shape", &CheckEntry::shape)
        .def_readonly("issue", &CheckEntry::issue)
        .def_readonly("detail", &CheckEntry::detail)
        .def("__repr__", [](const CheckEntry &e) { return std::string(to_string(e.issue)) + " on " + repr_of(e.shape) + (e.detail.empty() ? "" : " (" + e.detail + ")"); });
    py::class_<CheckReport>(m, "CheckReport")
        .def_readonly("entries", &CheckReport::entries)
        .def("ok", &CheckReport::ok)
        .def("count", &CheckReport::count, py::arg("issue"))
        .def("has", &CheckReport::has, py::arg("issue"), py::arg("shape"))
        .def("__bool__", &CheckReport::ok);
    m.def("check", [](const M &mdl, const ShapeId &s, bool geometry, std::size_t n_samples) {
              return check(mdl, s, CheckOptions{.n_samples = n_samples, .geometry = geometry}); },
          py::arg("model"), py::arg("shape"), py::arg("geometry") = true, py::arg("n_samples") = 9,
          "Every violated invariant of the shape; never modifies the model", release_gil());

    // ---- placed copies --------------------------------------------------------
    using P = Placement<T>;
    py::class_<P>(m, "Placement", "Rigid placement p -> R p + t")
        .def(py::init<>(), "Identity")
        .def_static("frame", &P::frame, py::arg("origin"), py::arg("x"), py::arg("y"), py::arg("z"),
                    "Placement of the frame (origin, x, y, z): local coordinates -> global ones")
        .def_readwrite("r", &P::r, "Rows of the rotation")
        .def_readwrite("t", &P::t, "Translation")
        .def("apply", &P::apply, py::arg("point"))
        .def("inverse", &P::inverse)
        .def("is_identity", &P::is_identity, py::arg("eps") = 1e-14)
        .def("__mul__", [](const P &a, const P &b) { return a * b; }, "a * b applies b first");
    py::class_<InstanceOf<T>>(m, "InstanceOf", "Provenance of an instance of a part: part key and placement")
        .def(py::init([](std::uint64_t part, const P &place) { return InstanceOf<T>{part, place}; }), py::arg("part"), py::arg_v("place", P{}, "Placement()"))
        .def_readwrite("part", &InstanceOf<T>::part)
        .def_readwrite("place", &InstanceOf<T>::place);
    m.def("new_part", [](M &mdl) { return mdl.newPart(); }, py::arg("model"), "A new part key, unique in the model");
    m.def("set_instance", [](M &mdl, const ShapeId &s, std::optional<InstanceOf<T>> i) { mdl.setInstance(s, i); },
          py::arg("model"), py::arg("shape"), py::arg("instance"), "Records (or removes with None) the part a shape is an instance of");
    m.def("instance", [](const M &mdl, const ShapeId &s) { return mdl.instance(s); }, py::arg("model"), py::arg("shape"),
          "InstanceOf of the shape, or None");
    m.def("copy_shape", &copy_shape<T>, py::arg("model"), py::arg("shape"), py::arg("placement"),
          "Copy of a shape and its sub-shapes moved by a rigid placement (shared topology and pcurves kept)");

    // ---- STEP reader ----------------------------------------------------------
    using step::StepIssue;
    using step::StepReadReport;
    py::class_<StepIssue>(m, "StepIssue", "An entity of the STEP file that was not read")
        .def_readonly("id", &StepIssue::id, "#id of the entity")
        .def_readonly("type", &StepIssue::type)
        .def_readonly("message", &StepIssue::message)
        .def("__repr__", [](const StepIssue &i) { return "#" + std::to_string(i.id) + " " + i.type + ": " + i.message; });
    py::class_<step::StepIssueDetail>(m, "StepIssueDetail",
                                      "The rest of what the reading says of an entity it did not read: report.failed_details and "
                                      "report.unsupported_details, one per StepIssue of report.failed and report.unsupported, in the same order")
        .def_readonly("kept", &step::StepIssueDetail::kept,
                      "what the model holds of the entity: the shell returned instead of a solid (in root); with keep_refused, also the free "
                      "wires, edges, vertices and void shells kept in report.refused")
        .def_readonly("code", &step::StepIssueDetail::code, "cause, a BuildErrc")
        .def_readonly("deviation", &step::StepIssueDetail::deviation,
                      "distance that caused the refusal, NaN if not measured: a vertex to its curve; with keep_refused, the edges of a face to "
                      "its surface where they have parameters on it")
        .def_readonly("surfaces", &step::StepIssueDetail::surfaces,
                      "with keep_refused, the surface of a face refused, if it can be read and its edges give it a box, bounded by that box "
                      "(an offset may fold there): one for each place of the face");
    py::class_<StepReadReport>(m, "StepReadReport", "Report of a STEP reading")
        .def_readonly("schemas", &StepReadReport::schemas)
        .def_readonly("length_unit", &StepReadReport::length_unit)
        .def_readonly("angle_unit", &StepReadReport::angle_unit)
        .def_readonly("length_factor", &StepReadReport::length_factor, "factor applied to the lengths of the file")
        .def_readonly("file_tolerance", &StepReadReport::file_tolerance, "uncertainty of the file, in model units")
        .def_readonly("solids", &StepReadReport::solids)
        .def_readonly("shells", &StepReadReport::shells)
        .def_readonly("faces", &StepReadReport::faces)
        .def_readonly("edges", &StepReadReport::edges)
        .def_readonly("vertices", &StepReadReport::vertices)
        .def_readonly("unsupported", &StepReadReport::unsupported)
        .def_readonly("failed", &StepReadReport::failed)
        .def_readonly("max_tolerance", &StepReadReport::max_tolerance)
        .def_readonly("raised_tolerances", &StepReadReport::raised_tolerances)
        .def_readonly("sense_mismatches", &StepReadReport::sense_mismatches)
        .def_readonly("check", &StepReadReport::check)
        .def_readonly("unsupported_details", &StepReadReport::unsupported_details, "one StepIssueDetail per entry of unsupported, in its order")
        .def_readonly("failed_details", &StepReadReport::failed_details, "one StepIssueDetail per entry of failed, in its order")
        .def_readonly("refused", &StepReadReport::refused,
                      "with keep_refused, the compound of what was kept of the entities refused, or None. Not in root, not covered by check. "
                      "Its wires use the edges and vertices of root where the file shares them: to drop it, erase the compound and its wires "
                      "(and the void shells it holds with their faces), never their edges and vertices")
        .def("__repr__", [](const StepReadReport &r) {
            std::ostringstream os;
            os << "StepReadReport(solids=" << r.solids << ", shells=" << r.shells << ", faces=" << r.faces << ", edges=" << r.edges
               << ", unit='" << r.length_unit << "', unsupported=" << r.unsupported.size() << ", failed=" << r.failed.size()
               << ", valid=" << (r.check.ok() ? "True" : "False") << ")";
            return os.str();
        });

    auto options = [](std::optional<T> target_unit_mm, bool strict, T max_tolerance, const MakeFaceOptions<T> &face, bool keep_refused) {
        return step::StepReadOptions{.target_unit_mm = target_unit_mm, .strict = strict, .face = face, .max_tolerance = max_tolerance, .keep_refused = keep_refused};
    };
    m.def("read_step",
          [options](M &mdl, const std::filesystem::path &path, std::optional<T> target_unit_mm, bool strict, T max_tolerance, const MakeFaceOptions<T> &face,
                    bool keep_refused) {
              auto r = value_or_raise(step::read_step_file(mdl, path, options(target_unit_mm, strict, max_tolerance, face, keep_refused)));
              return std::make_pair(r.root, std::move(r.report));
          },
          py::arg("model"), py::arg("path"), py::arg("target_unit_mm") = std::nullopt, py::arg("strict") = false,
          py::arg("max_tolerance") = 1e-2, py::arg_v("face_options", MakeFaceOptions<T>{}, "MakeFaceOptions()"), py::arg("keep_refused") = false,
          "Reads the BREP shapes of a STEP file into the model; returns (root, report). Lengths are converted "
          "to the model unit (target_unit_mm sets it on an empty model). Raises BRepError if the file cannot be "
          "read, or in strict mode on the first face or entity that cannot be read (the model is then unchanged). "
          "With keep_refused, the geometry of the faces and edges refused is kept beside root, which is the same without it: "
          "report.refused is their compound (None if there is none), and report.failed_details tells them apart.", release_gil());
    m.def("read_step_text",
          [options](M &mdl, const std::string &text, std::optional<T> target_unit_mm, bool strict, T max_tolerance, const MakeFaceOptions<T> &face,
                    bool keep_refused) {
              auto r = value_or_raise(step::read_step(mdl, text, options(target_unit_mm, strict, max_tolerance, face, keep_refused)));
              return std::make_pair(r.root, std::move(r.report));
          },
          py::arg("model"), py::arg("text"), py::arg("target_unit_mm") = std::nullopt, py::arg("strict") = false,
          py::arg("max_tolerance") = 1e-2, py::arg_v("face_options", MakeFaceOptions<T>{}, "MakeFaceOptions()"), py::arg("keep_refused") = false,
          "Same as read_step, from the content of a STEP file.", release_gil());

    // ---- STEP writer ----------------------------------------------------------
    using KnotCleanupStats = gbs::nurbs_export::KnotCleanupStats<T>;
    py::class_<KnotCleanupStats>(m, "KnotCleanupStats", "What the knot cleanup of an export (knot_tol) did")
        .def_readonly("cleaned_curves", &KnotCleanupStats::cleaned_curves, "3D curves")
        .def_readonly("cleaned_pcurves", &KnotCleanupStats::cleaned_pcurves, "pcurves, measured on their surface")
        .def_readonly("cleaned_surfaces", &KnotCleanupStats::cleaned_surfaces)
        .def_readonly("removed_spans", &KnotCleanupStats::removed_spans, "short spans removed")
        .def_readonly("kept_spans", &KnotCleanupStats::kept_spans, "short spans kept: their removal deviated beyond knot_tol")
        .def_readonly("max_deviation", &KnotCleanupStats::max_deviation, "largest deviation of a cleaned curve or surface")
        .def("__repr__", [](const KnotCleanupStats &r) {
            std::ostringstream os;
            os << "KnotCleanupStats(cleaned_curves=" << r.cleaned_curves << ", cleaned_pcurves=" << r.cleaned_pcurves << ", cleaned_surfaces=" << r.cleaned_surfaces
               << ", removed_spans=" << r.removed_spans
               << ", kept_spans=" << r.kept_spans << ", max_deviation=" << r.max_deviation << ")";
            return os.str();
        });

    using step::StepWriteReport;
    py::class_<StepWriteReport>(m, "StepWriteReport", "Report of a STEP writing")
        .def_readonly("entities", &StepWriteReport::entities)
        .def_readonly("parts", &StepWriteReport::parts)
        .def_readonly("assemblies", &StepWriteReport::assemblies)
        .def_readonly("occurrences", &StepWriteReport::occurrences)
        .def_readonly("solids", &StepWriteReport::solids)
        .def_readonly("shells", &StepWriteReport::shells)
        .def_readonly("faces", &StepWriteReport::faces)
        .def_readonly("edges", &StepWriteReport::edges)
        .def_readonly("vertices", &StepWriteReport::vertices)
        .def_readonly("approximated_curves", &StepWriteReport::approximated_curves)
        .def_readonly("approximated_surfaces", &StepWriteReport::approximated_surfaces)
        .def_readonly("over_tolerance", &StepWriteReport::over_tolerance)
        .def_readonly("max_deviation", &StepWriteReport::max_deviation)
        .def_readonly("uncertainty", &StepWriteReport::uncertainty)
        .def_readonly("knot_cleanup", &StepWriteReport::knot_cleanup)
        .def_readonly("skipped", &StepWriteReport::skipped)
        .def("__repr__", [](const StepWriteReport &r) {
            std::ostringstream os;
            os << "StepWriteReport(parts=" << r.parts << ", assemblies=" << r.assemblies << ", solids=" << r.solids << ", faces=" << r.faces
               << ", approximated=" << r.approximated_curves + r.approximated_surfaces << ", skipped=" << r.skipped.size() << ")";
            return os.str();
        });

    auto write_options = [](const std::string &schema, T approx_tol, bool pcurves, bool flatten, std::optional<T> uncertainty,
                            const std::string &product_name, const std::string &author, const std::string &organization, std::optional<T> knot_tol) {
        return step::StepWriteOptions{.schema = schema, .approx_tol = approx_tol, .pcurves = pcurves, .flatten = flatten,
                                      .uncertainty = uncertainty, .knot_tol = knot_tol, .product_name = product_name, .author = author, .organization = organization};
    };
    // a shape or an iterable of shapes
    auto as_list = [](const py::object &shapes) {
        std::vector<ShapeId> v;
        try
        {
            v.push_back(shapes.cast<ShapeId>());
        }
        catch (const py::cast_error &)
        {
            if (!py::isinstance<py::iterable>(shapes))
                throw py::type_error("shapes: a shape identifier or an iterable of them, not " + repr_str(py::type::handle_of(shapes)));
            for (const auto &x : shapes)
            {
                try
                {
                    v.push_back(x.cast<ShapeId>());
                }
                catch (const py::cast_error &)
                {
                    throw py::type_error("shapes: " + repr_str(x) + " is not a shape identifier");
                }
            }
        }
        return v;
    };
    m.def("write_step",
          [write_options, as_list](const M &mdl, const py::object &shapes, const std::filesystem::path &path, const std::string &schema, T approx_tol,
                                   bool pcurves, bool flatten, std::optional<T> uncertainty, const std::string &product_name, const std::string &author,
                                   const std::string &organization, std::optional<T> knot_tol) {
              const auto v = as_list(shapes);
              py::gil_scoped_release release;
              return value_or_raise(step::write_step_file(mdl, std::span<const ShapeId>{v}, path,
                                                          write_options(schema, approx_tol, pcurves, flatten, uncertainty, product_name, author, organization, knot_tol)));
          },
          py::arg("model"), py::arg("shapes"), py::arg("path"), py::arg("schema") = "AP214", py::arg("approx_tol") = 1e-5, py::arg("pcurves") = true,
          py::arg("flatten") = false, py::arg("uncertainty") = std::nullopt, py::arg("product_name") = "", py::arg("author") = "",
          py::arg("organization") = "", py::arg("knot_tol") = std::nullopt,
          "Writes a shape or an iterable of shapes to a STEP file (solids, shells, faces as parts; compounds as assemblies sharing their parts); "
          "returns the report. knot_tol: length below which the knot spans of the B-splines written (3D curves, surfaces, pcurves measured on "
          "their surface) are removed, each staying within it of the original (for readers that merge close knots); None: half the uncertainty "
          "given, brep_default_tolerance without one; at most half the uncertainty given; 0: written as they are. Raises BRepError on a dead "
          "shape, an unknown schema or a file that cannot be written.");
    m.def("write_step_text",
          [write_options, as_list](const M &mdl, const py::object &shapes, const std::string &schema, T approx_tol, bool pcurves, bool flatten,
                                   std::optional<T> uncertainty, const std::string &product_name, const std::string &author, const std::string &organization,
                                   std::optional<T> knot_tol) {
              const auto v = as_list(shapes);
              py::gil_scoped_release release;
              auto r = value_or_raise(step::write_step(mdl, std::span<const ShapeId>{v},
                                                       write_options(schema, approx_tol, pcurves, flatten, uncertainty, product_name, author, organization, knot_tol)));
              return std::make_pair(std::move(r.first), std::move(r.second));
          },
          py::arg("model"), py::arg("shapes"), py::arg("schema") = "AP214", py::arg("approx_tol") = 1e-5, py::arg("pcurves") = true,
          py::arg("flatten") = false, py::arg("uncertainty") = std::nullopt, py::arg("product_name") = "", py::arg("author") = "",
          py::arg("organization") = "", py::arg("knot_tol") = std::nullopt, "Same as write_step, returning (text, report).");
    // ---- exact files of a model (gbs-io/brep_json.h), exact equality (gbs-brep/equal.h) ----
    m.def(
        "write_brep",
        [](const M &mdl, const std::filesystem::path &path, bool pretty) { value_or_raise(io::write_brep_file(mdl, path, {.pretty = pretty})); },
        py::arg("model"), py::arg("path"), py::arg("pretty") = false,
        "Writes the whole model to a JSON file that read_brep reads back exactly (brep.equal to it): the same entities at "
        "the same ids, the dead ones too, the same sharing of geometry, every number bit for bit. Whole or not at all. "
        "pretty: indented. Raises BRepError, naming the entity, for what the format cannot hold exactly (UnsupportedEntity: "
        "a geometry of another class, a number not finite, a name not UTF-8, what the format bounds: geometry nested deeper "
        "than 256 levels, a B-spline of degree above 24; InvalidId: an id beyond its table), "
        "InvalidFile if the file cannot be written",
        release_gil());
    m.def(
        "write_brep_text", [](const M &mdl, bool pretty) { return value_or_raise(io::write_brep(mdl, {.pretty = pretty})); }, py::arg("model"),
        py::arg("pretty") = false, "Same as write_brep, returning the JSON text", release_gil());
    m.def(
        "write_brep_compact_text",
        [](const M &mdl, bool pretty) {
            auto r = value_or_raise(io::write_brep_compact(mdl, {.pretty = pretty}));
            return std::make_pair(std::move(r.first), std::move(r.second));
        },
        py::arg("model"), py::arg("pretty") = false,
        "The JSON text of the model as compact() makes it, and that IdRemap (the model is not modified): (text, remap)", release_gil());
    m.def(
        "read_brep", [](const std::filesystem::path &path) { return value_or_raise(io::read_brep_file<T>(path)); }, py::arg("path"),
        "The model of a file written by write_brep, exactly as it was written. Raises BRepError: UnsupportedVersion for a "
        "file of a newer version of the format, InvalidFile for one cut short, corrupt, or that cannot be read; the "
        "message says where",
        release_gil());
    m.def(
        "read_brep_text", [](const std::string &text) { return value_or_raise(io::read_brep<T>(text)); }, py::arg("text"),
        "Same as read_brep, from the JSON text", release_gil());
    m.def("equal", &brep::equal<T>, py::arg("a"), py::arg("b"),
          "Whether two models are equal: the same tables and ids, fields, attributes, geometry bit for bit and sharing", release_gil());
    m.def("first_difference", &brep::first_difference<T>, py::arg("a"), py::arg("b"),
          "The first difference between two models (as 'edge 12: B-spline poles differ'), None if they are equal", release_gil());
}
