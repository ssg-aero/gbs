// Python bindings of the IGES reader (gbs-io/iges/reader.h): read_iges, read_iges_text and their results.
// Design: docs/sources/design/iges_reader.md.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <gbs-io/iges/reader.h>

#include <filesystem>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>

namespace py = pybind11;
using namespace gbs;
using namespace gbs::iges;

namespace
{
    /// A reading that failed: raised in Python as gbs.IgesReadError (a RuntimeError).
    struct IgesReadFailure : std::runtime_error
    {
        using std::runtime_error::runtime_error;
    };

    IgesReadResult value_or_raise(std::expected<IgesReadResult, IgesError> r)
    {
        if (!r)
            throw IgesReadFailure(to_string(r.error()));
        return std::move(*r);
    }

    IgesReadOptions options(std::optional<double> target_unit_mm, bool strict, bool include_blanked, bool include_dependent)
    {
        return {.target_unit_mm = target_unit_mm, .strict = strict, .include_blanked = include_blanked, .include_dependent = include_dependent};
    }

    std::string source_repr(const IgesSource &s)
    {
        std::string r = "DE " + std::to_string(s.de) + " type " + std::to_string(s.type);
        if (s.form)
            r += " form " + std::to_string(s.form);
        if (!s.label.empty())
            r += " '" + s.label + "'";
        if (!s.name.empty() && s.name != s.label)
            r += " name '" + s.name + "'";
        return r;
    }
}

void gbs_bind_iges(py::module &m)
{
    py::register_exception<IgesReadFailure>(m, "IgesReadError", PyExc_RuntimeError);

    py::class_<GlobalSection>(m, "IgesGlobal", "Global section of an IGES file")
        .def_readonly("product_id_sender", &GlobalSection::product_id_sender)
        .def_readonly("file_name", &GlobalSection::file_name)
        .def_readonly("native_system", &GlobalSection::native_system)
        .def_readonly("preprocessor_version", &GlobalSection::preprocessor_version)
        .def_readonly("product_id_receiver", &GlobalSection::product_id_receiver)
        .def_readonly("model_scale", &GlobalSection::model_scale, "model space scale (reported, not applied)")
        .def_readonly("units_flag", &GlobalSection::units_flag)
        .def_readonly("units_name", &GlobalSection::units_name)
        .def_readonly("date_generated", &GlobalSection::date_generated)
        .def_readonly("resolution", &GlobalSection::resolution, "minimum resolution, in the unit of the file")
        .def_readonly("max_coordinate", &GlobalSection::max_coordinate)
        .def_readonly("author", &GlobalSection::author)
        .def_readonly("organization", &GlobalSection::organization)
        .def_readonly("iges_version", &GlobalSection::iges_version)
        .def_readonly("drafting_standard", &GlobalSection::drafting_standard)
        .def_readonly("date_modified", &GlobalSection::date_modified)
        .def_readonly("application_protocol", &GlobalSection::application_protocol)
        .def("__repr__", [](const GlobalSection &g) {
            return "IgesGlobal(file_name='" + g.file_name + "', native_system='" + g.native_system + "', units='" + g.units_name + "')";
        });

    py::class_<IgesSource>(m, "IgesSource", "The entity of the IGES file a result comes from")
        .def_readonly("de", &IgesSource::de, "DE pointer (sequence number of the first directory entry line)")
        .def_readonly("type", &IgesSource::type)
        .def_readonly("form", &IgesSource::form)
        .def_readonly("label", &IgesSource::label)
        .def_readonly("subscript", &IgesSource::subscript)
        .def_readonly("name", &IgesSource::name, "Name property (406 form 15), empty if none")
        .def("__repr__", [](const IgesSource &s) { return "IgesSource(" + source_repr(s) + ")"; });

    py::class_<IgesIssue>(m, "IgesIssue", "An entity of the IGES file not read, or read with a reservation")
        .def_readonly("de", &IgesIssue::de)
        .def_readonly("type", &IgesIssue::type)
        .def_readonly("form", &IgesIssue::form)
        .def_readonly("message", &IgesIssue::message)
        .def("__repr__", [](const IgesIssue &i) { return "DE " + std::to_string(i.de) + " type " + std::to_string(i.type) + ": " + i.message; });

    py::class_<IgesCurve>(m, "IgesCurve")
        .def_readonly("source", &IgesCurve::source)
        .def_readonly("curve", &IgesCurve::curve)
        .def("__repr__", [](const IgesCurve &c) { return "IgesCurve(" + source_repr(c.source) + ")"; });
    py::class_<IgesSurface>(m, "IgesSurface")
        .def_readonly("source", &IgesSurface::source)
        .def_readonly("surface", &IgesSurface::surface)
        .def("__repr__", [](const IgesSurface &s) { return "IgesSurface(" + source_repr(s.source) + ")"; });
    py::class_<IgesPoint>(m, "IgesPoint")
        .def_readonly("source", &IgesPoint::source)
        .def_readonly("point", &IgesPoint::p)
        .def("__repr__", [](const IgesPoint &p) { return "IgesPoint(" + source_repr(p.source) + ")"; });
    py::class_<IgesBoundary>(m, "IgesBoundary", "A boundary (142) of a trimmed surface")
        .def_readonly("de", &IgesBoundary::de)
        .def_readonly("model_space", &IgesBoundary::model_space, "3D curves, one per segment, in order")
        .def_readonly("parameter_space", &IgesBoundary::parameter_space, "2D curves (u, v) on the surface, one per segment; empty if absent")
        .def_readonly("preference", &IgesBoundary::preference, "0 unspecified, 1 parameter space, 2 model space, 3 both")
        .def("__repr__", [](const IgesBoundary &b) {
            return "IgesBoundary(de=" + std::to_string(b.de) + ", model_space=" + std::to_string(b.model_space.size()) +
                   ", parameter_space=" + std::to_string(b.parameter_space.size()) + ")";
        });
    py::class_<IgesTrimmedSurface>(m, "IgesTrimmedSurface", "A trimmed surface (144): its surface and its boundaries")
        .def_readonly("source", &IgesTrimmedSurface::source)
        .def_readonly("surface", &IgesTrimmedSurface::surface)
        .def_readonly("outer", &IgesTrimmedSurface::outer, "None: the natural bounds of the surface")
        .def_readonly("holes", &IgesTrimmedSurface::holes)
        .def_readonly("parameter_space_exact", &IgesTrimmedSurface::parameter_space_exact,
                      "whether the parameters of surface are those of the IGES surface (false for a surface of revolution, "
                      "or a surface built on an arc: the parameter space curves are then approximate)")
        .def("__repr__", [](const IgesTrimmedSurface &t) {
            return "IgesTrimmedSurface(" + source_repr(t.source) + ", holes=" + std::to_string(t.holes.size()) + ")";
        });

    py::class_<IgesReadReport>(m, "IgesReadReport", "Report of an IGES reading")
        .def_readonly("global_section", &IgesReadReport::global)
        .def_readonly("length_unit", &IgesReadReport::length_unit)
        .def_readonly("length_factor", &IgesReadReport::length_factor, "factor applied to the lengths of the file")
        .def_readonly("entities", &IgesReadReport::entities)
        .def_readonly("curves", &IgesReadReport::curves)
        .def_readonly("surfaces", &IgesReadReport::surfaces)
        .def_readonly("trimmed_surfaces", &IgesReadReport::trimmed_surfaces)
        .def_readonly("points", &IgesReadReport::points)
        .def_readonly("unsupported", &IgesReadReport::unsupported)
        .def_readonly("failed", &IgesReadReport::failed)
        .def_readonly("notes", &IgesReadReport::notes)
        .def_readonly("ignored", &IgesReadReport::ignored, "non geometric entities, by type")
        .def_property_readonly("warnings", [](const IgesReadReport &r) {
            std::vector<std::string> w;
            for (const auto &e : r.warnings)
                w.push_back(to_string(e));
            return w;
        })
        .def("__repr__", [](const IgesReadReport &r) {
            std::ostringstream os;
            os << "IgesReadReport(curves=" << r.curves << ", surfaces=" << r.surfaces << ", trimmed_surfaces=" << r.trimmed_surfaces
               << ", points=" << r.points << ", unit='" << r.length_unit << "', unsupported=" << r.unsupported.size()
               << ", failed=" << r.failed.size() << ")";
            return os.str();
        });

    py::class_<IgesReadResult>(m, "IgesReadResult", "The geometry of an IGES file")
        .def_readonly("curves", &IgesReadResult::curves)
        .def_readonly("surfaces", &IgesReadResult::surfaces)
        .def_readonly("trimmed_surfaces", &IgesReadResult::trimmed_surfaces)
        .def_readonly("points", &IgesReadResult::points)
        .def_readonly("report", &IgesReadResult::report)
        .def("__repr__", [](const IgesReadResult &r) {
            return "IgesReadResult(curves=" + std::to_string(r.curves.size()) + ", surfaces=" + std::to_string(r.surfaces.size()) +
                   ", trimmed_surfaces=" + std::to_string(r.trimmed_surfaces.size()) + ", points=" + std::to_string(r.points.size()) + ")";
        });

    m.def("read_iges",
          [](const std::filesystem::path &path, std::optional<double> target_unit_mm, bool strict, bool include_blanked, bool include_dependent) {
              return value_or_raise(read_iges_file(path, options(target_unit_mm, strict, include_blanked, include_dependent)));
          },
          py::arg("path"), py::arg("target_unit_mm") = std::nullopt, py::arg("strict") = false, py::arg("include_blanked") = true,
          py::arg("include_dependent") = false,
          "Reads the geometry of an IGES file: curves, surfaces, trimmed surfaces (surface and boundaries) and points, as exact "
          "NURBS, in the target unit (millimetre by default). Entities that cannot be read are reported (report.failed, "
          "report.unsupported). Raises IgesReadError if the file cannot be read, or in strict mode on the first entity that "
          "cannot be read.",
          py::call_guard<py::gil_scoped_release>());
    m.def("read_iges_text",
          [](const std::string &text, std::optional<double> target_unit_mm, bool strict, bool include_blanked, bool include_dependent) {
              return value_or_raise(read_iges(text, options(target_unit_mm, strict, include_blanked, include_dependent)));
          },
          py::arg("text"), py::arg("target_unit_mm") = std::nullopt, py::arg("strict") = false, py::arg("include_blanked") = true,
          py::arg("include_dependent") = false, "Same as read_iges, from the content of an IGES file.",
          py::call_guard<py::gil_scoped_release>());
}
