#include <doctest_gtest.hpp>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>
#include "tests_brep_geom.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <sstream>
#include <string>

#ifdef GBS_USE_MODULES
    import vecop;
#endif

using namespace gbs;
using namespace gbs::brep;
using namespace gbs::step;

namespace
{
    using brep_tests::pi;

    std::string file(const std::string &name) { return std::string(GBS_TESTS_IN_DIR) + "/step/" + name; }

    std::string text_of(const std::string &name)
    {
        std::ifstream in(file(name), std::ios::binary);
        return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    }

    std::string dump(const StepReadReport &r)
    {
        std::ostringstream os;
        for (const auto &i : r.unsupported)
            os << "unsupported #" << i.id << " " << i.type << ": " << i.message << "\n";
        for (const auto &i : r.failed)
            os << "failed #" << i.id << " " << i.type << ": " << i.message << "\n";
        for (const auto &e : r.check.entries)
            os << "check: " << to_string(e.issue) << " on #" << shape_index(e.shape) << " " << e.detail << "\n";
        return os.str();
    }

    struct Summary
    {
        std::size_t solids, faces, edges, vertices;
        double volume;
    };

    Summary summary(const Model<double> &m, const ShapeId &s)
    {
        Summary r{explore<SolidId>(m, s).size(), explore<FaceId>(m, s).size(), 0, explore<VertexId>(m, s).size(), 0.};
        for (auto e : explore<EdgeId>(m, s))
            r.edges += !m.edge(e).degenerate;
        for (auto so : explore<SolidId>(m, s))
            r.volume += signed_volume(m, m.solid(so).outer, 256);
        return r;
    }

    // reads back a text written by gbs: complete and valid
    StepReadResult read_back(Model<double> &m, const std::string &text, StepReadOptions o = {})
    {
        auto r = read_step(m, text, o);
        if (!r)
            FAIL(r.error().message);
        INFO(dump(r->report));
        REQUIRE(r->report.failed.empty());
        REQUIRE(r->report.unsupported.empty());
        REQUIRE(r->report.check.ok());
        return std::move(*r);
    }
}

TEST(tests_step_write, round_trip_of_the_test_files)
{
    // every reading test file: read, write, read again, same shape
    for (const char *name : {"box.stp", "cylinder.stp", "sphere.stp", "cone.stp", "plate_inch.stp", "bspline_patch.stp", "band_cylinder.stp",
                             "sphere_cap.stp", "cone_noseam.stp", "band_with_hole.stp", "occt_partial_torus.stp", "occt_loft.stp", "assembly.stp",
                             "mapped_items.stp"})
    {
        INFO(std::string(name));
        Model<double> m1;
        auto r1 = read_step_file(m1, file(name));
        REQUIRE(r1.has_value());
        auto w = write_step(m1, r1->root);
        if (!w)
            FAIL(w.error().message);
        ASSERT_TRUE(w->second.skipped.empty());
        ASSERT_EQ(w->second.approximated_surfaces, 0u); // primitives and B-splines: everything exact
        ASSERT_EQ(w->second.approximated_curves, 0u);
        Model<double> m2;
        auto r2 = read_back(m2, w->first);
        const auto a = summary(m1, r1->root), b = summary(m2, r2.root);
        ASSERT_EQ(b.solids, a.solids);
        ASSERT_EQ(b.faces, a.faces);
        ASSERT_EQ(b.edges, a.edges);
        ASSERT_EQ(b.vertices, a.vertices);
        ASSERT_NEAR(b.volume, a.volume, 1e-6 * (1. + std::abs(a.volume)));
        if (!m1.name(r1->root).empty()) // an unnamed root gets a generated product name
            ASSERT_EQ(m2.name(r2.root), m1.name(r1->root));
        ASSERT_EQ(m2.unitScale(), m1.unitScale());
    }
}

TEST(tests_step_write, analytic_entities_and_pcurves)
{
    Model<double> m;
    auto r = read_step_file(m, file("cylinder.stp"));
    REQUIRE(r.has_value());
    auto w = write_step(m, r->root);
    REQUIRE(w.has_value());
    const auto f = parse_p21(w->first);
    REQUIRE(f.has_value());
    ASSERT_EQ(f->instances_of("CYLINDRICAL_SURFACE").size(), 1u);
    ASSERT_EQ(f->instances_of("PLANE").size(), 2u);
    ASSERT_EQ(f->instances_of("CIRCLE").size(), 2u);
    ASSERT_EQ(f->instances_of("SEAM_CURVE").size(), 1u);     // the seam, used twice by the lateral face
    ASSERT_EQ(f->instances_of("SURFACE_CURVE").size(), 2u);  // the circles, shared by two faces
    ASSERT_EQ(f->instances_of("PCURVE").size(), 6u);
    ASSERT_EQ(f->instances_of("EDGE_CURVE").size(), 3u);
    ASSERT_EQ(f->instances_of("MANIFOLD_SOLID_BREP").size(), 1u);
    ASSERT_TRUE(f->instances_of("B_SPLINE_SURFACE_WITH_KNOTS").empty());
    ASSERT_TRUE(f->schemas().front().starts_with("AUTOMOTIVE_DESIGN"));
    // without pcurves
    auto np = write_step(m, r->root, {.pcurves = false});
    REQUIRE(np.has_value());
    ASSERT_TRUE(parse_p21(np->first)->instances_of("PCURVE").empty());
    Model<double> m2;
    read_back(m2, np->first);
    // AP242 header
    auto a242 = write_step(m, r->root, {.schema = "AP242"});
    REQUIRE(a242.has_value());
    ASSERT_TRUE(parse_p21(a242->first)->schemas().front().starts_with("AP242"));
    ASSERT_FALSE(write_step(m, r->root, {.schema = "AP203"}).has_value());
}

TEST(tests_step_write, assemblies_share_their_parts)
{
    Model<double> m;
    auto r = read_step_file(m, file("assembly.stp"));
    REQUIRE(r.has_value());
    auto w = write_step(m, r->root);
    REQUIRE(w.has_value());
    // ASM { BOX, BOX, SUB { CYL } }: BOX written once, 4 products, 4 occurrences
    ASSERT_EQ(w->second.parts, 2u);
    ASSERT_EQ(w->second.assemblies, 2u);
    ASSERT_EQ(w->second.occurrences, 4u);
    ASSERT_EQ(w->second.solids, 2u);
    const auto f = parse_p21(w->first);
    ASSERT_EQ(f->instances_of("PRODUCT").size(), 4u);
    ASSERT_EQ(f->instances_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE").size(), 4u);
    ASSERT_EQ(f->instances_of("MANIFOLD_SOLID_BREP").size(), 2u);
    // read back: same hierarchy, names and positions
    Model<double> m2;
    auto r2 = read_back(m2, w->first);
    ASSERT_EQ(m2.name(r2.root), "ASM");
    const auto &c1 = m.compound(std::get<CompoundId>(r->root)).shapes;
    const auto &c2 = m2.compound(std::get<CompoundId>(r2.root)).shapes;
    ASSERT_EQ(c2.size(), 3u);
    for (std::size_t k = 0; k < 3; ++k)
    {
        ASSERT_EQ(m2.name(c2[k]), m.name(c1[k]));
        const auto b1 = bounding_box(m, c1[k], 37), b2 = bounding_box(m2, c2[k], 37);
        ASSERT_LT(norm(b1.min - b2.min), 1e-6);
        ASSERT_LT(norm(b1.max - b2.max), 1e-6);
    }
    ASSERT_EQ(m2.instance(c2[0])->part, m2.instance(c2[1])->part); // shared again
    // flattened: one part, three solids
    auto fl = write_step(m, r->root, {.flatten = true});
    REQUIRE(fl.has_value());
    ASSERT_EQ(fl->second.parts, 1u);
    ASSERT_EQ(fl->second.assemblies, 0u);
    Model<double> m3;
    auto r3 = read_back(m3, fl->first);
    ASSERT_EQ(r3.report.solids, 3u);
}

TEST(tests_step_write, shapes_built_in_gbs)
{
    using namespace brep_tests;
    Model<double> m;
    // a box sewn from bilinear B-spline faces, a sphere and a torus of natural faces on primitives
    auto sewn = unwrap(sew(m, box_faces(m)));
    const auto box = unwrap(make_solid(m, sewn.shells.front()));
    m.setName(box, "BOX");
    const ax2<double, 3> z{{{0., 0., 5.}, {0., 0., 1.}, {1., 0., 0.}}};
    auto sphere_face = unwrap(make_face(m, std::make_shared<SphericalSurface<double>>(1., z, std::array<double, 4>{0., 2 * pi, -pi / 2, pi / 2})));
    const auto ball = unwrap(make_solid(m, m.add(Shell{{FaceUse{sphere_face}}})));
    auto torus_face = unwrap(make_face(m, std::make_shared<ToroidalSurface<double>>(3., 1., z, std::array<double, 4>{0., 2 * pi, 0., 2 * pi})));
    const auto torus = unwrap(make_solid(m, m.add(Shell{{FaceUse{torus_face}}})));
    // an analytic surface given by a formula: approximated
    auto free_face = unwrap(make_face(m, brep_tests::sphere(2.)));
    const std::vector<ShapeId> shapes{box, ball, torus, free_face, unwrap(make_vertex(m, {0., 0., 0.}))};
    auto w = write_step(m, std::span<const ShapeId>{shapes}, {.approx_tol = 1e-6});
    REQUIRE(w.has_value());
    ASSERT_EQ(w->second.skipped.size(), 1u); // the vertex
    ASSERT_EQ(w->second.approximated_surfaces, 1u);
    ASSERT_EQ(w->second.parts, 4u);
    const auto f = parse_p21(w->first);
    ASSERT_EQ(f->instances_of("SPHERICAL_SURFACE").size(), 1u);
    ASSERT_EQ(f->instances_of("TOROIDAL_SURFACE").size(), 1u);
    ASSERT_EQ(f->instances_of("SEAM_CURVE").size(), 4u); // sphere, torus (two), the sphere given by a formula
    Model<double> m2;
    auto r2 = read_back(m2, w->first);
    ASSERT_EQ(r2.report.solids, 3u);
    double v = 0.;
    for (auto so : explore<SolidId>(m2, r2.root))
        v += signed_volume(m2, m2.solid(so).outer, 256);
    ASSERT_NEAR(v, 1. + 4. / 3. * pi + 2 * pi * pi * 3., 2e-2);
}

TEST(tests_step_write, faces_on_offset_surfaces)
{
    // natural faces on the offset of a B-spline and on an offset of that offset: written as
    // OFFSET_SURFACE of the B-spline (nested), read back on offset surfaces of the same points
    // and the same area, valid
    Model<double> m;
    // a bicubic bump on [0, 2] x [0, 1]
    points_vector<double, 3> poles;
    for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 4; ++i)
            poles.push_back({2. * i / 3., j / 3., (i == 1 || i == 2) && (j == 1 || j == 2) ? 0.4 : 0.});
    auto bs = std::make_shared<BSSurface<double, 3>>(poles, std::vector<double>{0., 0., 0., 0., 2., 2., 2., 2.},
                                                     std::vector<double>{0., 0., 0., 0., 1., 1., 1., 1.}, 3, 3);
    auto off = std::make_shared<OffsetSurface<double>>(bs, 0.3);
    auto twice = std::make_shared<OffsetSurface<double>>(off, -0.1);
    const std::vector<ShapeId> shapes{unwrap(make_face(m, off)), unwrap(make_face(m, twice))};
    auto w = write_step(m, std::span<const ShapeId>{shapes}, {.approx_tol = 1e-7});
    REQUIRE(w.has_value());
    ASSERT_EQ(w->second.approximated_surfaces, 0u);
    const auto f = parse_p21(w->first);
    ASSERT_EQ(f->instances_of("OFFSET_SURFACE").size(), 3u);
    ASSERT_EQ(f->instances_of("B_SPLINE_SURFACE_WITH_KNOTS").size(), 2u);
    Model<double> m2;
    auto r = read_back(m2, w->first);
    const auto faces = explore<FaceId>(m2, r.root);
    REQUIRE(faces.size() == 2u);
    auto area = [](const Model<double> &mm, FaceId fc) {
        auto ms = unwrap(mesh(mm, ShapeId{fc}, MeshOptions<double>{.deflection = 1e-5}));
        double a = 0.;
        for (const auto &t : ms.triangles)
            a += norm(cross(ms.vertices[t[1]] - ms.vertices[t[0]], ms.vertices[t[2]] - ms.vertices[t[0]])) / 2.;
        return a;
    };
    const std::array<std::shared_ptr<Surface<double, 3>>, 2> written{off, twice};
    for (std::size_t k = 0; k < 2; ++k)
    {
        INFO(k);
        const auto &s = m2.face(faces[k]).surface;
        const auto *o = dynamic_cast<const OffsetSurface<double> *>(s.get());
        REQUIRE(o != nullptr);
        ASSERT_NEAR(o->distance(), k == 0 ? 0.3 : 0.2, 1e-15); // the offset of an offset: of its basis, at the sum
        for (double u : {0., 0.3, 1.1, 2.})
            for (double v : {0., 0.45, 1.})
                ASSERT_LT(norm(s->value(u, v) - written[k]->value(u, v)), 1e-12);
        const double a0 = area(m, FaceId{shape_index(shapes[k])}), a1 = area(m2, faces[k]);
        ASSERT_NEAR(a1, a0, 1e-5 * a0);
    }
    // in one part, a face on the B-spline and the two offset faces: the B-spline written once, the
    // offset of the offset written on the first offset
    const std::vector<ShapeId> part{unwrap(make_face(m, bs)), shapes[0], shapes[1]};
    auto one = write_step(m, std::span<const ShapeId>{part}, {.approx_tol = 1e-7, .flatten = true});
    REQUIRE(one.has_value());
    const auto f1 = parse_p21(one->first);
    ASSERT_EQ(f1->instances_of("B_SPLINE_SURFACE_WITH_KNOTS").size(), 1u);
    ASSERT_EQ(f1->instances_of("OFFSET_SURFACE").size(), 2u);
    Model<double> m3;
    ASSERT_EQ(explore<FaceId>(m3, read_back(m3, one->first).root).size(), 3u);
}

TEST(tests_step_write, units_files_and_errors)
{
    // a model in inches stays in inches
    Model<double> mi;
    auto ri = read_step_file(mi, file("plate_inch.stp"), {.target_unit_mm = 25.4});
    REQUIRE(ri.has_value());
    auto w = write_step(mi, ri->root);
    REQUIRE(w.has_value());
    Model<double> mm;
    auto rm = read_back(mm, w->first); // read into millimetres
    ASSERT_EQ(rm.report.length_unit, "INCH");
    ASSERT_NEAR(rm.report.length_factor, 25.4, 1e-12);
    // file output
    const auto path = (std::filesystem::temp_directory_path() / "gbs_step_write.stp").string();
    auto wf = write_step_file(mi, ri->root, path);
    REQUIRE(wf.has_value());
    Model<double> m2;
    ASSERT_TRUE(read_step_file(m2, path).has_value());
    // errors: dead shape, unwritable path
    ASSERT_FALSE(write_step(mi, ShapeId{SolidId{99}}).has_value());
    ASSERT_FALSE(write_step_file(mi, ri->root, "/no/such/dir/x.stp").has_value());
}

TEST(tests_step_write, uncertainty_and_master_curves)
{
    // the uncertainty written covers the tolerances of the shapes: box.stp read with an uncertainty of 1e-3
    auto text = text_of("box.stp");
    text.replace(text.find("LENGTH_MEASURE(1.E-07)"), 22, "LENGTH_MEASURE(1.E-03)");
    Model<double> m;
    auto r = read_back(m, text);
    auto w = unwrap(write_step(m, r.root));
    ASSERT_NEAR(w.second.uncertainty, 1e-3, 1e-15);
    Model<double> m2;
    auto r2 = read_back(m2, w.first);
    ASSERT_NEAR(r2.report.file_tolerance.value_or(0.), 1e-3, 1e-15);
    // an uncertainty given is written as it is
    StepWriteOptions o;
    o.uncertainty = 1e-4;
    ASSERT_EQ(unwrap(write_step(m, r.root, o)).second.uncertainty, 1e-4);
    // the 3D curves are the master representation of the surface curves: the pcurves are fitted to them
    ASSERT_EQ(w.first.find(".PCURVE_S1."), std::string::npos);
    ASSERT_NE(w.first.find(".CURVE_3D."), std::string::npos);
}

TEST(tests_step_write, degenerate_torus_parts)
{
    // a self-intersecting torus R 2 r 5: the apple (select_outer .T.) and the lemon (.F.) are each the whole
    // face of a surface model; written back with their part, read back with the same v range
    const double R = 2., r = 5., z = r * std::sqrt(1. - R * R / (r * r));
    for (const bool outer : {true, false})
    {
        INFO("select_outer " << outer);
        std::ostringstream os;
        os << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
           << "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n"
           << "#3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n#4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#1,'distance_accuracy_value','');\n"
           << "#5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4))GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))REPRESENTATION_CONTEXT('',''));\n"
           << "#10=CARTESIAN_POINT('',(0.,0.,0.));\n#11=DIRECTION('',(0.,0.,1.));\n#12=DIRECTION('',(1.,0.,0.));\n#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);\n"
           << "#14=DEGENERATE_TOROIDAL_SURFACE(''," << "#13,2.,5.," << (outer ? ".T." : ".F.") << ");\n"
           << "#15=CARTESIAN_POINT('',(0.,0.," << std::setprecision(17) << z << "));\n#16=VERTEX_POINT('',#15);\n#17=VERTEX_LOOP('',#16);\n"
           << "#18=FACE_OUTER_BOUND('',#17,.T.);\n#19=ADVANCED_FACE('',(#18),#14,.T.);\n#20=OPEN_SHELL('',(#19));\n#21=SHELL_BASED_SURFACE_MODEL('',(#20));\n"
           << "#22=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#21,#13),#5);\nENDSEC;\nEND-ISO-10303-21;\n";
        Model<double> m;
        auto r = read_back(m, os.str());
        const auto b = m.face(explore<FaceId>(m, r.root)[0]).surface->bounds();
        auto w = unwrap(write_step(m, r.root));
        ASSERT_NE(w.first.find(outer ? ",2.,5.,.T.)" : ",2.,5.,.F.)"), std::string::npos);
        Model<double> m2;
        auto r2 = read_back(m2, w.first);
        ASSERT_EQ(r2.report.faces, 1u);
        const auto b2 = m2.face(explore<FaceId>(m2, r2.root)[0]).surface->bounds();
        ASSERT_NEAR(b2[3] - b2[2], b[3] - b[2], 1e-9);
    }
}

TEST(tests_step_write, names_that_are_not_utf8)
{
    // a name in ISO 8859-1 is written (it failed the whole writing), and read back in UTF-8
    Model<double> m;
    auto r = read_back(m, text_of("box.stp"));
    m.setName(r.root, "caf\xE9");
    auto w = unwrap(write_step(m, r.root));
    Model<double> m2;
    auto r2 = read_back(m2, w.first);
    ASSERT_EQ(m2.name(r2.root), "caf\xC3\xA9");
}

TEST(tests_step_write, face_without_surface)
{
    // NullSurface with the face (it was InvalidId), nothing written
    Model<double> m;
    const auto s = unwrap(make_solid(m, unwrap(sew(m, brep_tests::box_faces(m))).shells.front()));
    const auto f = explore<FaceId>(m, s)[2];
    m.face(f).surface = nullptr;
    auto r = write_step(m, s);
    ASSERT_FALSE(r.has_value());
    ASSERT_TRUE(r.error().code == BuildErrc::NullSurface);
    ASSERT_TRUE(r.error().shapes.front() == ShapeId{f});
    ASSERT_TRUE(write_step(m, SolidId{9}).error().code == BuildErrc::InvalidId);
}

TEST(tests_step_write, coedge_without_pcurve)
{
    // MissingPCurve with the face, as design note step_writer.md § 7 says (the co-edge was skipped);
    // written without the pcurves, the face needs none
    Model<double> m;
    const auto s = unwrap(make_solid(m, unwrap(sew(m, brep_tests::box_faces(m))).shells.front()));
    const auto f = explore<FaceId>(m, s)[2];
    m.wire(m.face(f).wires.front()).coedges[1].pcurve = nullptr;
    auto r = write_step(m, s);
    ASSERT_FALSE(r.has_value());
    ASSERT_TRUE(r.error().code == BuildErrc::MissingPCurve);
    ASSERT_TRUE(r.error().shapes.front() == ShapeId{f});
    ASSERT_TRUE(write_step(m, s, {.pcurves = false}).has_value());
}

TEST(tests_step_write, cone_of_negative_angle)
{
    // a cone whose radius shrinks along its axis: written as the same cone of positive angle, its
    // axis turned over (STEP requires a positive angle; OCCT read a negative one as another cone),
    // its pcurves turned with it
    Model<double> m;
    const ax2<double, 3> z{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}};
    const double R = 1., a = -0.3, h = 1.;
    const auto face = unwrap(make_face(m, std::make_shared<ConicalSurface<double>>(R, a, z, std::array<double, 4>{0., 2 * pi, 0., h})));
    const std::vector<ShapeId> shapes{face};
    auto w = write_step(m, std::span<const ShapeId>{shapes}, {});
    REQUIRE(w.has_value());
    Model<double> m2;
    auto r2 = read_back(m2, w->first); // its pcurves on the cone read back agree with its edges
    const auto faces = explore<FaceId>(m2, r2.root);
    REQUIRE(faces.size() == 1u);
    const auto *c = dynamic_cast<const ConicalSurface<double> *>(m2.face(faces.front()).surface.get());
    REQUIRE(c);
    ASSERT_NEAR(c->semi_angle(), -a, 1e-12);
    // the same face: its edges and its middle on the cone written, between z = 0 and z = h
    auto on_cone = [&](const point<double, 3> &p) {
        ASSERT_NEAR(std::hypot(p[0], p[1]), R + p[2] * std::tan(a), 1e-9);
        ASSERT_GE(p[2], -1e-9);
        ASSERT_LE(p[2], h + 1e-9);
    };
    for (auto e : explore<EdgeId>(m2, r2.root))
    {
        const auto &ed = m2.edge(e);
        if (!ed.degenerate)
            for (int i = 0; i <= 8; ++i)
                on_cone(ed.curve->value(ed.u1 + (ed.u2 - ed.u1) * i / 8.));
    }
    const auto box = classify_detail::face_uv_box(m2, faces.front());
    const auto mid = c->value((box[0] + box[1]) / 2., (box[2] + box[3]) / 2.);
    on_cone(mid);
    ASSERT_GT(mid[2], 0.1);
    ASSERT_LT(mid[2], h - 0.1);
}

namespace
{
    struct Written
    {
        std::size_t parts, assemblies, occurrences, solids;
    };

    // what the report says is written, and what the file holds
    void expect_written(const std::pair<std::string, StepWriteReport> &w, Written e)
    {
        ASSERT_EQ(w.second.parts, e.parts);
        ASSERT_EQ(w.second.assemblies, e.assemblies);
        ASSERT_EQ(w.second.occurrences, e.occurrences);
        ASSERT_EQ(w.second.solids, e.solids);
        ASSERT_TRUE(w.second.skipped.empty());
        const auto f = parse_p21(w.first);
        ASSERT_EQ(f->instances_of("PRODUCT").size(), e.parts + e.assemblies);
        ASSERT_EQ(f->instances_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE").size(), e.occurrences);
        ASSERT_EQ(f->instances_of("MANIFOLD_SOLID_BREP").size(), e.solids);
    }

    // every solid of the shapes given read back once, at its place (box at the precision of the file) with its volume
    void expect_same_solids(const Model<double> &m, std::span<const ShapeId> shapes, const std::string &text)
    {
        Model<double> m2;
        auto r2 = read_back(m2, text);
        std::vector<SolidId> given;
        for (const auto &s : shapes)
            for (auto so : explore<SolidId>(m, s))
                given.push_back(so);
        const auto got = explore<SolidId>(m2, r2.root);
        ASSERT_EQ(got.size(), given.size());
        std::vector<bool> used(got.size());
        for (auto g : given)
        {
            const auto b1 = bounding_box(m, ShapeId{g}, 37);
            const auto v1 = signed_volume(m, m.solid(g).outer, 256);
            bool found = false;
            for (std::size_t k = 0; k < got.size() && !found; ++k)
            {
                if (used[k])
                    continue;
                const auto b2 = bounding_box(m2, ShapeId{got[k]}, 37);
                const auto v2 = signed_volume(m2, m2.solid(got[k]).outer, 256);
                found = used[k] = norm(b1.min - b2.min) < 1e-6 && norm(b1.max - b2.max) < 1e-6 && std::abs(v1 - v2) < 1e-9 * std::abs(v1);
            }
            INFO("solid given with box min " << b1.min[0] << " " << b1.min[1] << " " << b1.min[2]);
            ASSERT_TRUE(found);
        }
    }
}

TEST(tests_step_write, instances_given_at_the_first_level)
{
    // instances of a part given to write_step themselves, not in their assembly: no occurrence places them, each is
    // written where it is, a product of its own (they were brought back to the coordinates of their part, the
    // second one not written)
    Model<double> m;
    auto r = read_step_file(m, file("assembly.stp"));
    REQUIRE(r.has_value());
    const auto c1 = m.compound(std::get<CompoundId>(r->root)).shapes; // BOX at (10,0,0), BOX at (0,20,0) turned, SUB { CYL }
    REQUIRE(m.instance(c1[0]));
    REQUIRE(m.instance(c1[1]));
    ASSERT_EQ(m.instance(c1[0])->part, m.instance(c1[1])->part);
    ASSERT_LT(norm(bounding_box(m, c1[1], 37).min - point<double, 3>{-3., 20., 0.}), 1e-5); // the box padded by the tolerances
    // a box without provenance
    auto sewn = unwrap(sew(m, brep_tests::box_faces(m, {50., 0., 0.}, 2.)));
    const ShapeId plain = unwrap(make_solid(m, sewn.shells.front()));
    REQUIRE(!m.instance(plain));

    const auto check = [&](std::vector<ShapeId> shapes, Written e) {
        auto w = write_step(m, std::span<const ShapeId>{shapes});
        REQUIRE(w.has_value());
        expect_written(*w, e);
        expect_same_solids(m, shapes, w->first);
        // flatten: one part with every solid, at its place
        auto fl = write_step(m, std::span<const ShapeId>{shapes}, {.flatten = true});
        REQUIRE(fl.has_value());
        std::size_t n = 0;
        for (const auto &s : shapes)
            n += explore<SolidId>(m, s).size();
        expect_written(*fl, {1, 0, 0, n});
        expect_same_solids(m, shapes, fl->first);
    };
    {
        INFO("one instance alone");
        check({c1[1]}, {1, 0, 0, 1});
    }
    {
        INFO("two instances of the same part");
        check({c1[0], c1[1]}, {2, 0, 0, 2});
    }
    {
        INFO("instances and a shape without provenance");
        check({c1[0], plain, c1[1]}, {3, 0, 0, 3});
    }
    {
        INFO("an instance next to the assembly holding its part");
        // the assembly as before (BOX, SUB, CYL: 2 parts, 2 assemblies, 4 occurrences), the instance a part of its own
        check({c1[0], r->root}, {3, 2, 4, 3});
        check({r->root, c1[0]}, {3, 2, 4, 3});
    }
    {
        INFO("a sub-assembly given at the first level");
        // SUB at (0,0,10): its member CYL placed in the model, not in SUB
        check({c1[2]}, {1, 1, 1, 1});
    }
    {
        INFO("the instances in a compound: the part shared, each occurrence placed");
        Model<double> mc = m;
        const ShapeId cid = mc.add(Compound{{c1[0], c1[1]}});
        auto w = write_step(mc, cid);
        REQUIRE(w.has_value());
        expect_written(*w, {1, 1, 2, 1});
        expect_same_solids(mc, std::span<const ShapeId>{&cid, 1}, w->first);
    }
}
