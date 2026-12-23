#include <doctest_gtest.hpp>
#include <gbs-io/step/reader.h>

#include <cmath>
#include <fstream>
#include <iterator>
#include <numbers>
#include <regex>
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
    constexpr double pi = std::numbers::pi;

    std::string file(const std::string &name) { return std::string(GBS_TESTS_IN_DIR) + "/step/" + name; }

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

    StepReadResult read_ok(Model<double> &m, const std::string &name, StepReadOptions o = {})
    {
        auto r = read_step_file(m, file(name), o);
        if (!r)
            FAIL(r.error().message);
        INFO(dump(r->report));
        REQUIRE(r->report.failed.empty());
        REQUIRE(r->report.unsupported.empty());
        REQUIRE(r->report.check.ok());
        return std::move(*r);
    }

    double volume(const Model<double> &m, const ShapeId &s)
    {
        return signed_volume(m, m.solid(std::get<SolidId>(s)).outer, 256);
    }
}

TEST(tests_step_read, box)
{
    Model<double> m;
    auto r = read_ok(m, "box.stp");
    ASSERT_TRUE(std::holds_alternative<SolidId>(r.root));
    ASSERT_EQ(r.report.solids, 1u);
    ASSERT_EQ(r.report.faces, 6u);
    ASSERT_EQ(r.report.edges, 12u);
    ASSERT_EQ(r.report.vertices, 8u);
    ASSERT_EQ(r.report.sense_mismatches, 0u); // three planes against the outward normal, same_sense .F.
    ASSERT_NEAR(volume(m, r.root), 24., 1e-9);
    // names and STEP ids
    ASSERT_EQ(m.name(r.root), "BOX");
    ASSERT_TRUE(m.externalId(r.root).has_value());
    std::size_t named = 0;
    for (auto f : explore<FaceId>(m, r.root))
    {
        ASSERT_TRUE(m.externalId(f).has_value());
        named += m.name(f) == "TOP";
    }
    ASSERT_EQ(named, 1u);
    ASSERT_EQ(r.report.length_unit, "MILLI METRE");
    ASSERT_NEAR(*r.report.file_tolerance, 1e-7, 1e-20);
    ASSERT_EQ(m.unitScale(), 1.);
    ASSERT_TRUE(r.report.schemas.front().starts_with("AUTOMOTIVE_DESIGN"));
}

TEST(tests_step_read, curved_solids)
{
    // cylinder: seam used twice; sphere: seam only, poles inserted; cone: apex inserted, angles in degrees
    struct Case
    {
        const char *name;
        double volume, tol;
        std::size_t faces, degenerate;
    };
    const double H = 2. / std::tan(pi / 6);
    for (const auto &c : {Case{"cylinder.stp", pi * 25. * 10., 0.2, 3, 0}, Case{"sphere.stp", 4. / 3. * pi * 27., 0.2, 1, 2},
                          Case{"cone.stp", pi * 4. * H / 3., 0.05, 2, 1}})
    {
        INFO(c.name);
        Model<double> m;
        auto r = read_ok(m, c.name);
        ASSERT_EQ(r.report.faces, c.faces);
        ASSERT_EQ(r.report.sense_mismatches, 0u); // the sphere bounded by its seam turns in the sense of its face
        ASSERT_NEAR(volume(m, r.root), c.volume, c.tol);
        std::size_t deg = 0;
        for (auto e : explore<EdgeId>(m, r.root))
            deg += m.edge(e).degenerate;
        ASSERT_EQ(deg, c.degenerate);
    }
}

TEST(tests_step_read, inches_hole_and_open_shell)
{
    Model<double> m;
    auto r = read_ok(m, "plate_inch.stp");
    ASSERT_TRUE(std::holds_alternative<ShellId>(r.root)); // shell based surface model: an open shell
    ASSERT_EQ(r.report.length_unit, "INCH");
    ASSERT_NEAR(r.report.length_factor, 25.4, 1e-12);
    ASSERT_NEAR(*r.report.file_tolerance, 25.4e-7, 1e-18);
    auto faces = explore<FaceId>(m, r.root);
    ASSERT_EQ(faces.size(), 1u);
    const auto &f = m.face(faces[0]);
    ASSERT_EQ(f.wires.size(), 2u); // outer and hole
    const double in2 = 25.4 * 25.4;
    ASSERT_NEAR(uv_signed_area(m, f.wires[0]), 8. * in2, 1e-6);           // counter-clockwise, in mm
    ASSERT_NEAR(uv_signed_area(m, f.wires[1], 2048), -pi * 0.25 * in2, 1e-3); // clockwise (bound orientation .F.)
    ASSERT_EQ(m.name(faces[0]), "PLATE");
    ASSERT_EQ(m.name(r.root), "PLATE");

    // the same file read in inches: coordinates kept
    Model<double> mi;
    auto ri = read_ok(mi, "plate_inch.stp", {.target_unit_mm = 25.4});
    ASSERT_EQ(mi.unitScale(), 25.4);
    ASSERT_NEAR(ri.report.length_factor, 1., 1e-15);
    ASSERT_NEAR(uv_signed_area(mi, mi.face(explore<FaceId>(mi, ri.root)[0]).wires[0]), 8., 1e-9);
}

TEST(tests_step_read, rational_bspline_face)
{
    Model<double> m;
    auto r = read_ok(m, "bspline_patch.stp");
    auto faces = explore<FaceId>(m, r.root);
    ASSERT_EQ(faces.size(), 1u);
    // the surface is the quarter cylinder of radius 1
    const auto &s = *m.face(faces[0]).surface;
    for (double u : {0., 0.3, 0.7, 1.})
        for (double v : {0., 0.5, 1.})
        {
            const auto p = s(u, v);
            ASSERT_NEAR(std::hypot(p[0], p[1]), 1., 1e-12);
        }
    ASSERT_EQ(r.report.edges, 4u);
}

TEST(tests_step_read, partial_and_strict)
{
    // the top face of the box lies on an unsupported surface
    Model<double> m;
    auto r = read_step_file(m, file("box_unsupported_face.stp"));
    ASSERT_TRUE(r.has_value());
    INFO(dump(r->report));
    ASSERT_TRUE(std::holds_alternative<ShellId>(r->root)); // no solid: its shell is returned
    ASSERT_EQ(r->report.faces, 5u);
    ASSERT_EQ(r->report.unsupported.size(), 1u);
    ASSERT_EQ(r->report.unsupported[0].type, "SURFACE_REPLICA");
    ASSERT_EQ(r->report.failed.size(), 2u); // the face, then the solid
    ASSERT_EQ(r->report.failed[1].type, "MANIFOLD_SOLID_BREP");
    ASSERT_FALSE(is_closed(m, std::get<ShellId>(r->root)));

    // strict: the first failure fails the reading, the model is unchanged
    Model<double> ms;
    auto v = unwrap(make_vertex(ms, {0., 0., 0.}));
    auto rs = read_step_file(ms, file("box_unsupported_face.stp"), {.strict = true});
    ASSERT_FALSE(rs.has_value());
    ASSERT_EQ(rs.error().code, BuildErrc::UnsupportedEntity);
    ASSERT_EQ(ms.ids<VertexId>().size(), 1u);
    ASSERT_TRUE(ms.alive(v));
    ASSERT_TRUE(ms.ids<EdgeId>().empty());
    ASSERT_TRUE(ms.ids<FaceId>().empty());
    ASSERT_TRUE(ms.ids<ShellId>().empty());
}

TEST(tests_step_read, errors)
{
    Model<double> m;
    // syntax error located
    auto r = read_step(m, "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.))\nENDSEC;\nEND-ISO-10303-21;\n");
    ASSERT_FALSE(r.has_value());
    ASSERT_EQ(r.error().code, BuildErrc::InvalidFile);
    ASSERT_NE(r.error().message.find("line"), std::string::npos);
    // no shape
    auto r2 = read_step(m, "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO-10303-21;\n");
    ASSERT_FALSE(r2.has_value());
    ASSERT_EQ(r2.error().code, BuildErrc::InvalidFile);
    // missing file
    ASSERT_FALSE(read_step_file(m, file("no_such_file.stp")).has_value());
    // a model in another unit
    Model<double> mi;
    mi.setUnitScale(25.4);
    (void)unwrap(make_vertex(mi, {0., 0., 0.}));
    auto r3 = read_step_file(mi, file("box.stp"), {.target_unit_mm = 1.});
    ASSERT_FALSE(r3.has_value());
    ASSERT_EQ(r3.error().code, BuildErrc::InvalidOptions); // the options, not the file (it was InvalidFile)
    // face options out of their range, refused before reading (a pcurve degree of 0 crashed)
    Model<double> mo;
    auto r4 = read_step_file(mo, file("box.stp"), {.face = {.pcurve_degree = 0}});
    ASSERT_FALSE(r4.has_value());
    ASSERT_TRUE(r4.error().code == BuildErrc::InvalidOptions);
    ASSERT_TRUE(mo.empty());
    // reading twice into the same model: two independent solids
    Model<double> m2;
    auto a = read_ok(m2, "box.stp");
    auto b = read_ok(m2, "cylinder.stp");
    ASSERT_NE(shape_index(a.root), shape_index(b.root));
    ASSERT_EQ(m2.ids<SolidId>().size(), 2u);
}

TEST(tests_step_read, seam_insertion)
{
    // faces turning around their surface without seam edge: a seam is inserted
    struct Case
    {
        const char *name;
        double volume, tol;
        std::size_t edges;
    };
    const double H = 2. / std::tan(pi / 6), hc = 1.5;
    for (const auto &c : {Case{"band_cylinder.stp", pi * 25. * 10., 0.2, 4},   // two circles (one split at the seam angle), seam
                          Case{"sphere_cap.stp", pi * hc * hc * (9. - hc) / 3., 0.05, 3}, // circle, seam, pole
                          Case{"cone_noseam.stp", pi * 4. * H / 3., 0.05, 3}})
    {
        INFO(c.name);
        Model<double> m;
        auto r = read_ok(m, c.name);
        ASSERT_TRUE(std::holds_alternative<SolidId>(r.root));
        ASSERT_EQ(r.report.edges, c.edges);
        ASSERT_NEAR(volume(m, r.root), c.volume, c.tol);
    }
    // the seam avoids a hole across the angle 0: both circles are split at the seam angle
    Model<double> m;
    auto r = read_ok(m, "band_with_hole.stp");
    ASSERT_EQ(r.report.faces, 1u);
    ASSERT_EQ(r.report.edges, 2u * 2u + 1u + 4u);
    const auto &f = m.face(explore<FaceId>(m, r.root)[0]);
    ASSERT_EQ(f.wires.size(), 2u); // the band (with its seam) and the hole
}

TEST(tests_step_read, faces_through_the_poles)
{
    // across a pole the angular extent of a face is decided by its sense, not by the smallest step:
    // a sphere cut through its seam (each half bounded by two meridians, one half same_sense .F.), a
    // lune wider than pi, a face holding both poles (seam inserted from pole to pole), a face whose
    // circle runs through both poles (the circle split at the poles)
    const double R = 3.;
    auto cut = [&](double h) { return 4. / 3. * pi * R * R * R - pi * (R - h) * (R - h) * (2. * R + h) / 3.; };
    struct Case
    {
        const char *name;
        double volume;
    };
    for (const auto &c : {Case{"half_spheres.stp", 4. / 3. * pi * R * R * R}, Case{"sphere_wedge.stp", 4. * 2. * R * R * R / 3.},
                          Case{"sphere_cut_off_axis.stp", cut(2.4)}, Case{"sphere_cut_through_poles.stp", cut(0.)}})
    {
        INFO(c.name);
        Model<double> m;
        auto r = read_ok(m, c.name);
        ASSERT_TRUE(std::holds_alternative<SolidId>(r.root));
        ASSERT_EQ(r.report.sense_mismatches, 0u);
        ASSERT_NEAR(volume(m, r.root), c.volume, 1e-3 * c.volume);
    }
}

TEST(tests_step_read, closed_bspline_edges)
{
    // a closed B-spline used by two edges: the closure point is the end of the edge that ends there,
    // and an edge running through it is built across it; the disk keeps its area
    for (const char *name : {"closed_bspline_end.stp", "closed_bspline_across.stp"})
    {
        INFO(name);
        Model<double> m;
        auto r = read_ok(m, name);
        ASSERT_EQ(r.report.faces, 1u);
        ASSERT_EQ(r.report.edges, 2u);
        const auto &f = m.face(explore<FaceId>(m, r.root)[0]);
        ASSERT_NEAR(std::abs(uv_signed_area(m, f.wires[0], 1024)), 10.4, 1e-4);
    }
}

TEST(tests_step_read, torus_without_seam_edge)
{
    // a fillet (band turning in u) and a pipe elbow (turning in v) of a torus R 5 r 1 without seam edge
    Model<double> m;
    auto band = read_ok(m, "torus_band.stp");
    ASSERT_TRUE(std::holds_alternative<SolidId>(band.root));
    const double v = pi * (26. - 1. / 3. + 10. * pi / 4.); // pi int_0^1 (5 + sqrt(1 - z^2))^2 dz
    ASSERT_NEAR(volume(m, band.root), v, 1e-4 * v);
    auto elbow = read_ok(m, "torus_elbow.stp");
    ASSERT_TRUE(std::holds_alternative<SolidId>(elbow.root));
    ASSERT_NEAR(volume(m, elbow.root), pi / 2. * 5. * pi, 1e-3);
}

namespace
{
    // a band on the offset (0.5) of a surface of revolution (a frustum) between two circles, without
    // seam edge; a cap on the offset (0.9, inwards) of a dome folding inside the cap
    const std::string offset_faces = R"(ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#5))GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#4))REPRESENTATION_CONTEXT('',''));
#2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#3=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#4=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#5=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#2,'distance_accuracy_value','');
#20=CARTESIAN_POINT('',(0.,0.,0.));
#21=DIRECTION('',(0.,0.,1.));
#22=DIRECTION('',(1.,0.,0.));
#23=AXIS1_PLACEMENT('',#20,#21);
#30=CARTESIAN_POINT('',(3.,0.,0.));
#31=CARTESIAN_POINT('',(2.,0.,4.));
#32=B_SPLINE_CURVE_WITH_KNOTS('',1,(#30,#31),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#33=SURFACE_OF_REVOLUTION('',#32,#23);
#34=OFFSET_SURFACE('',#33,0.5,.F.);
#40=CARTESIAN_POINT('',(0.,0.,0.12126781251816648));
#41=AXIS2_PLACEMENT_3D('',#40,#21,#22);
#42=CIRCLE('',#41,3.4850712500726659);
#43=CARTESIAN_POINT('',(3.4850712500726659,0.,0.12126781251816648));
#44=VERTEX_POINT('',#43);
#45=EDGE_CURVE('',#44,#44,#42,.T.);
#46=ORIENTED_EDGE('',*,*,#45,.T.);
#47=EDGE_LOOP('',(#46));
#48=FACE_BOUND('',#47,.T.);
#50=CARTESIAN_POINT('',(0.,0.,4.1212678125181665));
#51=AXIS2_PLACEMENT_3D('',#50,#21,#22);
#52=CIRCLE('',#51,2.4850712500726659);
#53=CARTESIAN_POINT('',(2.4850712500726659,0.,4.1212678125181665));
#54=VERTEX_POINT('',#53);
#55=EDGE_CURVE('',#54,#54,#52,.T.);
#56=ORIENTED_EDGE('',*,*,#55,.F.);
#57=EDGE_LOOP('',(#56));
#58=FACE_BOUND('',#57,.T.);
#60=ADVANCED_FACE('',(#48,#58),#34,.T.);
#61=OPEN_SHELL('',(#60));
#130=CARTESIAN_POINT('',(0.,0.,1.));
#131=CARTESIAN_POINT('',(1.,0.,1.));
#132=CARTESIAN_POINT('',(1.,0.,0.));
#133=B_SPLINE_CURVE_WITH_KNOTS('',2,(#130,#131,#132),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);
#134=SURFACE_OF_REVOLUTION('',#133,#23);
#135=OFFSET_SURFACE('',#134,0.9,.F.);
#140=CARTESIAN_POINT('',(0.,0.,0.15289501058484584));
#141=AXIS2_PLACEMENT_3D('',#140,#21,#22);
#142=CIRCLE('',#141,0.08368503175453756);
#143=CARTESIAN_POINT('',(0.08368503175453756,0.,0.15289501058484584));
#144=VERTEX_POINT('',#143);
#145=EDGE_CURVE('',#144,#144,#142,.T.);
#146=ORIENTED_EDGE('',*,*,#145,.F.);
#147=EDGE_LOOP('',(#146));
#148=FACE_BOUND('',#147,.T.);
#160=ADVANCED_FACE('',(#148),#135,.T.);
#161=OPEN_SHELL('',(#160));
#170=SHELL_BASED_SURFACE_MODEL('',(#61,#161));
ENDSEC;
END-ISO-10303-21;
)";
}

TEST(tests_step_read, faces_on_offset_surfaces)
{
    // the band: its seam is an iso line on the offset surface; the cap (meridian radius of curvature
    // 0.71) fails, without leaving the vertex made at its pole (0, 0, 0.1)
    const std::string &text = offset_faces;
    Model<double> m;
    auto r = read_step(m, text);
    if (!r)
        FAIL(r.error().message);
    INFO(dump(r->report));
    ASSERT_EQ(r->report.faces, 1u);
    ASSERT_EQ(r->report.failed.size(), 1u);
    ASSERT_NE(r->report.failed[0].message.find("folds"), std::string::npos);
    ASSERT_TRUE(r->report.check.ok());
    const auto f = explore<FaceId>(m, r->root).front();
    ASSERT_TRUE(dynamic_cast<const OffsetSurface<double> *>(m.face(f).surface.get()) != nullptr);
    std::size_t on_offset = 0;
    for (auto e : explore<EdgeId>(m, ShapeId{f}))
        on_offset += dynamic_cast<const CurveOnSurface<double, 3> *>(m.edge(e).curve.get()) != nullptr;
    ASSERT_EQ(on_offset, 1u);
    // the area of the offset frustum: radii 3 + 2 / sqrt(17) and 2 + 2 / sqrt(17), slant sqrt(17)
    const double c = 2. / std::sqrt(17.), expected = pi * (5. + 2. * c) * std::sqrt(17.);
    const auto ms = unwrap(mesh(m, ShapeId{f}, MeshOptions<double>{.deflection = 1e-5}));
    double area = 0.;
    for (const auto &t : ms.triangles)
        area += norm(cross(ms.vertices[t[1]] - ms.vertices[t[0]], ms.vertices[t[2]] - ms.vertices[t[0]])) / 2.;
    ASSERT_NEAR(area, expected, 1e-5 * expected);
    for (auto v : m.ids<VertexId>())
        ASSERT_GT(norm(m.vertex(v).pnt - point<double, 3>{0., 0., 0.1}), 1e-6);
}

TEST(tests_step_read, files_written_by_occt)
{
    // partial torus (revolution of a circle by 3 rad) written by OpenCascade: torus axis -z, so the
    // seam edge lies at v = 3 pi / 2, and its loop runs against same_sense
    {
        Model<double> m;
        auto r = read_ok(m, "occt_partial_torus.stp");
        ASSERT_EQ(r.report.solids, 1u);
        ASSERT_EQ(r.report.faces, 3u);
        ASSERT_EQ(r.report.sense_mismatches, 1u);
        ASSERT_NEAR(volume(m, r.root), 3. / (2 * pi) * 2 * pi * pi * 4., 1e-2);
    }
    // loft between a circle and a square: B-spline faces whose edges lie on their borders
    {
        Model<double> m;
        auto r = read_ok(m, "occt_loft.stp");
        ASSERT_EQ(r.report.solids, 1u);
        ASSERT_EQ(r.report.faces, 7u);
    }
}

TEST(tests_step_read, pcurves_of_the_file)
{
    // the corner of a fillet round a sharp edge, alone in an open shell (B-spline surface): its side on
    // that edge is nearly a point (its ends 4e-3 of the radius apart), so an edge projected on the surface
    // without a start lands anywhere along it and the projections do not meet. The pcurves written in the
    // file are used where the projections fail
    std::ifstream in(file("corner_nearly_pinched.stp"));
    const std::string content{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    REQUIRE_FALSE(content.empty());
    // the face read whole, its pcurves those of the file: one ends on the pole #258 written, (1,
    // 1.23e-10), where a projection along the side nearly a point lands anywhere
    auto reads = [](const std::string &text) {
        Model<double> m;
        auto rr = read_step(m, text);
        REQUIRE(rr.has_value());
        INFO(dump(rr->report));
        REQUIRE(rr->report.failed.empty());
        REQUIRE(rr->report.check.ok());
        ASSERT_EQ(rr->report.faces, 1u);
        const auto f = explore<FaceId>(m, rr->root).front();
        ASSERT_TRUE(check(m, ShapeId{f}).ok());
        bool pole = false;
        for (const auto &ce : m.wire(m.face(f).wires.front()).coedges)
            for (const double t : {m.edge(ce.edge).u1, m.edge(ce.edge).u2})
                pole = pole || norm(ce.pcurve->value(t) - point<double, 2>{1., 1.230106684040837e-10}) < 1e-15;
        ASSERT_TRUE(pole);
    };
    reads(content);
    {
        Model<double> m;
        auto r = read_ok(m, "corner_nearly_pinched.stp");
        ASSERT_EQ(r.report.faces, 1u);
        ASSERT_EQ(r.report.edges, 4u);
        const auto f = explore<FaceId>(m, r.root).front();
        // each co-edge on its edge within the file uncertainty, consecutive ones meeting (on the side
        // nearly a point, at parameters 7e-5 apart)
        const auto &co = m.wire(m.face(f).wires.front()).coedges;
        ASSERT_EQ(co.size(), 4u);
        for (std::size_t i = 0; i < co.size(); ++i)
        {
            const auto &e = m.edge(co[i].edge);
            for (int j = 0; j <= 16; ++j)
            {
                const double t = e.u1 + (e.u2 - e.u1) * j / 16.;
                const auto w = co[i].pcurve->value(t);
                ASSERT_LE(distance(m.face(f).surface->value(w[0], w[1]), e.curve->value(t)), *r.report.file_tolerance);
            }
            const auto &n = co[(i + 1) % co.size()];
            const auto &en = m.edge(n.edge);
            const auto a = co[i].pcurve->value(co[i].orient == Orientation::Forward ? e.u2 : e.u1);
            const auto b = n.pcurve->value(n.orient == Orientation::Forward ? en.u1 : en.u2);
            const auto &S = *m.face(f).surface;
            ASSERT_LE(distance(S.value(a[0], a[1]), S.value(b[0], b[1])), *r.report.file_tolerance);
        }
    }
    // without pcurves (the associated geometry of each surface_curve emptied), or with pcurves off their
    // edges (every 2D point moved by 0.25 in u), the reading is that of the projections: the face fails
    auto fails_as_projected = [](const std::string &text) {
        Model<double> m;
        auto r = read_step(m, text);
        REQUIRE(r.has_value());
        ASSERT_EQ(r->report.faces, 0u);
        ASSERT_EQ(r->report.failed.size(), 1u);
        ASSERT_NE(r->report.failed.front().message.find("consecutive pcurves do not meet"), std::string::npos);
    };
    const auto without = std::regex_replace(content, std::regex(R"((SURFACE_CURVE\('[^']*',#[0-9]+,)\([^)]*\))"), "$1()");
    ASSERT_NE(without, content);
    fails_as_projected(without);
    std::string moved;
    const std::regex p2(R"(CARTESIAN_POINT\('',\(([-+.0-9Ee]+),([-+.0-9Ee]+)\)\))");
    auto last = content.cbegin();
    for (std::sregex_iterator it(content.begin(), content.end(), p2), end; it != end; ++it)
    {
        moved.append(last, (*it)[0].first);
        moved += "CARTESIAN_POINT('',(" + std::to_string(std::stod((*it)[1].str()) + 0.25) + "," + (*it)[2].str() + "))";
        last = (*it)[0].second;
    }
    moved.append(last, content.cend());
    ASSERT_NE(moved, content);
    fails_as_projected(moved);
    // a pole 1e-12 past the side u = 1 of the surface (#309), as other systems write them: the
    // B-spline brought onto the rectangle, read whole (it failed on an internal error, the
    // surface evaluated out of its bounds)
    const std::string past = std::regex_replace(content, std::regex(R"(#309=CARTESIAN_POINT\('',\(1\.,)"), "#309=CARTESIAN_POINT('',(1.000000000001,");
    ASSERT_NE(past, content);
    reads(past);
}

TEST(tests_step_read, assemblies)
{
    auto box_of = [](const Model<double> &m, const ShapeId &s) { return bounding_box(m, s, 37); };
    // the bounding boxes include the edge tolerances
    auto near = [](const point<double, 3> &a, const point<double, 3> &b) { return norm(a - b) < 1e-4; };
    // products and placed occurrences, flattened: ASM { BOX, BOX, SUB { CYL } }
    {
        Model<double> m;
        auto r = read_ok(m, "assembly.stp");
        ASSERT_TRUE(std::holds_alternative<CompoundId>(r.root));
        ASSERT_EQ(m.name(r.root), "ASM");
        ASSERT_EQ(r.report.solids, 3u);
        const auto &c = m.compound(std::get<CompoundId>(r.root));
        ASSERT_EQ(c.shapes.size(), 3u);
        // first box moved to (10, 0, 0)
        auto b1 = box_of(m, c.shapes[0]);
        ASSERT_TRUE(near(b1.min, {10., 0., 0.}));
        ASSERT_TRUE(near(b1.max, {12., 3., 4.}));
        ASSERT_EQ(m.name(c.shapes[0]), "BOX");
        // second box turned a quarter about z at (0, 20, 0): (a, b, c) -> (-b, 20 + a, c)
        auto b2 = box_of(m, c.shapes[1]);
        ASSERT_TRUE(near(b2.min, {-3., 20., 0.}));
        ASSERT_TRUE(near(b2.max, {0., 22., 4.}));
        // sub-assembly at (0, 0, 10) holding the cylinder at (5, 5, 0)
        ASSERT_EQ(m.name(c.shapes[2]), "SUB");
        auto b3 = box_of(m, c.shapes[2]);
        ASSERT_TRUE(near(b3.min, {4., 4., 10.}));
        ASSERT_TRUE(near(b3.max, {6., 6., 15.}));
        double v = 0.;
        for (auto so : explore<SolidId>(m, r.root))
            v += signed_volume(m, m.solid(so).outer, 256);
        ASSERT_NEAR(v, 2 * 24. + pi * 5., 1e-2);
        // the part read once is not left in the model besides its instances
        ASSERT_EQ(m.ids<SolidId>().size(), 3u);
    }
    // mapped items
    {
        Model<double> m;
        auto r = read_ok(m, "mapped_items.stp");
        ASSERT_EQ(r.report.solids, 2u);
        const auto &c = m.compound(std::get<CompoundId>(r.root));
        auto b1 = box_of(m, c.shapes[0]);
        ASSERT_TRUE(near(b1.min, {-5., 0., 0.}));
        ASSERT_TRUE(near(b1.max, {-3., 3., 4.}));
        auto b2 = box_of(m, c.shapes[1]); // (a, b, c) -> (5 + c, a, b)
        ASSERT_TRUE(near(b2.min, {5., 0., 0.}));
        ASSERT_TRUE(near(b2.max, {9., 2., 3.}));
        ASSERT_EQ(m.ids<SolidId>().size(), 2u);
    }
}

TEST(tests_step_read, elementary_geometry_stays_analytic)
{
    Model<double> m;
    auto r = read_ok(m, "cylinder.stp");
    std::size_t cylinders = 0, planes = 0, circles = 0, lines = 0;
    for (auto f : explore<FaceId>(m, r.root))
    {
        cylinders += std::dynamic_pointer_cast<CylindricalSurface<double>>(m.face(f).surface) != nullptr;
        planes += std::dynamic_pointer_cast<Plane<double>>(m.face(f).surface) != nullptr;
    }
    for (auto e : explore<EdgeId>(m, r.root))
    {
        circles += std::dynamic_pointer_cast<EllipseCurve<double>>(m.edge(e).curve) != nullptr;
        lines += std::dynamic_pointer_cast<LineCurve<double>>(m.edge(e).curve) != nullptr;
    }
    ASSERT_EQ(cylinders, 1u);
    ASSERT_EQ(planes, 2u);
    ASSERT_EQ(circles, 2u);
    ASSERT_EQ(lines, 1u);
    // the edge parameters are those of the file: a full circle runs over 2 pi
    for (auto e : explore<EdgeId>(m, r.root))
        if (std::dynamic_pointer_cast<EllipseCurve<double>>(m.edge(e).curve))
            ASSERT_NEAR(m.edge(e).u2 - m.edge(e).u1, 2 * pi, 1e-12);
    // B-spline geometry stays B-spline
    Model<double> mb;
    auto rb = read_ok(mb, "bspline_patch.stp");
    const auto patch = mb.face(explore<FaceId>(mb, rb.root)[0]).surface;
    using Rational = BSSurfaceRational<double, 3>;
    ASSERT_TRUE(std::dynamic_pointer_cast<Rational>(patch) != nullptr);
}

TEST(tests_step_read, assembly_provenance)
{
    Model<double> m;
    auto r = read_ok(m, "assembly.stp");
    const auto &c = m.compound(std::get<CompoundId>(r.root));
    const auto i1 = m.instance(c.shapes[0]), i2 = m.instance(c.shapes[1]), isub = m.instance(c.shapes[2]);
    ASSERT_TRUE(i1 && i2 && isub);
    ASSERT_EQ(i1->part, i2->part); // two instances of BOX
    ASSERT_NE(isub->part, i1->part);
    ASSERT_TRUE(m.instance(r.root)->place.is_identity()); // the root assembly
    // placements: BOX at (10, 0, 0); BOX turned a quarter about z at (0, 20, 0)
    ASSERT_LT(norm(i1->place.apply({0., 0., 0.}) - point<double, 3>{10., 0., 0.}), 1e-12);
    ASSERT_LT(norm(i2->place.apply({1., 0., 0.}) - point<double, 3>{0., 21., 0.}), 1e-12);
    // both instances are the same part: their vertices brought back to the part coincide
    auto part_vertices = [&](const ShapeId &s, const InstanceOf<double> &i) {
        std::vector<point<double, 3>> v;
        for (auto x : explore<VertexId>(m, s))
            v.push_back(i.place.inverse().apply(m.vertex(x).pnt));
        std::ranges::sort(v);
        return v;
    };
    const auto v1 = part_vertices(c.shapes[0], *i1), v2 = part_vertices(c.shapes[1], *i2);
    ASSERT_EQ(v1.size(), 8u);
    for (std::size_t k = 0; k < v1.size(); ++k)
        ASSERT_LT(norm(v1[k] - v2[k]), 1e-9);
    // the cylinder inside SUB: an instance of CYL, placed by both occurrences
    const auto cyl = m.compound(std::get<CompoundId>(c.shapes[2])).shapes.front();
    ASSERT_LT(norm(m.instance(cyl)->place.apply({0., 0., 0.}) - point<double, 3>{5., 5., 10.}), 1e-12);
    // a second reading into the same model gets its own part keys
    auto r2 = read_ok(m, "assembly.stp");
    const auto first = m.compound(std::get<CompoundId>(r2.root)).shapes[0];
    ASSERT_NE(m.instance(first)->part, i1->part);
}

namespace
{
    std::string content_of(const std::string &name)
    {
        std::ifstream in(file(name));
        return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    }

    /// The text of a file, instances replaced: {"#86=", "#86=PLANE('',#300);\n#300=..."}.
    std::string edited(const std::string &name, const std::vector<std::pair<std::string, std::string>> &changes)
    {
        auto text = content_of(name);
        for (const auto &[head, line] : changes)
        {
            const auto b = text.find("\n" + head);
            REQUIRE(b != std::string::npos);
            text.replace(b + 1, text.find('\n', b + 1) - b - 1, line);
        }
        return text;
    }

    template <typename Id>
    std::vector<std::uint32_t> indices(const Model<double> &m, const ShapeId &s)
    {
        std::vector<std::uint32_t> r;
        for (auto x : explore<Id>(m, s))
            r.push_back(x.index);
        std::ranges::sort(r);
        return r;
    }

    /// Entities of the model held neither by `root` nor by `refused`.
    std::size_t orphans(const Model<double> &m, const StepReadResult &r)
    {
        std::size_t n = 0;
        auto count = [&]<typename Id>(std::type_identity<Id>) {
            auto held = indices<Id>(m, r.root);
            if (r.report.refused)
                held.append_range(indices<Id>(m, *r.report.refused));
            for (auto x : m.ids<Id>())
                n += std::ranges::find(held, x.index) == held.end();
        };
        count(std::type_identity<VertexId>{});
        count(std::type_identity<EdgeId>{});
        count(std::type_identity<WireId>{});
        count(std::type_identity<FaceId>{});
        count(std::type_identity<ShellId>{});
        count(std::type_identity<SolidId>{});
        count(std::type_identity<CompoundId>{});
        return n;
    }

    /// The shape under `root` is the same in both models: same ids, same entities.
    void same_root(const Model<double> &a, const StepReadResult &ra, const Model<double> &b, const StepReadResult &rb)
    {
        REQUIRE(ra.root == rb.root);
        ASSERT_EQ(indices<CompoundId>(a, ra.root), indices<CompoundId>(b, rb.root));
        ASSERT_EQ(indices<SolidId>(a, ra.root), indices<SolidId>(b, rb.root));
        ASSERT_EQ(indices<ShellId>(a, ra.root), indices<ShellId>(b, rb.root));
        REQUIRE(indices<FaceId>(a, ra.root) == indices<FaceId>(b, rb.root));
        REQUIRE(indices<WireId>(a, ra.root) == indices<WireId>(b, rb.root));
        REQUIRE(indices<EdgeId>(a, ra.root) == indices<EdgeId>(b, rb.root));
        REQUIRE(indices<VertexId>(a, ra.root) == indices<VertexId>(b, rb.root));
        for (auto f : explore<FaceId>(a, ra.root))
        {
            ASSERT_EQ(a.face(f).tol, b.face(f).tol);
            ASSERT_TRUE(a.face(f).wires == b.face(f).wires);
            ASSERT_TRUE(a.face(f).surface->bounds() == b.face(f).surface->bounds());
        }
        for (auto w : explore<WireId>(a, ra.root))
        {
            const auto &ca = a.wire(w).coedges, &cb = b.wire(w).coedges;
            REQUIRE(ca.size() == cb.size());
            for (std::size_t i = 0; i < ca.size(); ++i)
                ASSERT_TRUE(ca[i].edge == cb[i].edge && ca[i].orient == cb[i].orient);
        }
        for (auto e : explore<EdgeId>(a, ra.root))
        {
            const auto &x = a.edge(e), &y = b.edge(e);
            ASSERT_TRUE(x.u1 == y.u1 && x.u2 == y.u2 && x.tol == y.tol && x.v1 == y.v1 && x.v2 == y.v2);
        }
        for (auto v : explore<VertexId>(a, ra.root))
            ASSERT_TRUE(a.vertex(v).pnt == b.vertex(v).pnt && a.vertex(v).tol == b.vertex(v).tol);
    }

    struct KeptReading
    {
        Model<double> m;
        StepReadResult r;

        /// The details of the issue on #id.
        const StepIssueDetail &issue(std::uint64_t id) const
        {
            for (std::size_t i = 0; i < r.report.failed.size(); ++i)
                if (r.report.failed[i].id == id)
                    return r.report.failed_details.at(i);
            for (std::size_t i = 0; i < r.report.unsupported.size(); ++i)
                if (r.report.unsupported[i].id == id)
                    return r.report.unsupported_details.at(i);
            FAIL("no issue on #" << id);
            return r.report.failed_details.front();
        }
        std::size_t edges(const ShapeId &wire) const { return m.wire(std::get<WireId>(wire)).coedges.size(); }
    };

    /// Reads the text without and with `keep_refused`, checks what does not depend on the case, and
    /// returns the reading with the option.
    KeptReading read_kept(const std::string &text)
    {
        Model<double> m;
        auto off = read_step(m, text);
        KeptReading k;
        auto on = read_step(k.m, text, {.keep_refused = true});
        REQUIRE(off.has_value());
        REQUIRE(on.has_value());
        k.r = std::move(*on);
        INFO(dump(k.r.report));

        // the same shape and the same report
        REQUIRE_FALSE(off->report.refused.has_value());
        same_root(m, *off, k.m, k.r);
        const auto &p = off->report, &q = k.r.report;
        ASSERT_TRUE(p.solids == q.solids && p.shells == q.shells && p.faces == q.faces && p.edges == q.edges && p.vertices == q.vertices);
        ASSERT_TRUE(p.max_tolerance == q.max_tolerance && p.raised_tolerances == q.raised_tolerances && p.sense_mismatches == q.sense_mismatches);
        ASSERT_EQ(p.check.entries.size(), q.check.entries.size());
        REQUIRE(p.failed.size() == q.failed.size());
        REQUIRE(p.unsupported.size() == q.unsupported.size());
        REQUIRE(p.failed_details.size() == p.failed.size());
        REQUIRE(q.failed_details.size() == q.failed.size());
        REQUIRE(p.unsupported_details.size() == p.unsupported.size());
        REQUIRE(q.unsupported_details.size() == q.unsupported.size());
        const auto shapes = [](const Model<double> &x, const ShapeId &s) {
            std::vector<ShapeId> all;
            for (auto sh : explore<ShellId>(x, s))
                all.push_back(sh);
            return all;
        };
        for (auto [lp, lq, dp, dq] : {std::tuple{&p.failed, &q.failed, &p.failed_details, &q.failed_details},
                                      std::tuple{&p.unsupported, &q.unsupported, &p.unsupported_details, &q.unsupported_details}})
            for (std::size_t i = 0; i < lp->size(); ++i)
            {
                ASSERT_TRUE((*lp)[i].id == (*lq)[i].id && (*lp)[i].type == (*lq)[i].type && (*lp)[i].message == (*lq)[i].message);
                const auto &x = (*dp)[i], &y = (*dq)[i];
                ASSERT_TRUE(x.code == y.code);
                ASSERT_TRUE(x.surfaces.empty());
                const auto shells = shapes(m, off->root);
                for (const auto &s : x.kept) // without the option: only the shells returned instead of solids
                    ASSERT_TRUE(std::ranges::find(shells, s) != shells.end());
                // with it: in root for these shells, else in `refused`
                std::vector<ShapeId> apart;
                if (k.r.report.refused)
                    apart = k.m.compound(std::get<CompoundId>(*k.r.report.refused)).shapes;
                for (const auto &s : y.kept)
                {
                    const bool in_root = std::ranges::find(x.kept, s) != x.kept.end();
                    ASSERT_NE(in_root, std::ranges::find(apart, s) != apart.end());
                }
            }

        // nothing left behind, nothing kept in the shape read, free wires well formed
        ASSERT_EQ(orphans(k.m, k.r), 0u);
        if (const auto &apart = k.r.report.refused)
        {
            ASSERT_TRUE(explore<SolidId>(k.m, *apart).empty());
            auto none_in_root = [&]<typename Id>(std::type_identity<Id>) {
                const auto in_root = indices<Id>(k.m, k.r.root);
                for (auto x : indices<Id>(k.m, *apart))
                    ASSERT_TRUE(std::ranges::find(in_root, x) == in_root.end());
            };
            none_in_root(std::type_identity<WireId>{});
            none_in_root(std::type_identity<FaceId>{});
            none_in_root(std::type_identity<ShellId>{});
            ASSERT_TRUE(check(k.m, *apart).ok());
            // dropped as the guide says, root is as it was
            Model<double> d = k.m;
            for (auto w : explore<WireId>(d, *apart))
                d.erase(w);
            for (auto sh : explore<ShellId>(d, *apart))
                d.erase(sh);
            for (auto f : explore<FaceId>(d, *apart))
                d.erase(f);
            d.erase(*apart);
            ASSERT_EQ(check(d, k.r.root).entries.size(), q.check.entries.size());
        }

        // strict: the option has no effect
        Model<double> ms;
        const auto s = read_step(ms, text, {.strict = true, .keep_refused = true});
        ASSERT_FALSE(s.has_value());
        ASSERT_TRUE(ms.empty());
        return k;
    }
}

TEST(tests_step_read, keep_refused_edges)
{
    // the line of the edge #26, 0.5 away from its vertices: refused with the two faces that use it, and
    // the solid. The edge is kept free with the tolerance it needs, each face as its three other edges
    const auto k = read_kept(edited("box.stp", {{"#22=", "#22=CARTESIAN_POINT('',(0.,0.5,0.));"}}));
    ASSERT_EQ(k.r.report.failed.size(), 4u);
    const auto &e = k.issue(26);
    ASSERT_TRUE(e.code == BuildErrc::VertexOffCurve);
    ASSERT_NEAR(e.deviation, 0.5, 1e-12);
    ASSERT_EQ(e.kept.size(), 1u);
    const auto edge = std::get<EdgeId>(e.kept[0]);
    ASSERT_EQ(k.m.externalId(edge), 26);
    ASSERT_NEAR(k.m.edge(edge).tol, 0.5005, 1e-12);
    // (its vertices are its own: those of the shape read keep their tolerance)
    const auto vertices = indices<VertexId>(k.m, k.r.root);
    ASSERT_TRUE(std::ranges::find(vertices, k.m.edge(edge).v1.index) == vertices.end());
    for (std::uint64_t id : {117u, 141u})
    {
        const auto &f = k.issue(id);
        ASSERT_TRUE(std::isnan(f.deviation));
        ASSERT_EQ(f.kept.size(), 1u);
        ASSERT_EQ(k.edges(f.kept[0]), 3u);
        ASSERT_FALSE(k.m.wire(std::get<WireId>(f.kept[0])).closed);
        ASSERT_EQ(k.m.externalId(f.kept[0]), static_cast<std::int64_t>(id));
        ASSERT_EQ(f.surfaces.size(), 1u);
    }
    // the edges of the wires are those of the faces next to them
    const auto edges = indices<EdgeId>(k.m, k.r.root);
    for (auto x : indices<EdgeId>(k.m, k.issue(141).kept[0]))
        ASSERT_TRUE(std::ranges::find(edges, x) != edges.end());

    // vertices against the sense of the curve: the edge between them all the same
    const auto s = read_kept(edited("box.stp", {{"#26=", "#26=EDGE_CURVE('',#7,#9,#25,.F.);"}}));
    ASSERT_TRUE(std::isnan(s.issue(26).deviation));
    ASSERT_EQ(s.issue(26).kept.size(), 1u);
    const auto back = std::get<EdgeId>(s.issue(26).kept[0]);
    ASSERT_LT(distance(s.m.vertex(s.m.edge(back).v1).pnt, point<double, 3>{0., 0., 0.}), 1e-12);
    ASSERT_LT(distance(edge_point(s.m, back, s.m.edge(back).u2), point<double, 3>{2., 0., 0.}), 1e-12);

    // a curve that is not supported: the report only
    const auto u = read_kept(edited("box.stp", {{"#25=", "#25=HYPERBOLA('',#22,1.,1.);"}}));
    ASSERT_TRUE(u.issue(26).kept.empty());
    ASSERT_TRUE(u.issue(26).code == BuildErrc::UnsupportedEntity);
    ASSERT_EQ(u.edges(u.issue(141).kept.at(0)), 3u);
}

TEST(tests_step_read, keep_refused_faces)
{
    // no seam can be made: a cylinder bounded by one circle only
    {
        const auto k = read_kept(edited("band_cylinder.stp", {{"#33=", "#33=ADVANCED_FACE('',(#24),#32,.T.);"}}));
        const auto &f = k.issue(33);
        ASSERT_EQ(f.kept.size(), 1u);
        ASSERT_TRUE(k.m.wire(std::get<WireId>(f.kept[0])).closed);
    }
    // a loop whose edges are not in order: a wire for each chain
    {
        const auto k = read_kept(edited("box.stp", {{"#151=", "#151=EDGE_LOOP('',(#147,#149,#148,#150));"}}));
        const auto &f = k.issue(153);
        ASSERT_TRUE(f.code == BuildErrc::Disconnected);
        std::size_t n = 0;
        for (const auto &w : f.kept)
            n += k.edges(w);
        ASSERT_EQ(n, 4u);
        ASSERT_EQ(f.kept.size(), 3u); // (the last edge meets the first one)
        ASSERT_EQ(f.surfaces.size(), 1u);
    }
    // edges off their surface: the distance measured, the loop whole, the surface on its box
    {
        const auto k = read_kept(edited("box.stp", {{"#142=", "#142=CARTESIAN_POINT('',(0.,0.,4.5));"}}));
        const auto &f = k.issue(153);
        ASSERT_TRUE(f.code == BuildErrc::EdgeOffSurface);
        ASSERT_NEAR(f.deviation, 0.5, 1e-12);
        ASSERT_EQ(f.kept.size(), 1u);
        const auto w = std::get<WireId>(f.kept[0]);
        ASSERT_TRUE(k.m.wire(w).closed);
        ASSERT_EQ(k.m.wire(w).coedges.size(), 4u);
        ASSERT_EQ(k.m.name(w), "TOP");
        ASSERT_EQ(f.surfaces.size(), 1u);
        const auto [u1, u2, v1, v2] = f.surfaces[0]->bounds();
        ASSERT_NEAR((*f.surfaces[0])(u1, v1)[2], 4.5, 1e-12);
        ASSERT_GE(u2 - u1, 2.);
        ASSERT_LE(u2 - u1, 3.);
        ASSERT_GE(v2 - v1, 3.);
        ASSERT_LE(v2 - v1, 4.);

        // what is kept repairs the solid: a plane through the wire, the shell closed by the edges shared
        auto m = k.m;
        const auto z = unwrap(make_vertex(m, {0., 0., 0.})); // (a model still usable)
        m.erase(z);
        std::array<point<double, 3>, 2> ends{point<double, 3>{0., 0., 4.}, point<double, 3>{2., 3., 4.}};
        auto top = std::make_shared<BSSurface<double, 3>>(
            points_vector<double, 3>{ends[0], {2., 0., 4.}, {0., 3., 4.}, ends[1]}, std::vector<double>{0., 0., 1., 1.}, std::vector<double>{0., 0., 1., 1.}, 1, 1);
        auto face = unwrap(make_face_use(m, top, w));
        auto shell = m.shell(std::get<ShellId>(k.r.root));
        shell.faces.push_back(face);
        const auto so = make_solid(m, m.add(std::move(shell)));
        ASSERT_TRUE(so.has_value());
        ASSERT_NEAR(volume(m, *so), 24., 1e-9);
    }
    // a hole outside of its face
    {
        const auto k = read_kept(edited("plate_inch.stp", {{"#53=", "#53=FACE_BOUND('',#49,.F.);"}, {"#50=", "#50=FACE_OUTER_BOUND('',#52,.T.);"}}));
        const auto &f = k.issue(59);
        ASSERT_TRUE(f.code == BuildErrc::HoleOutsideOuter);
        ASSERT_EQ(f.kept.size(), 2u);
        ASSERT_EQ(f.surfaces.size(), 1u);
        ASSERT_EQ(k.r.report.faces, 0u);
    }
}

TEST(tests_step_read, keep_refused_unsupported)
{
    // a surface that is not supported: the edges, without surface; the entity itself keeps nothing
    {
        const auto k = read_kept(content_of("box_unsupported_face.stp"));
        ASSERT_EQ(k.r.report.unsupported.size(), 1u);
        ASSERT_TRUE(k.r.report.unsupported_details[0].kept.empty());
        const auto &f = k.r.report.failed_details[0];
        ASSERT_TRUE(f.code == BuildErrc::UnsupportedEntity);
        ASSERT_EQ(f.kept.size(), 1u);
        ASSERT_TRUE(k.m.wire(std::get<WireId>(f.kept[0])).closed);
        ASSERT_TRUE(f.surfaces.empty());
    }
    // a type of face that is not supported, with the attributes of a face_surface
    {
        const auto k = read_kept(edited("box.stp", {{"#153=", "#153=OTHER_FACE('TOP',(#152),#146,.T.);"}}));
        ASSERT_EQ(k.r.report.failed.size(), 1u);
        const auto &f = k.r.report.unsupported_details.at(0);
        ASSERT_EQ(f.kept.size(), 1u);
        ASSERT_EQ(k.edges(f.kept[0]), 4u);
        ASSERT_EQ(f.surfaces.size(), 1u);
    }
    // the only face of a file on a surface not supported: its edges, not read with the shape, are read
    // for the option; two of them share no edge with the shape
    {
        const auto k = read_kept(edited("plate_inch.stp", {{"#59=", "#59=ADVANCED_FACE('PLATE',(#50,#53),#300,.T.);\n#300=SURFACE_REPLICA('',#58,$);"}}));
        const auto &f = k.r.report.failed_details.at(0);
        ASSERT_EQ(f.kept.size(), 2u);
        ASSERT_EQ(k.edges(f.kept[0]), 4u);
        ASSERT_EQ(explore<EdgeId>(k.m, *k.r.report.refused).size(), 5u);
        ASSERT_EQ(k.r.report.edges, 0u);
    }
}

TEST(tests_step_read, keep_refused_solids)
{
    // a shell that is not orientable, returned instead of its solid: the issue gives it, with or
    // without the option (read_kept), and there is nothing apart
    {
        const auto k = read_kept(edited("box.stp", {{"#153=", "#153=ADVANCED_FACE('TOP',(#152),#146,.F.);"}}));
        const auto &s = k.issue(155);
        ASSERT_TRUE(s.code == BuildErrc::ShellNotOrientable);
        ASSERT_EQ(s.kept.size(), 1u);
        ASSERT_TRUE(s.kept[0] == k.r.root);
        ASSERT_FALSE(k.r.report.refused.has_value());
    }
    // a solid with a void whose outer shell misses a face: the shell of the void apart
    {
        const auto text = edited("assembly.stp", {{"#159=", "#159=BREP_WITH_VOIDS('',#158,(#227));"}, {"#157=", "#157=OTHER_FACE('',(#156),#150,.T.);"}});
        const auto k = read_kept(text);
        const auto &s = k.issue(159);
        ASSERT_EQ(s.kept.size(), 4u); // two places, the outer shell and the void in each
        ASSERT_EQ(k.m.shell(std::get<ShellId>(s.kept[0])).faces.size(), 5u);
        ASSERT_EQ(k.m.shell(std::get<ShellId>(s.kept[1])).faces.size(), 3u);
        ASSERT_EQ(explore<ShellId>(k.m, *k.r.report.refused).size(), 2u);
    }
    // an open void with faces of its own, which make_solid refuses: the outer shell returned in root,
    // the void apart with its faces, nothing shared
    {
        const auto k = read_kept(edited("assembly.stp", {{"#159=", "#159=BREP_WITH_VOIDS('',#158,(#227));"}, {"#227=", "#227=OPEN_SHELL('',(#208,#217));"}}));
        const auto &s = k.issue(159);
        ASSERT_EQ(s.kept.size(), 4u); // two places, the outer shell (in root) and the void (apart) in each
        REQUIRE(k.r.report.refused.has_value());
        ASSERT_EQ(explore<ShellId>(k.m, *k.r.report.refused).size(), 2u);
        ASSERT_EQ(explore<FaceId>(k.m, *k.r.report.refused).size(), 4u);
    }
    // malformed: the void is the outer shell, or takes its faces. root holds them: nothing apart
    for (const auto *voids : {"#159=BREP_WITH_VOIDS('',#158,(#158));", "#159=BREP_WITH_VOIDS('',#158,(#905));\n#905=CLOSED_SHELL('',(#97,#109));"})
    {
        INFO(voids);
        const auto k = read_kept(edited("assembly.stp", {{"#159=", voids}}));
        const auto &s = k.issue(159);
        ASSERT_EQ(s.kept.size(), 2u); // the outer shell at each place, in root
        ASSERT_FALSE(k.r.report.refused.has_value());
    }
}

TEST(tests_step_read, keep_refused_in_an_assembly)
{
    // a part placed twice with a face refused: the entities kept are at each of its places, on the
    // edges of the shell there
    const auto k = read_kept(edited("assembly.stp", {{"#157=", "#157=ADVANCED_FACE('',(#156),#900,.T.);\n#900=PLANE('',#901);\n#901=AXIS2_PLACEMENT_3D('',#902,#903,#904);\n"
                                                               "#902=CARTESIAN_POINT('',(0.,0.,4.5));\n#903=DIRECTION('',(0.,0.,1.));\n#904=DIRECTION('',(1.,0.,0.));"}}));
    const auto &f = k.issue(157);
    ASSERT_EQ(f.kept.size(), 2u);
    ASSERT_EQ(f.surfaces.size(), 2u);
    const auto &s = k.issue(159);
    ASSERT_EQ(s.kept.size(), 2u);
    // the boxes (2 x 3 x 4) at (10, 0, 0), and turned a quarter about z at (0, 20, 0)
    const std::array<point<double, 3>, 2> centres{point<double, 3>{11., 1.5, 4.}, point<double, 3>{-1.5, 21., 4.}};
    for (std::size_t i = 0; i < 2; ++i)
    {
        const auto b = bounding_box(k.m, f.kept[i]);
        ASSERT_LT(distance(0.5 * (b.min + b.max), centres[i]), 1e-6);
        const auto [u1, u2, v1, v2] = f.surfaces[i]->bounds();
        const auto c = (*f.surfaces[i])(0.5 * (u1 + u2), 0.5 * (v1 + v2));
        ASSERT_LT(distance(c, centres[i] + point<double, 3>{0., 0., 0.5}), 1e-6);
        const auto shell = indices<EdgeId>(k.m, s.kept[i]);
        for (auto e : indices<EdgeId>(k.m, f.kept[i]))
            ASSERT_TRUE(std::ranges::find(shell, e) != shell.end());
    }
}

TEST(tests_step_read, without_keep_refused)
{
    // files read whole: nothing kept, the option leaves the model as it is without it
    for (const char *name : {"box.stp", "assembly.stp", "mapped_items.stp", "band_with_hole.stp", "sphere_cut_through_poles.stp"})
    {
        INFO(name);
        Model<double> a, b;
        const auto ra = read_ok(a, name);
        const auto rb = read_ok(b, name, {.keep_refused = true});
        ASSERT_FALSE(rb.report.refused.has_value());
        same_root(a, ra, b, rb);
    }
    // a refusal without the option: the entities of the model counted as before the option existed
    Model<double> m;
    const auto r = read_step(m, edited("box.stp", {{"#22=", "#22=CARTESIAN_POINT('',(0.,0.5,0.));"}}));
    REQUIRE(r.has_value());
    ASSERT_EQ(m.ids<VertexId>().size(), 8u);
    ASSERT_EQ(m.ids<EdgeId>().size(), 11u);
    ASSERT_EQ(m.ids<WireId>().size(), 4u);
    ASSERT_EQ(m.ids<FaceId>().size(), 4u);
    ASSERT_EQ(m.ids<ShellId>().size(), 1u);
    ASSERT_TRUE(m.ids<CompoundId>().empty());

    // entities already in the model are not touched
    Model<double> n;
    const auto v = unwrap(make_vertex(n, {1., 2., 3.}));
    REQUIRE(read_step(n, content_of("box_unsupported_face.stp"), {.keep_refused = true}).has_value());
    ASSERT_TRUE(n.alive(v));
}

TEST(tests_step_read, keep_refused_strict)
{
    // the box with a void, a copy of itself scaled by 1/4 inside it, written as an oriented shell (the
    // shell under it is left outside root): strict reads it, and the option changes nothing, the
    // entities of the model included
    std::string text = content_of("box.stp"), inner;
    const std::regex ref{R"(#(\d+))"}, point{R"(\(([-0-9.eE+]+),([-0-9.eE+]+),([-0-9.eE+]+)\))"};
    std::istringstream lines{text};
    for (std::string line; std::getline(lines, line);)
    {
        auto id = [](const std::string &n) { return std::stoi(n); };
        std::smatch head;
        if (!std::regex_search(line, head, ref) || head.position(0) != 0 || id(head[1]) < 6 || id(head[1]) > 154)
            continue;
        std::string out;
        auto at = line.cbegin();
        for (std::sregex_iterator it{line.begin(), line.end(), ref}, end; it != end; ++it)
        {
            out.append(at, line.cbegin() + it->position(0));
            const int n = id((*it)[1]);
            out += "#" + std::to_string(n >= 6 && n <= 154 ? n + 1000 : n);
            at = line.cbegin() + it->position(0) + it->length(0);
        }
        out.append(at, line.cend());
        if (out.find("CARTESIAN_POINT") != std::string::npos)
        {
            std::smatch c;
            REQUIRE(std::regex_search(out, c, point));
            auto scaled = [&](int i) { return std::to_string(0.25 * std::stod(c[i]) + 0.5); };
            out = c.prefix().str() + "(" + scaled(1) + "," + scaled(2) + "," + scaled(3) + ")" + c.suffix().str();
        }
        inner += out + "\n";
    }
    text = edited("box.stp", {{"#155=", "#155=BREP_WITH_VOIDS('',#154,(#2000));\n#2000=ORIENTED_CLOSED_SHELL('',*,#1154,.F.);\n" + inner}});
    Model<double> a, b;
    const auto ra = read_step(a, text, {.strict = true});
    const auto rb = read_step(b, text, {.strict = true, .keep_refused = true});
    REQUIRE(ra.has_value());
    REQUIRE(rb.has_value());
    ASSERT_EQ(ra->report.shells, 2u);
    ASSERT_TRUE(ra->report.failed.empty());
    same_root(a, *ra, b, *rb);
    ASSERT_FALSE(rb->report.refused.has_value());
    ASSERT_EQ(a.ids<ShellId>().size(), 3u); // the shell under the oriented one, as without the option
    auto ids = [](const Model<double> &m) {
        return std::array{m.ids<VertexId>().size(), m.ids<EdgeId>().size(), m.ids<WireId>().size(), m.ids<FaceId>().size(),
                          m.ids<ShellId>().size(),  m.ids<SolidId>().size(), m.ids<CompoundId>().size()};
    };
    ASSERT_EQ(ids(a), ids(b));
}

TEST(tests_step_read, api_of_the_previous_release)
{
    // what compiled before the option still compiles: the result and an issue decomposed, built by
    // position and by designation
    Model<double> m;
    const auto r = read_step(m, edited("box.stp", {{"#142=", "#142=CARTESIAN_POINT('',(0.,0.,4.5));"}}));
    REQUIRE(r.has_value());
    const auto [root, report] = *r;
    ASSERT_EQ(report.failed.size(), 2u);
    for (const auto &[id, type, message] : report.failed)
        ASSERT_FALSE(type.empty() || message.empty() || id == 0u);
    const StepReadResult by_position{root, report}, designated{.root = root, .report = report};
    ASSERT_TRUE(by_position.root == r->root && designated.report.faces == r->report.faces);
    const StepIssue issue{1u, "ADVANCED_FACE", "cause"}, named{.id = 1u, .type = "ADVANCED_FACE", .message = "cause"};
    ASSERT_TRUE(issue.id == named.id && issue.type == named.type && issue.message == named.message);
    const StepReadOptions options{std::nullopt, true}, named_options{.strict = true, .max_tolerance = 1e-3};
    ASSERT_TRUE(options.strict && named_options.strict && !options.keep_refused);
}

TEST(tests_step_read, keep_refused_offset_that_folds)
{
    // the cap on the offset of a dome that folds inside it: its loop kept apart, and its offset surface
    // in the report, bounded by the box of the loop, where it folds
    const auto k = read_kept(offset_faces);
    ASSERT_EQ(k.r.report.failed.size(), 1u);
    const auto &f = k.r.report.failed_details.front();
    ASSERT_EQ(f.kept.size(), 1u);
    ASSERT_TRUE(k.m.wire(std::get<WireId>(f.kept[0])).closed);
    ASSERT_EQ(f.surfaces.size(), 1u);
    ASSERT_TRUE(dynamic_cast<const OffsetSurface<double> *>(f.surfaces[0].get()) != nullptr);
}
