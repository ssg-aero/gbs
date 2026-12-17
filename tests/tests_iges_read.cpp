#include <doctest_gtest.hpp>
#ifdef GBS_USE_MODULES
    import vecop;
#endif
#include <gbs-io/iges/reader.h>
#include <gbs-io/iges.h>
#include <gbs-io/iges_brep.h>
#include "tests_brep_geom.h"

#include <cmath>
#include <filesystem>
#include <numbers>
#include <sstream>
#include <string>

using namespace gbs;
using namespace gbs::iges;
using gbs::operator-;
using gbs::operator+;
using gbs::operator*;

namespace
{
    using namespace brep_tests;
    constexpr double tol = 1e-12;
    using BSC3 = BSCurve<double, 3>;
    using BSCR3 = BSCurveRational<double, 3>;
    using BSS3 = BSSurface<double, 3>;
    using BSSR3 = BSSurfaceRational<double, 3>;

    std::string in_file(const std::string &name) { return std::string(GBS_TESTS_IN_DIR) + "/iges/" + name; }
    std::string tmp_file(const std::string &name) { return (std::filesystem::temp_directory_path() / name).string(); }

    std::string dump(const IgesReadReport &rep)
    {
        std::ostringstream os;
        for (const auto &i : rep.unsupported)
            os << "unsupported DE " << i.de << " type " << i.type << ": " << i.message << "\n";
        for (const auto &i : rep.failed)
            os << "failed DE " << i.de << " type " << i.type << ": " << i.message << "\n";
        for (const auto &i : rep.notes)
            os << "note DE " << i.de << " type " << i.type << ": " << i.message << "\n";
        for (const auto &w : rep.warnings)
            os << "warning " << to_string(w) << "\n";
        return os.str();
    }

    IgesReadResult read_ok(const std::string &file, IgesReadOptions o = {})
    {
        auto r = read_iges_file(file, o);
        if (!r)
            FAIL("read error: " << to_string(r.error()));
        return std::move(*r);
    }

    void expect_near(const point<double, 3> &a, const point<double, 3> &b, double t = tol)
    {
        EXPECT_NEAR(a[0], b[0], t);
        EXPECT_NEAR(a[1], b[1], t);
        EXPECT_NEAR(a[2], b[2], t);
    }

    const IgesCurve &labelled(const IgesReadResult &r, const std::string &label)
    {
        for (const auto &c : r.curves)
            if (c.source.label == label)
                return c;
        FAIL("no curve labelled " << label);
        throw 0;
    }

    SolidId box_solid(Model<T> &m)
    {
        auto r = unwrap(sew(m, box_faces(m)));
        return unwrap(make_solid(m, r.shells.front()));
    }

    std::size_t segments(const std::optional<IgesBoundary> &b, bool model_space)
    {
        return b ? (model_space ? b->model_space.size() : b->parameter_space.size()) : 0;
    }

    // the boundary curves of a trimmed surface: model space curves and parameter space curves on the surface agree
    void check_boundary(const IgesTrimmedSurface &t, const IgesBoundary &b, double tolerance)
    {
        ASSERT_EQ(b.model_space.size(), b.parameter_space.size());
        for (std::size_t k = 0; k < b.model_space.size(); ++k)
        {
            const auto &c3 = *b.model_space[k];
            const auto &c2 = *b.parameter_space[k];
            for (double s : {0., 0.25, 0.5, 0.75, 1.})
            {
                const auto [a3, b3] = c3.bounds();
                const auto [a2, b2] = c2.bounds();
                const auto uv = c2.value(a2 + s * (b2 - a2));
                const auto p = t.surface->value(uv[0], uv[1]);
                EXPECT_LE(distance(p, c3.value(a3 + s * (b3 - a3))), tolerance);
            }
        }
    }
}

TEST(tests_iges_read, nurbs_curves_file)
{
    const auto r = read_ok(in_file("nurbs_curves.igs"));
    ASSERT_EQ(r.curves.size(), 4u) << dump(r.report);
    EXPECT_TRUE(r.report.failed.empty());
    EXPECT_TRUE(r.report.warnings.empty()) << dump(r.report);
    EXPECT_EQ(r.report.length_unit, "MM");
    EXPECT_EQ(r.report.global.file_name, "nurbs_curves.igs");
    EXPECT_NE(dynamic_cast<const BSC3 *>(labelled(r, "BEZIER").curve.get()), nullptr);
    const auto &qc = *labelled(r, "QCIRCLE").curve;
    for (double t : {0., 0.2, 0.5, 0.9, 1.})
        EXPECT_NEAR(norm(qc.value(t)), 2., tol);
    EXPECT_EQ(labelled(r, "UNIFORM").curve->bounds(), (std::array<double, 2>{3., 4.}));
    EXPECT_EQ(labelled(r, "PART").curve->bounds(), (std::array<double, 2>{0.25, 0.75}));
    expect_near(labelled(r, "PART").curve->value(0.5), labelled(r, "BEZIER").curve->value(0.5));
}

TEST(tests_iges_read, surfaces_files)
{
    const auto s = read_ok(in_file("nurbs_surface.igs"));
    ASSERT_EQ(s.surfaces.size(), 1u) << dump(s.report);
    const auto &cyl = *s.surfaces[0].surface;
    EXPECT_NE(dynamic_cast<const BSSR3 *>(&cyl), nullptr);
    for (double u : {0., 0.3, 0.6, 1.})
        for (double v : {0., 1., 2.})
        {
            const auto p = cyl.value(u, v);
            EXPECT_NEAR(std::hypot(p[0], p[1]), 1., tol);
            EXPECT_NEAR(p[2], v, tol);
        }
    const auto rt = read_ok(in_file("revolution_tabcyl.igs"));
    ASSERT_EQ(rt.surfaces.size(), 2u) << dump(rt.report);
    EXPECT_TRUE(rt.curves.empty()); // the axis, generatrix and directrix are dependent
    EXPECT_EQ(rt.surfaces[0].source.label, "REV");
    const auto [u1, u2, v1, v2] = rt.surfaces[0].surface->bounds();
    EXPECT_NEAR(v2 - v1, 2. * std::numbers::pi, tol);
    const auto rs = read_ok(in_file("ruled.igs"));
    ASSERT_EQ(rs.surfaces.size(), 1u) << dump(rs.report);
    expect_near(rs.surfaces[0].surface->value(0., 1.), {0., 1., 1.});
}

TEST(tests_iges_read, curves_files)
{
    const auto r = read_ok(in_file("line_arc_composite.igs"));
    ASSERT_EQ(r.curves.size(), 3u) << dump(r.report);
    const auto &arc = *labelled(r, "ARC").curve;
    expect_near(arc.value(arc.bounds()[0]), {2., 0., 1.5});
    expect_near(arc.value(arc.bounds()[1]), {0., 2., 1.5});
    const auto &path = *labelled(r, "PATH").curve;
    expect_near(path.value(path.bounds()[1]), {2., 3., 0.});
    const auto t = read_ok(in_file("transform.igs"));
    ASSERT_EQ(t.points.size(), 1u) << dump(t.report);
    expect_near(t.points[0].p, {1., 1., 5.});
    ASSERT_EQ(t.curves.size(), 1u);
    expect_near(t.curves[0].curve->value(t.curves[0].curve->bounds()[0]), {1., 1., 5.});
    const auto s = read_ok(in_file("spline112.igs"));
    ASSERT_EQ(s.curves.size(), 1u) << dump(s.report);
    expect_near(s.curves[0].curve->value(2.), {49., 2., 8.}, 1e-11);
}

TEST(tests_iges_read, trimmed_file)
{
    const auto r = read_ok(in_file("trimmed.igs"));
    ASSERT_EQ(r.trimmed_surfaces.size(), 2u) << dump(r.report);
    EXPECT_TRUE(r.curves.empty());
    EXPECT_TRUE(r.surfaces.empty());
    const auto &face = r.trimmed_surfaces[0];
    EXPECT_EQ(face.source.label, "FACE");
    ASSERT_TRUE(face.outer.has_value());
    EXPECT_EQ(segments(face.outer, true), 4u);
    check_boundary(face, *face.outer, tol);
    ASSERT_EQ(face.holes.size(), 1u);
    EXPECT_EQ(face.holes[0].model_space.size(), 3u);
    EXPECT_FALSE(r.trimmed_surfaces[1].outer.has_value());
}

TEST(tests_iges_read, units_files)
{
    for (const auto *name : {"units_inch.igs", "units_named.igs"})
    {
        INFO(name);
        const auto r = read_ok(in_file(name));
        EXPECT_DOUBLE_EQ(r.report.length_factor, 25.4);
        ASSERT_EQ(r.curves.size(), 1u);
        expect_near(r.curves[0].curve->value(1.), {25.4, 50.8, 76.2}, 1e-11);
        ASSERT_EQ(r.points.size(), 1u);
        expect_near(r.points[0].p, {25.4, 25.4, 25.4}, 1e-11);
        const auto in = read_ok(in_file(name), {.target_unit_mm = 25.4});
        expect_near(in.points[0].p, {1., 1., 1.}, 1e-15);
    }
}

TEST(tests_iges_read, unsupported_file)
{
    const auto r = read_ok(in_file("unsupported.igs"));
    ASSERT_EQ(r.points.size(), 1u);
    ASSERT_EQ(r.report.unsupported.size(), 3u) << dump(r.report);
    EXPECT_EQ(r.report.unsupported[0].type, 186);
    EXPECT_EQ(r.report.unsupported[1].type, 308);
    EXPECT_EQ(r.report.unsupported[2].type, 999);
    EXPECT_EQ(r.report.ignored.size(), 3u);
    EXPECT_TRUE(r.report.failed.empty());
    EXPECT_EQ(r.report.entities, 7u);
    // strict: unsupported types are reported, not fatal
    EXPECT_TRUE(read_iges_file(in_file("unsupported.igs"), {.strict = true}).has_value());
}

TEST(tests_iges_read, custom_delimiters_and_line_ends)
{
    const auto r = read_ok(in_file("custom_delims.igs"));
    ASSERT_EQ(r.curves.size(), 1u) << dump(r.report);
    expect_near(r.curves[0].curve->value(1.), {1e-3, 2.5e-7, 1.}, 1e-15);
    ASSERT_EQ(r.points.size(), 1u);
    EXPECT_EQ(r.points[0].source.name, "a;b/c");
    const auto c = read_ok(in_file("crlf.igs"));
    EXPECT_EQ(c.curves.size(), 1u);
    EXPECT_TRUE(c.report.warnings.empty()) << dump(c.report);
}

TEST(tests_iges_read, missing_file)
{
    const auto r = read_iges_file(in_file("no_such_file.igs"));
    ASSERT_FALSE(r.has_value());
    EXPECT_NE(r.error().message.find("cannot open"), std::string::npos);
}

TEST(tests_iges_read, round_trip_of_the_writer)
{
    // curves and surfaces written by gbs-io/iges.h (libIGES), read back
    const auto c3 = build_segment<double, 3>({0., 0., 0.}, {1., 2., 3.});
    const auto c2 = BSCurve<double, 2>{points_vector<double, 2>{{0., 0.}, {1., 1.}, {2., 0.}}, std::vector<double>{0., 0., 0., 2., 2., 2.}, 2};
    const auto circle = build_circle<double, 3>(3.);
    const auto plane = BSS3{points_vector<double, 3>{{0., 0., 0.}, {2., 0., 0.}, {0., 1., 0.}, {2., 1., 1.}}, std::vector<double>{0., 0., 1., 1.}, std::vector<double>{0., 0., 1., 1.}, 1, 1};
    const auto cyl = std::dynamic_pointer_cast<BSSR3>(nurbs_cylinder(2.));
    const auto rev = std::dynamic_pointer_cast<SurfaceOfRevolution<double>>(revolution(2.));
    IgesWriter<double> w;
    w.add_geometry(c3, "C3");
    w.add_geometry(c2, "C2");
    w.add_geometry(circle, "CIRCLE");
    w.add_geometry(plane, "PLANE");
    w.add_geometry(*cyl, "CYL");
    w.add_geometry(*rev, "REV");
    const auto file = tmp_file("gbs_iges_read_round_trip.igs");
    w.write(file);
    const auto r = read_ok(file);
    std::filesystem::remove(file);
    EXPECT_TRUE(r.report.failed.empty()) << dump(r.report);
    EXPECT_TRUE(r.report.unsupported.empty()) << dump(r.report);
    // libIGES writes the reals with the digits of the resolution of the file (1e-8) and 4 more (FormatPDREal):
    // about 13 significant digits
    constexpr double ftol = 1e-9;
    // the axis and the generatrix of the 120 are dependent: read through it only
    ASSERT_EQ(r.curves.size(), 3u) << dump(r.report);
    ASSERT_EQ(r.surfaces.size(), 3u) << dump(r.report);
    for (double s : {0., 0.3, 1.})
        expect_near(labelled(r, "C3").curve->value(s), c3.value(s), ftol);
    const auto &rc2 = *labelled(r, "C2").curve;
    EXPECT_NEAR(rc2.bounds()[1], c2.bounds()[1], ftol);
    for (double s : {0., 0.7, 2.})
        expect_near(rc2.value(s), {c2.value(s)[0], c2.value(s)[1], 0.}, ftol);
    const auto &rcircle = *labelled(r, "CIRCLE").curve;
    EXPECT_NE(dynamic_cast<const BSCR3 *>(&rcircle), nullptr);
    EXPECT_NEAR(rcircle.bounds()[1], circle.bounds()[1], ftol);
    for (double s : {0., 0.1, 0.45, 0.8})
        expect_near(rcircle.value(s), circle.value(s), ftol);
    for (const auto &[label, ref] : {std::pair<std::string, const Surface<double, 3> *>{"PLANE", &plane}, {"CYL", cyl.get()}})
    {
        INFO(label);
        const auto it = std::ranges::find_if(r.surfaces, [&](const auto &s) { return s.source.label == label; });
        ASSERT_NE(it, r.surfaces.end());
        const auto [u1, u2, v1, v2] = ref->bounds();
        const auto b = it->surface->bounds();
        EXPECT_NEAR(b[1], u2, ftol);
        EXPECT_NEAR(b[3], v2, ftol);
        for (double u : {0., 0.4, 1.})
            for (double v : {0., 0.6, 1.})
                expect_near(it->surface->value(u1 + u * (u2 - u1), v1 + v * (v2 - v1)), ref->value(u1 + u * (u2 - u1), v1 + v * (v2 - v1)), ftol);
    }
    // the surface of revolution: u along the generatrix, v the angle, in IGES (120) as in gbs::SurfaceOfRevolution
    const auto it = std::ranges::find_if(r.surfaces, [](const auto &s) { return s.source.type == 120; });
    ASSERT_NE(it, r.surfaces.end());
    const auto [p1, p2, a1, a2] = rev->bounds();
    const auto [g1, g2, b1, b2] = it->surface->bounds();
    EXPECT_NEAR(g1, p1, ftol);
    EXPECT_NEAR(g2, p2, ftol);
    EXPECT_NEAR(b1, a1, ftol);
    EXPECT_NEAR(b2, a2, ftol);
    for (double s : {0., 0.5, 1.})
        for (double a : {0., 0.5, 1., 2.}) // the angle at the knots of the arcs only; the points on the circles anywhere
        {
            const auto p = it->surface->value(p1 + s * (p2 - p1), a);
            const auto q = rev->value(p1 + s * (p2 - p1), a);
            EXPECT_NEAR(std::hypot(p[0], p[1]), std::hypot(q[0], q[1]), ftol);
            EXPECT_NEAR(p[2], q[2], ftol);
        }
    expect_near(it->surface->value(p1, a1), rev->value(p1, a1), ftol);
    expect_near(it->surface->value(p2, a2), rev->value(p2, a2), ftol);
}

TEST(tests_iges_read, brep_box)
{
    Model<T> m;
    auto so = box_solid(m);
    const auto faces = explore<FaceId>(m, so);
    m.setName(faces[0], "pressure_side_0001");
    m.setName(faces[2], "LID");
    IgesWriter<T> w;
    const auto rep = add_brep(w, m, so, "box");
    const auto file = tmp_file("gbs_iges_read_box.igs");
    w.write(file);
    const auto r = read_ok(file);
    std::filesystem::remove(file);
    EXPECT_TRUE(r.report.failed.empty()) << dump(r.report);
    EXPECT_TRUE(r.report.unsupported.empty()) << dump(r.report);
    ASSERT_EQ(r.trimmed_surfaces.size(), rep.faces);
    EXPECT_TRUE(r.curves.empty());
    EXPECT_TRUE(r.surfaces.empty());
    int lid = 0, long_name = 0;
    for (const auto &t : r.trimmed_surfaces)
    {
        ASSERT_TRUE(t.outer.has_value());
        EXPECT_TRUE(t.holes.empty());
        EXPECT_EQ(segments(t.outer, true), 4u);
        EXPECT_EQ(segments(t.outer, false), 4u);
        EXPECT_TRUE(t.parameter_space_exact);
        check_boundary(t, *t.outer, IgesExportOptions<T>{}.approx_tol);
        lid += t.source.label == "LID";
        long_name += t.source.name == "pressure_side_0001";
        for (const auto &c : t.outer->model_space) // on the unit box
        {
            const auto p = c->value(c->bounds()[0]);
            for (auto x : p)
                EXPECT_TRUE(std::abs(x) < 1e-9 || std::abs(x - 1.) < 1e-9);
        }
    }
    EXPECT_EQ(lid, 1);
    EXPECT_EQ(long_name, 1);
    EXPECT_GE(r.report.ignored.at(406), 1u);
}

TEST(tests_iges_read, brep_curved_and_trimmed_faces)
{
    Model<T> m;
    auto sphere_face = unwrap(make_face(m, sphere(1.)));
    auto cyl_face = unwrap(make_face(m, nurbs_cylinder()));
    auto seg = [](point<T, 2> a, point<T, 2> b) -> std::shared_ptr<Curve<T, 2>> { return std::make_shared<BSCurve<T, 2>>(build_segment<T, 2>(a, b)); };
    auto holed = unwrap(make_face(m, quad({-2., -2., 0.}, {2., -2., 0.}, {-2., 2., 0.}, {2., 2., 0.}),
                                  std::vector{seg({0.1, 0.1}, {0.9, 0.1}), seg({0.9, 0.1}, {0.9, 0.9}), seg({0.9, 0.9}, {0.1, 0.9}), seg({0.1, 0.9}, {0.1, 0.1})},
                                  {std::vector{seg({0.4, 0.4}, {0.4, 0.6}), seg({0.4, 0.6}, {0.6, 0.4}), seg({0.6, 0.4}, {0.4, 0.4})}}));
    auto free_e = unwrap(make_edge(m, point<T, 3>{5., 0., 0.}, point<T, 3>{6., 1., 0.}));
    auto c = unwrap(make_compound(m, std::vector<ShapeId>{sphere_face, cyl_face, holed, free_e}));
    IgesWriter<T> w;
    const auto rep = add_brep(w, m, c, "", IgesExportOptions<T>{.approx_tol = 1e-5});
    const auto file = tmp_file("gbs_iges_read_mixed.igs");
    w.write(file);
    const auto r = read_ok(file);
    std::filesystem::remove(file);
    EXPECT_TRUE(r.report.failed.empty()) << dump(r.report);
    ASSERT_EQ(r.trimmed_surfaces.size(), rep.faces);
    ASSERT_EQ(r.curves.size(), rep.free_edges);
    expect_near(r.curves[0].curve->value(r.curves[0].curve->bounds()[1]), {6., 1., 0.});
    std::size_t wires = 0, coedges = 0;
    for (const auto &t : r.trimmed_surfaces)
    {
        wires += (t.outer ? 1 : 0) + t.holes.size();
        coedges += segments(t.outer, false);
        check_boundary(t, *t.outer, 1e-4);
        for (const auto &h : t.holes)
        {
            coedges += h.parameter_space.size();
            check_boundary(t, h, 1e-4);
        }
    }
    EXPECT_EQ(wires, rep.wires);
    EXPECT_EQ(coedges, 17u); // as written (tests_brep_iges.curved_and_trimmed_faces)
}

TEST(tests_iges_read, brep_units)
{
    // a unit box of a model in inches, written in a file in millimetres or in inches: 25.4 mm read back
    Model<T> m;
    auto so = box_solid(m);
    m.setUnitScale(25.4);
    for (const bool inches : {false, true})
    {
        INFO("file in inches " << inches);
        IgesWriter<T> w;
        if (inches)
            w.model().SetUnitsFlag(UNIT_INCH);
        add_brep(w, m, so, "box");
        const auto file = tmp_file("gbs_iges_read_units.igs");
        w.write(file);
        const auto r = read_ok(file);
        std::filesystem::remove(file);
        EXPECT_DOUBLE_EQ(r.report.length_factor, inches ? 25.4 : 1.);
        ASSERT_EQ(r.trimmed_surfaces.size(), 6u);
        double largest = 0.;
        for (const auto &t : r.trimmed_surfaces)
        {
            const auto [u1, u2, v1, v2] = t.surface->bounds();
            for (double u : {u1, u2})
                for (double v : {v1, v2})
                    for (auto x : t.surface->value(u, v))
                        largest = std::max(largest, std::abs(x));
        }
        EXPECT_NEAR(largest, 25.4, 1e-9);
    }
}
