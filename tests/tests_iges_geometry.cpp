#include <doctest_gtest.hpp>
#include <gbs-io/iges/reader.h>

#include "tests_iges_helpers.h"

#include <cmath>
#include <numbers>
#include <sstream>
#include <string>

#ifdef GBS_USE_MODULES
    import vecop;
#endif

using namespace gbs;
using namespace gbs::iges;
using iges_tests::bspline126;
using iges_tests::Ent;
using iges_tests::make_iges;
using iges_tests::params;
using iges_tests::r;

namespace
{
    constexpr double pi = std::numbers::pi;
    constexpr double tol = 1e-12;
    // (no comma in the arguments of the test macros)
    using BSC3 = BSCurve<double, 3>;
    using BSCR3 = BSCurveRational<double, 3>;
    using BSC2 = BSCurve<double, 2>;
    using BSS3 = BSSurface<double, 3>;
    using BSSR3 = BSSurfaceRational<double, 3>;

    std::string dump(const IgesReadReport &rep)
    {
        std::ostringstream os;
        for (const auto &i : rep.unsupported)
            os << "unsupported DE " << i.de << " type " << i.type << ": " << i.message << "\n";
        for (const auto &i : rep.failed)
            os << "failed DE " << i.de << " type " << i.type << ": " << i.message << "\n";
        for (const auto &i : rep.notes)
            os << "note DE " << i.de << " type " << i.type << ": " << i.message << "\n";
        return os.str();
    }

    IgesReadResult read_ok(const std::vector<Ent> &ents, IgesReadOptions o = {}, const std::string &global = iges_tests::global())
    {
        auto r = read_iges(make_iges(ents, global), o);
        if (!r)
            FAIL("read error: " << to_string(r.error()));
        return std::move(*r);
    }

    const IgesCurve &curve_of(const IgesReadResult &r, std::uint32_t de)
    {
        for (const auto &c : r.curves)
            if (c.source.de == de)
                return c;
        FAIL("no curve of DE " << de << "\n" << dump(r.report));
        throw 0;
    }

    void expect_near(const point<double, 3> &a, const point<double, 3> &b, double t = tol)
    {
        EXPECT_NEAR(a[0], b[0], t);
        EXPECT_NEAR(a[1], b[1], t);
        EXPECT_NEAR(a[2], b[2], t);
    }

    std::string line110(point<double, 3> a, point<double, 3> b)
    {
        return params({r(a[0]), r(a[1]), r(a[2]), r(b[0]), r(b[1]), r(b[2])});
    }
}

TEST(tests_iges_geometry, line)
{
    const auto res = read_ok({{.type = 110, .params = line110({1., 2., 3.}, {4., 6., 3.})}});
    ASSERT_EQ(res.curves.size(), 1u);
    const auto &c = *res.curves[0].curve;
    EXPECT_NE(dynamic_cast<const BSC3 *>(&c), nullptr);
    EXPECT_EQ(c.bounds(), (std::array<double, 2>{0., 1.}));
    expect_near(c.value(0.), {1., 2., 3.});
    expect_near(c.value(0.5), {2.5, 4., 3.});
    expect_near(c.value(1.), {4., 6., 3.});
    EXPECT_EQ(res.report.curves, 1u);
    EXPECT_TRUE(res.report.failed.empty());
    // a semi-bounded line: the segment, with a note
    const auto semi = read_ok({{.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .form = 1}});
    ASSERT_EQ(semi.curves.size(), 1u);
    ASSERT_EQ(semi.report.notes.size(), 1u);
    // a line of null length
    const auto null = read_ok({{.type = 110, .params = line110({1., 1., 1.}, {1., 1., 1.})}});
    EXPECT_TRUE(null.curves.empty());
    ASSERT_EQ(null.report.failed.size(), 1u);
}

TEST(tests_iges_geometry, circular_arc)
{
    // ZT = 2, center (1, 1), from (3, 1) to (1, 3): a quarter of circle of radius 2, counterclockwise
    const auto res = read_ok({{.type = 100, .params = params({"2.", "1.", "1.", "3.", "1.", "1.", "3."})},
                              {.type = 100, .params = params({"0.", "0.", "0.", "1.", "0.", "1.", "0."})},     // full circle
                              {.type = 100, .params = params({"0.", "0.", "0.", "0.", "1.", "1.", "0."})}}); // three quarters
    ASSERT_EQ(res.curves.size(), 3u) << dump(res.report);
    const auto &q = *curve_of(res, 1).curve;
    EXPECT_NE(dynamic_cast<const BSCR3 *>(&q), nullptr);
    const auto [a, b] = q.bounds();
    for (int i = 0; i <= 20; ++i)
    {
        const auto p = q.value(a + (b - a) * i / 20.);
        EXPECT_NEAR(distance(p, point<double, 3>{1., 1., 2.}), 2., tol);
        EXPECT_NEAR(p[2], 2., tol);
        EXPECT_GE(p[0], 1. - tol); // the first quadrant only
        EXPECT_GE(p[1], 1. - tol);
    }
    expect_near(q.value(a), {3., 1., 2.});
    expect_near(q.value(b), {1., 3., 2.});
    const auto &full = *curve_of(res, 3).curve;
    const auto [f1, f2] = full.bounds();
    EXPECT_NEAR(f2 - f1, 2. * pi, tol);
    expect_near(full.value(f1 + pi), {-1., 0., 0.}); // the parameter is the angle at the knots (each quarter)
    expect_near(full.value(f2), {1., 0., 0.});
    const auto &tq = *curve_of(res, 5).curve;
    const auto [t1, t2] = tq.bounds();
    EXPECT_NEAR(t2 - t1, 1.5 * pi, tol);
    expect_near(tq.value(t1 + 0.5 * pi), {-1., 0., 0.});
}

TEST(tests_iges_geometry, conic_arc)
{
    // ellipse x^2 / 4 + y^2 = 1 (A = 1/4, C = 1, F = -1) from (2, 0) to (0, 1), plane z = 0.5
    const auto res = read_ok({{.type = 104, .params = params({"0.25", "0.", "1.", "0.", "0.", "-1.", "0.5", "2.", "0.", "0.", "1."}), .form = 1},
                              {.type = 104, .params = params({"1.", "0.", "-1.", "0.", "0.", "-1.", "0.", "1.", "0.", "2.", "1.7320508075688772"}), .form = 2}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto &e = *res.curves[0].curve;
    const auto [a, b] = e.bounds();
    for (int i = 0; i <= 20; ++i)
    {
        const auto p = e.value(a + (b - a) * i / 20.);
        EXPECT_NEAR(p[0] * p[0] / 4. + p[1] * p[1], 1., tol);
        EXPECT_NEAR(p[2], 0.5, tol);
    }
    expect_near(e.value(a), {2., 0., 0.5});
    expect_near(e.value(b), {0., 1., 0.5});
    // the hyperbola: unsupported
    ASSERT_EQ(res.report.unsupported.size(), 1u);
    EXPECT_EQ(res.report.unsupported[0].de, 3u);
    EXPECT_EQ(res.report.unsupported[0].form, 2);
}

TEST(tests_iges_geometry, composite_curve)
{
    // line (0,0,0)-(1,0,0), quarter arc of center (1,1) to (2,1), line (2,1,0)-(2,3,0): dependent segments
    const std::string dep = "00010000";
    const auto res = read_ok({{.type = 102, .params = params({"3", "3", "5", "7"})},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = dep},
                              {.type = 100, .params = params({"0.", "1.", "1.", "1.", "0.", "2.", "1."}), .status = dep},
                              {.type = 110, .params = line110({2., 1., 0.}, {2., 3., 0.}), .status = dep}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report); // the segments are not read on their own
    const auto &c = *res.curves[0].curve;
    const auto [a, b] = c.bounds();
    expect_near(c.value(a), {0., 0., 0.});
    expect_near(c.value(b), {2., 3., 0.});
    for (int i = 0; i <= 50; ++i) // the path stays on its three pieces
    {
        const auto p = c.value(a + (b - a) * i / 50.);
        const bool on_line1 = std::abs(p[1]) < 1e-9 && p[0] <= 1. + 1e-9;
        const bool on_arc = std::abs(distance(p, point<double, 3>{1., 1., 0.}) - 1.) < 1e-9;
        const bool on_line2 = std::abs(p[0] - 2.) < 1e-9 && p[1] >= 1. - 1e-9;
        EXPECT_TRUE(on_line1 || on_arc || on_line2);
    }
    // a gap between two segments: failed
    const auto gap = read_ok({{.type = 102, .params = params({"2", "3", "5"})},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = dep},
                              {.type = 110, .params = line110({1.1, 0., 0.}, {2., 0., 0.}), .status = dep}});
    EXPECT_TRUE(gap.curves.empty());
    ASSERT_EQ(gap.report.failed.size(), 1u);
    EXPECT_NE(gap.report.failed[0].message.find("not connected"), std::string::npos);
    // include_dependent: the segments are read too
    const auto all = read_ok({{.type = 102, .params = params({"2", "3", "5"})},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = dep},
                              {.type = 110, .params = line110({1., 0., 0.}, {2., 0., 0.}), .status = dep}},
                             {.include_dependent = true});
    EXPECT_EQ(all.curves.size(), 3u);
}

TEST(tests_iges_geometry, copious_data)
{
    const auto res = read_ok({{.type = 106, .params = params({"2", "3", "0.", "0.", "0.", "1.", "0.", "0.", "1.", "1.", "1."}), .form = 12},
                              {.type = 106, .params = params({"1", "3", "5.", "0.", "0.", "1.", "0.", "1.", "1."}), .form = 63},
                              {.type = 106, .params = params({"1", "2", "7.", "0.", "0.", "1.", "1."}), .form = 1},
                              {.type = 106, .params = params({"1", "2", "7.", "0.", "0.", "1.", "1."}), .form = 40}});
    ASSERT_EQ(res.curves.size(), 2u) << dump(res.report);
    const auto &path = *curve_of(res, 1).curve;
    expect_near(path.value(path.bounds()[1]), {1., 1., 1.});
    expect_near(path.value(path.bounds()[0] + 0.5 * (path.bounds()[1] - path.bounds()[0])), {1., 0., 0.});
    const auto &closed = *curve_of(res, 3).curve;
    expect_near(closed.value(closed.bounds()[0]), closed.value(closed.bounds()[1]));
    EXPECT_NEAR(closed.value(closed.bounds()[0])[2], 5., tol);
    ASSERT_EQ(res.points.size(), 2u);
    expect_near(res.points[1].p, {1., 1., 7.});
    ASSERT_EQ(res.report.unsupported.size(), 1u); // form 40 (witness line)
}

TEST(tests_iges_geometry, parametric_spline)
{
    // two cubic pieces on [0, 2] and [2, 3]: X = 1 + 2 s + 3 s^2 + 4 s^3, Y = s, Z = s^3 on the first,
    // continued on the second by its own coefficients (C0 at u = 2: X(2) = 1 + 4 + 12 + 32 = 49, Y = 2, Z = 8)
    auto px = [](double s) { return 1. + 2. * s + 3. * s * s + 4. * s * s * s; };
    auto second = [](double s) { return point<double, 3>{49. + s, 2. - s * s, 8. + 0.5 * s * s * s}; };
    std::vector<std::string> p{"3", "2", "3", "2", "0.", "2.", "3."};
    for (auto x : {"1.", "2.", "3.", "4.", "0.", "1.", "0.", "0.", "0.", "0.", "0.", "1."})
        p.push_back(x);
    for (auto x : {"49.", "1.", "0.", "0.", "2.", "0.", "-1.", "0.", "8.", "0.", "0.", "0.5"})
        p.push_back(x);
    for (int i = 0; i < 12; ++i) // terminal values: not used
        p.push_back("0.");
    const auto res = read_ok({{.type = 112, .params = params(p)}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto &c = *res.curves[0].curve;
    EXPECT_EQ(c.bounds(), (std::array<double, 2>{0., 3.}));
    for (double u : {0., 0.3, 1., 1.7, 2.})
        expect_near(c.value(u), {px(u), u, u * u * u}, 1e-11);
    for (double u : {2.2, 2.5, 3.})
        expect_near(c.value(u), second(u - 2.), 1e-11);
}

TEST(tests_iges_geometry, points_and_transformations)
{
    // 124 A: rotation of 90 degrees about z then translation (1, 0, 0), itself under 124 B: translation (0, 0, 5)
    const auto A = params({"0.", "-1.", "0.", "1.", "1.", "0.", "0.", "0.", "0.", "0.", "1.", "0."});
    const auto B = params({"1.", "0.", "0.", "0.", "0.", "1.", "0.", "0.", "0.", "0.", "1.", "5."});
    const auto res = read_ok({{.type = 116, .params = params({"1.", "0.", "0.", "0"}), .transform = 3},
                              {.type = 124, .params = A, .transform = 5},
                              {.type = 124, .params = B},
                              {.type = 116, .params = params({"1.", "2.", "3.", "0"})},
                              // a circle of radius 1 at the origin under A: center (1, 0, 5)
                              {.type = 100, .params = params({"0.", "0.", "0.", "1.", "0.", "1.", "0."}), .transform = 3},
                              // a cycle of matrices: failed
                              {.type = 116, .params = params({"1.", "2.", "3.", "0"}), .transform = 13},
                              {.type = 124, .params = B, .transform = 13}});
    ASSERT_EQ(res.points.size(), 2u) << dump(res.report);
    // (1, 0, 0) -> A: (0, 1, 0) + (1, 0, 0) = (1, 1, 0) -> B: (1, 1, 5)
    expect_near(res.points[0].p, {1., 1., 5.});
    expect_near(res.points[1].p, {1., 2., 3.});
    EXPECT_EQ(res.report.ignored.at(124), 3u); // matrices are not output
    const auto &circle = *curve_of(res, 9).curve;
    const auto [a, b] = circle.bounds();
    for (int i = 0; i <= 8; ++i)
    {
        const auto p = circle.value(a + (b - a) * i / 8.);
        EXPECT_NEAR(distance(p, point<double, 3>{1., 0., 5.}), 1., tol);
        EXPECT_NEAR(p[2], 5., tol);
    }
    ASSERT_EQ(res.report.failed.size(), 1u);
    EXPECT_EQ(res.report.failed[0].de, 11u);
    EXPECT_NE(res.report.failed[0].message.find("cyclic"), std::string::npos);
}

TEST(tests_iges_geometry, bspline_curves)
{
    const double w = std::sqrt(0.5);
    const auto res = read_ok({
        // polynomial cubic Bezier (PROP3 = 1: the weights are not read)
        {.type = 126, .params = bspline126(3, {0., 0., 0., 0., 1., 1., 1., 1.}, {9., 9., 9., 9.}, {{0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}}, 0., 1., true)},
        // rational quarter circle of radius 2
        {.type = 126, .params = bspline126(2, {0., 0., 0., 1., 1., 1.}, {1., w, 1.}, {{2., 0., 0.}, {2., 2., 0.}, {0., 2., 0.}}, 0., 1.)},
        // uniform (unclamped) cubic: domain [3, 4] of knots 0..7
        {.type = 126, .params = bspline126(3, {0., 1., 2., 3., 4., 5., 6., 7.}, {1., 1., 1., 1.}, {{0., 0., 0.}, {6., 0., 0.}, {6., 6., 0.}, {0., 6., 0.}}, 3., 4., false, true)},
        // a cubic restricted to [0.25, 0.75] of its knots
        {.type = 126, .params = bspline126(3, {0., 0., 0., 0., 1., 1., 1., 1.}, {1., 1., 1., 1.}, {{0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}}, 0.25, 0.75)},
        // knots decreasing: failed
        {.type = 126, .params = bspline126(1, {0., 0., 1., 0.5}, {1., 1.}, {{0., 0., 0.}, {1., 0., 0.}}, 0., 1.)},
        // a negative weight: failed
        {.type = 126, .params = bspline126(1, {0., 0., 1., 1.}, {1., -1.}, {{0., 0., 0.}, {1., 0., 0.}}, 0., 1.)},
    });
    ASSERT_EQ(res.curves.size(), 4u) << dump(res.report);
    ASSERT_EQ(res.report.failed.size(), 2u);

    auto bezier = [](double t) {
        const point<double, 3> P[] = {{0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}};
        const double s = 1. - t, b[] = {s * s * s, 3. * s * s * t, 3. * s * t * t, t * t * t};
        point<double, 3> p{};
        for (int i = 0; i < 4; ++i)
            p = p + b[i] * P[i];
        return p;
    };
    const auto &bz = *curve_of(res, 1).curve;
    EXPECT_NE(dynamic_cast<const BSC3 *>(&bz), nullptr);
    for (double t : {0., 0.2, 0.5, 0.9, 1.})
        expect_near(bz.value(t), bezier(t));

    const auto &qc = *curve_of(res, 3).curve;
    EXPECT_NE(dynamic_cast<const BSCR3 *>(&qc), nullptr);
    for (double t : {0., 0.1, 0.33, 0.5, 0.77, 1.})
        EXPECT_NEAR(norm(qc.value(t)), 2., tol); // the homogeneous poles rebuilt: exact radius
    expect_near(qc.value(0.5), {std::sqrt(2.), std::sqrt(2.), 0.});

    const auto &u = *curve_of(res, 5).curve;
    EXPECT_EQ(u.bounds(), (std::array<double, 2>{3., 4.}));
    // uniform cubic B-spline: at a knot, (P0 + 4 P1 + P2) / 6
    expect_near(u.value(3.), {(0. + 24. + 6.) / 6., 6. / 6., 0.});
    expect_near(u.value(4.), {(6. + 24. + 0.) / 6., (0. + 24. + 6.) / 6., 0.});

    const auto &t = *curve_of(res, 7).curve;
    EXPECT_EQ(t.bounds(), (std::array<double, 2>{0.25, 0.75}));
    for (double x : {0.25, 0.5, 0.75})
        expect_near(t.value(x), bezier(x));
}

TEST(tests_iges_geometry, bspline_surface)
{
    // a bilinear patch of 2 x 3 poles (u fastest), rational, then the same restricted to [0.5, 1] x [0, 0.5]
    auto s128 = [](double u0, double u1, double v0, double v1, bool polynomial) {
        std::vector<std::string> p{"1", "2", "1", "1", "0", "0", polynomial ? "1" : "0", "0", "0"};
        for (auto k : {0., 0., 1., 1.})
            p.push_back(r(k));
        for (auto k : {0., 0., 0.5, 1., 1.})
            p.push_back(r(k));
        for (auto w : {1., 2., 1., 2., 1., 2.})
            p.push_back(r(w));
        for (auto x : {0., 0., 0., 1., 0., 0., 0., 1., 0., 1., 1., 1., 0., 2., 0., 1., 2., 2.})
            p.push_back(r(x));
        for (auto b : {u0, u1, v0, v1})
            p.push_back(r(b));
        return params(p);
    };
    const auto res = read_ok({{.type = 128, .params = s128(0., 1., 0., 1., false)},
                              {.type = 128, .params = s128(0.5, 1., 0., 0.5, false)},
                              {.type = 128, .params = s128(0., 1., 0., 1., true)}});
    ASSERT_EQ(res.surfaces.size(), 3u) << dump(res.report);
    const auto &s = *res.surfaces[0].surface;
    EXPECT_NE(dynamic_cast<const BSSR3 *>(&s), nullptr);
    expect_near(s.value(0., 0.), {0., 0., 0.});
    expect_near(s.value(1., 0.), {1., 0., 0.}); // pole (1, 0): u fastest
    expect_near(s.value(0., 1.), {0., 2., 0.});
    expect_near(s.value(1., 1.), {1., 2., 2.});
    // v = 0.5 is the middle knot: the middle row (0, 1, 0), (1, 1, 1)
    expect_near(s.value(0., 0.5), {0., 1., 0.});
    expect_near(s.value(1., 0.5), {1., 1., 1.});
    const auto &t = *res.surfaces[1].surface;
    EXPECT_EQ(t.bounds(), (std::array<double, 4>{0.5, 1., 0., 0.5}));
    for (double u : {0.5, 0.75, 1.})
        for (double v : {0., 0.25, 0.5})
            expect_near(t.value(u, v), s.value(u, v));
    EXPECT_NE(dynamic_cast<const BSS3 *>(res.surfaces[2].surface.get()), nullptr); // PROP3 = 1
}

TEST(tests_iges_geometry, units)
{
    // a file in inches: lengths x 25.4 in mm, knots and weights unchanged
    const double w = std::sqrt(0.5);
    const std::vector<Ent> ents{{.type = 126, .params = bspline126(2, {0., 0., 0., 1., 1., 1.}, {1., w, 1.}, {{1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}}, 0., 1.)},
                                {.type = 110, .params = line110({0., 0., 0.}, {1., 2., 3.})},
                                {.type = 116, .params = params({"1.", "2.", "3.", "0"}), .transform = 7},
                                {.type = 124, .params = params({"1.", "0.", "0.", "1.", "0.", "1.", "0.", "0.", "0.", "0.", "1.", "0."})}};
    for (const auto &[flag, name] : {std::pair{1, std::string("4HINCH")}, {3, "2HIN"}})
    {
        INFO("units flag " << flag);
        const auto res = read_ok(ents, {}, iges_tests::global(flag, name));
        EXPECT_DOUBLE_EQ(res.report.length_factor, 25.4);
        EXPECT_EQ(res.report.length_unit, flag == 1 ? "INCH" : "IN");
        const auto &c = dynamic_cast<const BSCurveRational<double, 3> &>(*curve_of(res, 1).curve);
        EXPECT_EQ(c.bounds(), (std::array<double, 2>{0., 1.}));
        EXPECT_NEAR(norm(c.value(0.37)), 25.4, 1e-11);
        EXPECT_NEAR(c.poles()[1][3], w, 1e-15); // the weight
        expect_near(curve_of(res, 3).curve->value(1.), {25.4, 50.8, 76.2}, 1e-11);
        expect_near(res.points[0].p, {50.8, 50.8, 76.2}, 1e-11); // the translation of the matrix in inches too
        // in a target unit of an inch: as in the file
        const auto inch = read_ok(ents, {.target_unit_mm = 25.4}, iges_tests::global(flag, name));
        EXPECT_DOUBLE_EQ(inch.report.length_factor, 1.);
        expect_near(inch.points[0].p, {2., 2., 3.});
    }
    // metres to millimetres
    const auto m = read_ok(ents, {}, iges_tests::global(6, "1HM"));
    EXPECT_DOUBLE_EQ(m.report.length_factor, 1000.);
    // an unknown unit: millimetre with a warning, an error in strict mode
    const auto bad = read_ok(ents, {}, iges_tests::global(3, "7HFURLONG"));
    EXPECT_DOUBLE_EQ(bad.report.length_factor, 1.);
    EXPECT_EQ(bad.report.warnings.size(), 1u);
    EXPECT_FALSE(read_iges(make_iges(ents, iges_tests::global(3, "7HFURLONG")), {.strict = true}));
    EXPECT_FALSE(read_iges(make_iges(ents), {.target_unit_mm = 0.}));
}

TEST(tests_iges_geometry, surface_of_revolution)
{
    // the segment (2, 0, 0)-(2, 0, 1) around the z axis, from 0 to 3 pi / 2
    const auto res = read_ok({{.type = 120, .params = params({"3", "5", "0.", r(1.5 * pi)})},
                              {.type = 110, .params = line110({0., 0., 0.}, {0., 0., 1.}), .status = "00010000"},
                              {.type = 110, .params = line110({2., 0., 0.}, {2., 0., 1.}), .status = "00010000"}});
    ASSERT_EQ(res.surfaces.size(), 1u) << dump(res.report);
    const auto &s = *res.surfaces[0].surface;
    const auto [u1, u2, v1, v2] = s.bounds();
    // u along the generatrix (as IGES), v the angle
    EXPECT_NEAR(u1, 0., tol);
    EXPECT_NEAR(u2, 1., tol);
    EXPECT_NEAR(v1, 0., tol);
    EXPECT_NEAR(v2, 1.5 * pi, tol);
    for (double u : {0., 0.3, 1.})
        for (int j = 0; j <= 12; ++j)
        {
            const auto p = s.value(u, v1 + (v2 - v1) * j / 12.);
            EXPECT_NEAR(std::hypot(p[0], p[1]), 2., tol);
            EXPECT_NEAR(p[2], u, tol);
        }
    expect_near(s.value(0.5, 0.5 * pi), {0., 2., 0.5}); // the angle at the knots
    expect_near(s.value(0.5, pi), {-2., 0., 0.5});
}

TEST(tests_iges_geometry, tabulated_cylinder_and_ruled_surface)
{
    const std::string dep = "00010000";
    const auto res = read_ok({// directrix: a quarter circle of radius 1, generatrix up to (1, 0, 3)
                              {.type = 122, .params = params({"3", "1.", "0.", "3."})},
                              {.type = 100, .params = params({"0.", "0.", "0.", "1.", "0.", "0.", "1."}), .status = dep},
                              // ruled between (0,0,0)-(1,0,0) and (0,1,1)-(1,1,1), the second reversed (DIRFLG = 1)
                              {.type = 118, .params = params({"7", "9", "1", "0"}), .form = 1},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = dep},
                              {.type = 110, .params = line110({1., 1., 1.}, {0., 1., 1.}), .status = dep},
                              // form 0 between an arc and a line: unsupported
                              {.type = 118, .params = params({"3", "7", "0", "0"}), .form = 0}});
    ASSERT_EQ(res.surfaces.size(), 2u) << dump(res.report);
    const auto &tab = *res.surfaces[0].surface;
    EXPECT_EQ(tab.bounds(), (std::array<double, 4>{0., 1., 0., 1.}));
    expect_near(tab.value(0., 0.), {1., 0., 0.});
    expect_near(tab.value(0., 1.), {1., 0., 3.});
    expect_near(tab.value(1., 1.), {0., 1., 3.});
    for (double u : {0.1, 0.5, 0.8})
        EXPECT_NEAR(std::hypot(tab.value(u, 0.4)[0], tab.value(u, 0.4)[1]), 1., tol);
    const auto &ruled = *res.surfaces[1].surface;
    expect_near(ruled.value(0., 0.), {0., 0., 0.});
    expect_near(ruled.value(0., 1.), {0., 1., 1.}); // the second rail reversed
    expect_near(ruled.value(1., 1.), {1., 1., 1.});
    expect_near(ruled.value(0.5, 0.5), {0.5, 0.5, 0.5});
    ASSERT_EQ(res.report.unsupported.size(), 1u);
    EXPECT_EQ(res.report.unsupported[0].de, 11u);
}

TEST(tests_iges_geometry, trimmed_surface)
{
    // in inches: a plane 128 [0, 2] x [0, 2] (lengths in inches, parameters too), an outer boundary of four
    // lines (model space) and 2D 126 lines (parameter space), a triangular hole with a model space curve only
    const std::string dep = "00010000", param = "00010500";
    auto l126 = [](double x0, double y0, double x1, double y1) {
        return bspline126(1, {0., 0., 1., 1.}, {1., 1.}, {{x0, y0, 0.}, {x1, y1, 0.}}, 0., 1., true);
    };
    std::vector<std::string> plane{"1", "1", "1", "1", "0", "0", "1", "0", "0", "0.", "0.", "2.", "2.", "0.", "0.", "2.", "2.", "1.", "1.", "1.", "1."};
    for (auto x : {0., 0., 0., 2., 0., 0., 0., 2., 0., 2., 2., 0.})
        plane.push_back(r(x));
    for (auto b : {0., 2., 0., 2.})
        plane.push_back(r(b));
    const std::vector<Ent> ents{
        {.type = 144, .params = params({"3", "1", "1", "5", "33"})},                // DE 1
        {.type = 128, .params = params(plane), .status = dep},                      // DE 3
        {.type = 142, .params = params({"0", "3", "7", "17", "2"}), .status = dep}, // DE 5: BPTR 7, CPTR 17
        {.type = 102, .params = params({"4", "9", "11", "13", "15"}), .status = param},
        {.type = 126, .params = l126(0., 0., 2., 0.), .status = param}, // DE 9
        {.type = 126, .params = l126(2., 0., 2., 2.), .status = param},
        {.type = 126, .params = l126(2., 2., 0., 2.), .status = param},
        {.type = 126, .params = l126(0., 2., 0., 0.), .status = param}, // DE 15
        {.type = 102, .params = params({"4", "19", "21", "23", "25"}), .status = dep}, // DE 17
        {.type = 110, .params = line110({0., 0., 0.}, {2., 0., 0.}), .status = dep},
        {.type = 110, .params = line110({2., 0., 0.}, {2., 2., 0.}), .status = dep},
        {.type = 110, .params = line110({2., 2., 0.}, {0., 2., 0.}), .status = dep},
        {.type = 110, .params = line110({0., 2., 0.}, {0., 0., 0.}), .status = dep}, // DE 25
        {.type = 102, .params = params({"3", "29", "31", "35"}), .status = dep},       // DE 27
        {.type = 110, .params = line110({0.5, 0.5, 0.}, {1., 0.5, 0.}), .status = dep},
        {.type = 110, .params = line110({1., 0.5, 0.}, {0.5, 1., 0.}), .status = dep},
        {.type = 142, .params = params({"0", "3", "0", "27", "0"}), .status = dep}, // DE 33
        {.type = 110, .params = line110({0.5, 1., 0.}, {0.5, 0.5, 0.}), .status = dep}, // DE 35
        // natural bounds (N1 = 0)
        {.type = 144, .params = params({"3", "0", "0", "0"})}, // DE 37
    };
    const auto res = read_ok(ents, {}, iges_tests::global(1, "4HINCH"));
    ASSERT_EQ(res.trimmed_surfaces.size(), 2u) << dump(res.report);
    EXPECT_TRUE(res.surfaces.empty());
    EXPECT_TRUE(res.curves.empty());
    const auto &t = res.trimmed_surfaces[0];
    EXPECT_TRUE(t.parameter_space_exact);
    expect_near(t.surface->value(2., 2.), {50.8, 50.8, 0.}, 1e-12);
    ASSERT_TRUE(t.outer.has_value());
    EXPECT_EQ(t.outer->de, 5u);
    EXPECT_EQ(t.outer->preference, 2);
    ASSERT_EQ(t.outer->model_space.size(), 4u);
    ASSERT_EQ(t.outer->parameter_space.size(), 4u);
    expect_near(t.outer->model_space[1]->value(1.), {50.8, 50.8, 0.}, 1e-12); // model space: in mm
    const auto uv = t.outer->parameter_space[1]->value(1.);                    // parameter space: not converted
    EXPECT_NEAR(uv[0], 2., tol);
    EXPECT_NEAR(uv[1], 2., tol);
    for (std::size_t k = 0; k < 4; ++k) // the parameter space curve on the surface is the model space one
    {
        const auto p = t.outer->parameter_space[k]->value(0.3);
        expect_near(t.surface->value(p[0], p[1]), t.outer->model_space[k]->value(0.3), 1e-12);
    }
    ASSERT_EQ(t.holes.size(), 1u);
    EXPECT_EQ(t.holes[0].model_space.size(), 3u);
    EXPECT_TRUE(t.holes[0].parameter_space.empty());
    const auto &n = res.trimmed_surfaces[1];
    EXPECT_FALSE(n.outer.has_value());
    EXPECT_TRUE(n.holes.empty());
}

TEST(tests_iges_geometry, parameter_curves_of_the_reader)
{
    // GeometryReader directly: the same 126 in model space (scaled) and in parameter space (not scaled)
    const auto text = make_iges({{.type = 126, .params = bspline126(1, {0., 0., 1., 1.}, {1., 1.}, {{1., 2., 0.}, {3., 4., 0.}}, 0., 1., true), .transform = 3},
                                 {.type = 124, .params = params({"1.", "0.", "0.", "1.", "0.", "1.", "0.", "0.", "0.", "0.", "1.", "0."})}});
    const auto f = parse_iges(text);
    ASSERT_TRUE(f.has_value());
    GeometryReader g{*f, 10.};
    const auto c3 = g.curve(1);
    expect_near(c3->value(1.), {40., 40., 0.});
    const auto c2 = g.parameter_curve(1);
    EXPECT_NEAR(c2->value(1.)[0], 4., tol); // its own matrix, no scale
    EXPECT_NEAR(c2->value(1.)[1], 4., tol);
    EXPECT_NE(dynamic_cast<const BSC2 *>(c2.get()), nullptr);
    EXPECT_EQ(g.own_parameters(1), std::optional<std::size_t>{6 + 4 + 2 + 6 + 2 + 3});
}

TEST(tests_iges_geometry, selection_and_report)
{
    const std::vector<Ent> ents{
        {.type = 116, .params = params({"1.", "2.", "3.", "0", "0", "1", "11"}), .label = "PT", .subscript = 4}, // DE 1, Name property DE 11
        {.type = 116, .params = params({"4.", "5.", "6.", "0"}), .status = "01000000"},                        // blanked
        {.type = 116, .params = params({"7.", "8.", "9.", "0"}), .status = "00010000"},                        // dependent
        {.type = 186, .params = params({"0", "1", "0"})},                                                      // DE 7: MSBO
        {.type = 314, .params = params({"10.", "20.", "30."})},
        {.type = 406, .params = params({"1", "6Hcorner"}), .form = 15},                                        // DE 11
        {.type = 999, .params = params({"1"})},
        {.type = 308, .params = params({"0", "3HSUB", "0"})},
        {.type = 402, .params = params({"0"}), .form = 1},
        {.type = 126, .params = bspline126(1, {0., 0., 1., 0.5}, {1., 1.}, {{0., 0., 0.}, {1., 0., 0.}}, 0., 1.)}, // DE 19: knots decreasing
        {.type = 102, .params = params({"1", "7"})}, // DE 21: a segment of an unsupported type
    };
    const auto res = read_ok(ents);
    ASSERT_EQ(res.points.size(), 2u);
    EXPECT_EQ(res.points[0].source.label, "PT");
    EXPECT_EQ(res.points[0].source.subscript, 4);
    EXPECT_EQ(res.points[0].source.name, "corner");
    EXPECT_EQ(res.points[1].source.de, 3u);
    const auto &rep = res.report;
    EXPECT_EQ(rep.entities, ents.size());
    EXPECT_EQ(rep.points, 2u);
    EXPECT_EQ(rep.ignored.at(314), 1u);
    EXPECT_EQ(rep.ignored.at(406), 1u);
    EXPECT_EQ(rep.ignored.at(402), 1u);
    // 186, 999, 308: the 186 under the 102 (which fails) is the same entity, reported once
    ASSERT_EQ(rep.unsupported.size(), 3u) << dump(rep);
    EXPECT_EQ(rep.unsupported[0].type, 186);
    EXPECT_EQ(rep.unsupported[1].type, 999);
    EXPECT_EQ(rep.unsupported[2].type, 308);
    ASSERT_EQ(rep.failed.size(), 2u) << dump(rep);
    EXPECT_EQ(rep.failed[0].de, 19u);
    EXPECT_EQ(rep.failed[1].de, 21u);
    EXPECT_NE(rep.failed[1].message.find("unsupported"), std::string::npos);

    const auto visible = read_ok(ents, {.include_blanked = false});
    EXPECT_EQ(visible.points.size(), 1u);
    const auto all = read_ok(ents, {.include_dependent = true});
    EXPECT_EQ(all.points.size(), 3u);
    // strict: the first failure fails the reading; the unsupported types do not
    const auto strict = read_iges(make_iges(ents), {.strict = true});
    ASSERT_FALSE(strict.has_value());
    EXPECT_NE(strict.error().message.find("DE 19"), std::string::npos);
    EXPECT_EQ(strict.error().section, Section::Parameter);
    std::vector<Ent> ok_ents(ents.begin(), ents.begin() + 9);
    EXPECT_TRUE(read_iges(make_iges(ok_ents), {.strict = true}).has_value());
}

namespace
{
    bool has_note(const IgesReadReport &rep, std::string_view what)
    {
        return std::ranges::any_of(rep.notes, [&](const IgesIssue &i) { return i.message.find(what) != std::string::npos; });
    }

    // bilinear plane [0, 1] x [0, 1] (128, polynomial) through (0,0,0) (1,0,0) (0,1,0) (1,1,0)
    std::string plane128()
    {
        std::vector<std::string> p{"1", "1", "1", "1", "0", "0", "1", "0", "0"};
        for (auto x : {0., 0., 1., 1., 0., 0., 1., 1., 1., 1., 1., 1.})
            p.push_back(r(x));
        for (auto x : {0., 0., 0., 1., 0., 0., 0., 1., 0., 1., 1., 0.})
            p.push_back(r(x));
        for (auto b : {0., 1., 0., 1.})
            p.push_back(r(b));
        return params(p);
    }

    const std::string translate_x = params({"1.", "0.", "0.", "1.", "0.", "1.", "0.", "0.", "0.", "0.", "1.", "0."});
    const std::string translate_z = params({"1.", "0.", "0.", "0.", "0.", "1.", "0.", "0.", "0.", "0.", "1.", "1."});
    const std::string rotate_z = params({"0.", "-1.", "0.", "0.", "1.", "0.", "0.", "0.", "0.", "0.", "1.", "0."});
}

TEST(tests_iges_geometry, logically_dependent)
{
    // subordinate 02 (logically dependent: a member of a group 402) is an entity of its own; 01 (physically
    // dependent) and 03 are read through their parents
    const auto res = read_ok({{.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = "00020000"},
                              {.type = 110, .params = line110({0., 0., 0.}, {2., 0., 0.}), .status = "00030000"},
                              {.type = 402, .params = params({"2", "1", "3"}), .form = 7}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    EXPECT_EQ(res.curves[0].source.de, 1u);
    EXPECT_TRUE(res.report.failed.empty());
    EXPECT_EQ(res.report.ignored.at(402), 1u);
}

TEST(tests_iges_geometry, revolution_angles_written_short)
{
    // 2 pi written with few digits, slightly beyond a full turn: a full turn
    for (const auto *ta : {"6.283186", "6.28318531", "6.2831853072"})
    {
        INFO("TA " << ta);
        const auto res = read_ok({{.type = 120, .params = params({"3", "5", "0.", ta})},
                                  {.type = 110, .params = line110({0., 0., 0.}, {0., 0., 1.}), .status = "00010000"},
                                  {.type = 110, .params = line110({2., 0., 0.}, {2., 0., 1.}), .status = "00010000"}});
        ASSERT_EQ(res.surfaces.size(), 1u) << dump(res.report);
        const auto b = res.surfaces[0].surface->bounds();
        EXPECT_NEAR(b[3] - b[2], 2. * pi, tol);
    }
    const auto beyond = read_ok({{.type = 120, .params = params({"3", "5", "0.", "6.3"})},
                                 {.type = 110, .params = line110({0., 0., 0.}, {0., 0., 1.}), .status = "00010000"},
                                 {.type = 110, .params = line110({2., 0., 0.}, {2., 0., 1.}), .status = "00010000"}});
    EXPECT_TRUE(beyond.surfaces.empty());
    ASSERT_EQ(beyond.report.failed.size(), 1u);
}

TEST(tests_iges_geometry, small_arcs_and_full_turns)
{
    // resolution 1e-3: a quarter arc of radius 5e-4 (chord 7e-4) stays a quarter arc
    const auto res = read_ok({{.type = 100, .params = params({"0.", "0.", "0.", "0.0005", "0.", "0.", "0.0005"})},
                              // a full ellipse x^2 / 4 + y^2 = 1: start = end
                              {.type = 104, .params = params({"0.25", "0.", "1.", "0.", "0.", "-1.", "0.", "2.", "0.", "2.", "0."}), .form = 1},
                              // a full circle whose end was written with 7 digits
                              {.type = 100, .params = params({"0.", "0.", "0.", "1.", "0.", "1.0000001", "0."})}},
                             {}, iges_tests::global(2, "2HMM", 1e-3));
    ASSERT_EQ(res.curves.size(), 3u) << dump(res.report);
    const auto [a, b] = curve_of(res, 1).curve->bounds();
    EXPECT_NEAR(b - a, pi / 2., tol);
    expect_near(curve_of(res, 1).curve->value(b), {0., 0.0005, 0.});
    const auto &ellipse = *curve_of(res, 3).curve;
    const auto [e1, e2] = ellipse.bounds();
    EXPECT_NEAR(e2 - e1, 2. * pi, tol);
    expect_near(ellipse.value(e1 + pi), {-2., 0., 0.});
    const auto [c1, c2] = curve_of(res, 5).curve->bounds();
    EXPECT_NEAR(c2 - c1, 2. * pi, tol);
}

TEST(tests_iges_geometry, deep_nesting)
{
    // chains of matrices (124 -> 124 -> ...) and of composites (102 -> 102 -> ...): beyond 256 levels the
    // entity fails (no stack overflow); a chain of 100 is read
    auto matrices = [](int n) {
        std::vector<Ent> ents{{.type = 116, .params = "1.,2.,3.;", .transform = 3}};
        for (int i = 0; i < n; ++i)
            ents.push_back({.type = 124, .params = translate_z, .transform = unsigned(i + 1 < n ? 2 * (i + 2) + 1 : 0)});
        return ents;
    };
    auto composites = [](int n) {
        std::vector<Ent> ents;
        for (int i = 0; i < n; ++i)
            ents.push_back({.type = 102, .params = "1," + std::to_string(2 * (i + 1) + 1) + ";", .status = i ? "00010000" : "00000000"});
        ents.push_back({.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = "00010000"});
        return ents;
    };
    const auto m100 = read_ok(matrices(100));
    ASSERT_EQ(m100.points.size(), 1u) << dump(m100.report);
    expect_near(m100.points[0].p, {1., 2., 103.});
    const auto m5000 = read_ok(matrices(5000));
    EXPECT_TRUE(m5000.points.empty());
    ASSERT_EQ(m5000.report.failed.size(), 1u);
    EXPECT_NE(m5000.report.failed[0].message.find("nested deeper"), std::string::npos);
    const auto c100 = read_ok(composites(100));
    ASSERT_EQ(c100.curves.size(), 1u) << dump(c100.report);
    const auto c5000 = read_ok(composites(5000));
    EXPECT_TRUE(c5000.curves.empty());
    ASSERT_EQ(c5000.report.failed.size(), 1u);
    EXPECT_NE(c5000.report.failed[0].message.find("nested deeper"), std::string::npos);
}

TEST(tests_iges_geometry, unreadable_additional_pointers)
{
    // a count of associativities that is not an integer: the point is read, without a name, with a note
    const auto res = read_ok({{.type = 116, .params = "1.,2.,3.,0,1.5;"}});
    ASSERT_EQ(res.points.size(), 1u) << dump(res.report);
    expect_near(res.points[0].p, {1., 2., 3.});
    EXPECT_TRUE(res.report.failed.empty());
    EXPECT_TRUE(res.points[0].source.name.empty());
    EXPECT_TRUE(has_note(res.report, "no name"));
    EXPECT_TRUE(read_iges(make_iges({{.type = 116, .params = "1.,2.,3.,0,1.5;"}}), {.strict = true}).has_value());
}

TEST(tests_iges_geometry, composite_constituents)
{
    // a point (116) among the segments of a 102 is skipped, with a note
    const auto res = read_ok({{.type = 102, .params = params({"3", "3", "5", "7"})},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = "00010000"},
                              {.type = 116, .params = params({"1.", "0.", "0.", "0"}), .status = "00010000"},
                              {.type = 110, .params = line110({1., 0., 0.}, {1., 1., 0.}), .status = "00010000"}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    expect_near(res.curves[0].curve->value(res.curves[0].curve->bounds()[1]), {1., 1., 0.});
    EXPECT_TRUE(res.report.unsupported.empty());
    EXPECT_TRUE(has_note(res.report, "point constituent"));
    // a segment of a type not translated, shared by two composites: reported once, both composites failed
    const auto shared = read_ok({{.type = 102, .params = params({"1", "5"})},
                                 {.type = 102, .params = params({"1", "5"})},
                                 {.type = 130, .params = params({"1"}), .status = "00010000"}});
    ASSERT_EQ(shared.report.unsupported.size(), 1u) << dump(shared.report);
    EXPECT_EQ(shared.report.unsupported[0].de, 5u);
    EXPECT_EQ(shared.report.failed.size(), 2u);
}

TEST(tests_iges_geometry, strict_boundaries)
{
    // a boundary whose model space curve cannot be read (a line of null length), its parameter space curve
    // can: a note otherwise, an error in strict mode
    const std::vector<Ent> ents{
        {.type = 144, .params = params({"3", "1", "0", "5"})},
        {.type = 128, .params = plane128(), .status = "00010000"},
        {.type = 142, .params = params({"0", "3", "7", "9", "0"}), .status = "00010000"},
        {.type = 126, .params = bspline126(1, {0., 0., 1., 1.}, {1., 1.}, {{0., 0., 0.}, {1., 0., 0.}}, 0., 1., true), .status = "00010500"},
        {.type = 110, .params = line110({0., 0., 0.}, {0., 0., 0.}), .status = "00010000"}};
    const auto res = read_ok(ents);
    ASSERT_EQ(res.trimmed_surfaces.size(), 1u) << dump(res.report);
    EXPECT_TRUE(res.trimmed_surfaces[0].outer->model_space.empty());
    EXPECT_EQ(res.trimmed_surfaces[0].outer->parameter_space.size(), 1u);
    EXPECT_TRUE(has_note(res.report, "model space curve not read"));
    const auto strict = read_iges(make_iges(ents), {.strict = true});
    ASSERT_FALSE(strict.has_value());
    EXPECT_NE(strict.error().message.find("null length"), std::string::npos);
}

TEST(tests_iges_geometry, parametric_spline_not_connected)
{
    // the second piece starts at X = 50, the first ends at X = 49: failed, not a wrong curve
    std::vector<std::string> p{"3", "2", "3", "2", "0.", "2.", "3."};
    for (auto x : {"1.", "2.", "3.", "4.", "0.", "1.", "0.", "0.", "0.", "0.", "0.", "1."})
        p.push_back(x);
    for (auto x : {"50.", "1.", "0.", "0.", "2.", "0.", "-1.", "0.", "8.", "0.", "0.", "0.5"})
        p.push_back(x);
    for (int i = 0; i < 12; ++i)
        p.push_back("0.");
    const auto res = read_ok({{.type = 112, .params = params(p)}});
    EXPECT_TRUE(res.curves.empty());
    ASSERT_EQ(res.report.failed.size(), 1u);
    EXPECT_NE(res.report.failed[0].message.find("not connected"), std::string::npos);
}

TEST(tests_iges_geometry, parametric_spline_written_with_7_digits)
{
    // X = 100 + 0.3333333 s on [0, 1], then from 100.33333 (gap 3e-6, 3e-8 relative): read, with a note
    std::vector<std::string> p{"3", "1", "3", "2", "0.", "1.", "2."};
    for (auto x : {"100.", "0.3333333", "0.", "0.", "0.", "1.", "0.", "0.", "0.", "0.", "0.", "0."})
        p.push_back(x);
    for (auto x : {"100.33333", "0.3333333", "0.", "0.", "1.", "1.", "0.", "0.", "0.", "0.", "0.", "0."})
        p.push_back(x);
    for (int i = 0; i < 12; ++i)
        p.push_back("0.");
    const auto res = read_ok({{.type = 112, .params = params(p)}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto &c = *res.curves[0].curve;
    expect_near(c.value(0.5), {100. + 0.3333333 * 0.5, 0.5, 0.});
    expect_near(c.value(2.), {100.33333 + 0.3333333, 2., 0.}, 1e-12);
    EXPECT_TRUE(has_note(res.report, "rounding"));
}

TEST(tests_iges_geometry, degree_bound)
{
    auto curve = [](int degree) {
        std::vector<double> k(std::size_t(degree + 1), 0.), w(std::size_t(degree + 1), 1.);
        k.resize(2 * std::size_t(degree + 1), 1.);
        std::vector<std::array<double, 3>> poles;
        for (int i = 0; i <= degree; ++i)
            poles.push_back({double(i), 0., 0.});
        return bspline126(degree, k, w, poles, 0., 1., true);
    };
    const auto res = read_ok({{.type = 126, .params = curve(50)}, {.type = 126, .params = curve(51)}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    ASSERT_EQ(res.report.failed.size(), 1u);
    EXPECT_EQ(res.report.failed[0].de, 3u);
    EXPECT_NE(res.report.failed[0].message.find("degree 51"), std::string::npos);
}

TEST(tests_iges_geometry, copious_data_forms_13_and_63)
{
    // 13: a path with vectors (IP = 3), the vectors ignored; 63 already closed: no point added
    const auto res = read_ok({{.type = 106, .params = params({"3", "2", "0.", "0.", "0.", "0.", "0.", "1.", "1.", "1.", "1.", "1.", "0.", "0."}), .form = 13},
                              {.type = 106, .params = params({"1", "4", "0.", "0.", "0.", "1.", "0.", "1.", "1.", "0.", "0."}), .form = 63}});
    ASSERT_EQ(res.curves.size(), 2u) << dump(res.report);
    const auto &path = *curve_of(res, 1).curve;
    expect_near(path.value(path.bounds()[0]), {0., 0., 0.});
    expect_near(path.value(path.bounds()[1]), {1., 1., 1.});
    const auto *closed = dynamic_cast<const BSC3 *>(curve_of(res, 3).curve.get());
    ASSERT_NE(closed, nullptr);
    EXPECT_EQ(closed->poles().size(), 4u);
}

TEST(tests_iges_geometry, bspline_surface_clamped_in_v)
{
    // degree 1 in u (2 poles), uniform cubic in v (4 poles, knots 0..7, domain [3, 4]); the columns in v:
    // (0,0) (6,0) (6,6) (0,6), z = u
    std::vector<std::string> p{"1", "3", "1", "3", "0", "0", "1", "0", "1"};
    for (double k : {0., 0., 1., 1.})
        p.push_back(r(k));
    for (double k : {0., 1., 2., 3., 4., 5., 6., 7.})
        p.push_back(r(k));
    for (int i = 0; i < 8; ++i)
        p.push_back("1.");
    const double col[4][2] = {{0, 0}, {6, 0}, {6, 6}, {0, 6}};
    for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 2; ++i)
            for (double x : {col[j][0], col[j][1], double(i)})
                p.push_back(r(x));
    for (double b : {0., 1., 3., 4.})
        p.push_back(r(b));
    const auto res = read_ok({{.type = 128, .params = params(p)}});
    ASSERT_EQ(res.surfaces.size(), 1u) << dump(res.report);
    const auto &s = *res.surfaces[0].surface;
    EXPECT_EQ(s.bounds(), (std::array<double, 4>{0., 1., 3., 4.}));
    for (double u : {0., 0.5, 1.})
    {
        // uniform cubic B-spline at a knot: (P0 + 4 P1 + P2) / 6
        expect_near(s.value(u, 3.), {5., 1., u});
        expect_near(s.value(u, 4.), {5., 5., u});
    }
}

TEST(tests_iges_geometry, matrices_of_parents_and_children)
{
    // a 102 rotated 90 degrees about z, its segment translated by (1, 0, 0): the matrix of the child first,
    // then that of its parent (the other order would give (1, 0, 0) at the start)
    const auto res = read_ok({{.type = 102, .params = params({"1", "3"}), .transform = 5},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .transform = 7, .status = "00010000"},
                              {.type = 124, .params = rotate_z},
                              {.type = 124, .params = translate_x}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto &c = *res.curves[0].curve;
    expect_near(c.value(c.bounds()[0]), {0., 1., 0.});
    expect_near(c.value(c.bounds()[1]), {0., 2., 0.});
    // a 144 translated by (0, 0, 1): its surface and its boundary; the segment of the boundary translated by
    // (1, 0, 0) before
    const auto t = read_ok({{.type = 144, .params = params({"3", "1", "0", "5"}), .transform = 11},
                            {.type = 128, .params = plane128(), .status = "00010000"},
                            {.type = 142, .params = params({"0", "3", "0", "7", "2"}), .status = "00010000"},
                            {.type = 102, .params = params({"1", "9"}), .status = "00010000"},
                            {.type = 110, .params = line110({0., 0., 0.}, {0., 1., 0.}), .transform = 13, .status = "00010000"},
                            {.type = 124, .params = translate_z},
                            {.type = 124, .params = translate_x}});
    ASSERT_EQ(t.trimmed_surfaces.size(), 1u) << dump(t.report);
    const auto &ts = t.trimmed_surfaces[0];
    expect_near(ts.surface->value(0., 0.), {0., 0., 1.});
    ASSERT_EQ(ts.outer->model_space.size(), 1u);
    const auto &b = *ts.outer->model_space[0];
    expect_near(b.value(b.bounds()[0]), {1., 0., 1.});
    expect_near(b.value(b.bounds()[1]), {1., 1., 1.});
}

namespace
{
    // cubic Bezier of the poles (0,0,0) (1,2,0) (2,2,0) (3,0,1)
    point<double, 3> bezier3(double t)
    {
        const point<double, 3> P[] = {{0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}};
        const double s = 1. - t, b[] = {s * s * s, 3. * s * s * t, 3. * s * t * t, t * t * t};
        point<double, 3> p{};
        for (int i = 0; i < 4; ++i)
            p = p + b[i] * P[i];
        return p;
    }
}

TEST(tests_iges_geometry, bspline_clamped_end_with_outside_knots)
{
    // an end knot already of multiplicity p + 1 and a knot outside [0, 1]: the Bezier of 4 poles, the pole
    // (9, 9, 9) dropped (it was kept, with an end knot of multiplicity p + 2)
    const std::vector<std::array<double, 3>> P{{0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}};
    const std::vector<std::array<double, 3>> after{P[0], P[1], P[2], P[3], {9., 9., 9.}};
    const std::vector<std::array<double, 3>> before{{9., 9., 9.}, P[0], P[1], P[2], P[3]};
    const std::vector<double> w(5, 1.);
    const auto res = read_ok({{.type = 126, .params = bspline126(3, {0., 0., 0., 0., 1., 1., 1., 1., 2.}, w, after, 0., 1., true)},
                              {.type = 126, .params = bspline126(3, {-1., 0., 0., 0., 0., 1., 1., 1., 1.}, w, before, 0., 1., true)},
                              {.type = 126, .params = bspline126(3, {-1., 0., 0., 0., 0., 1., 1., 1., 1.}, {5., 1., 2., 1., 1.}, before, 0., 1.)}});
    ASSERT_EQ(res.curves.size(), 3u) << dump(res.report);
    for (std::uint32_t de : {1u, 3u})
    {
        INFO("DE " << de);
        const auto *c = dynamic_cast<const BSC3 *>(curve_of(res, de).curve.get());
        ASSERT_NE(c, nullptr);
        EXPECT_EQ(c->poles().size(), 4u);
        EXPECT_EQ(c->knotsFlats(), (std::vector<double>{0., 0., 0., 0., 1., 1., 1., 1.}));
        for (double t : {0., 0.3, 0.8, 1.})
            expect_near(c->value(t), bezier3(t));
    }
    const auto *rc = dynamic_cast<const BSCR3 *>(curve_of(res, 5).curve.get());
    ASSERT_NE(rc, nullptr);
    EXPECT_EQ(rc->poles().size(), 4u);
    EXPECT_EQ(rc->knotsFlats(), (std::vector<double>{0., 0., 0., 0., 1., 1., 1., 1.}));
    EXPECT_NEAR(rc->poles()[1][3], 2., tol);
    expect_near(rc->value(0.), P[0]);
    expect_near(rc->value(1.), P[3]);
}

TEST(tests_iges_geometry, bspline_knot_multiplicity_bound)
{
    // a multiplicity above p + 1, at an end or inside: failed; p + 1 inside the domain (a break, the curve
    // in two pieces) and p inside: read
    const auto res = read_ok({{.type = 126, .params = bspline126(2, {0., 0., 0., 0., 1., 1.}, {1., 1., 1.}, {{0., 0., 0.}, {1., 0., 0.}, {2., 0., 0.}}, 0., 1., true)},
                              {.type = 126, .params = bspline126(1, {0., 0., 0.5, 0.5, 0.5, 1., 1.}, {1., 1., 1., 1., 1.}, {{0., 0., 0.}, {1., 0., 0.}, {2., 0., 0.}, {3., 0., 0.}, {4., 0., 0.}}, 0., 1., true)},
                              {.type = 126, .params = bspline126(1, {0., 0., 0.5, 0.5, 1., 1.}, {1., 1., 1., 1.}, {{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {2., 1., 0.}}, 0., 1., true)},
                              {.type = 126, .params = bspline126(2, {0., 0., 0., 0.5, 0.5, 1., 1., 1.}, {1., 1., 1., 1., 1.}, {{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {2., 1., 0.}, {2., 2., 0.}}, 0., 1., true)}});
    ASSERT_EQ(res.curves.size(), 2u) << dump(res.report);
    ASSERT_EQ(res.report.failed.size(), 2u);
    for (const auto &f : res.report.failed)
        EXPECT_NE(f.message.find("multiplicity"), std::string::npos) << f.message;
    EXPECT_TRUE(res.report.unsupported.empty()) << dump(res.report);
    // the curve in two pieces: (0,0,0) (1,0,0) on [0, 0.5[, then (1,1,0) (2,1,0)
    const auto &broken = *curve_of(res, 5).curve;
    expect_near(broken.value(0.), {0., 0., 0.});
    expect_near(broken.value(0.25), {0.5, 0., 0.});
    expect_near(broken.value(0.75), {1.5, 1., 0.});
    expect_near(broken.value(1.), {2., 1., 0.});
    expect_near(curve_of(res, 7).curve->value(0.5), {1., 1., 0.});
}

namespace
{
    // degree 1 in two pieces, the knot 0.5 of multiplicity 2: (0,0,z) (1,0,z), then (1,1,z) (2,1,z)
    std::string broken126(double z, const std::vector<double> &w = {})
    {
        return bspline126(1, {0., 0., 0.5, 0.5, 1., 1.}, w.empty() ? std::vector<double>(4, 1.) : w,
                          {{0., 0., z}, {1., 0., z}, {1., 1., z}, {2., 1., z}}, 0., 1., w.empty());
    }
}

TEST(tests_iges_geometry, bspline_knots_within_knot_eps)
{
    // knots a few ulps apart are one knot for gbs: the reader counts them the same way, and writes them equal.
    // 0.5 twice and 0.5 + 1e-15 at the degree 1: a multiplicity 3, refused by the reader itself
    const double near = 0.5 + 1e-15;
    ASSERT_NE(near, 0.5);
    const auto res = read_ok({{.type = 126, .params = bspline126(1, {0., 0., 0.5, 0.5, near, 1., 1.}, std::vector<double>(5, 1.), {{0., 0., 0.}, {1., 0., 0.}, {2., 0., 0.}, {3., 0., 0.}, {4., 0., 0.}}, 0., 1., true)},
                              {.type = 126, .params = bspline126(1, {0., 0., 0.5, near, 1., 1.}, std::vector<double>(4, 1.), {{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {2., 1., 0.}}, 0., 1., true)}});
    ASSERT_EQ(res.report.failed.size(), 1u) << dump(res.report);
    EXPECT_EQ(res.report.failed[0].de, 1u);
    EXPECT_NE(res.report.failed[0].message.find("of multiplicity 3"), std::string::npos) << res.report.failed[0].message;
    // 0.5 and 0.5 + 1e-15: a break, the two knots equal
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto broken = std::dynamic_pointer_cast<BSC3>(curve_of(res, 3).curve);
    ASSERT_TRUE(broken);
    EXPECT_EQ(broken->knotsFlats(), (std::vector<double>{0., 0., 0.5, 0.5, 1., 1.}));
    expect_near(broken->value(0.25), {0.5, 0., 0.});
    expect_near(broken->value(0.75), {1.5, 1., 0.});

    // knots that bezier_segments refuses: no product of the weights, and no exception
    const std::vector<std::array<double, 4>> poles{{0., 0., 0., 1.}, {1., 0., 0., 2.}, {2., 0., 0., 1.}, {3., 0., 0., 2.}, {4., 0., 0., 1.}};
    const Nurbs c{poles, std::vector<double>{0., 0., 0.5, 0.5, near, 1., 1.}, 1};
    EXPECT_FALSE(gbs::iges::detail::times_weight(c, c).has_value());
}

TEST(tests_iges_geometry, bspline_break_in_composite)
{
    // a 102 of a curve in two pieces and a cubic: the join raises the first to the degree 3 (#297)
    const auto res = read_ok({{.type = 102, .params = params({"2", "3", "5"})},
                              {.type = 126, .params = broken126(0.), .status = "00010000"},
                              {.type = 126, .params = bspline126(3, {0., 0., 0., 0., 1., 1., 1., 1.}, std::vector<double>(4, 1.), {{2., 1., 0.}, {3., 1., 0.}, {3., 2., 0.}, {4., 2., 0.}}, 0., 1., true), .status = "00010000"}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    EXPECT_TRUE(res.report.failed.empty()) << dump(res.report);
    const auto &c = *res.curves[0].curve;
    EXPECT_EQ(c.bounds(), (std::array<double, 2>{0., 2.}));
    expect_near(c.value(0.), {0., 0., 0.});
    expect_near(c.value(0.25), {0.5, 0., 0.});
    expect_near(c.value(0.75), {1.5, 1., 0.});
    expect_near(c.value(1.5), {3., 1.5, 0.});
    expect_near(c.value(2.), {4., 2., 0.});
}

TEST(tests_iges_geometry, ruled_surface_on_a_rail_with_a_break)
{
    // 118 from a rail in two pieces to a quadratic (the rail raised to the degree 2, the quadratic given the
    // break), and to a rational rail in two pieces (different weights: both on the denominator w1 w2)
    const std::string dep = "00010000";
    const auto res = read_ok({{.type = 118, .params = params({"5", "7", "0", "0"}), .form = 1},
                              {.type = 118, .params = params({"5", "9", "0", "0"}), .form = 1},
                              {.type = 126, .params = broken126(0.), .status = dep},
                              {.type = 126, .params = bspline126(2, {0., 0., 0., 1., 1., 1.}, {1., 1., 1.}, {{0., 0., 2.}, {1., 3., 2.}, {2., 0., 2.}}, 0., 1., true), .status = dep},
                              {.type = 126, .params = broken126(2., {1., 2., 1., 1.}), .status = dep}});
    ASSERT_EQ(res.surfaces.size(), 2u) << dump(res.report);
    EXPECT_TRUE(res.report.failed.empty()) << dump(res.report);
    EXPECT_TRUE(res.report.notes.empty()) << dump(res.report);
    ASSERT_EQ(res.surfaces[0].source.de, 1u);
    ASSERT_EQ(res.surfaces[1].source.de, 3u);
    auto c1 =[](double u) { return u < 0.5 ? point<double, 3>{2. * u, 0., 0.} : point<double, 3>{2. * u, 1., 0.}; };
    auto quadratic = [](double u) { return point<double, 3>{2. * u, 6. * u * (1. - u), 2.}; };
    auto rational = [](double u) {
        if (u >= 0.5)
            return point<double, 3>{2. * u, 1., 2.};
        const double t = 2. * u; // weights 1 and 2 on (0,0,2) (1,0,2)
        return point<double, 3>{2. * t / (1. + t), 0., 2.};
    };
    for (double u : {0., 0.2, 0.4, 0.6, 0.9, 1.})
        for (double v : {0., 0.25, 0.5, 1.})
        {
            INFO("u " << u << " v " << v);
            expect_near(res.surfaces[0].surface->value(u, v), (1. - v) * c1(u) + v * quadratic(u));
            expect_near(res.surfaces[1].surface->value(u, v), (1. - v) * c1(u) + v * rational(u));
        }
}

TEST(tests_iges_geometry, composite_curve_parameter)
{
    // IGES 4.4: the parameter of a 102 runs from 0, each constituent over the length of its own range
    // (T(i) = T(i-1) + PE(i) - PS(i)), whatever the start of these ranges: [3, 3.5], [0, 1] and [7, 9] here
    const std::string dep = "00010000";
    const auto res = read_ok({{.type = 102, .params = params({"3", "3", "5", "7"})},
                              {.type = 126, .params = bspline126(1, {3., 3., 3.5, 3.5}, {1., 1.}, {{0., 0., 0.}, {1., 0., 0.}}, 3., 3.5, true), .status = dep},
                              {.type = 110, .params = line110({1., 0., 0.}, {1., 1., 0.}), .status = dep},
                              {.type = 126, .params = bspline126(1, {7., 7., 9., 9.}, {1., 1.}, {{1., 1., 0.}, {3., 1., 0.}}, 7., 9., true), .status = dep}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto &c = *res.curves[0].curve;
    const auto [a, b] = c.bounds();
    EXPECT_NEAR(a, 0., tol);
    EXPECT_NEAR(b, 3.5, tol);
    expect_near(c.value(0.25), {0.5, 0., 0.});
    expect_near(c.value(0.5), {1., 0., 0.});
    expect_near(c.value(1.), {1., 0.5, 0.});
    expect_near(c.value(1.5), {1., 1., 0.});
    expect_near(c.value(2.5), {2., 1., 0.});
    expect_near(c.value(3.5), {3., 1., 0.});
}

TEST(tests_iges_geometry, revolution_and_tabulated_cylinder_on_a_curve_with_a_break)
{
    // the curve in two pieces at z = 1 turned by pi around the x axis (120), and extruded to z = 3 (122)
    const std::string dep = "00010000";
    const auto res = read_ok({{.type = 120, .params = params({"3", "5", "0.", r(pi)})},
                              {.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = dep},
                              {.type = 126, .params = broken126(1.), .status = dep},
                              {.type = 122, .params = params({"9", "0.", "0.", "3."})},
                              {.type = 126, .params = broken126(0.), .status = dep}});
    ASSERT_EQ(res.surfaces.size(), 2u) << dump(res.report);
    EXPECT_TRUE(res.report.failed.empty()) << dump(res.report);
    ASSERT_EQ(res.surfaces[0].source.de, 1u);
    ASSERT_EQ(res.surfaces[1].source.de, 7u);
    auto c = [](double u, double z) { return u < 0.5 ? point<double, 3>{2. * u, 0., z} : point<double, 3>{2. * u, 1., z}; };
    const auto &rev = *res.surfaces[0].surface;
    const auto &tab = *res.surfaces[1].surface;
    for (double u : {0., 0.2, 0.4, 0.6, 0.9, 1.})
    {
        INFO("u " << u);
        const auto g = c(u, 1.);
        expect_near(rev.value(u, 0.), g);
        expect_near(rev.value(u, 0.5 * pi), {g[0], -g[2], g[1]}); // a quarter turn: (y, z) -> (-z, y)
        expect_near(rev.value(u, pi), {g[0], -g[1], -g[2]});
        const auto p = rev.value(u, 0.3 * pi);
        EXPECT_NEAR(p[0], g[0], tol);
        EXPECT_NEAR(std::hypot(p[1], p[2]), std::hypot(g[1], g[2]), tol);
        for (double v : {0., 0.25, 1.})
            expect_near(tab.value(u, v), c(u, 3. * v));
    }
}

TEST(tests_iges_geometry, bspline_with_a_break_restricted)
{
    // [V0, V1] across the break, from the break and up to the break
    auto broken = [](double v0, double v1) {
        return bspline126(1, {0., 0., 0.5, 0.5, 1., 1.}, std::vector<double>(4, 1.), {{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {2., 1., 0.}}, v0, v1, true);
    };
    const auto res = read_ok({{.type = 126, .params = broken(0.25, 0.75)},
                              {.type = 126, .params = broken(0.5, 1.)},
                              {.type = 126, .params = broken(0., 0.5)}});
    ASSERT_EQ(res.curves.size(), 3u) << dump(res.report);
    EXPECT_TRUE(res.report.failed.empty()) << dump(res.report);
    const auto &across = *curve_of(res, 1).curve;
    EXPECT_EQ(across.bounds(), (std::array<double, 2>{0.25, 0.75}));
    expect_near(across.value(0.25), {0.5, 0., 0.});
    expect_near(across.value(0.4), {0.8, 0., 0.});
    expect_near(across.value(0.6), {1.2, 1., 0.});
    expect_near(across.value(0.75), {1.5, 1., 0.});
    const auto &from = *curve_of(res, 3).curve;
    EXPECT_EQ(from.bounds(), (std::array<double, 2>{0.5, 1.}));
    expect_near(from.value(0.5), {1., 1., 0.});
    expect_near(from.value(0.75), {1.5, 1., 0.});
    expect_near(from.value(1.), {2., 1., 0.});
    const auto &upto = *curve_of(res, 5).curve;
    EXPECT_EQ(upto.bounds(), (std::array<double, 2>{0., 0.5}));
    expect_near(upto.value(0.), {0., 0., 0.});
    expect_near(upto.value(0.25), {0.5, 0., 0.});
    expect_near(upto.value(0.5), {1., 0., 0.});
}

TEST(tests_iges_geometry, bspline_surface_with_a_break)
{
    // 128 of degree 1 x 1 in two pieces along u: the knot 0.5 of multiplicity 2
    std::vector<std::string> p{"3", "1", "1", "1", "0", "0", "1", "0", "0"};
    for (auto x : {0., 0., 0.5, 0.5, 1., 1., 0., 0., 1., 1.})
        p.push_back(r(x));
    for (int i = 0; i < 8; ++i)
        p.push_back(r(1.));
    for (auto x : {0., 0., 0., 1., 0., 0., 1., 0., 1., 2., 0., 1.,
                   0., 1., 0., 1., 1., 0., 1., 1., 1., 2., 1., 1.})
        p.push_back(r(x));
    for (auto b : {0., 1., 0., 1.})
        p.push_back(r(b));
    const auto res = read_ok({{.type = 128, .params = params(p)}});
    ASSERT_EQ(res.surfaces.size(), 1u) << dump(res.report);
    const auto &s = *res.surfaces[0].surface;
    expect_near(s.value(0.25, 0.5), {0.5, 0.5, 0.});
    expect_near(s.value(0.75, 0.5), {1.5, 0.5, 1.});
    expect_near(s.value(1., 1.), {2., 1., 1.});
}

TEST(tests_iges_geometry, bspline_clamped_end_in_composite)
{
    // the second segment of a 102 with an end knot of multiplicity p + 1 and a knot outside its domain
    const std::vector<std::array<double, 3>> before{{9., 9., 9.}, {0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}};
    const auto res = read_ok({{.type = 102, .params = params({"2", "3", "5"})},
                              {.type = 110, .params = line110({-1., 0., 0.}, {0., 0., 0.}), .status = "00010000"},
                              {.type = 126, .params = bspline126(3, {-1., 0., 0., 0., 0., 1., 1., 1., 1.}, std::vector<double>(5, 1.), before, 0., 1., true), .status = "00010000"}});
    ASSERT_EQ(res.curves.size(), 1u) << dump(res.report);
    const auto &c = *res.curves[0].curve;
    const auto [a, b] = c.bounds();
    expect_near(c.value(a), {-1., 0., 0.});
    expect_near(c.value(b), {3., 0., 1.});
}

TEST(tests_iges_geometry, empty_or_foreign_parameter_ranges)
{
    // [V0, V1] empty (0, 0), inverted (1, 0) or outside the knots ([5, 6]): the whole domain of the knots,
    // with a note; the same for a 128 with U0 = U1 = V0 = V1 = 0
    const std::vector<std::array<double, 3>> P{{0., 0., 0.}, {1., 2., 0.}, {2., 2., 0.}, {3., 0., 1.}};
    const std::vector<double> k{0., 0., 0., 0., 1., 1., 1., 1.}, w(4, 1.);
    std::string plane = plane128();
    plane.replace(plane.rfind("0.,1.,0.,1."), 11, "0.,0.,0.,0.");
    const auto res = read_ok({{.type = 126, .params = bspline126(3, k, w, P, 0., 0., true)},
                              {.type = 126, .params = bspline126(3, k, w, P, 1., 0., true)},
                              {.type = 126, .params = bspline126(3, k, w, P, 5., 6., true)},
                              {.type = 128, .params = plane}});
    ASSERT_EQ(res.curves.size(), 3u) << dump(res.report);
    EXPECT_TRUE(res.report.failed.empty()) << dump(res.report);
    for (const auto &c : res.curves)
    {
        EXPECT_EQ(c.curve->bounds(), (std::array<double, 2>{0., 1.}));
        expect_near(c.curve->value(1.), P[3]);
    }
    ASSERT_EQ(res.surfaces.size(), 1u);
    EXPECT_EQ(res.surfaces[0].surface->bounds(), (std::array<double, 4>{0., 1., 0., 1.}));
    EXPECT_EQ(std::ranges::count_if(res.report.notes, [](const IgesIssue &i) { return i.message.find("whole domain of the knots") != std::string::npos; }), 4);
}

TEST(tests_iges_geometry, ruled_surface_between_rails_of_different_weights)
{
    // a rational quarter circle at z = 0 and the same poles of weight 1 at z = 2:
    // S(u, v) = (1 - v) C1(u) + v C2(u) exactly, v included (the second rail also reversed, DIRFLG = 1)
    const double w = std::sqrt(0.5);
    const std::vector<double> k{0., 0., 0., 1., 1., 1.};
    const std::string dep = "00010000";
    const auto res = read_ok({{.type = 118, .params = params({"5", "7", "0", "0"}), .form = 1},
                              {.type = 118, .params = params({"5", "9", "1", "0"}), .form = 1},
                              {.type = 126, .params = bspline126(2, k, {1., w, 1.}, {{1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}}, 0., 1.), .status = dep},
                              {.type = 126, .params = bspline126(2, k, {1., 1., 1.}, {{1., 0., 2.}, {1., 1., 2.}, {0., 1., 2.}}, 0., 1.), .status = dep},
                              {.type = 126, .params = bspline126(2, k, {1., 1., 1.}, {{0., 1., 2.}, {1., 1., 2.}, {1., 0., 2.}}, 0., 1.), .status = dep}});
    ASSERT_EQ(res.surfaces.size(), 2u) << dump(res.report);
    auto c1 = [&](double u) {
        const double b0 = (1. - u) * (1. - u), b1 = 2. * u * (1. - u) * w, b2 = u * u, d = b0 + b1 + b2;
        return point<double, 3>{(b0 + b1) / d, (b1 + b2) / d, 0.};
    };
    auto c2 = [](double u) {
        const double b0 = (1. - u) * (1. - u), b1 = 2. * u * (1. - u), b2 = u * u;
        return point<double, 3>{b0 + b1, b1 + b2, 2.};
    };
    for (const auto &s : res.surfaces)
    {
        INFO("DE " << s.source.de);
        for (double u : {0., 0.3, 0.5, 0.9, 1.})
            for (double v : {0., 0.25, 0.5, 1.})
                expect_near(s.surface->value(u, v), (1. - v) * c1(u) + v * c2(u));
    }
    // a rail of weights all 2 (a polynomial curve): no change of degree
    const auto poly = read_ok({{.type = 118, .params = params({"3", "5", "0", "0"}), .form = 1},
                               {.type = 126, .params = bspline126(1, {0., 0., 1., 1.}, {2., 2.}, {{0., 0., 0.}, {1., 0., 0.}}, 0., 1.), .status = dep},
                               {.type = 126, .params = bspline126(1, {0., 0., 1., 1.}, {1., 1.}, {{0., 0., 2.}, {1., 0., 2.}}, 0., 1.), .status = dep}});
    ASSERT_EQ(poly.surfaces.size(), 1u) << dump(poly.report);
    const auto *bs = dynamic_cast<const BSS3 *>(poly.surfaces[0].surface.get());
    ASSERT_NE(bs, nullptr);
    EXPECT_EQ(bs->degreeU(), 1u);
    expect_near(bs->value(0.25, 0.5), {0.25, 0., 1.});
}

TEST(tests_iges_geometry, composite_pole_bound)
{
    // each 102 lists twice the closed 102 below it: the poles double at each level (3 at the bottom, two
    // lines there and back); 10 levels are read, 20 (2 million poles) fail
    auto nested = [](int levels) {
        std::vector<Ent> ents;
        for (int i = 0; i < levels; ++i)
        {
            const auto below = std::to_string(2 * (i + 1) + 1);
            ents.push_back({.type = 102, .params = params({"2", below, below}), .status = i ? "00010000" : "00000000"});
        }
        const auto l1 = std::to_string(2 * (levels + 1) + 1), l2 = std::to_string(2 * (levels + 2) + 1);
        ents.push_back({.type = 102, .params = params({"2", l1, l2}), .status = "00010000"});
        ents.push_back({.type = 110, .params = line110({0., 0., 0.}, {1., 0., 0.}), .status = "00010000"});
        ents.push_back({.type = 110, .params = line110({1., 0., 0.}, {0., 0., 0.}), .status = "00010000"});
        return ents;
    };
    const auto ten = read_ok(nested(10));
    ASSERT_EQ(ten.curves.size(), 1u) << dump(ten.report);
    const auto *c = dynamic_cast<const BSC3 *>(ten.curves[0].curve.get());
    ASSERT_NE(c, nullptr);
    EXPECT_EQ(c->poles().size(), (std::size_t(1) << 11) + 1);
    const auto twenty = read_ok(nested(20));
    EXPECT_TRUE(twenty.curves.empty());
    ASSERT_EQ(twenty.report.failed.size(), 1u) << dump(twenty.report);
    EXPECT_NE(twenty.report.failed[0].message.find("more than 1000000 poles"), std::string::npos) << dump(twenty.report);
}
