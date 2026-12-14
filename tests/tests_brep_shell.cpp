// Blades as shells: contours cut in pieces skinned one by one (loft_pieces), extended
// together (extrapolated_v_by_lengths), sewn into one shell (sewn_shell), meshed with their
// edges (Mesh::edges).
#include <doctest_gtest.hpp>

#include <gbs-brep/brep>
#include <gbs/bssbuild.h>
#include <gbs/bsstools.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <string>
#include <type_traits>
#include <vector>

using gbs::BSSurface;
using gbs::brep::BuildErrc;
using gbs::brep::Model;
using gbs::brep::ShapeId;
using gbs::Surface;
using gbs::operator-;
using gbs::operator+;
using gbs::brep::sewn_shell;

namespace
{
    // Contours at heights z, cut in two pieces sharing their ends: a cubic side from (0, 0) to
    // (1 + 0.3 z, 0) and a straight edge back, closing it (a corner at each join).
    auto contour_pieces(const std::vector<double> &zs) -> std::vector<std::vector<gbs::BSCurve3d_d>>
    {
        using C = gbs::BSCurve3d_d;
        const std::vector<double> k{0., 0., 0., 0., 0.5, 1., 1., 1., 1.};
        const std::vector<double> ke{0., 0., 1., 1.};
        std::vector<std::vector<C>> pieces(2);
        for (double z : zs)
        {
            pieces[0].push_back(C({{0., 0., z}, {0.3, 0.2 + 0.1 * z, z}, {0.6, 0.25, z}, {0.9 + 0.2 * z, 0.1, z}, {1. + 0.3 * z, 0., z}}, k, 3));
            pieces[1].push_back(C({{1. + 0.3 * z, 0., z}, {0., 0., z}}, ke, 1));
        }
        return pieces;
    }

    const std::vector<double> zs{0., 0.6, 1.5, 2.}, vs{0., 0.3, 0.75, 1.};

    auto shared(const std::vector<BSSurface<double, 3>> &surfaces)
    {
        std::vector<std::shared_ptr<Surface<double, 3>>> srfs;
        for (const auto &s : surfaces)
            srfs.push_back(std::make_shared<BSSurface<double, 3>>(s));
        return srfs;
    }
}

// loft_pieces: each piece skinned on its own at the same parameters, through its curves,
// the pieces sharing their boundaries exactly, rational or not; bad parameters and pieces
// refused.
TEST(tests_brep_shell, loft_pieces)
{
    const auto pieces = contour_pieces(zs);
    const auto s = gbs::loft_pieces(pieces, vs);
    ASSERT_EQ(s.size(), 2u);
    for (size_t k = 0; k < 2; ++k)
        for (size_t i = 0; i < vs.size(); ++i)
        {
            const auto [c1, c2] = pieces[k][i].bounds();
            for (double t : {0., 0.3, 1.})
                ASSERT_LT(gbs::norm(s[k].value(c1 + (c2 - c1) * t, vs[i]) - pieces[k][i].value(c1 + (c2 - c1) * t)), 1e-12);
        }
    const auto [a1, a2, av1, av2] = s[0].bounds();
    const auto [b1, b2, bv1, bv2] = s[1].bounds();
    for (int j = 0; j <= 40; ++j)
    {
        const double t = av1 + (av2 - av1) * j / 40.;
        ASSERT_LT(gbs::norm(s[0].value(a2, t) - s[1].value(b1, t)), 1e-14);
        ASSERT_LT(gbs::norm(s[0].value(a1, t) - s[1].value(b2, t)), 1e-14);
    }

    // rational pieces (a weight off 1 inside the side): rational surfaces, still sharing
    std::vector<std::vector<gbs::BSCurveRational3d_d>> rational(2);
    for (size_t i = 0; i < zs.size(); ++i)
    {
        const auto &side = pieces[0][i];
        rational[0].emplace_back(side.poles(), side.knotsFlats(), std::vector<double>{1., 0.8, 1.3, 0.9, 1.}, 3);
        rational[1].emplace_back(pieces[1][i]);
    }
    const auto r = gbs::loft_pieces(rational, vs);
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(r.front())>, gbs::BSSurfaceRational<double, 3>>);
    for (size_t i = 0; i < vs.size(); ++i)
        for (double t : {0., 0.4, 1.})
            ASSERT_LT(gbs::norm(r[0].value(t, vs[i]) - rational[0][i].value(t)), 1e-12);
    for (int j = 0; j <= 40; ++j)
    {
        const double t = j / 40.;
        ASSERT_LT(gbs::norm(r[0].value(1., t) - r[1].value(0., t)), 1e-14);
        ASSERT_LT(gbs::norm(r[0].value(0., t) - r[1].value(1., t)), 1e-14);
    }

    auto short_piece = pieces;
    short_piece[1].pop_back();
    EXPECT_THROW(gbs::loft_pieces(short_piece, vs), std::invalid_argument);
    EXPECT_THROW(gbs::loft_pieces(pieces, {0., 0.75, 0.3, 1.}), std::invalid_argument);
    EXPECT_THROW(gbs::loft_pieces(pieces, {0., std::numeric_limits<double>::quiet_NaN(), 0.75, 1.}), std::invalid_argument);
    EXPECT_THROW(gbs::loft_pieces(std::vector<std::vector<gbs::BSCurve3d_d>>{{pieces[0][0]}}, {0.}), std::invalid_argument);
    // pieces whose ends part: the edge moved off the end of the side
    auto apart = pieces;
    auto moved = apart[1][2].poles();
    for (auto &p : moved)
        p[1] += 1e-3;
    apart[1][2] = gbs::BSCurve3d_d(moved, apart[1][2].knotsFlats(), 1);
    EXPECT_THROW(gbs::loft_pieces(apart, vs), std::invalid_argument);
}

namespace
{
    // The contour at z = 0 translated by t.
    template <typename C>
    auto translated(const std::vector<C> &piece0, const std::array<double, 3> &t) -> std::vector<C>
    {
        std::vector<C> out;
        for (const auto &c : piece0)
        {
            auto poles = c.poles();
            for (auto &p : poles)
            {
                const double w = std::is_same_v<C, gbs::BSCurveRational3d_d> ? p.back() : 1.;
                for (size_t d = 0; d < 3; ++d)
                    p[d] += w * t[d];
            }
            out.emplace_back(poles, c.knotsFlats(), c.degree());
        }
        return out;
    }

    // Sine of the angle between the v-derivative of a surface and the spine's tangent.
    template <typename S>
    double off_spine(const S &s, const gbs::BSCurve3d_d &spine, double u, double v)
    {
        const auto ds = s.value(u, v, 0, 1);
        const auto t = spine.value(v, 1);
        return gbs::norm(gbs::cross(ds, t)) / (gbs::norm(ds) * gbs::norm(t));
    }

    // Pieces sharing their ends: the last column of poles of each surface is the first of
    // the next, bit for bit.
    template <typename S>
    void expect_shared_columns(const std::vector<S> &s)
    {
        for (size_t k = 0; k + 1 < s.size(); ++k)
        {
            ASSERT_EQ(s[k].knotsFlatsV(), s[k + 1].knotsFlatsV());
            const size_t na = s[k].nPolesU(), nb = s[k + 1].nPolesU();
            for (size_t j = 0; j < s[k].nPolesV(); ++j)
                ASSERT_TRUE(s[k].poles()[na - 1 + j * na] == s[k + 1].poles()[j * nb]);
        }
    }

    // The farthest a skinned piece passes from the piece at z = 0 translated along the
    // spine, spine(v) - spine(0), at u sampled, for v sampled between the sections.
    template <typename S, typename C>
    double off_translated(const S &s, const C &c0, const gbs::BSCurve3d_d &spine)
    {
        double far = 0.;
        const auto [c1, c2] = c0.bounds();
        for (int j = 0; j <= 20; ++j)
        {
            const double v = j / 20.;
            for (int i = 0; i <= 20; ++i)
            {
                const double u = c1 + (c2 - c1) * i / 20.;
                far = std::max(far, gbs::norm(s.value(u, v) - (c0.value(u) + spine.value(v) - spine.value(0.))));
            }
        }
        return far;
    }
}

// loft_pieces guided by a spine. Two sections, the same contour translated from the spine's
// foot at v = 0 to its foot at v = 1, the spine a parabola from (0, 0, 0) to (0, 0, 2) of
// sagitta 0.2 (the distance from its point at v = 0.5 to the chord's midpoint). At both
// ends the v-derivative of the surfaces is along the spine's tangent. What is compared:
// the surfaces against the contour translated along the spine, spine(v) - spine(0), at the
// same u, on a 21 x 21 grid in (u, v). The cubic across the two sections reproduces the
// parabola: 0 up to rounding (measured 5e-16, bound 1e-12); the loft without spine is
// straight between them, off by the sagitta, 0.2 at v = 0.5. Rational pieces likewise.
// The pieces share their boundary columns of poles bit for bit.
TEST(tests_brep_shell, loft_pieces_spine_two_sections)
{
    const gbs::BSCurve3d_d spine({{0., 0., 0.}, {0.4, 0., 1.}, {0., 0., 2.}}, {0., 0., 0., 1., 1., 1.}, 2);
    ASSERT_NEAR(gbs::norm(spine.value(0.5) - gbs::point<double, 3>{0., 0., 1.}), 0.2, 1e-15);
    const auto base = contour_pieces({0.});
    std::vector<std::vector<gbs::BSCurve3d_d>> pieces(2);
    for (size_t k = 0; k < 2; ++k)
        for (double v : {0., 1.})
            pieces[k].push_back(translated(std::vector{base[k][0]}, spine.value(v) - spine.value(0.))[0]);
    const std::vector<double> v{0., 1.};
    const auto s = gbs::loft_pieces(pieces, spine, v);
    ASSERT_EQ(s.size(), 2u);
    double far = 0., far_plain = 0., off = 0.;
    const auto plain = gbs::loft_pieces(pieces, v);
    for (size_t k = 0; k < 2; ++k)
    {
        ASSERT_EQ(s[k].degreeV(), 3u);
        for (size_t i = 0; i < 2; ++i)
            for (double u : {0., 0.3, 1.})
                ASSERT_LT(gbs::norm(s[k].value(u, v[i]) - pieces[k][i].value(u)), 1e-12);
        for (double vi : v)
            for (double u : {0., 0.25, 0.5, 0.75, 1.})
                off = std::max(off, off_spine(s[k], spine, u, vi));
        far = std::max(far, off_translated(s[k], base[k][0], spine));
        far_plain = std::max(far_plain, off_translated(plain[k], base[k][0], spine));
    }
    MESSAGE("two sections along a parabola of sagitta 0.2: off the translated contour " << far << " with the spine, "
            << far_plain << " without; v-derivative off the spine's tangent (sine) " << off);
    CHECK_LT(off, 1e-12);
    CHECK_LT(far, 1e-12);
    CHECK_LT(std::abs(far_plain - 0.2), 1e-12);
    expect_shared_columns(s);

    // rational pieces (weights off 1 inside the side): the same reproduction
    std::vector<gbs::BSCurveRational3d_d> rbase{
        gbs::BSCurveRational3d_d(base[0][0].poles(), base[0][0].knotsFlats(), std::vector<double>{1., 0.8, 1.3, 0.9, 1.}, 3),
        gbs::BSCurveRational3d_d(base[1][0])};
    std::vector<std::vector<gbs::BSCurveRational3d_d>> rational(2);
    for (size_t k = 0; k < 2; ++k)
        for (double vi : v)
            rational[k].push_back(translated(std::vector{rbase[k]}, spine.value(vi) - spine.value(0.))[0]);
    const auto r = gbs::loft_pieces(rational, spine, v);
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(r.front())>, gbs::BSSurfaceRational<double, 3>>);
    double rfar = 0., roff = 0.;
    for (size_t k = 0; k < 2; ++k)
    {
        rfar = std::max(rfar, off_translated(r[k], rbase[k], spine));
        for (double vi : v)
            for (double u : {0., 0.4, 1.})
                roff = std::max(roff, off_spine(r[k], spine, u, vi));
    }
    MESSAGE("rational: off the translated contour " << rfar << ", v-derivative off the spine (sine) " << roff);
    CHECK_LT(rfar, 1e-12);
    CHECK_LT(roff, 1e-12);
    expect_shared_columns(r);
}

// loft_pieces guided by a spine through four sections that change shape (contour_pieces at
// zs), the spine an S-shaped cubic across them, the tangents along the spine's
// (LoftSpineTangent::along_spine, not the default): through every section, the v-derivative
// along the spine's tangent at each, the pieces sharing their boundary columns of poles bit
// for bit, rational pieces too. Refused: a piece without one curve per parameter, parameters
// not increasing or outside the spine's, two consecutive feet at the same point of the spine.
TEST(tests_brep_shell, loft_pieces_spine_sections)
{
    const gbs::BSCurve3d_d spine({{0.5, 0.1, 0.}, {0.8, 0.1, 0.7}, {0.3, 0.2, 1.3}, {0.6, 0.1, 2.}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    const auto pieces = contour_pieces(zs);
    const auto along = gbs::LoftSpineTangent::along_spine;
    const auto s = gbs::loft_pieces(pieces, spine, vs, 3, gbs::brep_default_tolerance<double>, along);
    std::vector<std::vector<gbs::BSCurveRational3d_d>> rational(2);
    for (size_t i = 0; i < zs.size(); ++i)
    {
        const auto &side = pieces[0][i];
        rational[0].emplace_back(side.poles(), side.knotsFlats(), std::vector<double>{1., 0.8, 1.3, 0.9, 1.}, 3);
        rational[1].emplace_back(pieces[1][i]);
    }
    const auto r = gbs::loft_pieces(rational, spine, vs, 3, gbs::brep_default_tolerance<double>, along);
    double off = 0.;
    for (size_t k = 0; k < 2; ++k)
    {
        ASSERT_EQ(s[k].degreeV(), 3u);
        for (size_t i = 0; i < vs.size(); ++i)
            for (double u : {0., 0.3, 0.7, 1.})
            {
                ASSERT_LT(gbs::norm(s[k].value(u, vs[i]) - pieces[k][i].value(u)), 1e-12);
                ASSERT_LT(gbs::norm(r[k].value(u, vs[i]) - rational[k][i].value(u)), 1e-12);
                off = std::max({off, off_spine(s[k], spine, u, vs[i]), off_spine(r[k], spine, u, vs[i])});
            }
    }
    CHECK_LT(off, 1e-10);
    expect_shared_columns(s);
    expect_shared_columns(r);

    auto short_piece = pieces;
    short_piece[1].pop_back();
    EXPECT_THROW(gbs::loft_pieces(short_piece, spine, vs), std::invalid_argument);
    EXPECT_THROW(gbs::loft_pieces(pieces, spine, {0., 0.75, 0.3, 1.}), std::invalid_argument);
    EXPECT_THROW(gbs::loft_pieces(pieces, spine, {0., 0.3, 0.75, 1.5}), std::invalid_argument);
    // a closed spine: its feet at v = 0 and v = 1 are the same point
    const gbs::BSCurve3d_d loop({{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 0., 0.}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    const auto two = contour_pieces({0., 2.});
    std::string what;
    try
    {
        (void)gbs::loft_pieces(two, loop, {0., 1.});
    }
    catch (const std::invalid_argument &e)
    {
        what = e.what();
    }
    CHECK(what.find("same point of the spine") != std::string::npos);
}

// loft_pieces guided by a spine that is not a polynomial: a quarter circle of radius 2 (from
// (0, 0, 0) up z to (2, 0, 2)), interpolated at 41 points (degree 5, its parameter the angle
// over pi / 2). The contour at z = 0 translated along it, compared as for the parabola: off
// the contour translated by spine(v) - spine(0), on a 21 x 21 grid, against the loft without
// spine at the same v and q. Measured: two sections 0.030 (q 3 or 5, degree 3), against 0.59
// without; three sections 3.5e-4 (q 3) and 9.4e-5 (q 5), against 0.060 (degree 2). Rational
// pieces whose shared end weights differ from 1 and from
// one section to the next (0.7, 0.9, 1.1) still share their boundary columns bit for bit.
TEST(tests_brep_shell, loft_pieces_spine_arc)
{
    gbs::points_vector<double, 3> pts;
    std::vector<double> ts;
    for (int i = 0; i <= 40; ++i)
    {
        const double t = i / 40., a = 0.5 * std::numbers::pi * t;
        pts.push_back({2. - 2. * std::cos(a), 0., 2. * std::sin(a)});
        ts.push_back(t);
    }
    const auto spine = gbs::interpolate(pts, ts, 5);
    const auto base = contour_pieces({0.});
    auto along = [&](const std::vector<double> &v) {
        std::vector<std::vector<gbs::BSCurve3d_d>> pieces(2);
        for (size_t k = 0; k < 2; ++k)
            for (double vi : v)
                pieces[k].push_back(translated(std::vector{base[k][0]}, spine.value(vi) - spine.value(0.))[0]);
        return pieces;
    };
    struct Case
    {
        std::vector<double> v;
        size_t q;
        double with, without; // bounds, above the values measured
    };
    for (const auto &[v, q, with, without] : std::vector<Case>{{{0., 1.}, 3, 0.035, 0.55},
                                                                {{0., 1.}, 5, 0.035, 0.55},
                                                                {{0., 0.5, 1.}, 3, 5e-4, 0.05},
                                                                {{0., 0.5, 1.}, 5, 2e-4, 0.05}})
    {
        const auto pieces = along(v);
        const auto s = gbs::loft_pieces(pieces, spine, v, q);
        const auto plain = gbs::loft_pieces(pieces, v, q);
        double far = 0., far_plain = 0., off = 0.;
        for (size_t k = 0; k < 2; ++k)
        {
            far = std::max(far, off_translated(s[k], base[k][0], spine));
            far_plain = std::max(far_plain, off_translated(plain[k], base[k][0], spine));
            for (double vi : v)
                for (double u : {0., 0.5, 1.})
                    off = std::max(off, off_spine(s[k], spine, u, vi));
        }
        MESSAGE(v.size() << " sections, q " << q << " (degree " << s[0].degreeV() << "): off the translated contour " << far
                         << " with the spine, " << far_plain << " without (degree " << plain[0].degreeV() << "); sine " << off);
        CHECK_LT(far, with);
        CHECK_GT(far_plain, without);
        CHECK_LT(off, 1e-12);
        expect_shared_columns(s);
    }

    // rational, the shared end weights off 1 and changing from one section to the next
    const std::vector<double> v{0., 0.5, 1.}, we{0.7, 0.9, 1.1};
    std::vector<std::vector<gbs::BSCurveRational3d_d>> rational(2);
    const auto pieces = along(v);
    for (size_t i = 0; i < v.size(); ++i)
    {
        const auto &side = pieces[0][i];
        rational[0].emplace_back(side.poles(), side.knotsFlats(), std::vector<double>{we[i], 0.8, 1.3, 0.9, we[i]}, 3);
        rational[1].emplace_back(pieces[1][i].poles(), pieces[1][i].knotsFlats(), std::vector<double>{we[i], we[i]}, 1);
    }
    // the same curves, their weights all 2.5 at the second of two sections: interpolated in
    // homogeneous space, the surface between them depends on that scale: 0.39 along the spine's
    // tangent, 0.073 relative to the feet (the default), 0.030 with weights 1 at both
    {
        const auto two = along({0., 1.});
        std::vector<std::vector<gbs::BSCurveRational3d_d>> scaled(2);
        for (size_t k = 0; k < 2; ++k)
            for (size_t i = 0; i < 2; ++i)
                scaled[k].emplace_back(two[k][i].poles(), two[k][i].knotsFlats(),
                                       std::vector<double>(two[k][i].poles().size(), i == 0 ? 1. : 2.5), two[k][i].degree());
        const auto sc = gbs::loft_pieces(scaled, spine, {0., 1.}, 3, gbs::brep_default_tolerance<double>,
                                         gbs::LoftSpineTangent::along_spine);
        const auto rel = gbs::loft_pieces(scaled, spine, {0., 1.});
        double far = 0., far_rel = 0.;
        for (size_t k = 0; k < 2; ++k)
        {
            far = std::max(far, off_translated(sc[k], base[k][0], spine));
            far_rel = std::max(far_rel, off_translated(rel[k], base[k][0], spine));
        }
        MESSAGE("two sections, weights 1 then 2.5: off the translated contour " << far << " along the spine's tangent, "
                                                                                 << far_rel << " relative");
        CHECK_GT(far, 0.1);
        CHECK_LT(far_rel, 0.1);
    }
    const auto r = gbs::loft_pieces(rational, spine, v, 5);
    ASSERT_EQ(r[0].degreeV(), 5u);
    for (size_t k = 0; k < 2; ++k)
        for (size_t i = 0; i < v.size(); ++i)
            for (double u : {0., 0.3, 1.})
                ASSERT_LT(gbs::norm(r[k].value(u, v[i]) - rational[k][i].value(u)), 1e-12);
    expect_shared_columns(r);
}

// loft_pieces guided by a spine: a piece whose two consecutive sections are the same curve
// (every column of poles still there; the surface would shrink to a curve) is refused, rational
// too; a single column that does not move, a point common to all the sections, is accepted.
TEST(tests_brep_shell, loft_pieces_spine_same_section)
{
    const gbs::BSCurve3d_d spine({{0.5, 0.1, 0.}, {0.8, 0.1, 0.7}, {0.3, 0.2, 1.3}, {0.6, 0.1, 2.}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    auto repeated = contour_pieces({0., 0., 2.});
    auto message = [&](const auto &pieces) {
        std::string what;
        try
        {
            (void)gbs::loft_pieces(pieces, spine, {0., 0.5, 1.});
        }
        catch (const std::invalid_argument &e)
        {
            what = e.what();
        }
        return what;
    };
    CHECK(message(repeated).find("the same curve") != std::string::npos);
    std::vector<std::vector<gbs::BSCurveRational3d_d>> rational(2);
    for (size_t k = 0; k < 2; ++k)
        for (const auto &c : repeated[k])
            rational[k].emplace_back(c);
    CHECK(message(rational).find("the same curve") != std::string::npos);

    // the corner at the origin common to every section: one column of poles that does not move
    auto pinned = contour_pieces(zs);
    for (size_t i = 0; i < zs.size(); ++i)
    {
        auto side = pinned[0][i].poles();
        side.front() = {0., 0., 0.};
        pinned[0][i] = gbs::BSCurve3d_d(side, pinned[0][i].knotsFlats(), 3);
        auto edge = pinned[1][i].poles();
        edge.back() = {0., 0., 0.};
        pinned[1][i] = gbs::BSCurve3d_d(edge, pinned[1][i].knotsFlats(), 1);
    }
    const auto s = gbs::loft_pieces(pinned, spine, vs);
    for (size_t k = 0; k < 2; ++k)
        for (size_t i = 0; i < vs.size(); ++i)
            for (double u : {0., 0.5, 1.})
                ASSERT_LT(gbs::norm(s[k].value(u, vs[i]) - pinned[k][i].value(u)), 1e-12);
    expect_shared_columns(s);
}

namespace
{
    // A blade of span 3: a thin profile of chord 1 in two pieces (upper and lower sides,
    // cubic, sharing their ends), turned by twist * t about its quarter chord, scaled by
    // 1 - taper * t and set on the spine at its foot spine(t), t = j / (n - 1) for the
    // section j; rational with the weights w[0] (1 + 0.5 t) and w[1] (1 - 0.3 t) inside each
    // side (1 at the shared ends).
    template <typename C>
    auto blade(const gbs::BSCurve3d_d &spine, size_t n, double twist, double taper, const std::vector<double> &w = {})
        -> std::vector<std::vector<C>>
    {
        const std::vector<double> k{0., 0., 0., 0., 1., 1., 1., 1.};
        const std::vector<std::vector<std::array<double, 2>>> sides{{{-0.25, 0.}, {-0.25, 0.08}, {0.15, 0.1}, {0.75, 0.}},
                                                                   {{0.75, 0.}, {0.35, -0.04}, {-0.25, -0.04}, {-0.25, 0.}}};
        std::vector<std::vector<C>> pieces(2);
        for (size_t j = 0; j < n; ++j)
        {
            const double t = double(j) / double(n - 1), a = twist * t, sc = 1. - taper * t;
            const auto foot = spine.value(t);
            for (size_t k2 = 0; k2 < 2; ++k2)
            {
                gbs::points_vector<double, 3> poles;
                for (const auto &[x, y] : sides[k2])
                    poles.push_back({foot[0] + sc * (std::cos(a) * x - std::sin(a) * y), foot[1] + sc * (std::sin(a) * x + std::cos(a) * y), foot[2]});
                if constexpr (std::is_same_v<C, gbs::BSCurveRational3d_d>)
                    pieces[k2].emplace_back(poles, k, std::vector<double>{1., w[0] * (1. + 0.5 * t), w[1] * (1. - 0.3 * t), 1.}, 3);
                else
                    pieces[k2].emplace_back(poles, k, 3);
            }
        }
        return pieces;
    }

    // kappa * L: the largest curvature of the iso-u curves (along v) times the span L, on
    // 11 x 401 points of each surface.
    template <typename S>
    double kappa_l(const std::vector<S> &s, double span)
    {
        double kmax = 0.;
        for (const auto &f : s)
        {
            const auto [u1, u2, v1, v2] = f.bounds();
            for (int i = 0; i <= 10; ++i)
                for (int j = 0; j <= 400; ++j)
                {
                    const double u = u1 + (u2 - u1) * i / 10., v = v1 + (v2 - v1) * j / 400.;
                    const auto d1 = f.value(u, v, 0, 1), d2 = f.value(u, v, 0, 2);
                    const double n1 = gbs::norm(d1);
                    kmax = std::max(kmax, gbs::norm(gbs::cross(d1, d2)) / (n1 * n1 * n1));
                }
        }
        return kmax * span;
    }
}

namespace
{
    // Spines of span 3: a parabola leaning and bending, an S-shaped cubic, 60 degrees of a
    // circle of radius 3 (interpolated at 41 points, degree 5).
    auto twisted_spines() -> std::vector<gbs::BSCurve3d_d>
    {
        gbs::points_vector<double, 3> pts;
        std::vector<double> ts;
        for (int i = 0; i <= 40; ++i)
        {
            const double t = i / 40., a = std::numbers::pi / 3. * t;
            pts.push_back({3. - 3. * std::cos(a), 0., 3. * std::sin(a)});
            ts.push_back(t);
        }
        return {gbs::BSCurve3d_d({{0., 0., 0.}, {0.8, 0., 1.5}, {0., 0.3, 3.}}, {0., 0., 0., 1., 1., 1.}, 2),
                gbs::BSCurve3d_d({{0., 0., 0.}, {1., 0., 1.}, {-0.6, 0.3, 2.}, {0.4, 0., 3.}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3),
                gbs::interpolate(pts, ts, 5)};
    }

    auto even(size_t n) -> std::vector<double>
    {
        std::vector<double> v(n);
        for (size_t j = 0; j < n; ++j)
            v[j] = double(j) / double(n - 1);
        return v;
    }

    constexpr auto relative = gbs::LoftSpineTangent::relative;
}

// Sections that twist (0.5 or 1.5 rad over the span) and shrink (by 0.4), on curved spines:
// kappa L, the largest curvature along v times the span, for the loft without spine, along
// the spine's tangent (along_spine) and relative to the feet (the default). Along the spine's tangent every
// column is forced parallel to it at each section and the surfaces swing between them
// (kappa L 3.9 to 23 from 4 sections); relative to the feet they are as smooth as without the
// spine, within 1 % (measured 1e-4 at most). Through two sections the loft without spine is
// straight (0): relative stays below along the spine's tangent.
TEST(tests_brep_shell, loft_pieces_spine_relative_twisted)
{
    const auto spines = twisted_spines();
    for (size_t sp = 0; sp < spines.size(); ++sp)
        for (size_t n : {2u, 4u, 6u, 9u})
            for (double twist : {0.5, 1.5})
            {
                const auto &spine = spines[sp];
                const auto pieces = blade<gbs::BSCurve3d_d>(spine, n, twist, 0.4);
                const auto v = even(n);
                const auto r = gbs::loft_pieces(pieces, spine, v, 3, gbs::brep_default_tolerance<double>, relative);
                const double plain = kappa_l(gbs::loft_pieces(pieces, v), 3.);
                const double along = kappa_l(gbs::loft_pieces(pieces, spine, v, 3, gbs::brep_default_tolerance<double>, gbs::LoftSpineTangent::along_spine), 3.);
                const double rel = kappa_l(r, 3.);
                MESSAGE("spine " << sp << ", " << n << " sections, twist " << twist << ": kappa L " << plain << " without spine, "
                                 << along << " along its tangent, " << rel << " relative");
                if (n > 2)
                {
                    CHECK_LE(rel, 1.01 * plain);
                    CHECK_GT(along, 1.1 * plain);
                }
                CHECK_LT(rel, along);
                for (size_t k = 0; k < 2; ++k)
                    for (size_t i = 0; i < n; ++i)
                        for (double u : {0., 0.5, 1.})
                            ASSERT_LT(gbs::norm(r[k].value(u, v[i]) - pieces[k][i].value(u)), 1e-12);
                expect_shared_columns(r);
            }
}

// Relative to the feet, a section translated along the spine: the spine's own derivative at
// each section, as along its tangent. Two sections along the parabola of sagitta 0.2: exact
// to rounding; along the quarter circle of radius 2: the same as along the spine's tangent
// (both the spine's derivative, the same Hermite cubic). Rational blades (weights inside
// changing from one section to the next): every weight of the surfaces positive, the shared
// columns bit for bit. The same refusals.
TEST(tests_brep_shell, loft_pieces_spine_relative_exact_and_rational)
{
    const auto tol = gbs::brep_default_tolerance<double>;
    {
        const gbs::BSCurve3d_d spine({{0., 0., 0.}, {0.4, 0., 1.}, {0., 0., 2.}}, {0., 0., 0., 1., 1., 1.}, 2);
        const auto base = contour_pieces({0.});
        std::vector<std::vector<gbs::BSCurve3d_d>> pieces(2);
        for (size_t k = 0; k < 2; ++k)
            for (double v : {0., 1.})
                pieces[k].push_back(translated(std::vector{base[k][0]}, spine.value(v) - spine.value(0.))[0]);
        const auto r = gbs::loft_pieces(pieces, spine, {0., 1.}, 3, tol, relative);
        double far = 0., off = 0.;
        for (size_t k = 0; k < 2; ++k)
        {
            far = std::max(far, off_translated(r[k], base[k][0], spine));
            for (double vi : {0., 1.})
                for (double u : {0., 0.5, 1.})
                    off = std::max(off, off_spine(r[k], spine, u, vi));
        }
        MESSAGE("relative, parabola: off the translated contour " << far << ", sine " << off);
        CHECK_LT(far, 1e-12);
        CHECK_LT(off, 1e-12);
        expect_shared_columns(r);
    }
    {
        gbs::points_vector<double, 3> pts;
        std::vector<double> ts;
        for (int i = 0; i <= 40; ++i)
        {
            const double t = i / 40., a = 0.5 * std::numbers::pi * t;
            pts.push_back({2. - 2. * std::cos(a), 0., 2. * std::sin(a)});
            ts.push_back(t);
        }
        const auto spine = gbs::interpolate(pts, ts, 5);
        const auto base = contour_pieces({0.});
        for (const auto &v : std::vector<std::vector<double>>{{0., 1.}, {0., 0.5, 1.}})
        {
            std::vector<std::vector<gbs::BSCurve3d_d>> pieces(2);
            for (size_t k = 0; k < 2; ++k)
                for (double vi : v)
                    pieces[k].push_back(translated(std::vector{base[k][0]}, spine.value(vi) - spine.value(0.))[0]);
            const auto r = gbs::loft_pieces(pieces, spine, v, 3, tol, relative);
            const auto a = gbs::loft_pieces(pieces, spine, v, 3, tol, gbs::LoftSpineTangent::along_spine);
            double far = 0., far_along = 0.;
            for (size_t k = 0; k < 2; ++k)
            {
                far = std::max(far, off_translated(r[k], base[k][0], spine));
                far_along = std::max(far_along, off_translated(a[k], base[k][0], spine));
            }
            MESSAGE("relative, quarter circle, " << v.size() << " sections: off the translated contour " << far << ", along the tangent " << far_along);
            CHECK_LE(far, far_along + 1e-12);
        }
    }
    // rational blades, weights inside changing along the span
    const auto spines = twisted_spines();
    double wmin = 1.;
    for (const auto &spine : spines)
        for (size_t n : {2u, 4u, 9u})
            for (const auto &w : std::vector<std::array<double, 2>>{{0.8, 1.3}, {0.3, 3.}})
            {
                const auto pieces = blade<gbs::BSCurveRational3d_d>(spine, n, 1.5, 0.4, {w[0], w[1]});
                const auto v = even(n);
                const auto r = gbs::loft_pieces(pieces, spine, v, 3, tol, relative);
                static_assert(std::is_same_v<std::remove_cvref_t<decltype(r.front())>, gbs::BSSurfaceRational<double, 3>>);
                for (const auto &f : r)
                    for (const auto &p : f.poles())
                        wmin = std::min(wmin, p.back());
                for (size_t k = 0; k < 2; ++k)
                    for (size_t i = 0; i < n; ++i)
                        for (double u : {0., 0.4, 1.})
                            ASSERT_LT(gbs::norm(r[k].value(u, v[i]) - pieces[k][i].value(u)), 1e-12);
                expect_shared_columns(r);
                if (n > 2)
                    CHECK_LE(kappa_l(r, 3.), 1.01 * kappa_l(gbs::loft_pieces(pieces, v), 3.));
            }
    MESSAGE("rational, relative: smallest weight of the surfaces' poles " << wmin);
    CHECK_GT(wmin, 0.);

    // the same refusals
    const auto &spine = spines[1];
    const auto pieces = blade<gbs::BSCurve3d_d>(spine, 4, 1., 0.4);
    const gbs::BSCurve3d_d loop({{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 0., 0.}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    auto message = [&](auto &&f) {
        std::string what;
        try
        {
            (void)f();
        }
        catch (const std::invalid_argument &e)
        {
            what = e.what();
        }
        return what;
    };
    CHECK(message([&] { return gbs::loft_pieces(pieces, spine, {0., 0.5, 0.3, 1.}, 3, tol, relative); }).find("increasing") != std::string::npos);
    CHECK(message([&] { return gbs::loft_pieces(pieces, spine, {0., 0.3, 0.6, 1.5}, 3, tol, relative); }).find("within the spine") != std::string::npos);
    const auto two = blade<gbs::BSCurve3d_d>(loop, 2, 1., 0.4);
    CHECK(message([&] { return gbs::loft_pieces(two, loop, {0., 1.}, 3, tol, relative); }).find("same point of the spine") != std::string::npos);
    auto same = pieces;
    for (auto &piece : same)
        piece[1] = piece[0];
    CHECK(message([&] { return gbs::loft_pieces(same, spine, even(4), 3, tol, relative); }).find("the same curve") != std::string::npos);
}

// Pieces lofted with many sections keep their shared columns of poles bit for bit, at both
// joins of the closed contour: each column is solved on its own. Solved together, the blocked
// solve of the larger systems rounded a column by its place among the others: with the spine,
// two poles differed from 5 sections on (both tangents); without it, at 10 sections (q 3 and 5).
TEST(tests_brep_shell, loft_pieces_shared_columns_many_sections)
{
    auto both_joins = [](const auto &s) {
        const size_t na = s[0].nPolesU(), nb = s[1].nPolesU();
        size_t differ = 0;
        for (size_t j = 0; j < s[0].nPolesV(); ++j)
            differ += !(s[0].poles()[na - 1 + j * na] == s[1].poles()[j * nb]) + !(s[0].poles()[j * na] == s[1].poles()[nb - 1 + j * nb]);
        return differ;
    };
    const auto tol = gbs::brep_default_tolerance<double>;
    const auto spine = twisted_spines()[1];
    for (size_t n : {5u, 9u, 10u, 16u})
        for (size_t q : {3u, 5u})
        {
            const auto v = even(n);
            const auto p = blade<gbs::BSCurve3d_d>(spine, n, 1.5, 0.4);
            const auto r = blade<gbs::BSCurveRational3d_d>(spine, n, 1.5, 0.4, {0.8, 1.3});
            for (auto t : {gbs::LoftSpineTangent::relative, gbs::LoftSpineTangent::along_spine})
            {
                CHECK_EQ(both_joins(gbs::loft_pieces(p, spine, v, q, tol, t)), 0u);
                CHECK_EQ(both_joins(gbs::loft_pieces(r, spine, v, q, tol, t)), 0u);
            }
            CHECK_EQ(both_joins(gbs::loft_pieces(p, v, q)), 0u);
            CHECK_EQ(both_joins(gbs::loft_pieces(r, v, q)), 0u);
        }
}

// loft_pieces with a spine refuses a rational surface with a pole whose weight is not positive
// (both tangents): the blade's weights scaled by a factor per section, alternately 0.2 and 5,
// from 4 sections on (the loft without spine, which refuses nothing, has poles of weight -11
// to -101 there). Factors from 0.7 to 1.3 build, every weight of the surfaces positive.
TEST(tests_brep_shell, loft_pieces_spine_weights)
{
    const auto spine = twisted_spines()[1];
    const auto tol = gbs::brep_default_tolerance<double>;
    auto weighted = [&](size_t n, auto factor) {
        const auto p = blade<gbs::BSCurve3d_d>(spine, n, 1.5, 0.4);
        std::vector<std::vector<gbs::BSCurveRational3d_d>> r(2);
        for (size_t k = 0; k < 2; ++k)
            for (size_t j = 0; j < n; ++j)
            {
                const double w = factor(j, double(j) / double(n - 1));
                r[k].emplace_back(p[k][j].poles(), p[k][j].knotsFlats(), std::vector<double>{w, 0.8 * w, 1.3 * w, w}, 3);
            }
        return r;
    };
    for (size_t n : {4u, 6u, 9u})
        for (size_t q : {3u, 5u})
            for (auto t : {gbs::LoftSpineTangent::relative, gbs::LoftSpineTangent::along_spine})
            {
                const auto v = even(n);
                std::string what;
                try
                {
                    (void)gbs::loft_pieces(weighted(n, [](size_t j, double) { return j % 2 ? 5. : 0.2; }), spine, v, q, tol, t);
                }
                catch (const std::invalid_argument &e)
                {
                    what = e.what();
                }
                CHECK(what.find("weight that is not positive; lower the degree across the sections") != std::string::npos);
                const auto s = gbs::loft_pieces(weighted(n, [](size_t j, double x) { return 1. + 0.3 * std::sin(7. * x + double(j)); }), spine, v, q, tol, t);
                for (const auto &f : s)
                    for (const auto &pw : f.poles())
                        CHECK_GT(pw.back(), 0.);
            }
}

// A skinned contour (loft_pieces), extended past its ends (extrapolated_v_by_lengths), as one
// shell (sewn_shell): every join one edge of two faces, the open ends free; its mesh draws
// every edge once, by the points its faces share. Faces that do not sew into one shell are
// refused, the model left as it was.
TEST(tests_brep_shell, sewn_shell_of_pieces)
{
    const auto surfaces = gbs::extrapolated_v_by_lengths(gbs::loft_pieces(contour_pieces(zs), vs), {0.1, 0.1});
    Model<double> m;
    auto sewn = sewn_shell(m, shared(surfaces));
    ASSERT_TRUE(sewn.has_value());
    ASSERT_EQ(sewn->faces.size(), 2u);
    ASSERT_EQ(sewn->report.merged.size(), 2u);     // the two joins
    ASSERT_EQ(sewn->report.free_edges.size(), 4u); // the ends, two per face
    ASSERT_EQ(sewn->report.rejected.size(), 2u);   // the ends of the side and of the edge, apart
    std::map<std::uint32_t, int> uses;
    for (auto f : sewn->faces)
        for (auto w : m.face(f).wires)
            for (const auto &ce : m.wire(w).coedges)
                ++uses[ce.edge.index];
    ASSERT_EQ(std::ranges::count_if(uses, [](const auto &u) { return u.second == 2; }), 2);

    const auto mesh = gbs::brep::mesh(m, ShapeId{sewn->shell});
    ASSERT_TRUE(mesh.has_value());
    ASSERT_EQ(mesh->edges.size(), uses.size());
    for (const auto &line : mesh->edges)
    {
        ASSERT_GE(line.vertices.size(), 2u);
        const auto &e = m.edge(line.edge);
        ASSERT_LT(gbs::norm(mesh->vertices[line.vertices.front()] - m.vertex(e.v1).pnt), 1e-9);
        ASSERT_LT(gbs::norm(mesh->vertices[line.vertices.back()] - m.vertex(e.v2).pnt), 1e-9);
        // each point a vertex of the triangles: the faces share them
        for (auto vtx : line.vertices)
            ASSERT_TRUE(std::ranges::any_of(mesh->triangles, [&](const auto &t) { return std::ranges::contains(t, vtx); }));
    }

    // Surfaces apart: no single shell, nothing left in the model.
    auto apart = gbs::loft_pieces(contour_pieces(zs), vs);
    auto moved = apart[1].poles();
    for (auto &p : moved)
        p[2] += 5.;
    apart[1] = BSSurface<double, 3>(moved, apart[1].knotsFlatsU(), apart[1].knotsFlatsV(), apart[1].degreeU(), apart[1].degreeV());
    Model<double> m2;
    auto fail = sewn_shell(m2, shared(apart));
    ASSERT_FALSE(fail.has_value());
    ASSERT_EQ(fail.error().code, BuildErrc::Disconnected);
    ASSERT_TRUE(m2.empty());
}

// Two halves of a Moebius strip sew into one shell that cannot be oriented: refused, nothing
// left in the model.
TEST(tests_brep_shell, sewn_shell_not_orientable)
{
    const double w = 0.3, pi = std::numbers::pi;
    auto half = [&](double s1) {
        std::vector<gbs::BSCurve3d_d> lines;
        std::vector<double> v;
        for (int j = 0; j <= 4; ++j)
        {
            const double s = s1 + pi * j / 4.;
            auto at = [&](double t) { return std::array<double, 3>{(1. + t * std::cos(s / 2.)) * std::cos(s), (1. + t * std::cos(s / 2.)) * std::sin(s), t * std::sin(s / 2.)}; };
            lines.emplace_back(gbs::points_vector_3d_d{at(-w), at(w)}, std::vector<double>{0., 0., 1., 1.}, 1);
            v.push_back(s);
        }
        return gbs::loft(lines, v, 3);
    };
    Model<double> m;
    auto r = sewn_shell(m, shared({half(0.), half(pi)}));
    ASSERT_FALSE(r.has_value());
    ASSERT_EQ(r.error().code, BuildErrc::ShellNotOrientable);
    ASSERT_TRUE(m.empty());
}

// A sewing tolerance above the width of a thin piece (a blunt trailing edge 2e-5 thick, sewn
// at 1e-4): its face keeps its four sides, the shell its three joins.
TEST(tests_brep_shell, sewn_shell_thin_piece)
{
    using C = gbs::BSCurve3d_d;
    const double thick = 2e-5;
    const std::vector<double> k{0., 0., 0., 1., 1., 1.}, ke{0., 0., 1., 1.};
    std::vector<std::vector<C>> pieces(3);
    for (double z : zs)
    {
        const double c = 1. + 0.2 * z;
        pieces[0].push_back(C({{0., 0., z}, {0.5 * c, 0.3, z}, {c, 0., z}}, k, 2));               // side 1, over
        pieces[1].push_back(C({{c, 0., z}, {c, -thick, z}}, ke, 1));                              // trailing edge
        pieces[2].push_back(C({{c, -thick, z}, {0.5 * c, -0.3, z}, {0., 0., z}}, k, 2));          // side 2, under
    }
    Model<double> m;
    gbs::brep::SewOptions<double> opts;
    opts.tol = 1e-4;
    auto sewn = sewn_shell(m, shared(gbs::loft_pieces(pieces, vs)), opts);
    ASSERT_TRUE(sewn.has_value());
    ASSERT_EQ(sewn->report.merged.size(), 3u);
    for (auto f : sewn->faces)
    {
        ASSERT_LE(m.face(f).tol, gbs::brep_default_tolerance<double>);
        for (auto wid : m.face(f).wires)
            for (const auto &ce : m.wire(wid).coedges)
                ASSERT_FALSE(m.edge(ce.edge).degenerate);
    }
}
