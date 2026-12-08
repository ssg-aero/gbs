// The support of a fillet: the surface of each face continued past the face, where the contacts
// are sought. A fold of its offset past the face no longer refuses; a fold on the face refuses
// with the limit of the face (docs/sources/design/brep_fillet_blade_root.md, PR 1).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-io/brep_json.h>
#include <gbs/bscinterp.h>
#include <gbs/bscbuild.h>

#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    const point<T, 3> X{1., 0., 0.}, Y{0., 1., 0.}, Z{0., 0., 1.};

    /// The edge of the solid passing nearest p (17 points along each).
    EdgeId edge_near(const Model<T> &m, SolidId s, const point<T, 3> &p)
    {
        EdgeId best{};
        T gap = 1e300;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto &ed = m.edge(e);
            if (ed.degenerate)
                continue;
            for (int i = 0; i <= 16; ++i)
                if (const T d = norm(ed.curve->value(ed.u1 + (ed.u2 - ed.u1) * T(i) / 16.) - p); d < gap)
                    gap = d, best = e;
        }
        return best;
    }

    /// Below the limit the fillet is built (the solid valid), above it refused for the curvature
    /// with that limit within 2 %.
    template <typename F>
    void sweep(F &&fillet_at, T limit)
    {
        for (const T x : {0.5, 0.9, 0.97})
        {
            INFO("r = " << x << " limit");
            const auto r = fillet_at(x * limit);
            INFO((r ? std::string("built") : r.error().message));
            CHECK(r.has_value());
        }
        for (const T x : {1.03, 1.1, 1.5})
        {
            INFO("r = " << x << " limit");
            const auto r = fillet_at(x * limit);
            REQUIRE_FALSE(r.has_value());
            INFO(r.error().message);
            CHECK_EQ(r.error().reason, RefusalReason::Curvature);
            CHECK_LT(std::abs(r.error().limit / limit - 1.), 0.02);
        }
    }
}

TEST(tests_brep_fillet_support, leading_edge_continued_below_its_root)
{
    // the root of a compressor blade on its hub, near the leading edge (a piece of the fluid
    // around it, its faces cut to that box): the face of the leading edge, 0.57 mm along the hub
    // and 0.09 mm in radius, lies on a surface that goes on below the hub; continued there, its
    // offset at 1 or 2 mm folds. That fold, off the face, refused the fillet of the root edge as a
    // radius beyond a radius of curvature, its limit NaN (the face is convex toward the ball). The
    // continuation is cut back where it folds: the refusal was then that of a ball wider than the
    // face of the leading edge, its contact running off it. At the second try of the fillet
    // (brep_fillet_blade_root.md, section 10), the supports reach as far as measured on them and
    // the centre line is chosen nearest the balls: the geometry is built, its contacts on the
    // faces
    Model<T> m = unwrap(io::read_brep_file<T>(std::string(GBS_TESTS_IN_DIR) + "/blade_root_leading_edge.json"));
    const auto s = m.template ids<SolidId>().front();
    REQUIRE(check(m, ShapeId{s}).ok());
    EdgeId root{};
    for (auto e : explore<EdgeId>(m, ShapeId{s}))
    {
        std::vector<std::string> names;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            if (std::ranges::contains(explore<EdgeId>(m, ShapeId{f}), e))
                names.emplace_back(m.name(ShapeId{f}));
        std::ranges::sort(names);
        if (names == std::vector<std::string>{"blade_le", "hub"})
            root = e;
    }
    REQUIRE(m.alive(root));
    for (const T r : {0.002, 0.001})
    {
        INFO("r " << r);
        const auto g = fillet_geometry(m, s, root, r);
        INFO((g ? std::string("built") : g.error().message));
        REQUIRE(g.has_value());
        FilletOptions<T> o;
        CHECK_LE(g->deviation, o.approx_tol);
        for (const auto &ct : g->contacts)
            CHECK_LE(ct.deviation, o.approx_tol);
        // (that edge alone: its blend is wider than the sides at its ends, refused so; the three
        // edges of the root are built at 1 mm, tests_brep_fillet_narrow_face)
        const auto f = fillet(m, s, std::vector<EdgeId>{root}, r);
        REQUIRE_FALSE(f.has_value());
        CHECK_NE(f.error().reason, RefusalReason::Curvature);
        CHECK_NE(f.error().message.find("a blend wider than a face at an end of its edge"), std::string::npos);
    }
}

TEST(tests_brep_fillet_support, limit_on_a_cylinder_kept)
{
    // the top edge of a cylinder of radius 0.5: built under the radius of the cylinder, refused
    // above it with that limit (as before the change: the offset of a cylinder does not depend on
    // its box; the refusal and its limit on the face are kept)
    Model<T> m;
    const ax2<T, 3> ax{{{0., 0., 0.}, Z, X}};
    const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(0.5, 0.5, ax)));
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-1., 1., -1., 1.}), unwrap(make_wire(m, std::vector<EdgeId>{e}))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 1.})).shape).front();
    const auto top = edge_near(m, s, {0.5 * std::cos(1.), 0.5 * std::sin(1.), 1.});
    sweep([&](T r) { return fillet(m, s, std::vector<EdgeId>{top}, r); }, 0.5);
}

TEST(tests_brep_fillet_support, limit_on_a_bspline_face_kept)
{
    // the prism of half an ellipse (a = 1, b = 0.3, interpolated: a B-spline side face), its top
    // arc: the radius of curvature b^2 / a = 0.09 at the tips, on the face. The geometry of the
    // fillet made under it, refused above it with that limit (as before the change: the fold is
    // on the face itself; its limit now read on the face, within 2 % still)
    Model<T> m;
    const T a = 1., b = 0.3;
    std::vector<constrType<T, 3, 1>> q;
    std::vector<T> t;
    for (int i = 0; i <= 64; ++i)
    {
        t.push_back(pi * T(i) / 64.);
        q.push_back({point<T, 3>{a * std::cos(t.back()), b * std::sin(t.back()), 0.}});
    }
    const auto half = std::make_shared<BSCurve<T, 3>>(interpolate<T, 3>(q, t, std::size_t{3}));
    const auto v0 = unwrap(make_vertex(m, point<T, 3>{a, 0., 0.})), v1 = unwrap(make_vertex(m, point<T, 3>{-a, 0., 0.}));
    const std::vector<EdgeId> w{unwrap(make_edge(m, half, 0., pi, v0, v1)), unwrap(make_edge(m, v1, v0))};
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, w))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 1.})).shape).front();
    const auto arc = edge_near(m, s, {0., b, 1.});
    sweep([&](T r) { return fillet_geometry(m, s, arc, r); }, b * b / a);
}

namespace
{
    /// The volume taken off a solid of revolution about z by the fillet of radius rho of its
    /// corner at (r2, h) between its top (toward the axis) and its side down to (r1, 0): Pappus,
    /// 2 pi times the first moment about the axis of the meridian piece between the corner and the
    /// arc (polygon of 4000 points on the arc).
    T taken_off(T r1, T r2, T h, T rho)
    {
        const std::array<T, 2> c{r2, h}, a{-1., 0.};
        const T l0 = std::hypot(r1 - r2, h);
        const std::array<T, 2> b{(r1 - r2) / l0, -h / l0};
        const T th = std::acos(a[0] * b[0] + a[1] * b[1]), L = rho / std::tan(th / 2.);
        const std::array<T, 2> t1{c[0] + L * a[0], c[1] + L * a[1]}, t2{c[0] + L * b[0], c[1] + L * b[1]};
        std::array<T, 2> bis{a[0] + b[0], a[1] + b[1]};
        const T nb = std::hypot(bis[0], bis[1]);
        bis = {bis[0] / nb, bis[1] / nb};
        const std::array<T, 2> o{c[0] + rho / std::sin(th / 2.) * bis[0], c[1] + rho / std::sin(th / 2.) * bis[1]};
        const T a1 = std::atan2(t1[1] - o[1], t1[0] - o[0]);
        T a2 = std::atan2(t2[1] - o[1], t2[0] - o[0]);
        while (a2 > a1)
            a2 -= 2. * pi;
        if (a1 - a2 > pi)
            a2 += 2. * pi;
        std::vector<std::array<T, 2>> P{c};
        const int n = 4000;
        for (int i = 0; i <= n; ++i)
            P.push_back({o[0] + rho * std::cos(a1 + (a2 - a1) * i / n), o[1] + rho * std::sin(a1 + (a2 - a1) * i / n)});
        T mx = 0.;
        for (std::size_t i = 0; i < P.size(); ++i)
        {
            const auto &p = P[i], &q = P[(i + 1) % P.size()];
            mx += (p[0] + q[0]) * (p[0] * q[1] - q[0] * p[1]) / 6.;
        }
        return 2. * pi * std::abs(mx);
    }
}

TEST(tests_brep_fillet_support, top_of_a_truncated_cone)
{
    // a truncated cone (radii 3 at the bottom and 1 at the top, height 2: a half angle of 45
    // degrees), the edge of its top: the radius of curvature of the side there, r2 / cos 45 = sqrt 2.
    // The cone continued past the top toward its apex: its offset inward crosses the apex there,
    // which refused every radius from 0.6 with a wrong limit (0.566, then 0.0028). Now built up to
    // the limit, the volume taken off that of the closed form; refused above it with the limit
    // sqrt 2. At the scale 1e-3 the volume is measured within 1e-4 of the unit volume only (the
    // same error on fillets built before the change: the quadrature of signed_volume there)
    const T r1 = 3., r2 = 1., h = 2., limit = std::sqrt(2.);
    for (const T k : {1., 1e-3, 1e3})
    {
        INFO("scale " << k);
        Model<T> m;
        const std::array<point<T, 3>, 4> P{{{0., 0., 0.}, {r1 * k, 0., 0.}, {r2 * k, 0., h * k}, {0., 0., h * k}}};
        std::vector<EdgeId> es;
        for (int i = 0; i < 4; ++i)
            es.push_back(unwrap(make_edge(m, P[i], P[(i + 1) % 4], 1e-9 * k)));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, {0., -1., 0.}, X}}, std::array<T, 4>{-20. * k, 20. * k, -20. * k, 20. * k}),
                                        unwrap(make_wire(m, es, 1e-9 * k))));
        SweepOptions<T> so;
        so.tol = 1e-9 * k;
        const auto s = explore<SolidId>(m, unwrap(make_revolution(m, f, ax1<T, 3>{{{0., 0., 0.}, Z}}, 2. * pi, so)).shape).front();
        REQUIRE(check(m, ShapeId{s}).ok());
        const auto top = edge_near(m, s, {r2 * k * std::cos(1.), r2 * k * std::sin(1.), h * k});
        const T v0 = signed_volume(m, m.solid(s).outer, 512);
        FilletOptions<T> o;
        o.tol = 1e-6 * k;
        o.approx_tol = 1e-5 * k;
        for (const T x : {0.6 / limit, 0.9, 0.97})
        {
            INFO("r = " << x << " limit");
            const auto r = fillet(m, s, std::vector<EdgeId>{top}, x * limit * k, o);
            INFO((r ? std::string("built") : r.error().message));
            REQUIRE(r.has_value());
            REQUIRE(check(m, ShapeId{*r}).ok());
            const auto msh = mesh(m, ShapeId{*r});
            REQUIRE(msh.has_value());
            CHECK_EQ(open_sides(*msh), 0u);
            CHECK_LT(std::abs((v0 - signed_volume(m, m.solid(*r).outer, 512)) / (k * k * k) - taken_off(r1, r2, h, x * limit)), k < 1. ? 1e-4 : 1e-7);
        }
        for (const T x : {1.03, 1.1})
        {
            INFO("r = " << x << " limit");
            const auto r = fillet(m, s, std::vector<EdgeId>{top}, x * limit * k, o);
            REQUIRE_FALSE(r.has_value());
            INFO(r.error().message);
            CHECK_EQ(r.error().reason, RefusalReason::Curvature);
            CHECK_LT(std::abs(r.error().limit / (limit * k) - 1.), 0.02);
        }
    }
}

TEST(tests_brep_fillet_support, limit_at_the_radius_asked)
{
    // a disc of radius 1 bounded by an exact NURBS circle (its side a rational B-spline of constant
    // curvature 1), the edge of its top at a radius 5e-10 under 1: the offset of the side found to
    // fold at the radius asked itself (its margin 5e-10, under offset_fold). The limit is given,
    // that radius (exclusive: refused); it was NaN
    Model<T> m;
    const auto circle = std::make_shared<BSCurveRational<T, 3>>(build_circle<T, 3>(1.));
    const auto [u1, u2] = circle->bounds();
    const auto v = unwrap(make_vertex(m, circle->value(u1)));
    const auto e = unwrap(make_edge(m, circle, u1, u2, v, v));
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-2., 2., -2., 2.}), unwrap(make_wire(m, std::vector<EdgeId>{e}))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 1.})).shape).front();
    const auto top = edge_near(m, s, {std::cos(1.), std::sin(1.), 1.});
    const T r = 1. - 5e-10;
    const auto g = fillet_geometry(m, s, top, r);
    REQUIRE_FALSE(g.has_value());
    INFO(g.error().message);
    CHECK_EQ(g.error().reason, RefusalReason::Curvature);
    REQUIRE(std::isfinite(g.error().limit));
    CHECK_LE(g.error().limit, r);
    CHECK_LT(std::abs(g.error().limit - 1.), 1e-6);
}

