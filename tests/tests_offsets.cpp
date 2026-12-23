#include <doctest_gtest.hpp>
#include <gbs/offsets.h>
#include <gbs/curveoffset.h>
#include <gbs/intersect/surface_surface.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <numbers>
#include <vector>

#ifdef GBS_USE_MODULES
    import vecop;
#endif

using namespace gbs;

namespace
{
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;

    /// z = (x² + y²) / 2 on [-a, a]², exact as a biquadratic Bézier patch on (u, v) = (x, y):
    /// curvature 1 at the origin, toward the normal S_u x S_v = (-x, -y, 1).
    auto paraboloid(T a = 1.) -> std::shared_ptr<BSSurface<T, 3>>
    {
        const std::array<T, 3> x{-a, 0., a}, c{a * a / 2, -a * a / 2, a * a / 2};
        std::vector<std::array<T, 3>> poles;
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i)
                poles.push_back({x[i], x[j], c[i] + c[j]});
        const std::vector<T> k{-a, -a, -a, a, a, a};
        return std::make_shared<BSSurface<T, 3>>(poles, k, k, 2, 2);
    }

    /// A wavy bicubic B-spline with interior knots.
    auto wavy() -> std::shared_ptr<BSSurface<T, 3>>
    {
        std::vector<std::array<T, 3>> poles;
        const int n = 6;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i)
                poles.push_back({T(i), T(j), 0.3 * std::sin(1.3 * i) * std::cos(0.9 * j) + 0.05 * i * j});
        const std::vector<T> k{0., 0., 0., 0., 1., 2., 3., 3., 3., 3.};
        return std::make_shared<BSSurface<T, 3>>(poles, k, k, 3, 3);
    }

    /// Finite differences of the exact derivatives of order k - 1 against those of order k.
    void expect_consistent(const Surface<T, 3> &s, T u, T v, std::size_t k, T rel)
    {
        const auto b = s.bounds();
        const T hu = 1e-6 * (b[1] - b[0]), hv = 1e-6 * (b[3] - b[2]);
        for (std::size_t a = 0; a < k; ++a)
        {
            const std::size_t c = k - 1 - a;
            const auto du = (s.value(u + hu, v, a, c) - s.value(u - hu, v, a, c)) / (2 * hu);
            const auto dv = (s.value(u, v + hv, a, c) - s.value(u, v - hv, a, c)) / (2 * hv);
            const auto eu = s.value(u, v, a + 1, c), ev = s.value(u, v, a, c + 1);
            ASSERT_LT(norm(du - eu), rel * (1. + norm(eu))) << u << " " << v << " order " << k << " (" << a + 1 << ", " << c << ")";
            ASSERT_LT(norm(dv - ev), rel * (1. + norm(ev))) << "order " << k << " (" << a << ", " << c + 1 << ")";
        }
    }
}

TEST(tests_offsets, exact_derivatives_against_the_primitives)
{
    // the offset surface of a primitive against the exact offset primitive, on the same parameters:
    // every derivative up to the third
    const Frame3<T> f{ax2<T, 3>{point<T, 3>{0.1, -0.2, 0.3}, point<T, 3>{0.2, 0.3, 1.}, point<T, 3>{1., 0., 0.}}};
    std::vector<std::shared_ptr<ElementarySurface<T>>> prims{
        std::make_shared<CylindricalSurface<T>>(2., f, std::array<T, 4>{0., 2 * pi, -1., 1.}),
        std::make_shared<SphericalSurface<T>>(2., f, std::array<T, 4>{0., 2 * pi, -1.2, 1.2}),
        std::make_shared<ToroidalSurface<T>>(3., 1., f, std::array<T, 4>{0., 2 * pi, 0., 2 * pi}),
        std::make_shared<ConicalSurface<T>>(2., 0.4, f, std::array<T, 4>{0., 2 * pi, -1., 1.}),
        std::make_shared<Plane<T>>(f, std::array<T, 4>{-1., 1., -1., 1.})};
    for (const auto &p : prims)
        for (T d : {0.5, -0.4})
        {
            const OffsetSurface<T> o{p, d};
            const auto e = primitive_offset(*p, d, 1e-10);
            ASSERT_TRUE(e.has_value());
            ASSERT_TRUE(o.has_second_derivatives());
            for (T u : {0.3, 1.7, 4.})
                for (T v : {-0.5, 0.2, 0.9})
                    for (std::size_t a = 0; a <= 3; ++a)
                        for (std::size_t b = 0; a + b <= 3; ++b)
                        {
                            const auto x = o.value(u, v, a, b), y = e->surface->value(u, v + e->dv, a, b);
                            ASSERT_LT(norm(x - y), 1e-11 * (1. + norm(y))) << "(" << a << ", " << b << ") at " << u << ", " << v;
                        }
        }
}

TEST(tests_offsets, exact_derivatives_of_b_splines)
{
    // B-splines, polynomial and rational: each order the derivative of the one below
    auto torus = std::make_shared<ToroidalSurface<T>>(3., 1., Frame3<T>{}, std::array<T, 4>{0., 2 * pi, 0., 2 * pi});
    std::vector<std::shared_ptr<Surface<T, 3>>> basis{paraboloid(), wavy(), torus->to_nurbs()};
    for (const auto &s : basis)
    {
        const OffsetSurface<T> o{s, 0.2};
        const auto b = s->bounds();
        for (T fu : {0.21, 0.46, 0.83})
            for (T fv : {0.17, 0.46, 0.77})
            {
                const T u = b[0] + fu * (b[1] - b[0]), v = b[2] + fv * (b[3] - b[2]);
                for (std::size_t k = 1; k <= 3; ++k)
                    expect_consistent(o, u, v, k, 1e-6);
                // the one-pass derivatives are the values
                std::array<point<T, 3>, 9> D;
                o.derivatives(u, v, 2, 2, D.data());
                for (std::size_t a = 0; a <= 2; ++a)
                    for (std::size_t c = 0; c <= 2; ++c)
                        ASSERT_LT(norm(D[a * 3 + c] - o.value(u, v, a, c)), 1e-12 * (1. + norm(D[a * 3 + c])));
            }
    }
}

TEST(tests_offsets, nurbs_primitives)
{
    // the offset of a NURBS cylinder is a cylinder, its derivatives exact; the poles of a NURBS
    // sphere are limits
    const T r = 1., d = 0.5;
    auto cyl = std::make_shared<CylindricalSurface<T>>(r, Frame3<T>{}, std::array<T, 4>{0., 2 * pi, 0., 2.})->to_nurbs();
    const OffsetSurface<T> o{cyl, d};
    const auto b = cyl->bounds();
    for (int i = 0; i <= 20; ++i)
        for (int j = 0; j <= 4; ++j)
        {
            const T u = b[0] + (b[1] - b[0]) * i / 20., v = b[2] + (b[3] - b[2]) * j / 4.;
            const auto p = o.value(u, v);
            ASSERT_NEAR(std::hypot(p[0], p[1]), r + d, 1e-12);
            // the u derivative is tangent to the circle of radius r + d, of the length of the
            // derivative of the basis times (r + d) / r
            const auto pu = o.value(u, v, 1, 0), su = cyl->value(u, v, 1, 0);
            ASSERT_NEAR(norm(pu), norm(su) * (r + d) / r, 1e-10 * norm(pu));
        }
    // a sphere centred at the origin: its offset is 1.5 S, so are its derivatives. At the poles
    // (S_u the rounding of a null derivative) and within 1e-4 of the bounds of them, extrapolated
    // from three points (the recurrences lose there the digits of the distance squared: 0.45 off
    // at 1e-6 for the second ones); farther, exact
    auto sph = std::make_shared<SphericalSurface<T>>(1., Frame3<T>{}, std::array<T, 4>{0., 2 * pi, -pi / 2, pi / 2})->to_nurbs();
    const OffsetSurface<T> os{sph, 0.5};
    const auto c = sph->bounds();
    const T lv = c[3] - c[2];
    for (T fu : {0.3, 0.71})
        for (T v : {c[2], c[3], c[2] + 1e-9 * lv, c[3] - 1e-6 * lv, c[2] + 5e-5 * lv, c[2] + 1e-2 * lv})
        {
            const T u = c[0] + fu * (c[1] - c[0]);
            const auto p = os.value(u, v);
            ASSERT_NEAR(norm(p), 1.5, 1e-9);
            const T tol = std::min(v - c[2], c[3] - v) < 1e-3 * lv ? 1e-7 : 1e-11;
            std::array<point<T, 3>, 9> D;
            os.derivatives(u, v, 2, 2, D.data());
            for (std::size_t a = 0; a <= 2; ++a)
                for (std::size_t e = 0; a + e <= 2; ++e)
                {
                    const auto x = os.value(u, v, a, e), y = 1.5 * sph->value(u, v, a, e);
                    ASSERT_LT(norm(x - y), tol * (1. + norm(y))) << "(" << a << ", " << e << ") at " << u << ", " << v;
                    ASSERT_LT(norm(D[a * 3 + e] - x), 1e-12 * (1. + norm(x)));
                }
        }
}

TEST(tests_offsets, apex_through_the_centre)
{
    // a NURBS cone through its apex, v in [-1, 1]: the apex row is at the centre of the bounds, a
    // point moved toward the centre stays on it; toward a corner it leaves it
    auto nc = std::make_shared<ConicalSurface<T>>(0., 0.4, Frame3<T>{}, std::array<T, 4>{0., 2 * pi, -1., 1.})->to_nurbs();
    const OffsetSurface<T> o{nc, 0.1};
    const auto b = nc->bounds();
    for (T u : {b[0] + 0.3 * (b[1] - b[0]), 0.5 * (b[0] + b[1])})
        for (std::size_t a = 0; a <= 2; ++a)
            for (std::size_t e = 0; a + e <= 2; ++e)
            {
                const auto x = o.value(u, 0., a, e);
                ASSERT_TRUE(std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]));
                // as large as the derivatives next to the apex, on one side of it
                const auto y = o.value(u, 1e-3, a, e), z = o.value(u, -1e-3, a, e);
                ASSERT_LT(norm(x), 2. * (1. + std::max(norm(y), norm(z)))) << a << " " << e;
            }
}

TEST(tests_offsets, fold)
{
    // the paraboloid: principal curvatures 1 at the origin, smaller away; its offset toward the
    // normal folds at d = 1
    auto s = paraboloid();
    const auto m = offset_margin(*s, 0.5, s->bounds());
    ASSERT_NEAR(m.margin, 0.5, 1e-9);
    ASSERT_NEAR(m.uv[0], 0., 1e-5);
    ASSERT_NEAR(m.uv[1], 0., 1e-5);
    // away from the normal: the smallest curvature, at a corner, (1 + 2a²)^(-3/2) along the diagonal
    const auto n = offset_margin(*s, -2., s->bounds());
    ASSERT_GT(n.margin, 1.);
    ASSERT_TRUE(offset_surface<T>(s, 0.9, 1e-7).has_value());
    ASSERT_FALSE(offset_surface<T>(s, 1., 1e-7).has_value());
    ASSERT_FALSE(offset_surface<T>(s, 1.5, 1e-7).has_value());
    ASSERT_TRUE(offset_surface<T>(s, -10., 1e-7).has_value());
    // on a box away from the origin the curvature is smaller: 1.2 does not fold there
    ASSERT_TRUE(offset_surface<T>(s, 1.2, 1e-7, std::array<T, 4>{0.5, 1., 0.5, 1.}).has_value());
    // a sphere: 1 + d / R outward
    auto sph = std::make_shared<SphericalSurface<T>>(2., Frame3<T>{}, std::array<T, 4>{0., 2 * pi, -1., 1.})->to_nurbs();
    ASSERT_NEAR(offset_margin(*sph, -1., sph->bounds()).margin, 0.5, 1e-9);
    ASSERT_FALSE(offset_surface<T>(sph, -2., 1e-7).has_value());
}

TEST(tests_offsets, folds_of_primitives_on_their_box)
{
    // the exact offset of a primitive exists where the offset of its NURBS does not fold, on the
    // same box: a torus whose circle of centres would cross the axis, a cone near or far from its apex
    struct Case
    {
        std::shared_ptr<ElementarySurface<T>> s;
        T d;
        std::array<T, 4> box;
    };
    auto torus = std::make_shared<ToroidalSurface<T>>(3., 1., Frame3<T>{}, std::array<T, 4>{0., 2 * pi, 0., 2 * pi});
    auto near = std::make_shared<ConicalSurface<T>>(2., 0.4, Frame3<T>{}, std::array<T, 4>{0., 2 * pi, -4.5, 1.});
    auto far = std::make_shared<ConicalSurface<T>>(2., 0.4, Frame3<T>{}, std::array<T, 4>{0., 2 * pi, 1., 2.});
    const std::vector<Case> cases{{torus, 1.5, torus->bounds()},
                                  {torus, 2.5, torus->bounds()},
                                  {torus, 2.5, {0., 2 * pi, -pi / 3, pi / 3}},
                                  {torus, -0.5, torus->bounds()},
                                  {near, -0.2, near->bounds()},
                                  {near, 0.2, near->bounds()},
                                  {far, -2.1, far->bounds()},
                                  {far, 2.1, far->bounds()},
                                  {far, -3., far->bounds()}};
    for (const auto &[s, d, box] : cases)
    {
        INFO("d = " << d << ", v in [" << box[2] << ", " << box[3] << "]");
        const auto e = primitive_offset(*s, d, 1e-9, box);
        const auto nurbs = s->with_box(box)->to_nurbs();
        const bool folds = !(offset_margin(*nurbs, d, nurbs->bounds()).margin > 1e-9);
        ASSERT_EQ(e.has_value(), !folds);
        if (e)
            for (T fu : {0.2, 0.8})
                for (T fv : {0.1, 0.5, 0.9})
                {
                    const T u = box[0] + fu * (box[1] - box[0]), v = box[2] + fv * (box[3] - box[2]);
                    const auto n = cross(s->value(u, v, 1, 0), s->value(u, v, 0, 1));
                    ASSERT_LT(norm(e->surface->value(u, v + e->dv) - (s->value(u, v) + (d / norm(n)) * n)), 1e-12);
                }
    }
}

TEST(tests_offsets, exact_offsets)
{
    // a primitive gives a primitive, an offset the offset of its basis
    auto cyl = std::make_shared<CylindricalSurface<T>>(1., Frame3<T>{}, std::array<T, 4>{0., 2 * pi, 0., 1.});
    auto e = offset_surface<T>(cyl, 0.5, 1e-9);
    ASSERT_TRUE(e.has_value());
    ASSERT_NEAR(std::dynamic_pointer_cast<CylindricalSurface<T>>(e->surface)->radius(), 1.5, 1e-15);
    ASSERT_FALSE(offset_surface<T>(cyl, -1., 1e-9).has_value());
    auto s = wavy();
    auto o1 = offset_surface<T>(s, 0.1, 1e-9);
    ASSERT_TRUE(o1.has_value());
    auto o2 = offset_surface<T>(o1->surface, 0.15, 1e-9);
    ASSERT_TRUE(o2.has_value());
    const auto *o = dynamic_cast<const OffsetSurface<T> *>(o2->surface.get());
    ASSERT_NE(o, nullptr);
    ASSERT_EQ(o->basis(), s);
    ASSERT_NEAR(o->distance(), 0.25, 1e-15);
    ASSERT_LT(norm(o2->surface->value(1.3, 1.7) - OffsetSurface<T>{o1->surface, 0.15}.value(1.3, 1.7)), 1e-12);
    // the offset of an offset of a primitive: the exact primitive
    const auto oc = std::make_shared<OffsetSurface<T>>(cyl, 0.3);
    const auto e2 = offset_surface<T>(oc, 0.2, 1e-9);
    ASSERT_TRUE(e2.has_value());
    const auto *c2 = dynamic_cast<const CylindricalSurface<T> *>(e2->surface.get());
    ASSERT_NE(c2, nullptr);
    ASSERT_NEAR(c2->radius(), 1.5, 1e-15);
    // the offset of an offset that folds: no common normal, refused even where the sum would not fold
    const auto folded = std::make_shared<OffsetSurface<T>>(paraboloid(), 1.5);
    ASSERT_FALSE(offset_surface<T>(folded, -1.4, 1e-9).has_value());
    ASSERT_TRUE(offset_surface<T>(std::make_shared<OffsetSurface<T>>(paraboloid(), 0.5), -0.4, 1e-9).has_value());
}

TEST(tests_offsets, intersections)
{
    // an offset NURBS cylinder cut by a plane: the circle of radius r + d, by marching
    const T r = 1., d = 0.5;
    auto cyl = std::make_shared<CylindricalSurface<T>>(r, Frame3<T>{}, std::array<T, 4>{0., 2 * pi, 0., 2.})->to_nurbs();
    const OffsetSurface<T> o{cyl, d};
    Frame3<T> f;
    f.o = {0., 0., 0.7};
    const Plane<T> pl{f, {-3., 3., -3., 3.}};
    IntersectOptions<T> opt;
    opt.tol = 1e-7;
    const auto res = intersect(o, pl, opt);
    ASSERT_FALSE(res.curves.empty());
    T length{};
    for (const auto &c : res.curves)
    {
        for (int i = 0; i <= 50; ++i)
        {
            const T t = c.a + (c.b - c.a) * i / 50.;
            const auto p = c.curve->value(t);
            ASSERT_NEAR(std::hypot(p[0], p[1]), r + d, 1e-6);
            ASSERT_NEAR(p[2], 0.7, 1e-6);
            const auto q = c.pc1->value(t);
            ASSERT_LT(norm(o.value(q[0], q[1]) - p), 1e-6);
        }
        ASSERT_LT(c.deviation, 1e-6);
        T l{};
        for (int i = 0; i < 400; ++i)
            l += norm(c.curve->value(c.a + (c.b - c.a) * (i + 1) / 400.) - c.curve->value(c.a + (c.b - c.a) * i / 400.));
        length += l;
    }
    ASSERT_NEAR(length, 2 * pi * (r + d), 1e-4);

    // a plane tangent to the offset cylinder along a generatrix: a tangent line (the second
    // derivatives tell a tangency along a curve from an isolated contact; by finite differences,
    // two points were found)
    Frame3<T> g;
    g.o = {r + d, 0., 0.};
    g.z = {1., 0., 0.};
    g.x = {0., 1., 0.};
    g.y = {0., 0., 1.};
    const Plane<T> tp{g, {-1., 1., -0.5, 2.5}};
    const auto rt = intersect(o, tp, opt);
    ASSERT_EQ(rt.curves.size(), 1u);
    ASSERT_TRUE(rt.points.empty());
    ASSERT_TRUE(rt.curves[0].tangent);
    const auto &tc = rt.curves[0];
    ASSERT_LT(norm(tc.curve->value(tc.a) - point<T, 3>{r + d, 0., 0.}), 1e-7);
    ASSERT_NEAR(norm(tc.curve->value(tc.b) - tc.curve->value(tc.a)), 2., 1e-7);

    // two offset B-splines: the curve lies on both
    auto s1 = paraboloid(1.);
    auto s2 = wavy();
    const OffsetSurface<T> a{s1, -0.1};
    // the wavy surface brought over the paraboloid
    std::vector<std::array<T, 3>> poles = s2->poles();
    for (auto &p : poles)
        p = {(p[0] - 2.5) / 2., (p[1] - 2.5) / 2., p[2] + 0.25};
    auto s3 = std::make_shared<BSSurface<T, 3>>(poles, s2->knotsFlatsU(), s2->knotsFlatsV(), 3, 3);
    const OffsetSurface<T> b{s3, 0.1};
    const auto rb = intersect(a, b, opt);
    ASSERT_FALSE(rb.curves.empty());
    for (const auto &c : rb.curves)
        for (int i = 0; i <= 50; ++i)
        {
            const T t = c.a + (c.b - c.a) * i / 50.;
            const auto p = c.curve->value(t);
            const auto q1 = c.pc1->value(t), q2 = c.pc2->value(t);
            ASSERT_LT(norm(a.value(q1[0], q1[1]) - p), 1e-6);
            ASSERT_LT(norm(b.value(q2[0], q2[1]) - p), 1e-6);
        }
}

TEST(tests_offsets, contact_of_offset_spheres)
{
    // two NURBS spheres of radius 1 offset by 0.5, 3 apart: they touch at one point
    auto s1 = std::make_shared<SphericalSurface<T>>(1., Frame3<T>{}, std::array<T, 4>{0., 2 * pi, -pi / 2, pi / 2})->to_nurbs();
    Frame3<T> f;
    f.o = {3., 0., 0.};
    auto s2 = std::make_shared<SphericalSurface<T>>(1., f, std::array<T, 4>{0., 2 * pi, -pi / 2, pi / 2})->to_nurbs();
    const OffsetSurface<T> a{s1, 0.5}, b{s2, 0.5};
    ASSERT_NEAR(norm(a.value(0.4, 0.3)), 1.5, 1e-12);
    IntersectOptions<T> opt;
    opt.tol = 1e-7;
    const auto res = intersect(a, b, opt);
    ASSERT_TRUE(res.curves.empty());
    ASSERT_EQ(res.points.size(), 1u);
    ASSERT_LT(norm(res.points[0].p - point<T, 3>{1.5, 0., 0.}), 1e-6);
}

TEST(tests_offsets, offset_curves)
{
    // a circle offset inward in its plane, by D x C' with D its axis: the circle of radius r - f,
    // every derivative up to the third
    const T r = 2., f0 = 0.5;
    auto circle = std::make_shared<EllipseCurve<T>>(r, r, Frame3<T>{}, 0., 2 * pi);
    auto cst = [f0](T, std::size_t d) -> T { return d == 0 ? f0 : 0.; };
    const CurveOffset3D<T, decltype(cst)> o3{circle, cst, {0., 0., 1.}};
    const EllipseCurve<T> inner{r - f0, r - f0, Frame3<T>{}, 0., 2 * pi};
    for (T u : {0.3, 2.1, 5.})
        for (std::size_t d = 0; d <= 3; ++d)
            ASSERT_LT(norm(o3.value(u, d) - inner.value(u, d)), 1e-12) << d;

    // a variable offset of B-splines, in the plane and in space: each order the derivative of
    // the one below
    auto var = [](T u, std::size_t d) -> T { return d == 0 ? 0.2 + 0.1 * u * u : d == 1 ? 0.2 * u : d == 2 ? 0.2 : 0.; };
    const std::vector<T> k{0., 0., 0., 0., 0.5, 1., 1., 1., 1.};
    auto c2 = std::make_shared<BSCurve<T, 2>>(std::vector<std::array<T, 2>>{{0., 0.}, {1., 2.}, {3., -1.}, {5., 1.}, {6., 3.}}, k, 3);
    auto c3 = std::make_shared<BSCurve<T, 3>>(std::vector<std::array<T, 3>>{{0., 0., 0.}, {1., 2., 1.}, {3., -1., 0.5}, {5., 1., 2.}, {6., 3., 1.}}, k, 3);
    const CurveOffset2D<T, decltype(var)> p2{c2, var};
    const CurveOffset3D<T, decltype(var)> p3{c3, var, {0., 0., 1.}};
    const T h = 1e-6;
    for (T u : {0.2, 0.7})
    {
        // the offset point: at f along the left normal (plane), along z x C' (space)
        const auto t2 = c2->value(u, 1);
        ASSERT_LT(norm(p2.value(u) - c2->value(u) - var(u, 0) * point<T, 2>{-t2[1], t2[0]} / norm(t2)), 1e-14);
        const auto m3 = cross(point<T, 3>{0., 0., 1.}, c3->value(u, 1));
        ASSERT_LT(norm(p3.value(u) - c3->value(u) - var(u, 0) * m3 / norm(m3)), 1e-14);
        for (std::size_t d = 1; d <= 3; ++d)
        {
            const auto e2 = p2.value(u, d);
            const auto e3 = p3.value(u, d);
            ASSERT_LT(norm((p2.value(u + h, d - 1) - p2.value(u - h, d - 1)) / (2 * h) - e2), 1e-6 * (1. + norm(e2))) << d;
            ASSERT_LT(norm((p3.value(u + h, d - 1) - p3.value(u - h, d - 1)) / (2 * h) - e3), 1e-6 * (1. + norm(e3))) << d;
        }
    }

    // a null tangent: equal first poles, the point at the start takes the normal of its limit from
    // inside; its derivatives, or a tangent along the direction in space, have none
    auto cusp = std::make_shared<BSCurve<T, 2>>(std::vector<std::array<T, 2>>{{0., 0.}, {0., 0.}, {1., 1.}, {2., 0.}}, std::vector<T>{0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    const CurveOffset2D<T, decltype(var)> pc{cusp, var};
    const auto start = pc.value(0.), inside = pc.value(1e-7);
    ASSERT_LT(norm(start - inside), 1e-5);
    ASSERT_THROW((void)pc.value(0., 1), std::domain_error);
    auto up = std::make_shared<BSCurve<T, 3>>(std::vector<std::array<T, 3>>{{0., 0., 0.}, {0., 0., 1.}}, std::vector<T>{0., 0., 1., 1.}, 1);
    const CurveOffset3D<T, decltype(var)> pu{up, var, {0., 0., 1.}};
    ASSERT_THROW((void)pu.value(0.5), std::domain_error);
}

// the offset of a polyline: every point at the distance f(u) of its segment, whatever the law
TEST(tests_offsets, offset_polyline)
{
    const std::vector<std::array<T, 2>> p{{0., 0.}, {1., 0.3}, {2., 0.}, {3., 0.}, {3., 2.}};
    const std::vector<T> k{0., 0., 0.1, 0.4, 0.5, 1., 1.};
    const BSCurve<T, 2> crv{p, k, 1};
    const std::vector<BSCfunction<T>> laws{
        {std::vector<T>{0.05, 0.05}, std::vector<T>{0., 0., 1., 1.}, 1},
        {std::vector<T>{-0.01, -0.05, -0.02}, std::vector<T>{0., 0., 0.3, 1., 1.}, 1},
        {std::vector<T>{0.01, 0.05, 0.05, 0.02}, std::vector<T>{0., 0., 0., 0.3, 1., 1., 1.}, 2},
        {std::vector<T>{0.05, -0.02, 0.03, -0.04, 0.02}, std::vector<T>{0., 0., 0., 0., 0.3, 1., 1., 1., 1.}, 3}}; // changes sign
    for (const auto &f : laws)
    {
        const auto o = offset_polyline(crv, f);
        ASSERT_EQ(o.degree(), f.basisCurve().degree());
        const auto m = o.mults();
        ASSERT_LE(*std::max_element(m.begin() + 1, m.end() - 1), o.degree()); // in one piece
        for (std::size_t i = 0; i + 1 < p.size(); ++i)
        {
            const auto t = p[i + 1] - p[i], n = left_normal(t);
            const T s1 = (o(k[i + 1]) - p[i]) * t, s2 = (o(k[i + 2]) - p[i]) * t;
            for (T s : make_range(0., 1., 11)) // both segments at a vertex: no jump
            {
                const T u = k[i + 1] + s * (k[i + 2] - k[i + 1]);
                ASSERT_NEAR((o(u) - p[i]) * n, f(u), 1e-14) << i;
                ASSERT_NEAR((o(u) - p[i]) * t, s1 + s * (s2 - s1), 1e-14) << i; // linear along the segment
            }
        }
    }

    // a curve trimmed on its bounds only
    auto part = crv;
    part.trim(0.2, 0.7, false);
    ASSERT_EQ(offset_polyline(part, laws[2]).bounds(), part.bounds());
    ASSERT_LT(norm(offset_polyline(part, laws[2]).begin() - CurveOffset2D<T, BSCfunction<T>>{crv, laws[2]}(0.2)), 1e-14);
}

TEST(tests_offsets, offset_polyline_law_at_a_vertex)
{
    using P = std::array<T, 2>;
    // a knot of the law on a vertex to rounding: one knot
    const BSCurve<T, 2> elbow{std::vector<P>{{0., 0.}, {1., 0.}, {1., 1.}}, std::vector<T>{0., 0., 0.1 + 0.2, 1., 1.}, 1};
    const auto o = offset_polyline(elbow, BSCfunction<T>{std::vector<T>{0.1, 0.2, 0.1}, std::vector<T>{0., 0., 0.3, 1., 1.}, 1});
    ASSERT_EQ(o.mults(), (std::vector<std::size_t>{2, 1, 2}));
    const BSCurve<T, 2> bend{std::vector<P>{{0., 0.}, {1., 0.}, {2., 1.}, {3., 1.}}, std::vector<T>{-10., -10., -1., 0.5, 1., 1.}, 1};
    const auto b = offset_polyline(bend, BSCfunction<T>{std::vector<T>{0.1, 0.2, 0.1}, std::vector<T>{-10., -10., 0.5 - 1e-13, 1., 1.}, 1});
    ASSERT_EQ(b.mults(), (std::vector<std::size_t>{2, 1, 1, 2}));

    // a law that jumps there: a corner on each side
    const auto q = offset_polyline(elbow, BSCfunction<T>{std::vector<T>{0.1, 0.1, 0.3, 0.3}, std::vector<T>{0., 0., 0.3, 0.3, 1., 1.}, 1}).poles();
    ASSERT_EQ(q.size(), 4);
    ASSERT_LT(norm(q[1] - P{0.9, 0.1}), 1e-14);
    ASSERT_LT(norm(q[2] - P{0.7, 0.3}), 1e-14);

    // no offset, to rounding, at the tip of a profile: no mitre needed
    const BSCurve<T, 2> tip{std::vector<P>{{0., 0.}, {1., 0.004}, {1., -0.004}, {0., 0.}}, std::vector<T>{0., 0., 0.4, 0.6, 1., 1.}, 1};
    const auto profile = offset_polyline(tip, BSCfunction<T>{std::vector<T>{1e-18, 0.001, 0.001, 0.}, std::vector<T>{0., 0., 0.4, 0.6, 1., 1.}, 1});
    ASSERT_EQ(profile.begin(), tip.begin());
    ASSERT_EQ(profile.end(), tip.end());

    // a thickness, and its jump, below the rounding of coordinates far from the origin
    const BSCurve<float, 2> away{std::vector<std::array<float, 2>>{{1e4f, 0.f}, {1.01e4f, 0.f}, {1.01e4f, 100.f}}, std::vector<float>{0.f, 0.f, 0.5f, 1.f, 1.f}, 1};
    const auto thin = offset_polyline(away, BSCfunction<float>{std::vector<float>{0.05f, 0.05f, 0.1f, 0.1f}, std::vector<float>{0.f, 0.f, 0.5f, 0.5f, 1.f, 1.f}, 1});
    ASSERT_EQ(thin.poles().size(), 4);
    ASSERT_NEAR(thin.begin()[1], 0.05f, 1e-6f);
}

TEST(tests_offsets, offset_polyline_accuracy)
{
    using P = std::array<T, 2>;
    // parameters far from 0: linear along the segment
    const T d = 1e5;
    const BSCurve<T, 2> elbow{std::vector<P>{{0., 0.}, {1., 0.}, {1., 1.}}, std::vector<T>{d, d, d + 0.5, d + 1., d + 1.}, 1};
    const auto o = offset_polyline(elbow, BSCfunction<T>{std::vector<T>{0.1, 0.1, 0.1, 0.1, 0.1}, std::vector<T>{d, d, d, d, d + 0.3125, d + 1., d + 1., d + 1., d + 1.}, 3});
    ASSERT_NEAR(o(d + 0.125)[0], 0.225, 1e-14);

    // a sharp vertex, its mitre 99 and 1e4 times the offset: on the two offset lines, to the rounding of the mitre
    for (T mitre : {99., 1e4})
    {
        const T a = 2. * std::acos(1. / mitre);
        const P n{-std::sin(a), std::cos(a)};
        const BSCurve<T, 2> sharp{std::vector<P>{{0., 0.}, {1., 0.}, {1. + std::cos(a), std::sin(a)}}, std::vector<T>{0., 0., 0.5, 1., 1.}, 1};
        const auto q = offset_polyline(sharp, BSCfunction<T>{std::vector<T>{0.1, 0.1}, std::vector<T>{0., 0., 1., 1.}, 1}, 1e-6, 1.01 * mitre).poles()[1];
        ASSERT_NEAR(q[1], 0.1, 1e-15 * mitre);
        ASSERT_NEAR((q - P{1., 0.}) * n, 0.1, 1e-15 * mitre);
    }

    // the law beyond the curve has no effect, also when it jumps within the tolerance of the end: no span left there
    const BSCurve<T, 2> segment{std::vector<P>{{0., 0.}, {1., 0.}}, std::vector<T>{0., 0., 1., 1.}, 1};
    const T e = 1. - 1e-13;
    for (const auto &k : {std::vector<T>{0., 0., 1., 2., 3., 3.}, std::vector<T>{-10., -10., e, e, 3., 3.}})
    {
        const auto s = offset_polyline(segment, BSCfunction<T>{std::vector<T>{0.01, 0.01, 1e14, 1e14}, k, 1});
        ASSERT_EQ(s.knotsFlats(), segment.knotsFlats());
        ASSERT_NEAR(s.begin()[1], 0.01, 1e-15);
    }
}

TEST(tests_offsets, offset_polyline_closed)
{
    // the ends equal to the rounding of their coordinates; a law that goes on, and jumps, beyond the curve
    const T a = 1e5, e = 1e-10;
    const BSCurve<T, 2> square{std::vector<std::array<T, 2>>{{a, a}, {a + 1., a}, {a + 1., a + 1.}, {a, a + 1.}, {a + e, a}}, std::vector<T>{0., 0., 0.25, 0.5, 0.75, 1., 1.}, 1};
    const auto o = offset_polyline(square, BSCfunction<T>{std::vector<T>{0.1, 0.1, 0.3, 0.3}, std::vector<T>{0., 0., 1., 1., 2., 2.}, 1});
    ASSERT_LT(norm(o.begin() - point<T, 2>{a + 0.1, a + 0.1}), 1e-9);
    ASSERT_LT(norm(o.end() - point<T, 2>{a + 0.1, a + 0.1}), 1e-9);

    // the ends a small gap apart, as in a file: closed within the tolerance, the same gap in the offset
    const BSCfunction<T> f{std::vector<T>{0.1, 0.1}, std::vector<T>{0., 0., 1., 1.}, 1};
    auto gap = [&](T g, T tol) {
        const BSCurve<T, 2> c{std::vector<std::array<T, 2>>{{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {0., g}}, square.knotsFlats(), 1};
        const auto r = offset_polyline(c, f, tol);
        return norm(r.end() - r.begin());
    };
    ASSERT_NEAR(gap(1e-7, 1e-6), 1e-7, 1e-15);
    ASSERT_NEAR(gap(1e-3, 1e-2), 1e-3, 1e-15);
    ASSERT_GT(gap(1e-3, 1e-6), 0.1);
}

TEST(tests_offsets, offset_polyline_refusals)
{
    using P = std::array<T, 2>;
    const std::vector<T> k{0., 0., 0.5, 1., 1.};
    const BSCfunction<T> f{std::vector<T>{0.1, 0.1}, std::vector<T>{0., 0., 1., 1.}, 1};
    const BSCurve<T, 2> parabola{std::vector<P>{{0., 0.}, {1., 1.}, {2., 0.}}, std::vector<T>{0., 0., 0., 1., 1., 1.}, 2};
    ASSERT_THROW((void)offset_polyline(parabola, f), std::invalid_argument);
    const BSCurve<T, 2> pieces{std::vector<P>{{0., 0.}, {1., 0.}, {1., 1.}, {2., 1.}}, std::vector<T>{0., 0., 0.5, 0.5, 1., 1.}, 1};
    ASSERT_THROW((void)offset_polyline(pieces, f), std::invalid_argument);
    const BSCurve<T, 2> touching{std::vector<P>{{0., 0.}, {1., 0.}, {1., 0.}, {1., 1.}}, std::vector<T>{0., 0., 0.5, 0.5, 1., 1.}, 1};
    ASSERT_THROW((void)offset_polyline(touching, f), std::invalid_argument);
    const BSCurve<T, 2> not_clamped{std::vector<P>{{0., 0.}, {1., 0.}, {1., 1.}}, std::vector<T>{0., 0.2, 0.5, 0.8, 1.}, 1};
    ASSERT_THROW((void)offset_polyline(not_clamped, f), std::invalid_argument);
    const BSCurve<T, 2> back{std::vector<P>{{0., 0.}, {1., 0.}, {0.5, 0.}}, k, 1};
    ASSERT_THROW((void)offset_polyline(back, f), std::domain_error);
    const BSCurve<T, 2> twice{std::vector<P>{{0., 0.}, {1., 0.}, {1., 0.}}, k, 1};
    ASSERT_THROW((void)offset_polyline(twice, f), std::domain_error);
    const BSCurve<T, 2> elbow{std::vector<P>{{0., 0.}, {1., 0.}, {1., 1.}}, k, 1};
    ASSERT_THROW((void)offset_polyline(elbow, BSCfunction<T>{std::vector<T>{0.1}, std::vector<T>{0., 1.}, 0}), std::invalid_argument);
    const BSCfunction<T> law_too_short{std::vector<T>{0.1, 0.1}, std::vector<T>{0., 0., 0.8, 0.8}, 1};
    ASSERT_THROW((void)offset_polyline(elbow, law_too_short), std::domain_error);

    // a mitre 101 times the offset: beyond the default limit
    const T a = 2. * std::acos(1. / 101.);
    const BSCurve<T, 2> sharp{std::vector<P>{{0., 0.}, {1., 0.}, {1. + std::cos(a), std::sin(a)}}, k, 1};
    ASSERT_THROW((void)offset_polyline(sharp, f), std::domain_error);
    ASSERT_NEAR(norm(offset_polyline(sharp, f, 1e-6, 102).poles()[1] - P{1., 0.}), 10.1, 1e-10);
    ASSERT_THROW((void)offset_polyline(back, f, 1e-6, 1e6), std::domain_error);
    const BSCfunction<T> thin{std::vector<T>{1e-9, 1e-9}, std::vector<T>{0., 0., 1., 1.}, 1}; // its mitre is below the tolerance
    ASSERT_NEAR(norm(offset_polyline(sharp, thin).poles()[1] - P{1., 0.}), 1.01e-7, 1e-12);

    // a U-turn to rounding, an offset near nothing: refused, or a mitre within the limit, 100 tol
    const BSCfunction<T> nothing{std::vector<T>{1e-20, 1e-20}, std::vector<T>{0., 0., 1., 1.}, 1};
    for (T b : make_range(0., 6., 101))
    {
        const P e{std::cos(b), std::sin(b)};
        const BSCurve<T, 2> fold{std::vector<P>{{0., 0.}, e, T(0.3) * e}, k, 1};
        T mitre{};
        try { mitre = norm(offset_polyline(fold, nothing).poles()[1] - e); }
        catch (const std::domain_error &) {}
        ASSERT_LT(mitre, 1.01e-4) << b;
    }
}
