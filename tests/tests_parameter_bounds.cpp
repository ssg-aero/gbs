// The evaluation of a parameter a few ulps past the bounds of a B-spline (gbs::onto_parameter_bounds),
// and the operations that accept the same parameters (iso curves, loft, edges). Built twice: as the
// other tests, and with -ffast-math (/fp:fast) as tests_parameter_bounds_fast_math (GBS_TEST_FAST_MATH
// defined), where a refusal carried by a NaN would be folded away (the evaluation would then take any
// parameter, on either bound). In that build the compiler may assume that no value is a NaN or an
// infinity: the assertions that make or test one are left to the other build, and the points are
// compared within a tolerance (the same expression may be contracted differently at two places).
#include <doctest_gtest.hpp>
#include <gbs/bscurve.h>
#include <gbs/bssurf.h>
#include <gbs/bssbuild.h>
#include <gbs/curvetrimmed.h>
#include <gbs-brep/builders.h>

#include <array>
#include <cmath>
#include <limits>
#include <list>
#include <memory>
#include <vector>

using namespace gbs;

namespace
{
    using T = double;

    /// u moved by k ulps (up for k > 0), toward finite targets only.
    T ulps(T u, int k)
    {
        for (; k > 0; --k)
            u = std::nextafter(u, std::numeric_limits<T>::max());
        for (; k < 0; ++k)
            u = std::nextafter(u, std::numeric_limits<T>::lowest());
        return u;
    }

    /// Two points within 1e-12 of the scale 1000.
    template <std::size_t d>
    bool same(const std::array<T, d> &a, const std::array<T, d> &b)
    {
        return norm(a - b) <= 1e-9;
    }

    template <typename F>
    bool throws(F &&f)
    {
        try
        {
            f();
        }
        catch (const std::exception &)
        {
            return true;
        }
        return false;
    }
}

TEST(tests_parameter_bounds, onto_parameter_bounds)
{
    // within knot_eps: as it is; within the band (knot_eps times the magnitude of the bounds): on the
    // nearest bound; further: refused (nullopt)
    ASSERT_EQ(*onto_parameter_bounds(500., 0., 1000.), 500.);
    ASSERT_EQ(*onto_parameter_bounds(1000. + 1e-14, 0., 1000.), 1000. + 1e-14);
    ASSERT_EQ(*onto_parameter_bounds(ulps(1000., 3), 0., 1000.), 1000.);
    ASSERT_EQ(*onto_parameter_bounds(-1.1e-13, 0., 1000.), 0.);
    ASSERT_EQ(*onto_parameter_bounds(ulps(-1000., -3), -1000., -999.), -1000.);
    ASSERT_FALSE(onto_parameter_bounds(1000. + 1e-9, 0., 1000.).has_value());
    ASSERT_FALSE(onto_parameter_bounds(-1e-9, 0., 1000.).has_value());
    ASSERT_FALSE(onto_parameter_bounds(ulps(-1000., -3), -999.5, -999.).has_value()); // (-1000 is not the nearest bound)
    // at the magnitude 1: the band is knot_eps
    ASSERT_FALSE(onto_parameter_bounds(1. + 1e-13, 0., 1.).has_value());
    // inverted bounds: refused
    ASSERT_FALSE(onto_parameter_bounds(0.5, 1., 0.).has_value());
#if !defined(GBS_TEST_FAST_MATH)
    // infinite parameters: refused; a NaN parameter: evaluated as before (a fast-math build assumes
    // there are none)
    constexpr T inf = std::numeric_limits<T>::infinity();
    ASSERT_FALSE(onto_parameter_bounds(inf, 0., 1.).has_value());
    ASSERT_FALSE(onto_parameter_bounds(-inf, 0., 1.).has_value());
    ASSERT_TRUE(std::isnan(*onto_parameter_bounds(std::numeric_limits<T>::quiet_NaN(), 0., 1.)));
#endif
}

TEST(tests_parameter_bounds, curves_and_surfaces)
{
    // a line on [0, 1000], a bilinear patch on [0, 1000]^2: a few ulps past a bound, the point at it;
    // further, or infinite, the exception
    const BSCurve<T, 2> c(points_vector<T, 2>{{0., 0.}, {1000., 2000.}}, std::vector<T>{0., 0., 1000., 1000.}, 1);
    ASSERT_TRUE(same(c.value(ulps(1000., 3)), c.value(1000.)));
    ASSERT_TRUE(same(c.value(-1.1e-13), c.value(0.)));
    ASSERT_TRUE(same(c.value(ulps(1000., 3), 1), c.value(1000., 1)));
    ASSERT_TRUE(throws([&] { (void)c.value(1000. + 1e-9); }));
    ASSERT_TRUE(throws([&] { (void)c.value(-1e-9); }));
    const BSCurveRational<T, 2> r(c);
    ASSERT_TRUE(same(r.value(ulps(1000., 3)), r.value(1000.)));
    ASSERT_TRUE(throws([&] { (void)r.value(1000. + 1e-9); }));
    const CurveTrimmed<T, 2> t(std::make_shared<BSCurve<T, 2>>(c), 0., 500.);
    ASSERT_TRUE(same(t.value(ulps(500., 3)), t.value(500.)));
    ASSERT_TRUE(throws([&] { (void)t.value(500. + 1e-9); }));
    const std::vector<T> k{0., 0., 1000., 1000.};
    const BSSurface<T, 3> s(points_vector<T, 3>{{0., 0., 0.}, {1000., 0., 0.}, {0., 1000., 0.}, {1000., 1000., 500.}}, k, k, 1, 1);
    ASSERT_TRUE(same(s.value(ulps(1000., 3), 500.), s.value(1000., 500.)));
    ASSERT_TRUE(same(s.value(500., -1.1e-13), s.value(500., 0.)));
    ASSERT_TRUE(throws([&] { (void)s.value(1000. + 1e-9, 500.); }));
    // the iso curves accept what the surface evaluates
    ASSERT_TRUE(same(s.isoU(ulps(1000., 3)).value(250.), s.value(1000., 250.)));
    ASSERT_TRUE(same(s.isoV(-1.1e-13).value(250.), s.value(250., 0.)));
    ASSERT_TRUE(throws([&] { (void)s.isoU(1000. + 1e-9); }));
#if !defined(GBS_TEST_FAST_MATH)
    constexpr T inf = std::numeric_limits<T>::infinity();
    ASSERT_TRUE(throws([&] { (void)c.value(inf); }));
    ASSERT_TRUE(throws([&] { (void)c.value(-inf); }));
    ASSERT_TRUE(throws([&] { (void)s.value(500., -inf); }));
    ASSERT_TRUE(throws([&] { (void)s.isoV(inf); }));
#endif
}

TEST(tests_parameter_bounds, loft_and_edges)
{
    // a loft whose last section is at the parameter of the end of its spine a few ulps past it; an edge
    // whose bounds are a few ulps past those of its curve: accepted, as the curves evaluate them
    using C = BSCurve<T, 3>;
    const C spine(points_vector<T, 3>{{0., 0., 0.}, {0., 0., 1000.}}, std::vector<T>{0., 0., 1000., 1000.}, 1);
    auto side = [](T z) { return C(points_vector<T, 3>{{0., 0., z}, {100., 10. + z / 100., z}}, std::vector<T>{0., 0., 1., 1.}, 1); };
    const std::list<C> cs{side(0.), side(500.), side(1000.)};
    const auto s = loft(cs, spine, std::vector<T>{0., 500., ulps(1000., 3)});
    ASSERT_LT(norm(s.value(1., 1000.) - side(1000.).value(1.)), 1e-9);
    ASSERT_TRUE(throws([&] { (void)loft(cs, spine, std::vector<T>{0., 500., 1000. + 1e-9}); }));
    brep::Model<T> m;
    const auto e = brep::make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<C>(spine)}, -1.1e-13, ulps(1000., 3));
    REQUIRE(e.has_value());
    ASSERT_EQ(m.edge(*e).u1, 0.);
    ASSERT_EQ(m.edge(*e).u2, 1000.);
    const auto v1 = brep::unwrap(brep::make_vertex(m, point<T, 3>{0., 0., 0.})), v2 = brep::unwrap(brep::make_vertex(m, point<T, 3>{0., 0., 1000.}));
    ASSERT_TRUE(brep::make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<C>(spine)}, 0., ulps(1000., 3), v1, v2).has_value());
    ASSERT_EQ(brep::make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<C>(spine)}, 0., 1000. + 1e-9).error().code, brep::BuildErrc::InvalidBounds);
}

TEST(tests_parameter_bounds, message)
{
    // the message shows the excess (the shortest exact form of the values)
    const BSCurve<T, 2> c(points_vector<T, 2>{{0., 0.}, {1., 2.}}, std::vector<T>{0., 0., 1000., 1000.}, 1);
    try
    {
        (void)c.value(1000. + 3e-11);
        FAIL("no exception");
    }
    catch (const std::exception &x)
    {
        ASSERT_EQ(std::string(x.what()), "Curve eval 1000.00000000003 out of bounds [ 0 , 1000 ] error.");
    }
}
