// Curves in C++: templates on the floating-point type and on the dimension,
// evaluation one at a time, all orders at once and in bulk, and what the
// Python module does not bind: composite curves, extrapolation, batches.
// Shown in docs/sources/geometry/guide/16_cpp.md; built and run by the test
// target tests_doc_geometry_examples.

// [includes]
#include <gbs/bscurve.h>        // Curve, BSCurve, BSCurveRational
#include <gbs/bscinterp.h>      // interpolate
#include <gbs/bsctools.h>       // join, extrapolated, unify_curves...
#include <gbs/curvecomposite.h> // CurveComposite
// [/includes]

#include <doctest/doctest.h>

#include <array>
#include <cmath>
#include <concepts>
#include <memory>
#include <vector>

namespace
{
    using namespace gbs;

    // [template]
    // A cubic curve of the plane, in the floating-point type asked.
    template <std::floating_point T>
    auto wave() -> BSCurve<T, 2>
    {
        const points_vector<T, 2> poles{{0, 0}, {1, 2}, {3, T(2.5)}, {4, T(0.5)}, {6, 0}, {7, 2}};
        const std::vector<T> knots{0, 0, 0, 0, T(1) / 3, T(2) / 3, 1, 1, 1, 1}; // flat
        return {poles, knots, 3};
    }
    // [/template]
} // namespace

TEST_CASE("a curve in single and in double precision")
{
    // [precision]
    const auto c = wave<double>();
    const auto f = wave<float>();

    const point<double, 2> p = c.value(0.5);  // a point is a std::array<T, dim>
    const point<float, 2> q = f.value(0.5f);
    const auto tangent = c.value(0.5, 1);     // the first derivative
    // [/precision]
    CHECK(distance(p, point<double, 2>{3.5, 1.46875}) < 1e-14);
    CHECK(std::abs(double(q[0]) - p[0]) < 1e-6);
    CHECK(std::abs(double(q[1]) - p[1]) < 1e-6);
    CHECK(distance(tangent, point<double, 2>{4.5, -4.5}) < 1e-13);
    // outside its bounds a curve throws
    CHECK_THROWS_AS(c.value(1.5), std::domain_error);
}

TEST_CASE("every derivative in one pass, and many points at once")
{
    const auto c = wave<double>();
    // [derivatives]
    std::array<point<double, 2>, 4> d;        // orders 0 to 3
    c.derivatives(0.5, 3, d.data());

    const std::vector<double> u{0., 0.25, 0.5, 0.75, 1.};
    const points_vector<double, 2> points = c.values(u);    // in parallel from 1000 parameters
    // [/derivatives]
    for (std::size_t k = 0; k < 4; ++k)
        CHECK(distance(d[k], c.value(0.5, k)) < 1e-12);
    REQUIRE(points.size() == u.size());
    for (std::size_t i = 0; i < u.size(); ++i)
        CHECK(points[i] == c.value(u[i]));
}

TEST_CASE("curves end to end as one curve")
{
    // [composite]
    using Crv = Curve<double, 2>;
    const auto first = std::make_shared<BSCurve<double, 2>>(wave<double>());
    const auto second = std::make_shared<BSCurve<double, 2>>(
        points_vector<double, 2>{{7, 2}, {8, 3}, {9, 1}}, std::vector<double>{0, 0, 0, 2, 2, 2}, 2);

    const CurveComposite<double, 2> chain{std::vector<std::shared_ptr<Crv>>{first, second}};
    // the parameter runs over the first curve, then over the second
    const auto bounds = chain.bounds();       // {0, 3}
    // [/composite]
    CHECK(bounds[0] == 0.);
    CHECK(bounds[1] == 3.);
    CHECK(distance(chain.value(0.4), first->value(0.4)) < 1e-14);
    CHECK(distance(chain.value(2.), second->value(1.)) < 1e-14);
    // a parameter rounded under its start is asked of the first curve, past its end of the last
    // one; outside their own bounds, they throw
    CHECK(distance(chain.value(-1e-16), first->value(0.)) < 1e-14);
    CHECK(distance(chain.value(3. + 1e-16), second->value(2.)) < 1e-14);
    CHECK_THROWS(chain.value(-0.5));
    CHECK_THROWS(chain.value(3.5));
}

TEST_CASE("a curve continued by its own polynomials")
{
    const auto c = wave<double>();
    // [extrapolated]
    // 0.1 of parameter before the start, 0.2 after the end
    const auto longer = extrapolated(c, {0.1, 0.2});
    // [/extrapolated]
    const auto b = longer.bounds();
    CHECK(b[0] == doctest::Approx(-0.1));
    CHECK(b[1] == doctest::Approx(1.2));
    CHECK(longer.poles().size() == c.poles().size()); // no knot inserted
    for (double u : {0., 0.3, 0.7, 1.})
        CHECK(distance(longer.value(u), c.value(u)) < 1e-13);
}

TEST_CASE("many curves interpolated at once")
{
    // [batch]
    // 64 polylines of 20 points each, interpolated as 64 cubic curves
    std::vector<points_vector<double, 3>> clouds(64);
    for (std::size_t k = 0; k < clouds.size(); ++k)
        for (int i = 0; i < 20; ++i)
            clouds[k].push_back({0.1 * i, std::sin(0.3 * i + 0.1 * double(k)), 0.01 * double(k)});

    const auto curves = interpolate(clouds, 3, KnotsCalcMode::CHORD_LENGTH);
    // [/batch]
    REQUIRE(curves.size() == clouds.size());
    // the same curves as one by one, bit for bit
    for (std::size_t k = 0; k < clouds.size(); k += 21)
    {
        const auto alone = interpolate(clouds[k], 3, KnotsCalcMode::CHORD_LENGTH);
        CHECK(curves[k].poles() == alone.poles());
        CHECK(curves[k].knotsFlats() == alone.knotsFlats());
    }
}
