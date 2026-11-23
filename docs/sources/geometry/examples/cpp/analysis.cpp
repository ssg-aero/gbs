// Analysis in C++: what the Python module does not bind. Curvature and its
// maximum, the curvature comb, the area inside closed curves, frames moving
// along a path, and a minimum without derivatives.
// Shown in docs/sources/geometry/guide/16_cpp.md; built and run by the test
// target tests_doc_geometry_examples.

#include <gbs/bscanalysis.h> // curvature, curvature_comb, area_properties
#include <gbs/bscbuild.h>    // build_circle
#include <gbs/bselementary.h>
#include <gbs/minimize.h>    // nelder_mead
#include <gbs/movingframe.h> // MovingFrame

#include <doctest/doctest.h>

#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <vector>

namespace
{
    using namespace gbs;
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;

    auto wave() -> BSCurve<T, 2>
    {
        return {points_vector<T, 2>{{0, 0}, {1, 2}, {3, 2.5}, {4, 0.5}, {6, 0}, {7, 2}},
                std::vector<T>{0, 0, 0, 0, 1. / 3, 2. / 3, 1, 1, 1, 1}, 3};
    }
} // namespace

TEST_CASE("curvature of a curve")
{
    const auto c = wave();
    // [curvature]
    const T k = curvature(c, 0.25);           // positive, in any dimension
    const T ks = signed_curvature(c, 0.25);   // in the plane: positive where the curve turns left
    const auto [u_max, k_max] = max_curvature_pos(c, 1e-9); // where it is largest
    // [/curvature]
    CHECK(k == doctest::Approx(std::abs(ks)));
    CHECK(ks < 0.); // the curve turns right there
    // the curvature vector, d_dm2, has the curvature for length
    CHECK(norm(c.d_dm2(0.25)) == doctest::Approx(k));
    for (T u = 0.; u <= 1.; u += 0.01)
        CHECK(curvature(c, u) <= k_max * (1. + 1e-9));
    CHECK(curvature(c, u_max) == doctest::Approx(k_max));
}

TEST_CASE("a curvature comb")
{
    const auto c = wave();
    // [comb]
    // teeth normal to the curve, the longest of length 1; 200 teeth before refinement
    const auto comb = curvature_comb(c, 1.);
    // comb.teeth: one polyline drawing every tooth: p0, tip0, p0, p1, tip1, p1...
    // comb.envelope: the tips tip0, tip1...
    // [/comb]
    REQUIRE(!comb.envelope.empty());
    CHECK(comb.teeth.size() == 3 * comb.envelope.size());
    T longest{};
    for (std::size_t i = 0; i + 1 < comb.teeth.size(); i += 3)
        longest = std::max(longest, distance(comb.teeth[i], comb.teeth[i + 1]));
    CHECK(longest == doctest::Approx(1.).epsilon(1e-6));
}

TEST_CASE("the area inside a closed curve")
{
    // [area]
    // an ellipse of half axes 2 and 1, as an exact rational curve of the plane
    const auto ellipse = build_ellipse<T, 2>(2., 1.);
    const auto a = area_properties(ellipse);
    // a.area is positive: the curve runs counter-clockwise; a.centroid is its centre
    // [/area]
    CHECK(a.area == doctest::Approx(2. * pi).epsilon(1e-9));
    CHECK(norm(a.centroid) < 1e-9);
}

TEST_CASE("frames moving along a path")
{
    // [frames]
    // a helix of radius 1 and pitch 1, as a rational curve: 1.5 turns
    points_vector<T, 3> pts;
    for (int i = 0; i <= 60; ++i)
    {
        const T t = 3. * pi * i / 60;
        pts.push_back({std::cos(t), std::sin(t), t / (2. * pi)});
    }
    const auto helix = std::make_shared<const BSCurve<T, 3>>(interpolate(pts, 3, KnotsCalcMode::CHORD_LENGTH));
    const auto [u1, u2] = helix->bounds();

    // the frame that turns the least along the path
    const MovingFrame<T> steady{helix, u1, u2, FrameLaw::RotationMinimizing};
    // the frame of Frenet: its x is the principal normal of the path
    const MovingFrame<T> frenet{helix, u1, u2, FrameLaw::Frenet};

    const auto f = steady(0.5 * (u1 + u2));   // a Frame3: origin o, axes x, y, z
    // [/frames]
    // z is the unit tangent of the path, and the frame is orthonormal
    const T um = 0.5 * (u1 + u2);
    const auto t = helix->value(um, 1);
    CHECK(distance(f.z, t / norm(t)) < 1e-9);
    CHECK(distance(f.o, helix->value(um)) < 1e-12);
    CHECK(std::abs(f.x * f.y) < 1e-12);
    CHECK(std::abs(f.x * f.z) < 1e-12);
    CHECK(norm(f.x) == doctest::Approx(1.));
    // Frenet's frame turns with the helix; the other one turns less
    auto turn = [&](const MovingFrame<T> &m) {
        T total{};
        auto prev = m(u1).x;
        for (int i = 1; i <= 200; ++i)
        {
            const auto x = m(u1 + (u2 - u1) * i / 200).x;
            total += std::acos(std::clamp(prev * x, -1., 1.));
            prev = x;
        }
        return total;
    };
    CHECK(turn(steady) < turn(frenet));
}

TEST_CASE("a minimum without derivatives")
{
    // [minimize]
    // the point of the box [-2, 2] x [-1, 3] where Rosenbrock's function is smallest
    std::size_t calls{};
    auto f = [&calls](const std::array<T, 2> &x) {
        ++calls;
        return 100. * (x[1] - x[0] * x[0]) * (x[1] - x[0] * x[0]) + (1. - x[0]) * (1. - x[0]);
    };
    const auto r = nelder_mead(f, std::array<T, 2>{-1.2, 1.}, std::array<T, 2>{-2., -1.}, std::array<T, 2>{2., 3.}, 1e-8);
    // r.x: the point; r.f: the value there; r.evaluations; r.converged
    // [/minimize]
    CHECK(r.converged);
    CHECK(r.x[0] == doctest::Approx(1.).epsilon(1e-5));
    CHECK(r.x[1] == doctest::Approx(1.).epsilon(1e-5));
    CHECK(r.evaluations == calls);
}
