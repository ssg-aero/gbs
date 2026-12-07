// The fillet along a face narrower than the ball (the nose of a blade at its root), and the skin
// of a fillet whose centre line runs unevenly near its end (brep_fillet_blade_root.md).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>

#include <array>
#include <cmath>
#include <memory>
#include <numbers>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
}

TEST(tests_brep_fillet_narrow_face, skin_of_a_centre_line_run_unevenly_near_its_end)
{
    // the fillet of radius r between the plane z = 0 and the cylinder of radius 1 about z, its
    // stations taken at the angle 3 (e^(l s) - 1) / (e^l - 1), s in [0, 1]: the centre line runs
    // l times faster at its end than on average (an intersection curve parametrized unevenly
    // there). Its derivatives at the end of the first order erred by the step of the differences
    // times the second derivative of the stations, whatever the spans next to it: the normal of
    // the skin stayed out of angular_tol there up to the cap of spans, refused ("the normal of the
    // surface cannot be approximated"). One-sided of the second order now: within the tolerances
    const T R = 1., Theta = 3.;
    const ax2<T, 3> ax{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}};
    const Plane<T> plane{ax, std::array<T, 4>{-10., 10., -10., 10.}};
    const CylindricalSurface<T> cylinder{R, ax, std::array<T, 4>{0., 2. * std::numbers::pi, -1., 1.}};
    for (const T l : {15., 20.})
        for (const T r : {1e-3, 1e-4})
        {
            INFO("l " << l << ", r " << r);
            auto angle = [&](T s) { return Theta * std::expm1(l * s) / std::expm1(l); };
            auto ball = [&](T s) {
                fillet_detail::Station<T> st;
                const T t = angle(s), c = std::cos(t), sn = std::sin(t);
                st.c = {(R + r) * c, (R + r) * sn, r};
                st.p1 = {(R + r) * c, (R + r) * sn, 0.};
                st.p2 = {R * c, R * sn, r};
                st.uv1 = {(R + r) * c, (R + r) * sn};
                st.uv2 = {t, r};
                return st;
            };
            const T approx_tol = 1e-5 * r, angular_tol = 1e-5;
            const auto sk = fillet_detail::skinned<T>(ball, std::array<const Surface<T, 3> *, 2>{&plane, &cylinder}, 0., 1., approx_tol, angular_tol);
            CHECK_LE(sk.deviation, approx_tol / 2.);
            // the normal of the skin at the ends and next to them, radial from the centre line
            for (const T s : {0., 1e-7, 1e-4, 1. - 1e-4, 1. - 1e-7, 1.})
                for (const T u : {0., 0.5, 1.})
                {
                    const auto st = ball(s);
                    const auto p = sk.surface->value(u, s);
                    auto e = p - st.c;
                    e = e / norm(e);
                    const auto n = normal_direction(*sk.surface, u, s);
                    INFO("s " << s << ", u " << u);
                    CHECK_LE(norm(cross(n, e)), angular_tol);
                }
        }
}
