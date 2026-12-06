#pragma once
/**
 * @file fillet_corner.h
 * @brief The corner of two fillets around a sharp edge (`fillet_detail::corner_piece`): at a
 * vertex v of three edges where two edges are filleted, not tangentially, and the third edge c is
 * left sharp with the other convexity (the fillets part there: the side of a blade at the root of
 * its sharp corner, `docs/sources/design/brep_fillet_blade_root.md`, PR 3). The ball of each
 * fillet goes on until it touches c; from there it rolls around c, touching c and the face H
 * between the fillets, to the ball of the other fillet. The corner is closed by the envelope of
 * that ball.
 *
 * 1. **The end balls.** The ball of each fillet that touches c: where its contact on the face
 *    carrying c crosses c, at Q, in the parameters of that face (`end_ball`). The fillet ends on
 *    its arc there.
 * 2. **The centre line** of the corner runs round c from one end ball to the other: the points r
 *    from H (on H offset by r toward the ball) and r from c, at the angle phi round c in the plane
 *    across c (Gauss-Newton on the parameters of the offset and of c, from the nearest station
 *    solved). phi runs from 0 at the first end ball to the angle of the second, the short way.
 * 3. **The surface** is the envelope of the ball between its foot on H (contact 0) and its foot on
 *    c (contact 1): the arc of circle between them at each station, skinned as the surface of an
 *    approximated fillet (`skinned`: `approx_tol`, `angular_tol` on the normal). Contact 1 runs
 *    along c from Q1 to Q2; where c is normal to a plane H, it does not move: Q1 = Q2 and the side
 *    of the surface there is a point.
 *
 * Refused (`Vertex`): an end ball not found on the centre line within the blend continued, a
 * station of the centre line not solved; the refusals of `skinned`.
 */
#include <gbs-brep/fillet.h>

#include <gbs/offsets.h>

#include <cmath>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <string>

namespace gbs::brep::fillet_detail
{
    /// The corner of two fillets around a sharp edge c, on phi in [a, b] round c (file header).
    template <std::floating_point T>
    struct CornerPiece
    {
        std::shared_ptr<Surface<T, 3>> surface; ///< u across (the foot on H at 0, the foot on c at 1), v = phi
        T deviation{};                          ///< largest distance from the envelope of the ball
        std::shared_ptr<Curve<T, 3>> spine;     ///< its centre line, on [a, b]
        T a{}, b{};
        /// contact 0 on H (its support that of the first fillet), contact 1 on c (its support
        /// the surface of the face of the first fillet that carries c, its pcurve that of c)
        std::array<BlendContact<T>, 2> contacts;
        std::array<T, 2> t{};               ///< the end balls on the centre lines of the two fillets
        std::array<T, 2> tc{};              ///< their feet Q1 and Q2 on c (the parameter of c)
        std::array<point<T, 3>, 2> centre{}; ///< their centres O1 and O2
    };

    /// The foot of p on the curve c from t (Newton on (p - c) . c' = 0, within [lo, hi]); nullopt where it does not converge.
    template <std::floating_point T>
    auto foot_on_curve(const Curve<T, 3> &c, const point<T, 3> &p, T t, T lo, T hi) -> std::optional<T>
    {
        for (int i = 0; i < 50; ++i)
        {
            const auto q = c.value(t), d1 = c.value(t, 1), d2 = c.value(t, 2);
            const auto e = p - q;
            // f(t) = (p - c) . c', f' = -c' . c' + (p - c) . c''
            const T f = e * d1, df = e * d2 - d1 * d1;
            if (!(std::abs(df) > T(0)))
                return std::nullopt;
            const T nt = std::clamp(t - f / df, lo, hi);
            if (std::abs(nt - t) <= T(1e-15) * (T(1) + std::abs(t) + (hi - lo)))
                return nt;
            t = nt;
        }
        const T e = (p - c.value(t)) * c.value(t, 1);
        return std::abs(e) <= T(1e-9) * norm(c.value(t, 1)) * (T(1) + norm(p - c.value(t))) ? std::optional<T>{t} : std::nullopt;
    }

    /**
     * The ball of the fillet g that touches c: where its contact k crosses c on the face carrying
     * both, in the parameters of that face (`c_on` the pcurve of c there: a face sewn looser than
     * tol puts c off its surface, and the contact must end on the boundary of the face as its wire
     * has it), from t0 on g (the end at the vertex) and tc0 on c (Gauss-Newton on pcurve(t) =
     * c_on(tc), within the blend continued and [lo, hi]); its parameters on g and on c, nullopt
     * where the contact does not cross c. The ball is r from c there, its centre at a minimum of
     * that distance along the centre line: the crossing, not the distance, is solved.
     */
    template <std::floating_point T>
    auto end_ball(const EdgeBlend<T> &g, std::size_t k, T t0, const Curve<T, 2> &c_on, T tc0, T lo, T hi) -> std::optional<std::pair<T, T>>
    {
        const auto &pc = *g.contacts[k].pcurve;
        thick_detail::Vec<T> x(2);
        x << t0, tc0;
        const T scale = T(1) + norm(pc.value(t0));
        const T res = thick_detail::gauss_newton<T>(x, [&](const thick_detail::Vec<T> &y, thick_detail::Vec<T> &f, thick_detail::Mat<T> &J) {
            const T t = std::clamp(y[0], g.a, g.b), tc = std::clamp(y[1], lo, hi);
            const auto d = pc.value(t) - c_on.value(tc);
            const auto dt = pc.value(t, 1), dc = c_on.value(tc, 1);
            f.resize(2);
            J.resize(2, 2);
            f << d[0], d[1];
            for (int i = 0; i < 2; ++i)
                J.row(i) << dt[i], -dc[i];
        });
        if (!(res <= T(1e-12) * scale) || x[0] < g.a || x[0] > g.b || x[1] < lo || x[1] > hi)
            return std::nullopt;
        return std::pair{x[0], x[1]};
    }

    /**
     * The corner around the sharp edge c (file header) of the fillets g1 and g2 ending at a vertex
     * (at t1 on g1, t2 on g2), r their radius: h1 and h2 the indices of their contacts on the face
     * H between them (the other contact of g1 on a face carrying c, `c_on` the pcurve of c on its
     * support; `c_on2` that of c on the face of the other contact of g2), [lo, hi] the bounds of
     * c and tc0 its parameter at the vertex.
     */
    template <std::floating_point T>
    auto corner_piece(const EdgeBlend<T> &g1, T t1, std::size_t h1, const EdgeBlend<T> &g2, T t2, std::size_t h2, const Curve<T, 3> &c,
                      std::shared_ptr<Curve<T, 2>> c_on, std::shared_ptr<Curve<T, 2>> c_on2, T lo, T hi, T tc0, T r, const FilletOptions<T> &o, const std::string &op) -> CornerPiece<T>
    {
        const T tol = o.tol;
        auto fail = [&](const char *what) { refuse<T>(BuildErrc::NonGeneric, RefusalReason::Vertex, op, what, {g1.edge, g2.edge}); };
        CornerPiece<T> cp;
        const std::size_t k1 = 1 - h1;
        const auto b1 = end_ball(g1, k1, t1, *c_on, tc0, lo, hi), b2 = end_ball(g2, 1 - h2, t2, *c_on2, tc0, lo, hi);
        if (!b1 || !b2)
            fail("the ball of a fillet does not reach the sharp edge at a corner within the blend continued");
        cp.t = {b1->first, b2->first};
        cp.tc = {b1->second, b2->second};
        cp.centre = {g1.spine->value(cp.t[0]), g2.spine->value(cp.t[1])};
        // c as the face of the first fillet has it (its pcurve there on the surface: a face sewn
        // looser than tol puts it off c), the ball rolled round it; the second end ball touches c
        // as its own face has it, within the gap of the faces there (a kink of that gap over r
        // between the corner and the second fillet; a curve moving from one to the other would
        // make the feet of the ball leave its characteristic circles: no envelope)
        const auto &F = g1.contacts[k1];
        const CurveOnSurface<T, 3> c1{c_on, F.support};
        // the frame round c: a(t) from the first end ball, b = tau x a
        const auto ref = cp.centre[0] - c1.value(cp.tc[0]);
        auto frame = [&](const point<T, 3> &d1) {
            const auto tau = unit(d1);
            const auto a = unit(ref - (ref * tau) * tau);
            return std::array{tau, a, cross(tau, a)};
        };
        const auto [tau2, a2, bb2] = frame(c.value(cp.tc[1], 1));
        const auto e2 = cp.centre[1] - c1.value(cp.tc[1]);
        const T phi2 = std::atan2(e2 * bb2, e2 * a2);
        const T span = std::abs(phi2);
        // H offset by r toward the ball (the side of the first end ball off H)
        const auto &H = g1.contacts[h1];
        const auto uvh = H.pcurve->value(cp.t[0]);
        const auto nh = normal_direction(*H.support, uvh[0], uvh[1]);
        const T d = (cp.centre[0] - H.support->value(uvh[0], uvh[1])) * nh > T(0) ? r : -r;
        const auto off = offset_surface<T>(H.support, d, tol);
        if (!off)
            fail("the face between two fillets at a corner cannot be offset by the radius");
        const auto &oh = *off;
        // the stations, each from the nearest solved (U, V on the offset, t on c)
        std::map<T, std::array<T, 3>> solved;
        solved[T(0)] = {uvh[0], uvh[1] + oh.dv, cp.tc[0]};
        const T sgn = phi2 < T(0) ? T(-1) : T(1);
        // where both balls touch c within tol of one point, its foot pinned there: the side of the
        // corner on c exactly a point (a pole, as STEP readers find it), the arcs ending on it
        // within the stray of the foot between them
        const bool pinned = norm(c1.value(cp.tc[0]) - c1.value(cp.tc[1])) <= tol;
        auto ball = [&, sgn](T s) -> Station<T> {
            const T phi = sgn * s;
            auto it = solved.lower_bound(s);
            if (it == solved.end() || (it != solved.begin() && std::abs(std::prev(it)->first - s) < std::abs(it->first - s)))
                it = std::prev(it);
            thick_detail::Vec<T> x(3);
            x << it->second[0], it->second[1], it->second[2];
            const T res = thick_detail::gauss_newton<T>(x, [&](const thick_detail::Vec<T> &y, thick_detail::Vec<T> &f, thick_detail::Mat<T> &J) {
                std::array<point<T, 3>, 4> D;
                oh.surface->derivatives(y[0], y[1], 1, 1, D.data());
                const T t = std::clamp(y[2], lo, hi);
                // (the point on c as the face has it, its derivatives on c itself: those of a curve on a
                // surface are numerical, too rough for Gauss-Newton to converge to its precision)
                const auto q = c1.value(t), d1 = c.value(t, 1), d2 = c.value(t, 2);
                const auto [tau, a, b] = frame(d1);
                const auto w = (-std::sin(phi)) * a + std::cos(phi) * b;
                const auto g = D[0] - q;
                const auto dtau = (d2 - (d2 * tau) * tau) / norm(d1);
                f.resize(3);
                J.resize(3, 3);
                f << (g * g - r * r) / (T(2) * r), g * tau, g * w;
                J.row(0) << (g * D[2]) / r, (g * D[1]) / r, -(g * d1) / r;
                J.row(1) << D[2] * tau, D[1] * tau, -(d1 * tau) + g * dtau;
                J.row(2) << D[2] * w, D[1] * w, -(d1 * w);
            });
            if (!(res <= T(1e-10) * (r + tol)))
                fail("the centre line of the ball round a sharp edge at a corner cannot be solved");
            solved[s] = {x[0], x[1], x[2]};
            Station<T> st;
            st.c = oh.surface->value(x[0], x[1]);
            st.uv1 = {x[0], x[1] - oh.dv};
            st.p1 = H.support->value(st.uv1[0], st.uv1[1]);
            const T t = pinned ? cp.tc[0] : std::clamp(x[2], lo, hi);
            // (its foot on c itself, within the gap of the faces from c as the face has it)
            st.p2 = c.value(t);
            st.uv2 = c_on->value(t);
            return st;
        };
        // (its foot on c within 10 approx_tol of one point: the side there nearly a point; the
        // derivatives of the stations over a step that moves them by 1e-9 of their coordinates at
        // least, 1e-6 of the span or more, 1e-4 at most: a narrow corner moves them by little
        // more than the rounding of their coordinates over 1e-6 of it, `skinned`)
        const bool still = norm(c1.value(cp.tc[0]) - c1.value(cp.tc[1])) <= T(10) * o.approx_tol;
        const T step = std::clamp(T(1e-9) * (norm(cp.centre[0]) + r) / (r * span), T(1e-6), T(1e-4));
        // a station where a contact crosses a knot of its face below C3, as along a fillet
        // (`knot_breaks`, on the pcurves of the contacts through 65 stations)
        std::array<std::vector<point<T, 2>>, 2> rough;
        std::vector<T> at;
        for (int i = 0; i <= 64; ++i)
        {
            const T sp = span * T(i) / T(64);
            const auto st = ball(sp);
            rough[0].push_back(st.uv1), rough[1].push_back(st.uv2);
            at.push_back(sp);
        }
        std::array<std::shared_ptr<Curve<T, 2>>, 2> rpc;
        std::array<Support<T>, 2> sup;
        for (std::size_t k = 0; k < 2; ++k)
        {
            std::vector<T> kn{at.front()};
            kn.insert(kn.end(), at.begin(), at.end());
            kn.push_back(at.back());
            rpc[k] = std::make_shared<BSCurve<T, 2>>(rough[k], kn, std::size_t{1});
            sup[k].surface = k == 0 ? H.support : F.support;
        }
        const auto breaks = knot_breaks<T>(ball, rpc, sup, T(0), span);
        const auto sk = skinned(ball, std::array<const Surface<T, 3> *, 2>{H.support.get(), F.support.get()}, T(0), span, o.approx_tol, o.angular_tol, breaks, {},
                                std::array<bool, 2>{false, still}, step);
        cp.surface = sk.surface;
        cp.deviation = sk.deviation;
        cp.spine = sk.spine;
        cp.a = T(0), cp.b = span;
        for (std::size_t k = 0; k < 2; ++k)
        {
            auto &ct = cp.contacts[k];
            const auto &from = k == 0 ? H : F;
            ct.face = from.face;
            ct.support = from.support;
            ct.pcurve = sk.pcurves[k];
            ct.curve = std::make_shared<CurveOnSurface<T, 3>>(ct.pcurve, ct.support);
            ct.on_blend = segment<T>({T(k), T(0)}, {T(k), span}, T(0), span);
            T dev{};
            for (int i = 0; i <= 64; ++i)
            {
                const T s = span * T(i) / T(64);
                dev = std::max(dev, norm(cp.surface->value(T(k), s) - ct.curve->value(s)));
            }
            ct.deviation = dev;
        }
        return cp;
    }
}
