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
 * 4. **Where the edge leans.** Where c leans off the normal of H, the ball touching H and c
 *    reaches past the neighbouring sections near c (by about 0.13 lambda^2 r, lambda the lean):
 *    the envelope folds into itself. Only the envelope is built: refused (`Geometry`) where it
 *    reaches into the balls by more than `approx_tol` (`fold_depth`), and wherever, however
 *    shallow, the fold reaches its arcs, the normal of the surface reversed past its edge of
 *    regression (`reversed_part`). Both say to fillet that edge first. A point alone reversed,
 *    the nearest c on every section, is the rounding of the normal next to a side nearly a
 *    point (an edge leaning toward the corner by a few 1e-6 rad): refused too, without that
 *    advice. Where the foot on c stays at one point (c normal to a plane H), it is pinned there
 *    to the bit, the side of the surface a point to the bit (`pinned`).
 *
 * Refused (`Vertex`): an end ball not found on the centre line within the blend continued, a
 * station of the centre line not solved; the refusals of `skinned` (`Approximation`, with the
 * depth of the fold where there is one).
 */
#include <gbs-brep/fillet.h>

#include <gbs/offsets.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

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
     * How deep the envelope of the balls round a sharp edge at a corner reaches into other balls:
     * the exact arcs of 33 sections (`ball` on [0, span], the arc from its foot on H to its foot on c
     * round its centre, 130 points crowded toward its ends) against the balls of radius r centred on 257 stations of the
     * corner and on the kept part of each fillet over 2 r from its end ball (at te of the spine,
     * the vertex at tv, the kept part toward the other end of its edge), and the arcs of 17 sections of each fillet there against the balls of the
     * corner. 0 where the envelope is the boundary of the union of the balls.
     */
    template <std::floating_point T, typename Ball>
    T fold_depth(Ball &&ball, T span, const EdgeBlend<T> &g1, T tv1, T te1, const EdgeBlend<T> &g2, T tv2, T te2, T r)
    {
        struct Arc
        {
            point<T, 3> c, a, b;
        };
        auto points = [&](const Arc &x) {
            std::vector<point<T, 3>> pts;
            const auto e1 = x.a - x.c, e2 = x.b - x.c;
            const auto n = cross(e1, e2);
            const T ang = std::atan2(norm(n), e1 * e2);
            if (!(norm(n) > T(0)))
                return std::vector<point<T, 3>>{x.a};
            const auto u = e1 / norm(e1), w = cross(n / norm(n), u);
            // (the fold is a sliver near the foot on c, within a few % of the arc at a lean of 1
            // degree: points crowded toward both ends, as u^3)
            for (int i = 0; i <= 64; ++i)
                for (const T f : {std::pow(T(i) / T(64), T(3)), T(1) - std::pow(T(1) - T(i) / T(64), T(3))})
                {
                    const T th = ang * f;
                    pts.push_back(x.c + r * (std::cos(th) * u + std::sin(th) * w));
                }
            return pts;
        };
        std::vector<point<T, 3>> corner;
        std::vector<Arc> corner_arcs;
        for (int i = 0; i <= 256; ++i)
        {
            const auto st = ball(span * T(i) / T(256));
            corner.push_back(st.c);
            if (i % 8 == 0)
                corner_arcs.push_back({st.c, st.p1, st.p2});
        }
        // the kept part of a fillet: from its end ball toward the other end of its edge (the end
        // ball may be past the vertex), over 2 r of its centre line
        auto kept = [&](const EdgeBlend<T> &g, T tv, T te, std::vector<point<T, 3>> &centres, std::vector<Arc> &arcs) {
            const T other = std::abs(g.t1 - tv) < std::abs(g.t2 - tv) ? g.t2 : g.t1;
            const T dir = other > tv ? T(1) : T(-1);
            const T speed = norm(g.spine->value(te, 1));
            if (!(speed > T(0)))
                return;
            const T end = std::clamp(te + dir * T(2) * r / speed, std::min(g.a, g.b), std::max(g.a, g.b));
            for (int i = 0; i <= 64; ++i)
            {
                const T t = te + (end - te) * T(i) / T(64);
                centres.push_back(g.spine->value(t));
                if (i % 4 == 0 && g.contacts[0].curve && g.contacts[1].curve)
                    arcs.push_back({centres.back(), g.contacts[0].curve->value(t), g.contacts[1].curve->value(t)});
            }
        };
        std::vector<point<T, 3>> fillets;
        std::vector<Arc> fillet_arcs;
        kept(g1, tv1, te1, fillets, fillet_arcs);
        kept(g2, tv2, te2, fillets, fillet_arcs);
        auto dip = [&](const std::vector<Arc> &arcs, const std::vector<point<T, 3>> &balls) {
            T d{};
            for (const auto &x : arcs)
                for (const auto &p : points(x))
                {
                    T m = std::numeric_limits<T>::max();
                    for (const auto &c : balls)
                        m = std::min(m, distance(p, c));
                    d = std::max(d, r - m);
                }
            return d;
        };
        auto all = corner;
        all.insert(all.end(), fillets.begin(), fillets.end());
        return std::max(dip(corner_arcs, all), dip(fillet_arcs, corner));
    }

    /// x with 3 significant digits (a refusal message).
    template <std::floating_point T>
    std::string short_number(T x)
    {
        std::array<char, 32> buf{};
        std::snprintf(buf.data(), buf.size(), "%.3g", static_cast<double>(x));
        return buf.data();
    }

    /// The part of the arcs of a corner turned back (`reversed_part`).
    template <std::floating_point T>
    struct Reversed
    {
        T part{};     ///< the largest share of an arc, 0 where none is
        bool alone{}; ///< only the point read nearest the foot on c, on every section
    };

    /**
     * The part of the arcs of a corner surface (u across, v along on [0, span], the centre line
     * `spine`) where its normal S_u x S_v turns against the direction from the centre line, the
     * way it has at the foot on H (u = 0, middle of the span): the largest share of an arc, over
     * 33 sections, 129 points each crowded toward both ends as u^3 (the reversed part is a sliver
     * near the foot on c), u = 1 left out (a side that may be a point, its normal undefined). 0
     * where none is: a sign, no threshold. `alone`: on every section, only the point read nearest
     * the foot on c (the rounding of a normal next to a side nearly a point, an edge leaning
     * toward the corner by a few 1e-6 rad; not a fold of the envelope).
     */
    template <std::floating_point T>
    Reversed<T> reversed_part(const Surface<T, 3> &S, const Curve<T, 3> &spine, T span)
    {
        auto side = [&](T u, T v) -> T {
            const auto n = cross(S.value(u, v, 1, 0), S.value(u, v, 0, 1));
            const T d = n * (S.value(u, v) - spine.value(v));
            return std::isfinite(d) ? d : T(0);
        };
        const T ref = side(T(0), span / T(2));
        if (!(ref != T(0)))
            return {};
        std::vector<T> us;
        for (int j = 0; j <= 64; ++j)
            us.push_back(std::pow(T(j) / T(64), T(3))), us.push_back(T(1) - std::pow(T(1) - T(j) / T(64), T(3)));
        std::ranges::sort(us);
        const auto [b, e] = std::ranges::unique(us);
        us.erase(b, e);
        us.pop_back(); // (u = 1)
        const T last = T(1) - us.back();
        T worst{};
        for (int i = 0; i <= 32; ++i)
        {
            const T v = span * T(i) / T(32);
            // (the share of the arc: from the first point reversed to u = 1)
            for (const T u : us)
                if (side(u, v) * ref < T(0))
                {
                    worst = std::max(worst, T(1) - u);
                    break;
                }
        }
        return {worst, worst > T(0) && worst <= last};
    }

    /**
     * The corner around the sharp edge c (file header) of the fillets g1 and g2 ending at a vertex
     * (at t1 on g1, t2 on g2), r their radius: h1 and h2 the indices of their contacts on the face
     * H between them (the other contact of g1 on a face carrying c, `c_on` the pcurve of c on its
     * support; `c_on2` that of c on the face of the other contact of g2), [lo, hi] the bounds of
     * c and tc0 its parameter at the vertex, `ce` the edge of c. Its refusals name the edges of
     * g1 and g2, then c (the sharp edge their advice speaks of, "fillet that edge first").
     */
    template <std::floating_point T>
    auto corner_piece(const EdgeBlend<T> &g1, T t1, std::size_t h1, const EdgeBlend<T> &g2, T t2, std::size_t h2, const Curve<T, 3> &c, EdgeId ce,
                      std::shared_ptr<Curve<T, 2>> c_on, std::shared_ptr<Curve<T, 2>> c_on2, T lo, T hi, T tc0, T r, const FilletOptions<T> &o, const std::string &op) -> CornerPiece<T>
    {
        const T tol = o.tol;
        auto fail = [&](const char *what) { refuse<T>(BuildErrc::NonGeneric, RefusalReason::Vertex, op, what, {g1.edge, g2.edge, ce}); };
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
        std::optional<std::pair<point<T, 3>, point<T, 2>>> pinned;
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
            // (never pinned to one point where both end balls touch c within tol of one another:
            // the foot between them may stray by as much, the arc then no circle of the ball; c
            // normal to a plane H keeps it at one point, a pole as STEP readers find it, pinned
            // there to the bit where the stations do not part by more than the rounding of the
            // parameter of c, `pinned` below)
            if (pinned)
            {
                st.p2 = pinned->first, st.uv2 = pinned->second;
                return st;
            }
            const T t = std::clamp(x[2], lo, hi);
            // (the foot of the ball on c as the face has it, where Gauss-Newton put it: the arc a
            // circle of the ball)
            st.p2 = c1.value(t);
            st.uv2 = c_on->value(t);
            // (the foot moves along c as the face has it: the derivatives of the stations taken
            // along it, `skinned`. Where the arc meets c at a small angle, the lean of c off the
            // normal of H, the normal next to c follows the part of S_v across c, a few 1e-9 of
            // the span: the rounding of the foot across c, over the step of the differences,
            // turned it by up to 2.5e-5 on the blade of the guide)
            {
                const auto duv = c_on->value(t, 1);
                const auto tg = F.support->value(st.uv2[0], st.uv2[1], 1, 0) * duv[0] + F.support->value(st.uv2[0], st.uv2[1], 0, 1) * duv[1];
                if (const T l = norm(tg); l > T(0) && std::isfinite(l))
                    st.along2 = tg / l;
            }
            return st;
        };
        // decision 6: the envelope only, refused where it folds into itself by more than approx_tol
        // (the sharp edge leaning off the normal of H: the ball touching H and c reaches past the
        // neighbouring sections near c, by about 0.13 lambda^2 r; the exact fillet there is the
        // envelope cut along its self-intersection, not built)
        const T dip = fold_depth(ball, span, g1, t1, cp.t[0], g2, t2, cp.t[1], r);
        // (a fold deeper than the rounding of the distances measured, four epsilon of the radius
        // and of the coordinates of the end ball: a depth of a few 1e-16 where the edge leans away
        // from the corner is no fold, and neither said nor followed by the advice of a fold)
        const bool folds = dip > T(4) * std::numeric_limits<T>::epsilon() * (r + norm(cp.centre[0]));
        if (dip > o.approx_tol)
            refuse<T>(BuildErrc::NonGeneric, RefusalReason::Geometry, op,
                      "the ball rolling round a sharp edge at a corner reaches into its own envelope by " + short_number(dip) +
                          ", over approx_tol (the sharp edge leans too far off the normal of the face between the fillets): fillet that edge "
                          "first, take a smaller radius, or a looser approx_tol",
                      {g1.edge, g2.edge, ce});
        // (its side on c may stop moving: where the foot of the ball turns along c, or stays at
        // one point; its normal there not checked where it cannot be resolved, `skinned`. The
        // derivatives of the stations over 1e-4 of the span, of the second order at its ends:
        // near its side on c the stations move by little more than the rounding of their
        // coordinates over 1e-6 of it, and the normal follows their derivatives there. Over a
        // span of a few 1e-5 rad (a corner within 0.01 degree of flat) 1e-4 of it is so short that
        // the rounding of the stations turned the normal near c by up to 2e-4: the step is at
        // least the cube root of epsilon in phi (radians), the usual step of differences of the
        // second order, and at most a quarter of the span, its one-sided stencil within it)
        const T step = std::min(T(0.25), std::max(T(1e-4), std::cbrt(std::numeric_limits<T>::epsilon()) / span));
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
        // `pinned`: the foot of the ball on c, where the stations solved (those of `fold_depth`
        // and the 65 above) part by no more than the rounding of the parameter of c (4 epsilon
        // of it and of the bounds of c), is that of the first, to the bit: c normal to a plane H.
        // The side of the surface on c is then a point to the bit, its poles equal (`hermite_c1`),
        // not apart by the rounding of their coordinates: the sections all tangent to c there,
        // the surface moves as the square of the distance to that side, and that rounding, over
        // the knot interval along it, turned the normal next to it by up to 2.5e-5 in a corner
        // within 0.01 degree of flat turned off the axes (design note, section 9.7; the
        // derivatives taken on the differences of the poles, `ders_span`, for the same reason)
        {
            const T t0 = solved.begin()->second[2];
            T spread{};
            for (const auto &[sp, x] : solved)
                spread = std::max(spread, std::abs(x[2] - t0));
            if (spread <= T(4) * std::numeric_limits<T>::epsilon() * (std::abs(t0) + (hi - lo)))
            {
                const auto st0 = ball(T(0));
                pinned = std::pair{st0.p2, st0.uv2};
            }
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
        // (a corner that cannot be approximated: said so, with how far the ball reaches into its
        // own envelope, the fold whose edge of regression may cross the arcs at a smaller radius)
        const auto sk = [&] {
            try
            {
                return skinned(ball, std::array<const Surface<T, 3> *, 2>{H.support.get(), F.support.get()}, T(0), span, o.approx_tol, o.angular_tol, breaks, {},
                               std::array<bool, 2>{false, true}, step, true);
            }
            catch (const BuildFailure &e)
            {
                if (e.error().reason != RefusalReason::Approximation)
                    throw;
                refuse<T>(e.error().code, RefusalReason::Approximation, op,
                          "the surface of a corner rolled round a sharp edge cannot be approximated (" + e.error().message +
                              (folds ? "); the ball reaches into its own envelope there by " + short_number(dip) +
                                           " (where the sharp edge leans off the normal of the face between the fillets, the envelope turns back on "
                                           "itself near it): fillet that edge first"
                                     : std::string("); the ball does not reach into its own envelope there (to the rounding)")),
                          {g1.edge, g2.edge, ce});
            }
        }();
        // decision 6 (b): refused wherever the fold reaches the arcs, however shallow. Past the
        // edge of regression of the fold the envelope turns back, and its normal (S_u x S_v)
        // points the other way round the centre line than at the foot on H: a sliver of the
        // face facing the wrong way (`reversed_part`)
        // A point alone, the nearest the foot on c on every section, is not a fold: the rounding
        // of the normal next to a side nearly a point (an edge leaning toward the corner by a few
        // 1e-6 rad), where the arcs measured meet the fillets beyond angular_tol (design note,
        // section 9.5: refused, without the advice of a fold; a corner nearly flat turned off the
        // axes, refused so as the rounding fell, is built since its side on c is pinned, 9.7)
        if (const auto rev = reversed_part(*sk.surface, *sk.spine, span); rev.alone)
            refuse<T>(BuildErrc::NonGeneric, RefusalReason::Geometry, op,
                      "the envelope of the ball rolling round a sharp edge at a corner has its normal reversed at its point nearest that edge, where "
                      "its side on the edge is nearly a point: the rounding of its points leaves its normal unresolved there, and its arcs may "
                      "meet the fillets beyond angular_tol",
                      {g1.edge, g2.edge, ce});
        else if (rev.part > T(0) && folds)
            refuse<T>(BuildErrc::NonGeneric, RefusalReason::Geometry, op,
                      "the envelope of the ball rolling round a sharp edge at a corner turns back on itself near that edge, its normal reversed over " +
                          short_number(rev.part * T(100)) +
                          " % of an arc (the sharp edge leans off the normal of the face between the fillets; the ball reaches into its own envelope by " +
                          short_number(dip) + "): fillet that edge first",
                      {g1.edge, g2.edge, ce});
        else if (rev.part > T(0))
            refuse<T>(BuildErrc::NonGeneric, RefusalReason::Geometry, op,
                      "the envelope of the ball rolling round a sharp edge at a corner has its normal reversed over " + short_number(rev.part * T(100)) +
                          " % of an arc near that edge, the ball not reaching into its own envelope there (to the rounding)",
                      {g1.edge, g2.edge, ce});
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
