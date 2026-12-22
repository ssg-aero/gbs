#pragma once

/**
 * @file pcurve.h
 * @brief Native BREP core, stage 1: pcurve of an edge on a surface, either
 * extracted exactly (the edge is a `CurveOnSurface` on that very surface) or
 * projected point by point and interpolated.
 *
 * Design: docs/sources/design/brep_core.md, section 6.2; architecture note
 * docs/sources/design/brep_pr05_face_wire.md.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <expected>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <vector>

#include <gbs-brep/model.h>
#include <gbs-brep/closure.h>
#include <gbs/bscinterp.h>
#include <gbs/curveonsurface.h>
#include <gbs/intersect/intersection_curve.h>
#include <gbs/extrema.h>
#include <gbs/primitives.h>
#include <gbs/transform.h>

namespace gbs::brep
{
    /// Parameters of the face-from-wire builders.
    template <std::floating_point T>
    struct MakeFaceOptions
    {
        T tol = brep_default_tolerance<T>;          ///< face tolerance; edges are raised to at least this
        T pcurve_tol = brep_pcurve_approx_tol<T>;   ///< accepted 3D deviation of a projected pcurve (and of the edge from the surface)
        std::size_t pcurve_degree = 3;              ///< degree of the interpolated pcurves
        std::size_t n_samples_min = 9;              ///< first sampling of an edge
        std::size_t n_samples_max = 1025;           ///< sampling refined (2n - 1) until pcurve_tol is met or this is reached
        /// Sense in which the wires are given: Forward when the outer wire runs counter-clockwise around
        /// the surface normal (STEP: `advanced_face.same_sense`). It only places a seam co-edge that
        /// nothing else places: one between two poles, as on a half sphere bounded by its seam.
        Orientation sense = Orientation::Forward;
    };

    using gbs::PCurveFit;

    /// Why a pcurve could not be built.
    enum class PCurveErrc : std::uint8_t
    {
        OffSurface,    ///< a point of the edge is farther than pcurve_tol from the surface
        BeyondBounds,  ///< the edge leaves the bounds of the surface (on it, continued, but out of its box)
        CrossesSeam,   ///< the edge goes across the seam of a closed surface (split it first)
        NotConverged,  ///< pcurve_tol not reached with n_samples_max samples
    };

    namespace detail
    {
        /**
         * Largest gap of an interpolation through the nodes `t`, `gap(s)` measuring it at the
         * parameter s and `dev` being the gap at the nodes: at the middle of each span, then, once
         * these are within `limit`, at its quarters and at the top of the parabola through these
         * three gaps when it is concave (the error of an interpolation peaks off the middle in the
         * end spans).
         */
        template <std::floating_point T, typename Gap>
        T interpolation_gap(std::span<const T> t, const Gap &gap, T dev, T limit)
        {
            std::vector<T> mid(t.size() - 1);
            for (std::size_t i = 0; i + 1 < t.size(); ++i)
            {
                mid[i] = gap((t[i] + t[i + 1]) / 2);
                dev = std::max(dev, mid[i]);
            }
            for (std::size_t i = 0; i + 1 < t.size() && dev <= limit; ++i)
            {
                const T h = (t[i + 1] - t[i]) / 4, tm = (t[i] + t[i + 1]) / 2;
                const T d1 = gap(tm - h), d3 = gap(tm + h), c = d1 - 2 * mid[i] + d3;
                dev = std::max({dev, d1, d3});
                if (c < T(0))
                    dev = std::max(dev, gap(std::clamp(tm + h * (d1 - d3) / (2 * c), t[i], t[i + 1])));
            }
            return dev;
        }

        /**
         * Gauss-Newton projection of `p` on `srf` from the seed `uv`, clamped to the
         * parametric rectangle. Returns {u, v, distance}. Converges quadratically for
         * points on the surface; at a singular point (pole) it stops where it is.
         */
        template <std::floating_point T>
        auto project_point(const Surface<T, 3> &srf, const point<T, 3> &p, point<T, 2> uv) -> std::array<T, 3>
        {
            const auto [u1, u2, v1, v2] = srf.bounds();
            const T eps = std::numeric_limits<T>::epsilon() * 16;
            for (int it = 0; it < 30; ++it)
            {
                const auto r = srf.value(uv[0], uv[1]) - p;
                const auto su = srf.value(uv[0], uv[1], 1, 0);
                const auto sv = srf.value(uv[0], uv[1], 0, 1);
                const T a = (su * su), b = (su * sv), c = (sv * sv);
                const T g1 = (su * r), g2 = (sv * r);
                const T det = a * c - b * b;
                if (!(det > eps * a * c) || !std::isfinite(det))
                    break; // singular (pole) or degenerate metric
                const T du = -(c * g1 - b * g2) / det;
                const T dv = -(a * g2 - b * g1) / det;
                const point<T, 2> next{std::clamp(uv[0] + du, u1, u2), std::clamp(uv[1] + dv, v1, v2)};
                const T step = std::abs(next[0] - uv[0]) / (u2 - u1) + std::abs(next[1] - uv[1]) / (v2 - v1);
                uv = next;
                if (step < T(1e-15))
                    break;
            }
            return {uv[0], uv[1], distance(srf.value(uv[0], uv[1]), p)};
        }

        /**
         * Global projection: bracketed derivative-free search, then Gauss-Newton refinement.
         * The search may stop in a local minimum on the border of the parametric rectangle (a
         * point near the seam of a closed surface, on the other side): if the result is not on
         * the surface, Gauss-Newton is restarted from the nearest node of a 32 x 32 grid.
         */
        template <std::floating_point T>
        auto project_point_global(const Surface<T, 3> &srf, const point<T, 3> &p, T tol) -> std::array<T, 3>
        {
            // a primitive inverts the point in closed form
            if (auto e = dynamic_cast<const ElementarySurface<T> *>(&srf))
            {
                const auto [u1, u2, v1, v2] = srf.bounds();
                auto uv = e->parameters(p);
                const auto r = project_point(srf, p, point<T, 2>{std::clamp(uv[0], u1, u2), std::clamp(uv[1], v1, v2)});
                if (r[2] <= tol)
                    return r;
            }
            auto [u, v, d] = extrema_surf_pnt(srf, p, tol);
            auto best = project_point(srf, p, point<T, 2>{u, v});
            if (best[2] > d)
                best = {u, v, d};
            if (best[2] <= tol)
                return best;
            const auto [u1, u2, v1, v2] = srf.bounds();
            constexpr int n = 32;
            point<T, 2> seed{u1, v1};
            T dmin = std::numeric_limits<T>::max();
            for (int i = 0; i <= n; ++i)
                for (int j = 0; j <= n; ++j)
                {
                    const point<T, 2> uv{u1 + (u2 - u1) * T(i) / T(n), v1 + (v2 - v1) * T(j) / T(n)};
                    const T dij = distance(srf.value(uv[0], uv[1]), p);
                    if (dij < dmin)
                        dmin = dij, seed = uv;
                }
            const auto grid = project_point(srf, p, seed);
            return grid[2] < best[2] ? grid : best;
        }

        /// True if the parametric point is a singular point of the surface for the coordinate k (dS/dk ~ 0).
        template <std::floating_point T>
        bool free_coordinate(const Surface<T, 3> &srf, const point<T, 2> &uv, std::size_t k)
        {
            const auto su = srf.value(uv[0], uv[1], 1, 0);
            const auto sv = srf.value(uv[0], uv[1], 0, 1);
            const T nu = norm(su), nv = norm(sv);
            const T scale = std::max(nu, nv);
            return scale > T(0) && (k == 0 ? nu : nv) < T(1e-7) * scale;
        }

        /**
         * Whether the point `w` of `srf` is within `tol` in 3D of the seam of direction `k` (its iso
         * line at `lo` or `hi`), where the surface is wider than `2 tol` around the seam (the iso
         * line half a period away farther than `2 tol` from it): on a surface narrower than that,
         * every point would be, and the seam is told by the parameter alone.
         */
        template <std::floating_point T>
        bool near_seam(const Surface<T, 3> &srf, const point<T, 2> &w, std::size_t k, T lo, T hi, T tol)
        {
            if (!(tol > T(0)))
                return false;
            auto q = w;
            q[k] = lo;
            const auto p = srf.value(w[0], w[1]), a = srf.value(q[0], q[1]);
            q[k] = hi;
            if (!(std::min(distance(p, a), distance(p, srf.value(q[0], q[1]))) <= tol))
                return false;
            q[k] = (lo + hi) / T(2);
            return distance(a, srf.value(q[0], q[1])) > T(2) * tol;
        }

        /**
         * Makes the parametric samples of an edge continuous on a closed surface:
         * a sample lying on the seam (u = u1 or u = u2) takes the value consistent
         * with its resolved neighbours; if the whole edge lies on the seam, the
         * value nearest to `hint` (where the previous co-edge ended) is taken.
         * Samples at a singular point copy the free coordinate of a neighbour.
         *
         * Where two consecutive samples are then more than half a period apart, the
         * samples within `seam_tol` of the seam in 3D (`near_seam`: an edge ending on the seam
         * a little past it, within the accuracy the seam is accepted at) that lie
         * on the other side are brought onto the seam on the side of their
         * neighbours (moved in 3D by less than `seam_tol`; `project_pcurve` measures
         * the deviation of the pcurve at the samples too, and the edge takes it as
         * its tolerance). Returns false if a jump remains
         * (the edge crosses the seam).
         */
        template <std::floating_point T>
        bool make_continuous(const Surface<T, 3> &srf, const SurfaceClosure &cl, std::vector<point<T, 2>> &uv,
                             const std::optional<point<T, 2>> &hint, T seam_tol = T(0))
        {
            const auto [u1, u2, v1, v2] = srf.bounds();
            const std::array<T, 2> lo{u1, v1}, hi{u2, v2};
            const std::array<bool, 2> closed{cl.closed_u, cl.closed_v};
            const std::size_t n = uv.size();

            for (std::size_t k = 0; k < 2; ++k)
            {
                const T period = hi[k] - lo[k];
                const T seam_eps = T(1e-7) * period;
                const std::vector<point<T, 2>> given = uv;
                // near: the samples within seam_tol of the seam, also unresolved (the second pass)
                auto pass = [&](bool near) {
                    uv = given;
                    std::vector<std::uint8_t> resolved(n, 1), shifted(n, 0);
                    for (std::size_t i = 0; i < n; ++i)
                    {
                        const bool on_seam = closed[k] && (std::abs(uv[i][k] - lo[k]) < seam_eps || std::abs(uv[i][k] - hi[k]) < seam_eps);
                        if (on_seam || free_coordinate(srf, uv[i], k))
                            resolved[i] = 0;
                        else if (near && near_seam(srf, uv[i], k, lo[k], hi[k], seam_tol))
                            resolved[i] = 0, shifted[i] = 1;
                    }
                    auto pick = [&](std::size_t i, T ref) {
                        if (free_coordinate(srf, uv[i], k))
                            uv[i][k] = ref; // singular point: any value is the same 3D point
                        else if (shifted[i]) // near the seam: kept on the side of ref, else brought onto it
                        {
                            const T x = uv[i][k];
                            if (std::abs(x - ref) > period / 2)
                                uv[i][k] = std::abs(lo[k] - ref) <= std::abs(hi[k] - ref) ? lo[k] : hi[k];
                        }
                        else
                            uv[i][k] = std::abs(lo[k] - ref) <= std::abs(hi[k] - ref) ? lo[k] : hi[k];
                        resolved[i] = 1;
                    };
                    const auto first = std::ranges::find(resolved, std::uint8_t{1});
                    if (first == resolved.end())
                    {
                        const T ref = hint ? (*hint)[k] : lo[k];
                        for (std::size_t i = 0; i < n; ++i)
                            pick(i, ref);
                    }
                    else
                    {
                        const auto f = static_cast<std::size_t>(first - resolved.begin());
                        for (std::size_t i = f; i-- > 0;)
                            pick(i, uv[i + 1][k]);
                        for (std::size_t i = f + 1; i < n; ++i)
                            if (!resolved[i])
                                pick(i, uv[i - 1][k]);
                    }
                    if (closed[k])
                        for (std::size_t i = 1; i < n; ++i)
                            if (std::abs(uv[i][k] - uv[i - 1][k]) > period / 2)
                                return false;
                    return true;
                };
                // the second pass where a jump remains, or for an edge along the seam within seam_tol
                // whose side is sought (hint): it takes the side of the hint as one on the seam
                const bool along = hint && closed[k] && seam_tol > T(0) && std::ranges::all_of(given, [&](const point<T, 2> &w) { return near_seam(srf, w, k, lo[k], hi[k], seam_tol); });
                if (along ? !pass(true) : !pass(false) && !(closed[k] && seam_tol > T(0) && pass(true)))
                    return false;
            }
            return true;
        }
    } // namespace detail

    /**
     * @brief Exact pcurve of an edge on `srf`: the 2D curve of the edge's
     * `CurveOnSurface` when it lies on that very surface (same `shared_ptr`),
     * nullptr otherwise. Its parameter is the edge's parameter.
     */
    template <std::floating_point T>
    [[nodiscard]] auto extract_pcurve(const Edge<T> &e, const std::shared_ptr<Surface<T, 3>> &srf) -> std::shared_ptr<Curve<T, 2>>
    {
        auto cos = std::dynamic_pointer_cast<CurveOnSurface<T, 3>>(e.curve);
        if (cos && cos->p_basisSurface() == srf)
            return cos->p_basisCurve();
        return nullptr;
    }

    namespace detail
    {
        /**
         * The iso line of a B-spline surface at the parameter `fixed` of v (`along_u`) or of u:
         * the row or column of poles on a bound (within rounding of it), a knot insertion inside;
         * nullopt beyond the bounds.
         */
        template <typename S, std::floating_point T>
        auto row_or_iso(const S &srf, bool along_u, T fixed) -> std::optional<decltype(srf.isoU(T{}))>
        {
            using C = decltype(srf.isoU(T{}));
            const auto [u1, u2, v1, v2] = srf.bounds();
            const T lo = along_u ? v1 : u1, hi = along_u ? v2 : u2;
            const T eps = T(1e-12) * (T(1) + hi - lo);
            if (fixed < lo - eps || fixed > hi + eps)
                return std::nullopt;
            if (std::abs(fixed - lo) <= eps)
                return along_u ? C{srf.polesU(0), srf.knotsFlatsU(), srf.degreeU()} : C{srf.polesV(0), srf.knotsFlatsV(), srf.degreeV()};
            if (std::abs(fixed - hi) <= eps)
                return along_u ? C{srf.polesU(srf.nPolesV() - 1), srf.knotsFlatsU(), srf.degreeU()}
                               : C{srf.polesV(srf.nPolesU() - 1), srf.knotsFlatsV(), srf.degreeV()};
            try
            {
                return along_u ? srf.isoV(fixed) : srf.isoU(fixed);
            }
            catch (const std::exception &)
            {
                return std::nullopt;
            }
        }

        /**
         * The B-spline of a curve, parametrized like it: the curve itself, or the iso line of a
         * B-spline surface that a `CurveOnSurface` follows (its pcurve a segment at constant u or
         * v, linear in the parameter), as the edges of natural faces are. nullptr otherwise.
         */
        template <std::floating_point T>
        auto as_bspline(const std::shared_ptr<Curve<T, 3>> &c) -> std::shared_ptr<Curve<T, 3>>
        {
            if (dynamic_cast<const BSCurve<T, 3> *>(c.get()) || dynamic_cast<const BSCurveRational<T, 3> *>(c.get()))
                return c;
            const auto *cos = dynamic_cast<const CurveOnSurface<T, 3> *>(c.get());
            if (!cos)
                return nullptr;
            const auto *seg = dynamic_cast<const BSCurve<T, 2> *>(cos->p_basisCurve().get());
            if (!seg || seg->degree() != 1 || seg->poles().size() != 2)
                return nullptr;
            const auto p0 = seg->poles()[0], p1 = seg->poles()[1];
            const auto [t0, t1] = seg->bounds();
            auto iso = [&](const auto &srf) -> std::shared_ptr<Curve<T, 3>> {
                const auto [u1, u2, v1, v2] = srf.bounds();
                const T eu = T(1e-12) * (T(1) + u2 - u1), ev = T(1e-12) * (T(1) + v2 - v1);
                const bool along_u = std::abs(p1[1] - p0[1]) <= ev && std::abs(p1[0] - p0[0]) > eu;
                const bool along_v = std::abs(p1[0] - p0[0]) <= eu && std::abs(p1[1] - p0[1]) > ev;
                if (!along_u && !along_v)
                    return nullptr;
                const int k = along_u ? 0 : 1;
                auto curve = row_or_iso(srf, along_u, along_u ? p0[1] : p0[0]);
                if (!curve)
                    return nullptr;
                // the parameter w of the iso is a t + b along the edge: reversed when a < 0 (its
                // parameter becomes k1 + k2 - w), then the knots mapped to t
                T a = (p1[k] - p0[k]) / (t1 - t0), b = p0[k] - a * t0;
                if (a < T(0))
                {
                    const T k1 = curve->knotsFlats().front(), k2 = curve->knotsFlats().back();
                    curve->reverse();
                    a = -a;
                    b = k1 + k2 - b;
                }
                auto knots = curve->knotsFlats();
                for (auto &x : knots)
                    x = (x - b) / a;
                using C = std::remove_cvref_t<decltype(*curve)>;
                return std::make_shared<C>(curve->poles(), knots, curve->degree());
            };
            if (const auto *bs = dynamic_cast<const BSSurface<T, 3> *>(cos->p_basisSurface().get()))
                return iso(*bs);
            if (const auto *bs = dynamic_cast<const BSSurfaceRational<T, 3> *>(cos->p_basisSurface().get()))
                return iso(*bs);
            return nullptr;
        }
    }

    /**
     * @brief Exact pcurve of a B-spline edge (rational or not, or an iso line of a B-spline
     * surface, `detail::as_bspline`) on a plane: the curve trimmed to the range of the edge, its
     * poles mapped into the parameters of the plane, S(u, v) = O + u X + v Y, homogeneous
     * coordinates kept for a rational curve, same knots, so parametrized like the edge. Its
     * deviation is the largest distance of a pole to the plane (the curve lies in the convex hull
     * of its poles).
     *
     * @return nullopt when `srf` is not a plane, the edge is not a B-spline, or a pole is farther
     * than `tol` from the plane
     */
    template <std::floating_point T>
    [[nodiscard]] auto plane_pcurve(const Edge<T> &e, const Surface<T, 3> &srf, T tol) -> std::optional<PCurveFit<T>>
    {
        const auto *pl = dynamic_cast<const Plane<T> *>(&srf);
        if (!pl || !e.curve)
            return std::nullopt;
        const auto &f = pl->frame();
        const auto crv = detail::as_bspline(e.curve);
        if (!crv)
            return std::nullopt;
        T dev{};
        // (trimmed to the edge: the curve may leave the plane beyond it)
        if (const auto *b0 = dynamic_cast<const BSCurve<T, 3> *>(crv.get()))
        {
            auto bs = *b0;
            if (trim_leaves_nothing(bs.knotsFlats(), e.u1, e.u2)) // (an edge without a span: no pcurve from its poles)
                return std::nullopt;
            bs.trim(e.u1, e.u2);
            points_vector<T, 2> poles;
            for (const auto &q : bs.poles())
            {
                const auto d = q - f.o;
                dev = std::max(dev, std::abs(d * f.z));
                poles.push_back({d * f.x, d * f.y});
            }
            if (dev > tol)
                return std::nullopt;
            return PCurveFit<T>{std::make_shared<BSCurve<T, 2>>(poles, bs.knotsFlats(), bs.degree()), dev, true};
        }
        if (const auto *b0 = dynamic_cast<const BSCurveRational<T, 3> *>(crv.get()))
        {
            auto bs = *b0;
            if (trim_leaves_nothing(bs.knotsFlats(), e.u1, e.u2)) // (an edge without a span: no pcurve from its poles)
                return std::nullopt;
            bs.trim(e.u1, e.u2);
            // homogeneous poles (w P, w): (w (P - O) . X, w (P - O) . Y, w)
            std::vector<std::array<T, 3>> poles;
            for (const auto &q : bs.poles())
            {
                const T w = q[3];
                if (!(w > T(0)))
                    return std::nullopt;
                const point<T, 3> wd{q[0] - w * f.o[0], q[1] - w * f.o[1], q[2] - w * f.o[2]};
                dev = std::max(dev, std::abs(wd * f.z) / w);
                poles.push_back({wd * f.x, wd * f.y, w});
            }
            if (dev > tol)
                return std::nullopt;
            return PCurveFit<T>{std::make_shared<BSCurveRational<T, 2>>(poles, bs.knotsFlats(), bs.degree()), dev, true};
        }
        return std::nullopt;
    }

    /**
     * @brief A pcurve moved by `shift` in (u, v) (a whole period across a seam): a copy of the
     * B-spline, rational or not, translated (`gbs::translate`); the pcurve itself for a zero
     * shift; nullptr for another curve moved.
     */
    template <std::floating_point T>
    [[nodiscard]] auto shifted_pcurve(const std::shared_ptr<Curve<T, 2>> &pc, const point<T, 2> &shift) -> std::shared_ptr<Curve<T, 2>>
    {
        if (shift[0] == T(0) && shift[1] == T(0))
            return pc;
        if (const auto *bs = dynamic_cast<const BSCurve<T, 2> *>(pc.get()))
        {
            auto c = std::make_shared<BSCurve<T, 2>>(*bs);
            translate(*c, shift);
            return c;
        }
        if (const auto *bs = dynamic_cast<const BSCurveRational<T, 2> *>(pc.get()))
        {
            auto c = std::make_shared<BSCurveRational<T, 2>>(*bs);
            translate(*c, shift);
            return c;
        }
        return nullptr;
    }

    /**
     * @brief A pcurve given for an edge on `srf` (read from a file), checked: parametrized like the
     * edge (its range covering that of the edge, to 1e-9 of it), inside the parametric rectangle
     * and on the edge within `pcurve_tol`, the gap measured at 129 parameters spread over the edge,
     * then between them (`detail::interpolation_gap`).
     *
     * A B-spline whose poles are within 1e-9 of the sides of the rectangle (relative to them) has
     * them brought onto it (`clamp_poles`), which keeps it inside (the convex hull of its poles):
     * a pcurve a few ulp past a side, as other systems write them, is then used, its gap measured
     * once moved; a pole farther refuses it. Another curve must be inside at the 129 parameters.
     *
     * @return the pcurve (moved) and its deviation, or nullopt if it is not on the edge within
     * `pcurve_tol`
     */
    template <std::floating_point T>
    [[nodiscard]] auto given_pcurve(const Edge<T> &e, const Surface<T, 3> &srf, const std::shared_ptr<Curve<T, 2>> &pc,
                                    const MakeFaceOptions<T> &opts) -> std::optional<PCurveFit<T>>
    {
        if (!pc || !e.curve)
            return std::nullopt;
        const auto [k1, k2] = pc->bounds();
        const T et = T(1e-9) * (e.u2 - e.u1);
        if (k1 > e.u1 + et || k2 < e.u2 - et)
            return std::nullopt;
        const auto box = srf.bounds();
        const auto [bu1, bu2, bv1, bv2] = box;
        // (the margin of the rectangle: 1e-9 of its sides, as `project_pcurve` stops on them)
        const T eu = T(1e-9) * (bu2 - bu1), ev = T(1e-9) * (bv2 - bv1);
        auto c = pc;
        const auto *bs = dynamic_cast<const BSCurve<T, 2> *>(pc.get());
        if (bs)
        {
            auto out = [&](const point<T, 2> &q, T mu, T mv) { return q[0] < bu1 - mu || q[0] > bu2 + mu || q[1] < bv1 - mv || q[1] > bv2 + mv; };
            if (std::ranges::any_of(bs->poles(), [&](const point<T, 2> &q) { return out(q, eu, ev); }))
                return std::nullopt;
            if (std::ranges::any_of(bs->poles(), [&](const point<T, 2> &q) { return out(q, T(0), T(0)); }))
                c = std::make_shared<BSCurve<T, 2>>(clamp_poles(*bs, box));
        }
        bool inside = true;
        auto gap = [&](T s) {
            auto w = c->value(std::clamp(s, k1, k2));
            // (a B-spline whose poles are inside stays inside but for the rounding of its points)
            if (!bs && !(w[0] >= bu1 && w[0] <= bu2 && w[1] >= bv1 && w[1] <= bv2))
            {
                inside = false;
                return std::numeric_limits<T>::infinity();
            }
            w = {std::clamp(w[0], bu1, bu2), std::clamp(w[1], bv1, bv2)};
            return distance(srf.value(w[0], w[1]), e.curve->value(s));
        };
        std::array<T, 129> t;
        T dev{};
        for (std::size_t i = 0; i < t.size(); ++i)
        {
            t[i] = e.u1 + (e.u2 - e.u1) * T(i) / T(t.size() - 1);
            dev = std::max(dev, gap(t[i]));
        }
        if (inside && dev <= opts.pcurve_tol)
            dev = detail::interpolation_gap(std::span<const T>{t}, gap, dev, opts.pcurve_tol);
        if (!inside || !(dev <= opts.pcurve_tol))
            return std::nullopt;
        return PCurveFit<T>{std::move(c), dev, false};
    }

    /**
     * @brief Pcurve of an edge on `srf` by projection (exact for a B-spline on a plane,
     * `plane_pcurve`): the edge is sampled at
     * n parameters t_i, each C(t_i) is projected on the surface (global search
     * for the first sample, Gauss-Newton seeded by the previous one after),
     * the parametric samples are made continuous across the seam and the
     * poles, and a B-spline of degree `pcurve_degree` interpolates (t_i, uv_i):
     * the pcurve is parametrized like the edge. The 3D deviation is measured
     * at the samples and at the middle of each span, then, once within `pcurve_tol`,
     * at its quarters and at the top of the parabola through these three gaps (the
     * interpolation error peaks off the middle in the end spans); the sampling
     * is refined until it is <= `pcurve_tol`, or the gap of the samples brought
     * onto the seam of a closed surface (`detail::make_continuous`) when larger.
     *
     * @param hint parametric point where the previous co-edge of the wire ends,
     *             used only when the whole edge lies on a seam.
     */
    template <std::floating_point T>
    [[nodiscard]] auto project_pcurve(const Edge<T> &e, const Surface<T, 3> &srf, const SurfaceClosure &cl,
                                      const std::optional<point<T, 2>> &hint, const MakeFaceOptions<T> &opts)
        -> std::expected<PCurveFit<T>, PCurveErrc>
    {
        const auto [bu1, bu2, bv1, bv2] = srf.bounds();
        // a B-spline on a plane: exact, whatever its parametrization (a rational one is only C1
        // at its knots, and an interpolated pcurve would need hundreds of samples); within the box
        // of the plane, as every other edge (issue #260: it was accepted beyond it, the others not)
        if (auto exact = plane_pcurve(e, srf, opts.pcurve_tol))
        {
            const T eu = opts.pcurve_tol; // (the parameters of a plane are lengths)
            for (int i = 0; i <= 256; ++i)
            {
                const auto w = exact->pcurve->value(e.u1 + (e.u2 - e.u1) * T(i) / T(256));
                if (w[0] < bu1 - eu || w[0] > bu2 + eu || w[1] < bv1 - eu || w[1] > bv2 + eu)
                    return std::unexpected(PCurveErrc::BeyondBounds);
            }
            return *exact;
        }
        // (a point off the surface whose projection stops on the border of the box, in a direction
        // that does not close: the surface continued would carry it, the box does not)
        auto off = [&](const std::array<T, 3> &r) {
            const T eu = T(1e-9) * (bu2 - bu1), ev = T(1e-9) * (bv2 - bv1);
            const bool on_u = !cl.closed_u && (std::abs(r[0] - bu1) <= eu || std::abs(r[0] - bu2) <= eu);
            const bool on_v = !cl.closed_v && (std::abs(r[1] - bv1) <= ev || std::abs(r[1] - bv2) <= ev);
            return on_u || on_v ? PCurveErrc::BeyondBounds : PCurveErrc::OffSurface;
        };
        const auto &crv = *e.curve;
        std::size_t n = std::max<std::size_t>(opts.n_samples_min, 2);
        for (;;)
        {
            std::vector<T> t(n);
            std::vector<point<T, 2>> uv(n);
            T dev = 0;
            for (std::size_t i = 0; i < n; ++i)
            {
                t[i] = e.u1 + (e.u2 - e.u1) * T(i) / T(n - 1);
                const auto p = crv.value(t[i]);
                auto r = i == 0 ? detail::project_point_global(srf, p, opts.pcurve_tol * T(1e-3))
                                : detail::project_point(srf, p, uv[i - 1]);
                if (i > 0 && r[2] > opts.pcurve_tol) // seed fell on the wrong branch: restart globally
                    r = detail::project_point_global(srf, p, opts.pcurve_tol * T(1e-3));
                if (r[2] > opts.pcurve_tol)
                    return std::unexpected(off(r));
                uv[i] = {r[0], r[1]};
                dev = std::max(dev, r[2]);
            }
            const auto projected = uv;
            if (!detail::make_continuous(srf, cl, uv, hint, std::max(opts.tol, opts.pcurve_tol)))
                return std::unexpected(PCurveErrc::CrossesSeam);
            // the gap of the samples brought onto the seam, at most its accuracy: the pcurve cannot be
            // closer to the edge there, whatever the sampling
            T at_seam{};
            for (std::size_t i = 0; i < n; ++i)
                if ((cl.closed_u && uv[i][0] != projected[i][0]) || (cl.closed_v && uv[i][1] != projected[i][1]))
                    at_seam = std::max(at_seam, distance(srf.value(uv[i][0], uv[i][1]), crv.value(t[i])));

            std::vector<constrType<T, 2, 1>> q(n);
            for (std::size_t i = 0; i < n; ++i)
                q[i] = {uv[i]};
            auto ip = interpolate<T, 2>(q, t, std::min(opts.pcurve_degree, n - 1));
            // keep the pcurve inside the parametric rectangle (an edge on its border is interpolated with
            // rounding errors beyond it)
            auto pc = std::make_shared<BSCurve<T, 2>>(clamp_poles(ip, srf.bounds()));

            auto gap = [&](T s) {
                const auto w = pc->value(s);
                return distance(srf.value(w[0], w[1]), crv.value(s));
            };
            // measured at the samples too, where the pcurve is off the edge once a sample was brought onto the
            // seam, or once clamp_poles moved a pole. Only the former raises the limit (1e-6 of it for the
            // rounding of the interpolation); the latter fades as the sampling is refined
            for (const T s : t)
                dev = std::max(dev, gap(s));
            const T limit = std::max(opts.pcurve_tol, at_seam * (T(1) + T(1e-6)));
            dev = detail::interpolation_gap(std::span<const T>{t}, gap, dev, limit);
            if (dev <= limit)
                return PCurveFit<T>{std::move(pc), dev, false};
            if (n >= opts.n_samples_max)
                return std::unexpected(PCurveErrc::NotConverged);
            n = std::min(2 * n - 1, opts.n_samples_max);
        }
    }

} // namespace gbs::brep
