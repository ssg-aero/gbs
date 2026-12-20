#pragma once

/**
 * @file closure.h
 * @brief Native BREP core, stage 1: geometric queries used by the face
 * builders: closure / degeneracy of a surface's boundary, signed area of a
 * wire in a face's parametric space.
 *
 * Design: docs/sources/design/brep_core.md, sections 3.3 and 6.1;
 * architecture note docs/sources/design/brep_pr04_face_natural.md.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numbers>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

#include <boost/math/quadrature/gauss.hpp>

#include <gbs/curvebreaks.h>
#include <gbs/offsets.h>
#include <gbs-brep/model.h>

namespace gbs::brep
{
    /**
     * @brief How the parametric rectangle of a surface closes on itself.
     *
     * `closed_u`: S(u1, v) == S(u2, v) for every v (seam along u = u1).
     * `degenerate_u1`: the iso u = u1 is a single point (pole, apex); same for
     * the three other sides.
     */
    struct SurfaceClosure
    {
        bool closed_u{false}, closed_v{false};
        bool degenerate_u1{false}, degenerate_u2{false};
        bool degenerate_v1{false}, degenerate_v2{false};

        [[nodiscard]] constexpr bool degenerate() const noexcept
        {
            return degenerate_u1 || degenerate_u2 || degenerate_v1 || degenerate_v2;
        }
    };

    /**
     * @brief Detects closure and degenerate sides numerically, by sampling
     * the four boundary isos at `n_samples` points and comparing within `tol`.
     * Works for any `Surface<T,3>` (NURBS, revolution, offset…) without
     * relying on the surface type; a side detected as degenerate is never
     * reported as a seam.
     */
    template <std::floating_point T>
    [[nodiscard]] auto surface_closure(const Surface<T, 3> &srf, T tol, std::size_t n_samples = 9) -> SurfaceClosure
    {
        n_samples = std::max<std::size_t>(n_samples, 3);
        const auto [u1, u2, v1, v2] = srf.bounds();
        auto param = [n_samples](T a, T b, std::size_t i) { return a + (b - a) * T(i) / T(n_samples - 1); };

        T d_closed_u{}, d_closed_v{}, d_u1{}, d_u2{}, d_v1{}, d_v2{};
        const auto p_u1v1 = srf.value(u1, v1), p_u2v1 = srf.value(u2, v1), p_u1v2 = srf.value(u1, v2);
        for (std::size_t i{}; i < n_samples; ++i)
        {
            const T v = param(v1, v2, i);
            const T u = param(u1, u2, i);
            const auto a = srf.value(u1, v), b = srf.value(u2, v);
            const auto c = srf.value(u, v1), d = srf.value(u, v2);
            d_closed_u = std::max(d_closed_u, distance(a, b));
            d_closed_v = std::max(d_closed_v, distance(c, d));
            d_u1 = std::max(d_u1, distance(a, p_u1v1));
            d_u2 = std::max(d_u2, distance(b, p_u2v1));
            d_v1 = std::max(d_v1, distance(c, p_u1v1));
            d_v2 = std::max(d_v2, distance(d, p_u1v2));
        }
        SurfaceClosure c;
        c.degenerate_u1 = d_u1 <= tol;
        c.degenerate_u2 = d_u2 <= tol;
        c.degenerate_v1 = d_v1 <= tol;
        c.degenerate_v2 = d_v2 <= tol;
        c.closed_u = d_closed_u <= tol && !c.degenerate_u1 && !c.degenerate_u2;
        c.closed_v = d_closed_v <= tol && !c.degenerate_v1 && !c.degenerate_v2;
        return c;
    }

    /**
     * @brief Points of a chain of co-edges in the (u,v) space of their face,
     * `n_per_coedge - 1` per co-edge (the last point of a co-edge is the first
     * of the next), co-edge senses applied. Every co-edge must carry a pcurve.
     */
    template <std::floating_point T>
    [[nodiscard]] auto uv_polygon(const Model<T> &m, std::span<const CoEdge<T>> coedges, std::size_t n_per_coedge = 16)
        -> std::vector<point<T, 2>>
    {
        n_per_coedge = std::max<std::size_t>(n_per_coedge, 2);
        std::vector<point<T, 2>> poly;
        for (const auto &ce : coedges)
        {
            const auto &e = m.edge(ce.edge);
            for (std::size_t i{}; i + 1 < n_per_coedge; ++i)
                poly.push_back(coedge_uv(m, ce, e.u1 + (e.u2 - e.u1) * T(i) / T(n_per_coedge - 1)));
        }
        return poly;
    }

    /// Polygon of a chain of co-edges in (u,v) with the largest chord sag left (`uv_polygon_adaptive`).
    template <std::floating_point T>
    struct UVPolygon
    {
        std::vector<point<T, 2>> points;
        T sag{}; ///< largest distance from the pcurve point at the middle parameter of a segment to its middle
    };

    /**
     * @brief Points of a chain of co-edges in the (u,v) space of their face,
     * as `uv_polygon`, refined where the pcurves bend: each co-edge is cut
     * into `n_segments` segments, each halved, at most `max_depth` times,
     * while its chord sag is larger than `sag`. A polygon inscribed in a
     * curved boundary cuts its convex arcs and overhangs its concave ones by
     * about the sag left.
     */
    template <std::floating_point T>
    [[nodiscard]] auto uv_polygon_adaptive(const Model<T> &m, std::span<const CoEdge<T>> coedges, T sag, std::size_t n_segments = 15,
                                           std::size_t max_depth = 10) -> UVPolygon<T>
    {
        n_segments = std::max<std::size_t>(n_segments, 1);
        struct Piece
        {
            T t0, t1;
            point<T, 2> p0, p1;
            std::size_t depth;
        };
        UVPolygon<T> poly;
        std::vector<Piece> stack;
        for (const auto &ce : coedges)
        {
            const auto &e = m.edge(ce.edge);
            auto at = [&](T t) { return coedge_uv(m, ce, t); };
            for (std::size_t i{}; i < n_segments; ++i)
            {
                const T t0 = e.u1 + (e.u2 - e.u1) * T(i) / T(n_segments), t1 = e.u1 + (e.u2 - e.u1) * T(i + 1) / T(n_segments);
                stack.push_back({t0, t1, at(t0), at(t1), 0});
                while (!stack.empty())
                {
                    const auto s = stack.back();
                    stack.pop_back();
                    const T tm = (s.t0 + s.t1) / 2;
                    const auto pm = at(tm);
                    const T d = distance(pm, point<T, 2>{(s.p0[0] + s.p1[0]) / 2, (s.p0[1] + s.p1[1]) / 2});
                    if (s.depth < max_depth && d > sag)
                    {
                        stack.push_back({tm, s.t1, pm, s.p1, s.depth + 1}); // the first half is taken first
                        stack.push_back({s.t0, tm, s.p0, pm, s.depth + 1});
                        continue;
                    }
                    poly.points.push_back(s.p0);
                    poly.sag = std::max(poly.sag, d);
                }
            }
        }
        return poly;
    }

    /// Distance from `p` to the boundary of the closed polygon `poly`.
    template <std::floating_point T>
    [[nodiscard]] auto distance_to_polygon(const std::vector<point<T, 2>> &poly, const point<T, 2> &p) -> T
    {
        T d = std::numeric_limits<T>::max();
        for (std::size_t i{}, j = poly.size() - 1; i < poly.size(); j = i++)
        {
            const auto &a = poly[j], &b = poly[i];
            const T ex = b[0] - a[0], ey = b[1] - a[1], l2 = ex * ex + ey * ey;
            const T s = l2 > T(0) ? std::clamp(((p[0] - a[0]) * ex + (p[1] - a[1]) * ey) / l2, T(0), T(1)) : T(0);
            d = std::min(d, std::hypot(p[0] - a[0] - s * ex, p[1] - a[1] - s * ey));
        }
        return d;
    }

    /// Signed area of a closed polygon (shoelace formula), positive counter-clockwise.
    template <std::floating_point T>
    [[nodiscard]] auto signed_area(const std::vector<point<T, 2>> &poly) -> T
    {
        T a{};
        for (std::size_t i{}; i < poly.size(); ++i)
        {
            const auto &p = poly[i];
            const auto &q = poly[(i + 1) % poly.size()];
            a += p[0] * q[1] - q[0] * p[1];
        }
        return a / T(2);
    }

    /// Even-odd test: is `p` inside the closed polygon?
    template <std::floating_point T>
    [[nodiscard]] bool inside(const std::vector<point<T, 2>> &poly, const point<T, 2> &p)
    {
        bool in = false;
        for (std::size_t i{}, j = poly.size() - 1; i < poly.size(); j = i++)
        {
            const auto &a = poly[i];
            const auto &b = poly[j];
            if ((a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0])
                in = !in;
        }
        return in;
    }

    /**
     * @brief Region of (u,v) bounded by a closed chain of co-edges, for testing many points: its
     * polygon of 15 segments per co-edge, and where a point comes within twice the sag of it (the
     * inscribed polygon cuts the convex arcs and overhangs the concave ones), a polygon refined to a
     * sag of 1e-7 of its box, made once when first needed. The co-edges must outlive it.
     */
    template <std::floating_point T>
    class UVRegion
    {
        const Model<T> *m_;
        std::span<const CoEdge<T>> coedges_;
        UVPolygon<T> coarse_;
        mutable std::vector<point<T, 2>> fine_;

    public:
        UVRegion(const Model<T> &m, std::span<const CoEdge<T>> coedges)
            : m_{&m}, coedges_{coedges}, coarse_{uv_polygon_adaptive(m, coedges, T(0), 15, 0)}
        {
        }

        /// Even-odd test of p, on the refined polygon near the boundary.
        [[nodiscard]] bool contains(const point<T, 2> &p) const
        {
            if (distance_to_polygon(coarse_.points, p) > 2 * coarse_.sag)
                return inside(coarse_.points, p);
            if (fine_.empty())
            {
                point<T, 2> a = coarse_.points.front(), b = a;
                for (const auto &q : coarse_.points)
                    for (std::size_t k{}; k < 2; ++k)
                        a[k] = std::min(a[k], q[k]), b[k] = std::max(b[k], q[k]);
                fine_ = uv_polygon_adaptive(*m_, coedges_, T(1e-7) * distance(a, b)).points;
            }
            return inside(fine_, p);
        }
    };

    /**
     * @brief Signed area enclosed by a chain of co-edges in the (u,v) space
     * of their face, by the shoelace formula on `n_per_coedge` points per
     * co-edge. Positive for a counter-clockwise (outer) boundary, negative for
     * a clockwise one (hole).
     */
    template <std::floating_point T>
    [[nodiscard]] auto uv_signed_area(const Model<T> &m, std::span<const CoEdge<T>> coedges, std::size_t n_per_coedge = 16) -> T
    {
        return signed_area(uv_polygon(m, coedges, n_per_coedge));
    }

    /// Signed area of a wire whose co-edges all carry a pcurve.
    template <std::floating_point T>
    [[nodiscard]] auto uv_signed_area(const Model<T> &m, WireId wid, std::size_t n_per_coedge = 16) -> T
    {
        return uv_signed_area(m, std::span<const CoEdge<T>>{m.wire(wid).coedges}, n_per_coedge);
    }


    namespace detail
    {
        /// The 10-point Gauss-Legendre rule (Boost's, tabulated: exact up to degree 19).
        template <std::floating_point T>
        using gauss_10 = boost::math::quadrature::gauss<T, 10>;

        /// Calls g(t, w) for each node t of the 10-point Gauss-Legendre rule on [a, b], w its weight (negative if b < a).
        template <std::floating_point T, typename G>
        void gauss_10_nodes(T a, T b, G &&g)
        {
            const T mid = (a + b) / 2, half = (b - a) / 2;
            const auto &x = gauss_10<T>::abscissa();
            const auto &w = gauss_10<T>::weights();
            for (std::size_t i{}; i < x.size(); ++i)
            {
                g(mid - half * x[i], half * w[i]);
                if (x[i] != T(0))
                    g(mid + half * x[i], half * w[i]);
            }
        }

        /// Number of Chebyshev points of the tables of `face_volume_integral`: interpolation of degree 15.
        inline constexpr std::size_t chebyshev_count = 16;

        /// The Chebyshev points of the second kind on [-1, 1], cos(j pi / 15), from 1 down to -1.
        template <std::floating_point T>
        [[nodiscard]] auto chebyshev_points() -> std::array<T, chebyshev_count>
        {
            std::array<T, chebyshev_count> x{};
            for (std::size_t j{}; j < chebyshev_count; ++j)
                x[j] = std::cos(std::numbers::pi_v<T> * T(j) / T(chebyshev_count - 1));
            return x;
        }

        /**
         * The polynomial of degree 15 through the values y[j] at the Chebyshev points x[j], at t (barycentric
         * formula: weights of alternate signs, halved at the ends).
         */
        template <std::floating_point T>
        [[nodiscard]] auto chebyshev_interpolate(const std::array<T, chebyshev_count> &x, const T *y, T t) -> T
        {
            T num{}, den{};
            for (std::size_t j{}; j < chebyshev_count; ++j)
            {
                const T d = t - x[j];
                if (d == T(0))
                    return y[j];
                const T w = (j % 2 == 0 ? T(1) : T(-1)) * (j == 0 || j + 1 == chebyshev_count ? T(0.5) : T(1)) / d;
                num += w * y[j];
                den += w;
            }
            return num / den;
        }

        /// The distinct values of the flat knots k, in increasing order (none without knots).
        template <std::floating_point T>
        [[nodiscard]] auto distinct_knots(const std::optional<std::vector<T>> &k) -> std::vector<T>
        {
            std::vector<T> r;
            if (k)
                for (T x : *k)
                    if (r.empty() || x != r.back())
                        r.push_back(x);
            return r;
        }

        /**
         * The shape of a B-spline of degree deg on the flat knots kn, given by np control points of poles
         * from first, stride apart (components c0 to c1), over [lo, hi] at the scale w:
         * - its kinks, the knots where its first derivative jumps (by more than 1e-9 of its size): those
         *   of multiplicity deg or more (every knot for a degree of 1) where the control points of the
         *   derivative on each side differ;
         * - whether it is smooth at the scale w: over every window of w (from lo - w / 2, by steps of
         *   w / 2), the variation of the control polygon of its second derivative (the second hodograph,
         *   each point at the middle of its support), not taken across a kink, is at most 4 times its
         *   largest norm there: at most about one wave of curvature per window.
         */
        template <std::floating_point T, std::size_t D>
        void row_shape(const std::vector<std::array<T, D>> &poles, std::size_t first, std::size_t stride, std::size_t np, const std::vector<T> &kn,
                       std::size_t deg, std::size_t c0, std::size_t c1, T lo, T hi, T w, bool &smooth, std::vector<T> &kinks)
        {
            if (deg < 1 || np < 2)
                return;
            using V = std::array<T, D>;
            auto norm = [&](const V &a) {
                T s{};
                for (std::size_t c = c0; c < c1; ++c)
                    s += a[c] * a[c];
                return std::sqrt(s);
            };
            const T p = T(deg);
            std::vector<V> q1(np - 1);
            std::vector<std::uint8_t> valid1(np - 1, 1);
            T size{};
            for (std::size_t i{}; i + 1 < np; ++i)
            {
                const T dt = kn[i + deg + 1] - kn[i + 1];
                if (!(dt > T(0)))
                {
                    valid1[i] = 0;
                    continue;
                }
                for (std::size_t c = c0; c < c1; ++c)
                    q1[i][c] = p * (poles[first + (i + 1) * stride][c] - poles[first + i * stride][c]) / dt;
                size = std::max(size, norm(q1[i]));
            }
            if (np < 3)
                return;
            std::vector<V> q2(np - 2);
            std::vector<std::uint8_t> state(np - 2, 0); // 0: a control point; 1: a knot of no width, smooth; 2: a kink
            std::vector<T> at(np - 2);
            for (std::size_t i{}; i + 2 < np; ++i)
            {
                const T dt = kn[i + deg + 1] - kn[i + 2];
                at[i] = (kn[i + 2] + kn[i + deg + 1]) / 2;
                if (dt > T(0) && valid1[i] && valid1[i + 1])
                {
                    for (std::size_t c = c0; c < c1; ++c)
                        q2[i][c] = (p - 1) * (q1[i + 1][c] - q1[i][c]) / dt;
                    continue;
                }
                V d{};
                for (std::size_t c = c0; c < c1; ++c)
                    d[c] = q1[i + 1][c] - q1[i][c];
                state[i] = !valid1[i] || !valid1[i + 1] || norm(d) > T(1e-9) * size ? 2 : 1;
                if (state[i] == 2)
                    kinks.push_back(kn[i + 2]);
            }
            if (!smooth || deg < 2)
                return;
            if (!(w > T(0)))
            {
                smooth = false;
                return;
            }
            for (T a = lo - w / 2; a < hi && smooth; a += w / 2)
            {
                T var{}, big{};
                std::optional<std::size_t> prev;
                for (std::size_t i{}; i < q2.size(); ++i)
                {
                    if (state[i] == 2)
                        prev.reset(); // a kink: no variation across it
                    if (state[i] != 0 || at[i] < a || at[i] > a + w)
                        continue;
                    big = std::max(big, norm(q2[i]));
                    if (prev)
                    {
                        V d{};
                        for (std::size_t c = c0; c < c1; ++c)
                            d[c] = q2[i][c] - q2[*prev][c];
                        var += norm(d);
                    }
                    prev = i;
                }
                smooth = var <= T(4) * big;
            }
        }

        /// The distinct values of x, sorted.
        template <std::floating_point T>
        void sort_unique(std::vector<T> &x)
        {
            std::ranges::sort(x);
            const auto [first, last] = std::ranges::unique(x);
            x.erase(first, last);
        }

        /// `row_shape` of every row of poles of a B-spline surface in u and every column in v, at the scales of
        /// a panel of [lo, hi] cut in k each way, the Cartesian part and the weights (rational) apart: its kinks
        /// in u and in v, or nullopt when it is not smooth at that scale.
        template <std::floating_point T, std::size_t D>
        [[nodiscard]] auto net_shape(const std::vector<std::array<T, D>> &poles, const std::vector<T> &ku, const std::vector<T> &kv, std::size_t pu,
                                     std::size_t pv, const point<T, 2> &lo, const point<T, 2> &hi, std::size_t k)
            -> std::optional<std::array<std::vector<T>, 2>>
        {
            const std::size_t nu = ku.size() - pu - 1, nv = kv.size() - pv - 1;
            std::array<std::vector<T>, 2> kinks;
            bool smooth = true;
            for (const auto [c0, c1] : {std::pair<std::size_t, std::size_t>{0, 3}, {3, D}})
            {
                if (c0 >= c1)
                    continue;
                for (std::size_t j{}; j < nv; ++j)
                    row_shape(poles, j * nu, 1, nu, ku, pu, c0, c1, lo[0], hi[0], (hi[0] - lo[0]) / T(k), smooth, kinks[0]);
                for (std::size_t i{}; i < nu; ++i)
                    row_shape(poles, i, nu, nv, kv, pv, c0, c1, lo[1], hi[1], (hi[1] - lo[1]) / T(k), smooth, kinks[1]);
                if (!smooth)
                    return std::nullopt;
            }
            sort_unique(kinks[0]);
            sort_unique(kinks[1]);
            return kinks;
        }

        /**
         * Whether the knots of a surface may be left out on the box [lo, hi] of (u,v) cut in k panels each
         * way (`VolumeAccuracy::Bounded`), and then its kinks in u and in v, kept whatever: a surface
         * without knots (no kinks), or a B-spline smooth at the scale of a panel between its kinks
         * (`row_shape`); nullopt for any other, the basis of an offset included (its normal adds a
         * derivative).
         */
        template <std::floating_point T>
        [[nodiscard]] auto surface_shape(const Surface<T, 3> &s, const point<T, 2> &lo, const point<T, 2> &hi, std::size_t k)
            -> std::optional<std::array<std::vector<T>, 2>>
        {
            if (const auto *b = dynamic_cast<const BSSurface<T, 3> *>(&s))
                return net_shape(b->poles(), b->knotsFlatsU(), b->knotsFlatsV(), b->degreeU(), b->degreeV(), lo, hi, k);
            if (const auto *b = dynamic_cast<const BSSurfaceRational<T, 3> *>(&s))
                return net_shape(b->poles(), b->knotsFlatsU(), b->knotsFlatsV(), b->degreeU(), b->degreeV(), lo, hi, k);
            const auto flat = surface_flat_knots(s);
            if (flat[0] || flat[1])
                return std::nullopt;
            return std::array<std::vector<T>, 2>{};
        }

        /// The ends of the pieces of a pcurve over [a, b] cut in k (`VolumeAccuracy::Bounded`): a, its kinks
        /// between, b; nullopt when its spans are to be kept (not smooth at that scale, or not a B-spline).
        template <std::floating_point T>
        [[nodiscard]] auto merged_spans(const Curve<T, 2> &c, T a, T b, std::size_t k) -> std::optional<std::vector<T>>
        {
            const T lo = std::min(a, b), hi = std::max(a, b), w = (hi - lo) / T(k);
            bool smooth = true;
            std::vector<T> kinks;
            if (const auto *bc = dynamic_cast<const BSCurve<T, 2> *>(&c))
                row_shape(bc->poles(), 0, 1, bc->poles().size(), bc->knotsFlats(), bc->degree(), 0, 2, lo, hi, w, smooth, kinks);
            else if (const auto *bc = dynamic_cast<const BSCurveRational<T, 2> *>(&c))
            {
                row_shape(bc->poles(), 0, 1, bc->poles().size(), bc->knotsFlats(), bc->degree(), 0, 2, lo, hi, w, smooth, kinks);
                row_shape(bc->poles(), 0, 1, bc->poles().size(), bc->knotsFlats(), bc->degree(), 2, 3, lo, hi, w, smooth, kinks);
            }
            else
                return std::nullopt;
            if (!smooth)
                return std::nullopt;
            std::vector<T> r{a};
            for (T x : kinks)
                if (lo < x && x < hi)
                    r.push_back(x);
            r.push_back(b);
            sort_unique(r);
            if (b < a)
                std::ranges::reverse(r);
            return r;
        }

        /// x brought onto [a, b] when it lies beyond them by at most 1e-5 of b - a; as it is otherwise.
        template <std::floating_point T>
        [[nodiscard]] auto onto_bounds(T x, T a, T b) -> T
        {
            const T band = std::isfinite(b - a) ? T(1e-5) * (b - a) : T(0);
            if (x < a && !(x < a - band))
                return a;
            if (x > b && !(x > b + band))
                return b;
            return x;
        }

        /**
         * The point of the surface at (u, v), a parameter beyond its bounds by at most 1e-5 of their range
         * taken on them (a pcurve within its tolerance off a boundary, where a B-spline refuses it).
         */
        template <std::floating_point T>
        [[nodiscard]] auto value_onto_bounds(const Surface<T, 3> &srf, const point<T, 2> &uv) -> point<T, 3>
        {
            const auto [u1, u2, v1, v2] = srf.bounds();
            return srf.value(onto_bounds(uv[0], u1, u2), onto_bounds(uv[1], v1, v2));
        }

        /**
         * Whether the boundary of the face f runs beyond the bounds of its surface: a pcurve farther
         * out of them than 1e-5 of their range (the band `value_onto_bounds` brings onto them). A
         * B-spline pcurve whose poles are all inside is inside (its control polygon holds it); the
         * others are sampled at 33 points per co-edge (within the range of the pcurve) and, a B-spline,
         * at its knots and 4 points in each span: a bump narrower than that between two samples of
         * another curve, or inside a span, can be missed. Dead ids and co-edges without pcurve skipped;
         * `srf` in place of the surface of the face (to try another box). The
         * region of such a face beyond the bounds is out of reach of what works in the box of a
         * face (`face_uv_box`, `in_face`): a section misses the curves there, a boolean ignores
         * them. A plane, cylinder or cone whose box does not cover the boundary: a model written
         * before `make_face` grew it (issue #260), or a face added to the model as it is.
         */
        template <std::floating_point T>
        [[nodiscard]] bool beyond_bounds(const Model<T> &m, FaceId f, const Surface<T, 3> &srf)
        {
            if (!m.alive(f))
                return false;
            const auto &face = m.face(f);
            const auto sb = srf.bounds();
            const T bu = T(1e-5) * (sb[1] - sb[0]), bv = T(1e-5) * (sb[3] - sb[2]);
            for (auto w : face.wires)
            {
                if (!m.alive(w))
                    continue;
                for (const auto &ce : m.wire(w).coedges)
                {
                    if (!ce.pcurve || !m.alive(ce.edge))
                        continue;
                    const auto &e = m.edge(ce.edge);
                    const auto [p1, p2] = ce.pcurve->bounds(); // (a range that does not cover the edge: check says)
                    auto out = [&](const point<T, 2> &uv) { return uv[0] < sb[0] - bu || uv[0] > sb[1] + bu || uv[1] < sb[2] - bv || uv[1] > sb[3] + bv; };
                    auto out_at = [&](T t) { return out(ce.pcurve->value(std::clamp(t, p1, p2))); };
                    // a B-spline within its control polygon: inside when its poles are (certain)
                    const auto *bs = dynamic_cast<const BSCurve<T, 2> *>(ce.pcurve.get());
                    if (bs && std::ranges::none_of(bs->poles(), out))
                        continue;
                    for (int i = 0; i <= 32; ++i)
                        if (out_at(e.u1 + (e.u2 - e.u1) * T(i) / T(32)))
                            return true;
                    // a B-spline (a pole out, or rational): also at its knots and at 4 points in each span on the
                    // edge, so that a bump narrower than 1/32 of the edge is seen
                    std::optional<std::vector<T>> flat;
                    if (bs)
                        flat = bs->knotsFlats();
                    else if (const auto *r = dynamic_cast<const BSCurveRational<T, 2> *>(ce.pcurve.get()))
                        flat = r->knotsFlats();
                    const auto k = distinct_knots(flat);
                    const T lo = std::min(e.u1, e.u2), hi = std::max(e.u1, e.u2);
                    for (std::size_t i = 0; i + 1 < k.size(); ++i)
                    {
                        const T a = std::max(k[i], lo), b = std::min(k[i + 1], hi);
                        if (!(a <= b))
                            continue;
                        for (int j = 0; j <= 5; ++j)
                            if (out_at(a + (b - a) * T(j) / T(5)))
                                return true;
                    }
                }
            }
            return false;
        }

        /// `beyond_bounds` for the surface of the face f itself (false without one).
        template <std::floating_point T>
        [[nodiscard]] bool beyond_bounds(const Model<T> &m, FaceId f)
        {
            return m.alive(f) && m.face(f).surface && beyond_bounds(m, f, *m.face(f).surface);
        }

        /**
         * The parameter in [t0, t1] where the coordinate d of the curve c equals x, by bisection; x lies strictly
         * between its values at t0 and t1, increasing from t0 to t1 if `up`.
         */
        template <std::floating_point T>
        [[nodiscard]] auto crossing(const Curve<T, 2> &c, std::size_t d, T t0, T t1, bool up, T x) -> T
        {
            for (int i{}; i < 64 && t1 - t0 > std::numeric_limits<T>::epsilon() * (std::abs(t0) + std::abs(t1)); ++i)
            {
                const T t = (t0 + t1) / 2;
                ((c.value(t)[d] < x) == up ? t0 : t1) = t;
            }
            return (t0 + t1) / 2;
        }
    } // namespace detail

    /**
     * How `face_volume_integral` and `signed_volume` spend their work:
     * - `Exact`: the quadratures are cut at every knot of the surface (and where a pcurve
     *   crosses one), exact on polynomial B-spline faces of degree up to 3, a cost that grows
     *   with the product of the knot spans whatever n;
     * - `Bounded`: n bounds the work on smooth faces. The knots are breaks only where they are no
     *   more than k = max(2, n / 16) in a range (along u, along v, along a co-edge: the knots of its
     *   pcurve, and those of the surface it crosses in each span); else the k regular breaks alone,
     *   and the kinks (`detail::row_shape`). Where no knot is left out the result is the exact one;
     *   on a face with many knots the rule then spans several of them, and its error falls as a
     *   power of 1 / n set by the continuity of the surface at its knots. The knots are left out only
     *   where the face is smooth at the scale of a panel: a surface (a pcurve) whose second
     *   derivative waves more than about once a panel, a relief finer than a panel the rule would
     *   miss, keeps its knots (the exact integral there, at its cost), as does the basis of an offset.
     */
    enum class VolumeAccuracy : std::uint8_t
    {
        Exact,
        Bounded,
    };

    namespace detail
    {
        /// `face_volume_integral`; `coarse`, if given, set when a knot was left out (`Bounded`); the
        /// integrand (S - origin) · (Su × Sv) (the same sum over a closed shell, less cancellation).
        template <std::floating_point T>
        [[nodiscard]] auto face_volume_integral(const Model<T> &m, FaceId fid, std::size_t n, VolumeAccuracy accuracy, bool *coarse,
                                                const point<T, 3> &origin = point<T, 3>{}) -> T;
    }

    /**
     * @brief Volume integral of a face, (1/3) ∬ S · (Su × Sv) du dv over the
     * region of (u,v) bounded by its wires (outer minus holes), turned by
     * Green's theorem into the integral over its wires of F(u, v) dv, where
     * F(u, v) = (1/3) ∫ from u0 to u of S · (Su × Sv)(s, v) ds. Each wire
     * counts with the sense expected of it, the outer one counter-clockwise in
     * (u,v) and the holes clockwise, whatever its own (the region is the same).
     *
     * Quadratures, by 10-point Gauss-Legendre rules (exact up to degree 19),
     * k = max(2, n / 16):
     * - along each co-edge, on the smooth spans of its pcurve, cut where it
     *   crosses a knot of the surface (of a B-spline, or of the basis of an
     *   offset: `surface_flat_knots`), each piece into up to k by its (u,v)
     *   length;
     * - along u, from u0 the smallest u of the nodes of these rules, on k
     *   panels cut at the knots in u. The integrals from u0 to each panel are
     *   tabulated at 16 Chebyshev points of each of k intervals of v (cut at
     *   the knots in v) where a node falls, and interpolated (degree 15): a
     *   node costs one rule along u, not one per panel.
     *
     * Exact, up to rounding, on a planar face with straight pcurves and on a
     * polynomial B-spline face of degree up to 3 with straight pcurves,
     * whatever their holes; on a curved one, the error falls as a high power
     * of 1 / n. `VolumeAccuracy::Bounded`: the knots are breaks only where
     * they are no more than k in a range, n then bounds the work (see
     * `VolumeAccuracy`). A parameter beyond the bounds of the surface by at most 1e-5
     * of their range (a pcurve within its tolerance off a boundary) is taken
     * on them, where a B-spline refuses it. Every co-edge of the face must
     * carry a pcurve. Contribution of the face to the volume of a closed shell
     * when its normal Su × Sv points outwards.
     */
    template <std::floating_point T>
    [[nodiscard]] auto face_volume_integral(const Model<T> &m, FaceId fid, std::size_t n = 64, VolumeAccuracy accuracy = VolumeAccuracy::Exact) -> T
    {
        return detail::face_volume_integral(m, fid, n, accuracy, nullptr);
    }

    template <std::floating_point T>
    [[nodiscard]] auto detail::face_volume_integral(const Model<T> &m, FaceId fid, std::size_t n, VolumeAccuracy accuracy, bool *coarse,
                                                    const point<T, 3> &origin) -> T
    {
        const bool bounded = accuracy == VolumeAccuracy::Bounded;
        const auto &f = m.face(fid);
        if (!f.surface || f.wires.empty())
            return T(0);
        const auto &srf = *f.surface;
        const std::size_t k = std::max<std::size_t>(n / 16, 2);
        // the polygon of each wire (16 points per co-edge): its sense, and the size of the outer one in (u,v)
        std::vector<T> areas;
        point<T, 2> lo{}, hi{};
        for (std::size_t w{}; w < f.wires.size(); ++w)
        {
            const auto poly = uv_polygon(m, std::span<const CoEdge<T>>{m.wire(f.wires[w]).coedges}, 16);
            areas.push_back(signed_area(poly));
            if (w == 0)
            {
                lo = hi = poly.front();
                for (const auto &p : poly)
                    for (std::size_t c{}; c < 2; ++c)
                        lo[c] = std::min(lo[c], p[c]), hi[c] = std::max(hi[c], p[c]);
            }
        }
        const T size = std::max(hi[0] - lo[0], hi[1] - lo[1]);
        if (!(size > T(0)))
            return T(0);
        const auto flat = surface_flat_knots(srf);
        const std::array<std::vector<T>, 2> knots{detail::distinct_knots(flat[0]), detail::distinct_knots(flat[1])};
        // Bounded: the knots of the surface are left out only where its relief is smooth at the scale of a panel
        const auto shape = bounded ? detail::surface_shape(srf, lo, hi, k) : std::nullopt;
        const bool drop = shape.has_value();
        const auto kinks = shape.value_or(std::array<std::vector<T>, 2>{}); // breaks kept whatever

        // the nodes along the wires: (u, v) and the weight of F there (that of the rule times dv/dt, signed by
        // the senses of the co-edge and of its wire); an iso v (dv = 0, a degenerate edge at a pole) gives none
        struct Node
        {
            T u, v, w;
        };
        std::vector<Node> nodes;
        for (std::size_t w{}; w < f.wires.size(); ++w)
        {
            const T wire_sign = (w == 0 ? areas[w] < T(0) : areas[w] > T(0)) ? T(-1) : T(1);
            for (const auto &ce : m.wire(f.wires[w]).coedges)
            {
                const auto &e = m.edge(ce.edge);
                const auto &pc = *ce.pcurve; // checked by uv_polygon
                const T sign = ce.orient == Orientation::Forward ? wire_sign : -wire_sign; // a Reversed co-edge runs backwards
                auto spans = smooth_spans(pc, e.u1, e.u2);
                if (bounded && spans.size() > k + 1) // more spans than k (Bounded), smooth: the co-edge as one but for its kinks, cut by its length
                    if (auto merged = detail::merged_spans(pc, spans.front(), spans.back(), k); merged && merged->size() < spans.size())
                    {
                        spans = std::move(*merged);
                        if (coarse)
                            *coarse = true;
                    }
                for (const auto [a, b] : std::views::zip(spans, spans | std::views::drop(1)))
                {
                    // a chord polygon of 8 sides: the (u,v) length of the span, and where it crosses the knots
                    std::array<T, 9> t{};
                    std::array<point<T, 2>, 9> p{};
                    T len{};
                    for (std::size_t j{}; j < 9; ++j)
                    {
                        t[j] = a + (b - a) * T(j) / T(8);
                        p[j] = pc.value(t[j]);
                        if (j > 0)
                            len += distance(p[j - 1], p[j]);
                    }
                    // more knots crossed than k (Bounded): the regular pieces alone
                    std::size_t crossed{};
                    if (drop)
                        for (std::size_t d{}; d < 2; ++d)
                            for (std::size_t j{}; j < 8; ++j)
                            {
                                const T x0 = p[j][d], x1 = p[j + 1][d];
                                crossed += static_cast<std::size_t>(std::ranges::lower_bound(knots[d], std::max(x0, x1)) - std::ranges::upper_bound(knots[d], std::min(x0, x1)));
                            }
                    const bool by_knots = !drop || crossed <= k;
                    if (!by_knots && coarse)
                        *coarse = true;
                    std::vector<T> cuts{a, b};
                    for (std::size_t d{}; d < 2; ++d)
                        for (std::size_t j{}; j < 8; ++j)
                        {
                            const auto &at = by_knots ? knots[d] : kinks[d]; // left out: the kinks alone
                            const T x0 = p[j][d], x1 = p[j + 1][d];
                            const auto first = std::ranges::upper_bound(at, std::min(x0, x1));
                            const auto last = std::ranges::lower_bound(at, std::max(x0, x1));
                            for (auto it = first; it < last; ++it)
                                cuts.push_back(detail::crossing(pc, d, t[j], t[j + 1], x0 < x1, *it));
                        }
                    std::ranges::sort(cuts);
                    for (const auto [c0, c1] : std::views::zip(cuts, cuts | std::views::drop(1)))
                    {
                        if (!(c1 > c0))
                            continue;
                        // pieces in proportion to the (u,v) length, 1 to k
                        const T q = T(k) * len * (c1 - c0) / ((b - a) * size);
                        const std::size_t pieces = q >= T(k) ? k : q > T(1) ? static_cast<std::size_t>(std::ceil(q)) : 1;
                        for (std::size_t j{}; j < pieces; ++j)
                            detail::gauss_10_nodes(c0 + (c1 - c0) * T(j) / T(pieces), c0 + (c1 - c0) * T(j + 1) / T(pieces), [&](T s, T ws) {
                                const T dv = pc.value(s, 1)[1];
                                if (dv == T(0))
                                    return;
                                const auto uv = pc.value(s);
                                nodes.push_back({uv[0], uv[1], sign * ws * dv});
                            });
                    }
                }
            }
        }
        if (nodes.empty())
            return T(0);

        // the box of the nodes: the panels along u from u0, its smallest u, and the intervals of v of the tables,
        // each a regular grid of k and the knots
        T ulo = nodes.front().u, uhi = ulo, vlo = nodes.front().v, vhi = vlo;
        for (const auto &q : nodes)
            ulo = std::min(ulo, q.u), uhi = std::max(uhi, q.u), vlo = std::min(vlo, q.v), vhi = std::max(vhi, q.v);
        auto grid = [k, drop, coarse](T a, T b, const std::vector<T> &kn, const std::vector<T> &kink) {
            std::vector<T> r;
            for (std::size_t i{}; i <= k; ++i)
                r.push_back(a + (b - a) * T(i) / T(k));
            const auto inside = std::ranges::count_if(kn, [&](T x) { return a < x && x < b; });
            if (drop && static_cast<std::size_t>(inside) > k) // more knots than k: the regular breaks alone
            {
                if (coarse)
                    *coarse = true;
                for (T x : kink)
                    if (a < x && x < b)
                        r.push_back(x);
            }
            else
                for (T x : kn)
                    if (a < x && x < b)
                        r.push_back(x);
            std::ranges::sort(r);
            const auto [first, last] = std::ranges::unique(r);
            r.erase(first, last);
            if (r.size() == 1)
                r.push_back(r.front()); // a single value: one interval of no width
            return r;
        };
        const auto ub = grid(ulo, uhi, knots[0], kinks[0]), vb = grid(vlo, vhi, knots[1], kinks[1]);
        const auto [bu1, bu2, bv1, bv2] = srf.bounds();
        auto integrand = [&](T u, T v) {
            u = detail::onto_bounds(u, bu1, bu2), v = detail::onto_bounds(v, bv1, bv2);
            return (srf.value(u, v) - origin) * (srf.value(u, v, 1, 0) ^ srf.value(u, v, 0, 1));
        };
        auto along_u = [&](T v, T a, T b) {
            T s{};
            detail::gauss_10_nodes(a, b, [&](T x, T w) { s += w * integrand(x, v); });
            return s;
        };
        // in the interval iv of v, at its Chebyshev points, the integral along u from u0 to each break (made
        // when a node first needs it)
        const auto xc = detail::chebyshev_points<T>();
        constexpr std::size_t nc = detail::chebyshev_count;
        std::vector<std::vector<T>> tables(vb.size() - 1);
        auto table = [&](std::size_t iv) -> const std::vector<T> & {
            auto &tab = tables[iv];
            if (tab.empty())
            {
                tab.assign(ub.size() * nc, T(0));
                for (std::size_t c{}; c < nc; ++c)
                {
                    const T v = (vb[iv] + vb[iv + 1]) / 2 + (vb[iv + 1] - vb[iv]) / 2 * xc[c];
                    T s{};
                    for (std::size_t i = 1; i < ub.size(); ++i)
                        tab[i * nc + c] = s += along_u(v, ub[i - 1], ub[i]);
                }
            }
            return tab;
        };
        // F(u, v) but for the factor 1/3: the table up to the last break at or before u, then the rest of the panel
        auto F = [&](T u, T v) {
            const auto j = static_cast<std::size_t>(std::max<std::ptrdiff_t>(std::ranges::upper_bound(ub, u) - ub.begin() - 1, 0));
            const auto iv = static_cast<std::size_t>(std::clamp<std::ptrdiff_t>(std::ranges::upper_bound(vb, v) - vb.begin() - 1, 0, std::ssize(vb) - 2));
            const T va = vb[iv], vz = vb[iv + 1];
            const T full = j == 0 ? T(0) : detail::chebyshev_interpolate(xc, table(iv).data() + j * nc, vz > va ? (2 * v - va - vz) / (vz - va) : T(0));
            return full + (ub[j] == u ? T(0) : along_u(v, ub[j], u));
        };
        T sum{};
        for (const auto &q : nodes)
            sum += q.w * F(q.u, q.v);
        return sum / T(3);
    }

    /**
     * @brief Signed volume enclosed by a closed shell (divergence theorem):
     * positive when the effective normals (face-use sense applied) point
     * outwards. The sum of `face_volume_integral` over its faces: exact to
     * the rounding on planar faces and polynomial B-spline faces of degree up
     * to 3 with straight pcurves, holes included; on curved and trimmed faces
     * the error falls as a high power of 1 / n.
     *
     * The faces are integrated about x0, the point of the box of the vertices
     * of the shell nearest to the origin (the origin itself when the box holds
     * it), (S - x0) · (Su × Sv): the same volume for a shell closed exactly (up
     * to the rounding), with less cancellation between faces far from the
     * origin. On a shell whose faces meet only within the tolerance of their
     * edges, the result depends on the point it is integrated about, by the
     * gaps times its distance to them: about x0, at most the size of the
     * shell, where about the origin (as `face_volume_integral`) it was the
     * distance of the shell to the origin.
     *
     * `VolumeAccuracy::Bounded`: n bounds the work (`VolumeAccuracy`).
     */
    namespace detail
    {
        /**
         * The point about which `signed_volume` integrates a shell: the point of the box of its vertices
         * nearest to the origin; the origin itself when the box holds it, or when the shell has no live
         * vertex.
         */
        template <std::floating_point T>
        [[nodiscard]] auto shell_origin(const Model<T> &m, ShellId sid) -> point<T, 3>
        {
            point<T, 3> lo{}, hi{};
            bool any = false;
            for (const auto &fu : m.shell(sid).faces)
            {
                if (!m.alive(fu.face))
                    continue;
                for (auto w : m.face(fu.face).wires)
                {
                    if (!m.alive(w))
                        continue;
                    for (const auto &ce : m.wire(w).coedges)
                    {
                        if (!m.alive(ce.edge))
                            continue;
                        for (auto v : {m.edge(ce.edge).v1, m.edge(ce.edge).v2})
                        {
                            if (!m.alive(v))
                                continue;
                            const auto &p = m.vertex(v).pnt;
                            for (std::size_t d{}; d < 3; ++d)
                            {
                                lo[d] = any ? std::min(lo[d], p[d]) : p[d];
                                hi[d] = any ? std::max(hi[d], p[d]) : p[d];
                            }
                            any = true;
                        }
                    }
                }
            }
            point<T, 3> x0{};
            if (any)
                for (std::size_t d{}; d < 3; ++d)
                    x0[d] = std::clamp(T(0), lo[d], hi[d]);
            return x0;
        }
    } // namespace detail

    template <std::floating_point T>
    [[nodiscard]] auto signed_volume(const Model<T> &m, ShellId sid, std::size_t n = 64, VolumeAccuracy accuracy = VolumeAccuracy::Exact) -> T
    {
        const auto origin = detail::shell_origin(m, sid);
        T v{};
        for (const auto &fu : m.shell(sid).faces)
            v += (fu.orient == Orientation::Forward ? T(1) : T(-1)) * detail::face_volume_integral(m, fu.face, n, accuracy, nullptr, origin);
        return v;
    }

    namespace detail
    {
        /**
         * The sign of the volume of a closed shell (+1, -1; 0 when it is zero or not finite), as the
         * sign of `signed_volume(m, sid, n)`, for less work on faces with many knots. The shell is
         * integrated `Bounded` at n about the point `signed_volume` takes (`shell_origin`); where no knot
         * was left out, that is the exact integral. Else it is integrated `Bounded` again on k - 1 panels
         * (3 for k of 2) instead of k = max(2, n / 16) (no break in common inside a range, an error of the
         * rule on the finer relief of a face then not the same), and the sign is taken when both agree and the
         * differences of the faces, in absolute value, add up to less than an eighth of the smaller
         * total; otherwise from the exact integral at n, as `signed_volume`. Only the faces whose knots
         * were left out are integrated again, the others being exact. Two estimates may still be wrong the same way:
         * `Bounded` leaves out the knots only of faces and pcurves smooth at the scale of a panel
         * (`VolumeAccuracy`). `pause`, if given, is called before each face.
         */
        template <std::floating_point T>
        [[nodiscard]] int volume_sign(const Model<T> &m, ShellId sid, std::size_t n, const std::function<void()> &pause = {})
        {
            const auto origin = shell_origin(m, sid);
            const auto &uses = m.shell(sid).faces;
            auto face = [&](std::size_t i, std::size_t q, VolumeAccuracy acc, bool *coarse) {
                if (pause)
                    pause();
                return (uses[i].orient == Orientation::Forward ? T(1) : T(-1)) * face_volume_integral(m, uses[i].face, q, acc, coarse, origin);
            };
            auto sign = [](T v) { return std::isfinite(v) && v != T(0) ? (v > T(0) ? 1 : -1) : 0; };
            // the faces whose knots were left out, the others exact already
            std::vector<T> fa(uses.size());
            std::vector<std::uint8_t> coarse(uses.size(), 0);
            T a{};
            for (std::size_t i{}; i < uses.size(); ++i)
            {
                bool c = false;
                a += fa[i] = face(i, n, VolumeAccuracy::Bounded, &c);
                coarse[i] = c;
            }
            if (std::ranges::none_of(coarse, [](std::uint8_t c) { return c != 0; }))
                return sign(a);
            // k - 1 panels (3 for k of 2): no break in common with the k of the first inside a range, less work
            const std::size_t k = std::max<std::size_t>(n / 16, 2), k2 = k > 2 ? k - 1 : 3;
            T b{}, spread{};
            for (std::size_t i{}; i < uses.size(); ++i)
            {
                const T f = coarse[i] ? face(i, 16 * k2, VolumeAccuracy::Bounded, nullptr) : fa[i];
                b += f;
                spread += std::abs(f - fa[i]);
            }
            if (sign(a) != 0 && sign(a) == sign(b) && spread < std::min(std::abs(a), std::abs(b)) / T(8))
                return sign(a);
            T exact{};
            for (std::size_t i{}; i < uses.size(); ++i)
                exact += coarse[i] ? face(i, n, VolumeAccuracy::Exact, nullptr) : fa[i];
            return sign(exact);
        }
    } // namespace detail

} // namespace gbs::brep
