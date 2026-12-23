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
#include <type_traits>
#include <utility>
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

        /// The distinct values of x, sorted.
        template <std::floating_point T>
        void sort_unique(std::vector<T> &x)
        {
            std::ranges::sort(x);
            const auto [first, last] = std::ranges::unique(x);
            x.erase(first, last);
        }

        /// Number of points of the polynomial (degree 9) a panel is compared with by `RowRelief`: that of the
        /// Gauss rule of a panel.
        inline constexpr std::size_t relief_count = 10;

        /// The largest slope missed by a panel (`RowRelief`), relative to the first derivative there, with which the
        /// knots may be left out (`VolumeAccuracy::Bounded`): a normal off by about 1 degree.
        template <std::floating_point T>
        inline constexpr T missed_slope_max = T(2e-2);

        /// What a face may do without its knots: its kinks in u and in v (kept whatever), the slope missed.
        template <std::floating_point T>
        struct SurfaceRelief
        {
            std::array<std::vector<T>, 2> kinks;
            T missed{};
        };

        /// The same for a pcurve: the ends of its pieces, its kinks between them.
        template <std::floating_point T>
        struct PCurveRelief
        {
            std::vector<T> spans;
            T missed{};
        };

        /**
         * What a quadrature on k regular panels of [lo, hi] misses of B-splines of degree deg on the flat knots kn (the
         * rows of the poles of a surface, or one curve): on each panel, cut at the kinks too, the first derivative is
         * compared with the polynomial of degree 9 through its values at the 10 Chebyshev points of the panel, at the
         * knots and at 3 points between two of them. It depends on the functions, not on the knots they are written on:
         * inserting knots only adds points of comparison. A rational row (`add_rational`) is measured on its geometry.
         */
        template <std::floating_point T>
        class RowRelief
        {
            struct Sample // the basis functions first to first + deg and their derivatives, at a point
            {
                std::size_t first, count;
                std::size_t at; // the values in d_, the derivatives after them (deg + 1 further)
                std::size_t der;
            };
            struct Panel
            {
                std::array<Sample, relief_count> node;
                std::vector<Sample> test;
                std::vector<std::array<T, relief_count>> weight; // of the values at the nodes, for each test
                T missed{}, size{};
            };
            std::vector<T> d_;
            std::vector<Panel> panels_;

            auto sample(const std::vector<T> &kn, std::size_t deg, T x) -> Sample
            {
                const auto [span, first, last] = basis_band_extent(kn.size() - deg - 1, deg, x, kn);
                const Sample s{first, last + 1, d_.size(), d_.size() + deg + 1};
                d_.resize(d_.size() + 2 * (deg + 1));
                ders_basis_funs(span, deg, std::size_t{1}, x, kn, d_.data() + s.at);
                return s;
            }

        public:
            /// `kinks`: the knots of [lo, hi] where the first derivative of a row jumps (sorted).
            RowRelief(const std::vector<T> &kn, std::size_t deg, T lo, T hi, std::size_t k, const std::vector<T> &kinks)
            {
                std::vector<T> ends;
                for (std::size_t i{}; i <= k; ++i)
                    ends.push_back(lo + (hi - lo) * T(i) / T(k));
                std::ranges::copy_if(kinks, std::back_inserter(ends), [&](T x) { return lo < x && x < hi; });
                sort_unique(ends);
                std::array<T, relief_count> x{}, w{}; // the Chebyshev points of the first kind, their barycentric weights
                for (std::size_t j{}; j < relief_count; ++j)
                {
                    const T a = std::numbers::pi_v<T> * T(2 * j + 1) / T(2 * relief_count);
                    x[j] = std::cos(a);
                    w[j] = j % 2 ? -std::sin(a) : std::sin(a);
                }
                for (const auto [a, b] : std::views::zip(ends, ends | std::views::drop(1)))
                {
                    std::vector<T> at{a}; // the knots inside the panel
                    for (auto it = std::ranges::upper_bound(kn, a); it != kn.end() && *it < b; ++it)
                        if (*it != at.back())
                            at.push_back(*it);
                    if (at.size() == 1)
                        continue; // a polynomial: nothing left out
                    at.push_back(b);
                    Panel &q = panels_.emplace_back();
                    for (std::size_t j{}; j < relief_count; ++j)
                        q.node[j] = sample(kn, deg, (a + b) / 2 + (b - a) / 2 * x[j]);
                    auto test = [&](T s) {
                        const T y = (2 * s - a - b) / (b - a);
                        std::array<T, relief_count> l{};
                        T sum{};
                        for (std::size_t j{}; j < relief_count; ++j)
                        {
                            if (y == x[j])
                                return; // a node
                            sum += l[j] = w[j] / (y - x[j]);
                        }
                        for (T &v : l)
                            v /= sum;
                        q.test.push_back(sample(kn, deg, s));
                        q.weight.push_back(l);
                    };
                    for (std::size_t i{}; i + 1 < at.size(); ++i)
                    {
                        if (i > 0)
                            test(at[i]);
                        for (int j = 1; j < 4; ++j)
                            test(at[i] + (at[i + 1] - at[i]) * T(j) / T(4));
                    }
                }
            }

        private:
            /// The derivative of a row at each node and test of each panel, value(sample) with its size (squared),
            /// compared with the polynomial through the nodes.
            template <typename Value>
            void compare(const Value &value)
            {
                for (Panel &q : panels_)
                {
                    using V = decltype(value(q.node[0]).first);
                    std::array<V, relief_count> y;
                    for (std::size_t j{}; j < relief_count; ++j)
                    {
                        const auto [d, size] = value(q.node[j]);
                        y[j] = d, q.size = std::max(q.size, size);
                    }
                    for (std::size_t i{}; i < q.test.size(); ++i)
                    {
                        auto [r, size] = value(q.test[i]);
                        q.size = std::max(q.size, size);
                        T gap{};
                        for (std::size_t c{}; c < r.size(); ++c)
                        {
                            for (std::size_t j{}; j < relief_count; ++j)
                                r[c] -= q.weight[i][j] * y[j][c];
                            gap += r[c] * r[c];
                        }
                        q.missed = std::max(q.missed, gap);
                    }
                }
            }

        public:
            /// Takes the row of control points pole(i) into account.
            template <typename Pole>
            void add(const Pole &pole)
            {
                using V = std::remove_cvref_t<decltype(pole(std::size_t{}))>;
                compare([&](const Sample &s) {
                    V r{};
                    for (std::size_t i{}; i < s.count; ++i)
                    {
                        const V p = pole(s.first + i);
                        for (std::size_t c{}; c < r.size(); ++c)
                            r[c] += d_[s.der + i] * p[c];
                    }
                    T size{};
                    for (T c : r)
                        size += c * c;
                    return std::pair{r, size};
                });
            }

            /**
             * Takes the rational row pole(i) into account, its control points homogeneous (the weight last,
             * positive): the first derivative of the curve C = P / w, C' = (P' - C w') / w, and that of
             * `extent` ln w, the weight relative to the others, which moves the iso-curves of a surface between
             * its rows. Both are compared with the polynomial through the nodes, relative to the largest C' of
             * the panel: the slope missed by the geometry, whatever the weights (the homogeneous control points
             * scale the relief by the weight).
             */
            template <typename Pole>
            void add_rational(const Pole &pole, T extent)
            {
                using V = std::remove_cvref_t<decltype(pole(std::size_t{}))>;
                constexpr std::size_t D = std::tuple_size_v<V> - 1;
                compare([&](const Sample &s) {
                    V p{}, dp{};
                    for (std::size_t i{}; i < s.count; ++i)
                    {
                        const V a = pole(s.first + i);
                        for (std::size_t c{}; c <= D; ++c)
                            p[c] += d_[s.at + i] * a[c], dp[c] += d_[s.der + i] * a[c];
                    }
                    V r{};
                    T size{};
                    for (std::size_t c{}; c < D; ++c)
                    {
                        r[c] = (dp[c] - p[c] / p[D] * dp[D]) / p[D];
                        size += r[c] * r[c];
                    }
                    r[D] = extent * dp[D] / p[D];
                    return std::pair{r, size};
                });
            }

            /// The largest gap of a panel relative to the largest derivative of the rows there.
            [[nodiscard]] auto missed() const -> T
            {
                T r{};
                for (const Panel &q : panels_)
                    if (q.missed > T(0))
                        r = std::max(r, std::sqrt(q.missed / q.size));
                return r;
            }
        };

        /**
         * Adds to kinks the knots where the first derivative of a B-spline of degree deg on the flat knots kn, of
         * control points pole(0) to pole(np - 1), jumps (by more than 1e-9 of its size): those of multiplicity deg or
         * more (every knot for a degree of 1) where the control points of the derivative on each side differ.
         */
        template <std::floating_point T, typename Pole>
        void row_kinks(const Pole &pole, std::size_t np, const std::vector<T> &kn, std::size_t deg, std::vector<T> &kinks)
        {
            if (deg < 1 || np < 3)
                return;
            using V = std::remove_cvref_t<decltype(pole(std::size_t{}))>;
            auto slope = [&](std::size_t i) -> std::optional<V> { // a control point of the derivative, none on a knot of no width
                const T dt = kn[i + deg + 1] - kn[i + 1];
                if (!(dt > T(0)))
                    return std::nullopt;
                V a = pole(i), b = pole(i + 1);
                for (std::size_t c{}; c < a.size(); ++c)
                    a[c] = T(deg) * (b[c] - a[c]) / dt;
                return a;
            };
            auto norm = [](const V &a) {
                T s{};
                for (T c : a)
                    s += c * c;
                return std::sqrt(s);
            };
            T size{};
            std::vector<std::pair<T, T>> jump; // the knots of multiplicity deg or more, and the jump there
            auto prev = slope(0);
            size = prev ? norm(*prev) : T(0);
            for (std::size_t i = 1; i + 1 < np; ++i)
            {
                const auto next = slope(i);
                if (next)
                    size = std::max(size, norm(*next));
                if (!(kn[i + deg] > kn[i + 1]))
                {
                    T d = std::numeric_limits<T>::infinity();
                    if (prev && next)
                    {
                        V v = *next;
                        for (std::size_t c{}; c < v.size(); ++c)
                            v[c] -= (*prev)[c];
                        d = norm(v);
                    }
                    jump.emplace_back(kn[i + 1], d);
                }
                prev = next;
            }
            for (const auto &[x, d] : jump)
                if (d > T(1e-9) * size)
                    kinks.push_back(x);
        }

        /// `RowRelief` of the rows of poles of a B-spline surface in u and of its columns in v, over the box [lo, hi] cut
        /// in k each way, or nullopt where a panel misses more than `missed_slope_max`. The rows of a rational surface are
        /// measured on their geometry (`RowRelief::add_rational`), its weights by the size of the net; a weight that is not
        /// positive keeps the knots. The kinks are found on the poles about the first one, homogeneous where rational.
        template <std::floating_point T, std::size_t D>
        [[nodiscard]] auto net_shape(const std::vector<std::array<T, D>> &poles, const std::vector<T> &ku, const std::vector<T> &kv, std::size_t pu,
                                     std::size_t pv, const point<T, 2> &lo, const point<T, 2> &hi, std::size_t k)
            -> std::optional<SurfaceRelief<T>>
        {
            const std::size_t nu = ku.size() - pu - 1, nv = kv.size() - pv - 1;
            auto q = poles;
            const auto o = poles.front();
            T extent{}, size{}; // that of the homogeneous poles, that of the net
            for (auto &p : q)
            {
                const T w = D > 3 ? p[D - 1] / o[D - 1] : T(1);
                if constexpr (D > 3)
                    if (!(p[D - 1] > T(0)) || !(o[D - 1] > T(0)))
                        return std::nullopt;
                T r{};
                for (std::size_t c{}; c < 3; ++c)
                    p[c] -= w * o[c], r += p[c] * p[c];
                extent = std::max(extent, std::sqrt(r));
                size = std::max(size, D > 3 ? std::sqrt(r) / p[D - 1] : std::sqrt(r)); // p[D - 1]: its weight
            }
            if constexpr (D > 3)
                for (auto &p : q)
                    p[D - 1] *= extent / o[D - 1];
            SurfaceRelief<T> shape;
            for (std::size_t d{}; d < 2; ++d)
            {
                const auto &kn = d == 0 ? ku : kv;
                const std::size_t deg = d == 0 ? pu : pv, np = d == 0 ? nu : nv, rows = d == 0 ? nv : nu;
                auto row = [&](std::size_t j) { return [&q, nu, d, j](std::size_t i) -> const std::array<T, D> & { return d == 0 ? q[i + j * nu] : q[j + i * nu]; }; };
                auto raw = [&](std::size_t j) { return [&poles, nu, d, j](std::size_t i) -> const std::array<T, D> & { return d == 0 ? poles[i + j * nu] : poles[j + i * nu]; }; };
                for (std::size_t j{}; j < rows; ++j)
                    row_kinks(row(j), np, kn, deg, shape.kinks[d]);
                sort_unique(shape.kinks[d]);
                RowRelief<T> relief{kn, deg, lo[d], hi[d], k, shape.kinks[d]};
                for (std::size_t j{}; j < rows; ++j)
                    if constexpr (D > 3)
                        relief.add_rational(raw(j), size);
                    else
                        relief.add(row(j));
                shape.missed = std::max(shape.missed, relief.missed());
                if (!(relief.missed() <= missed_slope_max<T>))
                    return std::nullopt;
            }
            return shape;
        }

        /**
         * Whether the knots of a surface may be left out on the box [lo, hi] of (u,v) cut in k panels each
         * way (`VolumeAccuracy::Bounded`), and then its kinks in u and in v and the slope missed: a surface
         * without knots (none), or a B-spline (`net_shape`); nullopt for any other, the basis of an offset
         * included (its normal adds a derivative).
         */
        template <std::floating_point T>
        [[nodiscard]] auto surface_shape(const Surface<T, 3> &s, const point<T, 2> &lo, const point<T, 2> &hi, std::size_t k)
            -> std::optional<SurfaceRelief<T>>
        {
            if (const auto *b = dynamic_cast<const BSSurface<T, 3> *>(&s))
                return net_shape(b->poles(), b->knotsFlatsU(), b->knotsFlatsV(), b->degreeU(), b->degreeV(), lo, hi, k);
            if (const auto *b = dynamic_cast<const BSSurfaceRational<T, 3> *>(&s))
                return net_shape(b->poles(), b->knotsFlatsU(), b->knotsFlatsV(), b->degreeU(), b->degreeV(), lo, hi, k);
            const auto flat = surface_flat_knots(s);
            if (flat[0] || flat[1])
                return std::nullopt;
            return SurfaceRelief<T>{};
        }

        /// The ends of the pieces of a pcurve over [a, b] cut in k (`VolumeAccuracy::Bounded`): a, its kinks
        /// between, b; nullopt when its spans are to be kept: a piece misses more than `missed_slope_max` of it (its
        /// coordinates relative to the box [lo, hi] of the face), or it is not a B-spline.
        template <std::floating_point T>
        [[nodiscard]] auto merged_spans(const Curve<T, 2> &c, T a, T b, std::size_t k, const point<T, 2> &lo, const point<T, 2> &hi)
            -> std::optional<PCurveRelief<T>>
        {
            std::vector<T> kinks;
            T missed{};
            auto smooth = [&](const auto &bc) {
                const auto &poles = bc.poles();
                const auto &kn = bc.knotsFlats();
                auto pole = [&](std::size_t i) {
                    auto p = poles[i];
                    const T w = p.size() > 2 ? p.back() : T(1);
                    for (std::size_t d{}; d < 2; ++d)
                        p[d] = hi[d] > lo[d] ? (p[d] - w * lo[d]) / (hi[d] - lo[d]) : T(0);
                    return p;
                };
                row_kinks(pole, poles.size(), kn, bc.degree(), kinks);
                sort_unique(kinks);
                RowRelief<T> relief{kn, bc.degree(), std::min(a, b), std::max(a, b), k, kinks};
                if constexpr (std::tuple_size_v<std::remove_cvref_t<decltype(poles.front())>> > 2)
                {
                    // rational: on its geometry, its weights by the size of its polygon (positive, else the spans kept)
                    T size{};
                    const auto o = pole(0);
                    for (std::size_t i{}; i < poles.size(); ++i)
                    {
                        const auto p = pole(i);
                        if (!(p[2] > T(0)))
                            return false;
                        size = std::max(size, std::hypot(p[0] / p[2] - o[0] / o[2], p[1] / p[2] - o[1] / o[2]));
                    }
                    relief.add_rational(pole, size);
                }
                else
                    relief.add(pole);
                missed = relief.missed();
                return missed <= missed_slope_max<T>;
            };
            if (const auto *bc = dynamic_cast<const BSCurve<T, 2> *>(&c))
            {
                if (!smooth(*bc))
                    return std::nullopt;
            }
            else if (const auto *br = dynamic_cast<const BSCurveRational<T, 2> *>(&c))
            {
                if (!smooth(*br))
                    return std::nullopt;
            }
            else
                return std::nullopt;
            std::vector<T> r{a};
            for (T x : kinks)
                if (std::min(a, b) < x && x < std::max(a, b))
                    r.push_back(x);
            r.push_back(b);
            sort_unique(r);
            if (b < a)
                std::ranges::reverse(r);
            return PCurveRelief<T>{std::move(r), missed};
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
     *   and the kinks (the knots where a first derivative jumps). Where no knot is left out the result
     *   is the exact one;
     *   on a face with many knots the rule then spans several of them, and its error falls as a
     *   power of 1 / n set by the continuity of the surface at its knots. The knots are left out only
     *   where that divides the work by 3 at least, and where the face is smooth at the scale of a panel:
     *   a surface (a pcurve) on which a panel misses a slope of more than 2e-2 (`detail::RowRelief`), a
     *   relief finer than a panel, keeps its knots, as does the basis of an offset: the exact integral
     *   there, at its cost. It depends on the shape of the face, not on the knots it is written on; the
     *   slope of a rational surface is taken on its geometry, whatever its weights. A slope missed of up
     *   to 2e-2 is still an error: the volume of a solid thinner than that slope times its size, or with
     *   a face narrower than its relief, may be wrong, its sign too (`make_solid` and `check` take the sign otherwise, `detail::volume_sign`).
     */
    enum class VolumeAccuracy : std::uint8_t
    {
        Exact,
        Bounded,
    };

    namespace detail
    {
        /// What `Bounded` left out of a face: whether it left out a knot, and what the slopes missed may be worth
        /// in the integral: their sum times (1/3) ∬ |S - origin| |Su| |Sv| du dv (|Su| |Sv|, not |Su × Sv|: a slope
        /// missed along u moves the normal by it times |Su| |Sv|, however oblique the parametrization).
        template <std::floating_point T>
        struct LeftOut
        {
            bool any = false;
            T volume{};
        };

        /// `face_volume_integral`; `left`, if given, what was left out (`Bounded`); the
        /// integrand (S - origin) · (Su × Sv) (the same sum over a closed shell, less cancellation).
        template <std::floating_point T>
        [[nodiscard]] auto face_volume_integral(const Model<T> &m, FaceId fid, std::size_t n, VolumeAccuracy accuracy, std::type_identity_t<LeftOut<T>> *left,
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
    [[nodiscard]] auto detail::face_volume_integral(const Model<T> &m, FaceId fid, std::size_t n, VolumeAccuracy accuracy, std::type_identity_t<LeftOut<T>> *left,
                                                    const point<T, 3> &origin) -> T
    {
        bool bounded = accuracy == VolumeAccuracy::Bounded;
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
        // Bounded: the knots are left out where the relief is smooth at the scale of a panel, and where that
        // divides the work by 3 at least, else the exact integral. The work, in evaluations of the surface: 100
        // for a piece of the boundary, 160 for a panel of the tables
        detail::SurfaceRelief<T> shape;
        bool drop = false, coarse = false;
        T missed{}; // the slope missed on the surface, and the largest one on the pcurves
        if (bounded)
        {
            std::array<std::size_t, 2> in{}; // the knots of the surface inside the box
            for (std::size_t d{}; d < 2; ++d)
                in[d] = static_cast<std::size_t>(std::ranges::count_if(knots[d], [&](T x) { return lo[d] < x && x < hi[d]; }));
            std::size_t edges{}, spans{};
            for (const auto w : f.wires)
                for (const auto &ce : m.wire(w).coedges)
                    ++edges, spans += smooth_spans(*ce.pcurve, m.edge(ce.edge).u1, m.edge(ce.edge).u2).size() - 1;
            auto work = [k](std::size_t ku, std::size_t kv, std::size_t pieces) { return 100 * (3 * k + pieces + 2 * (ku + kv)) + 160 * (k + ku) * (k + kv); };
            const auto exact = work(in[0], in[1], spans);
            auto kept = [&](std::size_t d) { return in[d] > k ? std::size_t{0} : in[d]; };
            bounded = exact >= 3 * work(kept(0), kept(1), edges);
            if (bounded)
            {
                if (auto s = detail::surface_shape(srf, lo, hi, k))
                    drop = true, missed = s->missed, shape = std::move(*s);
                else
                    bounded = exact >= 3 * work(in[0], in[1], edges);
            }
        }
        const auto &kinks = shape.kinks; // breaks kept whatever
        T missed_pcurve{};

        // the nodes along the wires: (u, v) and the weight of F there (that of the rule times dv/dt, signed by
        // the senses of the co-edge and of its wire); an iso v (dv = 0, a degenerate edge at a pole) gives none
        struct Node
        {
            T u, v, w;
        };
        std::vector<Node> nodes;
        // where knots are left out, the length of a piece is taken relative to the box each way, as its panels
        auto box_length = [&](const Curve<T, 2> &pc, T a, T b, std::size_t sides) {
            T len{};
            auto p = pc.value(a);
            for (std::size_t j = 1; j <= sides; ++j)
            {
                const auto q = pc.value(a + (b - a) * T(j) / T(sides));
                T step{};
                for (std::size_t d{}; d < 2; ++d)
                    if (hi[d] > lo[d])
                        step = std::max(step, std::abs(q[d] - p[d]) / (hi[d] - lo[d]));
                len += step;
                p = q;
            }
            return len;
        };
        auto pieces_of = [k](T len) { return len >= T(1) ? k : std::max<std::size_t>(static_cast<std::size_t>(std::ceil(T(k) * len)), 1); };
        for (std::size_t w{}; w < f.wires.size(); ++w)
        {
            const T wire_sign = (w == 0 ? areas[w] < T(0) : areas[w] > T(0)) ? T(-1) : T(1);
            for (const auto &ce : m.wire(f.wires[w]).coedges)
            {
                const auto &e = m.edge(ce.edge);
                const auto &pc = *ce.pcurve; // checked by uv_polygon
                const T sign = ce.orient == Orientation::Forward ? wire_sign : -wire_sign; // a Reversed co-edge runs backwards
                auto spans = smooth_spans(pc, e.u1, e.u2);
                bool whole = false;
                if (bounded && spans.size() > k + 1) // more spans than k (Bounded), smooth: the co-edge as one but for its kinks, cut by its length
                    if (auto merged = detail::merged_spans(pc, spans.front(), spans.back(), pieces_of(box_length(pc, spans.front(), spans.back(), 16)), lo, hi);
                        merged && merged->spans.size() < spans.size())
                    {
                        spans = std::move(merged->spans);
                        missed_pcurve = std::max(missed_pcurve, merged->missed);
                        whole = coarse = true;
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
                    if (!by_knots)
                        coarse = true;
                    const std::size_t regular = whole || !by_knots ? pieces_of(box_length(pc, a, b, 8)) : 0; // of the span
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
                        const std::size_t pieces = regular > 0 ? std::max<std::size_t>(static_cast<std::size_t>(std::ceil(T(regular) * (c1 - c0) / (b - a))), 1)
                                                   : q >= T(k) ? k
                                                   : q > T(1)  ? static_cast<std::size_t>(std::ceil(q))
                                                               : 1;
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
        auto grid = [k, drop, &coarse](T a, T b, const std::vector<T> &kn, const std::vector<T> &kink) {
            std::vector<T> r;
            for (std::size_t i{}; i <= k; ++i)
                r.push_back(a + (b - a) * T(i) / T(k));
            const auto inside = std::ranges::count_if(kn, [&](T x) { return a < x && x < b; });
            if (drop && static_cast<std::size_t>(inside) > k) // more knots than k: the regular breaks alone
            {
                coarse = true;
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
        if (left && coarse)
        {
            // (1/3) ∬ |S - origin| |Su| |Sv| over the box of the nodes, by the middles of 8 x 8 cells: a size
            constexpr std::size_t cells = 8;
            T w{};
            for (std::size_t i{}; i < cells; ++i)
                for (std::size_t j{}; j < cells; ++j)
                {
                    const T u = detail::onto_bounds(ulo + (uhi - ulo) * (T(i) + T(0.5)) / T(cells), bu1, bu2);
                    const T v = detail::onto_bounds(vlo + (vhi - vlo) * (T(j) + T(0.5)) / T(cells), bv1, bv2);
                    w += distance(srf.value(u, v), origin) * norm(srf.value(u, v, 1, 0)) * norm(srf.value(u, v, 0, 1));
                }
            *left = {true, (missed + missed_pcurve) * w * (uhi - ulo) * (vhi - vlo) / T(3 * cells * cells)};
        }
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
         * was left out, that is the exact integral. Else what was left out (`LeftOut::volume`, from the
         * slopes the panels miss) must add up to less than an eighth of the volume. The faces whose knots were
         * left out are then integrated `Bounded` again on k - 1 panels (3 for k of 2) instead of
         * k = max(2, n / 16) (no break in common inside a range, an error of the rule on the finer relief
         * of a face then not the same), and the sign is taken when both agree and the differences of the
         * faces, in absolute value, add up to less than an eighth of the smaller total. Otherwise the
         * sign is that of the exact integral at n, as `signed_volume`. `pause`, if given, is called
         * before each face.
         */
        template <std::floating_point T>
        [[nodiscard]] int volume_sign(const Model<T> &m, ShellId sid, std::size_t n, const std::function<void()> &pause = {})
        {
            const auto origin = shell_origin(m, sid);
            const auto &uses = m.shell(sid).faces;
            auto face = [&](std::size_t i, std::size_t q, VolumeAccuracy acc, LeftOut<T> *left) {
                if (pause)
                    pause();
                return (uses[i].orient == Orientation::Forward ? T(1) : T(-1)) * face_volume_integral(m, uses[i].face, q, acc, left, origin);
            };
            auto sign = [](T v) { return std::isfinite(v) && v != T(0) ? (v > T(0) ? 1 : -1) : 0; };
            // the faces whose knots were left out, the others exact already
            std::vector<T> fa(uses.size());
            std::vector<LeftOut<T>> left(uses.size());
            T a{}, missed{};
            for (std::size_t i{}; i < uses.size(); ++i)
            {
                a += fa[i] = face(i, n, VolumeAccuracy::Bounded, &left[i]);
                missed += left[i].volume;
            }
            if (std::ranges::none_of(left, &LeftOut<T>::any))
                return sign(a);
            if (sign(a) != 0 && missed < std::abs(a) / T(8))
            {
                // k - 1 panels (3 for k of 2): no break in common with the k of the first inside a range, less work
                const std::size_t k = std::max<std::size_t>(n / 16, 2), k2 = k > 2 ? k - 1 : 3;
                T b{}, spread{};
                for (std::size_t i{}; i < uses.size(); ++i)
                {
                    const T f = left[i].any ? face(i, 16 * k2, VolumeAccuracy::Bounded, nullptr) : fa[i];
                    b += f;
                    spread += std::abs(f - fa[i]);
                }
                if (sign(a) == sign(b) && spread < std::min(std::abs(a), std::abs(b)) / T(8))
                    return sign(a);
            }
            T exact{};
            for (std::size_t i{}; i < uses.size(); ++i)
                exact += left[i].any ? face(i, n, VolumeAccuracy::Exact, nullptr) : fa[i];
            return sign(exact);
        }
    } // namespace detail

} // namespace gbs::brep
