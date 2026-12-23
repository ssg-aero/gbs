#pragma once
/**
 * @file curveoffset.h
 * @brief Offset curves: C(u) + f(u) n(u), the offset f a function of the parameter.
 *
 * Notation. C the basis, n = M / |M| with M = J C' in the plane (J the rotation by +90 degrees:
 * n on the left of C) and M = D x C' in space (D a fixed direction: n normal to D and to C').
 * M^(j) = J C^(j+1) or D x C^(j+1); with w = |M|, Leibniz's rule on w² = M . M and M = w n gives
 *
 *   w^(k) = ( (M . M)^(k) - sum_{0<i<k} C(k,i) w^(i) w^(k-i) ) / 2w
 *   n^(k) = ( M^(k) - sum_{0<i<=k} C(k,i) w^(i) n^(k-i) ) / w
 *   P^(k) = C^(k) + sum_{i<=k} C(k,i) f^(i) n^(k-i)
 *
 * exact at any order k when C has the derivatives of order k + 1 and f those of order k (R. T.
 * Farouki, C. A. Neff, *Analytic properties of plane offset curves*, CAGD 7, 1990; T. Maekawa,
 * *An overview of offset curves and surfaces*, CAD 31(3), 1999). The same recurrences give the
 * offset surfaces of `offsets.h`.
 */
#include <gbs/bscurve.h>
#include <gbs/bscanalysis.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace gbs
{
    namespace offset_detail
    {
        template <std::floating_point T>
        constexpr auto binomial(std::size_t n, std::size_t k) -> T
        {
            T r{1};
            for (std::size_t i = 1; i <= k; ++i)
                r = r * T(n - k + i) / T(i);
            return r;
        }

        /**
         * Derivatives of n = M / |M| on the rectangle a <= A, b <= B of orders in two variables
         * (row-major, B + 1 per row; one variable: B = 0) from those of M, by the recurrences of
         * the file header, |M| > 0 checked by the caller; w receives the derivatives of |M|. Each
         * (a, b) needs only the orders below it in both variables: the rectangle is closed.
         */
        template <std::floating_point T, std::size_t dim>
        void unit_derivatives(std::span<const point<T, dim>> M, std::size_t A, std::size_t B, std::span<T> w, std::span<point<T, dim>> n)
        {
            const std::size_t q = B + 1;
            const T w0 = norm(M[0]);
            w[0] = w0;
            n[0] = M[0] / w0;
            for (std::size_t a = 0; a <= A; ++a)
                for (std::size_t b = 0; b <= B; ++b)
                {
                    if (a == 0 && b == 0)
                        continue;
                    T g{}, ww{};
                    for (std::size_t i = 0; i <= a; ++i)
                        for (std::size_t j = 0; j <= b; ++j)
                        {
                            const T c = binomial<T>(a, i) * binomial<T>(b, j);
                            g += c * (M[i * q + j] * M[(a - i) * q + (b - j)]);
                            if (!(i == 0 && j == 0) && !(i == a && j == b))
                                ww += c * w[i * q + j] * w[(a - i) * q + (b - j)];
                        }
                    w[a * q + b] = (g - ww) / (T(2) * w0);
                    auto r = M[a * q + b];
                    for (std::size_t i = 0; i <= a; ++i)
                        for (std::size_t j = 0; j <= b; ++j)
                            if (!(i == 0 && j == 0))
                                r = r - (binomial<T>(a, i) * binomial<T>(b, j) * w[i * q + j]) * n[(a - i) * q + (b - j)];
                    n[a * q + b] = r / w0;
                }
        }

        /**
         * P^(d) = C^(d) + sum C(d,i) f^(i) n^(d-i), M^(j) = normal(C^(j+1)). Where M vanishes
         * (|M| below 1e-10 of |C'| and of |C''| times the length of the bounds: a null tangent, or a
         * tangent along the direction in space), the point at an end of the curve whose tangent
         * vanishes (equal end poles) takes the normal of its limit from inside, along C'' at the
         * start and -C'' at the end; elsewhere, and for the derivatives, std::domain_error.
         */
        template <typename T, std::size_t dim, typename Func, typename Normal>
        auto offset_value(const Curve<T, dim> &c, const Func &f, T u, std::size_t d, Normal &&normal) -> point<T, dim>
        {
            std::vector<point<T, dim>> M(d + 1), n(d + 1);
            std::vector<T> w(d + 1);
            for (std::size_t j = 0; j <= d; ++j)
                M[j] = normal(c.value(u, j + 1));
            const auto [u1, u2] = c.bounds();
            const T l = std::isfinite(u2 - u1) && u2 > u1 ? u2 - u1 : T(1);
            const auto c1 = c.value(u, 1), c2 = c.value(u, 2);
            if (!(norm(M[0]) * l > T(1e-10) * std::max(norm(c1) * l, norm(c2) * l * l)))
            {
                if (d == 0 && norm(c1) * l <= T(1e-10) * norm(c2) * l * l && (u <= u1 || u >= u2))
                {
                    const auto m = normal(u <= u1 ? c2 : T(-1) * c2);
                    if (norm(m) > T(0))
                        return c.value(u) + f(u, 0) * (m / norm(m));
                }
                throw std::domain_error("offset curve: no normal (null tangent, or tangent along the direction)");
            }
            unit_derivatives<T, dim>(M, d, 0, w, n);
            auto p = c.value(u, d);
            for (std::size_t i = 0; i <= d; ++i)
                p = p + (binomial<T>(d, i) * f(u, i)) * n[d - i];
            return p;
        }
    }

    template <typename T, size_t dim, typename Func>
    class CurveOffset : public Curve<T, dim>
    {
        const std::shared_ptr<Curve<T, dim>> p_crv_;
        const std::shared_ptr<Func> f_offset_;

    public:
        CurveOffset(const CurveOffset<T, dim, Func> &crv) = default;
        CurveOffset(const std::shared_ptr<Curve<T, dim>> &crv, const Func &f_offset) : p_crv_{crv}, f_offset_{std::make_shared<Func>(f_offset)}
        {
        }
        CurveOffset(const std::shared_ptr<Curve<T, dim>> &crv, const std::shared_ptr<Func> &f_offset) : p_crv_{crv}, f_offset_{f_offset}
        {
        }
        CurveOffset(const BSCurve<T, dim> &crv, const Func &f_offset) : p_crv_{std::make_shared<BSCurve<T, dim>>(crv)},
                                                                        f_offset_{std::make_shared<Func>(f_offset)}
        {
        }
        virtual auto bounds() const -> std::array<T, 2> override
        {
            return p_crv_->bounds();
        }
        auto changeBounds(const std::array<T, 2> &b) -> void
        {
            p_crv_->changeBounds(b);
        }
        auto basisCurve() const -> const Curve<T, dim> &
        {
            return *p_crv_;
        }
        auto offset() const -> const Func &
        {
            return *f_offset_;
        }
    };

    /**
     * @brief An offset curve in the plane: C + f n, n the unit normal on the left of C
     * (derivatives of any order: file header).
     *
     * @tparam T Floating-point type
     * @tparam Func A callable object representing the offset function
     */
    template <typename T, typename Func>
    class CurveOffset2D : public CurveOffset<T, 2, Func>
    {
    public:
        /**
         * @brief Constructor that takes a shared_ptr of a Curve, a shared_ptr of an offset function, and a specified direction
         *
         * @param crv Shared pointer to the base curve
         * @param f_offset Shared pointer to the offset function
         */
        CurveOffset2D(const std::shared_ptr<Curve<T, 2>> &crv, const std::shared_ptr<Func> &f_offset)
            : CurveOffset<T, 2, Func>{crv, f_offset}
        {
        }
        CurveOffset2D(const std::shared_ptr<Curve<T, 2>> &crv, const Func &f_offset)
            : CurveOffset<T, 2, Func>{crv, f_offset}
        {
        }
        CurveOffset2D(const BSCurve<T, 2> &crv, const Func &f_offset)
            : CurveOffset<T, 2, Func>{crv, f_offset}
        {
        }
        CurveOffset2D(const CurveOffset2D<T, Func> &crv) = default;
        /** @brief Curve evaluation at parameter u
         *
         * @param u : parameter on curve
         * @param d : derivative order
         * @return std::array<T, 2>
         */
        virtual auto value(T u, size_t d = 0) const -> std::array<T, 2> override;
    };

    template <typename T, typename Func>
    auto CurveOffset2D<T, Func>::value(T u, size_t d) const -> std::array<T, 2>
    {
        return offset_detail::offset_value(this->basisCurve(), this->offset(), u, d,
                                           [](const point<T, 2> &v) { return point<T, 2>{-v[1], v[0]}; });
    }

    /**
     * @brief Offset of a polyline (a B-spline curve of degree 1), its joints mitred: an exact B-spline
     * curve, of the degree of the law and on the knots of both.
     *
     * `CurveOffset2D` jumps at a vertex, as the normal does. Here the vertex p_i goes to
     * p_i + f(u_i) (n1 + n2) / (1 + n1 . n2), n1 and n2 the normals of the segments it joins, and the
     * point at u is at the signed distance f(u) from the line of its segment, along which it moves linearly
     * from one vertex to the next: a vertex added on a segment moves its points along it. The ends follow the
     * normal of their segment, those of a closed polyline (ends within `tol`) are mitred, each from its own
     * end: the offset closes to the same gap if the law has the same value there. The offset jumps where the law
     * does, a knot of the law within `knot_tol` of a vertex being at the vertex. An offset null to the rounding of
     * the law leaves the vertex in place, whatever the corner. An offset that folds is computed as it is.
     *
     * @param crv Curve of degree 1, clamped
     * @param f_offset Offset function, of degree 1 at least, clamped
     * @param tol Largest gap between the ends of a closed polyline
     * @param max_mitre Largest distance from a vertex to its mitre, in |f|, or in tol where |f| is smaller (as
     * `OffsetOptions::max_extension` of gbs-brep)
     * @throws std::invalid_argument on another degree, knots not clamped, a curve in several pieces, or knots
     * too close to be told apart (`knot_tol`)
     * @throws std::domain_error on a law that does not cover the curve, a segment null to rounding, or a mitre
     * beyond max_mitre
     */
    template <typename T>
    auto offset_polyline(const BSCurve<T, 2> &crv, const BSCfunction<T> &f_offset, std::type_identity_t<T> tol = extrema_tol<T>,
                         std::type_identity_t<T> max_mitre = T(100)) -> BSCurve<T, 2>
    {
        const std::size_t p = f_offset.basisCurve().degree();
        if (crv.degree() != 1 || p == 0)
            throw std::invalid_argument("offset_polyline: a curve of degree 1 and a law of degree 1 at least are expected");
        const auto clamped = [](const auto &c) {
            const auto &k = c.knotsFlats();
            return k[c.degree()] == k.front() && k[k.size() - c.degree() - 1] == k.back();
        };
        if (!clamped(crv) || !clamped(f_offset.basisCurve()))
            throw std::invalid_argument("offset_polyline: the knots must be clamped");
        const auto [u1, u2] = crv.bounds();
        const auto [f_u1, f_u2] = f_offset.bounds();
        if (!onto_parameter_bounds(u1, f_u1, f_u2) || !onto_parameter_bounds(u2, f_u1, f_u2))
            throw std::domain_error(std::format("offset_polyline: a law on [{}, {}] for a curve on [{}, {}]", f_u1, f_u2, u1, u2));
        auto base = crv;
        base.trim(u1, u2); // its poles are the vertices, also of a curve trimmed on its bounds only
        const auto &poles = base.poles();
        const auto &u = base.knotsFlats(); // the vertex i is at u[i + 1]
        const std::size_t n = poles.size() - 1; // segments
        for (std::size_t i = 0; i < n; ++i)
            if (u[i + 2] - u[i + 1] < knot_tol(u))
                throw std::invalid_argument(std::format("offset_polyline: a curve in several pieces, cut at {}", u[i + 1]));

        const auto &k_law = f_offset.basisCurve().knotsFlats();
        auto law_on_crv = f_offset.basisCurve(); // the law beyond the curve does not count
        law_on_crv.trim(snap_to_knot(k_law, u.front()), snap_to_knot(k_law, u.back()));
        T size{}, height{};
        for (const auto &q : poles)
            size = std::max({size, std::abs(q[0]), std::abs(q[1])});
        for (const auto &f : law_on_crv.poles())
            height = std::max(height, std::abs(f[0]));
        const T eps = knot_eps<T> * size, law_eps = knot_eps<T> * height; // the rounding of the coordinates, of the law
        const bool closed = norm(poles.back() - poles.front()) <= std::max(tol, eps);
        auto normal = [&](std::size_t i) -> point<T, 2> {
            const auto d = poles[i + 1] - poles[i];
            if (norm(d) <= eps)
                throw std::domain_error(std::format("offset_polyline: null segment {}", i));
            return point<T, 2>{-d[1], d[0]} / norm(d);
        };
        // the vertex i at the distance f of its segments
        auto offset_vertex = [&](std::size_t i, T f) -> point<T, 2> {
            if (std::abs(f) <= law_eps)
                return poles[i];
            const auto n1 = normal(i > 0 ? i - 1 : closed ? n - 1 : 0);
            const auto n2 = normal(i < n ? i : closed ? 0 : n - 1);
            // the offset lines meet at v on the bisector w: v . n1 = v . n2 = f
            const auto m = n1 + n2, d = n2 - n1;
            const auto w = m * m > T(2) ? m : point<T, 2>{d[1], -d[0]}; // m cancels at a sharp corner, d on a line
            const T s = w * n1;
            if (!(std::abs(f) * norm(w) <= std::abs(s) * max_mitre * std::max(std::abs(f), tol)))
                throw std::domain_error(std::format("offset_polyline: no mitre at the vertex {} within max_mitre = {}", i, max_mitre));
            return poles[i] + (f / s) * w;
        };

        points_vector<T, 2> new_poles;
        std::vector<T> knots(p + 1, u1);
        T f2{}; // the law at the end of a segment
        for (std::size_t i = 0; i < n; ++i)
        {
            auto law = f_offset.basisCurve(); // cut at the same knot on both sides of a vertex
            law.trim(snap_to_knot(k_law, u[i + 1]), snap_to_knot(k_law, u[i + 2]));
            const auto &f = law.poles();
            const auto &k = law.knotsFlats();
            const T f1 = f.front()[0];
            if (i > 0)
            {
                const bool jump = std::abs(f1 - f2) > law_eps;
                knots.insert(knots.end(), jump ? p + 1 : p, u[i + 1]);
                if (!jump)
                    new_poles.pop_back();
            }
            f2 = f.back()[0];
            const auto q1 = offset_vertex(i, f1), q2 = offset_vertex(i + 1, f2), ni = normal(i);
            for (std::size_t j = 0; j < f.size(); ++j)
            {
                T s{}; // the Greville abscissa of the pole, from 0 to 1 on the segment
                for (std::size_t l = 1; l <= p; ++l)
                    s += k[j + l] - k.front();
                s /= T(p) * (k.back() - k.front());
                new_poles.push_back((T(1) - s) * q1 + s * q2 + (f[j][0] - (T(1) - s) * f1 - s * f2) * ni);
            }
            knots.insert(knots.end(), k.begin() + p + 1, k.end() - p - 1);
        }
        knots.insert(knots.end(), p + 1, u2);
        return BSCurve<T, 2>{new_poles, knots, p};
    }

    /**
     * @brief Tag of the constructor of `CurveOffset3D` that takes its direction as it is, unit
     * already: the direction of a curve given back exactly (gbs-io/brep_json.h). Normalizing a
     * unit vector again changes it by an ulp for about a third of the directions.
     */
    struct unit_direction_t
    {
        explicit unit_direction_t() = default;
    };
    inline constexpr unit_direction_t unit_direction{};

    /**
    * @brief An offset curve in space: C + f n, n = D x C' / |D x C'| for a fixed direction D
    * (derivatives of any order: file header).
    *
    * @tparam T Floating-point type
    * @tparam Func A callable object representing the offset function
    */
    template <typename T, typename Func>
    class CurveOffset3D : public CurveOffset<T, 3, Func>
    {
    public:
        /// Whether a direction is unit, as a normalized vector is (within 16 epsilons).
        [[nodiscard]] static bool is_unit(const std::array<T, 3> &d)
        {
            return std::abs(norm(d) - T(1)) <= T(16) * std::numeric_limits<T>::epsilon();
        }
        /**
         * @brief The direction taken as it is (`direction()` gives it back bit for bit).
         * @throws std::invalid_argument if it is not unit (`is_unit`)
         */
        CurveOffset3D(const std::shared_ptr<Curve<T, 3>> &crv, const Func &f_offset, const std::array<T, 3> &direction, unit_direction_t)
            : CurveOffset<T, 3, Func>{crv, f_offset}, direction_{direction}
        {
            if (!is_unit(direction))
                throw std::invalid_argument("offset curve: the direction is not unit");
        }
        /**
         * @brief Constructor that takes a shared_ptr of a Curve, a shared_ptr of an offset function, and a specified direction
         *
         * @param crv Shared pointer to the base curve
         * @param f_offset Shared pointer to the offset function
         * @param direction Direction vector of the offset in 3D space
         */
        CurveOffset3D(const std::shared_ptr<Curve<T, 3>> &crv, const std::shared_ptr<Func> &f_offset, const std::array<T, 3> &direction)
            : CurveOffset<T, 3, Func>{crv, f_offset}, direction_{normalized( direction )}
        {
        }
        CurveOffset3D(const std::shared_ptr<Curve<T, 3>> &crv, const Func &f_offset, const std::array<T, 3> &direction)
            : CurveOffset<T, 3, Func>{crv, f_offset}, direction_{normalized( direction )}
        {
        }
        CurveOffset3D(const CurveOffset3D<T, Func> &crv) = default;
        virtual auto value(T u, size_t d = 0) const -> std::array<T, 3> override;
        const std::array<T,3>& direction() const {return direction_;}
    private:
        std::array<T, 3> direction_;               ///< Specified direction vector of the offset in 3D space
    };


    template <typename T, typename Func>
    auto CurveOffset3D<T, Func>::value(T u, size_t d) const -> std::array<T, 3>
    {
        return offset_detail::offset_value(this->basisCurve(), this->offset(), u, d,
                                           [this](const point<T, 3> &v) { return cross(direction_, v); });
    }
}
