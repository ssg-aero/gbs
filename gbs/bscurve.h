#pragma once

#ifdef GBS_USE_MODULES
    import knots_functions;
    import math;
    import basis_functions;
    import vecop;
#else
    #include "vecop.ixx"
    #include "math.ixx"
    #include "basisfunctions.ixx"
    #include "knotsfunctions.ixx"
#endif
#include "exceptions.h"
#include "gbslib.h"
#include "execution.h"

#include <algorithm>
#include <vector>
#include <array>
#include <any>
#include <optional>
#include <type_traits>
#include <iostream>
namespace gbs
{
    template <typename T, size_t dim>
    class Geom
    {
        static_assert(std::is_floating_point<T>::value, "Only real value permitted" );
        public:
        virtual ~Geom() = default;
    };
    // TODO add bounded curves
    template <typename T, size_t dim>
    class Curve : public Geom<T,dim>
    {
    public:
        /**
         * @brief Curve evaluation at parameter u
         *
         * @param u : parameter on curve
         * @param d : derivative order
         * @return std::array<T, dim>
         */
        virtual auto value(T u, size_t d = 0) const -> std::array<T, dim> = 0;

        /**
         * @brief Evaluates the curve at multiple parameters.
         *
         * This method evaluates the curve at each parameter specified in the container `u_lst`.
         * It applies the `value` function to each element of `u_lst`, thereby computing the curve's
         * value (and optionally derivatives) at these parameters. The results are stored in a
         * `points_vector<T, dim>`.
         *
         * The template parameter `_Container` represents any container type that holds elements of type `T`.
         * The container must support `begin()` and `end()` methods.
         *
         * @tparam _Container A template template parameter representing the container type.
         * @tparam Args Additional template arguments for the container (e.g., custom allocators).
         * @param u_lst A container of parameters at which to evaluate the curve.
         * @param d The derivative order to compute. Default is 0, which means no derivative.
         * @return points_vector<T, dim> A container with the curve evaluations (and derivatives if d > 0).
         */
        template <template<typename ...> class _Container, typename... Args>
        auto values(const _Container<T, Args...> &u_lst, size_t d = 0) const -> points_vector<T, dim>
        {
            points_vector<T, dim> values(u_lst.size());
            transform_threshold(
                u_lst.begin(), u_lst.end(),
                values.begin(),
                [this, d](auto u){return this->value(u, d);}
            );
            return values;
        }
        /**
         * @brief Returns curves's start stop values {U1,U2}
         * 
         * @return std::array<T,2> 
         */
        virtual auto bounds() const -> std::array<T, 2> = 0;
        /**
         * @brief False for a curve whose value() does not provide the second derivative
         * (a curve on a surface without second derivatives): Newton's projections then use
         * Gauss-Newton.
         */
        virtual auto has_second_derivatives() const -> bool { return true; }
        auto midPosition() const -> T 
        { 
            auto [ u1, u2 ] = bounds();
            return T(0.5) * ( u1 + u2);
        }
        // virtual auto changeBounds(std::array<T, 2> &) const -> void = 0;
        // virtual auto bounded() const -> bool = 0;

        auto operator()(T u, size_t d = 0)  const -> std::array<T, dim> {return value(u,d);};
        /**
         * @brief Curve's begin
         * 
         * @param d : derivative order
         * @return std::array<T, dim> 
         */
        auto begin(size_t d = 0) const -> std::array<T, dim>
        {
            return this->value(bounds()[0], d);
        }
        /**
         * @brief Curve's end
         * 
         * @param d : derivative order
         * @return std::array<T, dim> 
         */
        auto end(size_t d = 0) const -> std::array<T, dim>
        {
            return this->value(bounds()[1], d);
        }
        /**
         * @brief Curve derivatives of all orders 0..n at u, in a single call.
         *
         * Fills CK[0..n] with C^(k)(u); the caller provides storage for n+1
         * points. The default implementation evaluates each order through
         * value(); B-spline curves override it with a one-pass evaluator that
         * shares a single basis-function pass across all orders (see
         * BSCurveGeneral::derivatives).
         */
        virtual auto derivatives(T u, size_t n, std::array<T, dim>* CK) const -> void
        {
            for (size_t k = 0; k <= n; ++k) CK[k] = value(u, k);
        }
        /**
         * @brief Curve first derivative respectively to the curvilinear abscissa
         *
         * @param u
         * @return std::array<T, dim>
         */
        auto d_dm(T u) const -> std::array<T, dim>
        {
            auto d_du = value(u,1);
            return d_du / norm(d_du);
        }
        /**
         * @brief Curve second derivative respectively to the curvilinear abscissa
         *
         * @param u
         * @return std::array<T, dim>
         */
        auto d_dm2(T u) const -> std::array<T, dim>
        {
            std::array<std::array<T, dim>, 3> CK;
            derivatives(u, 2, CK.data());  // C, C', C'' in one pass on B-splines
            const auto &d_du  = CK[1];
            const auto &d_du2 = CK[2];
            auto N     = sq_norm(d_du);     // |C'|^2
            auto cp_cs = d_du * d_du2;      // C' . C''
            return (d_du2 * N - d_du * cp_cs) / (N * N);
        }
        /**
         * @brief Curve first derivative w.r.t. the curvilinear abscissa, evaluated over a list of parameters
         *
         * @tparam _Container A template template parameter representing the container type.
         * @tparam Args Additional template arguments for the container (e.g., custom allocators).
         * @param u_lst A container of parameters at which to evaluate the derivative.
         * @return points_vector<T, dim>
         */
        template <template<typename ...> class _Container, typename... Args>
        auto d_dms(const _Container<T, Args...> &u_lst) const -> points_vector<T, dim>
        {
            points_vector<T, dim> res(u_lst.size());
            transform_threshold(
                u_lst.begin(), u_lst.end(),
                res.begin(),
                [this](auto u){return this->d_dm(u);}
            );
            return res;
        }
        /**
         * @brief Curve second derivative w.r.t. the curvilinear abscissa, evaluated over a list of parameters
         *
         * @tparam _Container A template template parameter representing the container type.
         * @tparam Args Additional template arguments for the container (e.g., custom allocators).
         * @param u_lst A container of parameters at which to evaluate the derivative.
         * @return points_vector<T, dim>
         */
        template <template<typename ...> class _Container, typename... Args>
        auto d_dm2s(const _Container<T, Args...> &u_lst) const -> points_vector<T, dim>
        {
            points_vector<T, dim> res(u_lst.size());
            transform_threshold(
                u_lst.begin(), u_lst.end(),
                res.begin(),
                [this](auto u){return this->d_dm2(u);}
            );
            return res;
        }
    };

    template<typename T>
    class OutOfBoundsCurveEval : public OutOfBoundsEval<T>
    {
        public:
        explicit OutOfBoundsCurveEval(T v, const std::array<T, 2> &bounds) : OutOfBoundsEval<T>{v, bounds, "Curve eval "} {}
    };

    /**
     * @brief check if curve's menber fullfill bspline definition
     **/ 
    template <typename T>
    auto check_curve(size_t np, const std::vector<T> &knots, size_t p)
    {
        bool ok = true;
        std::vector<size_t> m;
        std::vector<T> k;
        unflat_knots(knots,m,k);
        // needs to remove dulpicate knots, std::greater_equal<> does not support reflexivity
        // Cf. https://stackoverflow.com/questions/43696477/why-does-is-sorted-not-work-correctly-with-greater-equal
        // ok = ok && std::is_sorted(k.begin(), k.end(), std::greater<T>());
        ok = ok && std::is_sorted(k.begin(), k.end());
        if(!ok)
        {
            std::cerr << "check_curve: knots are not ordered\n";
            return ok;
        }
        ok = ok && ((p + 1 + np) == knots.size());
        if(!ok)
        {
            std::cerr << "check_curve: incorrect poles/knots/degree combination\n";
            return ok;
        }
        // A degree-p B-spline needs at least p+1 control points; otherwise the
        // knot vector cannot be a valid (clamped) one. The size equation above is
        // necessary but not sufficient — it passes for e.g. p=3 with 3 poles and
        // 7 knots {0,0,0,1,1,1,1}, which is degenerate.
        ok = ok && (np >= p + 1);
        if(!ok)
        {
            std::cerr << "check_curve: a degree-" << p << " B-spline needs at least "
                      << (p + 1) << " poles (got " << np << ")\n";
        }
        return ok;
    }

    /**
     * @brief Poles of the Bézier decomposition of a clamped B-spline (The NURBS Book,
     * algorithm A5.6): every interior knot raised to the degree at once, in O(n p²) instead of
     * one insertion at a time. The result has n_seg p + 1 poles, the segment s (between the s-th
     * and the (s+1)-th distinct knots) using the poles s p to s p + p. `Pole` is any array of
     * coordinates (homogeneous for a rational curve, or a row of a surface).
     *
     * @return nullopt when the knots are not clamped or an interior knot has a multiplicity above
     * the degree (a discontinuity)
     */
    template <typename T, typename Pole>
    auto bezier_poles(const std::vector<T> &U, const std::vector<Pole> &Pw, size_t p) -> std::optional<std::vector<Pole>>
    {
        if (p < 1 || Pw.size() < p + 1 || U.size() != Pw.size() + p + 1)
            return std::nullopt;
        const size_t n = Pw.size() - 1, m = n + p + 1;
        for (size_t i = 1; i <= p; ++i)
            if (U[i] != U[0] || U[m - i] != U[m])
                return std::nullopt;
        // the interior knots (between the clamped ends): multiplicities at most p
        size_t n_seg = 1;
        for (size_t i = p + 1; i <= n;)
        {
            size_t k = i;
            while (k + 1 <= n && U[k + 1] == U[i])
                ++k;
            if (k - i + 1 > p)
                return std::nullopt;
            ++n_seg;
            i = k + 1;
        }
        std::vector<Pole> out(n_seg * p + 1);
        std::vector<Pole> cur(p + 1), next(p + 1);
        std::vector<T> alphas(p + 1);
        for (size_t i = 0; i <= p; ++i)
            cur[i] = Pw[i];
        size_t a = p, b = p + 1, seg = 0;
        while (b < m)
        {
            const size_t i0 = b;
            while (b < m && U[b + 1] == U[b])
                ++b;
            const size_t mult = b - i0 + 1;
            if (mult < p)
            {
                const T numer = U[b] - U[a];
                for (size_t j = p; j > mult; --j)
                    alphas[j - mult - 1] = numer / (U[a + j] - U[a]);
                const size_t r = p - mult;
                for (size_t j = 1; j <= r; ++j)
                {
                    const size_t save = r - j, s = mult + j;
                    for (size_t k = p; k >= s; --k)
                    {
                        const T alpha = alphas[k - s];
                        for (size_t c = 0; c < cur[k].size(); ++c)
                            cur[k][c] = alpha * cur[k][c] + (T(1) - alpha) * cur[k - 1][c];
                    }
                    if (b < m)
                        next[save] = cur[p];
                }
            }
            for (size_t i = 0; i <= p; ++i)
                out[seg * p + i] = cur[i];
            ++seg;
            if (b < m)
            {
                for (size_t i = p - mult; i <= p; ++i)
                    next[i] = Pw[b - p + i];
                std::swap(cur, next);
                a = b;
                ++b;
            }
        }
        if (seg != n_seg)
            return std::nullopt;
        return out;
    }

// Forward declaration needed for reversed method
    template <typename T, size_t dim>
    class BSCurve;

    template <typename T, size_t dim>
    class BSCurveRational;

    template <std::floating_point T, size_t dim>
    using BSCurveInfo = std::tuple< std::vector<std::array<T, dim>>, std::vector<T>, size_t>;

    /**
     * @brief Géneral BSpline curve class, any kind of precision, space dimension with rational definition capability
     * 
     * @tparam T        : curve precision
     * @tparam dim      : space dimension of curve (aka 1D, 2D, 3D,...)
     * @tparam rational : use last coordinate as weight
     */
    template <typename T, size_t dim, bool rational>
    class BSCurveGeneral : public Curve<T,dim>
    {
        size_t m_deg;
        std::vector<std::array<T, dim + rational>> m_poles;
        std::vector<T> m_knotsFlats;
        std::array<T,2> m_bounds;
    public:
        BSCurveGeneral() = default ;
        BSCurveGeneral( const BSCurveGeneral<T,dim,rational> &bsc ) = default ;
        /**
     * @brief Construct a new BSCurve object, non rational definition
     * 
     * @param poles : array of poles
     * @param knots : array of knots
     * @param mult  : array of knots multiplicity
     * @param deg   : curve's degree
     */
        BSCurveGeneral(const std::vector<std::array<T, dim + rational>> &poles,
                       const std::vector<T> &knots,
                       const std::vector<size_t> &mult,
                       size_t p) : m_poles(poles),
                                     m_deg(p),
                                     m_knotsFlats(flat_knots(knots, mult)),
                                     m_bounds{knots.front(),knots.back()}
        {
            if(!check_curve(poles.size(),m_knotsFlats,p)) throw std::invalid_argument("BSpline Curve constructor error.");
        }
        /**
         * @brief Construct a new BSCurve object, rational definition
         * 
         * @param poles   : array of poles
         * @param weights : array of poles' weights
         * @param knots   : array of knots
         * @param mult    : array of knots multiplicity
         * @param deg     : curve's degree
         */
        BSCurveGeneral(const std::vector<std::array<T, dim>> &poles,
                       const std::vector<T> &weights,
                       const std::vector<T> &knots,
                       const std::vector<size_t> &mult,
                       size_t p) : m_poles(merge_weights(poles, weights)),
                                     m_deg(p),
                                     m_knotsFlats(flat_knots(knots, mult)),
                                     m_bounds{knots.front(),knots.back()}
        {
            if(!check_curve(poles.size(),m_knotsFlats,p)) throw std::invalid_argument("BSpline Curve constructor error.");
        }
        /**
         * @brief Construct a new BSCurve object
         * 
         * @param poles       : array of poles
         * @param knots_flats : flat knots 
         * @param deg         : curve's degree
         */
        BSCurveGeneral(const std::vector<std::array<T, dim + rational>> &poles,
                       const std::vector<T> &knots_flats,
                       size_t p) : m_poles(poles),
                                     m_knotsFlats(knots_flats),
                                     m_deg(p),
                                     m_bounds{knots_flats.front(),knots_flats.back()}
        {
            if(!check_curve(m_poles.size(),m_knotsFlats,p)) throw std::invalid_argument("BSpline Curve constructor error.");
        }
        auto isRational() -> bool
        {
            return rational;
        }
        /**
         * @brief curve's degree
         * 
         * @return size_t 
         */
        auto degree() const -> size_t
        {
            return m_deg;
        }
        /**
         * @brief Curve's order
         * 
         * @return size_t 
         */
        auto order() const -> size_t
        {
            return m_deg+1;
        }
        /**
         * @brief curves's flat knots
         * 
         * @return const std::vector<T>& 
         */
        auto knotsFlats() const -> const std::vector<T> &
        {
            return m_knotsFlats;
        }
        /**
         * @brief returns unflated knots
         * 
         * @return const std::vector<T>& 
         */
        auto knots() const -> const std::vector<T>
        {
            return knots_and_mults(knotsFlats()).first;
        }
        /**
         * @brief return knots multiplicities 
         * 
         * @return const std::vector<T>& 
         */
        auto mults() const -> const std::vector<size_t>
        {
            return knots_and_mults(knotsFlats()).second;
        }
        /**
         * Retrieves essential information about the B-spline curve.
         * 
         * @return BSCurveInfo<T, dim> A tuple containing three elements:
         *         1. Vector of control points (poles) of the curve. Each control point is 
         *            represented as an std::array of type T and size 'dim', indicating the 
         *            dimensionality of the curve.
         *         2. The flattened knot vector as std::vector<T>. This vector represents 
         *            the sequence of knot values along the curve.
         *         3. An unsigned integer representing the degree of the B-spline curve.
         *
         * Example Usage:
         *     auto curve = BSCurve<...>(...); // Create a B-spline curve
         *     auto curveInfo = curve.info();  // Retrieve curve information
         *     auto poles = std::get<0>(curveInfo); // Access control points
         *     auto knots = std::get<1>(curveInfo); // Access flattened knot vector
         *     auto degree = std::get<2>(curveInfo); // Access degree
         *     auto [poles, knots, degree]
         */
        auto info() const -> BSCurveInfo<T, dim+rational>
        {
            return std::make_tuple(
                this->poles(), this->knotsFlats(), this->degree()
            );
        }
        /**
         * @brief Insert knot with the given multiplicity
         * 
         * @param u : knot value
         * @param m : knot's multiplicity
         */
        auto insertKnot(T u, size_t m = 1) //Fail safe, i.e. if fails, curve stays in previous state
        {
            return insert_knots(u, m_deg, m, m_knotsFlats, m_poles);
        }
        /**
         * @brief Insert knots up to the given multiplicities
         * 
         * @param km vector of knot/multiplicity pair
         */
        auto insertKnots(std::vector<std::pair<T,size_t>> &km) -> void
        {
            std::for_each(km.begin(), km.end(), [&](const auto km_) {
                auto m = multiplicity(m_knotsFlats, km_.first); // TODO: improve efficiency
                if (m < km_.second)
                    insertKnot(km_.first, km_.second - m);
            });
        }

        /**
         * @brief Try to remove m times the given knot
         * 
         * @param u   : knot value
         * @param tol : tolerance on curve
         * @param m   : knot removal occurrences
         */
        auto removeKnot(T u, T tol, size_t m = 1) -> void //Fail safe, i.e. if fails, curve stays in previous state
        {
            remove_knot(u, m_deg, m, m_knotsFlats, m_poles, tol);
        }
        /**
         * @brief Curve's poles
         * 
         * @return const std::vector<std::array<T, dim>>& 
         */
        auto poles() const -> const std::vector<std::array<T, dim + rational>> &
        {
            return m_poles;
        }
        constexpr auto poles_begin() const noexcept { return m_poles.begin();}
        constexpr auto poles_end()   const noexcept { return m_poles.end();}
        /**
         * @brief Copy Poles, throw std::length_error is thrown if lengths are not the same
         * 
         * @param poles 
         */
        auto copyPoles(const std::vector<std::array<T, dim + rational>> &poles) ->void
        {
            if (poles.size() != m_poles.size())
            {
                throw std::length_error("BSCurveGeneral: wrong pole vector length.");
            }
            m_poles = poles;
        }
        /**
         * @brief Move pole vector, , throw std::length_error is thrown if lengths are not the same
         * 
         * @param poles 
         */
        auto movePoles(std::vector<std::array<T, dim + rational>> &poles) ->void
        {
            if (poles.size() != m_poles.size())
            {
                throw std::length_error("BSCurveGeneral: wrong pole vector length.");
            }
            m_poles = std::move(poles);
        }
        /**
        //  * @brief Access specific pole with bond check (can throw std::out_of_range)
         * 
         * @param id : pole index
         * @return const std::array<T,dim + rational>& 
        **/
        auto pole(size_t id) const -> const std::array<T,dim + rational>&
        {
            if(id>=m_poles.size())
            {
                throw std::out_of_range("BSCurveGeneral::pole(size_t id) out of bounds index.");
            }
            return m_poles[id];
        }
        /**
        //  * @brief Access specific pole with bond check (can throw std::out_of_range)
         * 
         * @param id : pole index
         * @return const std::array<T,dim + rational>& 
        **/
        auto pole(size_t id) -> std::array<T,dim + rational>&
        {
            // return const_cast<std::array<T,dim + rational>&>(std::as_const(*this).pole(id));
            if(id>=m_poles.size())
            {
                throw std::out_of_range("BSCurveGeneral::pole(size_t id) out of bounds index.");
            }
            return m_poles[id];
        }
        /**
         * @brief Replace curve's knots
         * 
         * @param flatKnots 
         */
        auto copyKnots(const std::vector<T> &flatKnots) -> void
        {
            if(flatKnots.size()!=m_knotsFlats.size())
                throw std::length_error("BSCurveGeneral: wrong knot vector length.");

            std::copy(flatKnots.begin(),flatKnots.end(),m_knotsFlats.begin());
            m_bounds = {flatKnots.front(),flatKnots.back()};
        }

        /**
         * @brief Reverse curve orientation
         * 
         */
        auto reverse() -> void
        {
            std::reverse(m_poles.begin(), m_poles.end());
            const auto k1 = m_knotsFlats.front();
            const auto k2 = m_knotsFlats.back();
            // k1 + k2 - k, taken from the nearer end: the ends exactly (rounded,
            // k1 + k2 - k2 could fall short of the bounds, and an IGES writer then
            // refuses the curve), and every knot within [k1, k2], in order (a knot an
            // ulp off an end, mirrored as k1 + k2 - k, could pass the other end).
            auto mirror = [&](const T k_) { return k_ - k1 <= k2 - k_ ? k2 - (k_ - k1) : k1 + (k2 - k_); };
            std::reverse(m_knotsFlats.begin(), m_knotsFlats.end());
            std::transform(m_knotsFlats.begin(), m_knotsFlats.end(), m_knotsFlats.begin(), mirror);
            m_bounds = {mirror(m_bounds[1]), mirror(m_bounds[0])};
        }

        /**
         * @brief Return curve with reversed orientation
         * 
         */
        auto reversed() const
        {
            using crvType = typename std::conditional<rational, BSCurveRational<T,dim>, BSCurve<T,dim>>::type;
            crvType cpy{*this};
            cpy.reverse();
            return cpy;
        }

        /**
         * @brief Permanently trim curve between u1 and u2 by inserting knots and dropping useless ones
         * 
         * With permanently false, only the bounds change. The bounds are [u1, u2] in increasing order.
         *
         * @throw std::invalid_argument, permanently or not, when nothing is left (`trim_leaves_nothing`: [u1, u2]
         * shorter than knot_eps at the scale of the knots once its ends are snapped onto them, or off the
         * curve): the curve is left unchanged
         * 
         * @param u1 
         * @param u2 
         */
        auto trim(T u1, T u2, bool permanently=true) -> void
        {
            if (trim_leaves_nothing(m_knotsFlats, u1, u2))
                throw std::invalid_argument("BSCurve::trim: the interval is shorter than knot_eps at the scale of the knots, nothing is left of the curve");
            if (permanently)
            {
                gbs::trim(m_deg, m_knotsFlats, m_poles, u1, u2);
            }
            m_bounds = {std::min(u1, u2), std::max(u1, u2)};
        }
        /**
         * @brief Change parametrization to fit between k1 and k2
         * 
         * @param k1 
         * @param k2 
         */
        auto changeBounds(T k1, T k2) -> void
        {
            change_bounds(k1,k2,m_knotsFlats);
            m_bounds = {k1,k2};
        }
        /**
         * @brief Change parametrization to fit between b[0] and b[1]
         * 
         * @param b 
         */
        auto changeBounds(const std::array<T,2> &b) -> void
        {
            m_bounds = b;
            change_bounds(b[0],b[1],m_knotsFlats);
        }

        virtual auto bounds() const -> std::array<T,2> override
        {
            // return {m_knotsFlats.front(),m_knotsFlats.back()};
               return {m_bounds[0],m_bounds[1]};
        }

        auto increaseDegree(size_t step = 1) -> void
        {
            increase_degree(m_knotsFlats, m_poles, m_deg, step);
            m_deg+=step;
        }

        /**
         * @brief Reduces the degree by one if the curve is reducible within tol
         * (NURBS Book A5.11, see reduce_degree_rows). Non-rational curves only.
         *
         * @param tol Maximal allowed deviation
         * @return (success, error bound); the curve is unchanged on failure
         */
        auto reduceDegree(T tol) -> std::pair<bool, T> requires(!rational)
        {
            auto res = reduce_degree(m_knotsFlats, m_poles, m_deg, tol);
            if (res.first)
                m_deg--;
            return res;
        }

    };

    template <typename T, size_t dim>
    class BSCurve : public BSCurveGeneral<T, dim, false>
    {
        using BSCurveGeneral<T, dim, false>::BSCurveGeneral;
    public:
        BSCurve(const BSCurveGeneral<T, dim, false> &bsc) : BSCurveGeneral<T, dim, false>(bsc.poles(), bsc.knotsFlats(), bsc.degree()) {}
        virtual auto value(T u, size_t d = 0) const -> std::array<T, dim> override
        {
            if (const auto w = onto_parameter_bounds(u, this->bounds()[0], this->bounds()[1]))
                u = *w;
            else
                throw OutOfBoundsCurveEval(u,this->bounds());
            return eval_value_decasteljau(u, this->knotsFlats(), this->poles(), this->degree(), d);
        }

        virtual auto derivatives(T u, size_t n, std::array<T, dim>* CK) const -> void override
        {
            if (const auto w = onto_parameter_bounds(u, this->bounds()[0], this->bounds()[1]))
                u = *w;
            else
                throw OutOfBoundsCurveEval(u,this->bounds());
            eval_ders_decasteljau(u, this->knotsFlats(), this->poles(), this->degree(), n, CK);
        }

    };

    template <typename T, size_t dim>
    auto poles_projected(const points_vector<T,dim+1> &poles)  -> points_vector<T,dim>
    {
        points_vector<T,dim> poles_(poles.size());
        std::transform(poles.begin(),poles.end(),poles_.begin(),
        [](const auto &p){return weight_projection(p);});
        return poles_;
    }

    template <typename T, size_t dim>
    class BSCurveRational : public BSCurveGeneral<T, dim, true>
    {
        using  BSCurveGeneral<T, dim, true>::BSCurveGeneral;
    public:
        BSCurveRational(const BSCurveGeneral<T, dim, true> &bsc) : BSCurveGeneral<T, dim, true>(bsc.poles(), bsc.knotsFlats(), bsc.degree()) {}
        BSCurveRational(const std::vector<std::array<T, dim>> &poles,
                        const std::vector<T> &knots_flats,
                        size_t deg) : BSCurveGeneral<T, dim, true>(add_weights_coord(poles), knots_flats, deg) {}
        BSCurveRational(const std::vector<std::array<T, dim>> &poles,
                        const std::vector<T> &knots_flats,
                        const std::vector<T> &weights,
                        size_t deg) : BSCurveGeneral<T, dim, true>(add_weights_coord(poles,weights), knots_flats, deg) {}
        BSCurveRational(const std::vector<std::array<T, dim>> &poles,
                        const std::vector<T> &knots,
                        const std::vector<size_t> &mults,
                        const std::vector<T> &weights,
                        size_t deg) : BSCurveGeneral<T, dim, true>(add_weights_coord(poles,weights), flat_knots(knots, mults) , deg) {}
        BSCurveRational(const BSCurve<T,dim> &crv) : BSCurveGeneral<T, dim, true>(
            add_weights_coord(crv.poles()), crv.knotsFlats(), crv.degree()) {}
        virtual auto value(T u, size_t d = 0) const -> std::array<T, dim> override
        {            
            if (const auto w = onto_parameter_bounds(u, this->bounds()[0], this->bounds()[1]))
                u = *w;
            else
                throw OutOfBoundsCurveEval(u,this->bounds());
            if (d == 0)
                return eval_rational_value_simple<T,dim>(u,this->knotsFlats(),this->poles(),this->degree(),0);
            // Derivative: all orders 0..d in one pass (A4.2), order d taken. The
            // per-order recursion of eval_rational_value_simple cost 2^d evaluations.
            if (d <= bspline_stack_max_degree)
            {
                std::array<std::array<T, dim>, bspline_stack_max_degree + 1> CK;
                eval_rational_ders<T,dim>(u,this->knotsFlats(),this->poles(),this->degree(),d,CK.data());
                return CK[d];
            }
            std::vector<std::array<T, dim>> CK(d + 1);
            eval_rational_ders<T,dim>(u,this->knotsFlats(),this->poles(),this->degree(),d,CK.data());
            return CK[d];
        }
        virtual auto derivatives(T u, size_t n, std::array<T, dim>* CK) const -> void override
        {
            if (const auto w = onto_parameter_bounds(u, this->bounds()[0], this->bounds()[1]))
                u = *w;
            else
                throw OutOfBoundsCurveEval(u,this->bounds());
            eval_rational_ders<T,dim>(u,this->knotsFlats(),this->poles(),this->degree(),n,CK);
        }
        auto polesProjected() const -> points_vector<T,dim>
        {
            return poles_projected<T,dim>(this->poles());
        }

        auto weights() const -> std::vector<T>
        {
            std::vector<T> weights_(this->poles().size());
            std::transform(this->poles().begin(),this->poles().end(),weights_.begin(),
            [](const auto &p){return p.back();});
            return weights_;
        }

    };

    template< typename T>
    class BSCfunction
    {
        BSCurve<T,1> crv_;
        public:
        BSCfunction(const BSCfunction<T> &func) : crv_{func.basisCurve()} 
        {}
        BSCfunction(const BSCurve<T,1> &crv) : crv_{crv} 
        {}
        BSCfunction(const std::vector<std::array<T, 1>> &poles, const std::vector<T> &knots_flats, size_t deg) : crv_{poles,knots_flats,deg}
        {}
        BSCfunction(const std::vector<T> &poles, const std::vector<T> &knots_flats, size_t deg) : crv_{poles_array(poles),knots_flats,deg}
        {}
        BSCfunction(const std::vector<T> &poles, const std::vector<T> &knots, const std::vector<size_t> mults, size_t deg) : crv_{poles_array(poles), knots, mults, deg}
        {}
        BSCfunction() = default;
        auto operator()(T u, size_t d = 0)  const -> T
        {
            return value(u,d);
        }
        auto value(T u, size_t d = 0)  const -> T
        {
            return crv_.value(u,d)[0];
        }
        auto bounds() const ->  std::array<T, 2> {return crv_.bounds();}
        /**
         * @brief Change parametrization to fit between k1 and k2
         * 
         * @param k1 
         * @param k2 
         */
        auto changeBounds(T k1, T k2) -> void { crv_.changeBounds(k1,k2);}
        /**
         * @brief Change parametrization to fit between b[0] and b[1]
         * 
         * @param b 
         */
        auto changeBounds(const std::array<T,2> &b) -> void {crv_.changeBounds(b);}
        auto begin() const ->  T {return crv_.begin()[0];}
        auto end() const ->  T {return crv_.end()[0];}
        auto basisCurve() const -> const BSCurve<T,1> & {return crv_;}
        static auto poles_array(const std::vector<T> &poles) -> std::vector<std::array<T, 1>>
        {
            std::vector<std::array<T, 1>> arr(poles.size());
            std::transform(
                poles.begin(),
                poles.end(),
                arr.begin(),
                [](const auto &pole){return std::array<T, 1>{pole};}
            );
            return arr;
        }
    };

    using BSCurve2d_f = BSCurve<float,2>;
    using BSCurve3d_f = BSCurve<float,3>;
    using BSCurve2d_d = BSCurve<double,2>;
    using BSCurve3d_d = BSCurve<double,3>;
    using BSCurveRational2d_f = BSCurveRational<float,2>;
    using BSCurveRational3d_f = BSCurveRational<float,3>;
    using BSCurveRational2d_d = BSCurveRational<double,2>;
    using BSCurveRational3d_d = BSCurveRational<double,3>;
} // namespace gbs