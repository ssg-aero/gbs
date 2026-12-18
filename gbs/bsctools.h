#pragma once
#include <gbs/bscurve.h>
#include <gbs/bscanalysis.h>
#include <gbs/bscinterp.h>
#ifdef GBS_USE_MODULES
    import vecop;
#else
    #include "vecop.ixx"
#endif
#include <gbs/transform.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <format>
#include <initializer_list>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
namespace gbs

{
    /**
     * @brief The polar form (blossom) of the polynomial that the B-spline of poles `poles`, knots
     * `knots` and degree q follows on its span [knots[span], knots[span + 1]], at the q values `t`:
     * the function of q values, symmetric and affine in each, equal to that polynomial where the q
     * values are equal. de Boor's algorithm, with t[r - 1] at its level r (Ramshaw).
     *
     * Each pole i of a B-spline is the blossom, at the knots i + 1 .. i + q, of the polynomial of
     * any span of its support: the poles of that polynomial on other knots are its blossoms at
     * them (knots moved, inserted, a span continued past an end), `std::span(k).subspan(i + 1, q)`
     * for the knots k. The values t may lie anywhere, outside the span the polynomial is
     * continued. Of a rational B-spline, pass its homogeneous poles (`poles()`, the weight last):
     * the blossom is homogeneous. No allocation up to degree 15.
     * @throw std::invalid_argument `knots` not of poles + q + 1 values, `span` not within
     * [q, poles - 1] or empty, the knots it reads (span - q + 1 .. span + q) decreasing or not a
     * number, `t` not of q values
     */
    template <typename T, size_t d>
    auto blossom(const std::vector<std::array<T, d>> &poles, std::span<const std::type_identity_t<T>> knots, size_t degree,
                 size_t span, std::span<const std::type_identity_t<T>> t) -> std::array<T, d>
    {
        const size_t q = degree, n = poles.size();
        if (knots.size() != n + q + 1)
            throw std::invalid_argument("blossom: the knots must be poles + degree + 1.");
        if (span < q || span >= n || !(knots[span] < knots[span + 1]))
            throw std::invalid_argument("blossom: the span must be a non-empty span within [degree, poles - 1].");
        // the knots read, in order: each difference divided by below then spans
        // [knots[span], knots[span + 1]], never 0
        const auto read = knots.subspan(span - q + 1, 2 * q);
        if (std::ranges::adjacent_find(read, [](T a, T b) { return !(a <= b); }) != read.end())
            throw std::invalid_argument("blossom: the knots must not decrease.");
        if (t.size() != q)
            throw std::invalid_argument("blossom: as many values as the degree.");
        // the q + 1 poles of the span, worked on in place: on the stack up to degree 15
        constexpr size_t on_stack = 16;
        std::array<std::array<T, d>, on_stack> local;
        std::vector<std::array<T, d>> on_heap(q < on_stack ? 0 : q + 1);
        const std::span<std::array<T, d>> b = q < on_stack ? std::span(local).first(q + 1) : std::span(on_heap);
        std::copy_n(poles.begin() + std::ptrdiff_t(span - q), q + 1, b.begin());
        for (size_t r = 1; r <= q; ++r)
            for (size_t j = q; j >= r; --j)
            {
                const size_t i = span - q + j;
                const T a = (t[r - 1] - knots[i]) / (knots[i + q + 1 - r] - knots[i]);
                for (size_t c = 0; c < d; ++c)
                    b[j][c] = (T(1) - a) * b[j - 1][c] + a * b[j][c];
            }
        return b[q];
    }

    /// `blossom` at values written as a list: `blossom(poles, knots, 3, span, {u, u, u})`.
    template <typename T, size_t d>
    auto blossom(const std::vector<std::array<T, d>> &poles, std::span<const std::type_identity_t<T>> knots, size_t degree,
                 size_t span, std::initializer_list<std::type_identity_t<T>> t) -> std::array<T, d>
    {
        return blossom(poles, knots, degree, span, std::span<const T>(t.begin(), t.size()));
    }

    /**
     * @brief The blossom of the polynomial of the span [k[span], k[span + 1]] of `crv` (k its flat
     * knots) at the degree values `t`; homogeneous (the weight last) for a rational curve.
     * @throw std::invalid_argument as `blossom` of the poles
     */
    template <typename T, size_t dim, bool rational>
    auto blossom(const BSCurveGeneral<T, dim, rational> &crv, size_t span, std::span<const std::type_identity_t<T>> t)
        -> std::array<T, dim + rational>
    {
        return blossom(crv.poles(), crv.knotsFlats(), crv.degree(), span, t);
    }

    /// `blossom` of a curve at values written as a list: `blossom(crv, span, {u, u, u})`.
    template <typename T, size_t dim, bool rational>
    auto blossom(const BSCurveGeneral<T, dim, rational> &crv, size_t span, std::initializer_list<std::type_identity_t<T>> t)
        -> std::array<T, dim + rational>
    {
        return blossom(crv, span, std::span<const T>(t.begin(), t.size()));
    }

    namespace bsc_detail
    {
        /// The clamped knots `k` (degree q) with those of their end (`at_end`) or of their start moved to `e`.
        template <typename T>
        auto moved_end(std::vector<T> k, size_t q, bool at_end, T e) -> std::vector<T>
        {
            if (at_end)
                std::fill(k.end() - std::ptrdiff_t(q + 1), k.end(), e);
            else
                std::fill(k.begin(), k.begin() + std::ptrdiff_t(q + 1), e);
            return k;
        }

        /// The poles `p` of the clamped B-spline (p, k, q) made those of the same curve on the knots
        /// `moved` (`moved_end`): the q poles next to that end become the blossom of the polynomial
        /// of the end span at the moved knots, the others are kept. The curve is unchanged within its
        /// bounds, and its end span goes on as the same polynomial: no knot is inserted.
        template <typename T, size_t d>
        void continued_end(std::vector<std::array<T, d>> &p, const std::vector<T> &k, const std::vector<T> &moved,
                           size_t q, bool at_end)
        {
            const size_t n = p.size();
            const size_t s = at_end ? n - 1 : q;         // the end span [k[s], k[s + 1]]
            const size_t first = at_end ? n - q : 0;     // the poles [first, first + q) that change
            std::vector<std::array<T, d>> changed(q);
            for (size_t i = first; i < first + q; ++i) // pole i is the blossom at the knots i + 1 .. i + q
                changed[i - first] = gbs::blossom(p, k, q, s, std::span(moved).subspan(i + 1, q));
            std::ranges::copy(changed, p.begin() + std::ptrdiff_t(first));
        }
    } // namespace bsc_detail

    /**
     * @brief `crv` gone on past its ends by the parameter `dt`: before its start by dt[0], after its
     * end by dt[1] (a dt <= 0 leaves that end). Each end span goes on as the same polynomial: its end
     * knots are moved and the q poles next to them made the blossom of that polynomial at the moved
     * knots, the other poles and knots kept, no knot inserted. The curve is unchanged within its
     * bounds; a rational one is continued in its homogeneous poles. The curve counterpart of
     * `extrapolated_v` (`gbs/bsstools.h`).
     * @throw std::invalid_argument a dt not finite, knots not clamped, an end continued whose span is
     * empty (its knot of multiplicity beyond degree + 1)
     */
    template <typename T, size_t dim, bool rational>
    auto extrapolated(const BSCurveGeneral<T, dim, rational> &crv, const std::array<T, 2> &dt)
        -> std::conditional_t<rational, BSCurveRational<T, dim>, BSCurve<T, dim>>
    {
        if (!std::isfinite(dt[0]) || !std::isfinite(dt[1]))
            throw std::invalid_argument("extrapolated: the parameters must be finite.");
        const size_t q = crv.degree(), n = crv.poles().size();
        const auto &k0 = crv.knotsFlats();
        const auto clamped = [&](auto first) { return std::all_of(first, first + std::ptrdiff_t(q + 1), [&](T k) { return k == *first; }); };
        if (k0.size() < 2 * (q + 1) || !clamped(k0.begin()) || !clamped(k0.end() - std::ptrdiff_t(q + 1)))
            throw std::invalid_argument("extrapolated: the knots must be clamped.");
        const bool after = dt[1] > T(0), before = dt[0] > T(0);
        if ((before && !(k0[q] < k0[q + 1])) || (after && !(k0[n - 1] < k0[n])))
            throw std::invalid_argument("extrapolated: an end continued must have a span, its knot of multiplicity degree + 1.");
        auto poles = crv.poles();
        const auto k1 = after ? bsc_detail::moved_end(k0, q, true, k0.back() + dt[1]) : k0;
        if (after)
            bsc_detail::continued_end(poles, k0, k1, q, true);
        const auto k2 = before ? bsc_detail::moved_end(k1, q, false, k1.front() - dt[0]) : k1;
        if (before)
            bsc_detail::continued_end(poles, k1, k2, q, false);
        return std::conditional_t<rational, BSCurveRational<T, dim>, BSCurve<T, dim>>(poles, k2, q);
    }


    ///
    ///@brief Search in container if at least one curve pointer has a rational definition
    ///
    ///@tparam Ptr_Container 
    ///@param p_crv_lst 
    ///@return auto 
    ///
    template <typename T, size_t  dim>
    auto has_nurbs(const std::list<Curve<T, dim>*> &p_crv_lst)
    {
        return 
        std::find_if(
            p_crv_lst.begin(),
            p_crv_lst.end(),
            [](const auto p_c){
                auto p_nurbs = dynamic_cast<BSCurveRational<T,dim>*>(p_c);
                return  p_nurbs != nullptr;
                }
        )
        != p_crv_lst.end();
    }
    /**
     * Converts a given curve to a B-spline curve (BSCurve).
     * 
     * This function takes a shared pointer to a Curve and attempts to convert it
     * into a B-spline curve representation. If the provided curve is already a 
     * BSCurve, it is returned as-is. Otherwise, it is approximated to a BSCurve
     * using the provided deviation, degree of approximation, and mode for knot calculation.
     * 
     * @param crv A shared pointer to the Curve to be converted.
     * @param dev The deviation of the sampling of the curve (default: bs_conversion_dev), not the
     * tolerance of the fit: the fit through the samples stops at approx_dev_max (max) and
     * approx_dev_avg (mean), absolute; the result is parametrized by the chord length of the samples.
     * @param np The number of points to be used in the approximation (default: 100).
     * @param deg_approx The degree of the B-spline curve to be used in the approximation (default: 5).
     * @param mode The method to be used for knot calculation (default: CHORD_LENGTH).
     * @return A shared pointer to the resulting BSCurve.
     */
    template <typename T, size_t dim>
    auto to_bs_curve(const std::shared_ptr < Curve<T, dim> > &crv, T dev = bs_conversion_dev<T>, size_t np = bs_conversion_np, size_t deg_approx = bs_conversion_degree, KnotsCalcMode mode = KnotsCalcMode::CHORD_LENGTH) -> std::shared_ptr < BSCurve<T, dim> >
    {
        auto p_bs = std::dynamic_pointer_cast<const BSCurve<T, dim> >(crv);
        if (p_bs)
        {
            return std::make_shared<BSCurve<T, dim>>( BSCurve<T, dim>{*p_bs} );
        }
        else
        {
            return std::make_shared<BSCurve<T, dim>>( approx<T, dim>(*crv, dev, deg_approx, mode, np) );
        }
    }
    /**
     * @brief check if curve's menber fullfill bspline definition
     **/ 
    template <typename T, size_t dim,bool rational>
    auto check_curve(const BSCurveGeneral<T, dim,rational> &crv)
    {
        return check_curve(crv.poles().size(),crv.knotsFlats(),crv.degree());
    }
    /**
     * Extracts essential information from a range of B-spline curves or shared pointers to B-spline curves.
     *
     * This function iterates over a range of B-spline curves or shared pointers to B-spline curves, either rational or non-rational,
     * and extracts information from each curve into a `BSCurveInfo` object. The function handles both direct objects and shared pointers,
     * making it versatile for different use cases.
     *
     * @tparam T Floating point type used for the curve coordinates and knots.
     * @tparam dim Dimensionality of the control points (poles).
     * @tparam InputIt Iterator type, which must point to either `BSCurve<T, dim>`, `BSCurveRational<T, dim>`,
     *                 `std::shared_ptr<BSCurve<T, dim>>`, or `std::shared_ptr<BSCurveRational<T, dim>>`.
     * @param first The beginning of the range of B-spline curve elements or shared pointers to them.
     * @param last The end of the range of B-spline curve elements or shared pointers to them.
     * @return A vector of `BSCurveInfo<T, dim + (rational ? 1 : 0)>` containing the extracted information for each curve in the range.
     */
    template <std::floating_point T, size_t dim, typename InputIt>
    auto get_bs_curves_info(InputIt first, InputIt last)
    {
        static_assert(
            std::is_same_v<typename std::iterator_traits<InputIt>::value_type, BSCurve<T, dim>> ||
            std::is_same_v<typename std::iterator_traits<InputIt>::value_type, BSCurveRational<T, dim>> ||
            std::is_same_v<typename std::iterator_traits<InputIt>::value_type, std::shared_ptr<BSCurve<T, dim>>> ||
            std::is_same_v<typename std::iterator_traits<InputIt>::value_type, std::shared_ptr<BSCurveRational<T, dim>>> ||
            std::is_same_v<typename std::iterator_traits<InputIt>::value_type, std::shared_ptr<BSCurveGeneral<T, dim, false>>>, // Include this check
            "Iterator must point to elements of type BSCurve<T, dim>, BSCurveRational<T, dim>, or their shared_ptr versions"
        );
        // Determine if the curves are rational or not
        constexpr bool rational = std::is_same_v<typename std::iterator_traits<InputIt>::value_type, BSCurveRational<T, dim>>;
        // Determine we are dealing with pointers or not
        constexpr bool isPointer = std::is_pointer_v<typename std::iterator_traits<InputIt>::value_type> ||
                                    std::is_same_v<typename std::iterator_traits<InputIt>::value_type, std::shared_ptr<BSCurve<T, dim>>> ||
                                    std::is_same_v<typename std::iterator_traits<InputIt>::value_type, std::shared_ptr<BSCurveRational<T, dim>>> ||
                                    std::is_same_v<typename std::iterator_traits<InputIt>::value_type, std::shared_ptr<BSCurveGeneral<T, dim, false>>>;

        // Adjust the dimensionality based on whether the curves are rational
        std::vector<BSCurveInfo<T, dim + (rational ? 1 : 0)>> curves_info(std::distance(first, last));
        // Extract information
        auto curve_info_extractor = [](const auto& curve) {
            if constexpr (isPointer) {
                return curve->info();
            } else {
                return curve.info();
            }
        };

        std::transform(
            first, last,
            curves_info.begin(),
            curve_info_extractor
        );

        return curves_info;
    }

    /**
     * Unifies the degree of NURBS curves to the maximum degree found among them.
     * 
     * This function iterates over a collection of NURBS curves, each described by a tuple
     * containing its control points (poles), knot vector, and degree. It identifies the maximum
     * degree present among these curves and then increases the degree of each curve to match this
     * maximum degree.
     * 
     * @tparam T The floating point type of the curve coordinates and knots.
     * @tparam dim The dimensionality of the control points (poles).
     * @param curves_info A reference to a vector of tuples. Each tuple represents a NURBS curve
     *                    with its control points (poles), knot vector, and degree.
     */
    template <std::floating_point T, size_t dim>
    auto unify_degree(std::vector<BSCurveInfo<T, dim>> &curves_info) -> void
    {
        // Find the maximum degree among all curves
        auto max_degree_it = std::max_element(
            curves_info.begin(),
            curves_info.end(),
            [](const auto &C1, const auto &C2) {
                return std::get<2>(C1) < std::get<2>(C2);
            }
        );

        auto max_degree = std::get<2>(*max_degree_it);

        // Increase the degree of each curve to the maximum
        std::for_each(
            curves_info.begin(),
            curves_info.end(),
            [max_degree](auto &C) {
                auto &[poles, flat_knots, degree] = C;
                increase_degree(flat_knots, poles, degree, max_degree-degree);
                degree = max_degree;
            });
    }

    /**
     * Unifies the knots of NURBS curves by ensuring each curve has the same set of knots.
     *
     * This function iterates over the input knot-multiplicity pairs (km_in) and inserts
     * knots into the output knot vector (k_out) and control points (poles_out) as needed
     * to match the multiplicities. It also updates the output knot-multiplicity pairs (km_out).
     *
     * @tparam T Floating point type of the knots.
     * @tparam dim Dimensionality of the control points (poles).
     * @param km_out Reference to the vector of knot-multiplicity pairs for the output curve.
     * @param k_out Reference to the vector of knots for the output curve.
     * @param poles_out Reference to the vector of control points for the output curve.
     * @param degree Degree of the NURBS curve.
     * @param km_in Const reference to the vector of knot-multiplicity pairs for the input curve.
     */
    namespace bsc_detail
    {
        /// The knot u of a curve, there `have` times (0 if absent, the exact value otherwise),
        /// brought to the multiplicity `want`. Up to the degree by knot insertion; the multiplicity
        /// degree + 1, a curve in two pieces, by repeating the pole the curve passes through at u,
        /// which insert_knots does not do. Only inside the knots: an end knot is left to
        /// insert_knots, which stops at the degree.
        template <std::floating_point T, size_t dim>
        void raise_knot_multiplicity(T u, size_t degree, size_t have, size_t want, std::vector<T> &k, std::vector<std::array<T, dim>> &poles)
        {
            if (want > degree + 1)
                throw std::invalid_argument("unify_knots: knot multiplicity above degree + 1");
            if (want <= have)
                return;
            if (have < degree)
                insert_knots(u, degree, std::min(want, degree) - have, k, poles);
            if (want == degree + 1 && u > k.front() && u < k.back())
            {
                // u is now degree times in k, from the index j: the curve passes through poles[j - 1].
                // `have` counts the knots within knot_eps of u (unflat_knots), u being the first of
                // them: when some are a few ulps after u, the degree knots from j are not all equal
                // and the curve passes within as little of poles[j - 1]; the count of knots stays
                // that of the other curve, whose knots unify_knots then gives to this one.
                const auto j = std::distance(k.begin(), std::ranges::lower_bound(k, u));
                const auto pole = poles[size_t(j) - 1];
                poles.insert(std::next(poles.begin(), j), pole);
                k.insert(std::next(k.begin(), j), u);
            }
        }
    } // namespace bsc_detail

    template <std::floating_point T, size_t dim>
    void unify_knots(std::vector<std::pair<T, size_t>> &km_out, std::vector<T> &k_out, std::vector<std::array<T, dim>> &poles_out, size_t degree, const std::vector<std::pair<T, size_t>> &km_in, T tol = knot_eps<T>)
    {
        for (auto [u, m] : km_in) // Insert current curve knots if requierd to the first one
        {
            // Find if the knot 'u' is already present in the output knots
            auto it = std::ranges::find_if(
                km_out,
                [u, tol](const auto &km0_)
                { return std::abs(km0_.first - u) < tol; });
            if (it != km_out.end()) // Current knot is present in the first curve
            {
                if(m>it->second)
                {
                    // at the value already there: u, within tol of it but not equal, would be
                    // another knot a few ulps away
                    bsc_detail::raise_knot_multiplicity(it->first, degree, it->second, m, k_out, poles_out);
                    it->second = m;
                }
            }
            else
            {
                bsc_detail::raise_knot_multiplicity(u, degree, size_t{0}, m, k_out, poles_out);
                // Insert the knot and its multiplicity into the output knot-multiplicity pairs
                // TODO use ranges
                //    auto it_ = std::ranges::lower_bound(km_out, u, [](const auto &kmi1, auto value)
                //                                 { return kmi1.first < value; });
                auto it_ = std::lower_bound(km_out.begin(), km_out.end(), u, [](const auto &kmi1, auto value)
                                            { return kmi1.first < value; });
                km_out.insert(it_, std::make_pair(u, m));
            }
        }
    }

    /**
     * Unifies the knot vectors of a set of NURBS curves.
     *
     * This function takes a set of NURBS curves and modifies them so that they all share the same knot vector.
     * Each curve in the set is represented as a tuple containing its control points (poles), knot vector, 
     * and degree. The function first adjusts the bounds of the knot vectors of all curves to match those of
     * the first curve. It then unifies the knot vectors by ensuring each curve has the same set of knots 
     * with the same multiplicities.
     *
     * @tparam T Floating point type of the knots.
     * @tparam dim Dimensionality of the control points (poles).
     * @param curves_info A reference to a vector of tuples, where each tuple represents a NURBS curve
     *                    with its control points (std::vector<std::array<T, dim>>), 
     *                    knot vector (std::vector<T>), and degree (size_t).
     */
    template <std::floating_point T, size_t dim>
    auto unify_knots(std::vector<BSCurveInfo<T, dim>> &curves_info) -> void
    {
        // Extract the first curve's info to use as a reference
        auto &[poles0, k0, degree0] = curves_info.front();

        // Determine the start and end of the knot vector
        auto k_start = k0.front();
        auto k_end = k0.back();

        // Convert the first curve's knot vector to a multiplicity format
        auto km0 = unflat_knots(k0);

        // Knots the same within a tolerance relative to the magnitude of the parameters: the bounds
        // of each curve changed to those of the first round its knots by a few ulps of their
        // magnitude, beyond knot_eps once the parameters reach a few units (a knot then inserted twice)
        const T tol = knot_eps<T> * std::max({T(1), std::abs(k_start), std::abs(k_end)});

        // Adjust bounds and unify knots for each curve with the first curve
        std::for_each(
            std::next(curves_info.begin()),
            curves_info.end(),
            [k_start, k_end, degree0, tol, &k0, &km0, &poles0](auto &C_)
            {
                auto &k = std::get<1>(C_);
                change_bounds(k_start, k_end, k);
                auto km = unflat_knots(k);
                unify_knots(km0, k0, poles0, degree0, km, tol);
            });

        // Apply the unified knot vector to all curves
        std::for_each(
            std::next(curves_info.begin()),
            curves_info.end(),
            [&](auto &C_)
            {
                auto &[poles, k, degree] = C_;
                auto km = unflat_knots(k);
                unify_knots(km, k, poles, degree, km0, tol);
                // the same knots to the bit: those of each curve, matched within tol, may differ
                // from the first's by a few ulps (the poles stay, the curve moves by as little)
                if (k.size() == k0.size())
                    k = k0;
            });
    }

    namespace bsc_detail
    {
        /// The curves of [first, last) raised to their highest degree (degree) and/or set to the
        /// bounds of the first one with a common knot vector (knots), through their BSCurveInfo.
        /// Fewer than two curves are left as they are.
        template <typename It>
        auto unify_curves(It first, It last, bool degree, bool knots) -> void
        {
            using Curve = typename std::iterator_traits<It>::value_type;
            const auto n = std::distance(first, last);
            if (n < 2)
                return;
            std::vector<decltype(first->info())> curves_info;
            curves_info.reserve(size_t(n));
            for (auto it = first; it != last; ++it)
                curves_info.push_back(it->info());
            if (degree)
                unify_degree(curves_info);
            if (knots)
                unify_knots(curves_info);
            auto info = curves_info.begin();
            for (auto it = first; it != last; ++it, ++info)
            {
                const auto &[poles, k, p] = *info;
                *it = Curve(poles, k, p);
            }
        }
    } // namespace bsc_detail

    /**
     * @brief Unifies the degree and the knots of a container of B-spline curves through their poles.
     *
     * The curves are raised to the highest degree among them, set to the bounds of the first one
     * and given a common knot vector (unify_degree, unify_knots on their BSCurveInfo). A rational
     * curve is worked on in its homogeneous poles, its geometry is kept. A container of fewer than
     * two curves is left as it is.
     *
     * @tparam Container A container of BSCurve or BSCurveRational (std::vector, std::list...).
     * @param bs_lst The curves, modified in place.
     */
    template <typename Container>
    auto unify_curves(Container &bs_lst) -> void
    {
        bsc_detail::unify_curves(bs_lst.begin(), bs_lst.end(), true, true);
    }

    /**
     * @brief Set all bspline curves to the same degree, the highest among them (the degree part of
     * unify_curves).
     *
     * @tparam Container
     * @param bs_lst
     */
    template <typename Container>
    [[deprecated("Use unification based on poles instead: unify_curves.")]]
    auto unify_curves_degree(Container &bs_lst) -> void
    {
        bsc_detail::unify_curves(bs_lst.begin(), bs_lst.end(), true, false);
    }

    // Suspicious, I guess it contains error
    // but yet required for compilation -> invetigate and delete
    template <typename T, size_t dim>
    [[deprecated("Use unification based on poles instead.")]]
    auto unify_knots( 
              std::pair<points_vector<T, dim >, std::vector<T> > &pk1,
        const std::pair<points_vector<T, dim >, std::vector<T> > &pk2,
        size_t degree
    )
    {
        auto km2 = unflat_knots(pk2.second);
        std::for_each(
            // std::execution::par,
            km2.begin(), km2.end(),
            [&pk1, degree](const auto &km)
            {
                auto u = km.first;
                auto m = km.second - multiplicity(pk1.second, u);
                insert_knots(u, degree, m, pk1.second, pk1.first);
            });
    }

/**
 * @brief Unifies the knots of a set of B-spline curves (the knot part of unify_curves).
 *
 * Given a range of B-spline curves, this function sets them to the bounds of the first one and
 * gives them a common knot vector. The curves in the range must have the same degree.
 *
 * @tparam It      Type of the iterator pointing to the curves.
 * @param bs_begin Iterator pointing to the beginning of the curve range.
 * @param bs_end   Iterator pointing to the end of the curve range.
 *
 * @throw std::invalid_argument If the curves don't have the same degree.
 */
    template <typename It>
    [[deprecated("Use unification based on poles instead: unify_curves.")]]
    auto unify_curves_knots(It bs_begin, It bs_end) -> void
    {
        if (std::adjacent_find(bs_begin, bs_end, [](const auto &C1, const auto &C2) { return C1.degree() != C2.degree(); }) != bs_end)
            throw std::invalid_argument("unify_curves_knots: need curves with same degree");
        bsc_detail::unify_curves(bs_begin, bs_end, false, true);
    }

    /**
     * @brief unify the knots of a bspline curve set
     * 
     * @tparam Container 
     * @param bs_lst 
     */
    template <typename Container>
    [[deprecated("Use unification based on poles instead: unify_curves.")]]
    auto unify_curves_knots(Container &bs_lst) -> void
    {
        unify_curves_knots(bs_lst.begin(), bs_lst.end());
    }

    /// A copy of the curves, unified (unify_curves).
    template <typename Container>
    [[deprecated("Use unification based on poles instead: unify_curves.")]]
    auto unified_curves(const Container &bs_lst)
    {
        Container bs_lst_copy(bs_lst);
        unify_curves(bs_lst_copy);
        return bs_lst_copy;
    }

    /**
     * @brief join 2 curves at tail/head to build a new curve, geometrical definition of both curves is preserved
     *
     * crv1 must be clamped at its end and crv2 at its start (their end poles are the points where
     * they meet; `join_curves` of gbs/bssjoin.h checks it). The common pole is the mean of the two,
     * crv2 is shifted to start where crv1 ends, at its own speed.
     *
     * @tparam T 
     * @tparam dim 
     * @tparam rational1 
     * @tparam rational2 
     * @param crv1 
     * @param crv2 
     * @param tol If given, the largest distance between the end of crv1 and the start of crv2;
     * without it, curves that do not meet are joined all the same, at the mean of their ends
     * @throw std::invalid_argument if the ends are farther apart than tol
     * @return auto 
     */
    template <typename T, size_t dim, bool rational1, bool rational2>
    auto join(const BSCurveGeneral<T, dim, rational1> &crv1,
              const BSCurveGeneral<T, dim, rational2> &crv2,
              std::optional<std::type_identity_t<T>> tol = std::nullopt)
    {
        if (tol)
        {
            const auto d = distance(crv1(crv1.bounds()[1]), crv2(crv2.bounds()[0]));
            if (!(d <= *tol))
                throw std::invalid_argument(std::format("join: the curves do not meet, their ends are {:g} apart (tolerance {:g})", d, *tol));
        }
        // make curves copies uniform in definition
        using crvType = typename std::conditional<rational1 || rational2,BSCurveRational<T,dim>,BSCurve<T,dim>>::type;
        //put both curves at same def
        // the poles of both in the same dimension, a curve converted only when it is not rational
        // and the other is
        constexpr bool rational = rational1 || rational2;
        auto info = []<bool r>(const BSCurveGeneral<T, dim, r> &crv) {
            if constexpr (r == rational)
                return crv.info();
            else
                return crvType(crv).info();
        };
        std::vector<BSCurveInfo<T, dim + rational>> curves_info;
        curves_info.reserve(2);
        curves_info.push_back(info(crv1));
        curves_info.push_back(info(crv2));
        unify_degree(curves_info);
        auto [poles1, k1, p1] = std::move(curves_info.front());
        auto [poles2, k2, p2] = std::move(curves_info.back());

        // join poles
        if(rational1 || rational2)
        {
            //set tail/head with a weight of 1
            scale_poles(poles1,1. / poles1.back().back());
            scale_poles(poles2,1. / poles2.front().back());
            auto pt = T(0.5) * (weight_projection(poles1.back())+weight_projection(poles2.front()));
            poles1.back() = add_weight(pt,poles1.back().back());
        }
        else
        {
            poles1.back() = T(0.5) * (poles1.back() + poles2.front());
        }
        poles1.insert(poles1.end(), std::next(poles2.begin()), poles2.end());
        // join knots: k2 shifted to start at k1_end, k2_start onto k1_end exactly (k_ + k1_end -
        // k2_start, rounded twice, could miss it), the end at k1_end + (k2_end - k2_start), as a
        // reader of a curve across its closure computes it
        auto k1_end = k1.back();
        auto k2_start = k2.front();
        std::transform(
            k2.begin(),
            k2.end(),
            k2.begin(),
            [&k2_start,&k1_end](const auto &k_)
            {
                return k1_end + (k_ - k2_start);
            }
        );
        // k1.pop_back();
        k1.erase( k1.end() - 1, k1.end() );
        k1.insert(k1.end() , std::next(k2.begin(),p2+1), k2.end());
        // create result
        return crvType(poles1,k1,p1);
    }

    template <typename T, size_t dim, bool rational1, bool rational2>
    auto join(const BSCurveGeneral<T, dim, rational1> *crv1,
              const BSCurveGeneral<T, dim, rational2> *crv2,
              std::optional<std::type_identity_t<T>> tol = std::nullopt)// -> std::unique_ptr<BSCurveGeneral<T, dim, rational1 || rational2>>
    {
        using crvType = typename std::conditional<rational1 || rational2,BSCurveRational<T,dim>,BSCurve<T,dim>>::type;
        return std::make_unique<crvType>(join(*crv1,*crv2,tol));
    }


    template <typename T, size_t dim>
    auto c2_connect(const Curve<T, dim> &crv1,
                    const Curve<T, dim> &crv2) -> BSCurve<T, dim>
    {
        auto u1 = crv1.bounds()[1];
        auto u2 = crv2.bounds()[0];
        std::vector<constrType<T, dim, 3>> Q =
            {
                {crv1.value(u1), crv1.value(u1, 1), crv1.value(u1, 2)},
                {crv2.value(u2), crv2.value(u2, 1), crv2.value(u2, 2)}};

        return interpolate(Q, KnotsCalcMode::CHORD_LENGTH);
    }

    template <typename T, size_t dim>
    auto cn_connect(const Curve<T, dim> &crv1,
                    const Curve<T, dim> &crv2, T du, size_t p, size_t n) -> BSCurve<T, dim>
    {
        auto u1 = crv1.bounds()[1];
        auto u2 = crv2.bounds()[0];
        p = std::min<size_t>(p,2*n+1);

        bsc_bound<T, dim> begin{0.,crv1.value(u1)};
        bsc_bound<T, dim> end{du,crv2.value(u2)};

        std::vector<bsc_constraint<T, dim>> Q;
        for(size_t i{1}; i <= n; i++)
        {
            Q.push_back( bsc_constraint<T, dim>{0., crv1.value(u1, i), i} );
            Q.push_back( bsc_constraint<T, dim>{du, crv2.value(u2, i), i} );
        }

        return interpolate(begin, end, Q, p);
    }


    template <typename T, size_t dim>
    auto c2_connect(const Curve<T, dim> &crv1,
                    const Curve<T, dim> &crv2,
                    T t1 , T t2) -> BSCurve<T, dim>
    {
        auto u1 = crv1.bounds()[1];
        auto u2 = crv2.bounds()[0];
        std::vector<constrType<T, dim, 4>> Q =
            {
                {crv1.value(u1), crv1.value(u1, 1), crv1.value(u1, 2), t1 * crv1.value(u1, 3)},
                {crv2.value(u2), crv2.value(u2, 1), crv2.value(u2, 2), t2 * crv2.value(u2, 3)}};

        return interpolate(Q, KnotsCalcMode::CHORD_LENGTH);
    }


    template <typename T>
    auto c2_connect(const point<T, 2> &p1,
                    const point<T, 2> &p2,
                    const point<T, 2> &t1,
                    const point<T, 2> &t2,
                    const point<T, 2> &c1,
                    const point<T, 2> &c2,
                    T e
                     ) -> BSCurve<T, 2>
    {
        auto d  = norm(p1 - p2);
        auto u1 = 0.;
        auto u2 = std::numbers::pi * d * 0.5;
        std::vector<bsc_constraint<T, 2>> cstr_lst = {
            bsc_constraint<T, 2>{u1,t1,1}
            ,
            bsc_constraint<T, 2>{u1,c1,2}
            ,
            bsc_constraint<T, 2>{u2,t2,1}
            ,
            bsc_constraint<T, 2>{u2,c2,2}
            ,
            // bsc_constraint<T, 2>{u2,d2,3}
            // ,
            // bsc_constraint<T, 2>{u1,d1,3}
            // ,
        };

        auto c = interpolate(
            bsc_bound<T, 2>{u1, p1}, 
            bsc_bound<T, 2>{u2, p2}, 
            cstr_lst, 
            // 5
            3
        );

        auto u_mid =0.5*(u1+u2); 
        auto cr = c(u_mid,2);
        cr = cr / norm(cr) * 0.5 * d * e;
        auto tg = c(u_mid,1);
        tg = tg / norm(tg) * 0.5 * d ;
        cstr_lst.push_back(bsc_constraint<T, 2>{u_mid,tg,1});
        cstr_lst.push_back(bsc_constraint<T, 2>{u_mid,cr,2});
        // cstr_lst.push_back(bsc_constraint<T, 2>{u1,{0.,0.},3});
        // cstr_lst.push_back(bsc_constraint<T, 2>{u2,{0.,0.},3});
        return interpolate(
            bsc_bound<T, 2>{u1, p1}, 
            bsc_bound<T, 2>{u2, p2}, 
            cstr_lst, 
            // 6
            4
        );

    }
    /**
     * @brief C2 connection mimicing ellipse but using bspline
     * 
     * @tparam T 
     * @param crv1 
     * @param crv2 
     * @param e 
     * @return BSCurve<T, 2> 
     */
    template <typename T>
    auto c2_connect(const Curve<T, 2> &crv1,
                    const Curve<T, 2> &crv2, T e) -> BSCurve<T, 2>
    {
        // TODO check if p1 == p2
        auto p1 = crv1.end();
        auto p2 = crv2.begin();
        auto t1 = crv1.end(1);
        auto t2 = crv2.begin(1);
        // auto a12= std::asin(norm(t1 ^ t2)/(norm(t1)* norm(t2)));
        auto c1 = crv1.end(2);
        auto c2 = crv2.begin(2);
        // auto d1 = crv1.end(3);
        // auto d2 = crv2.begin(3);
        return c2_connect(p1,p2,t1,t2,c1,c2,e);
    }

    template <typename T>
    auto c2_connect(const Curve<T, 2> &crv1,
                    const Curve<T, 2> &crv2, 
                    T u1, T u2,
                    bool side1, bool side2,
                    T e
                    ) -> BSCurve<T, 2>
    {
        // TODO check if p1 == p2
        T s1 = side1 ? 1. : -1.;
        T s2 = side2 ? 1. : -1.;
        auto p1 = crv1(u1);
        auto p2 = crv2(u2);
        auto t1 = s1*crv1(u1,1);
        auto t2 = s2*crv2(u2,1);
        auto c1 = s1*crv1(u1,2);
        auto c2 = s2*crv2(u2,2);

        return c2_connect(p1,p2,t1,t2,c1,c2,e);
    }

    template <typename T, size_t dim>
    auto c2_connect(const Curve<T, dim> &crv1,
                    const Curve<T, dim> &crv2,
                    T e) -> BSCurve<T, dim>
    {
        auto u1 = crv1.bounds()[1];
        auto u2 = crv2.bounds()[0];
        auto p1 = crv1.value(u1);
        auto p2 = crv2.value(u2);
        auto t1 = crv1.value(u1,1);
        auto t2 = crv2.value(u2,1);
        auto t  = (t1 - t2);
        t = t / norm(t);
        auto d = norm(p1 - p2);
        auto p = 0.5 * (p1 + p2) + e * d * t;

        auto u = curve_parametrization(std::vector<point<T,dim>>{p1,p,p2}, KnotsCalcMode::CHORD_LENGTH,true);
        std::vector<constrPoint<T, dim>> Q =
        {
            {p1, 0, 0},
            {t1, 0, 1},
            {crv1.value(u1,2), 0, 2},
            {p , 0.5*d, 0},
            {p2, d, 0},
            {t2, d, 1},
            {crv2.value(u2,2), d, 2},
        };

        T deg = 3; // degree

        std::vector<T> knotsFlats = { 0., 0. ,0.,0. , 0.25*d,  0.5*d,  0.75*d, d ,d ,d ,d};
        auto poles = build_poles(Q,knotsFlats,deg);
        return BSCurve<T,dim>(poles,knotsFlats,deg);
    }
    template <typename T, size_t dim>
    auto c3_connect(const Curve<T, dim> &crv1,
                    const Curve<T, dim> &crv2) -> BSCurve<T, dim>
    {
        auto u1 = crv1.bounds()[1];
        auto u2 = crv2.bounds()[0];
        std::vector<constrType<T, dim, 4>> Q =
            {
                {crv1.value(u1), crv1.value(u1, 1), crv1.value(u1, 2), crv1.value(u1, 3)},
                {crv2.value(u2), crv2.value(u2, 1), crv2.value(u2, 2), crv2.value(u2, 3)}};

        return interpolate(Q, KnotsCalcMode::CHORD_LENGTH);
    }

    /**
     * @brief C3 connection mimicing ellipse but using bspline
     * 
     * @tparam T 
     * @tparam dim
     * @param crv1 
     * @param crv2 
     * @param e 
     * @return BSCurve<T, 2> 
     */
    template <typename T, size_t dim>
    auto c3_connect(const Curve<T, dim> &crv1,
                    const Curve<T, dim> &crv2, T e) -> BSCurve<T, 2>
    {
        // TODO check if p1 == p2
        auto p1 = crv1.end();
        auto p2 = crv2.begin();
        auto t1 = crv1.end(1);
        auto t2 = crv2.begin(1);
        // auto a12= std::asin(norm(t1 ^ t2)/(norm(t1)* norm(t2)));
        auto c1 = crv1.end(2);
        auto c2 = crv2.begin(2);
        auto d1 = crv1.end(3);
        auto d2 = crv2.begin(3);
        auto d  = norm(p1 - p2);
        auto u1 = 0.;
        auto u2 = std::numbers::pi * d * 0.5;
        std::vector<bsc_constraint<T, 2>> cstr_lst = {
            bsc_constraint<T, 2>{u1,t1,1}
            ,
            bsc_constraint<T, 2>{u1,c1,2}
            ,
            bsc_constraint<T, 2>{u2,t2,1}
            ,
            bsc_constraint<T, 2>{u2,c2,2}
            ,
            bsc_constraint<T, 2>{u2,d2,3}
            ,
            bsc_constraint<T, 2>{u1,d1,3}
            ,
        };

        auto c = interpolate(
            bsc_bound<T, 2>{u1, p1}, 
            bsc_bound<T, 2>{u2, p2}, 
            cstr_lst, 
            5
            // 3
        );

        auto u_mid =0.5*(u1+u2); 
        auto cr = c(u_mid,2);
        cr = cr / norm(cr) * 0.5 * d * e;
        auto tg = c(u_mid,1);
        tg = tg / norm(tg) * 0.5 * d ;
        cstr_lst.push_back(bsc_constraint<T, 2>{u_mid,tg,1});
        cstr_lst.push_back(bsc_constraint<T, 2>{u_mid,cr,2});
        // cstr_lst.push_back(bsc_constraint<T, 2>{u_mid,-1.*tg,3});
        return interpolate(
            bsc_bound<T, 2>{u1, p1}, 
            bsc_bound<T, 2>{u2, p2}, 
            cstr_lst, 
            // 6
            4
        );

    }

    /**
     * @brief Create a curves's copy with and additional dimension. The value of the dimension can be specified, the default is 0.
     * 
     * @tparam T 
     * @tparam dim 
     * @tparam rational 
     * @param crv 
     * @param val 
     * @return auto 
    **/
    template <typename T, size_t dim, bool rational>
    auto add_dimension(const BSCurveGeneral<T, dim, rational> &crv,T val=0.)
    {
        points_vector<T,dim+rational+1> poles(crv.poles().size());
        std::transform(
            GBS_PAR_EXEC
            crv.poles().begin(),
            crv.poles().end(),
            poles.begin(),
            [&val](const auto &p_){
                if constexpr (rational)
                    return add_dimension_homogeneous(p_, val); // the weight stays the last coordinate
                else
                    return add_dimension(p_, val);
            }
        );
        using bs_type = typename std::conditional<rational,BSCurveRational<T, dim+1>,BSCurve<T, dim+1>>::type;
        return bs_type( poles,  crv.knotsFlats(), crv.degree() );
    }
/**
 * @brief Build a curve as an extention of the curve crv to the point pt from position u folowing curve's direction
 * 
 * @tparam T 
 * @tparam dim 
 * @tparam rational 
 * @param crv    : the curve to be extended
 * @param pt     : point toward the curve has to be extended
 * @param u      : position of the begining of extention
 * @param u_new  : parameter corresponding of pt on extention
 * @param natural_end : toggle null curvature at pt
 * @param max_cont : max continuity, if nothing provided crv's degree is used
 * @return auto BSCurve<T,dim>
 */
    template <typename T, size_t dim, bool rational>
    auto extention_to_point(const BSCurveGeneral<T,dim,rational> &crv, const point<T,dim> &pt, T u, T u_new, bool natural_end , std::optional<size_t> max_cont = std::nullopt)
    { 
        using bsc_type = typename std::conditional<rational,BSCurveRational<T, dim>,BSCurve<T, dim>>::type;
        bsc_bound<T,dim> pt_begin = {u,crv(u)};
        bsc_bound<T,dim> pt_end   = {u_new,pt};

        auto p = crv.degree();
        std::vector<bsc_constraint<T,dim>> cstr_lst;
        for(int i = 1 ; (i < p) && (i <= max_cont.value_or(p)) ; i++)
        {
            cstr_lst.push_back({u,crv(u,i),i});
        }
        if(p>2 && natural_end) 
        {
            point<T,dim> cu0;
            cu0.fill(0.);
            cstr_lst.push_back({u_new,cu0,2}); //Natural BS
        }
        return bsc_type{interpolate<T,dim>(pt_begin,pt_end,cstr_lst,std::min(p,cstr_lst.size()+1))};
    }
/**
 * @brief Build a curve as an extention of the curve crv to the point pt from position u following curve's direction
 * 
 * @tparam T 
 * @tparam dim 
 * @tparam rational 
 * @param crv    : the curve to be extended
 * @param pt     : point toward the curve has to be extended
 * @param u      : position of the begining of extention
 * @param natural_end : toggle null curvature at pt
 * @param max_cont : max continuity, if nothing provided crv's degree is used
 * @return auto BSCurve<T,dim>
 */
    template <typename T, size_t dim, bool rational>
    auto extention_to_point(const BSCurveGeneral<T,dim,rational> &crv, const point<T,dim> &pt, T u, bool natural_end, std::optional<size_t> max_cont = std::nullopt)
    {
        auto t = crv(u,1);
        auto dl = norm(crv.end() - pt);
        auto du = dl / norm(t);
        auto u_new = u + dl * du;
        return extention_to_point(crv,pt,u,u_new,natural_end,max_cont);
    }
    /**
     * @brief Extend a curve to the point pt from position u following curve's direction
     * 
     * @tparam T 
     * @tparam dim 
     * @tparam rational 
     * @param crv    : the curve to be extended
     * @param pt     : point toward the curve has to be extended
     * @param natural_end : toggle null curvature at pt
     * @param max_cont : max continuity, if nothing provided crv's degree is used
     * @return auto BSCurve<T,dim>
     */
    template <typename T, size_t dim, bool rational>
    auto extended_to_point(const BSCurveGeneral<T,dim,rational> &crv, const point<T,dim> &pt, bool natural_end, std::optional<size_t> max_cont = std::nullopt)
    {
        auto u = crv.bounds()[1];
        auto extention =extention_to_point(crv,pt,u,natural_end,max_cont); 
        return join( crv, extention );
    }
    /**
     * @brief Extend curve's end/start to point, the curve definition is kept, i.e. between original curve's bound definition are identical
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param pt 
     * @param at_end 
     * @param natural_end : toggle null curvature at pt
     * @param max_cont : max continuity, if nothing provided crv's degree is used
     * @return BSCurve<T,dim> 
     */
    template <typename T, size_t dim, bool rational>
    auto extended_to_point(const BSCurveGeneral<T,dim,rational> &crv, const point<T,dim> &pt, bool at_end, bool natural_end, std::optional<size_t> max_cont = std::nullopt)
    {
        if(at_end) return extended_to_point(crv,pt,natural_end,max_cont);
        using bs_type = typename std::conditional<rational,BSCurveRational<T, dim>,BSCurve<T, dim>>::type ;
        auto crv_rev = bs_type{crv};
        auto [u1, u2] = crv_rev.bounds();
        crv_rev.reverse();
        crv_rev = extended_to_point(crv_rev,pt,natural_end,max_cont);
        crv_rev.reverse();
        // reset parametrization as the original curve
        auto du = crv_rev.bounds()[1] - u2;
        auto k = crv_rev.knotsFlats();
        std::transform(k.begin(),k.end(),k.begin(),[du](const auto k_){return k_-du;});
        return bs_type{crv_rev.poles(),k,crv.degree()};
    }
    /**
     * @brief Extend curve's end by length, the curve definition is kept, i.e. between original curve's bound definition are identical
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param l 
     * @param at_end 
     * @param relative 
     * @param natural_end : toggle null curvature at pt
     * @param max_cont : max continuity, if nothing provided crv's degree is used
     * @return auto 
     */
    template <typename T, size_t dim, bool rational>
    auto extended(const BSCurveGeneral<T,dim,rational> &crv, T l, bool at_end, bool relative, bool natural_end, std::optional<size_t> max_cont = std::nullopt)
    {
        point<T,dim> t,p;
        if(relative)
        {
            l *= length(crv);
        }
        if(at_end)
        {
            t  = crv.end(1);
            t = t / norm(t);
            p = crv.end();
        }
        else
        {
            t  = -1.*crv.begin(1);
            t = t / norm(t);
            p = crv.begin();
        }
        
        return extended_to_point(crv,p+t*l,at_end,natural_end,max_cont);
        
    }

} // namespace gbs