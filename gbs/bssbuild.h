#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <functional>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <tuple>
#include <gbs/bscurve.h>
#include <gbs/bscinterp.h>
#include <gbs/bssurf.h>
#include <gbs/bsctools.h>
#include <gbs/bscapprox.h>
#include <gbs/bssapprox.h>
#include <gbs/bscanalysis.h>
#include <boost/range/combine.hpp>
#include "loft/loftBase.h"
#include "loft/loftGeneric.h"
#include "loft/loftCurves.h"
#include <gbs/bsstools.h>
namespace gbs
{

    /**
     * @brief Get the BSCurves cpy object
     * 
     * @tparam T 
     * @tparam dim 
     * @param bs_lst 
     * @return std::list<BSCurveGeneral<T, dim,rational>>
    **/
    template <typename T, size_t  dim, bool rational>
    auto get_BSCurves_ptr_cpy(const std::list<BSCurveGeneral<T, dim,rational>*> &bs_lst)
    {
        using bs_type = typename std::conditional<rational,BSCurveRational<T, dim>,BSCurve<T, dim>>::type;
        std::list<bs_type> bs_lst_cpy(bs_lst.size());
        std::transform(
            GBS_PAR_EXEC
            bs_lst.begin(),
            bs_lst.end(),
            bs_lst_cpy.begin(),
            [](const auto bs) { return bs_type(*bs); });
        return bs_lst_cpy;
    }

    /// The columns of poles across the curves: column i holds the i-th pole of every curve.
    template <typename T, size_t dim, bool rational, typename Container>
    auto get_v_columns(size_t n_poles_u, size_t n_poles_v, const Container &bs_lst_cpy)
    {
        std::vector< points_vector<T,dim + rational> > poles_v_lst{ n_poles_u };
        for(size_t i = 0 ; i < n_poles_u; i++)
        {
            points_vector<T,dim + rational> poles_v{ n_poles_v };
            std::transform(
                GBS_PAR_EXEC
                bs_lst_cpy.begin(),
                bs_lst_cpy.end(),
                poles_v.begin(),
                [&i](const auto &crv)
                {
                    return crv.poles()[i];
                }
            );
            std::swap( poles_v_lst[i] , poles_v );
        }
        return poles_v_lst;
    }

    template <typename T, size_t dim,bool rational,typename Container>
    auto get_v_aligned_poles(size_t n_poles_u,size_t n_poles_v,const Container &bs_lst_cpy)
    {
        // get v aligned poles
        auto poles_v_lst = get_v_columns<T, dim, rational>(n_poles_u, n_poles_v, bs_lst_cpy);
        std::vector< std::vector<T> > poles_v_params{ n_poles_u };
        for(size_t i = 0 ; i < n_poles_u; i++)
            poles_v_params[i] = curve_parametrization(poles_v_lst[i], KnotsCalcMode::CHORD_LENGTH, true);
        // build parametrization
        std::vector<T> v(n_poles_v,0.);
        for(auto j = 0 ; j < n_poles_v; j++)
        {
            for(auto i = 0 ; i < n_poles_u; i++)
            {
                v[j] += poles_v_params[i][j];
            }
            v[j] /=  n_poles_u;
        }
        return std::make_tuple(poles_v_lst,v);
    }

    /**
     * @brief Finds the maximum degree among a range of curves.
     * 
     * This function iterates over a range of curves, applying conditional_dereference to handle
     * both pointer and non-pointer types seamlessly. It calculates the degree of each curve in the range
     * and returns the maximum degree found.
     * 
     * @tparam InputIt The type of the iterators defining the range, deduced automatically.
     * @param first Iterator to the first element in the range.
     * @param last Iterator to the element following the last element in the range.
     * @return The maximum degree among the curves in the given range.
     */
    template <typename InputIt>
    auto get_max_degree(InputIt first, InputIt last) -> size_t
    {
        auto get_degree = [](const auto &crv){
            return conditional_dereference(crv).degree();
        };

        auto max_deg_curve = *std::max_element(
            first, last,
            [&get_degree](const auto &bsc1, const auto &bsc2){return get_degree(bsc1) < get_degree(bsc2);}
        );
        return get_degree(max_deg_curve);
    }

    /**
     * @brief Lift a model-space spine tangent into pole (homogeneous when rational) space.
     *
     * The spine is non-rational, so `spine.value(v,1)` is a model-space tangent
     * `V` (dim components). For a rational loft the surface control net lives in
     * homogeneous space, so the v-tangent the Hermite solve interpolates must be
     * homogeneous too.
     *
     * Moving a pole along the spine direction is a CONSTANT-weight model-space
     * displacement: with the homogeneous pole `P^w = (w*P, w)`,
     *     P^w(t) = ( w*(P + t*V), w )  =>  dP^w/dt = ( w*V, 0 ).
     * Hence the spatial part is scaled by the pole weight `w` and the weight
     * component is null (the spine carries no weight variation) — the 4th
     * component is zero by derivation, not to silence the compiler.
     *
     * For the non-rational case this is just `s * V` (no weight component), which
     * reproduces the previous behaviour bit-for-bit.
     *
     * @param s         scalar magnitude (chord-length / spine-distance scaling).
     * @param tg_model  model-space spine tangent `V` (dim components).
     * @param pole      the homogeneous (or plain) pole the tangent is attached to.
     */
    template <typename T, size_t dim, bool rational>
    inline auto spine_tangent_to_pole(T s, const std::array<T, dim> &tg_model, const point<T, dim + rational> &pole)
        -> point<T, dim + rational>
    {
        point<T, dim + rational> r;
        if constexpr (rational)
        {
            const T w = pole.back();
            for (size_t i = 0; i < dim; ++i)
                r[i] = s * w * tg_model[i];
            r[dim] = T{0}; // constant weight along the spine direction
        }
        else
        {
            for (size_t i = 0; i < dim; ++i)
                r[i] = s * tg_model[i];
        }
        return r;
    }

    /**
     * @brief How a spine sets the tangents across the sections of `loft_pieces`.
     *
     * - `along_spine`: every column of poles leaves each section along the spine's tangent
     *   there, scaled by the column's pole spacing over the spine's chord (The NURBS Book
     *   10.3, eqs. 10.12 and 10.13). Meant for sections that the spine orients; sections that
     *   twist or change shape make the surface swing between them.
     * - `relative` (the default of loft_pieces): each column is its foot on the spine plus
     *   its position relative to it,
     *   R(v) = P(v) - spine(v); its tangent is the spine's derivative plus that of the relative
     *   positions as the loft without spine would interpolate them (the translational form of
     *   10.4, S = T(v) + C(u), with sections that vary). A section translated along the spine
     *   gives the spine's own derivative, as `along_spine`; no tangent is forced along the
     *   spine otherwise.
     */
    enum class LoftSpineTangent : std::uint8_t
    {
        along_spine,
        relative
    };

    namespace detail
    {
    /**
     * @brief The tangents across the sections for `LoftSpineTangent::relative`: for each column
     * of poles (`poles_v_lst`, homogeneous when rational), at each section j, the derivative at
     * v[j] of the interpolant of degree `p` through the column relative to the spine,
     * H_j - (w_j spine(v[j]), 0), at the parameters `v` (the interpolation the loft without
     * spine makes, `interpolate(Q, v, p)`), plus that of the spine part, (w_j' spine(v[j]) +
     * w_j spine'(v[j]), 0), w_j' the weight's derivative taken from the same interpolant (null
     * for non-rational columns). A column's tangents depend on its own poles and the spine only.
     */
    template <typename T, size_t dim, bool rational>
    auto get_tg_relative_at(const std::vector<points_vector<T, dim + rational>> &poles_v_lst, const BSCurve<T, dim> &spine,
                            const std::vector<T> &v, size_t p)
    {
        const size_t n = v.size();
        std::vector<std::array<T, dim>> S(n), D(n);
        for (size_t j = 0; j < n; ++j)
        {
            S[j] = spine.value(v[j]);
            D[j] = spine.value(v[j], 1);
        }
        std::vector<points_vector<T, dim + rational>> tg_v_lst(poles_v_lst.size());
        std::transform(poles_v_lst.begin(), poles_v_lst.end(), tg_v_lst.begin(), [&](const auto &col) {
            points_vector<T, dim + rational> rel(n);
            for (size_t j = 0; j < n; ++j)
            {
                rel[j] = col[j];
                const T w = rational ? col[j].back() : T(1);
                for (size_t d = 0; d < dim; ++d)
                    rel[j][d] -= w * S[j][d];
            }
            const auto r = interpolate<T, dim + rational>(rel, v, p);
            points_vector<T, dim + rational> tg(n);
            for (size_t j = 0; j < n; ++j)
            {
                tg[j] = r.value(v[j], 1);
                const T w = rational ? col[j].back() : T(1);
                const T dw = rational ? tg[j].back() : T(0);
                for (size_t d = 0; d < dim; ++d)
                    tg[j][d] += dw * S[j][d] + w * D[j][d];
            }
            return tg;
        });
        return tg_v_lst;
    }
    } // namespace detail

    /**
     * @brief The tangents across the sections of a spine-guided loft: for each column of
     * poles (`poles_v_lst`), at each section, the spine's tangent at its foot `v_spine`
     * scaled by the column's pole spacing over the spine's. A column's tangents depend on
     * its own poles and on the feet only.
     */
    template <typename T, size_t dim, bool rational>
    auto get_tg_from_spine_at(const std::vector<points_vector<T, dim + rational>> &poles_v_lst, const BSCurve<T, dim> &spine,
                              const std::vector<T> &v_spine)
    {
        std::vector< points_vector<T,dim + rational> > tg_v_lst{ poles_v_lst.size() };
        // compute spine distances (model space — the spine is non-rational)
        std::vector<T> d(v_spine.size() - 1);
        std::transform(
            GBS_PAR_EXEC
            std::next(v_spine.begin()),
            v_spine.end(),
            v_spine.begin(),
            d.begin(),
            [&](const auto &v2_, const auto &v1_) {
                return norm(spine.value(v2_) - spine.value(v1_));
            });
        // the tangents are scaled by the chord between consecutive feet
        if (std::ranges::any_of(d, [](T d_) { return !(d_ > T(0)); }))
            throw std::invalid_argument("loft: two consecutive sections have the same point on the spine.");
        // compute spine tangents in MODEL space (dim components); they are lifted
        // into homogeneous pole space per-pole below (weight depends on the pole).
        std::vector<std::array<T,dim>> D(v_spine.size());
        std::transform(
            GBS_PAR_EXEC
            v_spine.begin(),
            v_spine.end(),
            D.begin(),
            [&](const auto &v_) {
                return spine.value(v_,1);
            });
        // create weighted tangents
        std::transform(
            poles_v_lst.begin(),
            poles_v_lst.end(),
            tg_v_lst.begin(),
            [&](const auto &pts)
            {
                auto n_poles_v = pts.size();
                // Project the column's poles to model space so the chord-length
                // scaling is taken consistently with the model-space spine
                // distances `d` (for the rational case `pts` are homogeneous, so a
                // raw norm would mix in the weights — exactly the #58 inconsistency).
                points_vector<T, dim> pm(n_poles_v);
                std::transform(pts.begin(), pts.end(), pm.begin(),
                               [](const auto &p) { return weight_projected_pole<T, dim, rational>(p); });

                points_vector<T,dim + rational> tg_i(n_poles_v);
                tg_i[0] = spine_tangent_to_pole<T, dim, rational>(
                    norm(pm[1] - pm[0]) / d[0], D[0], pts[0]);
                for(auto k = 1 ; k < n_poles_v - 1; k++)
                {
                    tg_i[k] = spine_tangent_to_pole<T, dim, rational>(
                        (norm(pm[k+1] - pm[k]) + norm(pm[k] - pm[k-1])) / (d[k] + d[k-1]), D[k], pts[k]);
                }
                tg_i[n_poles_v-1] = spine_tangent_to_pole<T, dim, rational>(
                    norm(pm[n_poles_v-1] - pm[n_poles_v-2]) / d[n_poles_v-2], D[n_poles_v-1], pts[n_poles_v-1]);
                return tg_i;
            });
            return tg_v_lst;
    }

    /// get_tg_from_spine_at with each section's foot on the spine where it comes closest.
    template <typename T, size_t dim, bool rational,typename Container>
    auto get_tg_from_spine(const std::vector<points_vector<T, dim + rational>> &poles_v_lst, const BSCurve<T, dim> &spine,const Container &bs_lst_cpy)
    {
        std::vector<T> v_spine(bs_lst_cpy.size());
        transform_rethrow(
                bs_lst_cpy.begin(),
                bs_lst_cpy.end(),
                v_spine.begin(),
                [&spine](const Curve<T, dim> &profile_)
                {
                    return extrema_curve_curve<T,dim>(spine,profile_,extrema_tol<T>)[0];
                }
        );
        return get_tg_from_spine_at<T, dim, rational>(poles_v_lst, spine, v_spine);
    }

    namespace detail
    {
        /// The options of loft_spine; the defaults are those of `loft(curves, spine, ...)`,
        /// loft_pieces sets them all.
        struct LoftSpineOptions
        {
            /// the degree across the sections up to the number of data across them (a position
            /// and a tangent per section) less one, 2 n - 1, rather than n - 1: a cubic through two
            bool hermite_degree = false;
            /// refuse two consecutive sections whose columns of poles all coincide (the same
            /// curve twice, whose tangents would all be null)
            bool refuse_same_sections = false;
            /// refuse a rational surface with a pole whose weight is not positive
            bool refuse_nonpositive_weights = false;
            /// how the columns of poles are solved (LoftSolve::per_column: bit for bit the same
            /// whatever their place among the others)
            loft_detail::LoftSolve solve = loft_detail::LoftSolve::batched;
            /// the tangents across the sections; `relative` needs the parameters imposed
            LoftSpineTangent tangent = LoftSpineTangent::along_spine;
        };

        /// The spine-guided loft, at the parameters `v_imposed` (the spine's at the sections
        /// too) or, without, at the averaged chord length of the columns of poles, each
        /// section's foot on the spine where it comes closest. The degree across the sections
        /// is at most `v_degree_max` and the number of sections less one, or 2 n - 1 with
        /// `opt.hermite_degree`; the other options as LoftSpineOptions says.
        template <typename T, size_t dim, bool rational>
        auto loft_spine(const std::list<BSCurveGeneral<T, dim, rational> *> &bs_lst, const BSCurve<T, dim> &spine,
                        const std::optional<std::vector<T>> &v_imposed, size_t v_degree_max, const LoftSpineOptions &opt = {})
        {
            if(bs_lst.size()<2)
            {
                throw std::length_error("loft needs at least 2 curves.");
            }
            if (!v_imposed && opt.tangent == LoftSpineTangent::relative)
                throw std::invalid_argument("loft: tangents relative to the feet need the parameters of the sections.");
            if (v_imposed)
            {
                const auto &vi = *v_imposed;
                if (vi.size() != bs_lst.size())
                    throw std::invalid_argument("loft: one parameter per curve.");
                if (!std::ranges::all_of(vi, [](T x) { return std::isfinite(x); }))
                    throw std::invalid_argument("loft: the parameters must be finite.");
                if (std::ranges::adjacent_find(vi, std::greater_equal<T>{}) != vi.end())
                    throw std::invalid_argument("loft: the parameters must increase strictly.");
                const auto [s1, s2] = spine.bounds();
                if (!onto_parameter_bounds(vi.front(), s1, s2) || !onto_parameter_bounds(vi.back(), s1, s2)) // (as the spine evaluates them)
                    throw std::invalid_argument("loft: the parameters must lie within the spine's.");
            }
            using bsc_type = typename std::conditional<rational,BSCurveRational<T, dim>,BSCurve<T, dim>>::type;
            std::list<bsc_type> bs_lst_cpy = get_BSCurves_ptr_cpy(bs_lst);

            // static auto dim_poles = dim + rational; 

            unify_curves(bs_lst_cpy);

            auto n_poles_v = bs_lst_cpy.size(); 
            auto n_poles_u = bs_lst_cpy.front().poles().size();
            auto ku_flat = bs_lst_cpy.front().knotsFlats();
            auto p = bs_lst_cpy.front().degree();
            // the parameters imposed, or the averaged chord length of the columns of poles
            std::vector<points_vector<T, dim + rational>> poles_v_lst;
            std::vector<T> v;
            if (v_imposed)
            {
                poles_v_lst = get_v_columns<T, dim, rational>(n_poles_u, n_poles_v, bs_lst_cpy);
                v = *v_imposed;
            }
            else
                std::tie(poles_v_lst, v) = get_v_aligned_poles<T, dim, rational>(n_poles_u, n_poles_v, bs_lst_cpy);

            if (opt.refuse_same_sections)
                for (size_t j = 0; j + 1 < n_poles_v; ++j)
                    if (std::ranges::all_of(poles_v_lst, [j](const auto &col) {
                            return norm(weight_projected_pole<T, dim, rational>(col[j + 1]) -
                                        weight_projected_pole<T, dim, rational>(col[j])) == T(0);
                        }))
                        throw std::invalid_argument("loft_pieces: two consecutive sections are the same curve.");

            auto tg_i = !v_imposed ? get_tg_from_spine<T, dim, rational>(poles_v_lst, spine, bs_lst_cpy)
                        : opt.tangent == LoftSpineTangent::relative
                            ? get_tg_relative_at<T, dim, rational>(poles_v_lst, spine, v,
                                                                   std::max(std::min(v_degree_max, n_poles_v - 1), size_t{1}))
                            : get_tg_from_spine_at<T, dim, rational>(poles_v_lst, spine, v);

            // interpolate poles
            constexpr size_t dim_t = dim + rational;
            size_t q = std::max(std::min(v_degree_max, opt.hermite_degree ? 2 * n_poles_v - 1 : n_poles_v - 1), size_t{1}); // degree V, clamped to a valid range
            // Each section a position and a tangent: its parameter twice among the data
            // sites. Knots averaged over them (NURBS Book 9.8) satisfy Schoenberg-Whitney
            // whatever the spacing of v; knots spread evenly regardless of v made the
            // system singular for uneven parameters (v = {0, 0.5, 0.75, 1}). Degree 1
            // (two sections) keeps the even knots.
            std::vector<T> sites;
            for (auto vj : v)
                sites.insert(sites.end(), {vj, vj});
            auto kv_flat = q > 1 ? build_simple_mult_flat_knots<T>(sites, q)
                                 : build_simple_mult_flat_knots<T>(v.front(), v.back(), n_poles_v * 2, q);

            // One constraint column per u-pole: at each section, position + spine
            // tangent (nc == 2). Assemble them straight into the shared loft core's RHS
            // (rows = 2*n_poles_v v-DOFs, cols = n_poles_u*dim_t) and let it factorize
            // the v-system ONCE, solve the columns (together, or each on its own with
            // LoftSolve::per_column), and emit poles already in the surface layout — the
            // same core the plain loft uses, so spine and non-spine no longer carry
            // parallel pole builders (issue #40 PR2/PR3 / #44).
            MatrixX<T> B(Eigen::Index(2 * n_poles_v), Eigen::Index(n_poles_u * dim_t));
            for (size_t i = 0; i < n_poles_u; ++i)
                for (size_t j = 0; j < n_poles_v; ++j)
                    for (size_t d = 0; d < dim_t; ++d)
                    {
                        B(Eigen::Index(2 * j + 0), Eigen::Index(i * dim_t + d)) = poles_v_lst[i][j][d];
                        B(Eigen::Index(2 * j + 1), Eigen::Index(i * dim_t + d)) = tg_i[i][j][d];
                    }
            auto poles = loft_detail::build_loft_surface_poles_core<T, dim_t, 2>(B, kv_flat, v, q, opt.solve);
            if constexpr (rational)
                if (opt.refuse_nonpositive_weights && std::ranges::any_of(poles, [](const auto &pw) { return !(pw.back() > T(0)); }))
                    throw std::invalid_argument("loft_pieces: the surface would have a weight that is not positive; lower "
                                                "the degree across the sections or give the sections weights that are "
                                                "closer to one another.");

            // build surf
            using bss_type = typename std::conditional<rational,BSSurfaceRational<T, dim>,BSSurface<T, dim>>::type;
            return bss_type( poles,  ku_flat, kv_flat, p , q );
        }

        /// Pointers to the curves of a list, as the pointer overloads take them (the list outlives the call).
        template <typename T, size_t dim>
        auto curve_pointers(const std::list<BSCurve<T, dim>> &bs_lst) -> std::list<BSCurveGeneral<T, dim, false> *>
        {
            std::list<BSCurveGeneral<T, dim, false> *> r;
            for (const auto &bs : bs_lst)
                r.push_back(const_cast<BSCurve<T, dim> *>(&bs));
            return r;
        }
    } // namespace detail

    template <typename T, size_t dim,bool rational>
    auto loft(const std::list<BSCurveGeneral<T, dim,rational>*> &bs_lst, const BSCurve<T, dim> &spine, size_t v_degree_max = 3)
    {
        return detail::loft_spine<T, dim, rational>(bs_lst, spine, std::nullopt, v_degree_max);
    }

    /**
     * @brief Spine-guided loft through `bs_lst` at the imposed parameters `v`: curve i is
     * the surface's iso-v at v[i], its foot on the spine spine(v[i]) (v in the spine's
     * parameters), the surface's v-derivative there along the spine's tangent.
     *
     * Each column of poles is interpolated on its own (its positions, its tangents scaled
     * by its own pole spacing), with the same v-knots for any curves at the same `v`: lofts
     * of curves sharing their end poles (the pieces of a contour, lofted one by one) share
     * their boundaries exactly.
     * @throw std::length_error fewer than two curves
     * @throw std::invalid_argument not one parameter per curve; parameters not finite, not
     * strictly increasing or outside the spine's; two consecutive sections at the same point
     * of the spine; a singular interpolation across the sections
     */
    template <typename T, size_t dim, bool rational>
    auto loft(const std::list<BSCurveGeneral<T, dim, rational> *> &bs_lst, const BSCurve<T, dim> &spine, const std::vector<T> &v,
              size_t v_degree_max = 3)
    {
        return detail::loft_spine<T, dim, rational>(bs_lst, spine, v, v_degree_max);
    }

    template <typename T, size_t dim>
    auto loft(const std::list<BSCurve<T, dim>> &bs_lst, const BSCurve<T, dim> &spine, size_t v_degree_max = 3)
    {
        return loft<T, dim, false>(detail::curve_pointers(bs_lst), spine, v_degree_max);
    }

    /// The spine-guided loft at imposed parameters, of non-rational curves.
    template <typename T, size_t dim>
    auto loft(const std::list<BSCurve<T, dim>> &bs_lst, const BSCurve<T, dim> &spine, const std::vector<T> &v, size_t v_degree_max = 3)
    {
        return loft<T, dim, false>(detail::curve_pointers(bs_lst), spine, v, v_degree_max);
    }

    /**
     * @brief Skinned surfaces through contours cut in pieces, guided by a spine: `pieces[k][i]`
     * the piece k of the contour i, at the parameter `v[i]`, which is also the spine's at
     * that section (its foot `spine(v[i])`). The tangents across the sections (`tangent`):
     * - `LoftSpineTangent::relative`, the default: each column of poles is its foot on the spine
     *   plus its position relative to it; its v-derivative at each section is the spine's plus
     *   that of the relative positions, as the loft without spine interpolates them (degree
     *   min(q, n - 1)). Sections that twist or change shape stay as smooth across as without
     *   the spine.
     * - `LoftSpineTangent::along_spine`: the tangents of the spine-guided loft at imposed
     *   parameters (`loft(curves, spine, v, q)`, The NURBS Book 10.3): each column leaves each
     *   section along the spine's tangent at the foot, scaled by its pole spacing across the
     *   sections over the spine's chord between the feet. For sections the spine orients;
     *   sections that twist or change shape make the surface swing between them.
     * Either way a section translated along the spine to the next one gets the spine's own
     * derivative.
     *
     * The degree across the sections is at most `q` and 2 n - 1 for n sections (a position
     * and a tangent at each), where that loft stays at n - 1: two sections give a cubic (q at
     * least 3), which follows the spine between them where the loft without spine is straight.
     * Rational pieces are interpolated in homogeneous space (The NURBS Book 10.3): the poles
     * of the surface may get weights that are not positive, even for sections of comparable
     * weights once the degree across them rises (none at q 2 on the cases measured, more and
     * more from q 3 to q 5), with either tangent. Such a surface is refused, some whose
     * denominator would stay positive included (the test reads the weights of the poles):
     * lower `q` or bring the weights of the sections closer.
     *
     * Each column of poles is interpolated and solved on its own (its positions, its tangents
     * from its own poles and the spine), with the same v-knots for every piece: consecutive
     * pieces sharing their end poles give surfaces sharing those boundaries bit for bit, as
     * loft_pieces without spine, whatever the number of sections.
     * @throw std::invalid_argument fewer than two parameters, parameters not finite or not
     * increasing, a piece without one curve per parameter, consecutive pieces whose end poles
     * are farther apart than `tol`, parameters outside the spine's, two consecutive
     * parameters at the same point of the spine, two consecutive sections of a piece that are
     * the same curve (all its columns of poles coincide there; one column alone, a point
     * common to all sections, is accepted)
     */
    template <detail::LoftableCurve C>
    auto loft_pieces(const std::vector<std::vector<C>> &pieces,
                     const BSCurve<typename detail::loft_curve_traits<C>::value_type, detail::loft_curve_traits<C>::dimension> &spine,
                     const std::vector<typename detail::loft_curve_traits<C>::value_type> &v, size_t q = 3,
                     typename detail::loft_curve_traits<C>::value_type tol =
                         brep_default_tolerance<typename detail::loft_curve_traits<C>::value_type>,
                     LoftSpineTangent tangent = LoftSpineTangent::relative)
    {
        using T = typename detail::loft_curve_traits<C>::value_type;
        constexpr size_t dim = detail::loft_curve_traits<C>::dimension;
        constexpr bool rational = std::is_same_v<C, BSCurveRational<T, dim>>;
        detail::check_loft_pieces(pieces, v, tol);
        const auto [s1, s2] = spine.bounds();
        if (!onto_parameter_bounds(v.front(), s1, s2) || !onto_parameter_bounds(v.back(), s1, s2))
            throw std::invalid_argument("loft_pieces: the parameters must lie within the spine's.");
        for (size_t i = 1; i < v.size(); ++i)
            if (!(norm(spine.value(v[i]) - spine.value(v[i - 1])) > T(0)))
                throw std::invalid_argument("loft_pieces: two consecutive parameters at the same point of the spine.");
        using S = std::conditional_t<rational, BSSurfaceRational<T, dim>, BSSurface<T, dim>>;
        std::vector<S> out;
        out.reserve(pieces.size());
        for (const auto &piece : pieces)
        {
            std::list<BSCurveGeneral<T, dim, rational> *> ptrs;
            for (const auto &c : piece)
                ptrs.push_back(const_cast<C *>(&c));
            out.push_back(detail::loft_spine<T, dim, rational>(ptrs, spine, v, q,
                                                              {.hermite_degree = true,
                                                               .refuse_same_sections = true,
                                                               .refuse_nonpositive_weights = true,
                                                               .solve = loft_detail::LoftSolve::per_column,
                                                               .tangent = tangent}));
        }
        return out;
    }

    namespace detail
    {
        /// loft_approx on copies of the sections already unified (unify_curves).
        template <typename T, size_t dim, bool rational, typename Sections>
        auto loft_approx_unified(const Sections &bs_lst_cpy, const BSCurve<T, dim> &spine,
                                 const std::vector<T> &ku, size_t p, size_t q, size_t n_poles_v, size_t n_u)
        {
            constexpr size_t dim_t = dim + rational;
            using bss_type = typename std::conditional<rational, BSSurfaceRational<T, dim>, BSSurface<T, dim>>::type;

            const size_t n_sections = bs_lst_cpy.size();

            // v-stations from the spine: the foot point of each section on the spine.
            // This is the spine's only role here — a soft guide, no tangent constraint.
            std::vector<T> v(n_sections);
            std::transform(
                bs_lst_cpy.begin(), bs_lst_cpy.end(), v.begin(),
                [&spine](const Curve<T, dim> &profile_) {
                    return extrema_curve_curve<T, dim>(spine, profile_, extrema_tol<T>)[0];
                });
            // The spine's absolute parameter values are not meaningful as surface
            // coordinates — only their ordering/relative spacing is. Normalize the
            // v-parametrization to [0, 1] (as the grid interpolator does), giving the
            // fitted surface a clean v-domain.
            adimension(v);

            // Homogeneous (or plain) section curves: evaluating these samples each
            // section through its (x*w, y*w, z*w, w) representation, carrying the
            // weights into the fit grid (rational case). For non-rational input they
            // are just the model-space curves (dim components).
            std::vector<BSCurve<T, dim_t>> homog_sections;
            homog_sections.reserve(n_sections);
            for (const auto &sec : bs_lst_cpy)
                homog_sections.emplace_back(sec.poles(), sec.knotsFlats(), sec.degree());

            // u-stations (over the supplied u-knot domain) and the sampled homogeneous
            // grid (u-major: iu + n_u * iv).
            auto u = make_range<T>(ku.front(), ku.back(), n_u);
            points_vector<T, dim_t> Q(n_u * n_sections);
            for (size_t iv = 0; iv < n_sections; ++iv)
                for (size_t iu = 0; iu < n_u; ++iu)
                    Q[iu + n_u * iv] = homog_sections[iv].value(u[iu]);

            // Tensor-product least-squares fit in homogeneous space, then wrap as a
            // (rational) surface — no derivative constraint, hence well-posed.
            auto kv = build_simple_mult_flat_knots<T>(v.front(), v.back(), n_poles_v, q);
            auto poles = approx(Q, ku, kv, u, v, p, q);

            return bss_type(poles, ku, kv, p, q);
        }
    } // namespace detail

    /**
     * @brief Spine-guided surface loft by least-squares APPROXIMATION (issue #63).
     *
     * Well-posed counterpart to the interpolating spine loft above (issue #58 /
     * epic #44). Exact interpolation of rational sections with a hard, homogeneous
     * tangent constraint derived from a non-rational spine is ill-posed: the spine
     * carries no weight-derivative, so the homogeneous tangent's weight component is
     * undetermined (#58 patched it with a constant-weight convention). Here the
     * spine is used only as a SOFT GUIDE that fixes the v-parametrization — the
     * v-station of each section is its foot point on the spine — and NO derivative
     * constraint is imposed, so the construction is well-posed for rational and
     * non-rational input alike.
     *
     * Weight treatment (documented decision, issue #63): the fit is done in
     * HOMOGENEOUS space. Each section is sampled through its homogeneous
     * representation (x*w, y*w, z*w, w) at the u-stations, and the resulting
     * (dim+rational)-D point grid is fit by a tensor-product least-squares solve;
     * the poles are wrapped as a BSSurfaceRational. Sampling the homogeneous curve
     * carries the section weights through exactly, so the projected surface
     * reproduces the true rational shape of every section (not merely its control
     * polygon). For non-rational input this degenerates to a plain model-space fit
     * returning a BSSurface — same code path, dim components, implicit unit weights.
     *
     * This primary overload takes the u-knot vector explicitly, so the caller
     * chooses how faithful the u-direction is: passing the sections' (unified) knots
     * reproduces them closely, while a coarser uniform knot vector with fewer poles
     * yields a genuine approximation. The spine could additionally provide an
     * orientation/frame to reposition the sections before sampling; that refinement
     * is intentionally left out — the v-parametrization guide alone makes the fit
     * well-posed.
     *
     * @param bs_lst     sections to loft (>= 2), all rational or all non-rational.
     * @param spine      guiding curve; sets the v-stations (its foot points).
     * @param ku         u-knot vector of the fitted surface (sets u-pole count).
     * @param p          u-degree of the fitted surface.
     * @param q          v-degree of the fitted surface.
     * @param n_poles_v  target v-pole count, in [q+1, #sections]; == #sections
     *                   reproduces the section rows in v.
     * @param n_u        number of u-samples taken on each section.
     */
    template <typename T, size_t dim, bool rational>
    auto loft_approx(
        const std::list<BSCurveGeneral<T, dim, rational> *> &bs_lst,
        const BSCurve<T, dim> &spine,
        const std::vector<T> &ku, size_t p, size_t q,
        size_t n_poles_v, size_t n_u)
    {
        if (bs_lst.size() < 2)
        {
            throw std::length_error("loft_approx needs at least 2 curves.");
        }

        using bsc_type = typename std::conditional<rational, BSCurveRational<T, dim>, BSCurve<T, dim>>::type;
        std::list<bsc_type> bs_lst_cpy = get_BSCurves_ptr_cpy(bs_lst);
        unify_curves(bs_lst_cpy);
        return detail::loft_approx_unified<T, dim, rational>(bs_lst_cpy, spine, ku, p, q, n_poles_v, n_u);
    }

    /**
     * @brief Spine-guided approximation loft with a target u-pole count.
     *
     * Builds a uniform u-knot vector with `n_poles_u` poles of degree `p` over the
     * sections' common parameter range, so `n_poles_u` below the sections' own pole
     * count yields a genuine (coarser) least-squares approximation. See the primary
     * overload for the weight treatment and the spine's soft-guide role.
     *
     * @param n_poles_u  target u-pole count (approximation when < section poles).
     */
    template <typename T, size_t dim, bool rational>
    auto loft_approx(
        const std::list<BSCurveGeneral<T, dim, rational> *> &bs_lst,
        const BSCurve<T, dim> &spine,
        size_t p, size_t q,
        size_t n_poles_u, size_t n_poles_v,
        size_t n_u)
    {
        if (bs_lst.size() < 2)
        {
            throw std::length_error("loft_approx needs at least 2 curves.");
        }
        const auto k_sections = (*bs_lst.front()).knotsFlats();
        auto ku = build_simple_mult_flat_knots<T>(k_sections.front(), k_sections.back(), n_poles_u, p);
        return loft_approx<T, dim, rational>(bs_lst, spine, ku, p, q, n_poles_v, n_u);
    }

    /**
     * @brief Convenience spine-guided approximation loft with sensible defaults.
     *
     * Faithful in u: the sections' unified knot vector (degree and pole count) is
     * reused, so each section is reproduced closely; the section rows are reproduced
     * in v (n_poles_v == #sections) at a v-degree clamped to
     * min(v_degree_max, #sections - 1), with max(4 * n_poles_u, 30) u-samples. The
     * approximation character is exposed by the target-pole-count overload above
     * (fewer u-poles => coarser fit). See the primary overload for the weight
     * treatment and the spine's soft-guide role.
     */
    template <typename T, size_t dim, bool rational>
    auto loft_approx(
        const std::list<BSCurveGeneral<T, dim, rational> *> &bs_lst,
        const BSCurve<T, dim> &spine,
        size_t v_degree_max = 3)
    {
        if (bs_lst.size() < 2)
        {
            throw std::length_error("loft_approx needs at least 2 curves.");
        }
        using bsc_type = typename std::conditional<rational, BSCurveRational<T, dim>, BSCurve<T, dim>>::type;
        std::list<bsc_type> bs_lst_cpy = get_BSCurves_ptr_cpy(bs_lst);
        unify_curves(bs_lst_cpy);

        const size_t n_sections = bs_lst_cpy.size();
        const size_t p = bs_lst_cpy.front().degree();
        const auto ku = bs_lst_cpy.front().knotsFlats();        // faithful u-direction
        const size_t n_poles_u = bs_lst_cpy.front().poles().size();
        const size_t q = std::max<size_t>(std::min<size_t>(v_degree_max, n_sections - 1), size_t{1});
        const size_t n_poles_v = n_sections;                    // reproduce the section rows in v
        const size_t n_u = std::max<size_t>(4 * n_poles_u, size_t{30});

        return detail::loft_approx_unified<T, dim, rational>(bs_lst_cpy, spine, ku, p, q, n_poles_v, n_u);
    }

    /**
     * @brief Convenience overload of loft_approx for a list of non-rational curves.
     */
    template <typename T, size_t dim>
    auto loft_approx(const std::list<BSCurve<T, dim>> &bs_lst, const BSCurve<T, dim> &spine, size_t v_degree_max = 3)
    {
        std::list<BSCurveGeneral<T, dim, false> *> p_curve_lst(bs_lst.size());
        std::transform(
            bs_lst.begin(),
            bs_lst.end(),
            p_curve_lst.begin(),
            [](auto &bs)
            {
                auto p_bs = static_cast<const BSCurveGeneral<T, dim, false> *>(&bs);
                return const_cast<BSCurveGeneral<T, dim, false> *>(p_bs);
            });

        return loft_approx<T, dim, false>(p_curve_lst, spine, v_degree_max);
    }

    /**
     * @brief Builds a vector of intersection points between a given curve and a range of other curves.
     *
     * This function calculates intersection points between a provided curve 'crv_u' and a range of curves
     * defined by iterators 'first_curve' and 'last_curve'. If the distance is greater than a specified tolerance, 
     * it throws an exception.
     * 
     * @tparam T The numeric type used in the curves (e.g., double, float).
     * @tparam dim The dimensionality of the curve (e.g., 2D, 3D).
     * @tparam InputIt The type of the iterators defining the range of curves.
     * @param first_curve Iterator to the first curve in the range.
     * @param last_curve Iterator to the element following the last curve in the range.
     * @param crv The curve to intersect with each curve in the range.
     * @param tol The tolerance value used to determine if two curves are touching.
     * @return std::vector<T> A vector containing parameters (of type T) at each intersection point with 'crv_u'.
     * 
     * @throws std::invalid_argument if any curve in the range does not touch 'crv' within the specified tolerance.
     */
    template <typename T, size_t dim, typename InputIt>
    auto build_intersections(InputIt first_curve, InputIt last_curve, const Curve<T, dim> &crv, T tol = extrema_tol<T>) -> std::vector<T>
    {
        auto nu = std::distance(first_curve, last_curve);
        std::vector<T> u(nu);

        // Closest points in parallel, then the contact check outside the parallel loop
        // (an exception escaping a parallel algorithm calls std::terminate)
        std::vector<std::array<T, 3>> res(nu);
        transform_rethrow(first_curve, last_curve, res.begin(), [tol, &crv](const auto &crv_) {
            return extrema_curve_curve(crv, conditional_dereference(crv_), tol);
        });
        for (std::size_t i{}; i < res.size(); ++i)
        {
            const auto [u_, v_, d] = res[i];
            if (d > tol)
                throw std::invalid_argument("A curve from set is not touching the curve. Distance is: " + std::to_string(d));
            u[i] = u_;
        }

        return u;
    }

    /**
     * @brief Builds intersections between two sets of curves.
     * 
     * This function calculates the intersection points between every curve in the first set (from first_u to last_u)
     * with every curve in the second set (from first_v to last_v). It uses the build_intersections function to find
     * intersection parameters, then calculates the actual points of intersection, checking if they are within
     * the specified tolerance.
     * 
     * @tparam T The numeric type used in the curves (e.g., double, float).
     * @tparam dim The dimensionality of the curve (e.g., 2D, 3D).
     * @tparam InputIt The type of the iterators defining the range of curves.
     * @param first_u Iterator to the first curve in the first set.
     * @param last_u Iterator to the element following the last curve in the first set.
     * @param first_v Iterator to the first curve in the second set.
     * @param last_v Iterator to the element following the last curve in the second set.
     * @param tol The tolerance value used to determine if two curves are intersecting.
     * @return A tuple containing the intersection parameters and points.
     * 
     * @throws std::invalid_argument if any pair of curves from the two sets do not intersect within the specified tolerance.
     */
    template <typename T, size_t dim, typename InputIt>
    auto build_intersections(InputIt first_u, InputIt last_u, InputIt first_v, InputIt last_v, T tol = extrema_tol<T>)
    {
        auto nu = std::distance(first_u, last_u);
        auto nv = std::distance(first_v, last_v);

        // Precompute intersections
        auto intersections_v = build_intersections<T, dim>(first_u, last_u, conditional_dereference(*first_v), tol);
        auto intersections_u = build_intersections<T, dim>(first_v, last_v, conditional_dereference(*first_u), tol);

        points_vector<T,dim> Q(nu * nv);

        for (size_t i = 0; i < nu; ++i)
        {
            const auto &curve_u = conditional_dereference(*(std::next(first_u, i)));
            for (size_t j = 0; j < nv; ++j)
            {
                const auto &curve_v = conditional_dereference(*(std::next(first_v, j)));
                auto Q_u = curve_u.value(intersections_u[j]);
                auto Q_v = curve_v.value(intersections_v[i]);

                auto d = distance(Q_u, Q_v);
                if (d > tol)
                {
                    throw std::invalid_argument("U V curve are not intersecting. Distance is: " + std::to_string(d));
                }

                Q[i * nv + j] = 0.5 * (Q_u + Q_v);
            }
        }

        return std::make_tuple(intersections_u, intersections_v, Q);
    }

    template <typename T, size_t dim, typename ForwardIt>
    auto gordon(ForwardIt first_u,ForwardIt last_u,ForwardIt first_v,ForwardIt last_v, T tol = extrema_tol<T>) -> BSSurface<T,dim>
    {

        // gather informations
        auto p  = get_max_degree( first_u, last_u);
        auto q  = get_max_degree( first_v, last_v);
        // compute and check intersections
        auto [u, v, Q] = build_intersections<T, dim>(first_u, last_u, first_v, last_v, tol);
        // Cap max degree according to curves numbers
        auto p_ = std::min(p, u.size() - 1);
        auto q_ = std::min(q, v.size() - 1);

        // build intermediates surfaces
        // Lu
        auto Lu = loft_generic<T, dim>(first_u, last_u, v, q_);
        for(auto j{Lu.degreeV()}; j<q; j++)
        {
            Lu.increaseDegreeV();
        }
        // Tu
        auto Lv = loft_generic<T, dim>(first_v, last_v, u, p_);
        for( auto i{Lv.degreeV()}; i<p; i++) // Lv is UV inverted
        {
            Lv.increaseDegreeV();
        }
        Lv.invertUV();

        assert(Lv.degreeU() == Lu.degreeU());
        assert(Lv.degreeV() == Lu.degreeV());

        // Tuv
        auto ku = build_simple_mult_flat_knots(u, p_);
        auto kv = build_simple_mult_flat_knots(v, q_);
        auto poles_T = build_poles(Q, ku, kv, u, v, p_, q_);
        BSSurface<T,dim> Tuv{
            poles_T,
            ku,kv,
            p_,q_
        };
        for(auto i{p_}; i<p; i++)
        {
            Tuv.increaseDegreeU();
        }
        for(auto j{q_}; j<q; j++)
        {
            Tuv.increaseDegreeV();
        }

        // uniformize knots
        auto Lu_info = Lu.info();
        auto Lv_info = Lv.info();
        auto Tuv_info = Tuv.info();
        std::vector<BSSurfaceInfo<T, dim >> surfaces_info{Lu_info, Lv_info, Tuv_info};
        
        unify_knots(surfaces_info);

        auto poles_u = flatten_poles(std::get<0>(surfaces_info[0]));
        auto poles_v = flatten_poles(std::get<0>(surfaces_info[1]));
        auto poles_uv= flatten_poles(std::get<0>(surfaces_info[2]));

        auto ku_gordon = std::get<1>(surfaces_info[0]);
        auto kv_gordon = std::get<2>(surfaces_info[0]);

        auto poles_gordon = poles_u;

        std::ranges::transform(
            poles_gordon,
            poles_v,
            poles_gordon.begin(),
            [](const auto &g_, const auto &v_){return g_ + v_;}
        );
        std::ranges::transform(
            poles_gordon,
            poles_uv,
            poles_gordon.begin(),
            [](const auto &g_, const auto &uv_){return g_ - uv_;}
        );

        return BSSurface<T,dim>{
            poles_gordon,
            ku_gordon, kv_gordon,
            p, q
        };
    }
// */
} // namespace gbs