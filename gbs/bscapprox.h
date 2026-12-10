#pragma once
#include <vector>
#include <string>
#include <stdexcept>
#include <Eigen/Dense>
#include <Eigen/SparseCore>
#include <Eigen/SparseCholesky>
#include <gbs/bssinterp.h>
#include <gbs/bscanalysis.h>
#include <gbs/execution.h>  // gbs::build_batch (#91 batch approx)

namespace gbs
{
    // approx_sparse_threshold is defined in gbs/gbsconstants.h.

    // Least-squares pole solve for a banded collocation system through the normal
    // equations C = NᵀN (SPD, banded). This is the book's global LS (A9.6,
    // Eq. 9.63-9.67): (NᵀN) P = Nᵀ Q, Cholesky-solved. The dense colPivHouseholderQr
    // it replaces is better conditioned but O(n*n_poles^2); the banded Cholesky is
    // ~O(n*p^2) -> linear in the number of points (#37/#39 analog for approximation).
    // All `dim` right-hand sides (columns of B) are solved with one factorization.
    template <typename T>
    auto solve_approx_banded(const MatrixX<T> &N, const MatrixX<T> &B) -> MatrixX<T>
    {
        const MatrixX<T> rhs = N.transpose() * B;
        if (N.rows() < approx_sparse_threshold)
        {
            const MatrixX<T> C = N.transpose() * N;
            return C.ldlt().solve(rhs);
        }
        const Eigen::SparseMatrix<T> Ns = N.sparseView();
        Eigen::SparseMatrix<T> C = (Ns.transpose() * Ns).pruned();
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<T>, Eigen::Lower, Eigen::NaturalOrdering<int>> solver;
        solver.compute(C);
        return solver.solve(rhs);
    }
    /**
     * @brief Reject ill-posed approximation sizes, consistently for every point-set
     * entry point (curve overloads previously checked this in only one place).
     *
     * A degree-p B-spline needs at least @c p+1 control points (same requirement as
     * @c check_curve), and an approximation cannot have more poles than data points
     * (it would no longer be a least-squares problem). Surfaces enforce the analogous
     * checks in bssapprox.h.
     */
    inline void check_approx_sizes(size_t n_poles, size_t p, size_t n_pts)
    {
        if (n_poles < p + 1)
        {
            throw std::length_error(
                "approx: a degree-" + std::to_string(p) + " B-spline needs at least " +
                std::to_string(p + 1) + " poles (got " + std::to_string(n_poles) + ")");
        }
        if (n_poles > n_pts)
        {
            throw std::length_error(
                "approx: n_poles (" + std::to_string(n_poles) +
                ") must not exceed the number of points (" + std::to_string(n_pts) + ")");
        }
    }

    // Default starting pole count for the auto-sized curve approximations:
    // default_poles_per_degree * degree. Heuristic shared by every overload that
    // does not take n_poles explicitly.
    inline size_t default_n_poles(size_t p) { return p * default_poles_per_degree; }
    /**
     * @brief Approximate a set of points with exact matchin at bounds
     * 
     * @tparam T 
     * @tparam dim 
     * @param pts     : point set to approximate
     * @param p       : curve's degree
     * @param n_poles : desired poles number
     * @param u       : point parameter on curve
     * @param k_flat  : curve's parametrization
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx_bound_fixed(const std::vector<std::array<T, dim>> &pts, size_t p, size_t n_poles, const std::vector<T> &u, const std::vector<T> &k_flat) -> BSCurve<T, dim>
    {
        check_approx_sizes(n_poles, p, pts.size());
        auto n_params = int(u.size());

        // Banded one-pass assembly (A2.3): each interior collocation row has only
        // p+1 non-zero basis values (columns [span-p, span]); fill_basis_row writes
        // exactly those via a single ders_basis_funs pass instead of n_poles
        // recursive basis_function calls. We fill the full-width rows, then split off
        // the two fixed boundary columns (poles P0 and P_{n-1}) into the RHS.
        MatrixX<T> N_full(n_params - 2, n_poles);
        N_full.setZero();
        for (int i = 0; i < n_params - 2; i++)
            fill_basis_row(N_full, Eigen::Index(i), u[i + 1], k_flat, p, size_t{0});

        MatrixX<T> N = N_full.middleCols(1, n_poles - 2);
        auto Nbegin = N_full.col(0);
        auto Nend = N_full.col(n_poles - 1);

        auto p_begin = pts.front();
        auto p_end = pts.back();

        auto n_pt = pts.size();

        // Batched RHS: the fixed boundary poles are moved to the right-hand side,
        // one column per spatial component, all solved with one factorization.
        MatrixX<T> B(Eigen::Index(n_pt - 2), Eigen::Index(dim));
        for (int d = 0; d < int(dim); d++)
            for (int i = 0; i < int(n_pt) - 2; i++)
                B(i, d) = pts[i + 1][d] - p_begin[d] * Nbegin(i) - p_end[d] * Nend(i);

        const MatrixX<T> X = solve_approx_banded(N, B); // (n_poles-2) x dim

        std::vector<std::array<T, dim>> poles(n_poles);
        for (int d = 0; d < int(dim); d++)
            for (int i = 1; i < int(n_poles) - 1; i++)
                poles[i][d] = X(i - 1, d);
        poles.front() = pts.front();
        poles.back() = pts.back();

        return BSCurve<T,dim>(poles, k_flat, p);
    }
    /**
     * @brief Approximate a point set
     * 
     * @tparam T 
     * @tparam dim 
     * @param pts : point set to approximate
     * @param p       : curve's degree
     * @param n_poles : desired poles number
     * @param u       : point parameter on curve
     * @param k_flat  : curve's parametrization
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const std::vector<std::array<T, dim>> &pts, size_t p, size_t n_poles, const std::vector<T> &u, const std::vector<T> &k_flat) -> BSCurve<T, dim>
    {
        check_approx_sizes(n_poles, p, pts.size());
        MatrixX<T> N(u.size(), n_poles);
        build_poles_matrix<T, 1>(k_flat, u, p, n_poles, N);

        auto n_pt = pts.size();

        // Batched RHS: one column per spatial component, all solved with one
        // factorization of the banded normal equations.
        const Eigen::Index n_comp = Eigen::Index(dim);
        MatrixX<T> B(Eigen::Index(n_pt), n_comp);
        for (int d = 0; d < int(dim); d++)
            for (int i = 0; i < int(n_pt); i++)
                B(i, d) = pts[i][d];

        const MatrixX<T> X = solve_approx_banded(N, B); // n_poles x dim

        std::vector<std::array<T, dim>> poles(n_poles);
        for (int d = 0; d < int(dim); d++)
            for (int i = 0; i < int(n_poles); i++)
                poles[i][d] = X(i, d);

        return BSCurve<T,dim>(poles, k_flat, p);
    }
    /**
     * @brief Approximate a point set, the curve's parametrization is automaticaly computed
     * 
     * @tparam T 
     * @tparam dim 
     * @param pts     : point set to approximate
     * @param p       : curve's degree
     * @param n_poles : desired poles number
     * @param u       : point parameter on curve
     * @param fix_bound : force match on bounds
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const std::vector<std::array<T, dim>> &pts, size_t p, size_t n_poles, const std::vector<T> &u, bool fix_bound) -> BSCurve<T, dim>
    {
        // Reject ill-posed sizes before building the knot vector: with n_poles < p+1
        // the (n-p) term in build_simple_mult_flat_knots underflows (size_t).
        check_approx_sizes(n_poles, p, pts.size());

        auto k_flat = build_simple_mult_flat_knots(u.front(),u.back(),n_poles,p);

        if (fix_bound)
        {
            return approx_bound_fixed(pts, p, n_poles, u, k_flat);
        }
        else
        {
            return approx(pts, p, n_poles, u, k_flat);
        }
    }

    template <typename T, size_t dim>
    auto refine_approx(const points_vector<T, dim> &pts, const std::vector<T> &u,const BSCurve<T, dim> &crv,bool fix_bound, T d_max = approx_dev_max<T>, T d_avg = approx_dev_avg<T>, size_t n_max = approx_max_iter)  -> BSCurve<T, dim>
    {
        auto n_pts = pts.size();
        auto n_poles = crv.poles().size();
        auto p = crv.degree();
        // A starting fit that already meets the tolerance is returned as is: its
        // worst point is then only round-off, whose place depends on the platform,
        // and a knot inserted there would make knots and poles platform dependent.
        {
            T d_avg_{}, d_max_{};
            for (size_t j{}; j < n_pts; j++)
            {
                auto d = norm(crv(u[j]) - pts[j]);
                d_avg_ += d;
                d_max_ = std::max(d_max_, d);
            }
            d_avg_ /= n_pts;
            if (d_max_ < d_max && d_avg_ < d_avg)
                return crv;
        }
        BSCurve<T, dim> crv_refined{crv};
        // A candidate knot is only inserted when the worst point sits "well inside"
        // a span, i.e. at least this fraction of the span away from both its knots.
        // This avoids stacking a new knot right on top of an existing one; it is a
        // placement filter only and must NOT influence the stop criterion.
        constexpr T min_span_fraction = approx_min_span_fraction<T>;
        for (size_t i {} ; i < n_max; i++)
        {
            // Stop-criterion statistics: the TRUE max/average deviation over ALL
            // points (C1: d_avg_ used to accumulate only record-breaking distances;
            // C2: d_max_ used to ignore points near a knot, masking unmet tolerance).
            T d_avg_{}, d_max_{};
            // Knot-insertion candidate: the worst point that is well inside a span.
            T d_insert{}, u_max{-1};
            std::vector<T> knots{crv_refined.knotsFlats()};

            for(size_t j {} ; j < n_pts ; j++)
            {
                auto u_ = u[j];
                auto d = norm(crv_refined(u_)-pts[j]);

                // (a) true deviation over every point -> drives the stop criterion
                d_avg_ += d;
                if (d > d_max_)
                    d_max_ = d;

                // (b) where to insert next: worst point not too close to a knot
                if (d > d_insert)
                {
                    auto it = std::lower_bound(knots.begin(), knots.end(), u_);
                    if (it == knots.end() || it == knots.begin())
                        continue;
                    auto uh = *it;
                    auto ul = *std::prev(it);
                    if (uh <= ul)
                        continue;
                    auto dul = (u_ - ul) / (uh - ul);
                    auto duh = (uh - u_) / (uh - ul);
                    if (dul > min_span_fraction && duh > min_span_fraction)
                    {
                        d_insert = d;
                        u_max = u_;
                    }
                }
            }

            d_avg_ /= pts.size();

            // No span is "open enough" for a new knot: we cannot refine further,
            // regardless of whether the tolerance is met -> do not claim convergence,
            // just stop (the returned curve reflects the best we can place).
            if (u_max < 0)
                break;

            auto it = std::lower_bound(knots.begin(), knots.end(), u_max);
            knots.insert(it, u_max);
            n_poles++;
            if (fix_bound)
            {
                crv_refined = approx_bound_fixed(pts, p, n_poles, u, knots);
            }
            else
            {
                crv_refined = approx(pts, p, n_poles, u, knots);
            }
            if (
                (d_max_ < d_max && d_avg_ < d_avg)
                || n_poles>= pts.size() - 5 // The idea of approximation id to get less pole tha  interpolation
                )
                break;
        }
        return crv_refined;
    }
    template <typename T, size_t dim>
    auto approx(const std::vector<std::array<T, dim>> &pts,const std::vector<T> &u, size_t p, bool fix_bound, T d_max = approx_dev_max<T>, T d_avg = approx_dev_avg<T>, size_t n_max = approx_max_iter) -> BSCurve<T, dim>
    {
        auto n_poles = default_n_poles(p);
        auto crv = approx(pts, p, n_poles, u, fix_bound);
        return refine_approx(pts,u,crv,fix_bound,d_max,d_avg,n_max);
    }
    /**
     * @brief Approximate a point set, the curve's poles' number and parametrization are automaticaly computed  
     * 
     * @tparam T 
     * @tparam dim 
     * @param pts : point set to approximate
     * @param p   : curve's degree
     * @param mode : curve parametrization mode
     * @param fix_bound : force match on bounds
     * @param adimensionnal : makes bound going from 0. to 1.
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const std::vector<std::array<T, dim>> &pts, size_t p, KnotsCalcMode mode, bool fix_bound, T d_max = approx_dev_max<T>, T d_avg = approx_dev_avg<T>, size_t n_max = approx_max_iter, bool adimensionnal =false) -> BSCurve<T, dim>
    {
        auto u = curve_parametrization(pts, mode, adimensionnal);
        return approx(pts,u,p,fix_bound,d_max,d_avg,n_max);
    }

    /**
     * @brief  Approximate a point set, the curve's parametrization is automaticaly computed and the bounds are matched
     * 
     * @tparam T 
     * @tparam dim 
     * @param pts  : point set to approximate
     * @param p   : curve's degree
     * @param n_poles : desired poles' number
     * @param mode   : curve parametrization mode
     * @param adimensionnal : makes bound going from 0. to 1.
     * @return auto 
     */
    template <typename T, size_t dim>
    auto approx(const std::vector<std::array<T, dim>> &pts, size_t p, size_t n_poles, KnotsCalcMode mode, bool adimensionnal =false) // -> BSCurve<T,dim>
    {
        auto u = curve_parametrization(pts, mode, adimensionnal);
        return approx(pts, p, n_poles, u, true);
    }

    // Batch approximation (#91): least-squares-fit N INDEPENDENT curves from N
    // point sets, each through the single-entity approx() above. The outer loop is
    // threshold-guarded parallel via build_batch (gate gbs::parallel_batch_min_size):
    // each build owns its normal-equations solver/poles, so the result is
    // bit-identical to a serial loop regardless of thread count. The single
    // per-curve solve stays sequential — no useful intra-build parallel axis (#84).
    template <typename T, size_t dim>
    auto approx(const std::vector<std::vector<std::array<T, dim>>> &pts_lst, size_t p, size_t n_poles, KnotsCalcMode mode, bool adimensionnal = false)
        -> std::vector<BSCurve<T, dim>>
    {
        return build_batch(pts_lst, [p, n_poles, mode, adimensionnal](const std::vector<std::array<T, dim>> &pts)
                           { return approx<T, dim>(pts, p, n_poles, mode, adimensionnal); });
    }

    // Sample a curve by deviation and return the point set together with its
    // parameter vector. Shared by the deviation-driven Curve overloads below.
    template <typename T, size_t dim>
    auto sample_by_deviation(const Curve<T, dim> &crv, size_t np, T deviation)
        -> std::pair<points_vector<T, dim>, std::vector<T>>
    {
        auto u_lst = deviation_based_params<T, dim>(crv, np, deviation);
        points_vector<T, dim> pts = make_points(crv, u_lst);
        std::vector<T> u{std::begin(u_lst), std::end(u_lst)};
        return {std::move(pts), std::move(u)};
    }

    // The same between the parameters u1 and u2.
    template <typename T, size_t dim>
    auto sample_by_deviation(const Curve<T, dim> &crv, T u1, T u2, size_t np, T deviation)
        -> std::pair<points_vector<T, dim>, std::vector<T>>
    {
        auto u_lst = deviation_based_params<T, dim>(crv, u1, u2, np, deviation);
        points_vector<T, dim> pts = make_points(crv, u_lst);
        std::vector<T> u{std::begin(u_lst), std::end(u_lst)};
        return {std::move(pts), std::move(u)};
    }

    // Fit a starting bound-matched approximation with n_poles, then refine it to the
    // requested tolerance (max deviation 10*tol). Shared tail of the Curve overloads.
    template <typename T, size_t dim>
    auto refine_from_points(const points_vector<T, dim> &pts, const std::vector<T> &u,
                            size_t p, size_t n_poles, T tol) -> BSCurve<T, dim>
    {
        auto crv_approx = approx(pts, p, n_poles, u, true);
        return refine_approx<T, dim>(pts, u, crv_approx, true, 10. * tol, tol);
    }
    /**
     * @brief Build a BSCurve approximation of crv, bounds approximation match crv's bounds.
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param deviation 
     * @param n_poles 
     * @param p 
     * @param mode 
     * @param np : Number of point for preliminary curve's discretization 
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T,dim> &crv, T deviation, size_t p, KnotsCalcMode mode, size_t np = approx_sample_count) -> BSCurve<T, dim>
    {
        auto pts = discretize(crv,np,deviation);
        return approx(pts,p,mode,true);
    }

    /**
     * @brief  Build a BSCurve approximation of crv, bounds approximation match crv's bounds.
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param deviation 
     * @param n_poles 
     * @param p 
     * @param mode 
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T,dim> &crv, T deviation,  size_t n_poles, size_t p, KnotsCalcMode mode) -> BSCurve<T, dim>
    {
        if(n_poles < p + 1)
        {
            throw std::length_error("More poles needed for approximation");
        }
        auto np = n_poles*10; // gives a reasonable number of points for starting discretization
        auto pts = discretize(crv,np,deviation);
        return approx(pts,p,n_poles,mode);
    }

    /**
     * @brief Approximate curve with knots imposed
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param p 
     * @param n_poles 
     * @param k_flat 
     * @param deviation 
     * @param np 
     * @param n_max_pts 
     * @return auto 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T, dim> &crv, size_t p, size_t n_poles, std::vector<T> k_flat, T deviation, size_t np, size_t n_max_pts = approx_max_sample_points)
    {
        auto u_lst = deviation_based_params<T, dim>(crv, np,deviation,n_max_pts);
        std::vector<T> u{std::begin(u_lst), std::end(u_lst)};
        auto pts = make_points(crv,u_lst);
        return approx_bound_fixed<T,dim>(pts,p,n_poles,u,k_flat);
    }
    /**
     * @brief Approximate curve respecting original curve's parametrization
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param deviation 
     * @param tol : global tolerance, max tol = 10 * tol
     * @param p   : approximation curve's degree
     * @param np  : number of point for first approximation
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T,dim> &crv, T deviation,T tol, size_t p, size_t np = approx_sample_count) -> BSCurve<T, dim>
    {
        auto [pts, u] = sample_by_deviation(crv, np, deviation);
        return refine_from_points(pts, u, p, std::max<size_t>(np / 3, p + 1), tol);
    }
    /**
     * @brief Approximate curve respecting original curve's parametrization
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param deviation 
     * @param tol : global tolerance, max tol = 10 * tol
     * @param p   : approximation curve's degree
     * @param np  : number of point for first approximation
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T,dim> &crv, T deviation,T tol, size_t p, size_t n_poles, size_t np) -> BSCurve<T, dim>
    {
        auto [pts, u] = sample_by_deviation(crv, np, deviation);
        return refine_from_points(pts, u, p, n_poles, tol);
    }
    /**
     * @brief Approximate curve respecting original curve's parametrization between params u1 and u2
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv 
     * @param u1 
     * @param u2 
     * @param deviation 
     * @param tol 
     * @param p 
     * @param np 
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T,dim> &crv, T u1, T u2, T deviation,T tol, size_t p, size_t np = approx_sample_count) -> BSCurve<T, dim>
    {
        if (!(u1 < u2))
            throw std::invalid_argument("approx: u1 < u2 required");
        auto [pts, u] = sample_by_deviation(crv, u1, u2, np, deviation);
        return refine_from_points(pts, u, p, default_n_poles(p), tol);
    }

    template <typename T, size_t dim>
    auto approx(
        const Curve<T,dim> &crv,
        const std::function<std::array<T,dim>(const std::array<T,dim>&)> &trf_func, 
        T deviation,
        T tol, 
        size_t p, 
        size_t np = approx_sample_count
        ) -> BSCurve<T, dim>
    {
        auto [pts, u] = sample_by_deviation(crv, np, deviation);
        std::transform(
            GBS_PAR_EXEC
            pts.begin(),
            pts.end(),
            pts.begin(),
            trf_func
        );
        return refine_from_points(pts, u, p, default_n_poles(p), tol);
    }

    /**
     * @brief Approximate curve with uniformly spaced points
     * 
     * @tparam T 
     * @tparam dim 
     * @param crv: curve 
     * @param p  : degree
     * @param np : nomber of points
     * @return BSCurve<T, dim> 
     */
    template <typename T, size_t dim>
    auto approx(const Curve<T,dim> &crv, size_t p, size_t np ) -> BSCurve<T, dim>
    {
        auto u_lst = uniform_distrib_params<T, dim>(crv, np);
        auto pts = make_points(crv,u_lst);
        auto n_poles = default_n_poles(p);
        std::vector<T> u{ std::begin(u_lst), std::end(u_lst) };
        return approx(pts, p, n_poles, u, true);
    }
} // namespace gbs