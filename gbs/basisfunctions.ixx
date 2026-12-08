#pragma once
// Plain header; the C++20 module unit basis_functions is gbs/modules/basisfunctions.cppm
// (module directives may not sit inside preprocessor conditionals, P1857 / clang >= 23).
#include <gbs/gbslib.h>
#include  <vector>
#include  <utility>
#include <gbs/execution.h>
#include  <algorithm>
#include  <cmath>
#include  <cassert>

#ifndef GBS_USE_MODULES
    #include "vecop.ixx"
    #include "math.ixx"
#endif

#ifndef GBS_MODULE_EXPORT
    #define GBS_MODULE_EXPORT
#endif

GBS_MODULE_EXPORT namespace gbs
{
    /**
     * @brief Basis function used to compute BSpline
     *
     * @tparam InIt
     * @tparam T
     * @param u  Parameter on BSpline object
     * @param it Flat knots iterator
     * @param p  BSpline object degree
     * @param _Last Container's end
     * @return T
     */
    template <std::input_iterator InIt, std::floating_point T>
    T basis_function(T u, const InIt &it, size_t p, const InIt &last)
    {
        auto u_last = *std::next(last, -1);

        T ui = *it;
        T ui1 = *std::next(it, 1);
        if (p == 0)
        {
            return ((ui <= u) && (u < ui1)) || (std::abs(ui1 - u_last) < knot_eps<T> && std::abs(u - u_last) < knot_eps<T>)
                       ? T(1.)
                       : T(0.);
        }
        else
        {
            T uip = *std::next(it, p);
            T ui1p = *std::next(it, p + 1);
            T C1 = (uip - ui);
            T C2 = (ui1p - ui1);
            if (C1 > knot_eps<T>)
            {
                C1 = (u - ui) / C1;
                C1 *= basis_function(u, it, p - 1, last);
            }
            if (C2 > knot_eps<T>)
            {
                C2 = (ui1p - u) / C2;
                C2 *= basis_function(u, std::next(it, 1), p - 1, last);
            }
            return C1 + C2;
        }
    }

    /**
     * @brief Basis function used to compute BSpline's derivatives
     *
     * @tparam InIt
     * @tparam T
     * @param u   Parameter on BSpline object
     * @param it  Flat knots iterator
     * @param p   BSpline object degree
     * @param d   Derivative order
     * @param _Last
     * @return T
     */
    template <std::input_iterator InIt, std::floating_point T>
    T basis_function(T u, const InIt &it, size_t p, size_t d, const InIt &last)
    {
        if (d == 0)
        {
            return basis_function(u, it, p, last);
        }
        else if (d > p)
        {
            return T(0.);
        }
        else
        {
            T ui = *it;
            T ui1 = *std::next(it, 1);
            T uip = *std::next(it, p);
            T ui1p = *std::next(it, p + 1);
            T C1 = (uip - ui);
            T C2 = (ui1p - ui1);
            if (C1 > knot_eps<T>)
            {
                C1 = basis_function(u, it, p - 1, d - 1, last) / C1;
            }
            if (C2 > knot_eps<T>)
            {
                C2 = basis_function(u, std::next(it, 1), p - 1, d - 1, last) / C2;
            }
            return p * (C1 - C2);
        }
    }

    template <typename T>
    auto basis_funcs(size_t i, size_t p, T u, const std::vector<T> &k, std::vector<T>& N)
    {

        std::vector<T> left(p+1), right(p+1);
        T saved{}, temp{};
        N[0] = static_cast<T>(1.);
        for(size_t j{1}; j <= p; j++)
        {
            left[j]  = u - k[i+1-j];
            right[j] = k[i+j] - u;
            saved = 0.0;
            for( size_t r{0}; r <j; r++)
            {
                temp = N[r] / (right[r+1]+left[j-r]);
                N[r] = saved + right[r+1]*temp;
                saved = left[j-r]*temp;
            }
            N[j] = saved;
        }
    }

    // bspline_stack_max_degree is defined in gbs/gbsconstants.h.
    //
    // The basis evaluators below (A2.2, A2.3) keep their working storage on the
    // stack up to bspline_stack_max_degree, and run the very same algorithm on
    // heap storage above it: O(p^2) at any degree. The algorithms are written
    // once, in `basis_detail`, over a scratch type: stack_scratch gives the stack
    // instantiation the shape the evaluators always had (local arrays), so its
    // code and its results are unchanged; heap_scratch serves the high degrees,
    // through out-of-line entry points that keep the evaluators small.

    namespace basis_detail
    {
        // n values in a local array of capacity N (n <= N).
        template <typename T, std::size_t N>
        struct stack_scratch
        {
            explicit stack_scratch([[maybe_unused]] std::size_t n) { assert(n <= N); }
            T &operator[](std::size_t i) { return v[i]; }
            T *data() { return v; }
            T v[N];
        };

        // n values on the heap.
        template <typename T, std::size_t N>
        struct heap_scratch
        {
            explicit heap_scratch(std::size_t n) : v(n) {}
            T &operator[](std::size_t i) { return v[i]; }
            T *data() { return v.data(); }
            std::vector<T> v;
        };

        // Piegl & Tiller A2.2 (see gbs::basis_funcs).
        template <template <typename, std::size_t> class Scratch, typename T>
        void basis_funcs(size_t i, size_t p, T u, const std::vector<T> &k, T *N)
        {
            Scratch<T, bspline_stack_max_degree + 1> left(p + 1);
            Scratch<T, bspline_stack_max_degree + 1> right(p + 1);
            N[0] = T(1);
            for (size_t j = 1; j <= p; ++j)
            {
                left[j]  = u - k[i + 1 - j];
                right[j] = k[i + j] - u;
                T saved = T(0);
                for (size_t r = 0; r < j; ++r)
                {
                    T temp = N[r] / (right[r + 1] + left[j - r]);
                    N[r] = saved + right[r + 1] * temp;
                    saved = left[j - r] * temp;
                }
                N[j] = saved;
            }
        }

        // Piegl & Tiller A2.3 (see gbs::ders_basis_funs).
        template <template <typename, std::size_t> class Scratch, typename T>
        void ders_basis_funs(size_t i, size_t p, size_t n, T u, const std::vector<T> &k, T *ders)
        {
            const size_t s = p + 1; // row stride of the triangular work arrays
            Scratch<T, (bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)> ndu(s * s);
            Scratch<T, 2 * (bspline_stack_max_degree + 1)> a(2 * s);
            Scratch<T, bspline_stack_max_degree + 1> left(s);
            Scratch<T, bspline_stack_max_degree + 1> right(s);
            auto NDU = [&](size_t r, size_t c) -> T & { return ndu[r * s + c]; };
            auto A   = [&](size_t r, size_t c) -> T & { return a[r * s + c]; };

            NDU(0, 0) = T(1);
            for (size_t j = 1; j <= p; ++j)
            {
                left[j]  = u - k[i + 1 - j];
                right[j] = k[i + j] - u;
                T saved = T(0);
                for (size_t r = 0; r < j; ++r)
                {
                    NDU(j, r) = right[r + 1] + left[j - r];   // lower triangle
                    T temp = NDU(r, j - 1) / NDU(j, r);
                    NDU(r, j) = saved + right[r + 1] * temp;  // upper triangle
                    saved = left[j - r] * temp;
                }
                NDU(j, j) = saved;
            }

            // Order-0 derivatives are the basis functions themselves.
            for (size_t j = 0; j <= p; ++j)
                ders[j] = NDU(j, p);

            // Higher orders via Eq. (2.9): for each basis function index r, build the
            // coefficient table a[] up to order n.
            for (size_t r = 0; r <= p; ++r)
            {
                size_t s1 = 0, s2 = 1; // alternating rows of a[]
                A(0, 0) = T(1);
                for (size_t kk = 1; kk <= n; ++kk)
                {
                    T d = T(0);
                    const int rk = int(r) - int(kk);
                    const int pk = int(p) - int(kk);
                    if (r >= kk)
                    {
                        A(s2, 0) = A(s1, 0) / NDU(size_t(pk + 1), size_t(rk));
                        d = A(s2, 0) * NDU(size_t(rk), size_t(pk));
                    }
                    const int j1 = (rk >= -1) ? 1 : -rk;
                    const int j2 = (int(r) - 1 <= pk) ? int(kk) - 1 : int(p) - int(r);
                    for (int j = j1; j <= j2; ++j)
                    {
                        A(s2, size_t(j)) = (A(s1, size_t(j)) - A(s1, size_t(j - 1))) / NDU(size_t(pk + 1), size_t(rk + j));
                        d += A(s2, size_t(j)) * NDU(size_t(rk + j), size_t(pk));
                    }
                    if (int(r) <= pk)
                    {
                        A(s2, kk) = -A(s1, kk - 1) / NDU(size_t(pk + 1), r);
                        d += A(s2, kk) * NDU(r, size_t(pk));
                    }
                    ders[kk * (p + 1) + r] = d;
                    std::swap(s1, s2);
                }
            }

            // Multiply through by the falling-factorial factors p!/(p-k)!. Kept in T
            // (exact below 2^53, rounded per factor above) to avoid integer
            // overflow for high derivative orders at high degree.
            T fac = T(p);
            for (size_t kk = 1; kk <= n; ++kk)
            {
                for (size_t j = 0; j <= p; ++j)
                    ders[kk * (p + 1) + j] *= fac;
                fac *= T(p - kk);
            }
        }

        // d-th derivative of the non-zero basis functions (see gbs::basis_ders).
        template <template <typename, std::size_t> class Scratch, typename T>
        void basis_ders(size_t i, size_t p, size_t d, T u, const std::vector<T> &k, T *Nd)
        {
            if (d == 0)
            {
                basis_funcs<Scratch>(i, p, u, k, Nd);
                return;
            }
            Scratch<T, (bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)> ders((d + 1) * (p + 1));
            ders_basis_funs<Scratch>(i, p, d, u, k, ders.data());
            for (size_t j = 0; j <= p; ++j)
                Nd[j] = ders[d * (p + 1) + j];
        }

        // Entry points for a degree above bspline_stack_max_degree: heap
        // storage, out of line so that the evaluators keep their size.
        template <typename T>
        GBS_NOINLINE void basis_funcs_heap(size_t i, size_t p, T u, const std::vector<T> &k, T *N)
        {
            basis_funcs<heap_scratch>(i, p, u, k, N);
        }

        template <typename T>
        GBS_NOINLINE void ders_basis_funs_heap(size_t i, size_t p, size_t n, T u, const std::vector<T> &k, T *ders)
        {
            ders_basis_funs<heap_scratch>(i, p, n, u, k, ders);
        }

        template <typename T>
        GBS_NOINLINE void basis_ders_heap(size_t i, size_t p, size_t d, T u, const std::vector<T> &k, T *Nd)
        {
            basis_ders<heap_scratch>(i, p, d, u, k, Nd);
        }
    } // namespace basis_detail

    /**
     * @brief B-spline basis functions (Piegl & Tiller A2.2).
     *
     * Writes the p+1 non-zero basis functions of knot span @p i into @p N, i.e.
     * N[r] = N_{i-p+r,p}(u) for r in [0, p], in O(p^2). Working storage is on
     * the stack up to bspline_stack_max_degree, on the heap above.
     */
    template <typename T>
    void basis_funcs(size_t i, size_t p, T u, const std::vector<T> &k, T *N)
    {
        if (p <= bspline_stack_max_degree)
            basis_detail::basis_funcs<basis_detail::stack_scratch>(i, p, u, k, N);
        else
            basis_detail::basis_funcs_heap(i, p, u, k, N);
    }

    /**
     * @brief Basis functions and derivatives (Piegl & Tiller A2.3, "The NURBS
     *        Book").
     *
     * Computes every derivative order 0..n (n <= p) of the p+1 non-zero basis
     * functions of knot span @p i in a single O(p*(p+n)) pass. Output @p ders is
     * row-major of shape (n+1) x (p+1): ders[r*(p+1)+j] = d^r N_{i-p+j,p}/du^r.
     * Working storage is on the stack up to bspline_stack_max_degree, on the
     * heap above.
     */
    template <typename T>
    void ders_basis_funs(size_t i, size_t p, size_t n, T u, const std::vector<T> &k, T *ders)
    {
        if (p <= bspline_stack_max_degree)
            basis_detail::ders_basis_funs<basis_detail::stack_scratch>(i, p, n, u, k, ders);
        else
            basis_detail::ders_basis_funs_heap(i, p, n, u, k, ders);
    }

    /**
     * @brief d-th derivative of the non-zero basis functions.
     *
     * Fills Nd[0..p] with d^d N_{i-p+j,p}/du^d for j in [0, p], d <= p. Uses the
     * cheap A2.2 pass for d == 0 and the one-pass A2.3 otherwise. Working
     * storage is on the stack up to bspline_stack_max_degree, on the heap above.
     */
    template <typename T>
    void basis_ders(size_t i, size_t p, size_t d, T u, const std::vector<T> &k, T *Nd)
    {
        if (p <= bspline_stack_max_degree)
            basis_detail::basis_ders<basis_detail::stack_scratch>(i, p, d, u, k, Nd);
        else
            basis_detail::basis_ders_heap(i, p, d, u, k, Nd);
    }

    template <typename T>
    auto find_span(size_t n, size_t p, T u, const std::vector<T> &k)
    {
        // Piegl & Tiller, "The NURBS Book", Algorithm A2.1 (FindSpan). Returns
        // the knot span s (as an iterator into k) such that k[s] <= u < k[s+1].
        //
        // Call convention: gbs passes `n` = the NUMBER of control points
        // (poles). The book's parameter is the *last* control-point index,
        // n_book = n - 1, the valid spans are [p, n_book] = [p, n-1], and the
        // upper-domain special case is u == k[n_book + 1] -> span n_book. Using
        // n_book here makes the returned span ALREADY in [p, n-1], so callers
        // no longer need the compensating min(i, k.size()-p-2) clamp (issue #42)
        // and evaluation no longer runs off the end of `poles` at u == last knot
        // (issue #46).
        //
        // The half-open convention (u < k[i+1]) matches basis_function, which is
        // what makes span reduction correct for DERIVATIVES at knots of
        // multiplicity > 1 (a plain lower_bound returns the left span there,
        // which is consistent for values but not for one-sided derivatives).
        const size_t n_book = (n > 0) ? n - 1 : 0; // book's n = last pole index
        if (u >= k[n_book + 1])
            return std::next(k.begin(), n_book);
        auto low = p, high = n_book + 1, mid = (low + high) / 2;
        while (u < k[mid] || u >= k[mid + 1])
        {
            if (u < k[mid]) high = mid;
            else            low  = mid;
            auto next_mid = (low + high) / 2;
            if (next_mid == mid) // no progress: u out of domain or degenerate
                break;           // knot vector. Return the closest span instead
            mid = next_mid;      // of looping forever (valid inputs converge
        }                        // before this ever triggers).
        return std::next(k.begin(), mid);
    }

    template <typename T>
    auto find_span_range(size_t n, size_t p, T u, const std::vector<T> &k)
    {
        // find_span is now faithful to A2.1 (span already in [p, n-1]), so the
        // former min(i2, k.size()-p-2) clamp is redundant — see issue #42.
        size_t i2 = find_span(n, p, u, k) - k.begin();
        size_t i1 = (i2 > p) ? i2 - p : 0;

        return std::make_pair(i1,i2);
    }

    // template <typename T>
    // auto eval_index_span(size_t n, size_t p, T u, const std::vector<T> &k, size_t d, bool use_span_reduction, size_t &i_min, size_t &i_max)
    // {
    //     if (use_span_reduction)//Reducing span for few pole makes things worst
    //     {
    //         i_max = find_span(n, p, u, k) - k.begin();
    //         i_max = std::min(i_max, k.size() - p - 2);
    //         i_min = std::max(int(0),int(i_max-p));
    //     }
    // }

    template <typename T>
    T basis_function(T u, size_t i, size_t p, size_t d, const std::vector<T> &k)
    {
        return basis_function(u, std::next(k.begin(), i), p, d, k.end());
    }

    namespace basis_detail
    {
        // The derivative evaluators below keep the prologue they had before the
        // heap path existed (output zeroed, knot span found), then choose the
        // storage. Their work on the span is written once here, over the
        // scratch storage. The *_heap entry points are its heap instantiations,
        // out of line, and return their points by value: a caller's pointer
        // passed to an out-of-line function escapes, and the inlined stack path
        // could no longer keep its sums in registers. Both rules keep the stack
        // path as fast as it was where it is inlined (curve derivatives were up
        // to 35 % slower without them).

        // The value evaluators choose the storage first: their result comes back
        // by value, nothing escapes, and so they stay as fast as before.
        template <template <typename, std::size_t> class Scratch, typename T, size_t dim>
        auto eval_value(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t d) -> std::array<T, dim>
        {
            std::array<T, dim> pt;
            pt.fill(T(0));
            if (d > p)
                return pt; // derivative order above degree => identically zero

            const size_t n_poles = poles.size();
            const size_t i = find_span(n_poles, p, u, k) - k.begin();
            const size_t i_min = (i >= p) ? i - p : 0;

            Scratch<T, bspline_stack_max_degree + 1> Nd(p + 1);
            basis_ders<Scratch>(i, p, d, u, k, Nd.data());
            for (size_t r = 0; r <= p; ++r)
            {
                const T N = Nd[r];
                const auto &pole = poles[i_min + r];
                for (size_t c = 0; c < dim; ++c)
                    pt[c] += N * pole[c];
            }

            return pt;
        }

        template <typename T, size_t dim>
        GBS_NOINLINE auto eval_value_heap(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t d) -> std::array<T, dim>
        {
            return eval_value<heap_scratch>(u, k, poles, p, d);
        }

        // Adds the derivatives of orders 0..du on span i to CK[0..du].
        template <template <typename, std::size_t> class Scratch, typename T, size_t dim>
        void ders_span(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t du, size_t i, size_t i_min, std::array<T, dim> *CK)
        {
            Scratch<T, (bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)> ders((du + 1) * (p + 1));
            ders_basis_funs<Scratch>(i, p, du, u, k, ders.data());
            for (size_t kk = 0; kk <= du; ++kk)
                for (size_t r = 0; r <= p; ++r)
                {
                    const T N = ders[kk * (p + 1) + r];
                    const auto &pole = poles[i_min + r];
                    for (size_t c = 0; c < dim; ++c)
                        CK[kk][c] += N * pole[c];
                }
        }

        template <typename T, size_t dim>
        GBS_NOINLINE auto ders_span_heap(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t n, size_t i, size_t i_min) -> std::vector<std::array<T, dim>>
        {
            std::vector<std::array<T, dim>> CK(n + 1, std::array<T, dim>{});
            ders_span<heap_scratch>(u, k, poles, p, std::min(n, p), i, i_min, CK.data());
            return CK;
        }
    } // namespace basis_detail

    /**
     * @brief BSpline curve evaluation: value or d-th derivative
     * 
     * One pass of A2.2 (value) or A2.3 (derivative) over the p+1 basis
     * functions of the knot span containing u, O(p^2): allocation-free up to
     * bspline_stack_max_degree, on heap buffers above. Only those p+1 functions
     * are non-zero, so the sum is always span-reduced regardless of
     * `use_span_reduction` (the parameter is kept for API compatibility):
     * functions outside the span contribute exact zero.
     *
     * @tparam T 
     * @tparam dim 
     * @param u parameter on curve
     * @param k flat knots
     * @param poles poles
     * @param p degree
     * @param d derivative order
     * @param use_span_reduction 
     * @return std::array<T, dim> 
     */
    template <typename T, size_t dim>
    auto eval_value_decasteljau(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t d = 0,bool use_span_reduction =true) -> std::array<T, dim>
    {
        if (p <= bspline_stack_max_degree)
            return basis_detail::eval_value<basis_detail::stack_scratch>(u, k, poles, p, d);
        return basis_detail::eval_value_heap(u, k, poles, p, d);
    }

    /**
     * @brief BSpline curve derivatives of all orders 0..n in a single pass.
     *
     * Computes C^(k)(u) for k in [0, n] and writes them into CK[0..n] (caller
     * provides storage for n+1 points). A single A2.3 pass (allocation-free up
     * to bspline_stack_max_degree) yields every derivative order at once, so
     * this replaces n+1 separate eval_value_decasteljau calls. Orders above the
     * degree are exactly zero.
     *
     * @param CK output buffer of at least n+1 points
     */
    template <typename T, size_t dim>
    void eval_ders_decasteljau(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t n, std::array<T, dim> *CK)
    {
        for (size_t kk = 0; kk <= n; ++kk)
            CK[kk].fill(T(0));

        const size_t du = std::min(n, p); // orders above the degree stay zero
        const size_t n_poles = poles.size();
        const size_t i = find_span(n_poles, p, u, k) - k.begin();
        const size_t i_min = (i >= p) ? i - p : 0;

        if (p <= bspline_stack_max_degree)
            basis_detail::ders_span<basis_detail::stack_scratch>(u, k, poles, p, du, i, i_min, CK);
        else
        {
            const auto H = basis_detail::ders_span_heap(u, k, poles, p, n, i, i_min);
            for (size_t kk = 0; kk <= n; ++kk)
                CK[kk] = H[kk];
        }
    }

    namespace basis_detail
    {
        template <template <typename, std::size_t> class Scratch, typename T, size_t dim>
        void eval_rational_ders(T u, const std::vector<T> &k, const points_vector<T, dim + 1> &poles, size_t p, size_t n, std::array<T, dim> *CK)
        {
            Scratch<std::array<T, dim + 1>, bspline_stack_max_degree + 1> Aders(n + 1);
            eval_ders_decasteljau<T, dim + 1>(u, k, poles, p, n, Aders.data());

            const T w0 = Aders[0].back();
            for (size_t kk = 0; kk <= n; ++kk)
            {
                std::array<T, dim> v;
                for (size_t c = 0; c < dim; ++c)
                    v[c] = Aders[kk][c];
                for (size_t i = 1; i <= kk; ++i)
                {
                    const T b = binomial_law<T>(kk, i) * Aders[i].back();
                    for (size_t c = 0; c < dim; ++c)
                        v[c] -= b * CK[kk - i][c];
                }
                for (size_t c = 0; c < dim; ++c)
                    CK[kk][c] = v[c] / w0;
            }
        }

        template <typename T, size_t dim>
        GBS_NOINLINE auto eval_rational_ders_heap(T u, const std::vector<T> &k, const points_vector<T, dim + 1> &poles, size_t p, size_t n) -> std::vector<std::array<T, dim>>
        {
            std::vector<std::array<T, dim>> CK(n + 1);
            eval_rational_ders<heap_scratch, T, dim>(u, k, poles, p, n, CK.data());
            return CK;
        }
    } // namespace basis_detail

    /**
     * @brief Rational BSpline curve derivatives of all orders 0..n in one pass.
     *
     * Piegl & Tiller A4.2 ("The NURBS Book"): evaluate the homogeneous curve
     * derivatives Aders[0..n] (numerator) and the weight derivatives wders[0..n]
     * once via eval_ders_decasteljau on the weighted poles, then apply the
     * rational quotient rule. Writes the projected derivatives into CK[0..n].
     * The table Aders is on the stack up to bspline_stack_max_degree orders, on
     * the heap above (one pass at any order).
     *
     * @param poles weighted poles (last coordinate is the weight)
     * @param CK    output buffer of at least n+1 points
     */
    template <typename T, size_t dim>
    void eval_rational_ders(T u, const std::vector<T> &k, const points_vector<T, dim + 1> &poles, size_t p, size_t n, std::array<T, dim> *CK)
    {
        if (n <= bspline_stack_max_degree)
            basis_detail::eval_rational_ders<basis_detail::stack_scratch, T, dim>(u, k, poles, p, n, CK);
        else
        {
            const auto H = basis_detail::eval_rational_ders_heap<T, dim>(u, k, poles, p, n);
            for (size_t kk = 0; kk <= n; ++kk)
                CK[kk] = H[kk];
        }
    }

    namespace basis_detail
    {
        // Adds the mixed derivatives (0..du, 0..dv) on spans (i, j) to SKL.
        template <template <typename, std::size_t> class Scratch, typename T, size_t dim>
        void ders_span(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const std::vector<std::array<T, dim>> &poles, size_t p, size_t q, size_t nv, size_t du, size_t dv, size_t i, size_t j, size_t i_min, size_t j_min, std::array<T, dim> *SKL)
        {
            const size_t n_polesU = ku.size() - p - 1;
            Scratch<T, (bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)> dersU((du + 1) * (p + 1));
            Scratch<T, (bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)> dersV((dv + 1) * (q + 1));
            ders_basis_funs<Scratch>(i, p, du, u, ku, dersU.data());
            ders_basis_funs<Scratch>(j, q, dv, v, kv, dersV.data());
            // (a derivative along v from the poles less the first pole of their column in the
            // span, one along u only from the poles less the first of their row: the derivatives
            // of the basis functions sum to zero, and the differences of poles close to one
            // another are exact, where the poles themselves carry the rounding of their
            // coordinates, which the derivatives of the basis functions, of the order of the
            // degree over the knot interval, would amplify; next to a side of a surface that does
            // not move, its poles equal, that rounding is all the derivative across it)
            for (size_t ku_ = 0; ku_ <= du; ++ku_)
                for (size_t kv_ = 0; kv_ <= dv; ++kv_)
                {
                    auto &dst = SKL[ku_ * (nv + 1) + kv_];
                    const size_t first = n_polesU * j_min;
                    for (size_t rj = 0; rj <= q; ++rj)
                    {
                        const T nvw = dersV[kv_ * (q + 1) + rj];
                        const size_t row = n_polesU * (j_min + rj);
                        if (kv_ > 0)
                            for (size_t ri = 0; ri <= p; ++ri)
                            {
                                const T w = dersU[ku_ * (p + 1) + ri] * nvw;
                                const auto &pole = poles[i_min + ri + row], &ref = poles[i_min + ri + first];
                                for (size_t c = 0; c < dim; ++c)
                                    dst[c] += w * (pole[c] - ref[c]);
                            }
                        else if (ku_ > 0)
                        {
                            const auto &ref = poles[i_min + row];
                            for (size_t ri = 0; ri <= p; ++ri)
                            {
                                const T w = dersU[ku_ * (p + 1) + ri] * nvw;
                                const auto &pole = poles[i_min + ri + row];
                                for (size_t c = 0; c < dim; ++c)
                                    dst[c] += w * (pole[c] - ref[c]);
                            }
                        }
                        else
                            for (size_t ri = 0; ri <= p; ++ri)
                            {
                                const T w = dersU[ku_ * (p + 1) + ri] * nvw;
                                const auto &pole = poles[i_min + ri + row];
                                for (size_t c = 0; c < dim; ++c)
                                    dst[c] += w * pole[c];
                            }
                    }
                }
        }

        template <typename T, size_t dim>
        GBS_NOINLINE auto ders_span_heap(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const std::vector<std::array<T, dim>> &poles, size_t p, size_t q, size_t nu, size_t nv, size_t du, size_t dv, size_t i, size_t j, size_t i_min, size_t j_min) -> std::vector<std::array<T, dim>>
        {
            std::vector<std::array<T, dim>> SKL((nu + 1) * (nv + 1), std::array<T, dim>{});
            ders_span<heap_scratch>(u, v, ku, kv, poles, p, q, nv, du, dv, i, j, i_min, j_min, SKL.data());
            return SKL;
        }
    } // namespace basis_detail

    /**
     * @brief BSpline surface mixed derivatives, all orders up to (nu, nv), one pass.
     *
     * Computes S^(ku,kv)(u, v) for ku in [0, nu], kv in [0, nv] and writes them
     * row-major into SKL: SKL[ku*(nv+1)+kv]. A single A2.3 pass per parametric
     * direction yields every order, replacing (nu+1)*(nv+1) separate evaluations.
     * Mixed orders above the respective degree are exactly zero. Allocation-free
     * up to bspline_stack_max_degree in both directions, on heap buffers above.
     *
     * @param SKL output buffer of at least (nu+1)*(nv+1) points
     */
    template <typename T, size_t dim>
    void eval_ders_decasteljau(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const std::vector<std::array<T, dim>> &poles, size_t p, size_t q, size_t nu, size_t nv, std::array<T, dim> *SKL)
    {
        for (size_t a = 0; a <= nu; ++a)
            for (size_t b = 0; b <= nv; ++b)
                SKL[a * (nv + 1) + b].fill(T(0));

        const size_t du = std::min(nu, p);
        const size_t dv = std::min(nv, q);
        const size_t n_polesU = ku.size() - p - 1;
        const size_t n_polesV = kv.size() - q - 1;

        const size_t i = find_span(n_polesU, p, u, ku) - ku.begin();
        const size_t j = find_span(n_polesV, q, v, kv) - kv.begin();
        const size_t i_min = (i >= p) ? i - p : 0;
        const size_t j_min = (j >= q) ? j - q : 0;

        if (p <= bspline_stack_max_degree && q <= bspline_stack_max_degree)
            basis_detail::ders_span<basis_detail::stack_scratch>(u, v, ku, kv, poles, p, q, nv, du, dv, i, j, i_min, j_min, SKL);
        else
        {
            const auto H = basis_detail::ders_span_heap(u, v, ku, kv, poles, p, q, nu, nv, du, dv, i, j, i_min, j_min);
            for (size_t m = 0; m < H.size(); ++m)
                SKL[m] = H[m];
        }
    }

    /**
     * @brief Rational BSpline surface mixed derivatives up to (nu, nv), one pass.
     *
     * Piegl & Tiller A4.4 ("The NURBS Book", RatSurfaceDerivs): the 2D
     * generalisation of A4.2. Evaluate the homogeneous surface derivative table
     * Aders[ku][kv] (numerator in the first dim coords, weight in the last) once
     * via eval_ders_decasteljau on the weighted poles, then apply the rational
     * quotient rule. Writes the projected derivatives row-major into
     * SKL[ku*(nv+1)+kv].
     *
     * @param poles weighted poles (last coordinate is the weight)
     * @param SKL   output buffer of at least (nu+1)*(nv+1) points
     */
    template <typename T, size_t dim>
    void eval_rational_ders(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const points_vector<T, dim + 1> &poles, size_t p, size_t q, size_t nu, size_t nv, std::array<T, dim> *SKL)
    {
        const size_t stride = nv + 1;

        // A4.4 quotient rule on the homogeneous derivative table Aders.
        const auto apply = [&](const std::array<T, dim + 1> *Aders)
        {
            const T w00 = Aders[0].back();
            for (size_t k = 0; k <= nu; ++k)
                for (size_t l = 0; l <= nv; ++l)
                {
                    std::array<T, dim> val;
                    for (size_t c = 0; c < dim; ++c)
                        val[c] = Aders[k * stride + l][c];
                    // j-direction lower-order weighted terms (i == 0)
                    for (size_t j = 1; j <= l; ++j)
                    {
                        const T b = binomial_law<T>(l, j) * Aders[j].back(); // wders[0][j]
                        for (size_t c = 0; c < dim; ++c)
                            val[c] -= b * SKL[k * stride + (l - j)][c];
                    }
                    for (size_t i = 1; i <= k; ++i)
                    {
                        const T bi = binomial_law<T>(k, i);
                        const T wi0 = Aders[i * stride].back(); // wders[i][0]
                        for (size_t c = 0; c < dim; ++c)
                            val[c] -= bi * wi0 * SKL[(k - i) * stride + l][c];
                        std::array<T, dim> v2{};
                        for (size_t j = 1; j <= l; ++j)
                        {
                            const T b2 = binomial_law<T>(l, j) * Aders[i * stride + j].back(); // wders[i][j]
                            for (size_t c = 0; c < dim; ++c)
                                v2[c] += b2 * SKL[(k - i) * stride + (l - j)][c];
                        }
                        for (size_t c = 0; c < dim; ++c)
                            val[c] -= bi * v2[c];
                    }
                    for (size_t c = 0; c < dim; ++c)
                        SKL[k * stride + l][c] = val[c] / w00;
                }
        };

        if (nu <= bspline_stack_max_degree && nv <= bspline_stack_max_degree)
        {
            // Stack buffer sized like the surface evaluator; one A2.3 pass per
            // direction fills the (nu+1)x(nv+1) homogeneous table.
            std::array<std::array<T, dim + 1>, (bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)> Aders;
            eval_ders_decasteljau<T, dim + 1>(u, v, ku, kv, poles, p, q, nu, nv, Aders.data());
            apply(Aders.data());
        }
        else
        {
            // Pathological derivative order: heap-backed table (still one pass).
            std::vector<std::array<T, dim + 1>> Aders((nu + 1) * (nv + 1));
            eval_ders_decasteljau<T, dim + 1>(u, v, ku, kv, poles, p, q, nu, nv, Aders.data());
            apply(Aders.data());
        }
    }


    // TODO Seems dead code
    /**
     * @brief BSpline curve evaluation using simple recursive basis functions
     *
     * @tparam T 
     * @tparam dim 
     * @param u parameter on curve
     * @param k flat knots
     * @param poles poles
     * @param p degree
     * @param d derivative order
     * @param use_span_reduction 
     * @return T
     */
    template <typename T, size_t dim>
    auto eval_value_decasteljau(T u, const std::vector<T> &k, const std::vector<T> &poles, size_t p, size_t d = 0,bool use_span_reduction =true) -> T
    {
        T pt{};
        size_t n = poles.size();
        size_t i_max, i_min;
        eval_index_span(n, p, u, k, d, use_span_reduction, i_min, i_max);

        for (auto i = i_min; i <= i_max; i++)
        {
            auto N = basis_function(u, i, p, d, k);
            pt += N * poles[i];
        }
        
        return pt;
    }


    template <typename T, size_t dim>
    auto eval_value_par(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p, size_t d = 0,bool use_span_reduction =true) -> std::array<T, dim>
    {
        std::array<T, dim> pt;
        pt.fill(0);
        size_t n_poles = poles.size();
        size_t i_max{n_poles-1}, i_min{0};
        if (use_span_reduction )// correct for d != 0 too: find_span is half-open-consistent and basis derivatives share the basis support
        {
            i_max = find_span(n_poles, p, u, k) - k.begin();
            i_min = (i_max > p) ? i_max - p : 0;
        }
        // The benifit of paralelization is not obvious
        std::vector<T> Ni(i_max+1-i_min);
        auto indexes = make_range(i_min,i_max);
        std::transform(
            GBS_PAR_EXEC
            indexes.begin(),
            indexes.end(),
            Ni.begin(),
            [u,p,d,&k](size_t i) {
                return basis_function(u, i, p, d, k);
            });
        
        points_vector<T, dim> poles_in_span(poles.begin()+i_min,poles.begin()+i_max+1);
        std::transform(
            GBS_PAR_EXEC
            Ni.begin(),
            Ni.end(),
            poles_in_span.begin(),
            poles_in_span.begin(),
            [](auto N_, const auto &pole_)
            {
                return pole_ * N_;
            }
        );

        // // return point<T,dim>{};        
        
        return std::reduce(
            GBS_PAR_EXEC
            poles_in_span.cbegin(),
            poles_in_span.cend()
        );

        // // auto indexes = make_range(i_min,i_max);

        // for (auto i = i_min; i <= i_max; i++)
        // {
        //     auto N = basis_function(u, i, p, d, k);
        //     // auto pole = poles[i];
        //     // for( size_t d {} ; d < dim ; d++ )
        //     // {
        //     //     pt[d] += N * pole[d];
        //     // }
        //     std::transform(
        //         // std::execution::par,
        //         poles[i].begin(),
        //         poles[i].end(),
        //         pt.begin(),
        //         pt.begin(),
        //         [&] (const auto val_, const auto tot_)
        //         {
        //             return tot_ + N * val_;
        //         }
        //     );
        // }
        
        // return pt;
    }

    template <typename T, size_t dim>
    auto eval_value_deboor_cox(T u, const std::vector<T> &k, const points_vector<T, dim> &poles, size_t p)
    {
        auto n_poles = poles.size();

        size_t i = find_span(n_poles, p, u, k) - k.begin();

        std::vector<T> N(p+1);
        basis_funcs( i, p, u, k, N );

        point<T,dim> pt{0., 0., 0.};
        
        std::for_each(N.begin(), N.end(), [&] (const auto &N_)
        {
            std::transform(
                poles[i-p].begin(),
                poles[i-p].end(),
                pt.begin(),
                pt.begin(),
                [N_] (const auto pole_coordinate, const auto pt_coordinate)
                {
                    return pt_coordinate + N_ * pole_coordinate;
                }
            );
            i++;
        });
        return pt;
    }
    namespace basis_detail
    {
        template <template <typename, std::size_t> class Scratch, typename T, size_t dim>
        std::array<T, dim> eval_value(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const std::vector<std::array<T, dim>> &poles, size_t p, size_t q, size_t du, size_t dv)
        {
            std::array<T, dim> pt;
            pt.fill(T(0));
            const size_t n_polesU = ku.size() - p - 1;
            const size_t n_polesV = kv.size() - q - 1;
            if (du > p || dv > q)
                return pt; // derivative order above degree => identically zero

            const size_t i = find_span(n_polesU, p, u, ku) - ku.begin();
            const size_t j = find_span(n_polesV, q, v, kv) - kv.begin();
            const size_t i_min = (i >= p) ? i - p : 0;
            const size_t j_min = (j >= q) ? j - q : 0;

            Scratch<T, bspline_stack_max_degree + 1> Nu(p + 1);
            Scratch<T, bspline_stack_max_degree + 1> Nv(q + 1);
            basis_ders<Scratch>(i, p, du, u, ku, Nu.data());
            basis_ders<Scratch>(j, q, dv, v, kv, Nv.data());
            for (size_t rj = 0; rj <= q; ++rj)
            {
                const T nv = Nv[rj];
                const size_t row = n_polesU * (j_min + rj);
                for (size_t ri = 0; ri <= p; ++ri)
                {
                    const T w = Nu[ri] * nv;
                    const auto &pole = poles[i_min + ri + row];
                    for (size_t c = 0; c < dim; ++c)
                        pt[c] += w * pole[c];
                }
            }
            return pt;
        }

        template <typename T, size_t dim>
        GBS_NOINLINE std::array<T, dim> eval_value_heap(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const std::vector<std::array<T, dim>> &poles, size_t p, size_t q, size_t du, size_t dv)
        {
            return eval_value<heap_scratch>(u, v, ku, kv, poles, p, q, du, dv);
        }
    } // namespace basis_detail

    /**
     * @brief BSpline surface evaluation: value or (du, dv) mixed derivative
     *
     * One-pass tensor-product evaluation: the du-th derivative of the p+1
     * non-zero u-basis functions and the dv-th derivative of the q+1 non-zero
     * v-basis functions are computed once each (A2.2/A2.3), then their outer
     * product is applied to the (p+1)x(q+1) non-zero poles. Allocation-free up
     * to bspline_stack_max_degree in both directions, on heap buffers above.
     * 
     * @tparam T 
     * @tparam dim 
     * @param u first parameter on surface
     * @param v second parameter on surface
     * @param ku first flats knots
     * @param kv second flats knots
     * @param poles poles
     * @param p u degree
     * @param q v degree
     * @param du derivative order on u
     * @param dv derivative order on v
     * @return std::array<T, dim> 
     */
    template <typename T, size_t dim>
    std::array<T, dim> eval_value_decasteljau(T u, T v, const std::vector<T> &ku, const std::vector<T> &kv, const std::vector<std::array<T, dim>> &poles, size_t p, size_t q, size_t du = 0, size_t dv = 0)
    {
        if (p <= bspline_stack_max_degree && q <= bspline_stack_max_degree)
            return basis_detail::eval_value<basis_detail::stack_scratch>(u, v, ku, kv, poles, p, q, du, dv);
        return basis_detail::eval_value_heap(u, v, ku, kv, poles, p, q, du, dv);
    }

    /**
     * @brief Utility function, add weights to poles array
     * 
     * @tparam T      : precision of curves
     * @tparam dim    : space dimension of curve (aka 1D, 2D, 3D,...)
     * @param poles   : non rational poles
     * @param weights : weights
     * @return std::vector<std::array<T, dim + 1>> : the unified poles
     */
    template <typename T, size_t dim>
    auto merge_weights(const std::vector<std::array<T, dim>> &poles, const std::vector<T> &weights) -> std::vector<std::array<T, dim + 1>>
    {
        std::vector<std::array<T, dim + 1>> p(poles.size());
        std::transform(
            GBS_PAR_EXEC
            poles.begin(), poles.end(), weights.begin(), p.begin(),
            [](const auto &v, const auto &c) {
                std::array<T, dim + 1> n;
                // std::copy(v.begin(), v.end(), n.begin());
                std::transform(v.begin(), v.end(), n.begin(),[&](const auto &v_){return v_*c;});
                n.back() = c;
                return n;
            });
        return p;
    }
    /**
     * @brief Project point with rational definition if last coord is null -> return origin point
     * 
     * @tparam T : precision of curves
     * @tparam dim : space dimension of curve (aka 1D, 2D, 3D,...)
     * @param pt : point coordinates to project
     * @return std::array<T, dim - 1> 
     */
    template <typename T, size_t dim>
    auto weight_projection(const std::array<T, dim> &pt) -> std::array<T, dim - 1>
    {
        std::array<T, dim - 1> r;
        if(pt.back()!=T{0}) 
        {
            std::transform(pt.begin(), std::next(pt.end(), -1), r.begin(), [&pt](const auto &pt_)
                           { return pt_ / pt.back(); });
        }
        else
        {
            r.fill(T{0.});
        }
        
        return r;
    }
    template <typename T, size_t dim, bool rational>
    inline auto weight_projected_pole(const point<T,dim+rational> &p) -> point<T,dim>
    {
        std::array<T, dim> r;
        if( rational )
        {
            if(p.back()!=T{0}) 
            {
                std::transform(p.begin(), std::next(p.end(), -1), r.begin(), [&p](const auto &p_)
                            { return p_ / p.back(); });
            }
            else
            {
                r.fill(T{0.});
            }
            
        }
        else
        {
            std::copy(p.begin(), p.end(), r.begin());
        }
        return r;
    }

    /**
     * @brief 
     * 
     * @tparam T 
     * @tparam dim 
     * @param poles_and_weights compact poles and weights storage
     * @param poles vector receiving projected poles 
     * @param weights vector receiving weights
     */
    template <typename T, size_t dim> 
    auto separate_weights(const std::vector<std::array<T, dim+1>> &poles_and_weights,std::vector<std::array<T, dim>> &poles, std::vector<T> &weights) ->void
    {
        poles.resize(poles_and_weights.size());
        weights.resize(poles_and_weights.size());

        std::transform(
            GBS_PAR_EXEC
            poles_and_weights.begin(),
            poles_and_weights.end(),
            poles.begin(),
            [](const auto &pw_) { return weight_projection<T, dim+1>(pw_); });

        std::transform(
            GBS_PAR_EXEC
            poles_and_weights.begin(),
            poles_and_weights.end(),
            weights.begin(),
            [](const auto &po_) {return po_.back(); } );
    }
    /**
     * @brief Add weight coordinates to a pole, the other coordinates are scaled
     * 
     * @tparam T 
     * @tparam dim 
     * @param pole 
     * @param w 
     * @return std::array<T, dim+1> 
     */
    template <typename T, size_t dim>
    auto add_weight(std::array<T, dim> pole, T w) -> std::array<T, dim+1>
    {
        std::array<T, dim+1> new_pole;
        std::transform(
            pole.begin(),
            pole.end(),
            new_pole.begin(),
            [&w](const auto &x_){return x_*w;}
        );
        new_pole.back()=w;
        return new_pole;
    }
    /**
     * @brief Add weight corrdinate colum, the other coordinates are scaled
     * 
     * @tparam T 
     * @tparam dim 
     * @param poles 
     * @return std::vector<std::array<T, dim+1>> 
     */
    template <typename T, size_t dim> 
    auto add_weights_coord(const std::vector<std::array<T, dim>> &poles) -> std::vector<std::array<T, dim+1>>
    {
        std::vector<std::array<T, dim+1>> poles_with_weights(poles.size());
        std::transform(
            GBS_PAR_EXEC
            poles.begin(),
            poles.end(),
            poles_with_weights.begin(),
            [](const auto p_)
            {

                return add_weight(p_,T(1.));
            }
        );
        return poles_with_weights;
    }

    /**
     * @brief Builds a pole vector containing weights
     * 
     * @tparam T 
     * @tparam dim 
     * @param poles 
     * @param weights 
     * @return std::vector<std::array<T, dim+1>> 
     */
    template <typename T, size_t dim> 
    auto add_weights_coord(const std::vector<std::array<T, dim>> &poles, const std::vector<T> &weights) -> std::vector<std::array<T, dim+1>>
    {
        if (poles.size() != weights.size())
        {
            throw std::length_error("BSCurveGeneral: wrong pole vector length.");
        }
        std::vector<std::array<T, dim+1>> poles_with_weights(poles.size());
        std::transform(
            GBS_PAR_EXEC
            poles.begin(),
            poles.end(),
            weights.begin(),
            poles_with_weights.begin(),
            [](const auto p_, const auto w_)
            {

                return add_weight(p_,w_);
            }
        );
        return poles_with_weights;
    }

    /**
     * @brief Scale poles with origin {0. ... 0.}
     * 
     * @tparam T 
     * @tparam dim 
     * @param poles 
     * @param scale 
     */
    template <typename T, size_t dim>
    auto scale_poles(std::vector<std::array<T, dim>> &poles, T scale) -> void
    {
        std::transform(
            GBS_PAR_EXEC
            poles.begin(),
            poles.end(),
            poles.begin(),
            [&scale](const auto &p_) { return p_ * scale; });
    }

    template <typename T, size_t dim>
    auto scale_weights(std::vector<std::array<T, dim>> &poles, T mean_value = T(1.0)) -> void
    {
        // auto mean_value_ = std::reduce(
        //     std::execution::par,
        //     poles.begin(),
        //     poles.end(),
        //     T(0.),
        //     [](const auto &s_, const auto &v_) { s_.back() + v_.back(); });
        T mean_value_ = 0.;
        std::for_each(
            // std::execution::par,
            poles.begin(),
            poles.end(),
            [&mean_value_] (const auto &v_) mutable { mean_value_ += v_.back(); });
        mean_value_ /= poles.size();
        scale_poles(poles, mean_value / mean_value_);
    }

    template <typename T, size_t dim>
    auto scaled_poles(const std::vector<std::array<T, dim>> &poles, T scale) -> std::vector<std::array<T, dim>>
    {
        std::vector<std::array<T, dim>> new_poles(poles);
        scale_poles(new_poles,scale);
        return new_poles;
    }

    template <typename T, size_t dim>
    auto scaled_weights(const std::vector<std::array<T, dim>> &poles, T mean_value = T(1.0)) -> std::vector<std::array<T, dim>>
    {
        std::vector<std::array<T, dim>> new_poles(poles);
        scale_weights(new_poles);
        return new_poles;
    }
    /**
     * @brief Rational evaluation os a pol set and knots the last coordinate stands for weight and the others ares scales according to this weight
     * 
     * @tparam T 
     * @tparam dim 
     * @param u 
     * @param k 
     * @param poles 
     * @param p 
     * @param d 
     * @return std::array<T, dim> 
     */
    template <typename T, size_t dim>
    auto eval_rational_value_simple(T u, const std::vector<T> &k, const std::vector<std::array<T, dim+1>> &poles, size_t p, size_t d = 0, bool use_span_reduction = true) -> std::array<T, dim>
    {
        if (d == 0)
        {
            return weight_projection(eval_value_decasteljau(u, k, poles , p, d, use_span_reduction));
        }
        else
        {
            auto wu = eval_value_decasteljau<T,dim+1>(u, k, poles, p, 0, false).back();
            auto Ckw = eval_value_decasteljau<T,dim+1>(u, k, poles, p, d, false);
            Ckw.back() = 1.;                  //
            auto Ak = weight_projection(Ckw); // not real projection just drop last coord
            std::array<T, dim> sum{Ak};
            for (size_t i = 1; i <= d; i++)
            {
                auto wi = eval_value_decasteljau<T,dim+1>(u, k, poles, p, i, false).back();
                auto C = eval_rational_value_simple<T,dim>(u, k, poles, p, d - i);
                sum = sum - binomial_law<T>(d, i) * wi * C;
            }
            sum = sum / wu;
            return sum;
        }
    }

} // namespace gbs