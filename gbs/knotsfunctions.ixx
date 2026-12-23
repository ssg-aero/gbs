#pragma once
// Plain header; the C++20 module unit knots_functions is gbs/modules/knotsfunctions.cppm
// (module directives may not sit inside preprocessor conditionals, P1857 / clang >= 23).
#include <algorithm>
#include <cassert>
#include <gbs/gbslib.h>
#include <list>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <Eigen/Dense>

#ifndef GBS_USE_MODULES
    #include "vecop.ixx"
    #include "basisfunctions.ixx"
    #include "math.ixx"
#endif

#ifndef GBS_MODULE_EXPORT
    #define GBS_MODULE_EXPORT
#endif

GBS_MODULE_EXPORT namespace gbs
{
    template <typename T>
    using VectorX = Eigen::Matrix<T, Eigen::Dynamic, 1>;
    template <typename T>
    using MatrixX = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

    /**
     * @brief Checks a degree p against a number n of points or poles: p at least `min_degree` and
     * below n.
     * @throw std::domain_error otherwise (the knot builders and the interpolations would read and
     * write out of bounds, their loop bounds n - p wrapping around: issue #228)
     */
    inline void check_degree(std::size_t n, std::size_t p, std::size_t min_degree = 1)
    {
        if (p < min_degree)
            throw std::domain_error("Degree must be at least " + std::to_string(min_degree));
        if (p >= n)
            throw std::domain_error("Degree must be strictly inferior to points number (degree " + std::to_string(p) + ", " + std::to_string(n) +
                                    " points)");
    }

    /**
     * @brief Clamped knots of an interpolation of degree p at the parameters u (The NURBS Book
     * eq. 9.8: each interior knot the average of p consecutive parameters).
     * @throw std::domain_error when the degree is 0 (no average) or not below the number of
     * parameters (`check_degree`)
     */
    template <typename T>
    auto build_simple_mult_flat_knots(const std::vector<T> &u, size_t p) -> std::vector<T>
    {
        check_degree(u.size(), p);

        auto n = u.size();
        auto nk = n + p + 1;
        auto u1 = u.front();
        auto u2 = u.back();

        std::vector<T> k_flat(nk);
        std::fill(k_flat.begin(), std::next(k_flat.begin(), p+1), u1);
        std::fill(std::next(k_flat.begin(), nk - p - 1), k_flat.end(), u2);

        auto delta_ = u2 - u1;
        if(u.size()>2)
        {
            for (int j = 1; j < n - p; j++) // TODO use std algo
            {
                k_flat[j + p] = 0;
                for (int i = j; i <= j + p - 1 ; i++)
                {
                    k_flat[j + p] += u[i] / p;
                }

                // k_flat[j + p] = j / T(n - p) * delta_ + u1;
            }
        }

        return k_flat;
    } 

    /**
     * @brief 
     * 
     * @tparam T 
     * @param u1 : Knot start value
     * @param u2 : Knot send value
     * @param n  : Poles number
     * @param p  : Degree
     * @return std::vector<T> 
     */

    template <typename T>
    auto build_simple_mult_flat_knots(T u1, T u2, size_t n, size_t p) -> std::vector<T>
    {
        // uniform knots: a degree 0 is valid; n > p, or the loop bound n - p wraps around
        check_degree(n, p, 0);

        auto nk = n + p + 1;
        
        std::vector<T> k_flat(nk);
        std::fill(k_flat.begin(), std::next(k_flat.begin(), p+1), u1);
        std::fill(std::next(k_flat.begin(), nk  - p - 1 ), k_flat.end(), u2);
        auto delta_ = u2 - u1;

        for (int j = 1; j < n - p; j++)
        {
            k_flat[j + p] = u1 + delta_ * j / T(n - p);
        }

        return k_flat;
    } 
    /**
     * @brief Builds and array of knots' single values and store multiplicity
     * 
     * @tparam T 
     * @tparam L 
     * @param knots_flat 
     * @param mult 
     * @param knots 
     */
    template <class T, class L>
    inline void unflat_knots(const std::vector<T> &knots_flat, std::vector<L> &mult, std::vector<T> &knots)
    {
        mult.clear();
        knots.clear();
        mult.push_back(1);
        knots.push_back(knots_flat.front());

        // std::foreach(knots_flat.begin())

        auto n = knots_flat.size();
        for (size_t i = 1; i < n; i++)
        {
            if (std::abs(knots_flat[i] - knots.back()) <= knot_eps<T>)
            {
                mult.back()++;
            }
            else
            {
                mult.push_back(1);
                knots.push_back(knots_flat[i]);
            }
        }
    }
    /**
     * @brief Builds and array of knots' single values
     * 
     * @tparam T 
     * @tparam L 
     * @param knots_flat 
     * @param knots 
     */
    template <class T>
    inline void unflat_knots(const std::vector<T> &knots_flat, std::vector<T> &knots)
    {
        knots.clear();
        knots.push_back(knots_flat.front());

        // std::foreach(knots_flat.begin())

        auto n = knots_flat.size();
        for (size_t i = 1; i < n; i++)
        {
            if (fabs(knots_flat[i] - knots.back()) > knot_eps<T>)
            {
                knots.push_back(knots_flat[i]);
            }
        }
    }
    /**
     * @brief Extract knots and multiplicity from flat knots
     * 
     * @tparam T 
     * @param knots_flat 
     * @return std::pair< std::vector<T> , std::vector<size_t> > 
     */
    template <class T>
    auto knots_and_mults(const std::vector<T> &knots_flat) -> std::pair< std::vector<T> , std::vector<size_t> >
    {
        std::vector<size_t> mult;
        std::vector<T> knots;
        unflat_knots(knots_flat,mult,knots);
        return std::make_pair(knots,mult);
    }
    /**
     * @brief Retunr unique knot with it's multiplicity
     * 
     * @tparam T 
     * @param knots_flat 
     * @return std::vector<std::pair<T, size_t>> 
     */
    template <class T>
    auto unflat_knots(const std::vector<T> &knots_flat) -> std::vector<std::pair<T, size_t>>
    {
        std::vector<std::pair<T, size_t>> result;
        result.push_back(std::make_pair(knots_flat.front(), 1));

        auto n = knots_flat.size();
        for (size_t i = 1; i < n; i++)
        {
            if (fabs(knots_flat[i] - result.back().first) < knot_eps<T>)
            {
                result.back().second++;
            }
            else
            {
                result.push_back(std::make_pair(knots_flat[i], 1));
            }
        }
        return result;
    }

    template <class T>
    auto multiplicity(const std::vector<T> &knots_flat, T knot) -> size_t
    {
        size_t m = 0;
        std::for_each(knots_flat.begin(),knots_flat.end(),[&m,&knot](const auto &k_){if(fabs(k_-knot)<knot_eps<T>) m++;});
        return m;
    }

    /**
     * @brief Build flat knots vector from knots values and multiplicity
     * 
     * @tparam T 
     * @tparam L 
     * @param knots
     * @param mult 
     * @return std::vector<T> 
     */
    template <class T, class L>
    inline std::vector<T> flat_knots(const std::vector<T> &knots, const std::vector<L> &mult)
    {
        if(knots.size()!=mult.size())
        {
            throw std::length_error( "multiplicities must have same length as knots" );
        }
        // test_size(knots, mult);

        std::vector<T> knots_flat;
        auto nk = knots.size();
        for (size_t i = 0; i < nk; i++)
        {
            L n = mult[i];
            T kv = knots[i];
            for (L j = 0; j < n; j++)
            {
                knots_flat.push_back(kv);
            }
        }
        knots_flat.shrink_to_fit();
        return knots_flat;
    }
    /**
     * @brief Eval flat knots multiplicities
     * 
     * @tparam T 
     * @param u 
     * @param k_flat 
     * @return auto 
     */
    template< typename T>
    auto multiplicity(const T & u,const std::vector<T> &k_flat)
    {
        return std::upper_bound(k_flat.begin(), k_flat.end(),u) - std::lower_bound(k_flat.begin(), k_flat.end(),u);
    }
    /**
     * @brief Build flat knots with uniform multiplicity, k is supposed to be ordered
     * 
     * @tparam T 
     * @param k : knots
     * @param p : degree
     * @param mult : multiplicity
     * @return std::vector<T> 
     */
    template <typename T> 
    auto build_mult_flat_knots(const std::vector<T> &k, size_t p, size_t mult) -> std::vector<T>
    {
        if (k.size() < 2)
            throw std::domain_error("build_mult_flat_knots: at least two knot values");
        std::vector<size_t> m(k.size());
        m.front()=p+1;
        std::fill(++m.begin(),--m.end(),mult);
        m.back()=p+1;
        return flat_knots(k, m);
    }
    template <typename T> 
    auto build_mult_flat_knots(T u1, T u2, size_t n, size_t p, size_t mult) -> std::vector<T>
    {
        if (n < 2)
            throw std::domain_error("build_mult_flat_knots: at least two knot values");
        auto k = make_range<T>(u1, u2, n);
        std::vector<size_t> m(n);
        m.front()=p+1;
        std::fill(++m.begin(),--m.end(),mult);
        m.back()=p+1;
        return flat_knots(k, m);
    }
    /**
     * @brief set the values ranging from 0. to 1.
     * 
     * @tparam T 
     * @param k 
     */
    template< typename T>
    auto adimension(std::vector<T> &k) -> void
    {
        auto d = k.back() - k.front();
        if(fabs(d)>knot_eps<T>)
        {
            std::transform(k.begin(),k.end(),k.begin(),[&d](auto const &k_){return k_/d;});
        }
    }

    enum class KnotsCalcMode { EQUALLY_SPACED , CHORD_LENGTH, CENTRIPETAL};
    /**
     * @brief Builds curve's parametrization from passing points, the result cal be set to range from 0. to 1.
     * 
     * @tparam T 
     * @tparam dim 
     * @param pts 
     * @param mode 
     * @param adimensionnal 
     * @return std::vector<T> 
     */
    template< typename T, size_t dim> 
    auto curve_parametrization( const std::vector<std::array<T,dim> > &pts, KnotsCalcMode mode, bool adimensionnal =false ) -> std::vector<T>
    {

        std::vector<T> k(pts.size());
        k[0] = 0.;
        switch (mode)
        {
        case KnotsCalcMode::CHORD_LENGTH:
            std::transform(++pts.begin(), pts.end(),pts.begin(), ++k.begin(),
                           [&, k_ = T(0.)](const auto &pt1,const auto &pt2) mutable {
                               k_ += distance(pt1, pt2);
                               return k_;
                           });
            break;
        case KnotsCalcMode::CENTRIPETAL:
            std::transform(++pts.begin(), pts.end(),pts.begin(), ++k.begin(),
                           [&, k_ = T(0.)](const auto &pt1,const auto &pt2) mutable {
                               k_ += sqrt(distance(pt1, pt2));
                               return k_;
                           });
            break;
        default: // KnotsCalcMode::EQUALLY_SPACED:
            T step = 1. / (pts.end() - pts.begin() - 1); //TODO, make/use range func
            std::generate(++k.begin(),k.end(),
                           [&step,k_=T(0.)]() mutable { return k_+=step; });
                break;
        }

        if(adimensionnal )
        {
            adimension(k);
        }

        return k;
    }
    /**
     * Inserts new knots, if possible, into a B-spline or NURBS knot vector and updates the control points.
     *
     * Template Parameters:
     *   T: The type of the knot values and control point coordinates (typically float or double).
     *   dim: The dimension of the control points (e.g., 2 for 2D points, 3 for 3D points).
     *
     * Parameters:
     *   u: The knot value to be inserted.
     *   p: The degree of the B-spline or NURBS curve.
     *   r: The number of times the knot u is to be inserted, adjusted based on existing multiplicity.
     *   UP: The original knot vector, which will be updated with the new knots.
     *   P: The original control points, which will be updated to the new control points.
     *
     * Returns:
     *   The index in the updated knot vector where the last insertion of the knot u occurred.
     *   This value is adjusted based on the degree of the curve and the current multiplicity of u.
     *
     * Notes:
     *   - The function updates both UP and P in place.
     *   - The function checks if there is enough room to insert the new knots given their current multiplicity.
     *   - If there is no room for the additional knots (s >= p), the function returns an adjusted index.
     *   - The value of r is minimized to not exceed p - s, ensuring valid knot insertion.
     */
    template <typename T, size_t dim>
    auto insert_knots(T u, size_t p, size_t r, std::vector<T> &UP, std::vector<std::array<T, dim>> &P)
    {

        auto np   = P.size()-1;
        auto mp   = np + p + 1;
        auto nq   = np + r;
        // Knots are added after the potential existing value
        auto k_it = std::upper_bound(UP.begin(), UP.end(), u); 
        auto k    = std::distance(UP.begin(), k_it) - 1;
        // Checking the multiplicity
        auto s    = std::distance(std::lower_bound(UP.begin(), UP.end(), u), k_it);
        // Check if there is room for insertion
        if(s>=p) // No room
        {
            auto at_end = k_it == UP.end() ? 1 : 0;
            return k-p-at_end;
        }
        r = std::min(r, p-s);

        // Allocate the new knots and vector vectors
        std::vector<std::array<T, dim>> Q(P.size() + r);
        std::vector<T> UQ(UP.size() + r);

        // Create the new knots vector
        for( size_t i{}; i<=k; i++) UQ[i] = UP[i];
        for( size_t i{1}; i<=r; i++) UQ[i+k] = u;
        for( size_t i= k+1; i<=mp; i++) UQ[i+r] = UP[i];
        // Prepare new poles vector
        for(size_t i{}; i <=k-p; i++) Q[i] = P[i];
        for(size_t i =k-s; i <=np; i++) Q[i+r] = P[i];
        // Temporary storage
        std::vector<std::array<T, dim>> R(p+1);
        for(size_t i{}; i<=p-s; i++) R[i] = P[k-p+i];

        // Insert knots
        size_t L{};
        for(size_t j{1}; j <= r ; j++)
        {
            L = k-p+j;
            for(size_t i{}; i<=p-j-s; i++)
            {
                auto alpha = (u-UP[L+i])/(UP[i+k+1]-UP[L+i]);
                R[i] = alpha*R[i+1]+(1.-alpha)*R[i];
            }
            Q[L]=R[0];
            Q[k+r-j-s] = R[p-j-s];
        }
        for(auto i{L+1}; i < k-s; i++)
        {
            Q[i] = R[i-L];
        }
        //move
        UP = std::move(UQ);
        P  = std::move(Q);

        return k+1+r-(p+1);
    }

    /**
     * @brief Insert knot value
     * 
     * @tparam T 
     * @tparam dim 
     * @param u 
     * @param p 
     * @param knots_flats 
     * @param poles 
     * @return auto 
     */
    template <typename T, size_t dim>
    auto insert_knot(T u, size_t p, std::vector<T> &knots_flats, std::vector<std::array<T, dim>> &poles)
    {
        return insert_knots(u, p , 1, knots_flats, poles);
    }

/**
 * @brief Removes an internal knot from a curve.
  This is A5.8 on p185 from the NURB book modified to not check for 
  tolerance before removing the knot.
 * 
 * @tparam T 
 * @tparam dim 
 * @param u The knot value to remove
 * @param num the number of times to try to remove the knot
 * @param U Flat knots vector
 * @param P Poles
 * @param p Degree
 * @return void 
 */
    template <typename T, size_t dim>
    void remove_knot(T u, size_t num, std::vector<T> &U, std::vector<std::array<T, dim>> &P, size_t p)
    {
        // Determine the knot interval that contains u
        auto r = std::distance(U.begin(), std::ranges::upper_bound(U, u)) - 1;
        // if u is not an internal knot
        if(std::abs(U[r]-u)>knot_eps<T> || r ==0 || r == U.size())
        {
            return ;
        }
        // Find the multiplicity of the knot u
        auto s = multiplicity(u, U);

        int m = U.size();
        int ord = p + 1;
        int fout = (2 * r - s - p) / 2;
        int last = r - s;
        int first = r - p;
        T alfi, alfj;
        int i, j, k, ii, jj, off;

        std::vector<std::array<T, dim>> temp(2 * p + 1);

        if (num < 1)
        {
            return;
        }

        int t;
        for (t = 0; t < num; ++t)
        {
            off = first - 1;
            temp[0] = P[off];
            temp[last + 1 - off] = P[last + 1];
            i = first;
            j = last;
            ii = 1;
            jj = last - off;
            while (j - i > t)
            {
                alfi = (u - U[i]) / (U[i + ord + t] - U[i]);
                alfj = (u - U[j - t]) / (U[j + ord] - U[j - t]);
                temp[ii] = (P[i] - (1.0 - alfi) * temp[ii - 1]) / alfi;
                temp[jj] = (P[j] - alfj * temp[jj + 1]) / (1.0 - alfj);
                ++i;
                ++ii;
                --j;
                --jj;
            }
            i = first;
            j = last;
            while (j - i > t)
            {
                P[i] = temp[i - off];
                P[j] = temp[j - off];
                ++i;
                --j;
            }
            --first;
            ++last;
        }
        if (t == 0)
        {
            return;
        }

        for (k = r + 1; k < m; ++k)
            U[k - t] = U[k];
        j = fout;
        i = j; // Pj thru Pi will be overwritten
        for (k = 1; k < t; k++)
            if ((k % 2) == 1)
                ++i;
            else
                --j;
        for (k = i + 1; k < P.size(); k++)
        { // Shift
            P[j++] = P[k];
        }

        P.resize(P.size()-t);
        U.resize(U.size()-t);

    }

    /**
     * @brief This function removes a knot from a B-spline.
     *
     * @param u The value of the knot to remove.
     * @param p The order of the B-spline.
     * @param num The number of times the knot u should be removed.
     * @param U A vector of knots.
     * @param Pw A vector of control points.
     * @param tol The tolerance for knot removal.
     *
     * @return The actual number of times the knot was removed.
     */
    template <typename T, size_t dim>
    auto remove_knot(T u, size_t p, size_t num, std::vector<T> &U, std::vector<std::array<T, dim>> &Pw, T tol)
    {
        // Faithful transcription of NURBS Book A5.8 (RemoveCurveKnot, p.185).
        // A single interleaved temp[] buffer is carried across the `t` removal
        // passes: each pass reads the partially-removed state, the deviation
        // (tolerance) test decides whether the pass is accepted, and an accepted
        // pass is committed in place into Pw before `first`/`last` close in. This
        // replaces the previous Pi/Pj implementation, which restarted from the raw
        // Pw on every pass (so pass t>0 read stale poles and under-removed) and
        // advanced first/last even on a failing pass (desyncing the rebuild).

        // Determine the knot interval that contains u
        auto r = std::distance(U.begin(), std::ranges::upper_bound(U, u)) - 1;
        // if u is not an internal knot, there is nothing to remove
        if (std::abs(U[r] - u) > knot_eps<T> || r == 0 || r == static_cast<decltype(r)>(U.size()))
        {
            return size_t{0};
        }
        if (num < 1)
        {
            return size_t{0};
        }

        // Find the multiplicity of the knot u
        auto s = multiplicity(u, U);

        int m = static_cast<int>(U.size());
        int ord = static_cast<int>(p) + 1;
        int fout = (2 * r - s - static_cast<int>(p)) / 2; // first control point out
        int last = r - s;
        int first = r - static_cast<int>(p);

        std::vector<std::array<T, dim>> temp(2 * p + 1);

        T alfi, alfj;
        int i, j, k, ii, jj, off;

        // Try to remove the knot u up to num times (this loop is Eq. 5.28)
        int t;
        for (t = 0; t < static_cast<int>(num); ++t)
        {
            off = first - 1; // index difference between temp and Pw
            temp[0] = Pw[off];
            temp[last + 1 - off] = Pw[last + 1];
            i = first;
            j = last;
            ii = 1;
            jj = last - off;
            bool remove_flag = false;

            // Compute the candidate control points for this removal pass
            while (j - i > t)
            {
                alfi = (u - U[i]) / (U[i + ord + t] - U[i]);
                alfj = (u - U[j - t]) / (U[j + ord] - U[j - t]);
                temp[ii] = (Pw[i] - (1.0 - alfi) * temp[ii - 1]) / alfi;
                temp[jj] = (Pw[j] - alfj * temp[jj + 1]) / (1.0 - alfj);
                ++i;
                ++ii;
                --j;
                --jj;
            }

            // Check whether the knot is removable within tolerance
            if (j - i < t)
            {
                if (distance(temp[ii - 1], temp[jj + 1]) <= tol)
                    remove_flag = true;
            }
            else
            {
                alfi = (u - U[i]) / (U[i + ord + t] - U[i]);
                if (distance(Pw[i], alfi * temp[ii + t + 1] + (1.0 - alfi) * temp[ii - 1]) <= tol)
                    remove_flag = true;
            }

            if (!remove_flag)
            {
                break; // cannot remove any further
            }

            // Successful removal: commit the new control points in place
            i = first;
            j = last;
            while (j - i > t)
            {
                Pw[i] = temp[i - off];
                Pw[j] = temp[j - off];
                ++i;
                --j;
            }

            --first;
            ++last;
        }

        if (t == 0)
        {
            return size_t{0};
        }

        // Shift the knots down to drop the t removed occurrences
        for (k = r + 1; k < m; ++k)
            U[k - t] = U[k];

        // Shift the poles, overwriting the Pj .. Pi gap left by the removal
        j = fout;
        i = j;
        for (k = 1; k < t; ++k)
        {
            if ((k % 2) == 1)
                ++i;
            else
                --j;
        }
        for (k = i + 1; k < static_cast<int>(Pw.size()); ++k)
        {
            Pw[j++] = Pw[k];
        }

        Pw.resize(Pw.size() - t);
        U.resize(U.size() - t);

        assert(U.size() - p - 1 == Pw.size());

        // Return the number of times the knot was actually removed
        return static_cast<size_t>(t);
    }
    /**
     * @brief This function removes a knot from a B-spline.
     *
     * @param u The value of the knot to remove.
     * @param p The order of the B-spline.
     * @param U A vector of knots.
     * @param Pw A vector of control points.
     * @param tol The tolerance for knot removal.
     *
     * @return If knot was removed.
     */
    template <typename T, size_t dim>
    auto remove_knot(T u, size_t p, std::vector<T> &U, std::vector<std::array<T, dim>> &Pw, T tol)
    {
        // Determine the knot interval that contains u
        auto r = std::distance(U.begin(), std::ranges::upper_bound(U, u)) - 1;

        // if u is not a knot
        if(std::abs(U[r]-u)>knot_eps<T>)
        {
            return false;
        }
        
        // Find the multiplicity of the knot u
        auto s = multiplicity(u, U);
        auto m = U.size();
        auto n = Pw.size();
        
        // Determine the first and last affected control points
        auto first = r - p;
        auto last = r - s;
        
        std::list<std::array<T, dim>> Pi;
        std::list<std::array<T, dim>> Pj;
        

        auto i{first};
        auto j{last};
        
        // Initialize lists of control points Pi and Pj
        Pi = {Pw[first - 1]};
        Pj = {Pw[last + 1]};
        
        while (j > i)
        {
            // Compute blending factors
            auto ai = (u - U[i]) / (U[i + p + 1 ] - U[i]);
            auto aj = (u - U[j]) / (U[j + p + 1] - U[j]);

            // Compute new control points
            Pi.push_back((Pw[i] - (1 - ai) * Pi.back()) / ai);
            Pj.push_front((Pw[j] - aj * Pj.front()) / (1 - aj));
            i++;
            j--;
        }
        
        bool remove_flag = false;
        if (j < i)
        {
            // If the knot can be removed, update Pi and Pj
            auto d = distance(Pi.back(), Pj.front());
            if (d < tol)
            {
                remove_flag = true;
                Pj.pop_front();
            }
        }
        else
        {
            // Check if knot removal is possible
            auto ai = (u - U[i]) / (U[i + p + 1] - U[i]);
            auto d = distance(Pw[i], ai * Pi.back() + (1 - ai) * Pj.front());
            if (d < tol)
            {
                remove_flag = true;
                Pj.pop_front();
                Pi.pop_back();
            }
        }

        if (remove_flag)
        {
            auto Pw_beg = Pw.begin();
            std::vector<std::array<T, dim>> head{Pw_beg, std::next(Pw_beg, first)};
            std::vector<std::array<T, dim>> tail{std::next(Pw_beg, last + 1), Pw.end()};
            Pw = std::move(head);
            Pw.insert(Pw.end(), Pi.begin(), Pi.end());
            Pw.insert(Pw.end(), Pj.begin(), Pj.end());
            Pw.insert(Pw.end(), tail.begin(), tail.end());

            U.erase(std::next(U.begin(),r), std::next(U.begin(),r+1));
        }


        return remove_flag;
    }
    /**
     * @brief Change parametrization to fit between k1 and k2: the knots at the ends become k1 and
     * k2 exactly, the bounds that curves and surfaces then take (k1 + (k2 - k1) * 1, rounded, can
     * miss k2 by an ulp, beyond `knot_eps` for parameters of a few hundreds), the others
     * k1 + (k2 - k1) (k - front) / (back - front), kept within [k1, k2].
     *
     * @param k1 
     * @param k2 
     */
    template <typename T>
    auto change_bounds(T k1, T k2, std::vector<T> &knots) -> void
    {
        const auto k1_ = knots.front();
        const auto k2_ = knots.back();
        if (k1_ == k1 && k2_ == k2) // already there: no rounding of the inner knots
            return;
        const auto lo = std::min(k1, k2), hi = std::max(k1, k2);
        std::ranges::transform(knots, knots.begin(), [&](const auto &k_) {
            return k_ == k1_ ? k1 : k_ == k2_ ? k2 : std::clamp(k1 + (k2 - k1) * (k_ - k1_) / (k2_ - k1_), lo, hi);
        });
    }

/**
 * Increases the degree of a Bezier curve represented by control points P
 * using degree elevation technique.
 *
 * @tparam T         The data type of the control points.
 * @tparam dim       The dimension of each control point.
 * @param P          The original control points of the Bezier curve.
 * @param p          The original degree of the Bezier curve.
 * @param t          The desired degree increase (new_degree = p + t).
 * @return           The control points of the Bezier curve with the increased degree.
 */
    template<typename T, size_t dim>
    auto increase_bezier_degree(const std::vector<std::array<T,dim>> &P, size_t p, size_t t)
    {
        std::vector<std::array<T,dim>> Pt(p+1+t);
        for(int i{}; i <= p+t; i++)
        {
            Pt[i] = std::array<T,dim>{};
            // Calculate the coefficients using binomial law for Bezier curve degree elevation.
            for(auto j{std::max<int>(0,i-t)}; j <= std::min<int>(p,i); j++)
            {
                auto C = binomial_law<T,int>(p,j)*binomial_law<T,int>(t, i-j) / binomial_law<T,int>(p+t,i);
                Pt[i] = Pt[i] + C * P[j];
            }
        }
        return Pt;
    }

/**
 * @brief Split a NURBS curve into its corresponding Bezier segments
 * @tparam T Numerical type of the curve's parameters and coordinates
 * @tparam dim Dimensionality of the curve
 * @param k Knot vector of the NURBS curve
 * @param poles Control points of the NURBS curve
 * @param p Degree of the NURBS curve
 * @return Vector of pairs, where each pair contains a Bezier segment's control points and its parameter range
 *
 * Consecutive segments share their end pole, except at an interior knot of multiplicity p+1,
 * where the curve is in two pieces: the segments on each side then have their own end pole.
 * @throws std::invalid_argument if an interior knot has a multiplicity above p+1, or if the
 * numbers of poles and of knots do not match (clamped knots are expected)
 */
    template<typename T, size_t dim>
    auto bezier_segments(std::vector<T> k,  std::vector<std::array<T,dim>> poles, size_t p)
        -> std::vector< std::pair< std::vector<std::array<T,dim>>, std::pair<T,T> > >
    {
        // Insert knots to obtain segments of degree p with multiplicity p; a knot of
        // multiplicity p+1 (a break of the curve) is left as it is
        {
            auto [U, M] = knots_and_mults(k);
            for (size_t i{1}; i + 1 < U.size(); i++)
            {
                if (M[i] > p + 1)
                    throw std::invalid_argument("bezier_segments: knot multiplicity above degree + 1");
                if (M[i] < p)
                    insert_knots(U[i], p, p - M[i], k, poles);
            }
        }

        // Convert NURBS segments to Bezier form
        std::vector< std::pair< std::vector<std::array<T,dim>>, std::pair<T,T> > > bezier_seg;
        {
            auto [U, M] = knots_and_mults(k);
            if (U.size() < 2)
                throw std::invalid_argument("bezier_segments: at least two distinct knots are needed");
            const size_t n_seg = U.size() - 1;
            size_t n_breaks{};
            for (size_t i{1}; i < n_seg; i++)
                if (M[i] == p + 1)
                    n_breaks++;
            // p poles per segment plus one, plus one more per break
            if (poles.size() != p * n_seg + 1 + n_breaks)
                throw std::invalid_argument("bezier_segments: the numbers of poles and of knots do not match");

            size_t first{};
            for (size_t s{}; s < n_seg; s++)
            {
                const auto begin = std::next(poles.begin(), static_cast<std::ptrdiff_t>(first));
                bezier_seg.emplace_back(
                    std::vector<std::array<T, dim>>(begin, std::next(begin, static_cast<std::ptrdiff_t>(p + 1))),
                    std::make_pair(U[s], U[s + 1]));
                // the next segment starts on the last pole of this one, unless the curve breaks there
                first += (s + 1 < n_seg && M[s + 1] == p + 1) ? p + 1 : p;
            }
        }

        return bezier_seg; // return the list of Bezier segments
    }

    // Band extent of one collocation row at parameter u: the find_span index, the
    // first non-zero column i_min = span-p (clamped to 0), and r_max so the support
    // is columns [i_min, i_min+r_max] (clamped to the last basis function). Single
    // source of truth for the banded assembly in this file AND in bscinterp.h —
    // keep all callers on it so the (subtle) boundary clamp can never drift.
    struct basis_band { std::size_t span, i_min, r_max; };
    template <typename T>
    inline auto basis_band_extent(std::size_t n_basis, std::size_t p, T u, const std::vector<T> &k) -> basis_band
    {
        const std::size_t span = std::size_t(find_span(n_basis, p, u, k) - k.begin());
        const std::size_t i_min = (span >= p) ? span - p : 0;
        const std::size_t r_max = (i_min + p < n_basis) ? p : n_basis - 1 - i_min;
        return {span, i_min, r_max};
    }

    // One-pass, banded fill of one B-spline collocation row for a single
    // derivative order: writes the p+1 non-zero basis-derivative values of order
    // d at parameter u into row `row`, columns [span-p, span]. All other columns
    // of that row must already be zero (caller does N.setZero()). Uses one
    // basis_ders (A2.2/A2.3) pass instead of n_poles recursive basis_function
    // calls — the basis support is exactly [span-p, span], so the result is
    // identical to the dense fill, just without the (exact-zero) off-band work.
    template <typename T>
    auto fill_basis_row(MatrixX<T> &N, Eigen::Index row, T u, const std::vector<T> &k, size_t p, size_t d) -> void
    {
        if (d > p)
            return; // derivative order above degree => row is identically zero
        const auto [span, i_min, r_max] = basis_band_extent(k.size() - p - 1, p, u, k);
        // the basis values on the stack up to bspline_stack_max_degree, on the heap above
        T Nd_stack[bspline_stack_max_degree + 1];
        std::vector<T> Nd_heap(p > bspline_stack_max_degree ? p + 1 : 0);
        T *Nd = p > bspline_stack_max_degree ? Nd_heap.data() : Nd_stack;
        basis_ders(span, p, d, u, k, Nd);
        for (size_t r = 0; r <= r_max; ++r)
            N(row, Eigen::Index(i_min + r)) = Nd[r];
    }

    // One-pass, banded fill of a contiguous block of derivative orders 0..d_max
    // for parameter u: order d -> row (row0 + d), columns [span-p, span]. A single
    // ders_basis_funs (A2.3) pass yields every order at once. Other columns must
    // be pre-zeroed.
    template <typename T>
    auto fill_basis_band(MatrixX<T> &N, Eigen::Index row0, T u, const std::vector<T> &k, size_t p, size_t d_max) -> void
    {
        const auto [span, i_min, r_max] = basis_band_extent(k.size() - p - 1, p, u, k);
        const size_t dd = std::min(d_max, p); // orders above degree are zero
        // the basis derivatives on the stack up to bspline_stack_max_degree, on the heap above
        T ders_stack[(bspline_stack_max_degree + 1) * (bspline_stack_max_degree + 1)];
        std::vector<T> ders_heap(p > bspline_stack_max_degree ? (dd + 1) * (p + 1) : 0);
        T *ders = p > bspline_stack_max_degree ? ders_heap.data() : ders_stack;
        ders_basis_funs(span, p, dd, u, k, ders);
        for (size_t d = 0; d <= dd; ++d)
            for (size_t r = 0; r <= r_max; ++r)
                N(row0 + Eigen::Index(d), Eigen::Index(i_min + r)) = ders[d * (p + 1) + r];
    }

    template <typename T, size_t nc>
    auto build_poles_matrix(const std::vector<T> &k_flat, const std::vector<T> &u, size_t deg, size_t n_poles, MatrixX<T> &N) -> void
    {
        // Banded one-pass assembly: each parameter contributes nc contiguous rows
        // (derivative orders 0..nc-1), each with only deg+1 non-zero entries.
        N.setZero();
        const size_t n_params = u.size();
        for (size_t i = 0; i < n_params; ++i)
            fill_basis_band(N, Eigen::Index(nc * i), u[i], k_flat, deg, nc - 1);
    }
    namespace knots_detail
    {
        /**
         * @brief Removes n times the knot u, of multiplicity s, last at the index r of U, as
         * remove_removable_knot does. The knots and the poles are erased in place: the work is the size
         * of the window r - n - p..r - s + n, plus the length of U and P after it.
         *
         * @param w Work buffer, grown as needed (to be reused from one call to the next)
         */
        template <typename T, size_t dim>
        void remove_removable_knot(T u, std::ptrdiff_t r, std::ptrdiff_t s, std::ptrdiff_t n, std::ptrdiff_t pp,
                                   std::vector<T> &U, std::vector<std::array<T, dim>> &P, std::vector<T> &w)
        {
            using idx = std::ptrdiff_t;
            // The equation i is on the pole i: P_i = a_i Q_i + (1 - a_i) Q_(i-1). For each one,
            // (1 - a_i) / a_i and a_i / (1 - a_i), the factors of the forward and backward recurrences.
            const auto n_e = pp + 1;
            if (std::cmp_less(w.size(), 2 * n_e))
                w.resize(static_cast<std::size_t>(2 * n_e));
            const auto CA = w.begin(), CB = std::next(CA, n_e);
            // A division by a_i or 1 - a_i is taken only if it is at least 0.3: a factor of at most 7/3
            const T c_max = T(7) / T(3);
            for (idx k{}; k < n; k++)
            {
                const auto rk = r - k; // the last u
                const auto first = rk - pp, last = rk - (s - k); // equations first..last, unknowns Q_first..Q_(last-1)
                const auto n_q = last - first;
                for (idx j{}; j <= n_q; j++)
                {
                    const auto i = first + j;
                    const auto a = u - U[i], b = U[i + pp + 1] - u; // a_i = a / (a + b), 0 < a, 0 < b
                    CA[j] = b / a;
                    CB[j] = a / b;
                }
                // The equation first + m is left out: the middle one, as A5.8 does, unless the forward
                // recurrence would then divide by a small a_i (a_i decreases along i) or the backward one
                // by a small 1 - a_i; m is then moved to the nearest equation where neither does.
                idx j_f{}; // the forward recurrence may solve the equations before j_f
                while (j_f < n_q && CA[j_f] <= c_max)
                    j_f++;
                idx j_b = n_q; // the backward recurrence may solve the equations after j_b
                while (j_b > 0 && CB[j_b] <= c_max)
                    j_b--;
                const auto m = std::clamp((n_q + 1) / 2, std::min(j_b, j_f), j_f);
                // In place: Q_(first+j) replaces the pole first + j forward, the pole first + j + 1
                // backward; the pole first + m, of the equation left out, is erased. Forward,
                // Q_i = (P_i - (1 - a_i) Q_(i-1)) / a_i = P_i + (1 - a_i) / a_i (P_i - Q_(i-1)), and
                // backward Q_(i-1) = P_i + a_i / (1 - a_i) (P_i - Q_i).
                for (idx j{}; j < m; j++)
                {
                    auto &q = P[first + j];
                    q = q + CA[j] * (q - P[first + j - 1]);
                }
                for (auto j = n_q; j > m; j--)
                {
                    auto &q = P[first + j];
                    q = q + CB[j] * (q - P[first + j + 1]);
                }
                P.erase(std::next(P.begin(), first + m));
                U.erase(std::next(U.begin(), rk));
            }
        }
    } // namespace knots_detail

    /**
     * @brief Removes `num` times an interior knot that is known to be removable that many times
     * (the curve has the continuity of the lower multiplicity there). If it is not, the curve changes,
     * without an error.
     *
     * Each removal solves the equations of the insertion of u back (NURBS Book §5.4, Eqs. 5.28 and
     * 5.29), P_i = a_i Q_i + (1 - a_i) Q_(i-1), with a_i = (u - U_i) / (U_(i+p+1) - U_i), decreasing
     * along i: there is one equation more than unknowns, and one is left out. A5.8 solves them forward
     * and backward up to the middle one, and so divides by a_i or by 1 - a_i however small: next to a
     * close knot the error of the poles grows as the inverse of the gap. Here the equation left out is
     * the middle one too, unless the forward recurrence would then divide by an a_i below 0.3, or the
     * backward one by a 1 - a_i below 0.3: it is then the nearest one for which neither does. This
     * threshold only picks the equation left out; in exact arithmetic the result is the same.
     *
     * The rounding errors still add up over the removals of a knot of high multiplicity: see
     * increase_degree for what is measured.
     *
     * @param u   The knot to remove (an interior knot of U)
     * @param num The number of times to remove it, at most its multiplicity
     * @param U   Flat knots (updated)
     * @param P   Poles (updated)
     * @param p   Degree
     */
    template <typename T, size_t dim>
    void remove_removable_knot(T u, size_t num, std::vector<T> &U, std::vector<std::array<T, dim>> &P, size_t p)
    {
        using idx = std::ptrdiff_t;
        // last index of u, and its multiplicity
        const auto it = std::ranges::upper_bound(U, u);
        if (it == U.begin())
            return;
        const auto r = static_cast<idx>(std::distance(U.begin(), it)) - 1;
        const auto pp = static_cast<idx>(p);
        if (std::abs(U[r] - u) > knot_eps<T> || r <= pp || r + pp + 1 >= static_cast<idx>(U.size()))
            return; // not an interior knot
        const auto s = static_cast<idx>(multiplicity(u, U));
        const auto n = std::min(static_cast<idx>(num), s);
        if (n < 1)
            return;
        std::vector<T> w;
        knots_detail::remove_removable_knot(U[r], r, s, n, pp, U, P, w);
    }

    /**
     * @brief Raises the degree of a curve by t: the curve is cut into Bezier pieces, each one is raised
     * (exact), and the knots that the cut added are removed again by remove_removable_knot, in one
     * pass.
     *
     * Rounding, measured against a 50-digit reference on a corpus of random curves (largest error of
     * the poles, relative to the largest pole; degrees 1 to 10 raised by 1 to 4, rational or not, with
     * or without knots as close as 1e-11). Orders of magnitude of the worst cases, not bounds: 1e-15
     * up to degree 4, 1e-14 at degrees 5 and 6, 1e-12 at 7 and 8 (up to 7e-12), 1e-11 at 9 (up to
     * 5e-11) and 1e-10 at 10; never more than 6 times the error of A5.8 on the same curve (A5.8 next
     * to close knots: up to 1e35). At high degree the error comes from the many removals of
     * each knot, not from the gaps.
     *
     * @param k     Flat knots (updated)
     * @param poles Poles (updated)
     * @param p     Degree
     * @param t     Degree increment
     */
    template <typename T, size_t dim>
    auto increase_degree(std::vector<T> &k, std::vector<std::array<T, dim>> &poles,size_t p, size_t t)
    {
        auto [U, M] = knots_and_mults(k);

        // Split bezier
        auto bezier_seg = bezier_segments(k, poles, p);

        // Increase Bezier degree
        transform(
            bezier_seg.begin(), 
            bezier_seg.end(), 
            bezier_seg.begin(), 
            [p,t](const auto &pa)
            {
                return std::make_pair(
                    increase_bezier_degree(pa.first, p, t),
                    pa.second
                );
            }
        );
        size_t p_new = p+t;
        // Join poles and knots
        std::vector<std::array<T,dim>> poles_new{bezier_seg.front().first.begin(), bezier_seg.front().first.end()};
        std::vector<size_t> M_new{p_new+1};
        std::vector<T> U_new{bezier_seg.front().second.first,bezier_seg.front().second.second};
        for(size_t s{1}; s<bezier_seg.size(); s++)
        {
            const auto & seg = bezier_seg[s];
            // U[s] starts the segment s: with a multiplicity p+1 the curve breaks there,
            // the segment keeps its first pole and the knot gets the multiplicity p_new+1
            const bool is_break = M[s] > p;
            for(size_t i{is_break ? size_t{0} : size_t{1}}; i <= p_new; i++)
            {
                poles_new.push_back(seg.first[i]);
            }
            M_new.push_back(is_break ? p_new + 1 : p_new);
            U_new.push_back(seg.second.second);
        }
        M_new.push_back(p_new+1);
        // Remove knots, back to the continuity of the original curve; nothing to remove at a break.
        // In one pass: the knot U[j] is removed once the knots of U[j+1] are in, and the poles up to
        // its window, so that each removal moves only the end of the knots and of the poles.
        using idx = std::ptrdiff_t;
        std::vector<T> k_new;
        k_new.reserve(std::reduce(M_new.begin(), M_new.end()));
        std::vector<std::array<T, dim>> P_new;
        P_new.reserve(poles_new.size());
        std::vector<T> w;
        auto next_pole = poles_new.begin();
        k_new.insert(k_new.end(), M_new.front(), U_new.front());
        for (size_t i{1}; i < U_new.size(); i++)
        {
            k_new.insert(k_new.end(), M_new[i], U_new[i]);
            const auto j = i - 1;
            if (j == 0 || M[j] >= p)
                continue;
            const auto r = static_cast<idx>(k_new.size() - M_new[i]) - 1; // the last U[j]
            const auto s = static_cast<idx>(M_new[j]);
            const auto n = static_cast<idx>(p - M[j]);
            const auto pb = r - s + n; // the last pole of the window
            while (static_cast<idx>(P_new.size()) <= pb)
                P_new.push_back(*next_pole++);
            knots_detail::remove_removable_knot(U_new[j], r, s, n, static_cast<idx>(p_new), k_new, P_new, w);
        }
        P_new.insert(P_new.end(), next_pole, poles_new.end());
        k = std::move(k_new);
        poles = std::move(P_new);
    }

    /**
     * @brief Reduce the degree of a Bezier curve by one (NURBS Book §5.6,
     * BezDegreeReduce of A5.11, Eqs. 5.41 / 5.42).
     *
     * Forward recurrence from P_0 and backward recurrence from P_p; for an odd
     * degree the two estimates of the middle pole are averaged. If P is a degree
     * elevated Bezier the result is exact.
     *
     * @param P Poles of the degree p = P.size()-1 Bezier curve, p >= 2
     * @return  The p poles of the degree p-1 approximation
     */
    template <typename T, size_t dim>
    auto reduce_bezier_degree(const std::vector<std::array<T, dim>> &P) -> std::vector<std::array<T, dim>>
    {
        const int p = static_cast<int>(P.size()) - 1;
        assert(p >= 2);
        const auto alpha = [p](int i) { return T(i) / T(p); };
        const int r = (p - 1) / 2;
        const bool odd = p % 2 == 1;
        std::vector<std::array<T, dim>> Q(p);
        Q[0] = P[0];
        Q[p - 1] = P[p];
        for (int i = 1; i < (odd ? r : r + 1); i++) // Eq. 5.41
            Q[i] = (P[i] - alpha(i) * Q[i - 1]) / (1 - alpha(i));
        for (int i = p - 2; i > r; i--) // Eq. 5.42
            Q[i] = (P[i + 1] - (1 - alpha(i + 1)) * Q[i + 1]) / alpha(i + 1);
        if (odd)
        {
            const auto QL = (P[r] - alpha(r) * Q[r - 1]) / (1 - alpha(r));
            const auto QR = (P[r + 1] - (1 - alpha(r + 1)) * Q[r + 1]) / alpha(r + 1);
            Q[r] = T(0.5) * (QL + QR);
        }
        return Q;
    }

    /**
     * @brief Reduce by one the degree of B-spline rows sharing one clamped knot
     * vector (a curve is a single row, a surface its rows along one direction).
     *
     * Bezier-decompose, reduce each segment (reduce_bezier_degree), recombine,
     * then remove the knots made removable again, back to multiplicity s-1 for an
     * original multiplicity s (A5.8 with tolerance). For several rows a knot is
     * removed the minimum number of times over the rows, with the no-tolerance
     * removal, so the rows keep identical knots.
     *
     * The returned error is a rigorous bound of max |C(u) - C_reduced(u)|: the
     * reduced rows are elevated back to degree p (exact), the original is refined
     * to the same knots, and the bound is the max distance between poles (the
     * difference of two B-splines on the same knots is a B-spline, bounded by its
     * control polygon).
     *
     * @param k    Clamped flat knots (updated on success)
     * @param rows Poles of each row (updated on success)
     * @param p    Degree, p >= 2
     * @param tol  Maximal allowed deviation
     * @return (success, error bound); on failure k and rows are left unchanged
     */
    template <typename T, size_t dim>
    auto reduce_degree_rows(std::vector<T> &k, std::vector<std::vector<std::array<T, dim>>> &rows, size_t p, T tol) -> std::pair<bool, T>
    {
        if (p < 2)
            throw std::invalid_argument("reduce_degree: degree must be at least 2");
        const auto [U, M] = knots_and_mults(k);
        const size_t q = p - 1;

        // Bezier segments reduced one by one, joined at their shared end poles; at a knot of
        // multiplicity p+1 the curve is in two pieces, which keep their own end poles
        std::vector<std::vector<std::array<T, dim>>> rows_red(rows.size());
        for (size_t r{}; r < rows.size(); r++)
        {
            const auto segs = bezier_segments(k, rows[r], p);
            for (size_t s{}; s < segs.size(); s++)
            {
                const auto Qs = reduce_bezier_degree(segs[s].first);
                rows_red[r].insert(rows_red[r].end(), s == 0 || M[s] > p ? Qs.begin() : std::next(Qs.begin()), Qs.end());
            }
        }
        std::vector<size_t> M_red(U.size(), q);
        for (size_t i{1}; i + 1 < U.size(); i++)
            if (M[i] > p)
                M_red[i] = q + 1;
        M_red.front() = M_red.back() = q + 1;
        auto k_red = flat_knots(U, M_red);

        // Knot removal, the same number of times on every row
        for (size_t i{1}; i + 1 < U.size(); i++)
        {
            const size_t num = p - std::min(M[i], p); // back to multiplicity M[i]-1
            if (num == 0)
                continue;
            size_t t_min = num;
            for (const auto &Q : rows_red)
            {
                auto k_try = k_red;
                auto Q_try = Q;
                t_min = std::min(t_min, remove_knot(U[i], q, num, k_try, Q_try, tol));
            }
            if (t_min == 0)
                continue;
            std::vector<T> k_rem;
            for (auto &Q : rows_red)
            {
                k_rem = k_red;
                remove_knot(U[i], t_min, k_rem, Q, q);
            }
            k_red = std::move(k_rem);
        }

        // Rigorous deviation bound
        T err{};
        for (size_t r{}; r < rows.size(); r++)
        {
            auto k_e = k_red;
            auto P_e = rows_red[r];
            increase_degree(k_e, P_e, q, 1);
            auto k_o = k;
            auto P_o = rows[r];
            // Refine both to the union of their knots: a knot of multiplicity 1
            // is fully removed from the reduced curve (target s-1 = 0), a knot
            // whose removal failed keeps an extra multiplicity. The distinct
            // knots of the reduced curve are a subset of the original ones (U).
            for (size_t j{1}; j + 1 < U.size(); j++)
            {
                const auto m_o = multiplicity(k_o, U[j]);
                const auto m_e = multiplicity(k_e, U[j]);
                if (m_e > m_o)
                    insert_knots(U[j], p, m_e - m_o, k_o, P_o);
                else if (m_o > m_e)
                    insert_knots(U[j], p, m_o - m_e, k_e, P_e);
            }
            if (P_o.size() != P_e.size())
                throw std::logic_error("reduce_degree: original and reduced curves could not be refined to the same knots");
            for (size_t j{}; j < P_o.size(); j++)
                err = std::max(err, distance(P_o[j], P_e[j]));
        }
        if (err > tol)
            return {false, err};
        k = std::move(k_red);
        rows = std::move(rows_red);
        return {true, err};
    }

    /**
     * @brief Reduce the degree of a clamped B-spline curve by one, within tol
     * (NURBS Book A5.11 DegreeReduceCurve, see reduce_degree_rows).
     *
     * @return (success, error bound); on failure k and poles are left unchanged
     */
    template <typename T, size_t dim>
    auto reduce_degree(std::vector<T> &k, std::vector<std::array<T, dim>> &poles, size_t p, T tol) -> std::pair<bool, T>
    {
        std::vector<std::vector<std::array<T, dim>>> rows{poles};
        auto res = reduce_degree_rows(k, rows, p, tol);
        if (res.first)
            poles = std::move(rows.front());
        return res;
    }

    /**
     * @brief The tolerance of a cut on these knots: knot_eps at their scale, knot_eps * max(1, |first|, |last|)
     * (as `onto_parameter_bounds`). Beyond 128 an ulp is larger than knot_eps: a cut an ulp off a knot
     * would be neither snapped onto it nor refused.
     */
    template <typename T>
    auto knot_tol(const std::vector<T> &knots_flats) -> T
    {
        return knot_eps<T> * std::max({T(1), std::abs(knots_flats.front()), std::abs(knots_flats.back())});
    }
    /**
     * @brief The knot nearest to u within knot_tol, u if there is none: a cut that close to a knot is
     * made at the knot. Cut one ulp before it (a loft knot (0.85 + 0.9 + 0.95) / 3 cut at 0.9), a piece
     * would start with a span of an ulp, which a reader that merges close knots takes for a multiplicity
     * above p + 1 (#213).
     *
     * @param tol The tolerance: the overload without it takes knot_tol(knots_flats)
     */
    template <typename T>
    auto snap_to_knot(const std::vector<T> &knots_flats, T u, std::type_identity_t<T> tol) -> T
    {
        auto it = std::lower_bound(knots_flats.begin(), knots_flats.end(), u);
        T nearest = u, d = tol;
        if (it != knots_flats.end() && std::abs(*it - u) < d)
            nearest = *it, d = std::abs(*it - u);
        if (it != knots_flats.begin() && std::abs(*std::prev(it) - u) < d)
            nearest = *std::prev(it);
        return nearest;
    }
    /** @brief snap_to_knot within knot_tol(knots_flats) */
    template <typename T>
    auto snap_to_knot(const std::vector<T> &knots_flats, T u) -> T
    {
        return snap_to_knot(knots_flats, u, knot_tol(knots_flats));
    }
    /**
     * @brief Trim curve's head
     * 
     * @tparam T 
     * @tparam dim 
     * @param p 
     * @param knots_flats 
     * @param poles 
     * @param u 
     * @param tol The tolerance of the cut (the overload without it takes knot_tol(knots_flats)): `trim`
     * gives that of the knots before its first cut to both
     * @throw std::invalid_argument when the cut is within tol of the last knot or past it (nothing left)
     */
    template <typename T, size_t dim>
    auto trim_begin(size_t p, std::vector<T> &knots_flats, std::vector<std::array<T, dim>> &poles, T u,
                    std::type_identity_t<T> tol) -> void
    {
        if(u-knots_flats.front()<tol) return;
        u = snap_to_knot(knots_flats, u, tol);
        // the cut on the last knot (snapped onto it, or past it): no span left, the piece would have no pole (#272)
        if (knots_flats.back() - u < tol)
            throw std::invalid_argument("trim_begin: the cut is on the last knot, nothing is left of the curve");

        insert_knots(u, p, p, knots_flats, poles);

        auto it_l = std::lower_bound(knots_flats.begin(), knots_flats.end(), u);
        auto i_l = it_l - knots_flats.begin();
        // u at p (inserted) or p + 1 (a discontinuity, nothing inserted): p + 1 at the start of the piece
        const bool full = multiplicity(u, knots_flats) > static_cast<std::ptrdiff_t>(p);
        knots_flats.erase(knots_flats.begin(), it_l);
        if (!full)
            knots_flats.insert(knots_flats.begin(), knots_flats.front());
        poles.erase(poles.begin(), std::next(poles.begin(), full ? i_l : i_l - 1));

    }
    /**
     * @brief Trim curve's tail
     * 
     * @tparam T 
     * @tparam dim 
     * @param p 
     * @param knots_flats 
     * @param poles 
     * @param u 
     * @param tol The tolerance of the cut (the overload without it takes knot_tol(knots_flats)): `trim`
     * gives that of the knots before its first cut to both
     * @throw std::invalid_argument when the cut is within tol of the first knot or before it (nothing left)
     */
    template <typename T, size_t dim>
    auto trim_end(size_t p, std::vector<T> &knots_flats, std::vector<std::array<T, dim>> &poles, T u,
                  std::type_identity_t<T> tol) -> void
    {
        if(knots_flats.back()-u<tol) return;
        u = snap_to_knot(knots_flats, u, tol);
        // the cut on the first knot (snapped onto it, or before it): no span left, the piece would have no pole (#272)
        if (u - knots_flats.front() < tol)
            throw std::invalid_argument("trim_end: the cut is on the first knot, nothing is left of the curve");

        insert_knots(u, p, p, knots_flats, poles);

        auto it_h = std::lower_bound(knots_flats.begin(), knots_flats.end(), u);
        auto i_h = it_h - knots_flats.begin();
        knots_flats.erase(std::next(it_h, p), knots_flats.end());
        knots_flats.push_back(knots_flats.back());
        poles.erase(std::next(poles.begin(), i_h), poles.end());

    }
    /** @brief trim_begin within knot_tol(knots_flats) */
    template <typename T, size_t dim>
    auto trim_begin(size_t p, std::vector<T> &knots_flats, std::vector<std::array<T, dim>> &poles, T u) -> void
    {
        trim_begin(p, knots_flats, poles, u, knot_tol(knots_flats));
    }
    /** @brief trim_end within knot_tol(knots_flats) */
    template <typename T, size_t dim>
    auto trim_end(size_t p, std::vector<T> &knots_flats, std::vector<std::array<T, dim>> &poles, T u) -> void
    {
        trim_end(p, knots_flats, poles, u, knot_tol(knots_flats));
    }
    /**
     * @brief Whether `trim` refuses [u1, u2] (in either order) on these knots: once its ends are snapped onto
     * the knots within `knot_tol` and clamped to the curve, the interval is shorter than `knot_tol`; it has
     * no span, and its piece would have no pole (#272). To be asked before a trim that may be empty.
     */
    template <typename T>
    auto trim_leaves_nothing(const std::vector<T> &knots_flats, T u1, T u2) -> bool
    {
        const T lo = fmin(u1, u2), hi = fmax(u1, u2), tol = knot_tol(knots_flats);
        // a, b: where trim_begin and trim_end cut; hi - a: trim_end snaps hi onto a, a knot after trim_begin
        const T a = lo - knots_flats.front() < tol ? knots_flats.front() : snap_to_knot(knots_flats, lo);
        const T b = knots_flats.back() - hi < tol ? knots_flats.back() : snap_to_knot(knots_flats, hi);
        return hi - a < tol || b - a < tol;
    }
    /**
     * @brief Trim between u1 and u2
     * 
     * @tparam T 
     * @tparam dim 
     * @param p 
     * @param knots_flats 
     * @param poles 
     * @param u1 
     * @param u2 
     * @throw std::invalid_argument when `trim_leaves_nothing`; knots_flats and poles are then left unchanged
     *
     * Both ends are snapped with the tolerance of the knots given, knot_tol(knots_flats): the first cut
     * may change the scale of the knots, and with it the tolerance of the second one (#304).
     */
    template <typename T, size_t dim>
    auto trim(size_t p, std::vector<T> &knots_flats, std::vector<std::array<T, dim>> &poles, T u1, T u2) -> void
    {
        // refused before the first cut, so that the curve is left as it was (#272)
        if (trim_leaves_nothing(knots_flats, u1, u2))
            throw std::invalid_argument("trim: the interval is shorter than knot_eps at the scale of the knots, nothing is left of the curve");
        const T tol = knot_tol(knots_flats);
        trim_begin<T,dim>(p,knots_flats,poles,fmin(u1,u2),tol);
        trim_end<T,dim>(p,knots_flats,poles,fmax(u1,u2),tol);
    }
/**
 * Inserts a value into a sorted vector in an ordered and unique manner, with an optional tolerance for equality checking.
 *
 * The function inserts the specified value into the sorted vector while maintaining the order of the elements.
 * If the value is already present in the vector or is within the specified tolerance, it will not be inserted again.
 *
 * @tparam T The type of the elements in the vector.
 * @param vec The vector to insert the value into. It must already be sorted.
 * @param value The value to be inserted into the vector.
 * @param tolerance The tolerance value for equality checking. Defaults to knot_eps<T>.
 */
    template <typename T>
    void insert_unique_ordered(std::vector<T>& vec, T value, T tolerance = knot_eps<T>) {
        auto iter = std::lower_bound(vec.begin(), vec.end(), value);
        if (iter == vec.end() || std::abs(value - *iter) > tolerance) {
            vec.insert(iter, value);
        } // else the value is already in the vector or close enough
    }
/**
 * Inserts a value into a sorted vector in an ordered manner.
 *
 * The function inserts the specified value into the sorted vector while maintaining the order of the elements.
 * If the value is already present in the vector, it will still be inserted at the appropriate position.
 *
 * @tparam T The type of the elements in the vector.
 * @param vec The vector to insert the value into. It must already be sorted.
 * @param value The value to be inserted into the vector.
 */
    template <typename T>
    void insert_ordered(std::vector<T>& vec, T value) {
        auto iter = std::lower_bound(vec.begin(), vec.end(), value);
        vec.insert(iter, value);
    }

} // namespace gbs