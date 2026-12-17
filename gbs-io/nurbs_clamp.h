#pragma once

/**
 * @file nurbs_clamp.h
 * @brief Clamping of unclamped (e.g. periodic) B-spline knot vectors, shared by the readers of
 * exchange formats (STEP, IGES).
 *
 * gbs curves and surfaces are clamped: their domain is [k.front(), k.back()]. A file may give an
 * unclamped knot vector, whose domain is [k[p], k[n]]: clamp() inserts the end knots until they
 * have the multiplicity p + 1 and drops the poles and knots outside the domain, which leaves the
 * geometry unchanged on the domain.
 *
 * The poles are given as rows (one per curve, or one per row of a surface), all of the same size,
 * and the same knot insertions are made in each of them. P is a pole type with the gbs vector
 * operators (std::array<T, d>, homogeneous for a rational B-spline).
 */

#include <gbs/bscurve.h> // the vector operators (vecop), in both the header and the module builds

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <utility>
#include <vector>

namespace gbs::io
{
    /// Inserts the knot u once into a clamped or unclamped knot vector, for every row of poles (Boehm).
    template <typename Real, typename P>
    void insert_knot(std::vector<Real> &k, std::vector<std::vector<P>> &rows, std::size_t p, Real u)
    {
        const auto span = static_cast<std::size_t>(std::upper_bound(k.begin(), k.end(), u) - k.begin()) - 1;
        const auto s = static_cast<std::size_t>(std::count(k.begin(), k.end(), u));
        for (auto &poles : rows)
        {
            std::vector<P> q;
            q.reserve(poles.size() + 1);
            for (std::size_t i = 0; i <= poles.size(); ++i)
            {
                if (i + p <= span)
                    q.push_back(poles[i]);
                else if (i + s > span)
                    q.push_back(poles[i - 1]);
                else
                {
                    const Real a = (u - k[i]) / (k[i + p] - k[i]);
                    q.push_back(a * poles[i] + (Real(1) - a) * poles[i - 1]);
                }
            }
            poles = std::move(q);
        }
        k.insert(k.begin() + static_cast<std::ptrdiff_t>(span) + 1, u);
    }

    /// Clamps the start of a knot vector at its domain start k[p] (multiplicity p + 1).
    /// The multiplicities of the knots must not exceed p + 1.
    template <typename Real, typename P>
    void clamp_start(std::vector<Real> &k, std::vector<std::vector<P>> &rows, std::size_t p)
    {
        const Real a = k[p];
        while (static_cast<std::size_t>(std::count(k.begin(), k.end(), a)) < p)
            insert_knot(k, rows, p, a);
        const auto j = static_cast<std::size_t>(std::lower_bound(k.begin(), k.end(), a) - k.begin());
        if (j == 0)
            return; // already clamped
        // a of multiplicity p + 1 (given so, the knots before it outside the domain): the j knots before it
        // and the j first poles do not count on the domain. Of multiplicity p (inserted up to p): the curve
        // starts at the pole j - 1, and a copy of a replaces the j knots before it.
        const bool full = static_cast<std::size_t>(std::count(k.begin(), k.end(), a)) > p;
        k.erase(k.begin(), k.begin() + static_cast<std::ptrdiff_t>(j));
        if (!full)
            k.insert(k.begin(), a);
        const auto dropped = static_cast<std::ptrdiff_t>(full ? j : j - 1);
        for (auto &poles : rows)
            poles.erase(poles.begin(), poles.begin() + dropped);
    }

    /// Clamps both ends of a (possibly unclamped, e.g. periodic) knot vector.
    template <typename Real, typename P>
    void clamp(std::vector<Real> &k, std::vector<std::vector<P>> &rows, std::size_t p)
    {
        clamp_start(k, rows, p);
        std::ranges::reverse(k);
        for (auto &x : k)
            x = -x;
        for (auto &poles : rows)
            std::ranges::reverse(poles);
        clamp_start(k, rows, p);
        std::ranges::reverse(k);
        for (auto &x : k)
            x = -x;
        for (auto &poles : rows)
            std::ranges::reverse(poles);
    }

    /// True if both ends of the knot vector have the multiplicity p + 1.
    template <typename Real>
    bool clamped(const std::vector<Real> &k, std::size_t p)
    {
        return k.size() > 2 * p + 1 && k[0] == k[p] && k[k.size() - 1] == k[k.size() - 1 - p];
    }
} // namespace gbs::io
