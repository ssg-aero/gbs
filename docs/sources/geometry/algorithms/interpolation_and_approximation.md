# Interpolation and approximation

How gbs computes the poles of a curve or a surface that passes through points
([Interpolation](../guide/05_interpolation.md)) or near them
([Approximation](../guide/06_approximation.md)). The functions are in `gbs/bscinterp.h`,
`gbs/bssinterp.h`, `gbs/bscapprox.h` and `gbs/bssapprox.h`.

## The system to solve

A curve of n poles passes through n points $Q_k$ at the parameters $u_k$ when its poles $P_i$
satisfy

$$\sum_{i} N_{i,p}(u_k)\, P_i = Q_k$$

one equation per point. The matrix $N$ of the values of the basis functions is the *collocation
matrix*. A constraint on a derivative gives a row of derivatives of the basis functions instead.
The same matrix serves all the coordinates: it is factorized once and solved for each.

This is the global interpolation of *The NURBS Book* (p. 365, as the code cites it; algorithm
A9.1 in the audit `bench/NURBS_AUDIT.md` of the repository).

## Parameters and knots

1. **Parameters.** Given by the caller, or computed from the points by one of the three modes of
   [Parametrization](../concepts/parametrization.md).
2. **Knots.** Clamped, each inner knot being the mean of p consecutive parameters (equation 9.8
   of the book, `build_simple_mult_flat_knots`). With these knots every basis function has a
   parameter in its support, the condition of Schoenberg and Whitney under which the matrix is
   invertible.
3. **Checks before solving** (`check_interpolation_data`): a degree below the number of points,
   as many parameters as points, parameters that increase strictly. Two consecutive points that
   coincide are refused when the parameters are computed from them, since their parameters would
   be equal.

## A banded solve without pivoting

Each row of the matrix has at most p + 1 values that are not zero, next to the diagonal: the
matrix is banded.

- **Interpolation of points.** The matrix is totally positive, so that Gaussian elimination
  without pivoting is stable (de Boor) and stays inside the band. gbs assembles the matrix
  directly into the band and factorizes it there: the cost is proportional to the number of
  points, where a dense factorization grows with its cube.
- **A guard.** The factorization watches its pivots and its multipliers. If a pivot is too small
  or a multiplier exceeds 1e4 (`interp_band_max_growth`), it gives up and the system is solved
  again with pivoting: a sparse LU from 100 unknowns (`interp_sparse_threshold`), a dense one
  below. The systems with constraints on derivatives (`interpolate_c1`, `interpolate_c2`,
  `gbs.interpolate`) are not totally positive and may take that path.
- **A singular system raises**: repeated parameters, two constraints that say the same thing, or
  values that are not finite give a `ValueError`, not a curve.

The comments of the code (`gbs/bscinterp.h`) give the reason of the design: a general sparse LU
spent about 60 % of the time of an interpolation in its numeric factorization.

## Tangents and curvatures: piecewise Hermite

`interpolate_c1` and `interpolate_c2` take one constraint of each order at every point: the
point and its first derivative, and the second derivative too for `interpolate_c2`. The curve is
of degree 3 (or 5), with one knot per point, of multiplicity 2 (or 3), and its parameter is the
one of the points. Each span between two points is then set by its two ends alone.

Where the derivatives are not given, `build_3pt_tg_vec` estimates them by Bessel's method (the
book, p. 386), from each point and its two neighbours.

## Surfaces through a grid

For a grid of points, the system separates: with $M_u$ and $M_v$ the collocation matrices of the
two directions, the poles P satisfy $M_u\, P\, M_v^{T} = Q$ (algorithm A9.4 in the audit). gbs
factorizes the two small matrices once and solves along one direction, then along the other,
never forming the matrix of the whole grid. The parameters are computed per row and per column
and averaged, then brought to [0, 1].

## Least squares

With fewer poles than points the system has no solution, and the poles are chosen to make the sum
of the squared distances smallest (the book, algorithm A9.6 and equations 9.63 to 9.67). That is
the solution of the normal equations

$$(N^{T} N)\, P = N^{T} Q$$

whose matrix is symmetric, positive definite and banded. gbs solves them by a Cholesky
factorization ($LDL^T$): dense below 100 points, sparse above (`approx_sparse_threshold`). The
cost is proportional to the number of points.

The comment of the code states the trade: the dense QR factorization this replaced is better
conditioned, but its cost grows with the number of points times the square of the number of
poles. The tests compare the two results.

When the two ends are kept (`fix_bound`), the first and last poles are set to the first and last
points and taken out of the unknowns.

For a surface on a full grid the least squares separate like the interpolation,
$C_u\, P\, C_v = M_u^{T} Q\, M_v$ with $C = M^{T} M$. For scattered constraints
(`gbs.approx(constraints, ...)`) nothing separates: one dense system on all the poles, solved by
a QR factorization with column pivoting. Keep it to a few hundred poles.

## Refining to a tolerance

`refine_approx` is a heuristic of gbs, not an algorithm of the book:

1. fit the curve on its current knots;
2. measure the distance of each point to the curve at its parameter; stop if the largest is below
   `d_max` and the mean below `d_avg`;
3. else insert one knot at the parameter of the worst point among those that are well inside
   their span, at least a third of the span away from both knots (`approx_min_span_fraction`), so
   that knots do not pile up;
4. fit again, up to `n_max` passes, and stop when the curve has nearly as many poles as there are
   points.

The filter of step 3 decides where to insert only; the stop test of step 2 counts every point.

A curve that is not a B-spline is first sampled (`deviation_based_params`): from 30 parameters,
plus the parameters where the curve may not be smooth (the knots of a B-spline, the joints of a
composite curve), points are added wherever the deviation asked is exceeded. The samples are then
fitted and refined as above.

## Known limits

- The least squares are not weighted and have no smoothing term.
- The parameters of the points are never corrected after a fit.
- `refine_approx` inserts one knot per pass and fits again from scratch each time: a tight
  tolerance on many points costs many fits. It can stop without meeting the tolerance, silently.
- The normal equations lose precision on badly conditioned data: many poles for few points,
  points clustered in the parameter.
- The scattered fit of a surface is dense.
- No closed or periodic curves: the knots are always clamped.
