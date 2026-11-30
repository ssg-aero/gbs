# Closest points

How gbs finds the nearest points of [Closest points](../guide/10_closest_points.md): a Newton
iteration for the local searches, and a subdivision that starts it for the global ones. The code
is in `gbs/intersect/projection.h`, behind the functions of `gbs/extrema.h`. The design note is
[`nlopt_removal.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/nlopt_removal.md):
these functions replaced a derivative-free optimizer of the NLopt library, which gbs no longer
depends on.

## One formulation for four problems

Point and curve, point and surface, curve and curve, curve and surface: each is the minimum of

$$f(x) = \tfrac{1}{2}\, |r(x)|^2$$

where r is the difference of the two points and x the one to three parameters, kept in their box:
the bounds of the curves and surfaces. The dimension of the space does not matter.

## The local search: Newton in a box

A step solves $H\, dx = -g$, with g the gradient and H the full Hessian

$$H = J^{T} J + \sum_k r_k\, \nabla^2 r_k$$

J being the derivative of r. The second term is what many implementations drop (Gauss-Newton).
gbs keeps it, so that the convergence stays quadratic when the distance at the minimum is not
zero, the usual case of a projection.

The iteration is guarded:

- where H is not positive definite, or the geometry has no second derivatives, the step uses
  $J^{T} J$ alone (Gauss-Newton);
- where $J^{T} J$ is singular, it is damped (Levenberg-Marquardt);
- a parameter that sits on a bound with the gradient pushing outwards is held for the step: the
  search then slides along the bound, which is how the end of a curve or the side of a surface is
  found when it is the nearest point;
- the step is halved until f does not increase;
- on a closed curve or surface, when the search stops on a bound and the opposite bound gives the
  same distance, it starts again across the seam.

It stops when the step is below the tolerance on the parameters, after 100 iterations at most.

A curve or a surface says whether it has second derivatives (`has_second_derivatives` in C++); a
curve on a surface and an offset surface answer for the surface they hold. Where they are
missing, the search is by Gauss-Newton.

## The global search: branch and bound

Newton finds the minimum next to its start. To find the nearest point of all, the starts must
cover every minimum. A grid of samples misses a minimum that lies between two samples; gbs uses a
best-first branch and bound instead.

1. **Pieces.** The curve is cut into its Bézier pieces, and a surface into patches
   ([Intersections](intersections.md) describes these pieces, which the intersections share).
2. **Lower bounds.** For each piece, a distance that no point of the piece can beat: the distance
   to the box of its poles, tightened by a slab around its chord (or around the plane of a patch).
3. **Best first.** The pieces wait in a queue ordered by their lower bound. The one with the
   smallest bound is examined first, so that a good candidate is found early.
4. **Pruning.** A piece whose lower bound cannot beat the best distance found, beyond rounding
   errors, is dropped.
5. **Flat pieces go to Newton.** A piece that is flat within a tenth of its size is not cut
   further: Newton starts from it. For a piece of curve, from the nearest point of its chord. For
   a patch, from two starts: its centre, and the estimate on the bilinear patch of its corners.
   Each alone failed on a case of the tests: the centre on a surface with a line where a
   derivative vanishes, the estimate at the pole of a sphere.
6. **Other pieces are halved**, and their halves go back to the queue.

The search ends when the queue is empty, or after 100 000 pieces.

### What is not guaranteed

The note records an attempt to certify the minimum to a margin: cut the flat pieces on until
their lower bound reaches the best distance less the margin. It was measured and abandoned: near
a minimum at a distance that is not zero, the lower bounds converge only as fast as the pieces
flatten, so that a margin of 1e-6 on a sphere took 53 000 patches, and near-ties exhausted any
budget.

The search therefore trusts Newton on a flat piece. It finds the minimum of the piece unless the
piece, flat as it is, holds two distinct minima.

### Geometries without poles

The bounds above come from the poles of B-splines. A primitive has its own boxes. Any other curve
or surface is boxed from samples, which is not a proof. Surfaces that are not in space keep the
grid of starts (30 × 30 by default).

## What was measured

The note compares, on 1 640 queries, the functions before and after, with the same benchmark
(`bench/bench_extrema.cpp`):

- the new functions are never farther than the old ones, and nearer on 19 queries, by up to 0.21
  on a B-spline where the old optimizer stopped in another basin;
- on the cases with a known exact distance, the result is within 2e-15 of it on every query;
- the local searches evaluate the geometry 23 to 68 times where the old optimizer took 55 to
  6 101.

The times are in [Closest points](../guide/10_closest_points.md). The subdivision costs more than
the grid it replaced on easy cases, 1.2 times on a point and a sphere and 2.3 times on a curve and
a surface, and finds the minimum on the queries where the grid missed it.

## Minimizing without derivatives

One function of gbs still minimizes without derivatives: `gbs::nelder_mead` (C++), a simplex
method in a box of a few variables, for the problems whose function is not a distance between two
geometries. Nothing in gbs calls it: it is offered to the applications that had been using the
optimizer gbs depended on before. Design note:
[`nelder_mead.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/nelder_mead.md).

- The number of variables is known at compile time; the simplex lives on the stack.
- A variable with infinite bounds is free; one with equal bounds is held.
- The start is brought inside the box; a value that is not a number counts as infinite.
- It stops when every vertex is within `tol_x (1 + |x|)` of the best one, restarts from the best
  point up to 5 times to leave a collapsed simplex, and says whether it converged.
- It finds a local minimum only, and the restarts about double its cost.

## Known limits

- One nearest point is returned, even where several exist.
- The budget of 100 000 pieces ends a global search without a flag in the result.
- The lower bounds of geometries without poles are sampled.
- The thresholds (flatness 0.1, 100 iterations, 30 halvings of a step) are fixed in the code.
