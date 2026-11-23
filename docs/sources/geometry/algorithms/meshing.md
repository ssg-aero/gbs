# Meshing

How gbs builds the structured grids of [Meshing](../guide/13_meshing.md) and its constrained
Delaunay triangulations. The code is in `gbs-mesh/` (`tfi.h`, `smoothing.h`, `cdt.h`) and, for the
exact predicates, in `inc/topology/robustPredicates.h`.

## Transfinite interpolation

A patch has two parameters, ξ and η, each from 0 to 1. Curves are given at stations
$\xi_i$ and $\eta_j$: the curves $X(\xi_i, \eta)$ along which ξ is constant, and the curves
$X(\xi, \eta_j)$. The transfinite interpolation is the surface that holds them all:

$$X(\xi, \eta) = U + V - UV$$

with

$$U = \sum_i \alpha_i(\xi)\, X(\xi_i, \eta), \qquad V = \sum_j \beta_j(\eta)\, X(\xi, \eta_j), \qquad
UV = \sum_i \sum_j \alpha_i(\xi)\, \beta_j(\eta)\, X(\xi_i, \eta_j)$$

U interpolates the curves of the first family, V those of the second, and UV, the surface
through the crossing points alone, is counted twice and taken off once. It is the construction
of a Gordon surface ([Lofting and Gordon surfaces](lofting_and_gordon.md)), evaluated at the
points of a grid instead of being kept as a surface.

**Blend functions.** $\alpha_i$ is 1 at the station $\xi_i$ and 0 at the others. gbs builds
them as B-spline functions by interpolation:

- with slope control, the function also has a zero derivative at every station (a cubic Hermite
  interpolation): the grid lines leave each curve held with the direction of its neighbours. This
  is what the Python function uses;
- without it, the function is linear between two stations, and quadratic through three or more.

In C++ the template parameters `P` and `Q` let the curves carry derivatives across them as well
as positions; the Python functions use positions only.

**The points on the curves.** Before the blend, each curve is sampled: `msh_curves_lattice`
finds the parameters where the curves cross (`lattice_intersections`, by the closest points of
the curves), checks that they meet within the tolerance, and spreads the points of each span
between two crossings evenly in arc length. The numbers of points of the spans are in proportion
to their lengths.

**In parallel.** The blend runs in parallel over one index of the grid.

## Elliptic smoothing

The smoother solves, for the coordinates x and y of the grid as functions of ξ and η, a
homogeneous elliptic system:

$$a\, X_{\xi\xi} - 2b\, X_{\xi\eta} + c\, X_{\eta\eta} = 0, \qquad
a = |X_\eta|^2,\quad b = X_\xi \cdot X_\eta,\quad c = |X_\xi|^2$$

discretized by centred differences. Each sweep computes every inner point from its eight
neighbours of the previous sweep (a Jacobi iteration, on two copies of the grid).

- The sweep of one row reads the previous copy only: the rows are independent, and run in
  parallel from 1000 inner points. The result is the same bit for bit as in sequence, the test
  checks it.
- It stops when the largest move of a point, $|dx| + |dy|$, is below the tolerance, or after the
  number of sweeps given.
- There is no control term: the equations are homogeneous, and the spacing of the grid next to
  its sides is whatever they give.

The news of the repository (version 0.5.0) report the parallel sweep 5 times faster at 10 000
inner points and 16 times at a million, on 64 cores.

## Constrained Delaunay triangulation

`ConstrainedDelaunay<T>` triangulates points of the plane. Design note:
[`brep3_pr02_cdt.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_pr02_cdt.md).

1. **Insertion** (Bowyer-Watson). The triangulation starts as one large triangle around the box
   given. A point is inserted by removing the triangles whose circumcircle holds it, the *cavity*,
   and joining the point to the edges of the cavity. The triangle that holds the point is found by
   walking from the last one. A point within `eps` of a vertex is that vertex.
2. **Constraints** (Sloan). An edge that must be in the triangulation and is not is recovered: the
   edges it crosses are flipped until it appears, then the edges made on the way are flipped back
   to the Delaunay condition where they can be. A vertex that lies on the edge splits it. Once
   set, a constrained edge is never crossed by a cavity; a point inserted on it splits it.
3. **Domain.** From the outside, the number of constrained edges crossed to reach a triangle
   tells whether it is inside: odd inside, even outside. Holes, and islands inside holes, follow
   from the same rule. `remove_outside()` deletes the triangles outside.
4. **Refinement, by the caller.** Before the removal, `place(point)` says whether a point falls
   outside the domain, inside, or inside while encroaching a constrained edge (in the circle of
   which the edge is a diameter, Ruppert's criterion). A mesher uses it to insert circumcentres
   safely; the mesher of the faces of the BREP kernel does.

### Exact predicates

Two tests decide everything: on which side of a line a point lies (`orient2d`), and whether a
point is inside the circle through three others (`incircle`). Computed in floating point, they
give contradictory answers on nearly aligned or nearly cocircular points, and a triangulation
that loops or breaks. gbs uses J. R. Shewchuk's adaptive predicates: a fast floating-point
evaluation with an error bound, and an exact evaluation in expansions when the bound does not
settle the sign. The sign returned is always the true one, and the same on every platform.

They assume IEEE 754 arithmetic rounded to nearest, without fused multiply-add. The header
disables the contraction of operations for GCC and Clang. The fast floating-point mode of MSVC
(`/fp:fast`) breaks them; the build option `GBS_MSVC_FAST_MATH` is off by default for that
reason.

### Cost

The design note measures, in a release build, points inserted in random order:

| Points | Time |
|---|---|
| 10 000 | 0.03 s |
| 100 000 | 0.43 s |
| 1 000 000 | 42 s |

The walk that locates each point costs about the square root of the number of points when they
come in random order: the million takes a hundred times the hundred thousand. The points are not
sorted along a space-filling curve first. A constrained edge across a million points is recovered
in 1.7 ms. The note does not name the machine.

### The older triangulation

`inc/topology/` holds an earlier mesher on a half-edge structure: Bowyer-Watson insertion, edge
recovery, quality criteria, refinement of the triangulation of a surface. It is still compiled
and tested, and provides the exact predicates, but nothing else in gbs uses it. The header of
`cdt.h` says why it was replaced: its elements are linked by shared pointers, its insertion
visits every face (6.8 s for 20 000 points against 0.05 s), and its constrained version handled
neither holes nor inner constraints.

Two pairs of names are close and mean opposite things: `orient_2d` and `in_circle`
(`baseGeom.h`, `baseIntersection.h`) are plain floating-point tests, `orient2d` and `incircle`
(`robustPredicates.h`) are the exact ones.

## Known limits

- The triangulation is of the plane. To triangulate a surface, the caller maps it to its
  parameters, scales them, and refines; that is the work of the BREP mesher.
- A constrained edge that crosses another is refused, not split.
- Without a constrained boundary, an edge of the convex hull can be missing after
  `remove_outside`.
- No point can be inserted after `remove_outside`.
- The insertion is not sorted: a million points in random order are slow.
- Nothing here is bound in Python.
- The folder `gbs-mesh` also holds `halfedgemesh.h` and `types.h`, the start of a mesh structure
  for CUDA: they declare structures without functions, in single precision, and cannot be
  included with `inc/topology`. They are not part of the library in practice.
