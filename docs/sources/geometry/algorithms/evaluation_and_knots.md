# Evaluation and knots

How gbs evaluates B-splines and edits their knots and degree: the algorithms, their source in
*The NURBS Book* (Piegl and Tiller, 2nd edition), and the choices that differ from it. The
functions are in `gbs/basisfunctions.ixx` and `gbs/knotsfunctions.ixx`; the classes of
[Curves](../guide/02_curves.md) and [Surfaces](../guide/03_surfaces.md) call them.

The algorithm numbers below are those the comments of the code give. Where the code does not
name its algorithm, the correspondence comes from the audit `bench/NURBS_AUDIT.md` of the
repository, and is marked (audit).

## Evaluation

| Step | Function | Algorithm |
|---|---|---|
| Find the span of u | `find_span` | A2.1 (FindSpan), with the number of poles for `n` |
| The p + 1 basis functions that are not zero | `basis_funcs` | A2.2 |
| These functions and their derivatives up to order n | `ders_basis_funs` | A2.3 |
| A point or a derivative of a curve | `eval_value_decasteljau` | A3.1 (audit), on A2.2 or A2.3 |
| The derivatives 0 to n of a curve, in one pass | `eval_ders_decasteljau` | A3.2 (audit) |
| A point or a mixed derivative of a surface | `eval_value_decasteljau` (u, v) | A3.5 (audit) |
| The mixed derivatives of a surface, in one pass | `eval_ders_decasteljau` (u, v) | A3.6 (audit) |
| The derivatives of a rational curve | `eval_rational_ders` | A4.2 |
| The mixed derivatives of a rational surface | `eval_rational_ders` (u, v) | A4.4 (RatSurfaceDerivs) |

A point costs O(p²) operations for a curve of degree p, whatever its number of poles: the span is
found by bisection, then only p + 1 poles are combined.

**No allocation up to the degree 24.** The working arrays of A2.2 and A2.3 are on the stack, sized
for the degree 24 (`bspline_stack_max_degree`). Above it, the same algorithm runs on arrays on the
heap: the algorithm is written once, on a type of working storage given as a template parameter
(`gbs::basis_detail`, `stack_scratch` and `heap_scratch`), and the evaluators choose by the degree;
the heap versions are kept out of line, so that the evaluation up to the degree 24 is compiled as
before. A point of degree 40 costs about 0.7 µs; the recurrence of Cox and de Boor (equation 2.5 of
the book), function by function, that served above 24 before, doubled its cost with each degree:
0.4 s at the degree 25, hours at 40. The interpolations, approximations and shaping functions take
the same path. Against the recurrence and the algorithm of de Boor, up to the degree 40, the values
and the derivatives agree within 3e-14 relative (design note
[`bspline_high_degree_eval.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/bspline_high_degree_eval.md)).

**One pass for all the orders.** The derivatives of all orders at a parameter come from a single
A2.3 pass, not from one evaluation per order. `Curve::derivatives` and `Surface::derivatives`
expose it in C++; the arc-length derivatives `d_dm2`, the normals and the closest-point
iterations use it.

**Rational geometry.** A rational curve is evaluated as a polynomial curve on its homogeneous
poles (one more coordinate), then its derivatives are brought back by the quotient rule (A4.2,
A4.4). The table of homogeneous derivatives comes from one A2.3 pass per direction.

**A misleading name.** `eval_value_decasteljau` does not run de Casteljau's algorithm: it is A2.2
or A2.3 followed by the sum over the poles. Its argument `use_span_reduction`, still in the Python
function `gbs.eval`, has no effect any more.

**What is not checked.** These functions take raw arrays and check nothing: sizes, order of the
knots, parameter inside the knots. `find_span` clamps the span outside the knots, so that an
evaluation there extends the first or the last piece. The bounds are checked one level up, by the
classes.

The file `bench/REPORT.md` of the repository (13 June 2026; clang 21, `-O3 -march=haswell`, Linux,
a curve of 60 poles, 200 000 evaluations) gives the time of one point of a curve against the
recursive evaluation gbs had before:

| Degree | Recursive, before | A2.3, now | `eval_value_deboor_cox` |
|---|---|---|---|
| 2 | 49 ns | 9.5 ns | 88 ns |
| 3 | 143 ns | 14.8 ns | 99 ns |
| 5 | 848 ns | 25.4 ns | 121 ns |
| 7 | 4971 ns | 38.1 ns | 173 ns |

`eval_value_deboor_cox` is an older evaluator that allocates at each call; it is kept, compiles
for dimension 3 and above only, and is not what the classes use.

## Knots

| Operation | Function | Algorithm |
|---|---|---|
| Insert a knot r times | `insert_knots` | A5.1 (audit) |
| Insert a knot in a surface | `BSSurface::insertKnotU`, `insertKnotV` | A5.2 (audit): A5.1 on every row |
| Remove a knot within a tolerance | `remove_knot(u, p, num, U, Pw, tol)` | A5.8 (RemoveCurveKnot), transcribed |
| Remove a knot without a test | `remove_knot(u, num, U, P, p)` | A5.8 without its tolerance test |
| Remove a knot known to be removable | `remove_removable_knot(u, num, U, P, p)` | equations 5.28 and 5.29, meeting in the middle away from a small a_i or 1 - a_i |
| Bézier pieces of a B-spline | `bezier_segments` | repeated knot insertion |
| The same, in one pass | `bezier_poles` | A5.6 |
| Cut at a parameter | `trim`, `trim_begin`, `trim_end` | knot insertion up to the multiplicity p + 1, then the poles outside dropped |
| Change the interval | `change_bounds` | affine map of the knots; the two ends set exactly |

**Insertion never goes beyond the degree.** `insert_knots` caps the number of insertions so that
the multiplicity stays at most p, and does nothing at the two ends. The multiplicity already
there is counted by exact equality of the knots.

**Removal with and without a tolerance.** The first form is the algorithm of the book: it removes
the knot as many times as the curve allows within `tol`, and returns how many. The second removes
without testing; if the knot was not removable the curve changes. gbs uses it only where the knot
is known to be removable within a tolerance tested before (degree reduction, joins of surfaces).

A5.8 solves the equations of the insertion of the knot back, P_i = a_i Q_i + (1 - a_i) Q_(i-1),
from both ends up to the middle index, dividing by a_i on one side and by 1 - a_i on the other.
Next to a close knot one of them is tiny, and the rounding of the poles grows as the inverse of
the gap. `remove_removable_knot`, for a knot removable exactly, meets in the middle too, unless
the forward recurrence would then divide by an a_i below 0.3 or the backward one by a 1 - a_i
below 0.3 (a_i decreases along i): the meeting moves to the nearest equation where neither does.
The threshold only picks the equation left out, the result is the same in exact arithmetic; 0.3
gave the smallest errors among the values tried (0.1 to 0.4). Always taking the stable side
(threshold 1/2) is worse: with all a_i a little above 1/2, the whole chain is solved forward and
its errors add up, 70 to 100 times per removal at degree 9.

**Cuts snap to the knots.** A cut asked within `knot_eps` of a knot is made at the knot, and a cut
within `knot_eps` of an end does nothing, so that cutting at a parameter computed with a rounding
error does not leave a span of width 1e-15. `knot_eps` is taken at the scale of the knots,
`knot_tol` = `knot_eps` × max(1, |first knot|, |last knot|). `trim` computes it once, on the knots
it is given, for both of its cuts: the first cut may change the scale of the knots, and the second
one took the tolerance of the knots left (#304: on a curve from -10 to 1 cut first at -1, a cut at
0.5, 1e-13 after a knot, was no longer made at the knot). `trim_begin`, `trim_end` and
`snap_to_knot` have an overload that takes this tolerance as a last argument.

**Isoparametric curves.** `isoU(u)` inserts the knot u up to the multiplicity of the degree along
u; a column of poles of the refined surface is then the control polygon of the curve.

## Degree

| Operation | Function | Algorithm |
|---|---|---|
| Raise the degree of a Bézier piece | `increase_bezier_degree` | equation 5.36 (audit) |
| Raise the degree of a B-spline | `increase_degree` | A5.9 (audit), in three separate steps |
| Lower the degree of a Bézier piece | `reduce_bezier_degree` | § 5.6, BezDegreeReduce of A5.11, equations 5.41 and 5.42 |
| Lower the degree of a B-spline | `reduce_degree`, `reduce_degree_rows` | A5.11 (DegreeReduceCurve) |

**Elevation in three steps.** Where A5.9 interleaves them, `increase_degree` runs one after the
other: the curve is cut into its Bézier pieces, each piece is raised, the pieces are put end to
end, and the knots that the cutting added are removed (`remove_removable_knot`, without a
tolerance test, since they are removable by construction), in one pass that moves only the end
of the arrays. The gaps between the knots no longer matter (#303: with A5.8, two knots 1e-8 apart
moved a curve of degree 6 by 2.6). The rounding grows with the degree, from the many removals of
each knot. Measured against a 50-digit reference on a corpus of random curves, with or without
close knots, the largest error of the poles relative to the largest pole is of the order of 1e-15
up to degree 4, 1e-14 at degrees 5 and 6, 1e-12 at 7 and 8 (up to 7e-12), 1e-11 at 9 (up to
5e-11) and 1e-10 at 10: orders of the worst cases met, not bounds. It is never more than 6 times
that of A5.8 on the same curve. The comparison of the repository with OpenCascade (`bench/COMPARE_AUDIT.md`, June 2026,
before #303) had OpenCascade 1.8 times faster on this operation; the removal in one pass has
since taken 15 to 45 % off, not compared again.

**Reduction returns a bound.** `reduce_degree` returns whether it succeeded and a bound on the
deviation. The bound is rigorous, an upper bound of the largest distance between the two curves:
the distance between their control polygons once the reduced curve is raised back to the degree
and the knots of the original. On failure the curve is left as it was. It assumes clamped knots,
and is written for polynomial curves; the surfaces apply it to all their rows at once
(`reduce_degree_rows`), with one decision for the whole surface.

## Knots for an interpolation

`build_simple_mult_flat_knots(u, p)` gives the clamped knots of an interpolation of degree p at
the parameters u: each inner knot is the mean of p consecutive parameters (equation 9.8 of the
book). With these knots the matrix of the interpolation is banded and never singular.
[Parametrization](../concepts/parametrization.md) gives the three ways of choosing the parameters
themselves (equations 9.5 and 9.6 for the chord length and the centripetal one, audit).

## Not implemented

From the same audit: A2.4 and A2.5 (one basis function and its derivatives; the recurrence of
Cox and de Boor serves instead) and A3.4 (a second way to the derivatives of a curve; A3.2
serves instead). None is needed by the rest of the library.

## Known limits

- Above the degree 24 each evaluation allocates its working arrays. The band LU solver of the
  interpolations (`band_lu`) still refuses those degrees and hands over to the pivoted sparse LU:
  the collocation matrix is ill conditioned there.
- `gbs.basis_function` (and `basis_function` in C++), the recurrence that defines one basis
  function, keeps its cost, doubling with each degree: a reference, not an evaluator.
- Three functions are named `remove_knot`, with close argument lists; and `multiplicity` has two
  forms with the arguments in opposite orders, one within `knot_eps` and one by exact equality.
