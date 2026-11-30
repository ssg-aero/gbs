# Tolerances

gbs has no global tolerance to set. Each function that needs one takes it as an argument, with a
default; the defaults are constants of the header `gbs/gbsconstants.h`. They are templates on the
floating-point type in C++; the values below are those of the double precision, the only one in
Python. The constants themselves are not exposed in Python, their values are the defaults of the
arguments.

## Parameters: `knot_eps`

`knot_eps` is 100 times the machine epsilon: 2.2e-14 in double precision, 1.2e-5 in single
precision. Two knots, or a parameter and a knot, closer than that are the same.

It is what lets a parameter computed with a rounding error still be on the bounds of a curve. A
B-spline curve or surface, and a trimmed curve, evaluate a parameter within `knot_eps` beyond
their bounds [a, b] as it is given; beyond by more, but by at most `knot_eps` times their
magnitude max(1, |a|, |b|), at the bound itself; further, they raise. On [0, 4] the margin is
4 `knot_eps`, 8.9e-14:

```{literalinclude} ../examples/concepts.py
:start-after: "# [bounds_tolerance]"
:end-before: "# [/bounds_tolerance]"
:dedent: 4
```

The same tolerance decides that a cut asked next to a knot is made at the knot, and that a cut
asked at an end does nothing.

The margin of the evaluation is relative, so that a parameter computed as a + (b − a) k / n with
k = n, or as u1 + u2 − t, still evaluates on bounds of a thousand, where a rounding error is
1.1e-13. The same margin holds for `isoU`, `isoV` and the parameters imposed on a loft. The
comparisons of two knots, and of a cut with a knot, stay absolute: with knots of a few hundreds,
the rounding of one operation is already larger than `knot_eps`, and a cut asked a rounding error
away from a knot is not made at the knot. Keep the parameters of the order of 1 when cutting near
knots, or compare them yourself. (`changeBounds` brings a curve to the
interval wanted.) This is not a remote case: the sections that `loft` converts on a large model
have parameters that run over thousands ([Building surfaces](../guide/07_building_surfaces.md)).

## Distances

| Constant | Value | Default of |
|---|---|---|
| `extrema_tol` | 1e-6 | the closest points (`extrema_*`), and the distance under which two points are the same for the intersections (`tol`) |
| `approx_dev_max` | 1e-3 | the largest deviation accepted by an approximation |
| `approx_dev_avg` | 1e-4 | its mean deviation |
| `delaunay_tol` | 1e-10 | the constrained Delaunay triangulation |

These are lengths, in the unit of the model, which gbs does not know: with a part in millimetres
and one in metres, the same default does not mean the same precision. Give the tolerance when the
size of the geometry is far from 1.

One default is an angle, not a length: `bs_conversion_dev`, 0.01, the sine of the largest turn of
a curve between two samples when it is sampled to be converted to a B-spline, as `loft` does with
sections that are not B-splines.

The intersections take two more numbers: `angular_tol`, 1e-3, the sine of the angle under which
two curves or two surfaces that cross are said tangent, and `max_pairs`, 200 000, a cap on the
pairs of pieces examined. From `tol` the algorithms derive other thresholds (10 `tol`, `tol`/2...)
that cannot be set; the page on the intersections gives them.

## Sizes

| Constant | Value | Meaning |
|---|---|---|
| `bspline_stack_max_degree` | 24 | the highest degree evaluated without allocating memory |
| `approx_sample_count` | 30 | the points sampled on a curve to approximate it |
| `bs_conversion_np`, `bs_conversion_degree` | 100, 5 | the points and the degree of a conversion to a B-spline |
| `loft_v_degree_max` | 3 | the highest degree of a loft across its sections |
| `parallel_min_size` | 1000 | the number of points from which an evaluation in bulk runs in parallel |
| `parallel_batch_min_size` | 8 | the number of constructions from which a batch runs in parallel |

The BREP kernel has its own tolerances, on vertices, edges and faces:
[Tolerances of the BREP kernel](../../brep/concepts/tolerances.md).
