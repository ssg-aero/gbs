# Approximation

Approximating is building a curve or a surface that passes near given points, with fewer poles
than points: measured points, the many points of a computed profile, or the samples of a curve
that is not a B-spline. The fit is in the least-squares sense: the poles make the sum of the
squared distances smallest, each point being compared with the curve at its own parameter.

```{image} ../images/ap_profile.png
:alt: The 201 points of an aerofoil profile; above, a curve of 8 poles that misses the leading edge; below, a curve of 17 poles that follows every point
```

Every line of code below comes from the script
[`approximation.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/approximation.py),
which the tests run. The points are those of a NACA four-digit profile of chord 1, from the
trailing edge round the leading edge and back:

```{literalinclude} ../examples/approximation.py
:pyobject: profile_points
```

## With a given number of poles

```{literalinclude} ../examples/approximation.py
:start-after: "# [poles]"
:end-before: "# [/poles]"
:dedent: 4
```

`approx(points, degree, n_poles, mode)` fits a curve of `n_poles` poles on evenly spaced knots.
The curve passes through the first and the last point exactly. Its parameter is the one the mode
gives to the points, not brought to [0, 1] unless a last argument `True` asks for it: here the
length along the polygon of the points, from 0 to 2.05.

The number of poles must be at least the degree plus one and at most the number of points; gbs
raises a `ValueError` otherwise.

Evenly spaced knots serve this profile badly: the points turn sharply round the leading edge, and
the knots are no denser there than elsewhere. The largest distance to the points falls slowly, to
0.058 with 8 poles and still 0.0032 with 40.

## Within a tolerance

```{literalinclude} ../examples/approximation.py
:start-after: "# [tolerance]"
:end-before: "# [/tolerance]"
:dedent: 4
```

Without a number of poles, `approx(points, degree, mode, fix_bound, d_max, d_avg, n_max)` finds
it. It starts from twice the degree in poles, then inserts a knot where the curve is farthest
from its point, and fits again, until the largest deviation is below `d_max` and the mean one
below `d_avg`. Both must hold; their defaults are 1e-3 and 1e-4.

On the profile, 17 poles are within 2.9e-4 of every point: fewer poles and ten times closer than
the 40 poles on even knots, because the knots went where the profile turns.

```{image} ../images/ap_deviation.png
:alt: The largest distance to the points against the number of poles, in logarithmic scales: the curve of the fits on even knots stays about a hundred times above the curve of the fits within a tolerance
```

- `fix_bound` (true by default) makes the curve pass through the first and last points. Without
  it they are fitted like the others, and the curve ends 3e-5 away from the first point here.
- `n_max` (200) caps the number of passes.
- The deviations are measured between each point and the point of the curve at the same
  parameter, in the unit of the points. They are absolute: give tolerances that suit the size of
  the model.

```{warning}
The refinement stops, without an error, when the curve has nearly as many poles as there are
points (5 fewer), or after `n_max` passes, whether or not the tolerances are met. Check the result
when the tolerance is tight for the number of points: the function `deviation` of the script does
it.
```

Two more forms take the parameters of the points in place of the mode:
`approx(points, degree, n_poles, u, fix_bound)` and
`approx(points, u, degree, fix_bound, d_max, d_avg, n_max)`.

## Converting a curve to a B-spline

The curves built on another one, such as an offset ([Curves](02_curves.md)), have no poles. To
edit them, join them or write them to a file, they are approximated by a B-spline:

```{literalinclude} ../examples/approximation.py
:start-after: "# [curve]"
:end-before: "# [/curve]"
:dedent: 4
```

```{image} ../images/ap_curve.png
:alt: The base curve in grey and its offset as a red B-spline with its control polygon of 23 poles, denser where the curve turns
```

`approx(curve, deviation, tol, degree)` works in two steps:

1. the curve is sampled: 30 points to begin with, then more wherever the curve turns between two
   consecutive points by more than `deviation`. That argument is an angle (its sine), not a
   distance: it does not depend on the size of the curve;
2. the samples are fitted as above, to a mean deviation of `tol` and a largest one of 10 `tol`.

The B-spline keeps the parameters of the curve: its point at u is near the point of the curve at
the same u, and its bounds are the same. Here it has 23 poles and stays within 2.2e-4 of the
offset, measured at 401 parameters.

The tolerance holds at the samples. Between them the B-spline can be a little farther; a smaller
`deviation` gives more samples and closes the gap.

## A surface from scattered points

```{literalinclude} ../examples/approximation.py
:start-after: "# [surface]"
:end-before: "# [/surface]"
:dedent: 4
```

`gbs.approx(constraints, knots_u, knots_v, p, q)` fits a surface to constraints that need not lie
on a grid. Each is a tuple (u, v, value, du, dv): the value the surface or one of its derivatives
must approach at the parameters (u, v). The knots are given: here those of 8 poles evenly spaced
in each direction, from `build_simple_mult_flat_knots`.

```{image} ../images/ap_surface.png
:alt: A wavy surface patch and three hundred points scattered on it
```

Each point must come with its parameters. gbs does not compute them for scattered points: project
the points on a first surface (the chapter on closest points), or take them from where the points come
from, as here.

With 300 points and 8 × 8 poles the surface is within 2.7e-4 of the points, and within 4.5e-4 of
the sheet they were taken from on a regular grid. More poles are not always better: with 12 × 12
the surface is within 1.8e-5 of the points but 1.1e-2 away from the sheet between them, near the
sides where the points are sparse. Nothing smooths the fit; the number of poles must stay well
below what the points can determine.

## In C++ only

| Function | What it does |
|---|---|
| `gbs::approx(pts, p, n_poles, u, k_flat)` | the fit on knots chosen by the caller, free ends (`approx_bound_fixed` in Python keeps the ends) |
| `gbs::refine_approx(pts, u, curve, ...)` | the refinement alone, from a first curve |
| `gbs::approx(std::vector<points_vector>, p, n_poles, mode)` | many independent fits at once, in parallel from 8 |
| `gbs::approx(Q, ku, kv, u, v, p, q)` | the fit of a surface to a full grid of points, by a separable system |

## Limits

- No weights: every point counts the same. There is no way to trust some points more.
- No smoothing term: the fit minimizes the distances only.
- The parameters of the points are fixed before the fit and never corrected, so that the result
  depends on the mode chosen; the distances reported are at equal parameters, an upper bound of
  the distances to the curve.
- The refinement can stop short of the tolerance without saying so (above).
- `approx(curve, u1, u2, deviation, tol, degree)` ignores `u1` and `u2` and approximates the whole
  curve; trim the curve first with `CurveTrimmed`. Fixed after this version: the curve is
  approximated between `u1` and `u2`.
- Only polynomial B-splines are produced, never rational ones.
