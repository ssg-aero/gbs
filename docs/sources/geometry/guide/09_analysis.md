# Analysis

Measuring a curve or a surface: lengths, points spread along a curve, tangents, normals,
curvature.

```{image} ../images/an_spread.png
:alt: The same curve three times with points on it: evenly spaced in the parameter, evenly spaced in arc length, and by deviation with more points where the curve turns
```

Every line of code below comes from the script
[`analysis.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/analysis.py),
which the tests run. The functions take any curve or surface, not only B-splines.

## Lengths

```{literalinclude} ../examples/analysis.py
:start-after: "# [length]"
:end-before: "# [/length]"
:dedent: 4
```

`gbs.length(curve, d, adaptive)` integrates the speed of the curve, in one of two ways:

| Call | Integration | On the curve above | On the half circle |
|---|---|---|---|
| `length(curve, 0, True)` | adaptive, to a relative 1.5e-8 | 9.280961 | 2π |
| `length(curve)` | 100 Gauss points over the whole curve, in one go | off by 7e-6 | off by 1.3e-4 |
| `length_fast(curve)` | 15 Gauss points | off by 2.4e-3 | off by 1.1e-2 |

The fixed rules do not look at the knots: on a curve of several pieces they integrate across the
junctions, and lose precision there. They are fast, and right for smooth curves of a few spans.
**Pass `True` for a length to rely on**; it is the default in C++, not in Python.

With two parameters before `d`, `length(curve, u1, u2, 0, True)` is the length between them.

The second argument `d` is 0 for a length. With 1 the function returns the speed at the upper
parameter, the derivative of the length; it serves the solvers below and has little use elsewhere.

A line or a curve extended to infinity has no length, and `gbs.length` does not refuse it: it
returns a meaningless number with the fixed rule and infinity with the adaptive one. Trim such a
curve first (`CurveTrimmed`). The functions below, which sample the curve, raise on infinite
bounds.

:::{note} Fixed after this version
`gbs.length` of a curve with infinite bounds raises a `ValueError`, with both rules.
:::

## Spreading points along a curve

Points evenly spaced in the parameter are not evenly spaced on the curve: on the curve above,
the steps between 11 such points vary by more than a factor of 2.

```{literalinclude} ../examples/analysis.py
:start-after: "# [spread]"
:end-before: "# [/spread]"
:dedent: 4
```

| Function | Parameters returned |
|---|---|
| `uniform_distrib_params(curve, u1, u2, n)` | n parameters evenly spaced in arc length |
| `arc_length_distrib_params(curve, s)` | the parameters at the fractions `s` of the length, sorted in [0, 1] |
| `arc_length_distrib_params(curve, n, law)` | n parameters whose fraction of the length follows `law(xi)`, xi going evenly from 0 to 1 |
| `deviation_based_params(curve, n, dev)` | at least n parameters, more wherever the direction of the curve turns by more than `dev` between two neighbours |

All return a NumPy array, to give to `curve.value` for the points. The first three also take two
parameters `u1, u2` after the curve to work on a part of it.

- The law lets points gather where they are needed: `xi * xi` packs them at the start, as for
  the cells of a mesh next to a wall.
- These functions go through an approximation of the arc length (`abs_curv`, below), built on 30
  samples by default: the fractions are met to about 1e-4 here. Their last argument `n_law`
  raises the number of samples.
- `deviation_based_params` starts from n even parameters, adds the parameters where the curve may
  not be smooth (the knots of a B-spline), and halves each step until the chord to its middle and
  the chord to its end make an angle whose sine is below `dev`. It stops at 5000 points by default.
  `dev` is an angle, not a distance: it does not depend on the size of the curve.

Two functions return the points directly:

```{literalinclude} ../examples/analysis.py
:start-after: "# [discretize]"
:end-before: "# [/discretize]"
:dedent: 4
```

### The arc length as a function

`gbs.abs_curv(curve)` returns the function that gives the parameter at a length from the start,
and `abs_curv_adaptive` the same with samples refined where needed;
[Parametrization](../concepts/parametrization.md) shows it. Both are approximations.

## Tangent, normal, curvature

```{literalinclude} ../examples/analysis.py
:start-after: "# [directions]"
:end-before: "# [/directions]"
:dedent: 4
```

```{image} ../images/an_directions.png
:alt: The curve with, at one of its points, its tangent as a red arrow, and its circle of curvature in blue with its centre
```

- `tangential_direction(curve, u)` is the unit tangent.
- `normal_direction(curve, u)` is the unit normal: on the left of the tangent in the plane, the
  principal normal in space (towards the centre of curvature).
- The curvature has no function of its own in Python. The method `d_dm2(u)` of the curve gives the
  curvature vector, the second derivative with respect to the arc length: its length is the
  curvature, and it points to the centre of curvature, at the distance 1 / curvature.

At a point where the speed vanishes these directions do not exist.

### The derivative of a curve as a curve

```{literalinclude} ../examples/analysis.py
:start-after: "# [hodograph]"
:end-before: "# [/hodograph]"
:dedent: 4
```

`derivative_curve(curve, k)` returns the k-th derivative of a polynomial B-spline as a B-spline of
degree lower by k (*The NURBS Book*, algorithm A3.3). It is exact, and is the curve to intersect
or to search when looking for where a derivative vanishes. It does not exist for rational curves.

## Surfaces

```{literalinclude} ../examples/analysis.py
:start-after: "# [grid]"
:end-before: "# [/grid]"
:dedent: 4
```

`discretize_surface_unif` returns a grid of points evenly spaced in the two parameters, row by
row of constant v; `discretize_surface_with_normals` the unit normals too.
`gbs.normal_direction(surface, u, v)` gives one normal ([Surfaces](03_surfaces.md)).

There is no function for the area of a surface, nor for its curvatures; the principal curvatures
are computed inside `offset_margin` only ([Surfaces](03_surfaces.md)).

## The largest circle between two curves

```{literalinclude} ../examples/analysis.py
:start-after: "# [ball]"
:end-before: "# [/ball]"
:dedent: 4
```

```{image} ../images/an_rolling_ball.png
:alt: Two curves facing each other and circles between them, each tangent to both; a dashed line through the centres of the circles
```

`compute_rolling_ball(c1, c2, u1)` finds the largest circle that is tangent to the first curve at
its parameter `u1`, on the side of the second curve, and crosses neither curve. It returns the
parameter where the circle touches the second curve, the centre of the circle, and whether the
two curves are parallel at the two contact points. The centres drawn for all the parameters of
the first curve make the mean line of the channel between the two curves: the camber line of a
blade passage, the axis of a duct.

It is for curves of the plane.

## In C++ only

| Function | What it does |
|---|---|
| `gbs::curvature(curve, u)`, `signed_curvature` | the curvature, and in the plane its sign (positive turning left) |
| `gbs::max_curvature_pos(curve)` | where the curvature is largest |
| `gbs::curvature_comb(curves, length)` | the teeth and the envelope of a curvature comb, for a chain of curves of the plane |
| `gbs::area_properties(curves)` | the signed area and the centroid of a closed chain of curves of the plane, by Green's theorem |
| `gbs::curve_length_function(curve)` | the length as a function of the parameter |
| `gbs::dev_from_points(points, curve)` | the largest and the mean distance of points to a curve |
| `gbs::closest_curve(point, curves)` | the curve of a set nearest to a point |

## Limits

- The default of `gbs.length` in Python is the fixed rule, less precise than its name suggests.
- The functions on the arc length rest on an interpolated function, precise to about 1e-4 of the
  length with its defaults.
- No area, no curvature and no geodesic on surfaces.
- `gbs.max_coordinate` and `gbs.min_coordinate` do not do what their names say in the current
  version and are not documented here; `gbs.solve_coordinate(curve, i, x)` does return the
  parameter where the coordinate i of the curve is x.

:::{note} Fixed after this version
`gbs.max_coordinate(curve, i)` and `gbs.min_coordinate(curve, i)` return the parameter and the
value of the largest and of the smallest coordinate i over the whole curve; their third argument,
required in this version, is unused and optional. On the curve
of [Curves](02_curves.md), the largest ordinate is 2.102 at u = 0.273, where this version returns
(1.0, 0.25).
:::
