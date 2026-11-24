# Interpolation

Interpolating is building the curve or the surface that passes exactly through given points, and
that may have given tangents or curvatures there. This chapter shows the functions that do it;
[Approximation](06_approximation.md) is for the points that need only be approached.

```{image} ../images/in_degrees.png
:alt: Six points and four curves through them, of degrees 1, 2, 3 and 5; the curve of degree 1 is the polygon of the points
```

Every line of code below comes from the script
[`interpolation.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/interpolation.py),
which the tests run. The examples are in the plane; the same functions take points of space, and
return the curve of the same dimension.

## Through points

```{literalinclude} ../examples/interpolation.py
:start-after: "# [degrees]"
:end-before: "# [/degrees]"
:dedent: 4
```

`interpolate_cn(points, degree, mode)` returns the curve of the given degree through the points,
in their order. The curve has as many poles as there are points, and simple inner knots: it is as
smooth as its degree allows, C2 for a cubic (hence the name: C to the n). It runs from 0 to 1.

- The degree must be below the number of points.
- The degree 1 gives the polygon of the points. The degree 3 is the usual choice; a high degree
  through few points swings between them.
- `mode` gives each point its parameter, from the distances between the points:
  `CHORD_LENGTH` (the default), `CENTRIPETAL` or `EQUALLY_SPACED`.
  [Parametrization](../concepts/parametrization.md) compares them on uneven points.

Nothing is imposed at the ends: the tangent there results from the points. To set it, use the
constraints below.

### With given parameters

```{literalinclude} ../examples/interpolation.py
:start-after: "# [parameters]"
:end-before: "# [/parameters]"
:dedent: 4
```

With a list of parameters in place of the mode, the curve passes through the point k at the
parameter `u[k]`, and runs from the first parameter to the last. The parameters must increase
strictly.

## With tangents

```{literalinclude} ../examples/interpolation.py
:start-after: "# [tangents]"
:end-before: "# [/tangents]"
:dedent: 4
```

`interpolate_c1` takes at each point a pair: the point and the first derivative of the curve
there. The curve is cubic, with two poles per point and double knots at the points: it is C1, and
its second derivative jumps at each point.

```{image} ../images/in_tangents.png
:alt: The six points with a yellow arrow at each; a grey curve through the points only, a red curve that also follows the arrows, and a blue curve that follows them more tightly
```

Two things differ from `interpolate_cn`:

- **The parameter is the length along the polygon of the points**, not brought to [0, 1]: the
  curve runs from 0 to 8.79 here. `changeBounds` brings it to another interval.
- **The length of the derivative counts**, not only its direction. A derivative is taken with
  respect to the parameter: with the parameter above, a derivative of length 1 is the speed of a
  point that runs the polygon at a constant pace. A longer one makes the curve leave the point
  faster and bulge more.

### With second derivatives

```{literalinclude} ../examples/interpolation.py
:start-after: "# [curvatures]"
:end-before: "# [/curvatures]"
:dedent: 4
```

`interpolate_c2` takes triples: the point, the first and the second derivative. The curve is of
degree 5, with three poles per point, and C2. Here the second derivative is zero at every point:
the curve is straight where it passes them.

### Tangents estimated from the points

```{literalinclude} ../examples/interpolation.py
:start-after: "# [bessel]"
:end-before: "# [/bessel]"
:dedent: 4
```

`build_3pt_tg_vec` estimates a tangent at each point from the point and its two neighbours
(Bessel's method, *The NURBS Book*, p. 386), for the parameters given.

:::{note} Fixed after this version
In this version, `build_3pt_tg_vec` takes the tangents of the two ends from the chords, not
divided by the parameters: they are right for parameters one apart only. On the points above, with
their chord lengths as parameters, the first tangent is (1.24, 2.78). With the correction the two
ends follow Bessel's method like the inner points, and the first tangent is (0.34, 1.44). The
inner tangents are the same in both.
:::

:::{note} Fixed after this version
In this version, `interpolate_c1` given points alone, without derivatives, estimates the tangents
the same way at the inner points, but takes **zero** tangents at the two ends: the curve starts and
ends at zero speed, and its unit tangent is not defined there. Give the tangents as above to avoid
it. With the correction, the tangents of the two ends are estimated by Bessel's method too, and the
curve is the one above.
:::

## With any constraints

```{literalinclude} ../examples/interpolation.py
:start-after: "# [general]"
:end-before: "# [/general]"
:dedent: 4
```

`gbs.interpolate(start, end, constraints, degree)` is the general form: the two end points with
their parameters, and a list of constraints, each a parameter, a value and an order of derivative
(0 for a point to pass through, 1 for a first derivative, and so on). The curve has one pole per
constraint, the ends included, and clamped knots between the two end parameters.

```{image} ../images/in_constraints.png
:alt: A curve that leaves its first point horizontally, passes through a yellow point, and reaches its last point vertically
```

Here the curve runs from 0 to 1 over a distance of about 6, so that the derivatives of length 8
are a little above the mean speed. With a derivative of length 1 the tangents would still be
exact, but the curve would turn sharply next to its ends.

The constraints must determine the curve: gbs raises a `ValueError` when the system has no single
solution, as with two constraints of the same order at the same parameter.

## A function through values

```{literalinclude} ../examples/interpolation.py
:start-after: "# [function]"
:end-before: "# [/function]"
:dedent: 4
```

With numbers in place of points, and their parameters, `interpolate_cn` returns a `BSCfunction`:
a law of thickness along a profile, a radius along a path.

## A surface through a grid

```{literalinclude} ../examples/interpolation.py
:pyobject: grid_points
```

```{literalinclude} ../examples/interpolation.py
:start-after: "# [surface]"
:end-before: "# [/surface]"
:dedent: 4
```

`interpolate_cn(points, n_v, p, q, mode)` builds the surface of degrees p along u and q along v
through a grid of points given row by row, `n_v` being the number of rows. It has as many poles
as points and runs over [0, 1] × [0, 1]. The parameters are those of the mode, averaged over the
rows and over the columns: one list along u for all the rows, one along v for all the columns.

```{image} ../images/in_surface.png
:alt: A wavy surface patch through a grid of six by five blue points
```

The grid must be complete, and each row must have the same number of points. Rows of points that
are far from evenly spaced from one row to the next are poorly served by a single list of
parameters; [Building surfaces](07_building_surfaces.md) lofts curves that each keep their own.

## What is refused

```{literalinclude} ../examples/interpolation.py
:start-after: "# [refused]"
:end-before: "# [/refused]"
:dedent: 4
```

Each raises a `ValueError` that says what is wrong: a degree not below the number of points,
parameters that do not increase strictly, two consecutive points that coincide (their parameters
would be equal).

## In C++ only

| Function | What it does |
|---|---|
| `gbs::interpolate(std::vector<points_vector>, p, mode)` | many independent curves at once, in parallel from 8 curves ([Errors and execution](../concepts/errors_and_execution.md)) |
| `gbs::interpolate(Q, n_v, p, q, bounds, mults)` with `bss_constraint` | a surface under scattered constraints of values and derivatives |
| `gbs::build_3pt_tg_dir` | the unit directions of Bessel's tangents |

In Python, `gbs.build_poles` gives the poles of an interpolation for knots chosen by the caller.

## Limits

- No closed or periodic interpolation: a closed curve is interpolated as an open one whose first
  and last points coincide, and is not smooth there unless the tangents are imposed equal.
- No end conditions by name (natural, not-a-knot): the ends are free, or constrained through
  `gbs.interpolate`.
- `interpolate_c1` and `interpolate_c2` return a curve on the lengths along the polygon, not on
  [0, 1], and `interpolate_c1` on points alone has zero end tangents (above).
- The interpolation solves a banded system without pivoting, in a time proportional to the number
  of points. The page [Interpolation and approximation](../algorithms/interpolation_and_approximation.md) says why it is stable and what happens
  when the parameters and the knots do not agree.
