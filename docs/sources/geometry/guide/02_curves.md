# Curves

This chapter is about the curves themselves: what a B-spline curve holds, how it is evaluated and
edited, and the other kinds of curves gbs has. Building a curve through points or near them is the
subject of the chapters on interpolation and approximation.

```{image} ../images/cu_curve.png
:alt: A cubic curve of the plane in red, its control polygon of six poles, and its points at the knots 0, 1/3, 2/3 and 1
```

Every line of code below comes from the script
[`curves.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/curves.py),
which the tests run. The examples are in the plane, with `BSCurve2d`; `BSCurve3d` and `BSCurve1d`
have the same methods.

## Reading a curve

```{literalinclude} ../examples/curves.py
:pyobject: base_curve
```

```{literalinclude} ../examples/curves.py
:start-after: "# [reading]"
:end-before: "# [/reading]"
:dedent: 4
```

The methods return copies: changing the list returned by `poles()` does not change the curve.
[Basis functions and knots](../concepts/basis_and_knots.md) explains the knots and their two
forms.

## Evaluating

```{literalinclude} ../examples/curves.py
:start-after: "# [evaluating]"
:end-before: "# [/evaluating]"
:dedent: 4
```

- `value(u, d)` is the derivative of order d with respect to the parameter. Given a list or an
  array of parameters, it returns a NumPy array with one row per parameter; for many points this
  is much faster than a loop in Python.
- `begin(d)` and `end(d)` are the values at the bounds.
- `d_dm(u)` and `d_dm2(u)` are the derivatives with respect to the arc length: the unit tangent,
  and a vector normal to the curve whose length is the curvature.

Outside the bounds, `value` raises a `ValueError`
([Tolerances](../concepts/tolerances.md) gives the margin).

## Refining: more poles, the same curve

Inserting a knot and raising the degree give the curve more poles without changing a single one of
its points.

```{literalinclude} ../examples/curves.py
:start-after: "# [refining]"
:end-before: "# [/refining]"
:dedent: 4
```

```{image} ../images/cu_refine.png
:alt: Twice the same curve with its control polygon in grey and a refined polygon in blue: on the left after knots are inserted, on the right after the degree is raised; the refined polygons are closer to the curve
```

- `insertKnot(u, m)` inserts the knot u, m times. Each insertion adds a pole, and moves the poles
  around the knot closer to the curve. A knot is never brought beyond the multiplicity of the
  degree.
- `increaseDegree(step)` raises the degree. Every inner knot gains a multiplicity too, so that the
  curve stays as smooth as it was and no smoother: the cubic curve of 6 poles becomes a quartic of
  9.

Both edit the curve in place. `gbs.BSCurve2d(curve)` makes a copy first.

## Simplifying: fewer poles, within a tolerance

The reverse operations are not always possible: a knot can be removed, or the degree lowered,
only if the curve does not need it. Both take a tolerance, the largest move of the curve allowed.

```{literalinclude} ../examples/curves.py
:start-after: "# [simplifying]"
:end-before: "# [/simplifying]"
:dedent: 4
```

- `removeKnot(u, tol, m)` removes the knot u, up to m times, as long as the curve stays within
  `tol`. The knot just inserted is removed; the knot 1/3 is kept, since the curve has a jump of
  its third derivative there.
- `reduceDegree(tol)` lowers the degree by one if the curve stays within `tol`, and returns a pair:
  whether it did, and a bound on the deviation. The curve raised to degree 4 comes back to
  degree 3 with a bound of the order of 1e-16. The cubic curve itself cannot be made quadratic
  within 1e-3: the pair is `(False, 0.345)`, and the curve is left unchanged. The bound is an
  upper bound of the largest distance between the two curves, not the distance itself.

`reduceDegree` exists for polynomial curves only, not for the rational ones.

## Trimming, reversing, moving

```{literalinclude} ../examples/curves.py
:start-after: "# [cutting]"
:end-before: "# [/cutting]"
:dedent: 4
```

- `trim(u1, u2)` keeps the part of the curve between two parameters. The piece keeps its
  parameters: it is defined on [0.2, 0.7], and gives the same points as the whole curve there.
  `trim(u1, u2, False)` only narrows the bounds, and keeps the poles and knots of the whole curve.
- `reversed()` returns the curve run the other way, on the same bounds; `reverse()` does it in
  place.
- `changeBounds(u1, u2)` maps the parameter to another interval
  ([Parametrization](../concepts/parametrization.md)).
- `copyPoles(poles)` replaces the poles by as many others, and raises a `ValueError` for another
  number. `pole(i)` reads one pole: the list returned is a copy, and changing it leaves the curve
  as it was. After this version, `set_pole(i, pole)` replaces one pole, and
  `set_pole(i, j, pole)` one pole of a surface.

```{image} ../images/cu_trim_extend.png
:alt: The curve in grey; the part between u = 0.2 and u = 0.7 in red with its own control polygon; dashed straight continuations beyond both ends
```

The curves can be pickled, and `repr(curve)` gives their description as JSON text
(the chapter on files).

## Functions

`BSCfunction` is a B-spline whose values are numbers: a law along a parameter. It is not a curve
(it has no points), but it has `value`, `bounds` and `changeBounds`, and can be called.

```{literalinclude} ../examples/curves.py
:start-after: "# [function]"
:end-before: "# [/function]"
:dedent: 4
```

gbs uses such functions for the distance of an offset, the change of parameter of a curve, and
the arc length ([Parametrization](../concepts/parametrization.md)).

## Curves built on another curve

These classes do not have poles: they hold another curve and compute their points from it. They
share that curve, they do not copy it. They are curves like the others for everything that only
evaluates: lengths, closest points, intersections, plots.

```{literalinclude} ../examples/curves.py
:start-after: "# [derived]"
:end-before: "# [/derived]"
:dedent: 4
```

| Class | Its points | Its bounds |
|---|---|---|
| `CurveTrimmed2d(curve, u1, u2)` | those of the curve | [u1, u2] |
| `CurveReversed2d(curve)` | those of the curve, run the other way | those of the curve |
| `CurveExtended2d(curve, clamped=False)` | those of the curve, continued in a straight line along its end tangents (or held at its end points if `clamped`) | unbounded |
| `CurveReparametrized2d(curve, f)` | `curve.value(f(m))` | those of the function f |

Their derivatives follow: those of a reversed curve change sign at each order. The reparametrized
curve gives its first and second derivatives only, and raises a `RuntimeError` above.

### Offsets

An offset curve is at a given distance of another, measured along its normal: on the left of the
curve in the plane.

```{literalinclude} ../examples/curves.py
:start-after: "# [offset]"
:end-before: "# [/offset]"
:dedent: 4
```

```{image} ../images/cu_offset.png
:alt: The base curve in dark grey; a parallel curve in blue at a constant distance; a red curve at a distance that grows then shrinks along the curve, with thin segments joining it to the base curve
```

The distance is a function of the parameter, given either as a `BSCfunction`
(`CurveOffset2d_bs`) or as a Python function of the parameter and of an order of derivative
(`CurveOffset2d_func`). A negative distance puts the offset on the right.

The offset is exact, not an approximation by a B-spline: its points and its derivatives of any
order are computed from those of the base curve and of the distance. It is not a B-spline, and has
no poles; the chapter on approximation shows how to get one. Where the tangent of the base curve
vanishes the normal does not exist, and `value` raises a `ValueError`.

In space, `CurveOffset3d_bs(curve, law, direction)` offsets along the normal
$D \times C' / |D \times C'|$, for a fixed direction D: the curve stays at the same height along D.

An offset whose distance exceeds the radius of curvature of the base curve folds back on itself;
gbs computes it as it is and does not remove the fold.

### Curves on a surface

`CurveOnSurface3d(uv, surface)` carries a curve of the plane of the parameters (u, v) onto a
surface: its point at t is the point of the surface at (u, v) = `uv.value(t)`.

```{literalinclude} ../examples/curves.py
:start-after: "# [on_surface]"
:end-before: "# [/on_surface]"
:dedent: 4
```

```{image} ../images/cu_on_surface.png
:alt: A domed surface with its isoparametric lines, and a red S-shaped curve drawn on it
```

The curve lies on the surface exactly, whatever the surface. This is how the BREP kernel keeps
the edges of a face on its surface ([Pcurves](../../brep/concepts/pcurves.md)).

:::{note} Fixed after this version
In this version, use the points and the first derivative of a `CurveOnSurface`: its second
derivative is wrong. With the correction, the second derivative is right; the orders above raise a
`RuntimeError` in both.
:::

## Lines and circles

```{literalinclude} ../examples/curves.py
:start-after: "# [lines]"
:end-before: "# [/lines]"
:dedent: 4
```

`Line2d` and `Line3d` are unbounded: their parameter is the distance from the first point, and
their bounds are infinite, so that the functions that sample a curve between its bounds refuse
them; trim them first with `CurveTrimmed`. `Circle2d` and `Circle3d` run from 0 to 2π, the
parameter being the angle.

The chapter on conics and primitives has bounded segments, arcs and ellipses, as analytic curves
and as exact NURBS.

## In C++ only

| Function or class | What it does |
|---|---|
| `CurveComposite<T, dim>` | several curves end to end as one curve |
| `curve.derivatives(u, n, out)` | the derivatives of orders 0 to n in one pass |
| `curve.insertKnots(...)` | several knots brought to given multiplicities |
| `gbs::bezier_poles(knots, poles, degree)` | the poles of the Bézier pieces of a B-spline (*The NURBS Book*, A5.6) |
| `gbs::smooth_spans(curve)` | the parameters between which a curve is smooth: the knots of a B-spline, the joints of a composite |

The chapter on the C++ API shows them.
