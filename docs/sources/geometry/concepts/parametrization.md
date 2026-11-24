# Parametrization

A curve is a function of one parameter u, a surface of two parameters (u, v). The same shape can
be run through in many ways; this page gives the conventions of gbs.

## Bounds

`bounds()` gives the interval of the parameter: `[u1, u2]` for a curve, `[u1, u2, v1, v2]` for a
surface. A B-spline is defined between its first and its last knot, and nothing forces them to be
0 and 1: a curve interpolated through points runs from 0 to 1, an arc of circle from its first
angle to its last, in radians.

`changeBounds` changes the interval of a B-spline without changing its shape: the knots are mapped
linearly, the poles are kept.

```{literalinclude} ../examples/concepts.py
:start-after: "# [bounds]"
:end-before: "# [/bounds]"
:dedent: 4
```

The point at u = 2.5 of the new curve is the point at u = 0.25 of the old one, and the derivative
is ten times smaller: a derivative is taken with respect to the parameter, and changes with it.

Lines and curves extended to infinity have infinite bounds; the functions that sample a curve
between its bounds refuse them.

## The parameters of the points of an interpolation

A curve through points needs a parameter for each point. `curve_parametrization` computes them in
three ways, the `KnotsCalcMode` that the interpolation and approximation functions take:

| Mode | Parameter of a point |
|---|---|
| `EQUALLY_SPACED` | its rank: the points are evenly spaced in the parameter |
| `CHORD_LENGTH` | the length of the polygon of the points up to it |
| `CENTRIPETAL` | the same sum, of the square roots of the lengths of the sides |

```{literalinclude} ../examples/concepts.py
:start-after: "# [modes]"
:end-before: "# [/modes]"
:dedent: 4
```

The six points below are unevenly spaced: three close together, then a long side.

| Mode | Parameters, brought to [0, 1] |
|---|---|
| `EQUALLY_SPACED` | 0, 0.2, 0.4, 0.6, 0.8, 1 |
| `CHORD_LENGTH` | 0, 0.1166, 0.1552, 0.4973, 0.6442, 1 |
| `CENTRIPETAL` | 0, 0.1624, 0.2558, 0.5340, 0.7163, 1 |

```{image} ../images/co_parametrization.png
:alt: Three curves through the same six points; the equally spaced one makes a loop between the close points and bulges least along the long sides
```

The three curves pass through the six points, each at its parameters. With equal spacing, the
curve must run a short side and a long side in the same span of parameter: it makes a loop
between the close points. The speed $|C'(u)|$ shows it, falling almost to zero there:

```{image} ../images/co_speed.png
:alt: The speed of the three curves against the parameter, with a dot at each interpolated point; the equally spaced curve slows down almost to zero near u = 0.3
```

`CHORD_LENGTH` is the default of the interpolation functions. Without its last argument,
`curve_parametrization` returns the sums themselves, not brought to [0, 1]: with `CHORD_LENGTH`,
the lengths along the polygon.

## Arc length

No B-spline but a straight line has a speed of exactly 1, but a curve can be read by its arc
length. `gbs.abs_curv(curve)` builds the function that gives the parameter of the point at a given
length from the start (its name stands for curvilinear abscissa):

```{literalinclude} ../examples/concepts.py
:start-after: "# [abscissa]"
:end-before: "# [/abscissa]"
:dedent: 4
```

The function is a `BSCfunction`, a B-spline with numbers for values, defined from 0 to the length
of the curve. It is an interpolation through 30 points by default, not an exact inverse: on this
curve of length 7.83, the point asked at 2 units is at 1.9998, and the length is right to 1e-4.
More points (`n`) make it more precise.

The methods `d_dm` and `d_dm2` of the curves give the first and second derivatives with respect to
the arc length (the unit tangent and the curvature vector), exactly.

## Surfaces

A surface has u for its first parameter and v for its second. Its poles are one list, the rows of
constant v one after the other: with $n_u$ poles along u, the pole of rank i along u and j along v
is at the index $i + n_u\, j$.

```{literalinclude} ../examples/concepts.py
:start-after: "# [surface]"
:end-before: "# [/surface]"
:dedent: 4
```

```{image} ../images/co_surface_poles.png
:alt: A surface patch and its net of six poles numbered 0 to 5: 0, 1, 2 along the first side, 3, 4, 5 along the opposite one
```

`isoV(v)` is the curve of constant v, a function of u; `isoU(u)` the curve of constant u.

:::{note} Fixed after this version
In this version, read a pole of a surface in the list `poles()`: the method `pole(i, j)` takes
its two indices in the other order, the rank along v first, against what its documentation says.
With the correction, `pole(i, j)` is the pole i along u, j along v, `poles()[i + n_u * j]`, and
raises an `IndexError` for an index out of its own range.
:::

## Angles

Two families of objects describe circles, cylinders, spheres and the like, and their parameters
differ:

- the analytic primitives (`EllipseCurve`, `CylindricalSurface`, `SphericalSurface`...) are run by
  the angle itself, in radians;
- their exact NURBS (`build_circle`, `build_cylinder`...) have knots at angles, in radians, but
  their parameter is the angle at the knots only.

Two functions build surfaces of revolution with the two parameters in opposite orders: for
`build_revolution`, u is the angle; for the class `SurfaceOfRevolution`, v is.
