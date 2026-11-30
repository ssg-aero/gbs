# Surfaces

A B-spline surface is to two parameters what a B-spline curve is to one: a net of poles, knots and
a degree in each direction. This chapter reads, evaluates and edits such a surface, then shows the
surfaces of revolution and the offset surfaces. Building a surface through points or curves is
the subject of the chapters on interpolation, approximation and lofting.

```{image} ../images/su_surface.png
:alt: A wavy surface patch with its isoparametric lines and, above it, its net of four by three poles
```

Every line of code below comes from the script
[`surfaces.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/surfaces.py),
which the tests run.

## Reading a surface

```{literalinclude} ../examples/surfaces.py
:start-after: "# 4 poles along u"
:end-before: "def reading"
```

The poles are one list, the rows of constant v one after the other
([Parametrization](../concepts/parametrization.md)). Every method of a curve on its knots and its
degree exists twice, with the suffix `U` or `V`:

```{literalinclude} ../examples/surfaces.py
:start-after: "# [reading]"
:end-before: "# [/reading]"
:dedent: 4
```

The four corners of this surface are its four corner poles, because the knots are clamped in both
directions.

## Evaluating

```{literalinclude} ../examples/surfaces.py
:start-after: "# [evaluating]"
:end-before: "# [/evaluating]"
:dedent: 4
```

- `value(u, v, du, dv)` is the partial derivative of order du along u and dv along v.
- `gbs.normal_direction(surface, u, v)` is the unit normal, along $S_u \times S_v$. Where the two
  derivatives are parallel or one vanishes (the pole of a sphere, the apex of a cone), it gives
  the limit of the normal from inside the domain, and raises a `ValueError` where there is none.
- Given two lists of the same length, `value` returns the points at the pairs $(u_k, v_k)$, as a
  NumPy array: it does not build a grid. For a grid, give it the two flattened arrays of
  `numpy.meshgrid`.
- `d_dmu`, `d_dmv`, `d_dmu2`, `d_dmv2` are the derivatives with respect to the arc length along
  the curves of constant v and of constant u.

Outside the bounds, `value` raises a `ValueError`.

### Isoparametric curves

```{literalinclude} ../examples/surfaces.py
:start-after: "# [iso]"
:end-before: "# [/iso]"
:dedent: 4
```

`isoU(u)` and `isoV(v)` return the curves of constant u and of constant v as B-spline curves,
exact: `isoU(0.3)` has the degree and the knots of the surface along v.

```{image} ../images/su_iso_normals.png
:alt: The surface with a red curve of constant u and a blue curve of constant v crossing at a yellow point, and short black segments along its normals
```

## Editing

```{literalinclude} ../examples/surfaces.py
:start-after: "# [editing]"
:end-before: "# [/editing]"
:dedent: 4
```

| Method | Effect |
|---|---|
| `insertKnotU(u, m)`, `insertKnotV(v, m)` | a knot inserted m times in one direction: a pole more in every row, or a row more; the surface does not change |
| `increaseDegreeU()`, `increaseDegreeV()` | the degree raised by one in one direction; the surface does not change |
| `reduceDegreeU(tol)`, `reduceDegreeV(tol)` | the degree lowered by one if the surface stays within `tol`; returns (done, bound); polynomial surfaces only |
| `trimU(u1, u2)`, `trimV(v1, v2)` | the part between two parameters, with its own poles |
| `reverseU()`, `reverseV()` | the surface run the other way along one direction |
| `invertUV()` | u and v exchanged |
| `changeUBounds(u1, u2)`, `changeVBounds(v1, v2)` | the parameters mapped to other intervals |

All edit the surface in place; `gbs.BSSurface3d(surface)` makes a copy first.

`reverseU`, `reverseV` and `invertUV` each turn the normal to the other side. The side of the
normal matters as soon as the surface bounds a solid or is offset.

## Rational surfaces

`BSSurfaceRational3d` gives each pole a weight, as the rational curves do
([Rational curves and surfaces](../concepts/rational.md)). The weights come before the knots:

```{literalinclude} ../examples/surfaces.py
:start-after: "# [rational]"
:end-before: "# [/rational]"
:dedent: 4
```

```{image} ../images/su_rational.png
:alt: The same net of poles with a pink surface that bulges towards one pole marked in yellow, over the fainter polynomial surface
```

The pole of weight 3 pulls the surface towards it. `poles()` returns the homogeneous poles, of 4
numbers; `polesProjected()` and `weights()` the poles and the weights.

Cylinders, cones, spheres and tori are rational surfaces: the chapter on conics and primitives
builds them.

## Surfaces of revolution

`SurfaceOfRevolution` turns a curve of the plane, the meridian, around an axis. The first
coordinate of the meridian is the distance along the axis, the second the radius.

```{literalinclude} ../examples/surfaces.py
:start-after: "# [revolution]"
:end-before: "# [/revolution]"
:dedent: 4
```

```{image} ../images/su_revolution.png
:alt: A vase-shaped surface of revolution opened on a quarter, its axis as a black line and its meridian as a red curve
```

- u is the parameter of the meridian, v the angle in radians.
- The frame is three points: the origin, the direction of the axis, and the direction of the
  radius at the angle 0. By default the axis is z and the angle 0 is along x.
- The surface is exact for any meridian: it is not a B-spline, and has no poles. Its points and
  derivatives are computed from those of the meridian.

`SurfaceOfRevolution` does not check the angle against its bounds: an angle outside them is
taken modulo a turn. A parameter u outside the bounds of the meridian raises a `ValueError`.

For the same shape as a NURBS surface, with poles, see `build_revolution` in the chapter on conics
and primitives. Its parameters are in the other order: u is the angle.

## Offset surfaces

An offset surface is at a given distance of another, along its normal: its point at (u, v) is
$S(u, v) + d\, n(u, v)$.

```{literalinclude} ../examples/surfaces.py
:start-after: "# [offset]"
:end-before: "# [/offset]"
:dedent: 4
```

`OffsetSurface(surface, d)` is exact: its points and its derivatives of any order are computed
from those of the base surface, which it shares. It is not a B-spline. A positive distance is on
the side of the normal.

An offset is regular as long as its distance stays below the radii of curvature of the surface
on the side it goes to. Beyond, it folds back on itself:

```{image} ../images/su_offset.png
:alt: A section of the surface in grey with its two offsets at 0.2 on each side, and far below the offset at -2, which turns back on itself at one end
```

- `offset_margin(surface, d)` measures it: the least value of $1 - d\,k$ over the two principal
  curvatures k and over the surface, and the parameters where it is reached. Positive, the offset
  is regular; negative, it folds. Here 0.877 for d = 0.2 and -0.503 for d = -2.
- `offset_surface(surface, d)` returns the offset as a surface, or `None` when it folds. The
  result is a pair: the surface, and a shift of the parameter v that is zero except for some
  primitives. For a plane, a cylinder, a cone, a sphere or a torus, the surface is another
  primitive of the same kind, not an `OffsetSurface`.

`OffsetSurface` itself does not refuse a distance that folds: it computes the folded surface as it
is. gbs does not trim a folded offset to its outer part.

The margin is searched by sampling the surface, then refined: a fold narrower than the sampling
(33 values in each direction, and 4 more per interval of knots of a B-spline) can be missed.

## Functions of two parameters

`BSSfunction` is to surfaces what `BSCfunction` is to curves: a B-spline of two parameters whose
values are numbers.

```{literalinclude} ../examples/surfaces.py
:start-after: "# [function]"
:end-before: "# [/function]"
:dedent: 4
```

It is called, and has no method `value`.

## In C++ only

| Function | What it does |
|---|---|
| `surface.derivatives(u, v, nu, nv, out)` | all the partial derivatives up to the orders nu and nv in one pass |
| `surface.polesU(j)`, `surface.polesV(i)` | a row or a column of poles |
| `gbs::offset_approx(f, surface, nu, nv)` | a B-spline approximation of an offset whose distance varies over the surface |
| `gbs::primitive_offset(surface, d, tol, box)` | the exact offset of a primitive, or nothing if it folds |
