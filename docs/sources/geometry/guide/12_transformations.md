# Transformations

Moving, turning and scaling curves and surfaces.

```{image} ../images/tr_copies.png
:alt: Twelve copies of a petal-shaped curve turned about a centre, every other one scaled down, making a rosette
```

Every line of code below comes from the script
[`transformations.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/transformations.py),
which the tests run.

A B-spline follows its poles: the image of a curve by a translation, a rotation, a scaling, or
any affine map, is the curve of the images of its poles, with the same knots. Every function of
this chapter does that and nothing else; no approximation is involved.

## In place

```{literalinclude} ../examples/transformations.py
:start-after: "# [in_place]"
:end-before: "# [/in_place]"
:dedent: 4
```

| Function | Effect |
|---|---|
| `translate(curve, vector)` | moves the curve by a vector |
| `rotate(curve, angle, axis)` | turns a curve or a surface of space about the axis of that direction **through the origin**; the angle is in radians, the length of the axis does not count |
| `rotate(curve, angle)` | turns a curve of the plane about the origin |
| `scale(curve, factor, centre)` | scales a curve or a surface about a centre, the origin by default |

They change the object they are given and return nothing; copy it first to keep the original.

To turn about an axis that does not pass through the origin, translate, rotate, and translate
back; or map the poles, as below.

## Points

```{literalinclude} ../examples/transformations.py
:start-after: "# [points]"
:end-before: "# [/points]"
:dedent: 4
```

For points, use the functions that return the result: `translated`, `rotated`, `scaled`.

:::{note} Fixed after this version
In this version, `gbs.rotate(point, ...)` and `gbs.scale(point, ...)`, the in-place forms on a
point, do nothing in Python: the list is copied on its way to C++, and the copy is what changes.
They raise no error and return nothing. With the correction, they return the point moved, like
`rotated` and `scaled`; the list given still does not change.
:::

## By the poles

What the functions above do not cover is one line of Python: map the poles and build the curve
again.

```{literalinclude} ../examples/transformations.py
:start-after: "# [poles]"
:end-before: "# [/poles]"
:dedent: 4
```

- For a polynomial B-spline, map `poles()`.
- For a rational one, map `polesProjected()`, the poles without their weights, and give the
  weights again. Mapping the homogeneous poles of `poles()` would be wrong.
- This is exact for an affine map: a rotation, a translation, a scaling, a shear, a mirror, and
  their compositions. A mirror turns the normal of a surface to the other side.
- A map that is not affine, a projection in perspective or a bending, does not carry a B-spline
  to the B-spline of the mapped poles: approximate the mapped curve instead
  ([Approximation](06_approximation.md)).

The blade of [Building surfaces](07_building_surfaces.md) places its sections this way.

## From the plane to space

```{literalinclude} ../examples/transformations.py
:start-after: "# [lift]"
:end-before: "# [/lift]"
:dedent: 4
```

`to_bscurve_3d(curve, z)` and `to_bssurface_3d(surface, z)` give a curve or a surface of the
plane a third coordinate. `add_dimension(surface, value)` does it for surfaces of any dimension,
rational or not.

## In C++

The header `gbs/transform.h` has the same functions in place, `translate`, `rotate` and `scale`,
on rational curves and surfaces too, with a scaling along one coordinate only. Under them is the
general form of this chapter: `transform(geometry, f)` applies any function of a point to the
poles of a B-spline, projecting and weighting again the poles of a rational one, and
`transformed(geometry, f)` returns a copy. `gbs/transformpoints.h` has the functions on points,
and the matrices of a change of frame (`build_trf_matrix`).

## Limits

- In Python the functions take polynomial B-splines only: `BSCurve2d`, `BSCurve3d`,
  `BSSurface3d` (and `BSSurface2d` for `scale`). Rational curves and surfaces, and the copying
  forms `translated(curve, ...)`, are not bound. There is no `translate` for surfaces.
- The primitives cannot be moved in Python ([Conics and primitives](04_conics_and_primitives.md)).
- The curves built on another curve (offsets, curves on a surface) have no transformation of
  their own: transform their base.
- In C++, the overloads that take a 4 × 4 matrix for a whole curve or surface do not compile when
  used; the functions on points with a matrix do. The matrix between two frames
  (`build_trf_matrix(from, to)`) is tested for frames aligned with the axes only.
