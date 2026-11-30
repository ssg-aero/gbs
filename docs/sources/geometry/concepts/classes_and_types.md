# Classes and types

## In C++

Every class is a template on the floating-point type `T` and, for most, on the dimension `dim` of
the space. A point is a `std::array<T, dim>`.

```text
Geom<T, dim>
├─ Curve<T, dim>                          value(u, d), bounds()
│  ├─ BSCurveGeneral<T, dim, rational>    poles, flat knots, degree, bounds
│  │  ├─ BSCurve<T, dim>
│  │  └─ BSCurveRational<T, dim>
│  ├─ Line, Circle2d, Circle3d
│  ├─ CurveTrimmed, CurveComposite, CurveExtended, CurveReversed, CurveReparametrized
│  ├─ CurveOffset2D, CurveOffset3D
│  ├─ CurveOnSurface
│  └─ ElementaryCurve<T> (3D)             LineCurve, EllipseCurve
└─ Surface<T, dim>                        value(u, v, du, dv), bounds()
   ├─ BSSurfaceGeneral<T, dim, rational>
   │  ├─ BSSurface<T, dim>
   │  └─ BSSurfaceRational<T, dim>
   ├─ SurfaceOfRevolution<T> (3D)
   ├─ OffsetSurface<T> (3D)
   └─ ElementarySurface<T> (3D)           Plane, CylindricalSurface, ConicalSurface,
                                          SphericalSurface, ToroidalSurface
```

`Curve` and `Surface` are the abstract bases: a point, its derivatives, the bounds. The functions
that only evaluate (lengths, closest points, intersections, discretizations) take any curve or
surface. Those that work on poles and knots take B-splines.

The curves built on another curve (trimmed, reversed, offset, on a surface...) hold it by a
shared pointer: the base is shared, not copied.

`BSCfunction<T>` and `BSSfunction<T>` are functions with numbers for values, of one and of two
parameters: they wrap a B-spline of dimension 1 and are not curves.

Aliases name the common cases: `BSCurve3d_d` is `BSCurve<double, 3>`, `BSCurve3d_f` is
`BSCurve<float, 3>`, and so on for `BSCurveRational`, `BSSurface` and `BSSurfaceRational`, in
dimensions 2 and 3.

## In Python

The module `pygbs.gbs` holds the instances in double precision. The name of a class ends with
the dimension:

| C++ | Python |
|---|---|
| `Curve<double, dim>` | `Curve1d`, `Curve2d`, `Curve3d` |
| `BSCurve<double, dim>` | `BSCurve1d`, `BSCurve2d`, `BSCurve3d` |
| `BSCurveRational<double, dim>` | `BSCurveRational1d`, `BSCurveRational2d`, `BSCurveRational3d` |
| `Surface<double, dim>` | `Surface1d`, `Surface2d`, `Surface3d` |
| `BSSurface<double, dim>` | `BSSurface1d`, `BSSurface2d`, `BSSurface3d` |
| `BSSurfaceRational<double, dim>` | `BSSurfaceRational1d`, `BSSurfaceRational2d`, `BSSurfaceRational3d` |
| `BSCfunction<double>`, `BSSfunction<double>` | `BSCfunction`, `BSSfunction` |
| the 3D primitives | `LineCurve`, `EllipseCurve`, `Plane`, `CylindricalSurface`, `ConicalSurface`, `SphericalSurface`, `ToroidalSurface` |
| `SurfaceOfRevolution<double>`, `OffsetSurface<double>` | `SurfaceOfRevolution`, `OffsetSurface` |

There is no single-precision class in Python. A point is given as a list of numbers and comes
back as one; functions that return many points return a NumPy array.

Functions follow the same rule in two ways. Most are overloaded on the dimension and keep one
name, such as `interpolate_cn` or `length`: the dimension of the points or of the curve given
chooses the function. A few carry the dimension in their name, such as `build_circle2d`.

A function declared for a `Curve3d` takes any curve of space; a function declared for a
`BSCurve3d` takes that class only, and refuses a `BSCurveRational3d`.

The intersections are in the sub-module `gbs.intersect`, and the BREP kernel in `gbs.brep`.
