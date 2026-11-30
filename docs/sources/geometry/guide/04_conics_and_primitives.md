# Conics and primitives

Circles, cylinders, spheres and the like exist twice in gbs:

- as **exact NURBS**: rational B-splines with poles, weights and knots, that every function on
  B-splines takes, and that every CAD program reads;
- as **analytic primitives**: a radius, a frame, and formulas. Their parameter is the angle, they
  have an inverse (the parameters of a point), and gbs recognizes them where a closed form exists:
  intersections, offsets, and the faces of the BREP kernel.

Each primitive gives its exact NURBS. This chapter shows both.

```{image} ../images/cn_surfaces.png
:alt: A plane, a cylinder, a cone, a sphere and a torus, each with its isoparametric lines
```

Every line of code below comes from the script
[`conics.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/conics.py),
which the tests run.

## Frames

A circle or a cylinder is placed by a frame, a list of three points: the origin, the direction of
the axis (z of the frame), and the direction of x of the frame, from which the angles are counted.
The frame is made orthonormal: y is z × x. This is the placement of the STEP standard
(ISO 10303-42), and so are the parametrizations below.

```{literalinclude} ../examples/conics.py
:start-after: "# a frame:"
:end-before: "def arcs"
```

## Arcs as NURBS

```{literalinclude} ../examples/conics.py
:start-after: "# [arcs]"
:end-before: "# [/arcs]"
:dedent: 4
```

An arc is a rational curve of degree 2, made of one piece per quarter turn or part of one
(*The NURBS Book*, § 7.5). Its bounds are its two angles, in radians, and its knots the angles
where the pieces meet. The angles are not kept between 0 and 2π: an arc may go from -1 to 1, or
from 5.9 to 6.6. They must increase, and span a turn at most.

```{image} ../images/cn_arc.png
:alt: Three quarters of a circle with its square control polygon of seven poles, weights 1 at the poles on the circle and 0.7071 at the corners; rays from the centre to points evenly spaced in the parameter are not evenly spaced in angle
```

The points drawn are evenly spaced in the parameter. They are not evenly spaced in angle: the
parameter is the angle at the knots only (the yellow points). Between two knots, two functions
convert exactly:

```{literalinclude} ../examples/conics.py
:start-after: "# [angle]"
:end-before: "# [/angle]"
:dedent: 4
```

They take the two angles the arc was built with.

### Full circles, ellipses, segments

```{literalinclude} ../examples/conics.py
:start-after: "# [full]"
:end-before: "# [/full]"
:dedent: 4
```

```{warning}
`build_circle2d`, `build_circle3d` and `build_ellipse3d` build a full turn on the interval
[0, 1], not on [0, 2π] as the arcs do. `build_circle_arc(r, 0.0, 2 * math.pi, ...)` gives the same
circle with its parameter in radians.
```

## Surfaces as NURBS

```{literalinclude} ../examples/conics.py
:start-after: "# [nurbs_surfaces]"
:end-before: "# [/nurbs_surfaces]"
:dedent: 4
```

| Function | u | v |
|---|---|---|
| `build_cylinder(R, frame, v1, v2, theta1=0, theta2=2π)` | the angle around the axis | the distance along the axis |
| `build_cone(R, semi_angle, frame, v1, v2, theta1=0, theta2=2π)` | the angle | the distance along the axis; the radius is R at v = 0 and grows by tan(semi_angle) per unit |
| `build_sphere(R, frame, theta1=0, theta2=2π, v1=-π/2, v2=π/2)` | the longitude | the latitude |
| `build_torus(R, r, frame, theta1=0, theta2=2π, v1=0, v2=2π)` | the angle around the axis | the angle around the small circle |

All return a `BSSurfaceRational3d`, of degree 2 where it turns. As for the arcs, the angles are
the parameters at the knots only.

These surfaces have sides that close on themselves or shrink to a point: the cylinder meets itself
along its side u = 0 and u = 2π, the sphere has a whole side at each pole, the cone has one at its
apex if v reaches it. They are valid surfaces; `normal_direction` gives the normal at a pole or an
apex as the limit from the inside.

### Revolutions and extrusions

```{literalinclude} ../examples/conics.py
:start-after: "# [swept]"
:end-before: "# [/swept]"
:dedent: 4
```

```{image} ../images/cn_revolution.png
:alt: A profile curve in red, the surface it sweeps over three eighths of a turn around a vertical axis, and the net of poles of that surface
```

`build_revolution` turns a B-spline curve of space, rational or not, around an axis given by a
point and a direction. The result is exact, and rational: each pole of the profile draws an arc.
u is the angle and v the parameter of the profile.

```{image} ../images/cn_extrusion.png
:alt: The same profile in red and the ruled surface it sweeps along a horizontal vector
```

`build_extrusion` pushes a curve along a vector. The surface has the degree of the curve along u
and the degree 1 along v, which goes from 0 to 1 over the vector (or from `v1` to `v2`). It is
rational if the curve is. It also exists in the plane.

```{note}
[Surfaces](03_surfaces.md) shows another surface of revolution, the class `SurfaceOfRevolution`.
It takes a meridian of the plane and any kind of curve, is not a B-spline, and has its parameters
in the other order: u on the meridian, v the angle.
```

## Analytic primitives

```{literalinclude} ../examples/conics.py
:start-after: "# [primitives]"
:end-before: "# [/primitives]"
:dedent: 4
```

| Class | Point at (u, v), in its frame |
|---|---|
| `LineCurve(origin, vector, t1, t2)` | origin + t vector; the vector is not made unit |
| `EllipseCurve(r1, r2, frame, t1=0, t2=2π)` | (r1 cos t, r2 sin t, 0) |
| `Plane(frame, box)` | (u, v, 0) |
| `CylindricalSurface(radius, frame, box)` | (R cos u, R sin u, v) |
| `ConicalSurface(radius, semi_angle, frame, box)` | ((R + v tan a) cos u, (R + v tan a) sin u, v) |
| `SphericalSurface(radius, frame, box)` | (R cos v cos u, R cos v sin u, R sin v) |
| `ToroidalSurface(major, minor, frame, box)` | ((R + r cos v) cos u, (R + r cos v) sin u, r sin v) |

A primitive is always bounded: a curve by an interval, a surface by a box [u1, u2, v1, v2], given
when it is built. In Python the frame and the box have defaults (the frame of z, a full turn, a
height of 1); in C++ they must be given.

The primitives are curves and surfaces like the others: `value`, derivatives of any order,
lengths, closest points, intersections and offsets take them.

### From a point back to its parameters

```{literalinclude} ../examples/conics.py
:start-after: "# [inverse]"
:end-before: "# [/inverse]"
:dedent: 4
```

- `parameters(point)` of a surface, `parameter(point)` of a curve: the parameters of a point of
  the primitive, by a formula. The point is taken as being on it; the angle is returned within
  the turn of the box.
- `to_nurbs()`: the exact NURBS, on the same box.
- `nurbs_parameters(u, v)`, `nurbs_parameter(t)`: the parameters on that NURBS of the point at
  (u, v) of the primitive. The point of the cylinder at the angle 0.7 is at u = 0.7044 on its
  NURBS.

### Offsets

The offset of a primitive is a primitive of the same kind, and `offset_surface` returns it:

```{literalinclude} ../examples/conics.py
:start-after: "# [offsets]"
:end-before: "# [/offsets]"
:dedent: 4
```

It returns `None` where the offset would fold: a sphere offset inwards beyond its centre, a
cylinder beyond its axis, a torus beyond its small circle.

## Which one to use

| Need | Use |
|---|---|
| Poles to edit, knots to insert, a surface to join to another or to write to IGES | the NURBS (`build_*`) |
| A parameter that is the angle, the parameters of a point, exact offsets | the primitive |
| A face of a solid | the primitive: the BREP kernel then intersects and offsets it in closed form ([Building shapes](../../brep/guide/02_building_shapes.md)) |
| Both | the primitive, and `to_nurbs()` when the poles are needed |

## Limits

- The primitives are in space only; there is no analytic circle or line of the plane but
  `Circle2d` and `Line2d` ([Curves](02_curves.md)).
- There is no parabola nor hyperbola, as a primitive or as a builder.
- `ConicalSurface` refuses a half angle of zero (use a cylinder); the major radius of a torus is
  not checked against the minor one, so that a torus that crosses its axis can be built.
- In Python the primitives cannot be moved: the method `moved` and the frames (`Frame3`) are in
  C++ only, as are `with_box` and `iso_v`.
