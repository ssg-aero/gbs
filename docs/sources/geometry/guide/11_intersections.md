# Intersections

The sub-module `gbs.intersect` finds where curves and surfaces meet: every crossing, every common
portion, and the contacts where they only touch. Its three functions work on bounded ranges of the
parameters and aim at returning all the solutions, not one.

```{image} ../images/ix_primitives.png
:alt: Three pairs of surfaces and their intersection curves: a sphere cut by a plane along a circle, two crossed cylinders of the same radius along two ellipses, a sphere and a cylinder tangent to it inside along a figure of eight
```

Every line of code below comes from the script
[`intersections.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/intersections.py),
which the tests run.

```python
import pygbs.gbs as gbs

intersect = gbs.intersect
```

| Function | Returns |
|---|---|
| `intersect.curves(c1, c2)` | the crossings and the common portions of two curves, of the plane or of space |
| `intersect.curve_surface(curve, surface)` | the crossings of a curve of space with a surface, and its portions lying on it |
| `intersect.surfaces(s1, s2)` | the curves, the contact points and the coincidence of two surfaces |

All take any curve or surface: B-splines, primitives, offsets. They release the interpreter lock
of Python while they compute.

## Two curves

```{literalinclude} ../examples/intersections.py
:start-after: "# [curves]"
:end-before: "# [/curves]"
:dedent: 4
```

```{image} ../images/ix_curves.png
:alt: A wavy curve crossed by a horizontal line at four red points; a part of the wave is highlighted in yellow
```

The result has three fields:

| Field | Meaning |
|---|---|
| `hits` | the crossings, sorted along the first curve; each has `t1`, `t2`, the point `p`, and `tangent` |
| `overlaps` | the portions where the two curves lie on each other |
| `complete` | false if the search was cut short: the result is then partial |

A crossing is reported once, at the parameters where the curves are closest, both within the
tolerance; a crossing at an end of a curve counts.

### Touching

```{literalinclude} ../examples/intersections.py
:start-after: "# [tangent]"
:end-before: "# [/tangent]"
:dedent: 4
```

Where the curves touch without crossing, there is one hit and its `tangent` is true. The same
holds for curves that cross at a grazing angle and stay within the tolerance of each other
between two crossings: the whole contact is one hit.

### Overlapping

```{literalinclude} ../examples/intersections.py
:start-after: "# [overlap]"
:end-before: "# [/overlap]"
:dedent: 4
```

Where the curves stay together over more than ten times the tolerance, the portion is an overlap,
with the two parameters of the first curve and those of the second. If the curves run opposite
ways there, `t2a` is above `t2b`. No crossing is reported inside an overlap.

### On a part of the curves

```{literalinclude} ../examples/intersections.py
:start-after: "# [range]"
:end-before: "# [/range]"
:dedent: 4
```

`range1` and `range2` restrict the search; by default it runs on the bounds of the curves, which
must be finite: trim a line first.

## A curve and a surface

```{literalinclude} ../examples/intersections.py
:start-after: "# [curve_surface]"
:end-before: "# [/curve_surface]"
:dedent: 4
```

```{image} ../images/ix_curve_surface.png
:alt: A surface crossed by a straight segment at points marked in red
```

The result has `hits` (each with the parameter `t` on the curve, `u` and `v` on the surface, the
point `p` and `tangent`), `portions` for the parts of the curve that lie on the surface, and
`complete`. `range` and `box` restrict the curve and the surface.

## Two surfaces

```{literalinclude} ../examples/intersections.py
:start-after: "# [exact]"
:end-before: "# [/exact]"
:dedent: 4
```

The result of `intersect.surfaces`:

| Field | Meaning |
|---|---|
| `curves` | the intersection curves |
| `points` | the isolated points where the surfaces touch |
| `coincident` | the two surfaces lie on each other over their boxes |
| `singular` | a curve had to stop on a point the search could not pass, or the surfaces are tangent along a curve: look closer |
| `complete` | false if the search was cut short |

Each curve is given three times over the same parameter interval [a, b]:

| Field | Meaning |
|---|---|
| `curve`, `a`, `b` | the curve in space and its interval |
| `pc1`, `pc2` | the same curve in the parameters (u, v) of each surface: `s1.value(*pc1.value(t))` is `curve.value(t)` |
| `deviation` | the largest distance measured between the three |
| `exact` | the three are exact, without approximation |
| `closed` | the curve closes on itself |
| `tangent` | the surfaces are tangent along the curve |
| `branch_spans` | intervals of the parameter over which the curve was carried across a point where it crosses another |

The curves in the parameters, the pcurves, are what a solid modeller needs to cut the surfaces
along the intersection; the BREP kernel takes them from here.

### Primitives: closed forms

For pairs of primitives whose intersection is made of lines, circles and ellipses, gbs computes
them by formulas. The curve of the plane and the sphere above is an `EllipseCurve`, the exact
circle. The pairs covered:

- two planes;
- a plane and a cylinder or a cone, when the section is an ellipse or lines;
- a plane through the axis of a torus;
- two cylinders of parallel axes;
- two surfaces of revolution on the same axis, a sphere centred on the axis of another, a plane
  normal to it, two spheres.

Everything else is found by marching along the intersection, as below.

### Cylinders, and a curve that crosses itself

```{literalinclude} ../examples/intersections.py
:start-after: "# [cylinders]"
:end-before: "# [/cylinders]"
:dedent: 4
```

Two cylinders of the same radius whose axes cross share two ellipses, which cross each other at
two points where the cylinders are tangent. Such a point is a branch point: the direction to
follow is not defined there. gbs steps over it straight on and reports where in `branch_spans`.
The result comes in 4 pieces, since the curves are also cut where they cross the seam of a
cylinder, the side where its angle goes back from 2π to 0.

```{literalinclude} ../examples/intersections.py
:start-after: "# [viviani]"
:end-before: "# [/viviani]"
:dedent: 4
```

A cylinder of half the radius of a sphere, passing through its centre, touches the sphere inside
at one point: the intersection is Viviani's curve, a figure of eight that crosses itself there. It
comes in 4 pieces that meet at that point.

### Contacts and coincidence

```{literalinclude} ../examples/intersections.py
:start-after: "# [contacts]"
:end-before: "# [/contacts]"
:dedent: 4
```

- Two spheres that touch give no curve and one point.
- A plane tangent to a cylinder gives the line of contact, flagged `tangent`.
- Two surfaces that are the same over their boxes give `coincident`, and no curve.

### B-spline surfaces

```{literalinclude} ../examples/intersections.py
:start-after: "# [bsplines]"
:end-before: "# [/bsplines]"
:dedent: 4
```

```{image} ../images/ix_bsplines.png
:alt: Two wavy surfaces, one above the other, crossing along a red curve
```

For surfaces without a closed form the intersection is traced point by point, then given as cubic
B-splines: one in space and one in the parameters of each surface, refined until they agree
within the tolerance. Here the curve has 150 poles and the three agree to 4e-7.

```{image} ../images/ix_pcurve.png
:alt: The intersection curve drawn in the unit square of the parameters u and v of the first surface
```

## Tolerances and options

| Argument | Default | Meaning |
|---|---|---|
| `tol` | 1e-6 | the distance under which two points are the same; a length, in the unit of the model |
| `angular_tol` | 1e-3 | the sine of the angle under which a crossing counts as tangent |
| `max_pairs` | 200 000 | a cap on the pairs of pieces examined; reaching it sets `complete` to false |
| `closed_forms` | True | (`surfaces` only) use the formulas for the pairs of primitives; False forces the marching |

`tol` is absolute: give it to suit the size of the model.

## Reading a result

- **Check `complete`.** False means the caps were reached and solutions may be missing.
- **Check `singular`** on two surfaces. True means that a curve stopped where the surfaces are
  tangent and the search could not decide how it goes on.
- **Curves come in pieces.** A closed curve on a closed surface is cut at the seam; a curve
  through a branch point may come in several pieces. Join the pieces by their end points if one
  curve is needed.
- **The curves are approximations** unless `exact` is true: `deviation` says how good.

## Cost

Times measured for this page on an Apple M5 Max (clang 21.1, release build), one call from Python:

| Pair | Time |
|---|---|
| a sphere and a plane (closed form, pcurves fitted) | 5.9 ms |
| a plane tangent to a cylinder (closed form, exact pcurves) | 0.06 ms |
| two crossed cylinders of the same radius (marching, branch points) | 3.2 ms |
| a sphere and a cylinder tangent inside (marching) | 3.8 ms |
| two bicubic-quadratic B-spline surfaces of 12 poles (marching) | 1.3 ms |
| the sphere and the plane with `closed_forms=False` (marching) | 0.45 ms |

The closed form of the sphere and the plane is slower than the marching: its time goes into
fitting the pcurve of the circle on the sphere to a tenth of the tolerance. The exact circle it
returns is the gain.

## Limits

- No closed form for parabolas and hyperbolas (a plane parallel to the axis of a cone), for
  cylinders whose axes are not parallel, for a torus cut obliquely: these pairs are marched, and
  their curves are approximations.
- Periodic parameters are not unwrapped: the curves are cut at the seams.
- A tangency that ends where two crossing curves begin is reported `singular`, not resolved.
- At most 64 branch points are passed on one curve, and a curve is traced over 100 000 steps at
  most.
- A closed loop smaller than a thousand times the tolerance, with no other sign of it, can be
  missed.
- For curves and surfaces that are not B-splines nor primitives, the pieces are boxed from
  samples: a detail narrower than the samples can be missed.
- Many thresholds are derived from `tol` by fixed factors (10 `tol`, 50 `tol`, `tol`/2...) and
  cannot be set.

The page [How the intersections work](../algorithms/intersections.md) gives the algorithms.
