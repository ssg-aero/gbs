# Rational curves and surfaces

A polynomial B-spline cannot draw a circle. A rational B-spline (a NURBS) gives each pole a weight
$w_i$:

$$C(u) = \frac{\sum_i N_{i,p}(u)\, w_i\, P_i}{\sum_i N_{i,p}(u)\, w_i}$$

With the right weights it draws circles, ellipses, and with them cylinders, cones, spheres and
tori, exactly. A pole with a larger weight pulls the curve towards it. With all weights equal the
curve is the polynomial one.

## A quarter circle

```{literalinclude} ../examples/concepts.py
:start-after: "# [rational]"
:end-before: "# [/rational]"
:dedent: 4
```

```{image} ../images/co_rational.png
:alt: A quarter circle in red and a flatter dashed curve, both in the same right-angled control polygon of three poles with weights 1, 0.7071 and 1
```

Every point of `arc` is at distance 1 from the origin, to the rounding of the machine. The
polynomial curve of the same poles is a parabola: its middle point is (0.75, 0.75), at 1.0607 from
the origin.

The parameter of the arc is not its angle: at u = 0.25 the point is at 21.6 degrees, not 22.5.
The parameter and the angle agree at the knots only. [Conics and primitives](../guide/04_conics_and_primitives.md) shows the circles
and arcs that gbs builds, and the analytic curves whose parameter is the angle.

## Homogeneous poles

gbs stores a rational pole of dimension d as d + 1 numbers, the homogeneous coordinates: the
coordinates of the pole multiplied by its weight, then the weight.

| Method | Returns |
|---|---|
| `poles()` | the homogeneous poles $(w x, w y, w)$ |
| `polesProjected()` | the poles $(x, y)$ |
| `weights()` | the weights |

In these coordinates a rational curve of the plane is a polynomial curve of space, and every
algorithm on knots (insertion, removal, degree elevation, cutting) runs on it unchanged. The
point is brought back by dividing by the last coordinate.

The constructors take either form. With poles of dimension d and a list of weights, they multiply;
with poles of dimension d + 1, they take them as homogeneous. In Python:

| Constructor of `BSCurveRational2d` | Poles |
|---|---|
| `(poles, knots_flats, weights, degree)` | 2 numbers each, and the weights apart |
| `(poles, knots, mults, weights, degree)` | the same, with knots and multiplicities |
| `(poles, knots_flats, degree)` | 3 numbers each, homogeneous |
| `(poles, knots, mults, degree)` | the same, with knots and multiplicities |

```{warning}
`poles()` of a rational curve does not return the points to draw as its control polygon:
`polesProjected()` does.
```

The order of the arguments is not the same for the surfaces, where the weights come before the
knots: `BSSurfaceRational3d(poles, weights, knots_flatsU, knots_flatsV, degreeU, degreeV)`.

## What is rational and what is not

Evaluation, derivatives, knot insertion and removal, degree elevation, cutting and reversing work
on rational curves and surfaces. Some functions take polynomial B-splines only: degree reduction
(`reduceDegree`), and in Python `translate`, `loftbs` and `gordonbs`. Each chapter says so where
it applies.

In Python the rational classes (`BSCurveRational3d`...) and the polynomial ones (`BSCurve3d`...)
are both curves (`Curve3d`), but neither derives from the other: a function declared for a
`BSCurve3d` refuses a rational curve.
