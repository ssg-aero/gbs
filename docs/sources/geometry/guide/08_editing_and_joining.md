# Editing and joining

The methods of a curve or a surface edit it alone ([Curves](02_curves.md),
[Surfaces](03_surfaces.md)). This chapter is about what involves two of them, or a target: joining
end to end, bridging a gap, extending, splitting, and pulling a shape to a point.

```{image} ../images/jo_connect.png
:alt: Two dark curves joined by a red bridge; a comb of thin lines along them shows their curvature, which passes from one curve to the next without a jump
```

Every line of code below comes from the script
[`joining.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/joining.py),
which the tests run.

## Joining two curves

```{literalinclude} ../examples/joining.py
:start-after: "# [join]"
:end-before: "# [/join]"
:dedent: 4
```

`gbs.join(first, second)` returns one B-spline made of the two curves end to end. Their shapes do
not change. The parameter of the first is kept and the parameter of the second follows it: the
point at 1.5 of the result is the point at 0.5 of the second curve. Where they meet, the result
has a knot of multiplicity the degree, where it is only continuous.

```{image} ../images/jo_join.png
:alt: A red curve and a blue curve meeting at an angle at a yellow point, with the control polygon of the single curve they form
```

The two curves must be of the same kind, both polynomial or both rational; curves of different
degrees are brought to the higher one.

`join` does not check that the second curve starts where the first ends. If it does not, the
common pole is set at the middle of the two ends, and both curves are bent to it, without an
error. `join_curves` below checks.

:::{note} Fixed after this version
`join` takes an optional tolerance: `gbs.join(first, second, tol=1e-6)` raises a `ValueError`
when the two ends are farther apart than `tol`. Without `tol` it joins at the middle of the two
ends, as in this version.
:::

### Joining and smoothing

```{literalinclude} ../examples/joining.py
:start-after: "# [join_curves]"
:end-before: "# [/join_curves]"
:dedent: 4
```

`gbs.join_curves(a, b, tol)` joins the same way, then removes the knot of the junction as many
times as the curve allows within `tol`. It returns `None` if b does not start within `tol` of the
end of a, and else a `CurveJoin` with three fields:

| Field | Meaning |
|---|---|
| `curve` | the joined curve |
| `knots_removed` | how many times the knot of the junction was removed: 0 leaves a curve that is only continuous there, the degree makes it as smooth as anywhere else |
| `deviation` | a bound on how far the curve moved |

The two halves of a cut curve come back as the curve they were, with its 7 poles. Two curves that
meet at an angle stay as they are, whatever the tolerance asked within reason: removing the knot
would round the corner.

`join_curves` is for curves of the plane and of space, polynomial.

## Bridging a gap

```{literalinclude} ../examples/joining.py
:start-after: "# [connect]"
:end-before: "# [/connect]"
:dedent: 4
```

`gbs.c3_connect(first, second)` builds the curve from the end of the first to the start of the
second that matches, at both ends, their points and their first three derivatives. It is of degree
7, with 8 poles. Joined to the two curves, it makes one curve whose curvature and its variation
pass from one to the next without a jump: the comb of the figure at the top of this chapter is the
curvature along the three curves.

The bridge runs over a parameter interval equal to the distance between the two ends, and matches
the derivatives of the curves as they are, with respect to their own parameters. If the curves run
much faster than that, as curves on [0, 1] across a short gap do, the bridge overshoots and can
loop. Bring both curves to their arc length first, as above: their speed is then about 1.

## Extending a curve

```{literalinclude} ../examples/joining.py
:start-after: "# [extend]"
:end-before: "# [/extend]"
:dedent: 4
```

```{image} ../images/jo_extend.png
:alt: A dark curve extended at its end by a red piece, at its start by a blue piece, and by a purple piece that reaches a yellow point
```

| Function | Result |
|---|---|
| `extended(curve, length, at_end, relative, natural_end, max_cont=None)` | the curve made longer by `length`, or by that fraction of its own length if `relative`, at its end or at its start |
| `extended_to_point(curve, point, at_end, natural_end, max_cont=None)` | the curve made longer up to a point |
| `extention_to_point(curve, point, u, natural_end, max_cont=None)` | the added piece alone, from the point of parameter u of the curve |

The curve itself is not changed: the result gives the same points on the bounds of the original,
and goes on beyond them, with a larger upper bound or a lower one below.

- The extension is a new piece joined to the curve, C2 with it by default. `max_cont` lowers that
  continuity (1 for C1).
- `natural_end` gives the extension a zero second derivative at its far end: it ends straight.
- The length asked is reached approximately: 1.0007 for 1 here, and 55 % for the half asked
  relatively.

These extensions invent a shape beyond the curve. To continue a curve by its own last polynomial
piece, without any choice, C++ has `gbs::extrapolated(curve, {before, after})`; for surfaces the
same exists in Python, below.

## Surfaces

### Splitting and joining

```{literalinclude} ../examples/joining.py
:start-after: "# [split]"
:end-before: "# [/split]"
:dedent: 4
```

`split_u(surface, u)` and `split_v(surface, v)` cut a surface in two along a curve of constant
parameter.

`join_surfaces(a, b, tol)` is to surfaces what `join_curves` is to curves. It finds the side the
two surfaces share (or takes the sides given, as `SurfaceSide` values), brings them to common
degrees and knots along that side, joins them, and removes the knot of the junction as far as
`tol` allows. It returns `None` if no side matches, and else a `SurfaceJoin`:

| Field | Meaning |
|---|---|
| `surface` | the joined surface |
| `side_a`, `side_b` | the sides that were joined |
| `knots_removed`, `deviation` | as for the curves |
| `map` | six numbers: the affine map from the parameters of b to those of the joined surface |

The two parts of a split surface come back as the surface they were. `join_surfaces` takes
polynomial surfaces of space.

`gbs.join(a, b)` is an older function that glues b after a along u and keeps the knot of the
junction. The two surfaces must have the same knots along v: the other case is not implemented
and raises a `RuntimeError`.

### Extending

```{literalinclude} ../examples/joining.py
:start-after: "# [extend_surface]"
:end-before: "# [/extend_surface]"
:dedent: 4
```

```{image} ../images/jo_surface.png
:alt: A blue surface with its isoparametric lines, continued on one side by a pink strip that ends on a red curve, and widened on two other sides by grey strips
```

- `extended_to_curve(surface, curve, natural_end, max_cont=None)` continues the surface beyond
  its side u = u2, up to a curve. The curve must run like that side.
- `extrapolated_v(surface, [before, after])` widens the surface across v by the given amounts of
  parameter, with the polynomials it already has at its two sides: no knot is added, and the
  surface is unchanged between its old bounds. This is the extension to use when the surface must
  simply go on, as before intersecting it with something.

:::{note} Fixed after this version
In this version, `gbs.extended(surface, length, location, natural_end)` does not return the
extended surface, as its name and the same function for curves suggest, but the added strip alone.
Join it to the surface with `gbs.join`, or use `extended_to_curve`. With the correction, it
returns the surface with its strip, unchanged between its old bounds: a strip added at an end
comes after them, a strip added at a start before them (u from -0.137 to 1 on this surface).
:::

## Pulling to a point

```{literalinclude} ../examples/joining.py
:start-after: "# [shape]"
:end-before: "# [/shape]"
:dedent: 4
```

`moved_to_point(curve, point, u)` returns a copy of the curve that passes through the point at
the parameter u. Only the poles that act at u move, each in proportion to its influence there, so
that the change stays local and as small as possible.

```{image} ../images/jo_shape.png
:alt: A grey curve and its control polygon, and the red curve pulled to a yellow point above it: the two middle poles moved the most, the end poles not at all
```

- `fix_bounds=True` holds the first and last poles. Without it, a point asked near an end moves
  the end too.
- The same exists for a surface, `moved_to_point(surface, point, u, v)`.
- `moved_to_constraints(surface, constraints)` applies several constraints at once, on values and
  on derivatives, each a tuple (u, v, value, order along u, order along v).
- `move_to_point` and `move_to_constraints` do the same in place.

:::{note} Fixed after this version
In this version, use `moved_to_point` for a curve: `moved_to_constraints` of a curve moves the
curve by the value given instead of to it. The function for surfaces is right. With the
correction, `moved_to_constraints(curve, [(u, value, order)])` moves the curve to the values given.
:::

## In C++ only

| Function | What it does |
|---|---|
| `gbs::extrapolated(curve, {before, after})` | a curve continued by its own end polynomials |
| `gbs::cn_connect(c1, c2, du, p, n)` | a bridge matching the first n derivatives |
| `gbs::c2_connect(...)` | bridges matching two derivatives, with several ways of shaping their middle |
| `gbs::unify_curves(curves)` | curves brought to a common degree and common knots, in place |
| `gbs::extended(surface, ...)` | the extended surface itself |

## Limits

- `join` trusts its arguments (above).
- The extensions reach their length approximately.
- Joining and smoothing surfaces is for polynomial surfaces of space that share a whole side.
  Rational surfaces, and surfaces that share part of a side, are not joined.
- Nothing fairs a curve or a surface (no smoothing by energy): the smoothing here only removes
  knots that the shape does not need.
- The shaping functions are for polynomial B-splines.
