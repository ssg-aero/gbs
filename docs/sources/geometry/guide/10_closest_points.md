# Closest points

The point of a curve or of a surface nearest to a given point, and the nearest points of two
geometries: projecting a measured point on a surface, finding the gap between two parts, placing a
point on a curve.

```{image} ../images/cp_basins.png
:alt: Left, a curve bent like a C, a yellow point between its two arms and segments to the nearest point of each arm; right, the distance from the point to the curve along its parameter, with two minima
```

Every line of code below comes from the script
[`closest.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/closest.py),
which the tests run. The functions take any curve or surface: B-splines, primitives, offsets,
curves on a surface.

## A point and a curve

```{literalinclude} ../examples/closest.py
:start-after: "# [curve]"
:end-before: "# [/curve]"
:dedent: 4
```

`extrema_curve_point` has two forms, and the difference matters:

| Form | Searches | Returns |
|---|---|---|
| `extrema_curve_point(curve, point, tol)` | the whole curve | the nearest point: the global minimum |
| `extrema_curve_point(curve, point, u0, tol)` | from the parameter `u0` | the minimum Newton's method reaches from there |

Both return a pair: the parameter of the point of the curve, and the distance.

The curve above is bent like a C, and the point sits between its two arms. The distance along the
curve has two minima, 1.193 on the lower arm and 1.094 on the upper one. Started at 0.1, the local
form stops on the lower arm; the global form returns the upper one.

- Use the **global** form when nothing is known of where the point falls.
- Use the **local** form when a good start is known, as when following a point that moves a
  little at each step: it is faster, and it stays on the same branch.

`tol` is a tolerance on the parameters, not on the distance. It has no default for the curves.

The nearest point is not always where the segment to the point is normal to the curve: beyond an
end of the curve, it is the end. Both forms handle the bounds.

## A point and a surface

```{literalinclude} ../examples/closest.py
:start-after: "# [surface]"
:end-before: "# [/surface]"
:dedent: 4
```

`extrema_surf_pnt` returns the two parameters and the distance, with the same two forms: over the
whole surface, or from a start `(u0, v0)`. Here the tolerance has a default, 1e-6.

```{image} ../images/cp_surface.png
:alt: A surface, a yellow point above it joined to its nearest point on the surface by a segment normal to it, and a red curve above joined to the surface where they are nearest
```

## Two geometries

```{literalinclude} ../examples/closest.py
:start-after: "# [pairs]"
:end-before: "# [/pairs]"
:dedent: 4
```

| Function | Returns |
|---|---|
| `extrema_curve_curve(c1, c2, tol=1e-6)` | the parameter on each curve, and the distance |
| `extrema_surf_curve(surface, curve, tol=1e-6)` | the two parameters on the surface, the parameter on the curve, and the distance |

Each has a local form too, with the starting parameters before the tolerance:
`extrema_curve_curve(c1, c2, u10, u20, tol)` and
`extrema_surf_curve(surface, curve, t0, u0, v0, tol)`.

When the two geometries cross, the distance returned is zero and the parameters are those of one
crossing. To get every crossing, use the intersections of the next chapter.

## How sure is the global form

For B-splines, the global forms search by subdivision: the curve or the surface is cut in pieces,
each piece gives a lower bound of the distance from its box, and the pieces that cannot hold the
minimum are dropped. No minimum is missed between two samples, as a search on a grid does.

Two reserves, stated in the code:

- A piece that is flat enough is handed to Newton's method. If such a piece held two distinct
  minima, one could be missed. The pieces are flat within a tenth of their size when this
  happens, which leaves little room for it.
- The search gives up after 100 000 pieces and then returns the best point found. Nothing in the
  result says so. This only happens on near-ties, such as a segment almost parallel to a circle.

For the other geometries the guarantee is weaker:

- curves and surfaces that are not B-splines nor primitives (an offset, a curve on a surface) are
  boxed from samples, not from poles;
- surfaces that are not in space fall back on a grid of 30 × 30 starts
  (`n_bracket_u`, `n_bracket_v`, by keyword).

## Where a curve reaches a coordinate

```{literalinclude} ../examples/closest.py
:start-after: "# [coordinate]"
:end-before: "# [/coordinate]"
:dedent: 4
```

`solve_coordinate(curve, i, x, u0)` returns a parameter where the coordinate of rank i of the
curve is x, by Newton's method from `u0` (the middle of the curve if it is not given). It finds
one solution, the one the iteration reaches; on a curve that passes several times at that
coordinate, the start chooses.

`max_coordinate(curve, i)` and `min_coordinate(curve, i)` return the parameter and the value of
the largest and of the smallest coordinate of rank i over the whole curve. On the curve of
[Curves](02_curves.md), the largest ordinate is 2.102 at u = 0.273, and the smallest is 0 at the
start of the curve. A third argument is accepted and unused.

## Cost

The design note of these functions
([`nlopt_removal.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/nlopt_removal.md),
§ 9) measured them in October 2026 on an Apple M5 Max (clang 21.1, `-O3`, best of three passes),
against the derivative-free optimizer they replaced:

| Case | Time per query | Before |
|---|---|---|
| point and circle, global | 4.0 µs | 9.0 µs |
| point and B-spline curve, global | 3.0 µs | 9.1 µs |
| point and sphere, global | 36 µs | 55 µs |
| point and sphere, local | 2.7 µs | 89 µs |
| point and torus, global | 25 µs | 447 µs |
| circle and segment, global | 6.5 µs | 679 µs |
| sphere and segment, global | 115 µs | 1 192 µs |
| sphere and segment, local | 2.9 µs | 645 µs |

In the same measures the distance returned was within 2e-15 of the exact one on every query. A
local search is 10 to 40 times cheaper than a global one on a surface. Called from Python, the
functions above take 2 to 3 µs on a curve and about 20 µs on a surface on the same machine, the
call included.

## In C++ only

| Function | What it does |
|---|---|
| `gbs::newton_point_curve` and the other `newton_*` | the local searches, on a given range of the parameters |
| `gbs::global_point_curve` and the other `global_*` | the global searches, on a given range |
| `gbs::extrema_curve_curve_lst(curve, curves)` | one curve against many, in parallel |
| `gbs::closest_curve(point, curves)` | the nearest curve of a set |
| `gbs::nelder_mead(f, x0, lower, upper)` | the minimum of any function of a few variables in a box, without derivatives |

In Python the searches always run on the whole bounds of the geometries. To restrict one, trim
the curve (`CurveTrimmed`) or the surface first.

## Limits

- One point is returned. If several points are at the same distance (the centre of a circle, the
  axis of a cylinder), one of them comes back, and nothing says that there are others.
- The global search can stop on its budget of pieces without saying so (above).
- No function returns all the local minima, nor the farthest point.
- The closest points of two surfaces are not provided; their intersection is, in the next
  chapter.
