# Offsets

How gbs computes the offset curves of [Curves](../guide/02_curves.md) and the offset surfaces of
[Surfaces](../guide/03_surfaces.md). The code is in `gbs/curveoffset.h` and `gbs/offsets.h`.

## Exact, not approximated

Most kernels replace an offset by a B-spline fitted to it. gbs keeps the offset as what it is: an
object that holds its base curve or surface and a distance, and computes its points and its
derivatives from those of the base, exactly. The gain is that an intersection, a closest point or
a tangent computed on the offset is computed on the true shape; the price is that the offset has
no poles, and must be approximated to be edited or written to most file formats
([Approximation](../guide/06_approximation.md)).

## Curves

With C the base curve and f the distance, a function of the parameter, the offset is

$$P(u) = C(u) + f(u)\, n(u), \qquad n = \frac{M}{|M|}$$

where M is the tangent turned by a quarter turn in the plane ($M = J\,C'$: n is on the left of the
curve), and $M = D \times C'$ in space, for a fixed direction D.

The derivatives of n are those of a vector divided by its length. With $w = |M|$, Leibniz's rule
on $w^2 = M \cdot M$ and on $M = w\,n$ gives them by recurrence on the order k:

$$w^{(k)} = \frac{(M \cdot M)^{(k)} - \sum_{0<i<k} \binom{k}{i} w^{(i)} w^{(k-i)}}{2w}, \qquad
n^{(k)} = \frac{M^{(k)} - \sum_{0<i\le k} \binom{k}{i} w^{(i)} n^{(k-i)}}{w}$$

$$P^{(k)} = C^{(k)} + \sum_{i \le k} \binom{k}{i} f^{(i)} n^{(k-i)}$$

The derivative of order k of the offset is exact as soon as the base has its derivatives up to the
order k + 1, and the distance up to the order k. The header of `curveoffset.h` gives these
formulas and their sources: R. T. Farouki and C. A. Neff, *Analytic properties of plane offset
curves* (CAGD 7, 1990), and T. Maekawa, *An overview of offset curves and surfaces* (CAD 31(3),
1999).

Where the tangent of the base vanishes, w is zero and the normal does not exist: the evaluation
raises. One case is handled: an end of the base where two poles coincide, where the normal is
taken as its limit.

## Surfaces

With S the base surface, $N = S_u \times S_v$, $w = |N|$ and $n = N / w$, the offset at the
distance d is $P = S + d\,n$. The same recurrence in two variables gives the derivative of order
a along u and b along v, by increasing a + b:

$$N^{(a,b)} = \sum_{i \le a,\; j \le b} \binom{a}{i} \binom{b}{j}\; S^{(i+1,\,j)} \times S^{(a-i,\,b-j+1)}$$

then $w^{(a,b)}$ and $n^{(a,b)}$ as for the curves, and $P^{(a,b)} = S^{(a,b)} + d\,n^{(a,b)}$. It
takes the derivatives of S up to the orders (a + 1, b + 1) and no others. This is the recurrence
of the derivatives of a quotient, the one of the rational B-splines (*The NURBS Book*, § 4.5).

The tests compare the derivatives up to the third order with the closed forms of the primitives,
to a relative 1e-11, and with finite differences on B-splines.

### Poles and apexes

At the pole of a sphere or the apex of a cone, a whole side of the parameter box is one point:
one of the two partial derivatives vanishes, and N with it. The normal still has a limit from
inside the domain; the offset uses it there.

## When an offset folds

The normal of the offset is that of the base as long as the offset is regular, since

$$P_u \times P_v = (1 - d\,k_1)(1 - d\,k_2)\; N$$

with $k_1$, $k_2$ the principal curvatures of the base, counted positive where the surface bends
towards its normal. The offset is regular where both factors are positive, and folds where one
changes sign: where the distance passes a radius of curvature on the side it goes to (Maekawa,
§ 3).

`offset_margin(surface, d, box)` returns the smallest value of $1 - d\,k$ over the box and where
it is reached:

1. the surface is sampled at 33 even values in each direction, and at 4 more per knot span of a
   B-spline;
2. around the 4 lowest samples, a pattern search refines the minimum down to 1e-6 of a sample
   step;
3. the points within 1e-4 of a degenerate side (a pole, an apex) are skipped.

A fold narrower than a sample step, around a sample that is not among the lowest, can be missed:
the margin is a measure, not a proof.

## The exact offset of a primitive

The offset of a plane, a cylinder, a cone, a sphere or a torus is a surface of the same kind:

| Base | Offset at d along its outward normal |
|---|---|
| plane | the plane moved by d |
| cylinder of radius R | the cylinder of radius R + d |
| sphere of radius R | the sphere of radius R + d |
| cone | the cone of the same half angle, its reference radius changed and its v shifted |
| torus of radii R, r | the torus of radii R, r + d |

`primitive_offset` builds it and checks it at 4 points; it returns nothing where the offset would
fold: a radius that would become zero or negative. `offset_surface` is the entry point:

- a primitive gives a primitive;
- an offset surface gives the offset of its base at the sum of the two distances, so that
  offsets do not stack;
- anything else gives an `OffsetSurface`;
- in every case, nothing is returned if the offset folds on the box (`offset_margin` at most
  `fold`, by default `offset_fold`, 1e-9, for the last case).

In C++, its last argument `found` receives the margin searched for that last case, so that a
caller refused reads where and by how much the offset folds without searching again: the fillets
give the radius at which a face folds that way (the `limit` of their refusals). It is left as it
is for a primitive and an offset surface.

The second value it returns, the shift of v, is zero except for the cone: the point of the offset
at (u, v + shift) is the offset of the point of the base at (u, v).

## A B-spline from an offset

In C++, `offset_approx(f, surface, nu, nv)` fits a B-spline surface to an offset whose distance
f(u, v) varies over the surface, on the degrees and knots of the base, by least squares on a grid
of points. `offset_points` computes that grid, in parallel.

## Known limits

- A folded offset is detected, not repaired: gbs does not trim an offset to its valid part. The
  BREP kernel refuses to offset a face beyond its fold
  ([Offsets and thick solids](../../brep/guide/07_offsets_and_thick.md)).
- The detection samples the surface (above).
- An offset curve is not checked for folding at all: there is no `offset_margin` for curves.
- `offset_approx` on a rational base does not compile; it is written for polynomial surfaces.
- The thresholds on a vanishing tangent or normal are absolute (1e-10), not relative to the size
  of the geometry.
