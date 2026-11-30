# Intersections

How gbs computes the intersections of [Intersections](../guide/11_intersections.md). The code is
in `gbs/intersect/`. It was written for the BREP kernel, whose booleans rest on it, and its design
notes are those of the second stage of that kernel:
[`brep_palier2.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier2.md)
and
[`brep_palier2bis.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier2bis.md),
with one note per pull request next to them.

## The contract

The three functions share it (`brep_palier2.md`, § 2):

- they work on bounded ranges of the parameters, and return **every** solution on them;
- a result says what it could not do: `complete` is false when a cap was reached, `singular` when
  a curve stopped on a point it could not pass, `coincident` when the answer is a whole region;
- a solution is reported once.

## Pieces and boxes

Everything starts by cutting the geometry into pieces small enough to reason on.

- A B-spline curve is cut into its Bézier pieces in one pass (*The NURBS Book*, algorithm A5.6);
  a B-spline surface into Bézier patches, by the same on every row and every column (A5.7). A
  piece is halved by de Casteljau's algorithm at its middle, in homogeneous coordinates for the
  rational ones.
- A Bézier piece lies inside the box of its poles (the weights being positive). The box is a
  proof: two pieces whose boxes do not meet do not meet.
- A curve or a surface that is not a B-spline is sampled, one piece per smooth span, and boxed
  from the samples with a margin. This is not a proof; the code says it is wide enough for
  geometries whose curvature does not change abruptly between samples.
- A B-spline that is not clamped is sampled the same way.

## Two curves

1. **Subdivision.** Pairs of pieces whose boxes overlap are kept, the others dropped. A second
   test tightens the first: the *fat line* of a piece, the band around its chord that holds its
   poles; a pair is dropped when one piece is entirely beyond the band of the other.
2. **Halving.** The pairs kept are halved until both pieces are flat, to a thousandth of their
   chord, or smaller than ten times the tolerance.
3. **Refining.** A flat pair gives a start, refined by a Gauss-Newton iteration on the two
   parameters, kept in their ranges.
4. **Merging.** The starts that land on the same solution are merged.
5. **Crossing, contact or overlap.** Between two neighbouring solutions, the curves are compared
   along the way. If they stay within the tolerance of each other, the two are one contact,
   flagged tangent. If they stay together over more than ten times the tolerance, beyond the
   parts where they leave each other tangentially, the portion is an overlap.

The search stops after `max_pairs` pairs and says so. It works in any dimension.

## A curve and a surface

**Closed forms first.** A straight line (a `LineCurve`, or a B-spline of degree 1 with two poles)
against a plane, a cylinder, a cone or a sphere is the root of an equation of degree 2; against a
torus, of degree 4. A circle or an ellipse against a plane is a trigonometric equation. The real
roots of a polynomial on an interval are isolated between the roots of its derivative, then found
by bisection.

**Otherwise** the same subdivision as for two curves, with the patches of the surface, and a
Gauss-Newton iteration on the three parameters.

## Two surfaces: closed forms

For two primitives, `analytic_intersection` returns the *carrier curves*: lines, circles and
ellipses, unbounded or whole, and the isolated contact points.

- **Coaxial pairs** (two surfaces of revolution on the same axis, a sphere centred on it, a plane
  normal to it, two spheres): their meridians are lines and circles of a half plane, intersected
  there; each common point is a circle.
- **A plane and a cylinder or a cone**: the conic of the plane, kept when it is an ellipse or
  lines.
- **Two planes**: a line. **A plane through the axis of a torus**: two circles. **Two cylinders
  of parallel axes**: lines.

Two surfaces are taken as parallel or coaxial when the gap that this assumption makes stays
within the tolerance over the region the boxes share, not below a fixed angle: the decision
follows the size of the surfaces.

The carriers are then **restricted to the boxes** of the two surfaces, exactly: the parameters
where a carrier enters or leaves a box are roots of the coordinates of its pcurves, not samples
(`brep2b_pr06_exact_restriction.md`).

Each piece receives its **pcurves**. On the surface whose angle runs along a circle, the pcurve
is a straight segment, exact. On the other it is a B-spline fitted to a tenth of the tolerance,
from 16 samples up to 4096. Through the pole of a sphere or the apex of a cone, where the angle is
not defined, it is taken from the samples next to it (`brep2b_pr04_poles.md`).

Two primitives placed on each other are **coincident** when they stay within a confusion radius
of each other over the common region (`brep2b_pr15_confusion_radius.md`).

## Two surfaces: marching

For the pairs without a closed form (`gbs/intersect/marching.h`).

### 1. Starting points

Both surfaces are cut into patches. The pairs whose boxes overlap, neither being beyond the slab
of the other (the band around its mean plane), are halved until both are flat. A Gauss-Newton
iteration on the four parameters then puts the centre of the pair on the intersection. A pair
whose start lands away from it is halved further, as are flat pairs that are nearly parallel and
give no start: a small loop or a tangency may hide there.

### 2. Marching

From each start that is not on a curve already traced, in both directions:

- **predict** a step along the tangent of the intersection, $n_1 \times n_2$;
- **correct** by Newton's method on the four parameters, in the plane normal to the step;
- **adapt** the step to how much the tangent turns (0.05 radian at most) and to the sag of the
  step, so that a narrow detour is not stepped over.

A branch stops:

- on the side of a box, where the last point is put exactly;
- when a step passes its own start: the curve is closed;
- on a singular point, where the normals of the two surfaces are parallel.

### 3. Branch points

Where two intersection curves cross, the surfaces are tangent, $n_1 \times n_2$ vanishes, and the
prediction has no direction. The march steps over the point straight on: the step that lands
beyond it, on the same branch, with the sine of the angle between the normals dipping in between,
is kept, and its interval is reported in `branch_spans`
(`brep2b_pr03_branch_points.md`). Next to the point the system of the correction is nearly
singular; it is solved by a truncated singular value decomposition.

### 4. Tangency along a curve

A cylinder lying on a plane, a torus in a cylinder: the surfaces touch along a whole curve, and
never cross. Such a curve is traced on other equations, those of the foot of one surface on the
other and of parallel normals, in the direction where the two surfaces bend alike, given by the
difference of their second fundamental forms (`brep2b_pr11_tangent_curves.md`). The curve is
flagged `tangent`.

Where a tangency ends inside the boxes, the branch ends there if the surfaces part beyond, and is
`singular` if they cross: two transversal curves start from that point
(`brep2b_pr13_tangency_parting.md`).

### 5. Isolated contacts

A start where the march stops at once, the normals parallel, is a contact point. It is an
isolated contact when the difference of the second fundamental forms is definite there: the
surfaces touch without crossing, as a sphere on a plane or in a bowl. At a pole the forms are
taken next to it. Otherwise the point is singular.

### 6. Borders

A curve that runs along the side of a surface, or only touches it, needs care: a point predicted
one rounding error beyond a bound is corrected, not rejected, and a landing where the curve only
touches a bound is put on the contact, the extreme of the parameter along the curve
(`brep2b_pr09_marching_along_borders.md`, `brep2b_pr10_tangent_landing.md`).

### 7. Curves

The points of a branch become three cubic B-splines, one in space and one in the parameters of
each surface, interpolated on the same chord-length parameter. Points are added until the three
agree within half the tolerance.

## Caps

| Cap | Value | Effect |
|---|---|---|
| pairs of pieces examined | `max_pairs`, 200 000 | `complete` false |
| steps of a branch | 100 000 | `complete` false |
| branch points passed on a branch | 64 | the branch stops |
| smallest pairs halved | 1000 `tol`, or 1e-4 of the size | a smaller loop without a start can be missed |
| largest step | a tenth of the smallest diagonal of the boxes | — |
| smallest step | 10 `tol` | — |

## Known limits

- **Seams.** A periodic parameter is not unwrapped; curves are cut at the seams, by the closed
  forms as by the marching.
- **A tangency followed by two crossing curves** stays `singular`.
- **A degenerate contact**, where the difference of the second fundamental forms is neither
  definite nor of rank 1, stays `singular`.
- **Missing closed forms**: parabolas, hyperbolas, skew cylinders, an oblique cut of a torus.
- **Circles on a plane** have a fitted pcurve, not an exact one.
- **Sampled geometries** have boxes that are not proofs.
- **Fixed thresholds**, all derived from `tol` by constant factors.

The limits of the booleans built on these intersections are in the
[limits of the BREP kernel](../../brep/limits.md).

## What the tests cover

The design notes give the tests of each function with their cases: crossing, tangent and
overlapping curves in two and three dimensions; lines and conics against every primitive; every
pair of primitives with a closed form; the classical marched pairs, Steinmetz's crossed cylinders
and Viviani's curve among them, compared with their equations. No benchmark of the repository
measures the intersections; the times of [Intersections](../guide/11_intersections.md) were
measured for this documentation.
