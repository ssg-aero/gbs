# Lofting and Gordon surfaces

How gbs builds a surface through sections and through a network of curves
([Building surfaces](../guide/07_building_surfaces.md)). The functions are in `gbs/loft/` and
`gbs/bssbuild.h`.

## Lofting

Lofting, or skinning, is the subject of § 10.3 of *The NURBS Book*. The steps of `gbs::loft`:

1. **Convert.** A section that is not a B-spline is approximated by one
   ([Interpolation and approximation](interpolation_and_approximation.md)). In C++ a rational
   B-spline is kept as it is, and lofted in homogeneous coordinates into a rational surface.
2. **Make the sections compatible.** Their degrees are raised to the highest one, their bounds
   mapped to a common interval, and each receives the knots of the others by knot insertion. None
   of these changes their shape. The sections then have the same knots and the same number of
   poles: their poles of the same rank form columns.
3. **Give each section a parameter v.** Unless imposed, by the chord lengths averaged over the
   columns (equation 10.8 of the book): each column of poles gives the sections parameters from
   the distances between its poles, brought to [0, 1], and the columns are averaged. A column
   whose poles all coincide (the apex of a cone, a section reduced to a point) says nothing and
   is left out; if all are so, the parameters are even.
4. **Choose the knots along v.** By averaging the parameters (equation 9.8), for the degree asked,
   lowered to the number of sections less one if there are too few.
5. **Interpolate each column.** The poles of the surface along v are those of the curve through
   the poles of a column, at the parameters v. All the columns share one collocation matrix: it
   is factorized once, with partial pivoting, and solved for all of them together.

The result holds each section as its curve of constant v, exactly for the sections that were
B-splines.

**Cost of step 2.** Each section brings its knots to all the others. Sections interpolated
through points with their own parameters have different knots, and the surface gets them all:
four sections of 6 poles give a surface of 17 poles along u in
[Getting started](../guide/01_getting_started.md). Sections built on the same knots, as the
copies of a profile, add none.

**Imposed parameters.** With `loft(sections, v, q)` steps 3 is skipped. A second form also takes
the knots along v (`loftbs(sections, v, flat_v, q)` in Python), for two lofts that must match
along a common side.

### Pieces

`loft_pieces` lofts contours that are cut in pieces, piece by piece, with the same parameters v
for all: the surfaces of two consecutive pieces then share their common side exactly. The BREP
kernel uses it to skin closed contours into faces that meet along edges.

### With a spine

In C++, `loft(sections, spine)` adds a guide curve that crosses every section. Each column of
poles is then interpolated with a tangent too, taken from the spine where it meets the section:
a Hermite interpolation along v, with the knots averaged on the doubled parameters. The foot of
each section on the spine is found by a closest-point search between the two curves. Its test
draws the surface without checking it; the function is to be taken as experimental.

`loft_approx(sections, spine, ...)` fits the columns in the least-squares sense instead, for many
sections and fewer rows of poles; the spine then only places the sections along v.

## Gordon surfaces

A Gordon surface interpolates two families of curves that cross (the book, § 10.5.1, in the audit
`bench/NURBS_AUDIT.md` of the repository). The steps of `gbs::gordon`:

1. **Find the crossings.** The parameter of each crossing is found by a closest-point search
   between curves: the curves of the second family against the first curve of the first family,
   and conversely. These parameters are then taken for all the curves of a family. Every crossing
   is evaluated on its two curves at these parameters; if the two points are farther apart than
   the tolerance, the network is refused. That check is what demands the same parameters at the
   crossings on all the curves of a family.
2. **Loft each family** at the parameters of its crossings: $L_u$ through the curves along u,
   $L_v$ through the curves along v, with its two parameters exchanged afterwards.
3. **Interpolate the crossings** by a surface $T$ on the same parameters and knots.
4. **Bring the three surfaces to the same degrees and knots**, by degree elevation and knot
   insertion.
5. **Combine the poles**: the Gordon surface is $L_u + L_v - T$, pole by pole.

The crossing point kept for $T$ is the middle of the two evaluations.

The degree along a direction is that of the curves, capped by the number of curves across less
one for the lofting, then raised back.

## Notebooks

Two notebooks of the repository build these surfaces by hand, step by step, with their plots:
[`loft.ipynb`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/theory/loft.ipynb) and
[`gordon.ipynb`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/theory/gordon.ipynb).
They are older than `gbs.loft` and `gbs.gordonbs`, which they do not call, and are kept without
their outputs; they need PyVista and Jupyter.

## Known limits

- The sections are not oriented nor aligned: their directions and their starting points are those
  given.
- No tangent or curvature condition across the first and last sections of a loft.
- A Gordon network must already have compatible parameters; gbs does not reparametrize it.
- Gordon surfaces are for polynomial B-spline curves.
- From the same audit: no swung surface (§ 10.2), no swept surface (§ 10.4) and no Coons surface
  (§ 10.5.2) of the book.
