# Bibliography

The references that the code of gbs, its release notes and its design notes cite for the
geometry, and where each is used. Nothing is listed here that the sources do not name; where they
give a name without a full reference, so does this page.

## The NURBS Book

L. Piegl and W. Tiller, *The NURBS Book*, 2nd edition, is the reference of the project. The algorithms are cited by their numbers in the book.

| Algorithm, section or equation | Subject | In gbs | Cited in |
|---|---|---|---|
| A2.1 FindSpan | the span of a parameter | `find_span` | `gbs/basisfunctions.ixx` |
| A2.2 BasisFuns | the basis functions that are not zero | `basis_funcs` | `gbs/basisfunctions.ixx` |
| A2.3 DersBasisFuns | the same with their derivatives | `ders_basis_funs` | `gbs/basisfunctions.ixx` |
| Equation 2.5 | the recurrence of the basis functions | `basis_function` | audit |
| A3.1, A3.2 | a point and the derivatives of a curve | `eval_value_decasteljau`, `eval_ders_decasteljau` | audit |
| A3.3 CurveDerivCpts | the derivative of a curve as a curve | `derivative_curve` | `gbs/bscanalysis.h` |
| A3.5, A3.6 | a point and the derivatives of a surface | `eval_value_decasteljau`, `eval_ders_decasteljau` | audit |
| A4.2 RatCurveDerivs | the derivatives of a rational curve | `eval_rational_ders` | `gbs/basisfunctions.ixx` |
| A4.4 RatSurfaceDerivs | the derivatives of a rational surface | `eval_rational_ders` | `gbs/basisfunctions.ixx`, `gbs/bssurf.h` |
| § 4.5 | the derivatives of a quotient | the offset surfaces | `gbs/offsets.h` |
| A5.1, A5.2 | knot insertion, curve and surface | `insert_knots`, `insertKnotU` | audit |
| A5.6, A5.7 | the Bézier pieces of a curve and of a surface | `bezier_poles`, `SurfacePieces` | `gbs/bscurve.h`, `gbs/intersect/surface_pieces.h` |
| A5.8 RemoveCurveKnot | knot removal | `remove_knot`, the smooth joining, the knot cleanup | `gbs/knotsfunctions.ixx`, `gbs/bssjoin.h`, `gbs-io/knot_cleanup.h` |
| A5.9, A5.10, equation 5.36 | degree elevation | `increase_degree`, `increaseDegreeU` | audit |
| A5.11, § 5.6, equations 5.41 and 5.42 | degree reduction | `reduce_degree` | `gbs/knotsfunctions.ixx`, `gbs/bscurve.h` |
| § 7.5 | arcs of conics as rational curves | `build_ellipse_arc`, `build_circle_arc` | `gbs/bselementary.h` |
| p. 365 (A9.1 in the audit) | global interpolation of a curve | `interpolate` | `gbs/bscinterp.h` |
| p. 386 | Bessel's tangents | `build_3pt_tg_vec` | `gbs/bscinterp.h` |
| Equations 9.5, 9.6 | chord-length and centripetal parameters | `curve_parametrization` | audit |
| Equation 9.8 | knots by averaging | `build_simple_mult_flat_knots` | `gbs/knotsfunctions.ixx` |
| A9.4 | interpolation of a surface through a grid | `interpolate` | audit |
| A9.6, equations 9.63 to 9.67 | global least squares | `approx` | `gbs/bscapprox.h` |
| § 10.3, equation 10.8 | skinned surfaces | `loft` | `gbs/loft/` |
| § 10.5.1 | Gordon surfaces | `gordon` | audit |

"Audit" stands for `bench/NURBS_AUDIT.md` of the repository, a review of the code against the
book: the code itself does not name these numbers. The same audit lists what gbs does not
implement: A2.4, A2.5, A3.4, weighted least squares, and the swung, swept and Coons surfaces of
§ 10.2, § 10.4 and § 10.5.2.

## Offsets

- R. T. Farouki and C. A. Neff, *Analytic properties of plane offset curves*, Computer Aided
  Geometric Design 7, 1990. Cited in `gbs/curveoffset.h`.
- T. Maekawa, *An overview of offset curves and surfaces*, Computer-Aided Design 31(3), 1999.
  Cited in `gbs/curveoffset.h` and `gbs/offsets.h`.

## Frames along a curve

- Wang, Jüttler, Zheng and Liu, *Computation of rotation minimizing frames*, ACM
  Transactions on Graphics 27(1), 2008: the double reflection method of `MovingFrame`. Cited in
  `gbs/movingframe.h`.

## Interpolation

- de Boor: the stability of Gaussian elimination without pivoting on a totally positive
  matrix, with the condition of Schoenberg and Whitney, for the banded solver of the
  interpolation (`gbs/bscinterp.h`, `gbs/gbsconstants.h`); and de Boor's algorithm with
  Ramshaw's blossom, for `blossom` (`gbs/bsctools.h`). The sources give the names, not the
  works.

## Numerical methods

The sources name these methods without a full reference:

| Method | Used for | Cited in |
|---|---|---|
| Newton's method with the full Hessian, Gauss-Newton, Levenberg-Marquardt | the closest points | `gbs/intersect/projection.h` |
| Nelder and Mead's simplex | the minimization without derivatives | `gbs/minimize.h` |
| Brent's method | the largest curvature, the rolling ball | `gbs/bscanalysis.h` |
| TOMS 748 | the rolling ball | `gbs/bscanalysis.h` |
| Gauss-Kronrod and Gauss-Legendre quadrature | lengths, areas | `gbs/quadrature.h`, `gbs/bscanalysis.h` |
| Green's theorem | the area inside closed curves | `gbs/bscanalysis.h` |
| de Casteljau's algorithm | the halving of Bézier pieces | `gbs/intersect/curve_pieces.h` |
| Leibniz's rule | the derivatives of offsets | `gbs/curveoffset.h`, `gbs/offsets.h` |

Brent's method, TOMS 748 and the quadratures are those of the Boost.Math library, which gbs
calls.

## Meshing

| Method | Used for | Cited in |
|---|---|---|
| Bowyer and Watson's insertion | the Delaunay triangulation | `gbs-mesh/cdt.h` |
| Sloan's edge flips | the recovery of constrained edges | `gbs-mesh/cdt.h` |
| Ruppert's encroachment criterion | the refinement of a triangulation | `gbs-mesh/cdt.h` |
| Shewchuk's adaptive exact predicates | orientation and in-circle tests | `inc/topology/robustPredicates.h` |

## N-sided surfaces

`gbs/nsided.h` cites Dunavant's quadrature rules on the triangle, and a Kato surface that was
tried as a guide. The design note
[`brep6_pr02_nsided.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep6_pr02_nsided.md)
names the other surfaces considered and gives the choice.

## Standards

- ISO 10303-42 (STEP, geometric and topological representation): the placements and the
  parametrizations of the primitives and of their NURBS. Cited in `gbs/primitives.h` and
  `gbs/bselementary.h`.
- IGES: the entity numbers of the JSON descriptions and of the files written
  (`gbs-io/tojson.h`, `gbs-io/iges.h`).

## Design notes

The design notes of the repository, in French, are the sources of the pages on how things work:

| Note | Subject |
|---|---|
| [`nlopt_removal.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/nlopt_removal.md), `nlopt_pr01_extrema.md`, `nlopt_pr02_analysis.md`, `nlopt_pr03_removal.md` | closest points by Newton's method and by subdivision |
| [`nelder_mead.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/nelder_mead.md) | minimization without derivatives |
| [`brep_palier2.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier2.md), `brep2_pr01` to `brep2_pr04` | intersections of curves and surfaces |
| [`brep_palier2bis.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier2bis.md), `brep2b_pr03` to `brep2b_pr15` | branch points, poles, tangencies, borders |
| [`brep3_pr02_cdt.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_pr02_cdt.md) | constrained Delaunay triangulation |
| [`brep6_pr02_nsided.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep6_pr02_nsided.md) | n-sided filling surface |
| [`brep4_pr01ter_join_bsplines.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr01ter_join_bsplines.md) | smooth joining of B-splines |
| [`export_knot_cleanup.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/export_knot_cleanup.md) | removal of short knot spans at export |
| [`base_utilities.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/base_utilities.md) | exact JSON, atomic files, surface normals, ranges |
| [`io_obj_polygon_mesh.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/io_obj_polygon_mesh.md) | OBJ files of polygon meshes |
