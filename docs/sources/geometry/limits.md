# Known limits

This page gathers the limits of the geometry of gbs, theme by theme. Each chapter of the guide
and each page of [How it works](index.md#how-it-works) gives the limits of its own subject in more
detail. The limits of the BREP kernel have [their own page](../brep/limits.md).

The quality aimed at is that of the kernels of CATIA and SolidWorks; OpenCascade is a point of
comparison, not the reference. Each limit has one of these statuses:

| Status | Meaning |
|---|---|
| **Defect** | The result is wrong, or an error is not reported. Found while writing this documentation, by running the examples; to be fixed in the code. |
| **Below target** | CATIA or SolidWorks do better, or the limit would not be accepted there. |
| **Below OCCT** | A case measured where OpenCascade does better. It is below the target too. |
| **By design** | A choice, with its reason; it may be revisited. |
| **Python** | The C++ API has it; the Python bindings do not expose it, or expose it differently. |

The sources are the headers, the pages of this guide where a behaviour was measured by an example
script, and the design notes of `docs/sources/design/` (in French, on
[GitHub](https://github.com/ssg-aero/gbs/tree/master/docs/sources/design)).

## Defects

These are wrong results. Each was reproduced by running the library; the documentation avoids the
function concerned or warns where it shows it.

All of them are fixed after this version, by pull request #247, merged into master on 24 November
2026: each line starts with what the correction gives, then what this version does. The example
scripts check the one or the other, according to the module they run on.

| Defect | Where | Shown in |
|---|---|---|
| Fixed after this version: the degrees 13 and 14 are exact to 4e-15. In this version: raising the degree of a curve to 13 or more gives a wrong curve, without an error (a factorial held in an `int` overflows). Degree 12 is exact to 2e-15; degree 13 is off by 13.7 on the curve of the guide. | `gbs/knotsfunctions.ixx` (`increase_bezier_degree`), `gbs/math.ixx` (`factorial`) | [Evaluation and knots](algorithms/evaluation_and_knots.md) |
| Fixed after this version: the loft of the arcs of radius 1000 is within 1.2e-4. In this version: a loft whose sections have parameters running over thousands is wrong: off by 521 on arcs of radius 1000. Any section that `loft` converts on a large model is parametrized that way. | `gbs/bsctools.h` (`unify_knots`), `gbs/gbsconstants.h` (`knot_eps`, absolute) | [Building surfaces](guide/07_building_surfaces.md) |
| Fixed after this version: the curve is moved to the values given. In this version: `moved_to_constraints` of a curve moves the curve by the value given instead of to it. | `gbs/bscshaping.h` | [Editing and joining](guide/08_editing_and_joining.md) |
| Fixed after this version: the second derivative is right. In this version: the second derivative of a `CurveOnSurface` is wrong. | `gbs/curveonsurface.h` | [Curves](guide/02_curves.md) |
| Fixed after this version: `pole(i, j)` is the pole i along u, j along v, each index checked against its own range. In this version: `BSSurface::pole(i, j)` takes its indices in the order (v, u), against its documentation. | `gbs/bssurf.h` | [Parametrization](concepts/parametrization.md) |
| Fixed after this version: `join(c1, c2, tol=...)` raises a `ValueError` when the ends are farther apart than `tol`; without `tol`, as before. In this version: `gbs.join(c1, c2)` joins curves that do not touch by averaging their ends, without an error. | `gbs/bsctools.h` | [Editing and joining](guide/08_editing_and_joining.md) |
| Fixed after this version: it raises a `ValueError`. In this version: `gbs.length` of a curve with infinite bounds returns a meaningless number, or infinity, instead of raising. | `gbs/bscanalysis.h` | [Analysis](guide/09_analysis.md) |
| Fixed after this version: they return the extreme over the whole curve. In this version: `gbs.max_coordinate` and `gbs.min_coordinate` do not return the extreme of the coordinate. | `gbs/extrema.h` | [Analysis](guide/09_analysis.md) |
| Fixed after this version: it returns the surface with its strip. In this version: `gbs.extended(surface, ...)` returns the added strip, not the extended surface. | `python/gbsBindSurfaceTools.h` | [Editing and joining](guide/08_editing_and_joining.md) |
| Fixed after this version: they return the result, and so does `gbs.move_to_constraints_delta`; the list given still does not change. In this version: `gbs.project_points`, `gbs.move_to_constraints_delta`, `gbs.rotate(point, ...)` and `gbs.scale(point, ...)` do nothing in Python: they change a copy. | `python/gbsbindmesh.cpp`, `python/gbsbind.cpp` | [Meshing](guide/13_meshing.md), [Transformations](guide/12_transformations.md) |
| Fixed after this version: Bessel's tangents at the two ends. In this version: `interpolate_c1` given points alone takes zero tangents at the two ends. | `gbs/bscinterp.h` | [Interpolation](guide/05_interpolation.md) |
| Fixed after this version: the alias names `BSCurve<float, 2>`. In this version: the alias `BSCurve2d_f` does not name a type. | `gbs/bscurve.h` | [Using the C++ API](guide/16_cpp.md) |
| Fixed after this version: the two ends follow Bessel's method, for any parameters. In this version: `build_3pt_tg_vec` takes the tangents of the two ends from the chords, not divided by the parameters: they are right for parameters one apart only. | `gbs/bscinterp.h` | [Interpolation](guide/05_interpolation.md) |
| Fixed after this version: the curve is approximated between `u1` and `u2`. In this version: `approx(curve, u1, u2, ...)` ignores `u1` and `u2`. | `gbs/bscapprox.h` | [Approximation](guide/06_approximation.md) |

The list is kept, with the measures, in the note
[`geometry_doc_defects.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/geometry_doc_defects.md).

## Curves and surfaces

| Limit | Status | Source |
|---|---|---|
| Knots are compared with an absolute tolerance (`knot_eps`, 2.2e-14): with parameters of a few hundreds, one rounding error exceeds it. | Below target | [Tolerances](concepts/tolerances.md) |
| No periodic B-spline: closed curves and surfaces are clamped, with a seam. | Below target | [Basis functions and knots](concepts/basis_and_knots.md) |
| A degree above 24 falls back on an evaluation of exponential cost, which no test covers. | By design | [Evaluation and knots](algorithms/evaluation_and_knots.md) |
| Degree reduction for polynomial B-splines only. | Below target | [Curves](guide/02_curves.md) |
| The functions that evaluate from raw arrays check nothing. | By design | [Errors and execution](concepts/errors_and_execution.md) |
| No parabola, no hyperbola, as a primitive or as a NURBS builder. | Below target | [Conics and primitives](guide/04_conics_and_primitives.md) |
| Two conventions for a surface of revolution, with the parameters in opposite orders; full circles on [0, 1] and arcs in radians. | By design | [Conics and primitives](guide/04_conics_and_primitives.md) |
| A reparametrized curve and a curve on a surface give two derivatives only. | Below target | [Curves](guide/02_curves.md) |
| A folded offset is detected for surfaces, by sampling, and not repaired; offset curves are not checked at all. | Below target | [Offsets](algorithms/offsets.md) |
| In Python: no composite curve, no knots inserted in one call, no derivatives in one pass; the primitives cannot be moved; everything in double precision. | Python | [Curves](guide/02_curves.md), [Classes and types](concepts/classes_and_types.md) |

## Interpolation, approximation and construction

| Limit | Status | Source |
|---|---|---|
| No closed or periodic interpolation, no end conditions by name. | Below target | [Interpolation](guide/05_interpolation.md) |
| Least squares without weights and without smoothing. | Below target | [Approximation](guide/06_approximation.md) |
| The parameters of the points are never corrected after a fit. | Below target | [Interpolation and approximation](algorithms/interpolation_and_approximation.md) |
| The refinement of an approximation can stop without meeting its tolerance, silently. | Below target | [Approximation](guide/06_approximation.md) |
| A surface fitted to scattered points needs the parameters of each point, is solved densely, and is not regularized. | Below target | [Approximation](guide/06_approximation.md) |
| The conversion of a section inside `loft` has fixed tolerances (1e-3, 1e-4, absolute) and loses the parameter of the section. | Below target | [Building surfaces](guide/07_building_surfaces.md) |
| Lofts do not orient or align their sections, and take no tangent condition across their ends. | Below target | [Lofting and Gordon surfaces](algorithms/lofting_and_gordon.md) |
| A Gordon network must already have matching parameters at its crossings. | Below target | [Building surfaces](guide/07_building_surfaces.md) |
| No swept surface, no Coons patch, no swung surface among the surfaces of geometry. | Below target | [Lofting and Gordon surfaces](algorithms/lofting_and_gordon.md) |
| The loft guided by a spine has a test that checks nothing. | Below target | [Building surfaces](guide/07_building_surfaces.md) |
| Joining and smoothing surfaces is for polynomial surfaces that share a whole side. | Below target | [Editing and joining](guide/08_editing_and_joining.md) |
| No fairing of curves or surfaces. | Below target | [Editing and joining](guide/08_editing_and_joining.md) |
| The extensions of a curve reach the length asked approximately (55 % for a half). | Below target | [Editing and joining](guide/08_editing_and_joining.md) |
| In Python: lofts of rational sections are approximated; no loft with a spine; Gordon surfaces for polynomial curves only; `refine_approx` and the batches are not bound. | Python | [Building surfaces](guide/07_building_surfaces.md) |

## Analysis, closest points and intersections

| Limit | Status | Source |
|---|---|---|
| No area, curvature or geodesic for surfaces. | Below target | [Analysis](guide/09_analysis.md) |
| The functions on the arc length rest on an interpolation, to about 1e-4 of the length by default. | Below target | [Analysis](guide/09_analysis.md) |
| A closest-point search returns one point, even where several are at the same distance; no function returns all the local minima. | Below target | [Closest points](guide/10_closest_points.md) |
| A global search gives up after 100 000 pieces and returns the best point found, without a flag. | Below target | [Closest points](algorithms/closest_points.md) |
| The global minimum is certain for B-splines only, up to a flat piece holding two minima; other geometries are boxed from samples. | By design | [Closest points](algorithms/closest_points.md) |
| No closest points of two surfaces. | Below target | [Closest points](guide/10_closest_points.md) |
| No closed form of the intersection for parabolas, hyperbolas, skew cylinders, an oblique cut of a torus. | Below target | [Intersections](algorithms/intersections.md) |
| Intersection curves are cut at the seams of periodic surfaces. | Below target | [Intersections](guide/11_intersections.md) |
| A tangency followed by two crossing curves, and a degenerate contact, are reported `singular` and not resolved. | Below target | [Intersections](algorithms/intersections.md) |
| A loop of intersection smaller than a thousand tolerances can be missed. | Below target | [Intersections](algorithms/intersections.md) |
| The thresholds of the intersections are derived from the tolerance by fixed factors. | By design | [Intersections](algorithms/intersections.md) |
| In Python: the curvature, the curvature comb and the area of a closed curve are not bound; the searches run on whole bounds only. | Python | [Analysis](guide/09_analysis.md), [Closest points](guide/10_closest_points.md) |

## Meshing, files and plotting

| Limit | Status | Source |
|---|---|---|
| Structured grids of one patch with four sides; no multi-block, no unstructured quadrilaterals, no volume mesh. | Below target | [Meshing](guide/13_meshing.md) |
| The transfinite interpolation can fold, and nothing checks it; the smoother has no control of the spacing. | Below target | [Meshing](guide/13_meshing.md) |
| A grid on a surface is near the surface, not on it. | Below target | [Meshing](guide/13_meshing.md) |
| The Delaunay triangulation is of the plane; the insertion is not sorted, and a million points in random order take 42 s. | Below target | [Meshing](algorithms/meshing.md) |
| A constrained edge that crosses another is refused, not split. | Below target | [Meshing](algorithms/meshing.md) |
| JSON writes more types than it reads; a type without a description is written as `null`. | Below target | [Files](guide/14_files.md) |
| No IGES reader; no STEP file of curves and surfaces alone. | Below target | [Files](guide/14_files.md) |
| `IgesWriter.add_geometry` does not remove the knot spans that other programs reject. | Below target | [Files](guide/14_files.md) |
| No test compares a picture; the Plotly helper and the curve editor are covered by no test of the library. | Below target | [Plotting](guide/15_plotting.md) |
| In Python: no law of refinement along a curve, no Delaunay triangulation, no JSON reader; `import pygbs` needs `ipywidgets`. | Python | [Meshing](guide/13_meshing.md), [Files](guide/14_files.md), [Plotting](guide/15_plotting.md) |

## Performance

| Limit | Status | Source |
|---|---|---|
| Degree elevation is 2.9 times slower than OpenCascade (Apple M5 Max). | Below OCCT | [Performance](performance.md) |
| Interpolation is 15 to 30 % slower than OpenCascade on the same machine; the repository reports it 10 % faster on Linux. | Below OCCT | [Performance](performance.md) |
| Evaluating many points from Python is about twice slower than SciPy. | Below target | [Performance](performance.md) |
| No parallel execution on macOS. | By design | [Errors and execution](concepts/errors_and_execution.md) |
| No benchmark for the intersections, the lofts, the grids or the files. | Below target | [Performance](performance.md) |

## Names

The public names carry misspellings and near-duplicates that the documentation follows as they
are: `extention_to_point` beside `extended_to_point`, `build_derivate` beside `derivative_curve`,
`abs_curv` for the curvilinear abscissa, `eval_value_decasteljau` for an evaluation that is not de
Casteljau's, `loftbs` and `gordonbs` beside `loft`, three functions named `join`, `ksi` and `eth`
for ξ and η. In C++ and in Python alike, a name that changes breaks its users; none has been
renamed for this documentation.

## Optional parts

| Part | State |
|---|---|
| The bridge to OpenCascade (`gbs-occt/`) | One way, from gbs to OpenCascade; no rational surface; no Python binding ([Using the C++ API](guide/16_cpp.md)) |
| C++20 modules | Not on macOS, not built by the continuous integration, advised against by the audit of the repository |
| CUDA (`gbs-cuda/`) | An experiment that stopped; not installed |
| The older half-edge mesher (`inc/topology/`) | Compiled and tested, superseded by `gbs-mesh/cdt.h`, used only for its exact predicates |
