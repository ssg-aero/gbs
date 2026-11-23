# C++ reference

The API of the geometry in C++, by theme, from the comments of the headers. Everything is in the
namespace `gbs` (intersections in `gbs::intersect`, exact predicates in
`gbs::robust_predicates`) and templated on the floating-point type `T` and, for curves, surfaces
and points, on the dimension `dim`; the helpers of the namespaces `detail` and `*_detail` are
left out. The Python names are listed in the [Python reference](python.md); what differs between
the two is in [Using the C++ API](../guide/16_cpp.md).

The headers are documented unevenly: the recent ones (intersections, closest points, meshing,
files) have a comment on every function, the older ones often have the signature only. The pages
of the guide and of [How it works](../index.md) say what the signatures do not.

```{toctree}
:maxdepth: 1

cpp_basis
cpp_curves
cpp_surfaces
cpp_construction
cpp_analysis
cpp_intersections
cpp_mesh
cpp_files
```

## What has no Python binding

Each chapter of the guide ends with what exists in C++ only:

| Theme | Chapter |
|---|---|
| Curves | [Curves](../guide/02_curves.md#in-c-only) |
| Surfaces | [Surfaces](../guide/03_surfaces.md#in-c-only) |
| Interpolation | [Interpolation](../guide/05_interpolation.md#in-c-only) |
| Approximation | [Approximation](../guide/06_approximation.md#in-c-only) |
| Lofting, Gordon surfaces | [Building surfaces](../guide/07_building_surfaces.md#in-c-only) |
| Editing, joining | [Editing and joining](../guide/08_editing_and_joining.md#in-c-only) |
| Analysis | [Analysis](../guide/09_analysis.md#in-c-only) |
| Closest points | [Closest points](../guide/10_closest_points.md#in-c-only) |
| Meshing | [Meshing](../guide/13_meshing.md#in-c-only) |
| Files | [Files](../guide/14_files.md#in-c-only) |

The constrained Delaunay triangulation, the exact predicates, the minimization without
derivatives, the frames along a curve and the single-precision instances of every template are
the largest parts without a binding. `newton_solve` of `math.ixx`, a variable template holding a
lambda that nothing calls, is left out of these pages: the parser of the documentation does not
read its declaration.
