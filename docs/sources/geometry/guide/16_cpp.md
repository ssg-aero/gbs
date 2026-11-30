# Using the C++ API

gbs is a set of C++23 headers; the Python module binds a part of them, in double precision. This
chapter shows the C++ side of the geometry: the headers, the templates, and what exists in C++
only.

```{image} ../images/cx_delaunay.png
:alt: A ring between two polygons, a hole in its middle, triangulated: the two boundaries in red, the triangles in blue
```

Every example of this chapter comes from the files of
[`docs/sources/geometry/examples/cpp`](https://github.com/ssg-aero/gbs/tree/master/docs/sources/geometry/examples/cpp),
which the test target `tests_doc_geometry_examples` compiles and runs. Each example is a
[doctest](https://github.com/doctest/doctest) test case: a `CHECK` states a result, and the test
fails if it does not hold.

## Setting up

The requirements, the installation and the CMake project are those of the whole library, given in
[Using the C++ API](../../brep/guide/12_cpp.md) of the BREP guide. In short:

```cmake
find_package(GBS REQUIRED)
target_link_libraries(my_app PRIVATE GBS::gbs)   # header-only: carries the include folders
```

`GBS::gbs` brings Eigen and Boost (headers), and TBB on Linux and macOS. A C++23 compiler and
CMake 3.28 or later are needed.

## Headers

Include the headers of what you use; each includes what it needs.

| Header | Holds |
|---|---|
| `gbs/bscurve.h`, `gbs/bssurf.h` | the classes of curves and surfaces |
| `gbs/curveline.h`, `curvecircle.h`, `curvetrimmed.h`, `curvecomposite.h`, `curveextended.h`, `curveReversed.h`, `curvereparametrized.h`, `curveoffset.h`, `curveonsurface.h` | the other curves |
| `gbs/surfaceofrevolution.h`, `gbs/offsets.h` | surfaces of revolution, offset surfaces |
| `gbs/bselementary.h`, `gbs/primitives.h` | exact NURBS of conics and elementary surfaces; analytic primitives |
| `gbs/bscinterp.h`, `gbs/bssinterp.h`, `gbs/bscapprox.h`, `gbs/bssapprox.h` | interpolation and approximation |
| `gbs/bscbuild.h`, `gbs/bssbuild.h`, `gbs/loft/loftCurves.h`, `gbs/nsided.h`, `gbs/movingframe.h` | constructions: circles, lofts, Gordon surfaces, n-sided filling, moving frames |
| `gbs/bsctools.h`, `gbs/bsstools.h`, `gbs/bssjoin.h`, `gbs/bscshaping.h`, `gbs/bssshaping.h` | joining, extending, shaping |
| `gbs/bscanalysis.h`, `gbs/bssanalysis.h` | lengths, discretizations, curvature, areas |
| `gbs/extrema.h`, `gbs/minimize.h` | closest points; minimization without derivatives |
| `gbs/intersect/curves.h`, `curve_surface.h`, `surface_surface.h` | intersections |
| `gbs/transform.h` | transformations |
| `gbs-mesh/tfi.h`, `smoothing.h`, `cdt.h` | structured grids, smoothing, Delaunay triangulation |
| `gbs-io/tojson.h`, `fromjson.h`, `json.h`, `iges.h` | JSON and IGES |

Everything is in the namespace `gbs`. The files `gbs/*.ixx` (basis functions, knots, vector
operations) are plain headers despite their extension, included by the others.

## Templates

Every class and function is a template on the floating-point type `T`, and most on the dimension
`dim`. A point is a `std::array<T, dim>`, named `point<T, dim>`; a list of points is a
`points_vector<T, dim>`.

```{literalinclude} ../examples/cpp/curves.cpp
:language: cpp
:start-after: "// [template]"
:end-before: "// [/template]"
:dedent: 4
```

```{literalinclude} ../examples/cpp/curves.cpp
:language: cpp
:start-after: "// [precision]"
:end-before: "// [/precision]"
:dedent: 4
```

Aliases name the common cases: `BSCurve3d_d` is `BSCurve<double, 3>`, `BSSurface3d_f` is
`BSSurface<float, 3>`, and so on ([Classes and types](../concepts/classes_and_types.md)).

The tests of the library run in `float` and in `double`. Tolerances are templates too, with
values that follow the precision: `knot_eps<float>` is 1.2e-5.

Errors are exceptions of the standard library
([Errors and execution](../concepts/errors_and_execution.md)).

## Evaluating in one pass, and in bulk

```{literalinclude} ../examples/cpp/curves.cpp
:language: cpp
:start-after: "// [derivatives]"
:end-before: "// [/derivatives]"
:dedent: 4
```

`derivatives(u, n, out)` fills the derivatives of orders 0 to n from a single evaluation of the
basis functions; `Surface::derivatives(u, v, nu, nv, out)` does the same for the partial
derivatives. `values` evaluates at many parameters, in parallel from 1000 of them where the
standard library provides parallel execution: with libstdc++ and TBB on Linux, with MSVC, not
with the libc++ of macOS.

## Curves that Python does not have

```{literalinclude} ../examples/cpp/curves.cpp
:language: cpp
:start-after: "// [composite]"
:end-before: "// [/composite]"
:dedent: 4
```

`CurveComposite` puts curves end to end as one curve, without converting them: its parameter runs
over the first, then over the second. It holds its curves by shared pointers. A parameter rounded
under its start is asked of the first curve, one past its end of the last curve, never of a curve
outside its list; a curve throws for a parameter outside its own bounds. Each curve must have
increasing bounds.

```{literalinclude} ../examples/cpp/curves.cpp
:language: cpp
:start-after: "// [extrapolated]"
:end-before: "// [/extrapolated]"
:dedent: 4
```

`extrapolated(curve, {before, after})` continues a B-spline past its ends by the polynomials it
already has: no knot is inserted, no pole added, and the curve is unchanged between its old
bounds.

## Many curves at once

```{literalinclude} ../examples/cpp/curves.cpp
:language: cpp
:start-after: "// [batch]"
:end-before: "// [/batch]"
:dedent: 4
```

Given a vector of sets of points, `interpolate` and `approx` build the curves in parallel, from 8
of them, and return the same curves as one by one, bit for bit. An exception thrown for one of
the sets is caught and thrown again once the batch is over.

## Curvature

```{literalinclude} ../examples/cpp/analysis.cpp
:language: cpp
:start-after: "// [curvature]"
:end-before: "// [/curvature]"
:dedent: 4
```

```{literalinclude} ../examples/cpp/analysis.cpp
:language: cpp
:start-after: "// [comb]"
:end-before: "// [/comb]"
:dedent: 4
```

`curvature_comb` computes a curvature comb for a curve of the plane, or for a chain of curves
with one scale for all: the teeth are along the normal, of length proportional to the square root
of the curvature so that gentle parts stay visible next to tight ones, the longest being of the
length given. Teeth turned to the other side mark an inversion of the curvature. gbs computes the
comb and does not draw it.

## The area inside closed curves

```{literalinclude} ../examples/cpp/analysis.cpp
:language: cpp
:start-after: "// [area]"
:end-before: "// [/area]"
:dedent: 4
```

`area_properties` integrates along a closed curve of the plane, or along a chain of curves given
in their order: the signed area, positive for a counter-clockwise run, and the centroid. The
chain must not cross itself.

## Frames along a path

```{literalinclude} ../examples/cpp/analysis.cpp
:language: cpp
:start-after: "// [frames]"
:end-before: "// [/frames]"
:dedent: 4
```

A `MovingFrame` gives, at each parameter of a curve of space, a frame whose z is the tangent of
the curve: what a profile needs to be swept along a path. Three laws:

| Law | The frame |
|---|---|
| `FrameLaw::RotationMinimizing` | turns as little as possible about the tangent; defined everywhere |
| `FrameLaw::Frenet` | follows the principal normal; not defined where the curvature vanishes, and flips where it changes side |
| `FrameLaw::FixedBinormal` | keeps its y as close as possible to a given direction |

The construction throws where the law is not defined along the path. The BREP kernel sweeps
profiles into solids with these frames ([Sweeps](../../brep/guide/05_sweeps.md)).

## A minimum without derivatives

```{literalinclude} ../examples/cpp/analysis.cpp
:language: cpp
:start-after: "// [minimize]"
:end-before: "// [/minimize]"
:dedent: 4
```

`nelder_mead` minimizes a function of a few variables in a box by the simplex method. The number
of variables is that of the arrays, known at compile time. It finds a local minimum; the result
says whether it converged.

## A constrained Delaunay triangulation

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [delaunay]"
:end-before: "// [/delaunay]"
:dedent: 4
```

The four steps are always the same: insert the points, each `insert` returning an index;
constrain the edges that must stay; remove what lies outside the boundaries; read the triangles.
The triangulation of the figure at the top of this chapter is the one of this example.

A constrained edge that would cross another throws. After `remove_outside` no point can be
inserted. [How the meshing works](../algorithms/meshing.md) gives the algorithm and its cost.

## JSON files

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [json]"
:end-before: "// [/json]"
:dedent: 4
```

`make_json` writes the description of a curve or a surface into a RapidJSON document;
`write_js_doc` writes the document to a file, whole or not at all; `parse_file` reads one, with
every number exact; `make_bscurve`, `make_bssurface`, `make_curve` and `make_surface` build the
objects back. A syntax error throws a `JsonError` that gives the line and the column.

## C++20 modules and precompiled headers

Two build options exist, both off by default:

- `GBS_USE_MODULES` builds four C++20 modules (`vecop`, `math`, `basis_functions`,
  `knots_functions`) from the same sources. It is not available on macOS, is not built by the
  continuous integration, and the audit of the repository (`bench/COMPILE_AUDIT.md`) advises
  against moving to it: a cold build was a third slower with modules than with headers. Use the
  headers.
- `GBS_USE_PCH` precompiles the base headers for the tests of gbs itself (15 % less compile time
  in the same audit). It is not meant for client code.

## The bridge to OpenCascade

The folder `gbs-occt/` converts gbs curves and surfaces to the objects of OpenCascade, for
programs that use both. It is built with the option `GBS_USE_OCCT_UTILS` (off by default), for
OpenCascade 7 and 8, and its namespace is `occt_utils`:

```cpp
#include <gbs-occt/curvesbuild.h>

auto curve = gbs::BSCurve3d_d(poles, knots, degree);
auto point = occt_utils::point(curve.value(u));         // a gp_Pnt

auto occt_curve = occt_utils::BSplineCurve(curve);      // a handle to a Geom_BSplineCurve
auto same_point = occt_curve->Value(u);
```

These lines are those of the test `tests_bscurve.ctor` of
`gbs-occt/tests/tests_curvesbuild.cpp`, which compares the two libraries point by point; the
continuous integration runs it on Linux with OpenCascade 7 and 8. It is the one example of this
guide that the documentation tests do not compile themselves.

- `occt_utils::BSplineCurve(curve)` and `NURBSplineCurve(curve)` return a `Geom_BSplineCurve` (or
  its 2D counterpart) from a polynomial or a rational B-spline curve;
  `occt_utils::BSplineSurface(surface)` a `Geom_BSplineSurface`.
- The conversion goes one way only, from gbs to OpenCascade. Rational surfaces are not converted.
- It has no Python binding.
- It also wraps a few algorithms of OpenCascade (closest points, lengths, a loft), which the tests
  of gbs use as references.

gbs does not need OpenCascade: nothing else in the library depends on this folder.

## CUDA

The folder `gbs-cuda/` and two files of `gbs-mesh/` are the start of a port to GPU, dating from
2022 and 2023: one recursive basis function in single precision, and mesh structures without
functions. They are built only with the option `GBS_USE_CUDA`, are not installed, and are not
built by the continuous integration. Nothing in the library uses them; take them as an
experiment that stopped.
