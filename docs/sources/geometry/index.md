# Curves and surfaces

gbs is a library of B-spline and NURBS curves and surfaces. It is header-only C++23, templated on
the floating-point type and on the dimension of the space, and has Python bindings in the module
`pygbs`. This part of the documentation covers the geometry: everything but the
[BREP kernel](../brep/index.md), which builds solids on top of it.

- B-spline and rational B-spline curves and surfaces of dimension 1, 2 and 3, evaluated with
  their derivatives, and edited: knots inserted and removed, degree raised, curves trimmed and
  reversed;
- lines, circles, ellipses and the elementary surfaces (plane, cylinder, cone, sphere, torus), as
  analytic primitives and as exact NURBS;
- curves and surfaces built through points or near them: interpolation, approximation, lofting
  through sections, Gordon surfaces through a network of curves;
- curves joined, extended and reshaped; curves and surfaces offset;
- lengths, curvilinear abscissas, normals, discretizations;
- closest points, and intersections of curves and surfaces;
- structured meshes of a patch bounded by curves, and constrained Delaunay triangulations;
- JSON and IGES files, and plots with PyVista, Plotly and VTK.

This guide shows the Python API first: `import pygbs.gbs as gbs`. The C++ API has the same
functions in the namespace `gbs`; what exists in C++ only is said where it comes up.

The quality aimed at is that of the kernels of CATIA and SolidWorks. OpenCascade serves as a point
of comparison, not as the reference: where gbs does no better than OpenCascade, the documentation
says so and counts it below the target.

*The NURBS Book* (L. Piegl and W. Tiller, 2nd edition) is the reference of the project: the
pages on algorithms name its algorithms by their numbers ([Bibliography](bibliography.md)).

## User guide

```{toctree}
:maxdepth: 2

guide/01_getting_started
guide/02_curves
guide/03_surfaces
guide/04_conics_and_primitives
guide/05_interpolation
guide/06_approximation
guide/07_building_surfaces
guide/08_editing_and_joining
guide/09_analysis
guide/10_closest_points
guide/11_intersections
guide/12_transformations
guide/13_meshing
guide/14_files
guide/15_plotting
guide/16_cpp
```

## Concepts

```{toctree}
:maxdepth: 1

concepts/basis_and_knots
concepts/rational
concepts/parametrization
concepts/classes_and_types
concepts/tolerances
concepts/errors_and_execution
```

## How it works

```{toctree}
:maxdepth: 1

algorithms/evaluation_and_knots
algorithms/interpolation_and_approximation
algorithms/lofting_and_gordon
algorithms/offsets
algorithms/closest_points
algorithms/intersections
algorithms/meshing
algorithms/export
```

## Performance, limits and reference

```{toctree}
:maxdepth: 1

performance
limits
bibliography
reference/cpp
reference/python
```

The examples of every chapter are scripts in `docs/sources/geometry/examples`. They are run by the
Python tests, which check every result the chapters state, and they render the figures of the
guide:

```bash
python docs/sources/geometry/examples/render_all.py
```
