# Getting started

This chapter goes once through the library: a curve given by its poles, a curve through points,
a few measures on it, a surface through sections, and a file to carry them to another program.
The chapters that follow take each subject again in full.

```{image} ../images/gs_loft.png
:alt: A surface shaped like half a vase, through four section curves drawn in red
```

Every line of code below comes from the script
[`getting_started.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/getting_started.py),
which the tests run.

## Installing

gbs is packaged on conda-forge. The package holds the C++ headers and the Python module `pygbs`:

```bash
conda install -c conda-forge gbs
```

From the next version, gbs comes in two packages:

| Package | Holds | For |
|---|---|---|
| `gbs` | everything: the C++ headers and libraries, `pygbs`, its rendering module (VTK), PyVista, Plotly and ipywidgets | the same as today: nothing changes for whoever installs `gbs` |
| `gbs-base` | the C++ headers and libraries, and `pygbs` without its rendering module: no VTK, no PyVista, no Jupyter | a lighter install, beside tools that conflict with VTK |

`gbs-base` is not on conda-forge yet: until it is, install `gbs`. Once it is, Plotly is optional
with it: installed beside it, it draws curves, surfaces and meshes (see [Plotting](15_plotting.md)):

```bash
conda install -c conda-forge gbs-base plotly    # from the next version
```

Without the rendering module,
the plotting functions of VTK (`gbs.plot_curves`, `gbs.make_actor`...) still exist and raise,
when called, an error that says to install `gbs`; everything else is the same.

```python
import pygbs.gbs as gbs

print(gbs.__version__)
```

Every function and class of this guide is in `gbs`, but the intersections, which are in the
sub-module `gbs.intersect`. The names of the classes end with the dimension of their points:
`BSCurve3d` is a curve of space, `BSCurve2d` a curve of the plane, `BSCurve1d` a curve whose
points are numbers. All of them work in double precision.

## A curve from its poles

A B-spline curve is given by its poles (its control points), its knots and its degree. The poles
draw a polygon that the curve follows; the knots are the parameters where its polynomial pieces
meet.

```{literalinclude} ../examples/getting_started.py
:pyobject: curve_from_poles
```

The knots are given flat here, each written as many times as it counts. They can also be given
as distinct values with their multiplicities: `gbs.BSCurve3d(poles, [0.0, 0.5, 1.0], [4, 1, 4], 3)`
is the same curve. A curve has as many flat knots as poles, plus its degree, plus one.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [evaluate]"
:end-before: "# [/evaluate]"
:dedent: 4
```

`value(u)` is the point of parameter u, and `value(u, d)` the derivative of order d. Here the
point at u = 0.5 is (2.75, 1.5, 0.75) and the first derivative there is (4.5, -3, 1.5). The curve
is defined on its bounds only: outside them, `value` raises a `ValueError`.

```{image} ../images/gs_poles.png
:alt: A red curve below its control polygon of five poles; the curve starts at the first pole and ends at the last; a yellow dot marks its point at u = 0.5
```

The curve starts at the first pole and ends at the last because the first and the last knots are
repeated four times, the degree plus one. It does not pass through the poles between.

## A curve through points

More often the points the curve must pass through are known, not its poles. `interpolate_cn`
builds the curve of a given degree through them:

```{literalinclude} ../examples/getting_started.py
:pyobject: curve_through_points
```

```{literalinclude} ../examples/getting_started.py
:start-after: "# [interpolate]"
:end-before: "# [/interpolate]"
:dedent: 4
```

The curve has as many poles as there are points. The last argument chooses the parameter given to
each point: with `CHORD_LENGTH`, the parameters are spaced like the distances between the points.
The chapter on interpolation compares the three choices and shows how to impose tangents.

## Measuring

```{literalinclude} ../examples/getting_started.py
:start-after: "# [measure]"
:end-before: "# [/measure]"
:dedent: 4
```

`length` gives the length of the curve, 8.388191 here. `extrema_curve_point` gives the point of the
curve nearest to a point of space, by its parameter and its distance: 1.190860 at u = 0.4168. The
segment from the point to the curve is normal to the curve there.

```{image} ../images/gs_through.png
:alt: A red curve through six blue points; a yellow segment joins a point off the curve to the nearest point of the curve
```

## A surface through sections

A surface can be built the same way from curves. Four sections are drawn at four heights, each
through 9 points:

```{literalinclude} ../examples/getting_started.py
:pyobject: section
```

```{literalinclude} ../examples/getting_started.py
:pyobject: lofted_surface
```

`loft` returns a B-spline surface that holds every section: each is a curve of constant v of the
surface, the first at v = 0 and the last at v = 1.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [surface]"
:end-before: "# [/surface]"
:dedent: 4
```

A surface has two parameters, u along the sections and v across them, and its bounds are given as
(u1, u2, v1, v2). `value(u, v)` is a point; `value(u, v, du, dv)` a partial derivative;
`normal_direction` the unit normal. The surface is cubic in both directions. It has 4 rows of
poles across the sections, one per section, and 17 poles along them: the four sections do not have
the same knots, and the surface needs the knots of all of them.

## Writing files

```{literalinclude} ../examples/getting_started.py
:start-after: "# [files]"
:end-before: "# [/files]"
:dedent: 4
```

`IgesWriter` writes curves and surfaces to an IGES file, which other CAD programs read. `repr` of
a curve or a surface gives its description as JSON text: its type, degree, knots, multiplicities
and poles.

Solids, and the STEP files that carry them, belong to the [BREP kernel](../../brep/index.md).
