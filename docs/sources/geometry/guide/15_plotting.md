# Plotting

gbs does not draw by itself, but comes with helpers for three plotting libraries, one module of
`pygbs.render` each. A module imports its library only when it is imported: choose the engine by
importing its module. `import pygbs` and `import pygbs.gbs` load none of them.

| Module | Library | For | Works off screen | Needs |
|---|---|---|---|---|
| `pygbs.render.pyvista` | PyVista | curves, surfaces and meshes in space | yes | PyVista (and so VTK) |
| `pygbs.render.plotly` | Plotly | curves of the plane, in a notebook or a web page | yes | Plotly only |
| `pygbs.render.vtk`, and `gbs.plot_curves`, `gbs.make_actor`... | VTK | a quick look in a window, VTK actors | no | the rendering module of gbs |

The package `gbs` installs all three. From the next version, the package `gbs-base` installs
gbs without the rendering module and without VTK: Plotly is then the engine to use, installed
apart (`conda install -c conda-forge gbs-base plotly`, see
[Getting started](01_getting_started.md)); `gbs-base` is not on conda-forge yet.

A module whose library is missing raises, when imported, an `ImportError` that says what to
install:

- `pygbs.render.plotly` without Plotly: install the package `plotly`;
- `pygbs.render.pyvista` without PyVista, `pygbs.render.vtk` without the rendering module:
  install the package `gbs` (and not `gbs-base`), or plot with `pygbs.render.plotly`;
- `pygbs.render.vtk` with a rendering module that cannot load VTK: the installation is broken,
  and the message gives the error of VTK.

The figures of this guide are drawn with PyVista and Matplotlib by the scripts of
`docs/sources/geometry/examples`; their helpers are in `_geometry_render.py` of that folder.

Every line of code below comes from the script
[`plotting.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/plotting.py),
which the tests run.

## PyVista

```{literalinclude} ../examples/plotting.py
:start-after: "# [pyvista]"
:end-before: "# [/pyvista]"
:dedent: 4
```

```{image} ../images/pl_vistaplot.png
:alt: A surface, a red curve above it and the control polygon of the curve, as drawn by the helpers of pygbs.render.pyvista
```

The functions that add to a plotter you make yourself are the ones to use in a script:

| Function | Adds |
|---|---|
| `add_curves_to_plotter(curves, plotter, col_lst=[], def_col="Tomato", line_width=None)` | curves, sampled where they turn |
| `add_surfaces_to_plotter(surfaces, plotter, col_lst=[], def_col="#33a1c9", nu=30, nv=30, opacity=1.0)` | surfaces, on a grid of nu × nv points |
| `add_bscurve_control_polygon(curve, plotter)` | the control polygon of a B-spline and its poles |
| `add_points(points, plotter)` | points |

They take any curve or surface: B-splines, rational or not, primitives, offsets. `col_lst` gives a
color per object, `def_col` the color of the others. Their argument `per` draws that many copies
turned about an axis, for a part with a rotational symmetry.

`plot_curves`, `plot_surfaces` and `plot_mesh` make the plotter themselves and show it; they are
meant for notebooks, with an argument `jupyter_backend`.

With `off_screen=True` nothing opens, and `screenshot` writes the picture: this is how to draw in
a script or on a server. On Linux without a display, run the script under `xvfb-run`.

## Plotly

```{literalinclude} ../examples/plotting.py
:start-after: "# [plotly]"
:end-before: "# [/plotly]"
:dedent: 4
```

`pygbs.render.plotly` is for curves of the plane, and needs neither VTK nor the rendering module
of gbs:

| Function | Returns |
|---|---|
| `plot_bs_curve_2d(curves, ctrl_pts_on=True, ...)` | a Plotly figure of one curve, a list of curves, or a dictionary of named curves, with their control polygons |
| `plot_curve_curvature(curve)` | a figure of the curvature of a curve along its parameter |
| `add_bs_curve_to_fig(curve, figure, name="")` | adds a curve to a figure |

The figures are interactive: `figure.show()` in a notebook, `figure.write_html(path)` for a page.
Writing them as pictures needs the package `kaleido`, which gbs does not install.

## VTK

The rendering module of gbs (`pygbs._render`, compiled, installed by the package `gbs`) draws
through VTK directly; `pygbs.render.vtk` gives its functions:

- `plot_curves(curves)`, `plot_curves_2d(curves)`, `plot_surfaces(surfaces)` open a window and
  return when it is closed. They take lists of polynomial B-splines.
- `make_actor(curve_or_surface)` returns a VTK actor, to put in a scene of your own;
  `render_actors(actors)` shows a list of them in a window. `make_structuredgrid` turns a
  structured mesh into a VTK grid.

These open a window and block: they do not work off screen. `pygbs.render.vtk.plot_curves` and
`pygbs.render.pyvista.plot_curves` are two different functions with the same name.

The same functions keep their names in `pygbs.gbs`: `gbs.plot_curves`, `gbs.make_actor` and the
others are those of `pygbs.render.vtk`, loaded at their first use, so that `import pygbs.gbs` does
not load VTK. Without the rendering module (`gbs-base`), they still exist, and raise when called
the `ImportError` above.

## Former names

`pygbs.vistaplot`, `pygbs.plotlyplot` and `pygbs.vtkplot` are `pygbs.render.pyvista`,
`pygbs.render.plotly` and `pygbs.render.vtk` under their former names: the same modules, which
code written for them keeps using. They will be removed at version 1.0, as the plotting names
of `pygbs.gbs`; new code imports `pygbs.render`.

## Editing a curve in a notebook

`pygbs.BsCurveEditor(curve)` builds, with `ipywidgets`, a slider per coordinate of each pole of a
B-spline; `register_observer(function)` has a function called with the new curve whenever a
slider moves. It is a small tool for trying shapes in a notebook, and no test covers it.

## In C++

`gbs-render/` wraps VTK for C++ programs: `gbs::plot(...)` takes curves, surfaces and points in
any number and opens a window; `gbs::make_actor` returns the actors. The folder
`gbs-render/examples` has two programs. It is built with the option `GBS_USE_RENDER`, on by
default; `-DGBS_USE_RENDER=OFF` builds gbs and pygbs without it, and without VTK. The CMake
target `GBS::render` exists only where it is installed (the package `gbs`).

## Limits

- `pygbs.BsCurveEditor` needs `ipywidgets`, which `gbs-base` does not install; `import pygbs`
  does not need it, and `from pygbs import *` leaves the editor out where it is missing.
- Plotly draws curves of the plane only: no surface, mesh or curve of space without PyVista or
  VTK.
- The default `jupyter_backend` of the `plot_*` functions of `pygbs.render.pyvista` is `'pythreejs'`, which
  recent versions of PyVista no longer provide: pass `jupyter_backend='static'` or `'trame'`.
- Nothing draws a curvature comb, the isoparametric lines of a surface or a control net; the
  scripts of this guide show how to (`_geometry_render.py`).
- No test compares a picture: the tests check that the helpers run.
