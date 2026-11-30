# Plotting

gbs does not draw by itself, but comes with helpers for three plotting libraries.

| Module | Library | For | Works off screen |
|---|---|---|---|
| `pygbs.vistaplot` | PyVista | curves, surfaces and meshes in space | yes |
| `pygbs.plotlyplot` | Plotly | curves of the plane, in a notebook or a web page | yes |
| `gbs.plot_curves`, `gbs.plot_surfaces`, `pygbs.vtkplot` | VTK | a quick look in a window | no |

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
:alt: A surface, a red curve above it and the control polygon of the curve, as drawn by the helpers of pygbs.vistaplot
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

`pygbs.plotlyplot` is for curves of the plane:

| Function | Returns |
|---|---|
| `plot_bs_curve_2d(curves, ctrl_pts_on=True, ...)` | a Plotly figure of one curve, a list of curves, or a dictionary of named curves, with their control polygons |
| `plot_curve_curvature(curve)` | a figure of the curvature of a curve along its parameter |
| `add_bs_curve_to_fig(curve, figure, name="")` | adds a curve to a figure |

The figures are interactive: `figure.show()` in a notebook, `figure.write_html(path)` for a page.
Writing them as pictures needs the package `kaleido`, which gbs does not install.

## VTK

The compiled module draws through VTK directly:

- `gbs.plot_curves(curves)`, `gbs.plot_curves_2d(curves)`, `gbs.plot_surfaces(surfaces)` open a
  window and return when it is closed. They take lists of polynomial B-splines.
- `gbs.make_actor(curve_or_surface)` returns a VTK actor, to put in a scene of your own;
  `pygbs.vtkplot.render_actors(actors)` shows a list of them in a window.

These open a window and block: they do not work off screen. `gbs.plot_curves` and
`pygbs.vistaplot.plot_curves` are two different functions with the same name.

## Editing a curve in a notebook

`pygbs.BsCurveEditor(curve)` builds, with `ipywidgets`, a slider per coordinate of each pole of a
B-spline; `register_observer(function)` has a function called with the new curve whenever a
slider moves. It is a small tool for trying shapes in a notebook, and no test covers it.

## In C++

`gbs-render/` wraps VTK for C++ programs: `gbs::plot(...)` takes curves, surfaces and points in
any number and opens a window; `gbs::make_actor` returns the actors. The folder
`gbs-render/examples` has two programs. It is built with the option `GBS_USE_RENDER`.

## Limits

- `import pygbs` needs `ipywidgets`, for the editor, even in a script that never uses it; the
  compiled module needs VTK.
- `pygbs.vistaplot` needs PyVista and `pygbs.plotlyplot` needs Plotly: neither is imported by
  `import pygbs`, and each must be installed to be used.
- The default `jupyter_backend` of the `plot_*` functions of `vistaplot` is `'pythreejs'`, which
  recent versions of PyVista no longer provide: pass `jupyter_backend='static'` or `'trame'`.
- Nothing draws a curvature comb, the isoparametric lines of a surface or a control net; the
  scripts of this guide show how to (`_geometry_render.py`).
- No test compares a picture: the tests check that the helpers run.
