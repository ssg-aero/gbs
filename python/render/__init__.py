"""Plotting with gbs: one module per plotting engine, each importing only its own.

* ``pygbs.render.plotly``: 2D curves and their curvature, with plotly (needs the package
  ``plotly``);
* ``pygbs.render.pyvista``: curves, surfaces and meshes with pyvista (needs pyvista, so VTK: the
  package ``gbs``);
* ``pygbs.render.vtk``: VTK actors and windows, the rendering functions of gbs (``plot_curves``,
  ``make_actor``... also given by ``pygbs.gbs``) and helpers (needs the package ``gbs``).

``import pygbs.render`` loads no engine and gives no plotting function: ``plot_curves`` exists for
VTK and for pyvista, with different signatures. Choose the engine by importing its module.

The package ``gbs-base`` has gbs without VTK: there, ``pygbs.render.vtk`` and
``pygbs.render.pyvista`` raise an ``ImportError`` that says what to install, and
``pygbs.render.plotly`` works once plotly is installed. The former modules ``pygbs.vtkplot``,
``pygbs.vistaplot`` and ``pygbs.plotlyplot`` are these modules under their former names.
"""

import importlib.util as _util

#: The rendering functions of the compiled module ``pygbs._render`` (VTK), given by
#: ``pygbs.render.vtk`` and, as before, by ``pygbs.gbs``.
VTK_NAMES = (
    "plot_curves",
    "plot_curves_2d",
    "plot_surfaces",
    "make_actor",
    "make_curve3d_actor",
    "make_surf3d_actor",
    "make_structuredgrid",
)

_NO_RENDER = (
    "the rendering module of gbs (pygbs._render, VTK) is not installed: the package gbs-base has "
    "gbs without VTK. Install the package gbs (and not gbs-base) for the VTK and pyvista plots, or "
    "plot with pygbs.render.plotly."
)

_BROKEN_RENDER = (
    "the rendering module of gbs (pygbs._render) is installed but cannot be loaded: the installation "
    "of gbs or of VTK is broken (reinstall the package gbs). Original error: {error}"
)


def _load_vtk():
    """The compiled module ``pygbs._render``, VTK loaded; else the ``ImportError`` that says why:
    the rendering module absent (gbs-base), or present but not loadable (a broken installation)."""
    try:
        spec = _util.find_spec("pygbs._render")
    except ModuleNotFoundError:  # a finder that refuses it (an environment that hides it)
        spec = None
    if spec is None:
        raise ImportError(_NO_RENDER, name="pygbs._render")
    try:
        import vtkmodules.vtkRenderingCore  # noqa: F401  (the Python side of VTK)
        import pygbs._render as render
    except ImportError as error:
        raise ImportError(_BROKEN_RENDER.format(error=error), name="pygbs._render") from error
    return render
