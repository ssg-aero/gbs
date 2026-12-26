"""Pytest configuration for the gbs Python tests.

Several tests end with an interactive VTK render call:
  * ``gbs.plot_curves`` / ``plot_curves_2d`` / ``plot_surfaces`` (gbs bindings), the same
    functions as ``pygbs.render.vtk.plot_curves``...
  * ``pygbs.render.vtk.render_actors`` (gbs VTK helper, also ``pygbs.vtkplot.render_actors``)
  * pyvista's ``Plotter.show()``

These spin a blocking ``vtkRenderWindowInteractor`` event loop that never
returns without a user: a local run waits for each window to be closed by hand,
and a headless CI runner hangs (the interactor holds the GIL, so even
pytest-timeout cannot interrupt it).

The tests therefore display nothing unless the environment variable
GBS_TEST_PLOT_ON is set (to anything but "", "0" or "false"), as TEST_PLOT_ON
for the C++ tests: the blocking entry points are neutralized here, for every
test. The numerical assertions still run, and the actors and plotters are still
built. In a headless / CI environment the display stays off whatever
GBS_TEST_PLOT_ON says, and pyvista renders off-screen.

The marker ``render`` is for the tests that need the rendering module of gbs (``pygbs._render``,
VTK): they are skipped, with the reason, when it cannot be imported (the package gbs-base). The
tests that plot with plotly only do not take it.
"""
import os
import sys

import pytest

_HEADLESS = bool(os.environ.get("CI") or os.environ.get("PYVISTA_OFF_SCREEN"))
_PLOT_ON = os.environ.get("GBS_TEST_PLOT_ON", "").strip().lower() not in ("", "0", "false") and not _HEADLESS


def _nothing(*args, **kwargs):
    return None


try:
    import pyvista

    if _HEADLESS:
        # render off-screen (test_json.py calls Plotter.show())
        pyvista.OFF_SCREEN = True
    # On the headless Windows runner, even the off-screen render window of
    # VTK 9.6 crashes (access violation in Plotter.render, no GL context),
    # killing the whole pytest process. Skip the render there; the plotter
    # is still built, so the geometry/mesh code feeding it is exercised.
    # Locally, without GBS_TEST_PLOT_ON, no window either.
    if (_HEADLESS and sys.platform == "win32") or (not _HEADLESS and not _PLOT_ON):
        pyvista.Plotter.show = _nothing
except Exception:
    pass

# the rendering module: None if it can be imported, else why not
try:
    from pygbs.render import _load_vtk

    _load_vtk()
    _NO_RENDER = None
except ImportError as _error:
    _NO_RENDER = str(_error)

if not _PLOT_ON:
    # the plot_* helpers open a blocking interactive window: under their names in
    # pygbs.render.vtk (pygbs.gbs looks them up there) and in pygbs.gbs (which then keeps its own,
    # also when the rendering module is not there).
    _PLOTS = ("plot_curves", "plot_curves_2d", "plot_surfaces")
    if _NO_RENDER is None:
        # gbs VTK helper used by the mesh tests too (pygbs.vtkplot is the same module)
        import pygbs.render.vtk as _render_vtk

        for _name in _PLOTS + ("render_actors",):
            setattr(_render_vtk, _name, _nothing)
    try:
        import pygbs.gbs as _gbs

        for _name in _PLOTS:
            if hasattr(_gbs, _name):
                setattr(_gbs, _name, _nothing)
    except Exception:
        pass


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "render: needs the rendering module of gbs (pygbs._render, VTK); skipped without it")


def pytest_collection_modifyitems(config, items):
    if _NO_RENDER is None:
        return
    skip = pytest.mark.skip(reason=f"no rendering module: {_NO_RENDER}")
    for item in items:
        if "render" in item.keywords:
            item.add_marker(skip)
