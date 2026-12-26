"""gbs: B-spline geometry, BREP modelling and meshing.

``pygbs.gbs`` is the compiled module of gbs; ``pygbs.render`` has one plotting module per engine.
``import pygbs`` loads neither VTK nor ipywidgets: ``BsCurveEditor`` (ipywidgets) is loaded at its
first use, and the rendering functions of ``pygbs.gbs`` (VTK) too.
"""
import importlib as _importlib
import importlib.util as _importlib_util

# absolute imports: pytest also imports this file from the sources, as the package `python`
from pygbs import gbs
from pygbs.render import VTK_NAMES as _VTK_NAMES

# BsCurveEditor and its module in `from pygbs import *` only where ipywidgets is installed (not in
# gbs-base): import * imports them
__all__ = ["gbs"]
try:
    _has_ipywidgets = _importlib_util.find_spec("ipywidgets") is not None
except ImportError:  # a finder that refuses it
    _has_ipywidgets = False
if _has_ipywidgets:
    __all__[:0] = ["BsCurveEditor", "bsCurveEditor"]


def __getattr__(name):
    # BsCurveEditor needs ipywidgets: imported at the first use, not with pygbs
    if name == "BsCurveEditor":
        from pygbs.bsCurveEditor import BsCurveEditor

        return BsCurveEditor
    raise AttributeError(f"module 'pygbs' has no attribute {name!r}")


def __dir__():
    # BsCurveEditor where it can be imported only: tools that read every name of dir() (stub
    # generators) then import it
    return sorted(set(globals()) | ({"BsCurveEditor"} if _has_ipywidgets else set()))


# The rendering functions of pygbs.gbs (plot_curves, make_actor...) are those of pygbs._render, a
# compiled module of their own that needs VTK. pygbs.gbs gives them back under their names, by a
# __getattr__ (PEP 562), so that importing pygbs.gbs loads no VTK:
# * with the rendering module, gbs.plot_curves is pygbs.render.vtk.plot_curves, the function of
#   pybind11 itself (its signatures, overloads and doc), looked up at each access: a name replaced
#   in pygbs.render.vtk is replaced for pygbs.gbs too;
# * without it (gbs-base), or with a rendering module that cannot be loaded, gbs.plot_curves is a
#   function that raises, when called, the ImportError of pygbs.render.vtk, which says why and what
#   to install. hasattr(gbs, "plot_curves") is true either way.
# dir(gbs) and the __all__ of pygbs.gbs have the rendering names, with or without the rendering
# module: `from pygbs.gbs import *` gives them (and loads VTK, as before, when it is there; without
# it, the functions that raise when called).
_unavailable = {}
# set at the first rendering name that fails to load pygbs.render.vtk: the next ones give the
# function that raises at once, without trying the import again (calling it still tries)
_render_failed = False


def _unavailable_function(name):
    function = _unavailable.get(name)
    if function is None:

        def function(*args, **kwargs):
            # raises the ImportError that says why; returns if the rendering module came since
            render = _importlib.import_module("pygbs.render.vtk")
            return render.__dict__[name](*args, **kwargs)

        function.__name__ = function.__qualname__ = name
        function.__module__ = "pygbs.gbs"
        function.__doc__ = (
            f"{name}: a rendering function of gbs (VTK), from pygbs.render.vtk, which cannot be "
            "imported here: calling it raises the ImportError that says why."
        )
        _unavailable[name] = function
    return function


def _gbs_getattr(name):
    global _render_failed
    if name in _VTK_NAMES:
        if _render_failed:
            return _unavailable_function(name)
        try:
            render = _importlib.import_module("pygbs.render.vtk")
        except ImportError:
            _render_failed = True
            return _unavailable_function(name)
        # from the dictionary of the module, never through pygbs.gbs: no recursion
        return render.__dict__[name]
    raise AttributeError(f"module 'pygbs.gbs' has no attribute {name!r}")


def _gbs_dir():
    return sorted(set(vars(gbs)) | set(_VTK_NAMES))


if "__getattr__" not in vars(gbs):  # once, by the first of pygbs and its sources imported
    gbs.__getattr__ = _gbs_getattr
    gbs.__dir__ = _gbs_dir
    gbs.__all__ = sorted({n for n in vars(gbs) if not n.startswith("_")} | set(_VTK_NAMES))
