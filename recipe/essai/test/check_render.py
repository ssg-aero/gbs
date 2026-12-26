"""gbs: the rendering module and the old names, as before gbs-base."""
import importlib

import pygbs
from pygbs import gbs
from pygbs import _render  # noqa: F401  the compiled rendering module

c = gbs.BSCurve3d([[0, 0, 0], [1, 2, 0], [3, 2.5, 1], [4, 0.5, 0]], [0, 0, 0, 0, 1, 1, 1, 1], 3)
actor = gbs.make_actor(c)  # pygbs.gbs gives the functions of pygbs._render
assert actor is not None
for name in ("pygbs.vistaplot", "pygbs.vtkplot", "pygbs.plotlyplot", "pygbs.render.pyvista",
             "pygbs.render.plotly"):
    importlib.import_module(name)
print("gbs:", pygbs.__file__, "rendering and old names")
