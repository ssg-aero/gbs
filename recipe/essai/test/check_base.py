"""gbs-base: no VTK in the environment, pygbs computes, plotly draws in 2D and in space."""
import importlib.util
import sys

for name in ("vtk", "vtkmodules", "pyvista", "pygbs._render"):
    assert importlib.util.find_spec(name) is None, f"{name} is installed"

import pygbs
from pygbs import gbs

c = gbs.BSCurve2d([[0, 0], [1, 2], [3, 2.5], [4, 0.5]], [0, 0, 0, 0, 1, 1, 1, 1], 3)
assert abs(c(1.0)[0] - 4.0) < 1e-12

if importlib.util.find_spec("plotly") is not None:
    from pygbs.render import plotly as gp

    fig2d = gp.plot_bs_curve_2d(c)
    assert len(fig2d.data) >= 1
    srf = gbs.BSSurface3d(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 1]], [0, 0, 1, 1], [0, 0, 1, 1], 1, 1
    )
    fig3d = gp.plot_surfaces([srf])
    assert fig3d.data[0].type == "surface"

assert not any(m == "vtk" or m.startswith(("vtkmodules", "pyvista")) for m in sys.modules)
print("gbs-base:", pygbs.__file__, "no VTK")
