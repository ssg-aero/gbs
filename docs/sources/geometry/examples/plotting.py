"""Plotting: the examples of the chapter `docs/sources/geometry/guide/15_plotting.md`.

    python plotting.py            # runs the examples and checks their results
    python plotting.py --render   # also renders the figure of the chapter

Curves and surfaces drawn with PyVista through `pygbs.render.pyvista`, off screen, and curves of
the plane with Plotly through `pygbs.render.plotly`. Without PyVista (the package gbs-base), the
checks of PyVista are skipped with a message, and those of Plotly still run if Plotly is installed.
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import pygbs.gbs as gbs

CHORD = gbs.KnotsCalcMode.CHORD_LENGTH


def shapes():
    curve = gbs.interpolate_cn([[0.0, 0.0, 0.9], [1.0, 1.0, 1.5], [2.0, 0.5, 1.1], [3.0, 2.0, 1.3]], 3, CHORD)
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
    surface = gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)
    return curve, surface


def with_pyvista(path=None):
    """A surface, a curve and its control polygon in a PyVista plotter, off screen."""
    curve, surface = shapes()
    # [pyvista]
    import pyvista as pv
    from pygbs.render import pyvista as vistaplot

    plotter = pv.Plotter(off_screen=True, window_size=(1200, 800))
    plotter.set_background("white")
    vistaplot.add_surfaces_to_plotter([surface], plotter, def_col="#8fbcd4")
    vistaplot.add_curves_to_plotter([curve], plotter, def_col="#d1495b", line_width=5)
    vistaplot.add_bscurve_control_polygon(curve, plotter, color="#555555")
    plotter.view_vector((0.5, -1.0, 0.6), viewup=(0.0, 0.0, 1.0))
    if path:
        plotter.screenshot(str(path))           # a PNG file
    # [/pyvista]
    count = len(plotter.actors)
    plotter.close()
    return count


def with_plotly():
    """Curves of the plane in a Plotly figure."""
    # [plotly]
    from pygbs.render import plotly as plotlyplot

    profile = gbs.BSCurve2d([[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.5], [6.0, 0.0], [7.0, 2.0]],
                            [0.0, 0.0, 0.0, 0.0, 1 / 3, 2 / 3, 1.0, 1.0, 1.0, 1.0], 3)
    figure = plotlyplot.plot_bs_curve_2d(profile)       # the curve and its control polygon
    curvature = plotlyplot.plot_curve_curvature(profile)        # its curvature along its parameter
    # figure.show() in a notebook; figure.write_html("profile.html") for a page
    # [/plotly]
    return figure, curvature


def verify():
    """Runs the chapter and checks every result it states; returns False when the checks of PyVista
    were skipped (PyVista not installed: gbs-base), True when all ran."""
    import importlib.util

    figure, curvature = with_plotly()
    assert len(figure.data) == 2 and len(curvature.data) == 1
    if importlib.util.find_spec("pyvista") is None:
        print("plotting: no PyVista (gbs-base), its checks skipped")
        return False
    assert with_pyvista() == 4          # the surface, the curve, the polygon and its points
    # the plotting helpers take any curve or surface, not only B-splines
    import pyvista as pv
    from pygbs.render import pyvista as vistaplot

    plotter = pv.Plotter(off_screen=True)
    vistaplot.add_curves_to_plotter([gbs.build_circle_arc(1.0, 0.0, 2.0),
                                     gbs.EllipseCurve(1.0, 0.5, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])], plotter)
    vistaplot.add_surfaces_to_plotter([gbs.CylindricalSurface(1.0), gbs.build_sphere(1.0)], plotter)
    assert len(plotter.actors) == 4
    plotter.close()
    return True


def render(out=None):
    """Renders the figure of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    path = rd.images(out) / "pl_vistaplot.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    with_pyvista(path)
    rd.quantize(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figure of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    if verify():
        print("plotting: all checks passed")
    else:
        print("plotting: the other checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
