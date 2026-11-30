"""Closest points: the examples of the chapter `docs/sources/geometry/guide/10_closest_points.md`.

    python closest.py            # runs the examples and checks their results
    python closest.py --render   # also renders the figures of the chapter

The point of a curve nearest to a point, from a start and over the whole curve; the same on a
surface; the nearest points of two curves, and of a curve and a surface.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs

CHORD = gbs.KnotsCalcMode.CHORD_LENGTH


def bent_curve():
    """A curve bent back on itself, like a C."""
    return gbs.interpolate_cn([[0.0, 0.0], [2.0, 0.2], [3.0, 1.0], [2.0, 1.8], [0.0, 2.0]], 3, CHORD)


def point_and_curve():
    """The nearest point of a curve, searched over the whole curve and from a start."""
    curve = bent_curve()
    point = [0.6, 1.05]                 # between the two arms of the C
    # [curve]
    u, distance = gbs.extrema_curve_point(curve, point, 1e-9)           # over the whole curve
    foot = curve.value(u)

    # from a start: Newton's method, which stops at the first minimum it reaches
    u_low, d_low = gbs.extrema_curve_point(curve, point, 0.1, 1e-9)     # the lower arm: farther
    u_up, d_up = gbs.extrema_curve_point(curve, point, 0.9, 1e-9)       # the upper arm: the nearest
    # [/curve]
    return dict(curve=curve, point=point, u=u, distance=distance, foot=foot,
                u_low=u_low, d_low=d_low, u_up=u_up, d_up=d_up)


def base_surface():
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
    return gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)


def point_and_surface():
    """The nearest point of a surface."""
    surface = base_surface()
    point = [1.2, 1.1, 2.0]
    # [surface]
    u, v, distance = gbs.extrema_surf_pnt(surface, point, 1e-9)         # over the whole surface
    foot = surface.value(u, v)
    # from a start (u0, v0)
    u1, v1, d1 = gbs.extrema_surf_pnt(surface, point, 0.9, 0.1, 1e-9)

    # on a primitive too: a cylinder of radius 1
    cylinder = gbs.CylindricalSurface(1.0)
    angle, height, gap = gbs.extrema_surf_pnt(cylinder, [2.0, 2.0, 0.5], 1e-9)  # pi/4, 0.5, 1.828
    # [/surface]
    return dict(surface=surface, point=point, u=u, v=v, distance=distance, foot=foot,
                start=(u1, v1, d1), cylinder=(angle, height, gap))


def two_geometries():
    """The nearest points of two curves, and of a curve and a surface."""
    surface = base_surface()
    # [pairs]
    above = gbs.interpolate_cn([[0.0, 0.0, 1.5], [1.0, 1.0, 1.9], [2.0, 0.5, 1.4], [3.0, 2.0, 1.6]], 3, CHORD)
    other = gbs.interpolate_cn([[0.0, 2.0, 0.2], [1.0, 1.5, 0.5], [2.0, 1.8, 0.9], [3.0, 0.5, 1.0]], 3, CHORD)

    # two curves: the two parameters and the distance
    t1, t2, d_curves = gbs.extrema_curve_curve(above, other, 1e-9)
    # a surface and a curve: the parameters on the surface, the parameter on the curve, the distance
    u, v, t, d_surface = gbs.extrema_surf_curve(surface, above, 1e-9)
    # [/pairs]
    return dict(surface=surface, above=above, other=other, t1=t1, t2=t2, d_curves=d_curves,
                u=u, v=v, t=t, d_surface=d_surface)


def a_coordinate():
    """Where a curve reaches a given abscissa."""
    curve = bent_curve()
    # [coordinate]
    u = gbs.solve_coordinate(curve, 0, 1.0, 0.1)        # where x = 1, searched from u = 0.1
    # [/coordinate]
    return curve, u


def verify():
    """Runs the chapter and checks every result it states."""
    r = point_and_curve()
    curve, point = r["curve"], r["point"]
    assert abs(r["distance"] - 1.0938) < 1e-4 and abs(r["d_low"] - 1.1929) < 1e-4
    assert abs(r["u"] - r["u_up"]) < 1e-8 and abs(r["distance"] - r["d_up"]) < 1e-12
    assert r["d_low"] > r["distance"] + 0.09
    # no sampled point of the curve is nearer than the one found
    sampled = min(math.dist(curve.value(float(t)), point) for t in np.linspace(0.0, 1.0, 20001))
    assert sampled >= r["distance"] - 1e-12 and sampled - r["distance"] < 1e-7
    # at both minima the segment to the point is normal to the curve
    for u in (r["u"], r["u_low"]):
        p, t = curve.value(u), curve.value(u, 1)
        assert abs((point[0] - p[0]) * t[0] + (point[1] - p[1]) * t[1]) < 1e-7
    # a point beyond an end: the nearest point is found next to that end, not normal to the curve
    u_end, d_end = gbs.extrema_curve_point(curve, [-1.0, -0.5], 1e-9)
    assert u_end < 0.05 and abs(d_end - min(math.dist(curve.value(float(t)), [-1.0, -0.5]) for t in np.linspace(0, 0.1, 5001))) < 1e-6

    r = point_and_surface()
    surface, point = r["surface"], r["point"]
    assert abs(r["distance"] - 1.4017) < 1e-4
    assert abs(math.dist(r["foot"], point) - r["distance"]) < 1e-12
    n = gbs.normal_direction(surface, r["u"], r["v"])
    d = [a - b for a, b in zip(point, r["foot"])]
    assert np.linalg.norm(np.cross(d, n)) < 1e-8
    assert abs(r["start"][2] - r["distance"]) < 1e-10
    angle, height, gap = r["cylinder"]
    assert abs(angle - math.pi / 4) < 1e-9 and abs(height - 0.5) < 1e-9 and abs(gap - (math.hypot(2.0, 2.0) - 1.0)) < 1e-12

    r = two_geometries()
    assert abs(math.dist(r["above"].value(r["t1"]), r["other"].value(r["t2"])) - r["d_curves"]) < 1e-12
    assert abs(r["d_curves"] - 0.2248) < 1e-4
    assert abs(math.dist(r["surface"].value(r["u"], r["v"]), r["above"].value(r["t"])) - r["d_surface"]) < 1e-12
    assert abs(r["d_surface"] - 0.6312) < 1e-4
    grid = np.linspace(0.0, 1.0, 41)
    coarse = min(math.dist(r["surface"].value(a, b), r["above"].value(c)) for a in grid for b in grid for c in grid)
    assert coarse >= r["d_surface"] - 1e-12

    curve, u = a_coordinate()
    assert abs(curve.value(u)[0] - 1.0) < 1e-10 and u < 0.5


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd
    import matplotlib.pyplot as plt

    folder = rd.images(out)

    # the two minima: the curve and the point, and the distance along the curve
    r = point_and_curve()
    curve, point = r["curve"], r["point"]
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.6), dpi=150, gridspec_kw=dict(width_ratios=[1, 1.1]))
    ax = axes[0]
    xy = rd.curve_points(curve, 300)
    ax.plot(xy[:, 0], xy[:, 1], color="#555555", lw=2.5)
    for u, color in ((r["u_low"], rd.PALETTE[1]), (r["u"], rd.CURVE)):
        p = curve.value(u)
        ax.plot([point[0], p[0]], [point[1], p[1]], color=color, lw=2)
        ax.plot(*p, "o", color=color, ms=7)
    ax.plot(*point, "o", color=rd.ACCENT, ms=9, zorder=5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax = axes[1]
    us = np.linspace(0.0, 1.0, 400)
    ax.plot(us, [math.dist(curve.value(float(u)), point) for u in us], color="#555555", lw=2)
    ax.plot(r["u_low"], r["d_low"], "o", color=rd.PALETTE[1], ms=7, label="reached from u = 0.1")
    ax.plot(r["u"], r["distance"], "o", color=rd.CURVE, ms=7, label="the nearest")
    ax.set_xlabel("u")
    ax.set_ylabel("distance to the point")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper center")
    rd.save_figure(fig, folder / "cp_basins.png")

    # on a surface: a point and its foot, a curve and its nearest point
    s = point_and_surface()
    g = two_geometries()
    p = rd.plotter()
    rd.add_surface(p, s["surface"], iso=(6, 4))
    rd.add_points(p, [s["point"], s["foot"]], color=rd.ACCENT, size=18)
    p.add_mesh(rd.polyline([s["point"], s["foot"]]), color=rd.ACCENT, line_width=4, lighting=False)
    rd.add_curve(p, g["above"], width=6)
    a, b = g["surface"].value(g["u"], g["v"]), g["above"].value(g["t"])
    rd.add_points(p, [a, b], color=rd.CURVE, size=18)
    p.add_mesh(rd.polyline([a, b]), color=rd.CURVE, line_width=4, lighting=False)
    rd.frame(p, view=(0.5, -1.0, 0.55), zoom=1.15)
    rd.save(p, folder / "cp_surface.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("closest: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
