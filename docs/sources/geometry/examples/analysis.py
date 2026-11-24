"""Analysis: the examples of the chapter `docs/sources/geometry/guide/09_analysis.md`.

    python analysis.py            # runs the examples and checks their results
    python analysis.py --render   # also renders the figures of the chapter

Lengths, the arc length as a parameter, points spread along a curve, tangents, normals and
curvature, the derivative of a curve as a curve, grids of points on a surface, and the largest
circle between two curves.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs

# True when the pygbs module loaded has the corrections made after the documented version (the
# defects of docs/sources/geometry/limits.md): the checks below then expect the corrected results
FIXED = gbs.rotate([1.0, 0.0], 0.0) is not None
# True when the module has the corrections of the review of pull request 247 as well
REVIEWED = hasattr(gbs.BSCurve2d, "set_pole")


def base_curve():
    """The cubic curve of the plane of the chapter on curves."""
    return gbs.BSCurve2d([[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.5], [6.0, 0.0], [7.0, 2.0]],
                         [0.0, 0.0, 0.0, 0.0, 1 / 3, 2 / 3, 1.0, 1.0, 1.0, 1.0], 3)


def lengths():
    """The length of a curve, whole or between two parameters."""
    curve = base_curve()
    # [length]
    exact = gbs.length(curve, 0, True)          # adaptive, to 1.5e-8 of the length: 9.280961
    quick = gbs.length(curve)                   # 100 Gauss points over the whole curve: 9.280954
    rough = gbs.length_fast(curve)              # 15 Gauss points: 9.2834
    part = gbs.length(curve, 0.2, 0.7, 0, True)         # between two parameters

    half_circle = gbs.build_circle_arc(2.0, 0.0, math.pi, [0.0, 0.0])
    gbs.length(half_circle, 0, True)            # 2 pi
    gbs.length(half_circle)                     # 2 pi + 1.3e-4
    # [/length]
    return dict(curve=curve, exact=exact, quick=quick, rough=rough, part=part, half_circle=half_circle)


def spreading():
    """Parameters spread along a curve in three ways."""
    curve = base_curve()
    # [spread]
    # evenly in the parameter
    even_u = np.linspace(0.0, 1.0, 11)
    # evenly in arc length
    even_s = gbs.uniform_distrib_params(curve, 0.0, 1.0, 11)
    # at given fractions of the length
    at = gbs.arc_length_distrib_params(curve, [0.0, 0.1, 0.5, 1.0])
    # following a law: the fraction of the length as a function of xi in [0, 1]
    packed = gbs.arc_length_distrib_params(curve, 11, lambda xi: xi * xi)
    # as many as the shape needs: more where the curve turns
    by_shape = gbs.deviation_based_params(curve, 5, 0.05)

    points = curve.value(even_s)                # the points, as an array
    # [/spread]

    # [discretize]
    even_points = gbs.discretize_curve_unif(curve, 11)          # 11 points evenly spaced in length
    shape_points = gbs.discretize_curve(curve, 5, 0.05)         # the points of by_shape
    # [/discretize]
    return dict(curve=curve, even_u=even_u, even_s=even_s, at=at, packed=packed, by_shape=by_shape,
                points=points, even_points=even_points, shape_points=shape_points)


def directions():
    """Tangent, normal and curvature at a point of a curve."""
    curve = base_curve()
    # [directions]
    tangent = gbs.tangential_direction(curve, 0.25)     # unit
    normal = gbs.normal_direction(curve, 0.25)          # unit, on the left of the tangent
    # the curvature vector: towards the centre of curvature, of length the curvature
    bend = curve.d_dm2(0.25)
    curvature = math.hypot(*bend)
    radius = 1.0 / curvature
    centre = [p + radius * radius * b for p, b in zip(curve.value(0.25), bend)]
    # [/directions]

    # [hodograph]
    speed = gbs.derivative_curve(curve)         # the first derivative as a curve, of degree 2
    speed.value(0.3)                            # curve.value(0.3, 1)
    acceleration = gbs.derivative_curve(curve, 2)
    # [/hodograph]
    return dict(curve=curve, tangent=tangent, normal=normal, bend=bend, curvature=curvature,
                radius=radius, centre=centre, speed=speed, acceleration=acceleration)


def surface_grid():
    """A grid of points and normals on a surface."""
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
    surface = gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)
    # [grid]
    points = gbs.discretize_surface_unif(surface, 5, 4)         # 20 points: 5 along u, 4 along v
    points, normals = gbs.discretize_surface_with_normals(surface, 5, 4)
    # the point (i, j) is at the row i + 5 * j
    # [/grid]
    return surface, points, normals


def rolling_ball():
    """The largest circle tangent to a curve at a point that does not cross another curve."""
    # [ball]
    floor = gbs.BSCurve2d([[0.0, 0.0], [1.0, 0.3], [2.0, 0.3], [3.0, 0.0]],
                          [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3)
    roof = gbs.BSCurve2d([[0.0, 1.2], [1.0, 0.8], [2.0, 1.0], [3.0, 1.5]],
                         [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3)
    # the circle tangent to the floor at its parameter 0.5 and touching the roof
    u_roof, centre, parallel = gbs.compute_rolling_ball(floor, roof, 0.5)
    radius = math.dist(centre, floor.value(0.5))
    # [/ball]
    return floor, roof, u_roof, centre, radius


def verify():
    """Runs the chapter and checks every result it states."""
    r = lengths()
    curve = r["curve"]
    assert abs(r["exact"] - 9.280961) < 1e-6 and abs(r["quick"] - 9.280954) < 1e-6 and abs(r["rough"] - 9.2834) < 1e-4
    assert abs(r["exact"] - r["quick"]) < 1e-5 and abs(r["exact"] - r["rough"]) < 3e-3
    assert abs(gbs.length(r["half_circle"], 0, True) - 2 * math.pi) < 1e-13
    assert 1e-4 < abs(gbs.length(r["half_circle"]) - 2 * math.pi) < 2e-4
    # the lengths of the parts add up
    whole = sum(gbs.length(curve, a, b, 0, True) for a, b in ((0.0, 0.2), (0.2, 0.7), (0.7, 1.0)))
    assert abs(whole - r["exact"]) < 1e-8
    # a line has no length: the documented version returns a number without meaning, or infinity;
    # with the corrections, length raises
    line = gbs.Line2d([0.0, 0.0], [2.0, 2.0])
    for adaptive in (False, True):
        try:
            found = gbs.length(line, 0, adaptive)
        except ValueError:
            assert FIXED
        else:
            assert not FIXED and (math.isinf(found) if adaptive else abs(found - 10100.0) < 1e-6)
    # the largest and smallest ordinates of the curve of the chapter on curves: 2.102 at
    # u = 0.273, and 0 at its start
    wavy = gbs.BSCurve2d([[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.5], [6.0, 0.0], [7.0, 2.0]],
                         [0.0, 0.0, 0.0, 0.0, 1 / 3, 2 / 3, 1.0, 1.0, 1.0, 1.0], 3)
    top = max(wavy.value(t)[1] for t in np.linspace(0.0, 1.0, 10001))
    assert abs(top - 2.102086) < 1e-6
    u_max, y_max = gbs.max_coordinate(wavy, 1, 0.0)
    u_min, y_min = gbs.min_coordinate(wavy, 1, 0.0)
    if FIXED:
        if REVIEWED:
            # the third argument is unused and optional
            assert gbs.max_coordinate(wavy, 1) == (u_max, y_max) and gbs.min_coordinate(wavy, 1) == (u_min, y_min)
        assert abs(u_max - 0.272975) < 1e-6 and abs(y_max - top) < 1e-6 and y_max >= top and (u_min, y_min) == (0.0, 0.0)
    else:
        # the documented version stops elsewhere
        assert (u_max, y_max) == (1.0, 0.25) and abs(y_min - 0.1506) < 1e-4
    # with d = 1, length gives the speed at the upper parameter
    assert abs(gbs.length(curve, 1) - math.hypot(*curve.value(1.0, 1))) < 1e-12

    r = spreading()
    total = gbs.length(curve, 0, True)

    def fractions(params):
        return [gbs.length(curve, 0.0, float(u), 0, True) / total for u in params]

    assert np.allclose(fractions(r["even_s"]), np.linspace(0.0, 1.0, 11), atol=1e-4)
    assert np.allclose(fractions(r["at"]), [0.0, 0.1, 0.5, 1.0], atol=1e-4)
    assert np.allclose(fractions(r["packed"]), [(k / 10) ** 2 for k in range(11)], atol=1e-4)
    # even parameters are not even lengths: the steps vary by more than a factor of 2 here
    steps = np.diff(fractions(r["even_u"]))
    assert max(steps) / min(steps) > 2.0
    assert len(r["by_shape"]) == 28 and r["by_shape"][0] == 0.0 and r["by_shape"][-1] == 1.0
    assert len(gbs.deviation_based_params(curve, 5, 0.01)) > 100
    assert r["points"].shape == (11, 2) and r["even_points"].shape == (11, 2) and r["shape_points"].shape == (28, 2)
    assert np.allclose(r["even_points"], r["points"], atol=1e-12)
    assert np.allclose(r["shape_points"], curve.value(r["by_shape"]))

    r = directions()
    t, n = r["tangent"], r["normal"]
    assert abs(math.hypot(*t) - 1.0) < 1e-14 and np.allclose(n, [-t[1], t[0]])
    d1 = curve.value(0.25, 1)
    assert np.allclose(t, [d1[0] / math.hypot(*d1), d1[1] / math.hypot(*d1)])
    # the centre of curvature is at one radius from the point, along the normal
    assert abs(math.dist(r["centre"], curve.value(0.25)) - r["radius"]) < 1e-12
    assert abs(abs(sum((c - p) * x for c, p, x in zip(r["centre"], curve.value(0.25), n))) - r["radius"]) < 1e-12
    d2 = curve.value(0.25, 2)
    assert abs(r["curvature"] - abs(d1[0] * d2[1] - d1[1] * d2[0]) / math.hypot(*d1) ** 3) < 1e-13
    assert r["speed"].degree() == 2 and len(r["speed"].poles()) == 5 and r["acceleration"].degree() == 1
    for u in (0.0, 0.3, 0.9):
        assert math.dist(r["speed"].value(u), curve.value(u, 1)) < 1e-12
        assert math.dist(r["acceleration"].value(u), curve.value(u, 2)) < 1e-11

    surface, points, normals = surface_grid()
    assert points.shape == (20, 3) and normals.shape == (20, 3)
    i, j = 2, 1
    assert np.allclose(points[i + 5 * j], surface.value(i / 4, j / 3))
    assert np.allclose(normals[i + 5 * j], gbs.normal_direction(surface, i / 4, j / 3))

    floor, roof, u_roof, centre, radius = rolling_ball()
    # tangent to both curves: the centre is at one radius from each, along their normals
    assert abs(math.dist(centre, roof.value(u_roof)) - radius) < 1e-6
    assert abs(gbs.extrema_curve_point(roof, centre, 1e-10)[1] - radius) < 1e-6
    assert abs(gbs.extrema_curve_point(floor, centre, 1e-10)[1] - radius) < 1e-6
    assert abs(radius - 0.3924) < 1e-3


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd
    import matplotlib.pyplot as plt

    folder = rd.images(out)
    curve = base_curve()
    xy = rd.curve_points(curve, 300)

    # three ways of spreading points
    r = spreading()
    fig, axes = plt.subplots(3, 1, figsize=(8, 6.4), dpi=150)
    for ax, params, title in ((axes[0], r["even_u"], "11 points evenly spaced in the parameter"),
                              (axes[1], r["even_s"], "11 points evenly spaced in arc length"),
                              (axes[2], r["by_shape"], "28 points by deviation: more where the curve turns")):
        ax.plot(xy[:, 0], xy[:, 1], color="#bbbbbb", lw=1.5)
        pts = curve.value(np.asarray(params))
        ax.plot(pts[:, 0], pts[:, 1], "-o", color=rd.CURVE, lw=0.8, ms=4)
        ax.set_title(title, fontsize=10)
        ax.set_aspect("equal")
        ax.axis("off")
    rd.save_figure(fig, folder / "an_spread.png")

    # tangent, normal, circle of curvature
    r = directions()
    fig, ax = rd.figure(size=(1200, 620))
    ax.plot(xy[:, 0], xy[:, 1], color="#555555", lw=2.5)
    p = curve.value(0.25)
    ax.add_patch(plt.Circle(r["centre"], r["radius"], fill=False, color=rd.PALETTE[1], lw=1.5))
    ax.plot(*r["centre"], "+", color=rd.PALETTE[1], ms=10)
    for d, color in ((r["tangent"], rd.CURVE), (r["normal"], rd.ACCENT)):
        ax.annotate("", xy=(p[0] + 0.9 * d[0], p[1] + 0.9 * d[1]), xytext=p, arrowprops=dict(arrowstyle="->", color=color, lw=2.5))
    ax.plot(*p, "o", color=rd.POINT, ms=8, zorder=5)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "an_directions.png")

    # the largest circles between two curves
    floor, roof, _, _, _ = rolling_ball()
    fig, ax = rd.figure(size=(1200, 560))
    for c in (floor, roof):
        pts = rd.curve_points(c, 200)
        ax.plot(pts[:, 0], pts[:, 1], color="#555555", lw=2.5)
    for k, u in enumerate(np.linspace(0.08, 0.92, 8)):
        u2, centre, _ = gbs.compute_rolling_ball(floor, roof, float(u))
        radius = math.dist(centre, floor.value(float(u)))
        ax.add_patch(plt.Circle(centre, radius, fill=False, color=rd.CURVE if k == 4 else rd.PALETTE[1], lw=2 if k == 4 else 1))
    centres = np.array([gbs.compute_rolling_ball(floor, roof, float(u))[1] for u in np.linspace(0.02, 0.98, 60)])
    ax.plot(centres[:, 0], centres[:, 1], "--", color=rd.ACCENT, lw=1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "an_rolling_ball.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("analysis: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
