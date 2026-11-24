"""Approximation: the examples of the chapter `docs/sources/geometry/guide/06_approximation.md`.

    python approximation.py            # runs the examples and checks their results
    python approximation.py --render   # also renders the figures of the chapter

The 201 points of a profile are approached by a curve of a given number of poles, then within a
tolerance; a curve that is not a B-spline is converted to one; scattered points are approached by
a surface.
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

CHORD = gbs.KnotsCalcMode.CHORD_LENGTH


def profile_points(n=201, thickness=0.12, camber=0.04, position=0.4):
    """n points of a NACA four-digit profile of chord 1, from the trailing edge over the upper
    side to the leading edge, and back along the lower side."""
    points = []
    for k in range(n):
        beta = 2.0 * math.pi * k / (n - 1)
        x = 0.5 * (1.0 + math.cos(beta))
        half = 5.0 * thickness * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2
                                  + 0.2843 * x ** 3 - 0.1036 * x ** 4)
        if x < position:
            mean = camber / position ** 2 * (2.0 * position * x - x * x)
        else:
            mean = camber / (1.0 - position) ** 2 * ((1.0 - 2.0 * position) + 2.0 * position * x - x * x)
        points.append([x, mean + half if beta <= math.pi else mean - half])
    return points


def deviation(curve, points):
    """The largest and the mean distance of the points to the curve."""
    distances = [gbs.extrema_curve_point(curve, q, 1e-10)[1] for q in points]
    return max(distances), sum(distances) / len(distances)


def given_poles():
    """The profile approached with a given number of poles."""
    points = profile_points()
    # [poles]
    curves = {n: gbs.approx(points, 3, n, CHORD) for n in (8, 12, 16, 24, 40)}
    coarse = curves[8]
    len(coarse.poles())         # 8
    coarse.begin()              # the first point: the ends are kept
    # [/poles]
    return points, curves


def within_tolerance():
    """The profile approached within a largest and a mean deviation."""
    points = profile_points()
    # [tolerance]
    # degree 3; the ends kept; at most 1e-3 from any point and 1e-4 on average
    curve = gbs.approx(points, 3, CHORD, True, 1e-3, 1e-4)
    len(curve.poles())          # 17
    # tighter
    fine = gbs.approx(points, 3, CHORD, True, 1e-4, 1e-5)
    len(fine.poles())           # 31
    # [/tolerance]
    return points, curve, fine


def curve_to_bspline():
    """An offset curve converted to a B-spline."""
    # [curve]
    base = gbs.BSCurve2d([[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.5], [6.0, 0.0], [7.0, 2.0]],
                         [0.0, 0.0, 0.0, 0.0, 1 / 3, 2 / 3, 1.0, 1.0, 1.0, 1.0], 3)
    offset = gbs.CurveOffset2d_func(base, lambda u, d: 0.3 if d == 0 else 0.0)

    # sampled until it turns by less than 1e-2 between samples; fitted to 1e-4 on average (1e-3 at
    # most); degree 3
    spline = gbs.approx(offset, 1e-2, 1e-4, 3)
    spline.bounds()             # [0.0, 1.0]: the parameters of the offset are kept
    # [/curve]
    return base, offset, spline


def sheet(u, v):
    """A point of a wavy sheet over [0, 4] x [0, 3]."""
    return [4.0 * u, 3.0 * v, 0.4 * math.sin(4.0 * u) * math.cos(3.0 * v)]


def scattered_points(n=300):
    """n points of the sheet at parameters drawn at random in the unit square."""
    rng = np.random.default_rng(7)
    return [(float(u), float(v)) for u, v in rng.random((n, 2))]


def surface_from_scattered_points(n_poles=8):
    """Scattered points, each with its parameters, approached by a surface."""
    uv = scattered_points()
    # [surface]
    # each constraint: (u, v, value, order along u, order along v); 0, 0 for a point
    constraints = [(u, v, sheet(u, v), 0, 0) for u, v in uv]
    # 8 poles in each direction, cubic, on evenly spaced knots
    knots = gbs.build_simple_mult_flat_knots(0.0, 1.0, n_poles, 3)
    surface = gbs.approx(constraints, knots, knots, 3, 3)
    # [/surface]
    return uv, surface


def surface_errors(uv, surface):
    """The largest distance to the sheet at the points given, and on a regular grid."""
    at_points = max(math.dist(surface.value(u, v), sheet(u, v)) for u, v in uv)
    grid = np.linspace(0.0, 1.0, 21)
    on_grid = max(math.dist(surface.value(u, v), sheet(u, v)) for u in grid for v in grid)
    return at_points, on_grid


def verify():
    """Runs the chapter and checks every result it states."""
    points, curves = given_poles()
    assert len(points) == 201 and math.dist(points[0], [1.0, 0.0]) < 1e-15
    stated = {8: 5.8e-2, 12: 3.0e-2, 16: 1.9e-2, 24: 9.2e-3, 40: 3.2e-3}
    for n, curve in curves.items():
        assert curve.degree() == 3 and len(curve.poles()) == n
        assert math.dist(curve.begin(), points[0]) < 1e-14 and math.dist(curve.end(), points[-1]) < 1e-14
        worst, _ = deviation(curve, points)
        assert abs(worst - stated[n]) < 0.05 * stated[n], (n, worst)
    # the parameters are the lengths along the polygon of the points
    assert abs(curves[8].bounds()[1] - gbs.curve_parametrization(points, CHORD)[-1]) < 1e-12

    points, curve, fine = within_tolerance()
    assert len(curve.poles()) == 17 and len(fine.poles()) == 31
    worst, mean = deviation(curve, points)
    assert worst < 1e-3 and mean < 1e-4 and abs(worst - 2.9e-4) < 2e-5
    worst, mean = deviation(fine, points)
    assert worst < 1e-4 and mean < 1e-5
    # with free ends the curve does not pass through the first point
    free = gbs.approx(points, 3, CHORD, False)
    assert 1e-6 < math.dist(free.begin(), points[0]) < 1e-3

    base, offset, spline = curve_to_bspline()
    assert isinstance(spline, gbs.BSCurve2d) and spline.degree() == 3 and spline.bounds() == [0.0, 1.0]
    us = np.linspace(0.0, 1.0, 401)
    worst = max(math.dist(spline.value(u), offset.value(u)) for u in us)
    assert worst < 1e-3, worst
    assert math.dist(spline.begin(), offset.value(0.0)) < 1e-14
    # between two parameters: the documented version ignores them and fits the whole curve
    part = gbs.approx(offset, 0.2, 0.7, 1e-2, 1e-4, 3)
    if FIXED:
        assert part.bounds() == [0.2, 0.7]
        assert math.dist(part.begin(), offset.value(0.2)) < 1e-14 and math.dist(part.end(), offset.value(0.7)) < 1e-14
    else:
        assert part.bounds() == [0.0, 1.0] and math.dist(part.end(), offset.value(1.0)) < 1e-14

    uv, surface = surface_from_scattered_points()
    assert (surface.nPolesU(), surface.nPolesV()) == (8, 8) and surface.bounds() == [0.0, 1.0, 0.0, 1.0]
    at_points, on_grid = surface_errors(uv, surface)
    assert at_points < 3e-4 and on_grid < 5e-4
    # more poles: closer to the points given, farther from the sheet between them
    uv, tight = surface_from_scattered_points(12)
    tight_points, tight_grid = surface_errors(uv, tight)
    assert tight_points < 2e-5 and tight_grid > 1e-2

    for bad in (lambda: gbs.approx(points, 3, 3, CHORD), lambda: gbs.approx(points[:5], 3, 8, CHORD)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("an ill-posed approximation must be refused")


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd
    import matplotlib.pyplot as plt

    folder = rd.images(out)
    points, curves = given_poles()
    _, curve, fine = within_tolerance()
    pts = np.array(points)

    # the profile: 8 poles, then within 1e-3
    fig, axes = plt.subplots(2, 1, figsize=(8, 4.6), dpi=150)
    for ax, crv, title in ((axes[0], curves[8], "8 poles on evenly spaced knots"),
                           (axes[1], curve, "within 1e-3: 17 poles")):
        ax.plot(pts[:, 0], pts[:, 1], ".", color=rd.POINT, ms=3)
        poles = np.array(crv.poles())
        ax.plot(poles[:, 0], poles[:, 1], "-o", color=rd.POLYGON, lw=0.8, ms=3.5)
        xy = rd.curve_points(crv, 600)
        ax.plot(xy[:, 0], xy[:, 1], color=rd.CURVE, lw=1.8)
        ax.set_title(title, fontsize=10)
        ax.set_aspect("equal")
        ax.axis("off")
    rd.save_figure(fig, folder / "ap_profile.png")

    # the deviation against the number of poles
    fig, ax = rd.figure(size=(1200, 560))
    ns = sorted(curves)
    ax.loglog(ns, [deviation(curves[n], points)[0] for n in ns], "-o", color=rd.PALETTE[1], lw=2,
              label="given number of poles, evenly spaced knots")
    adaptive = []
    for d_max in (1e-2, 1e-3, 1e-4, 1e-5):
        c = gbs.approx(points, 3, CHORD, True, d_max, d_max / 10)
        adaptive.append((len(c.poles()), deviation(c, points)[0]))
    ax.loglog(*zip(*adaptive), "-o", color=rd.CURVE, lw=2, label="within a tolerance, knots inserted where needed")
    ax.set_xlabel("number of poles")
    ax.set_ylabel("largest distance to the 201 points")
    ax.set_xticks([8, 12, 16, 24, 40, 51])
    ax.set_xticklabels(["8", "12", "16", "24", "40", "51"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.grid(True, which="both", color="#dddddd", lw=0.5)
    ax.legend(frameon=False)
    rd.save_figure(fig, folder / "ap_deviation.png")

    # the offset curve converted to a B-spline
    base, offset, spline = curve_to_bspline()
    fig, ax = rd.figure(size=(1200, 600))
    xy = rd.curve_points(base, 300)
    ax.plot(xy[:, 0], xy[:, 1], color="#999999", lw=2)
    poles = np.array(spline.poles())
    ax.plot(poles[:, 0], poles[:, 1], "-o", color=rd.POLYGON, lw=0.8, ms=3)
    xy = rd.curve_points(spline, 400)
    ax.plot(xy[:, 0], xy[:, 1], color=rd.CURVE, lw=2.2)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "ap_curve.png")

    # the surface through scattered points
    uv, surface = surface_from_scattered_points()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=(8, 6))
    rd.add_points(p, [sheet(u, v) for u, v in uv], size=9)
    rd.frame(p, view=(0.6, -1.0, 0.8), zoom=1.2)
    rd.save(p, folder / "ap_surface.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("approximation: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
