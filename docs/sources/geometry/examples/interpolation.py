"""Interpolation: the examples of the chapter `docs/sources/geometry/guide/05_interpolation.md`.

    python interpolation.py            # runs the examples and checks their results
    python interpolation.py --render   # also renders the figures of the chapter

Curves through points, of a chosen degree, with chosen parameters, with tangents and curvatures
imposed, with any constraints; a function through values; a surface through a grid of points.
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

CHORD = gbs.KnotsCalcMode.CHORD_LENGTH
POINTS = [[0.0, 0.0], [1.0, 1.5], [2.5, 1.0], [3.5, -0.5], [5.0, 0.5], [6.0, 2.0]]


def through_points():
    """The curves of degree 1, 2, 3 and 5 through the six points."""
    # [degrees]
    curves = {p: gbs.interpolate_cn(POINTS, p, CHORD) for p in (1, 2, 3, 5)}
    cubic = curves[3]
    cubic.bounds()              # [0.0, 1.0]
    len(cubic.poles())          # 6: as many poles as points, whatever the degree
    cubic.mults()               # [4, 1, 1, 4]: simple inner knots, the curve is C2
    # [/degrees]
    return curves


def with_parameters():
    """The parameter of each point given."""
    # [parameters]
    u = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
    curve = gbs.interpolate_cn(POINTS, u, 3)    # curve.value(u[k]) is POINTS[k]
    curve.bounds()              # [0.0, 5.0]
    # [/parameters]
    return u, curve


def with_tangents():
    """A tangent, then a tangent and a second derivative, imposed at each point."""
    # [tangents]
    # each constraint is [point, first derivative]
    direction = [[1.0, 0.0], [1.0, 0.0], [1.0, -1.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
    hermite = gbs.interpolate_c1([[p, d] for p, d in zip(POINTS, direction)], CHORD)
    hermite.degree()            # 3
    len(hermite.poles())        # 12: two poles per point
    hermite.knots()             # the parameters of the points: the lengths along their polygon
    # [/tangents]

    # [curvatures]
    # each constraint is [point, first derivative, second derivative]
    flat = gbs.interpolate_c2([[p, d, [0.0, 0.0]] for p, d in zip(POINTS, direction)], CHORD)
    flat.degree()               # 5
    len(flat.poles())           # 18: three poles per point
    # [/curvatures]
    return direction, hermite, flat


def estimated_tangents():
    """Tangents estimated from the points."""
    # [bessel]
    u = gbs.curve_parametrization(POINTS, CHORD)        # the lengths along the polygon
    tangents = gbs.build_3pt_tg_vec(POINTS, u)          # one tangent per point, by Bessel's method
    curve = gbs.interpolate_c1([[p, t] for p, t in zip(POINTS, tangents)], u)
    # [/bessel]
    return u, tangents, curve


def with_constraints():
    """Two end points, and constraints of any order at any parameter."""
    # [general]
    start = (0.0, POINTS[0])                    # (parameter, point)
    end = (1.0, POINTS[-1])
    constraints = [
        (0.0, [8.0, 0.0], 1),                   # (parameter, value, order of derivative)
        (0.5, [3.0, 1.0], 0),                   # a point to pass through at u = 0.5
        (1.0, [0.0, 8.0], 1),
    ]
    curve = gbs.interpolate(start, end, constraints, 3)
    len(curve.poles())          # 5: one per constraint, the two ends included
    # [/general]
    return curve


def function_through_values():
    """A function of one parameter through values."""
    # [function]
    f = gbs.interpolate_cn([0.0, 1.0, 0.5, 2.0], [0.0, 1.0, 2.0, 3.0], 2)   # values, parameters, degree
    f.value(1.0)                # 1.0
    # [/function]
    return f


N_U, N_V = 6, 5


def grid_points():
    """A grid of N_U x N_V points on a wavy sheet, row by row (u first)."""
    return [[x, y, 0.4 * math.sin(x) * math.cos(y)]
            for y in np.linspace(0.0, 3.0, N_V) for x in np.linspace(0.0, 4.0, N_U)]


def surface_through_grid():
    """A surface through a grid of points."""
    # [surface]
    points = grid_points()                      # N_V rows of N_U points
    surface = gbs.interpolate_cn(points, N_V, 3, 2, CHORD)      # degree 3 along u, 2 along v
    surface.bounds()                            # [0.0, 1.0, 0.0, 1.0]
    surface.nPolesU(), surface.nPolesV()        # 6, 5: as many poles as points
    # [/surface]
    return points, surface


def refused():
    """Data that no curve can interpolate; returns the messages."""
    # [refused]
    messages = []
    for build in (
        lambda: gbs.interpolate_cn(POINTS, 6, CHORD),                           # degree too high
        lambda: gbs.interpolate_cn(POINTS, [0.0, 1.0, 1.0, 3.0, 4.0, 5.0], 3),  # equal parameters
        lambda: gbs.interpolate_cn(POINTS[:2] + POINTS[1:], 3, CHORD),          # the same point twice
    ):
        try:
            build()
        except ValueError as error:
            messages.append(str(error))
    # [/refused]
    return messages


def verify():
    """Runs the chapter and checks every result it states."""
    def at_points(curve, params, points=POINTS):
        return max(math.dist(curve.value(t), q) for t, q in zip(params, points))

    curves = through_points()
    params = gbs.curve_parametrization(POINTS, CHORD, True)
    for p, curve in curves.items():
        assert curve.degree() == p and len(curve.poles()) == 6 and curve.bounds() == [0.0, 1.0]
        assert at_points(curve, params) < 1e-14
    assert curves[3].mults() == [4, 1, 1, 4] and curves[1].mults() == [2, 1, 1, 1, 1, 2] and curves[5].mults() == [6, 6]
    # the degree 1 is the polygon of the points
    assert curves[1].poles() == POINTS

    u, curve = with_parameters()
    assert curve.bounds() == [0.0, 5.0] and at_points(curve, u) < 1e-14

    direction, hermite, flat = with_tangents()
    knots = hermite.knots()
    chords = gbs.curve_parametrization(POINTS, CHORD)
    assert np.allclose(knots, chords) and hermite.bounds() == [0.0, chords[-1]]
    assert hermite.degree() == 3 and len(hermite.poles()) == 12 and hermite.mults() == [4, 2, 2, 2, 2, 4]
    assert at_points(hermite, knots) < 1e-14
    for k, d in zip(knots, direction):
        assert math.dist(hermite.value(k, 1), d) < 1e-13
    assert flat.degree() == 5 and len(flat.poles()) == 18 and at_points(flat, flat.knots()) < 1e-13
    for k, d in zip(flat.knots(), direction):
        assert math.dist(flat.value(k, 1), d) < 1e-12 and math.hypot(*flat.value(k, 2)) < 1e-10

    u, tangents, curve = estimated_tangents()
    assert at_points(curve, u) < 1e-14
    for k, t in zip(u, tangents):
        assert math.dist(curve.value(k, 1), t) < 1e-13
    # Bessel's tangents at the two ends: 2 d - D, with D the tangent of the neighbour and d the
    # chord next to the end, divided by its step of parameter. The documented version does not
    # divide, and takes twice the last chord at the last end
    chords = [[b - a for a, b in zip(p, q)] for p, q in zip(POINTS, POINTS[1:])]
    steps = [b - a for a, b in zip(u, u[1:])]
    if REVIEWED:
        first = [2 * c / steps[0] - t for c, t in zip(chords[0], tangents[1])]
        last = [2 * c / steps[-1] - t for c, t in zip(chords[-1], tangents[-2])]
        assert np.allclose(tangents[0], [0.3448, 1.4438], atol=1e-4)
    else:
        first = [2 * c - t for c, t in zip(chords[0], tangents[1])]
        last = [2 * c for c in chords[-1]]
        assert np.allclose(tangents[0], [1.2354, 2.7797], atol=1e-4)
    assert math.dist(tangents[0], first) < 1e-13 and math.dist(tangents[-1], last) < 1e-13
    # interpolate_c1 given points only estimates the same tangents inside. At the two ends the
    # documented version takes zero tangents; with the corrections, Bessel's tangents there too
    natural = gbs.interpolate_c1(POINTS, CHORD)
    assert at_points(natural, u) < 1e-14
    for k, t in list(zip(u, tangents))[1:-1]:
        assert math.dist(natural.value(k, 1), t) < 1e-13
    if FIXED:
        for k, t in ((u[0], tangents[0]), (u[-1], tangents[-1])):
            assert math.hypot(*t) > 1.0 and math.dist(natural.value(k, 1), t) < 1e-13
    else:
        assert natural.value(u[0], 1) == [0.0, 0.0] and math.hypot(*natural.value(u[-1], 1)) < 1e-13

    curve = with_constraints()
    assert curve.degree() == 3 and len(curve.poles()) == 5 and curve.bounds() == [0.0, 1.0]
    assert curve.value(0.0) == POINTS[0] and math.dist(curve.value(1.0), POINTS[-1]) < 1e-14
    assert math.dist(curve.value(0.0, 1), [8.0, 0.0]) < 1e-12 and math.dist(curve.value(1.0, 1), [0.0, 8.0]) < 1e-12
    assert math.dist(curve.value(0.5), [3.0, 1.0]) < 1e-14

    f = function_through_values()
    assert isinstance(f, gbs.BSCfunction) and f.bounds() == [0.0, 3.0]
    assert max(abs(f.value(t) - v) for t, v in zip([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 0.5, 2.0])) < 1e-14

    points, surface = surface_through_grid()
    assert surface.bounds() == [0.0, 1.0, 0.0, 1.0]
    assert (surface.degreeU(), surface.degreeV(), surface.nPolesU(), surface.nPolesV()) == (3, 2, 6, 5)
    assert max(gbs.extrema_surf_pnt(surface, q, 1e-10)[2] for q in points) < 1e-9
    assert surface.value(0.0, 0.0) == points[0] and math.dist(surface.value(1.0, 1.0), points[-1]) < 1e-14

    messages = refused()
    assert len(messages) == 3
    assert "Degree" in messages[0] and "strictly increasing" in messages[1] and "coincide" in messages[2]


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)
    pts = np.array(POINTS)

    def draw(ax, curve, **kw):
        xy = rd.curve_points(curve, 400)
        ax.plot(xy[:, 0], xy[:, 1], **kw)

    def finish(ax, name, legend=True):
        ax.plot(pts[:, 0], pts[:, 1], "o", color=rd.POINT, ms=7, zorder=5)
        ax.set_aspect("equal")
        ax.axis("off")
        if legend:
            ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=4)
        rd.save_figure(ax.figure, folder / name)

    # the degrees
    fig, ax = rd.figure(size=(1200, 620))
    for k, (p, curve) in enumerate(through_points().items()):
        draw(ax, curve, color=rd.PALETTE[k], lw=2, label=f"degree {p}")
    finish(ax, "in_degrees.png")

    # tangents imposed against none
    direction, hermite, flat = with_tangents()
    fig, ax = rd.figure(size=(1200, 620))
    draw(ax, through_points()[3], color="#999999", lw=2, label="interpolate_cn")
    draw(ax, hermite, color=rd.CURVE, lw=2.5, label="interpolate_c1")
    draw(ax, flat, color=rd.PALETTE[1], lw=2, label="interpolate_c2")
    for p, d in zip(POINTS, direction):
        ax.annotate("", xy=(p[0] + 0.6 * d[0], p[1] + 0.6 * d[1]), xytext=p,
                    arrowprops=dict(arrowstyle="->", color=rd.ACCENT, lw=2))
    finish(ax, "in_tangents.png")

    # constraints of any order
    curve = with_constraints()
    fig, ax = rd.figure(size=(1200, 620))
    draw(ax, curve, color=rd.CURVE, lw=2.5)
    ax.plot(3.0, 1.0, "o", color=rd.ACCENT, ms=10, zorder=6)
    for p, d in ((POINTS[0], [1.0, 0.0]), (POINTS[-1], [0.0, 1.0])):
        ax.annotate("", xy=(p[0] + 0.8 * d[0], p[1] + 0.8 * d[1]), xytext=p,
                    arrowprops=dict(arrowstyle="->", color=rd.ACCENT, lw=2))
    ax.plot(pts[[0, -1], 0], pts[[0, -1], 1], "o", color=rd.POINT, ms=7, zorder=5)
    ax.set_aspect("equal")
    ax.set_ylim(-0.6, 3.2)
    ax.axis("off")
    rd.save_figure(fig, folder / "in_constraints.png")

    # the surface through its grid of points
    points, surface = surface_through_grid()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=(10, 8))
    rd.add_points(p, points, size=14)
    rd.frame(p, view=(0.6, -1.0, 0.8), zoom=1.2)
    rd.save(p, folder / "in_surface.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("interpolation: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
