"""The notions of the geometry of gbs: the examples of the pages of
`docs/sources/geometry/concepts`.

    python concepts.py            # runs the examples and checks their results
    python concepts.py --render   # also renders the figures of the pages

Basis functions and knots, rational curves, parametrizations, the classes, the tolerance on the
bounds and the errors raised.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys
import time

import numpy as np

import pygbs.gbs as gbs


# ---------------------------------------------------------------------------------------------
# basis functions and knots

DEGREE = 3
# flat knots of 7 cubic basis functions: simple knots at 1, 2 and 3
KNOTS = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0]
# the same with the knot 2 doubled: 8 basis functions
KNOTS_DOUBLE = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0]

POLES = [[0.0, 0.0], [1.0, 2.0], [2.0, -1.0], [3.0, 2.0],
         [4.0, -1.0], [5.0, 2.0], [6.0, 0.0], [7.0, 1.0]]


def basis(knots, degree, u, derivative=0):
    """The values at u of all the basis functions of `degree` on the flat `knots`."""
    count = len(knots) - degree - 1
    return [gbs.basis_function(u, i, degree, derivative, knots) for i in range(count)]


def knots_forms():
    """The two ways of writing the same knots."""
    # [knots]
    knots, mults = gbs.knots_and_mults(KNOTS_DOUBLE)
    print(knots)                            # [0.0, 1.0, 2.0, 3.0, 4.0]
    print(mults)                            # [4, 1, 2, 1, 4]
    flat = gbs.flat_knots(knots, mults)     # KNOTS_DOUBLE again
    # [/knots]
    return knots, mults, flat


def continuity():
    """The jumps of the derivatives of a cubic curve at a simple knot and at a double knot."""
    # [continuity]
    curve = gbs.BSCurve2d(POLES, KNOTS_DOUBLE, 3)
    eps = 1e-9
    jumps = {}
    for knot in (1.0, 2.0):                 # 1: simple knot, 2: double knot
        jumps[knot] = [
            math.dist(curve.value(knot + eps, d), curve.value(knot - eps, d))
            for d in range(4)
        ]
    # [/continuity]
    return curve, jumps


def knot_insertion():
    """A knot inserted: one more pole, the same curve."""
    # [insert]
    curve = gbs.BSCurve2d(POLES, KNOTS_DOUBLE, 3)
    refined = gbs.BSCurve2d(curve)          # a copy
    refined.insertKnot(1.5)
    print(len(curve.poles()), len(refined.poles()))     # 8 9
    # [/insert]
    return curve, refined


def high_degree():
    """A curve of degree 40 whose x is its parameter: the poles at the Greville abscissae."""
    # [high_degree]
    p = 40
    knots = [0.0] * (p + 1) + [0.25, 0.5, 0.75] + [1.0] * (p + 1)
    n = len(knots) - p - 1                  # 44 poles
    greville = [sum(knots[i + 1:i + p + 1]) / p for i in range(n)]
    curve = gbs.BSCurve2d([[g, 0.0] for g in greville], knots, p)
    start = time.perf_counter()
    x = curve.value(0.3)[0]                 # 0.3: x(u) = u
    elapsed = time.perf_counter() - start   # microseconds, not hours
    # [/high_degree]
    return curve, x, elapsed


# ---------------------------------------------------------------------------------------------
# rational curves

def quarter_circle():
    """A quarter of the unit circle, exact, and the polynomial curve of the same poles."""
    # [rational]
    poles = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
    weights = [1.0, math.sqrt(0.5), 1.0]
    knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
    arc = gbs.BSCurveRational2d(poles, knots, weights, 2)
    parabola = gbs.BSCurve2d(poles, knots, 2)

    print(arc.weights())            # [1.0, 0.7071..., 1.0]
    print(arc.polesProjected())     # the poles as given
    print(arc.poles())              # homogeneous: [w x, w y, w]
    # [/rational]
    return arc, parabola, poles, weights


# ---------------------------------------------------------------------------------------------
# parametrization

POINTS = [[0.0, 0.0], [0.3, 0.8], [0.5, 1.0], [3.0, 1.2], [3.4, 0.2], [6.0, 0.0]]

MODES = {
    "EQUALLY_SPACED": gbs.KnotsCalcMode.EQUALLY_SPACED,
    "CHORD_LENGTH": gbs.KnotsCalcMode.CHORD_LENGTH,
    "CENTRIPETAL": gbs.KnotsCalcMode.CENTRIPETAL,
}


def parametrizations():
    """The parameters given to POINTS by each mode, and the cubic curve through them."""
    # [modes]
    result = {}
    for name, mode in MODES.items():
        # the parameter of each point, brought to [0, 1]
        u = gbs.curve_parametrization(POINTS, mode, True)
        curve = gbs.interpolate_cn(POINTS, 3, mode)
        result[name] = (u, curve)
    # [/modes]
    return result


def bounds_and_arc_length():
    """The bounds of a curve changed, and the parameter of a given arc length."""
    # [bounds]
    curve = gbs.interpolate_cn(POINTS, 3, gbs.KnotsCalcMode.CENTRIPETAL)
    before = curve.value(0.25), curve.value(0.25, 1)
    curve.changeBounds(0.0, 10.0)
    after = curve.value(2.5), curve.value(2.5, 1)   # same point, derivative divided by 10
    # [/bounds]

    # [abscissa]
    # the parameter as a function of the length run from the start of the curve
    u_of_s = gbs.abs_curv(curve)
    total = u_of_s.bounds()[1]              # the length of the curve
    u = u_of_s.value(2.0)                   # the parameter 2 units of length away from the start
    # [/abscissa]
    return curve, before, after, u_of_s, total, u


def surface_poles():
    """The order of the poles of a surface."""
    # [surface]
    # 3 poles along u, 2 along v: the first row v = 0, then the second
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 1.0],
             [0.0, 1.0, 0.0], [1.0, 1.0, 1.0], [2.0, 1.0, 0.0]]
    surface = gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0], 2, 1)
    n_u = surface.nPolesU()                 # 3
    i, j = 2, 1
    pole = surface.poles()[i + n_u * j]     # the pole i along u, j along v
    # [/surface]
    return surface, poles, pole


# ---------------------------------------------------------------------------------------------
# tolerances and errors

def out_of_bounds():
    """What `value` accepts beyond the bounds of a curve."""
    # [bounds_tolerance]
    curve = gbs.BSCurve2d(POLES, KNOTS_DOUBLE, 3)       # on [0, 4]
    curve.value(4.0 + 1e-14)                # within knot_eps of the bound: evaluated as given
    curve.value(4.0 + 5e-14)                # within 4 knot_eps (bounds of 4): evaluated at 4
    try:
        curve.value(4.0 + 1e-12)
    except ValueError as error:
        message = str(error)                # "Curve eval 4.000000000001 out of bounds [ 0 , 4 ] ..."
    # [/bounds_tolerance]
    return message


def refused_constructions():
    """Three sets of poles and knots that do not make a curve; returns the number refused."""
    # [refused]
    refused = 0
    for poles, knots in (
        (POLES, KNOTS_DOUBLE[:-1]),                         # one knot missing
        (POLES, [0.0, 0.0, 0.0, 0.0, 2.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0]),   # not sorted
        (POLES[:3], [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),   # 3 poles for a cubic
    ):
        try:
            gbs.BSCurve2d(poles, knots, 3)
        except ValueError:
            refused += 1
    # [/refused]
    return refused


def verify():
    """Runs the examples and checks every result the pages state."""
    # basis functions: 7 of them, positive, of sum 1; at most degree + 1 are not zero at a parameter
    assert len(basis(KNOTS, DEGREE, 0.0)) == 7 and len(basis(KNOTS_DOUBLE, DEGREE, 0.0)) == 8
    for knots in (KNOTS, KNOTS_DOUBLE):
        for u in np.linspace(0.0, 4.0, 81):
            values = basis(knots, DEGREE, float(u))
            assert min(values) >= 0.0 and abs(sum(values) - 1.0) < 1e-14
            assert sum(v > 0.0 for v in values) <= DEGREE + 1
    # the values the page quotes at u = 1.5
    assert np.allclose(basis(KNOTS, DEGREE, 1.5), [0.0, 1 / 32, 15 / 32, 23 / 48, 1 / 48, 0.0, 0.0], atol=1e-15)
    # the first function is 1 at the first knot, the last at the last knot
    assert basis(KNOTS, DEGREE, 0.0)[0] == 1.0 and basis(KNOTS, DEGREE, 4.0)[-1] == 1.0

    knots, mults, flat = knots_forms()
    assert knots == [0.0, 1.0, 2.0, 3.0, 4.0] and mults == [4, 1, 2, 1, 4] and flat == KNOTS_DOUBLE
    assert gbs.unflat_knots(KNOTS) == [(0.0, 4), (1.0, 1), (2.0, 1), (3.0, 1), (4.0, 4)]

    # continuity: C2 at the simple knot (the third derivative jumps), C1 at the double knot (the
    # second derivative jumps)
    curve, jumps = continuity()
    assert max(jumps[1.0][:3]) < 1e-6 and jumps[1.0][3] > 1.0
    assert max(jumps[2.0][:2]) < 1e-6 and jumps[2.0][2] > 1.0
    # at a knot, value(u, d) is the derivative on the right
    assert math.dist(curve.value(2.0, 2), curve.value(2.0 + 1e-9, 2)) < 1e-6
    # an order above the degree gives zero
    assert curve.value(1.5, 4) == [0.0, 0.0]

    curve, refined = knot_insertion()
    assert (len(curve.poles()), len(refined.poles())) == (8, 9)
    assert refined.mults() == [4, 1, 1, 2, 1, 4]
    assert max(math.dist(curve.value(u), refined.value(u)) for u in np.linspace(0.0, 4.0, 41)) < 1e-14

    # degree 40: x(u) = u and x'(u) = 1 (the poles at the Greville abscissae), the basis a partition
    # of unity, each point in well under a millisecond (the recursion it replaced took hours)
    curve, x, elapsed = high_degree()
    assert abs(x - 0.3) < 1e-12 and elapsed < 1e-2
    for u in np.linspace(0.0, 1.0, 41):
        assert abs(curve.value(float(u))[0] - u) < 1e-12 and abs(curve.value(float(u), 1)[0] - 1.0) < 1e-10
    # (not with `basis` above: gbs.basis_function is the recursion itself, its cost doubling with
    # each degree) all the poles at one point: the curve stays there
    one = gbs.BSCurve2d([[1.0, 1.0]] * len(curve.poles()), curve.knotsFlats(), 40)
    assert all(math.dist(one.value(float(u)), [1.0, 1.0]) < 1e-13 for u in np.linspace(0.0, 1.0, 41))
    start = time.perf_counter()
    for u in np.linspace(0.0, 1.0, 1000):
        curve.value(float(u), 3)
    assert time.perf_counter() - start < 0.5

    # the rational quarter circle is on the circle, the polynomial curve is not
    arc, parabola, poles, weights = quarter_circle()
    assert max(abs(math.hypot(*arc.value(u)) - 1.0) for u in np.linspace(0.0, 1.0, 101)) < 1e-14
    assert parabola.value(0.5) == [0.75, 0.75]
    assert arc.polesProjected() == poles and arc.weights() == weights
    assert all(np.allclose(h, [w * p[0], w * p[1], w]) for h, p, w in zip(arc.poles(), poles, weights))
    # the parameter is not the angle: at u = 0.25 the angle is 21.6 degrees, not 22.5
    assert abs(math.degrees(math.atan2(arc.value(0.25)[1], arc.value(0.25)[0])) - 21.598) < 1e-3

    # parametrizations: each curve passes through each point at its parameter
    result = parametrizations()
    for u, crv in result.values():
        assert crv.bounds() == [0.0, 1.0] and u[0] == 0.0 and u[-1] == 1.0
        assert max(math.dist(crv.value(t), q) for t, q in zip(u, POINTS)) < 1e-14
    assert np.allclose(result["EQUALLY_SPACED"][0], [0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    assert np.allclose(result["CHORD_LENGTH"][0], [0.0, 0.1166, 0.1552, 0.4973, 0.6442, 1.0], atol=5e-5)
    assert np.allclose(result["CENTRIPETAL"][0], [0.0, 0.1624, 0.2558, 0.5340, 0.7163, 1.0], atol=5e-5)
    # the chord lengths themselves when not brought to [0, 1]
    chords = gbs.curve_parametrization(POINTS, gbs.KnotsCalcMode.CHORD_LENGTH, False)
    assert abs(chords[-1] - sum(math.dist(a, b) for a, b in zip(POINTS, POINTS[1:]))) < 1e-14

    curve, before, after, u_of_s, total, u = bounds_and_arc_length()
    assert curve.bounds() == [0.0, 10.0]
    assert math.dist(before[0], after[0]) < 1e-14
    assert math.dist(before[1], [10.0 * x for x in after[1]]) < 1e-12
    # the function of the curvilinear abscissa is an approximation: 1e-4 here
    assert abs(total - gbs.length(curve)) < 1e-4
    assert abs(gbs.length(curve, 0.0, u) - 2.0) < 5e-4

    surface, poles, pole = surface_poles()
    assert (surface.nPolesU(), surface.nPolesV()) == (3, 2) and pole == [2.0, 1.0, 0.0]
    assert surface.value(1.0, 0.0) == poles[2] and surface.value(0.0, 1.0) == poles[3]
    assert surface.isoV(0.0).poles() == poles[:3] and surface.isoU(0.0).poles() == [poles[0], poles[3]]
    # pole(i, j): i along u, j along v
    assert surface.pole(2, 1) == pole and surface.pole(2, 0) == poles[2] and surface.pole(0, 1) == poles[3]
    # each index is checked against its own range
    for i, j in ((3, 0), (0, 2)):
        try:
            surface.pole(i, j)
        except IndexError:
            pass
        else:
            raise AssertionError("pole checks each index against its own range")
    surface.set_pole(2, 1, [2.0, 1.0, 0.5])
    assert surface.pole(2, 1) == [2.0, 1.0, 0.5] and surface.poles()[:5] == poles[:5]

    # classes
    assert issubclass(gbs.BSCurve3d, gbs.Curve3d) and issubclass(gbs.BSCurveRational3d, gbs.Curve3d)
    assert not issubclass(gbs.BSCurveRational3d, gbs.BSCurve3d)
    assert issubclass(gbs.LineCurve, gbs.Curve3d) and issubclass(gbs.Plane, gbs.Surface3d)
    assert issubclass(gbs.SurfaceOfRevolution, gbs.Surface3d) and issubclass(gbs.OffsetSurface, gbs.Surface3d)
    assert not issubclass(gbs.BSCfunction, gbs.Curve1d)

    assert "Curve eval 4.000000000001 out of bounds [ 0 , 4 ]" in out_of_bounds()
    curve = gbs.BSCurve2d(POLES, KNOTS_DOUBLE, 3)
    assert list(curve.value(4.0 + 5e-14)) == list(curve.value(4.0))     # brought onto the bound
    assert list(curve.value(4.0 + 1e-14)) != list(curve.value(4.0))     # within knot_eps: as given
    assert refused_constructions() == 3


def render(out=None):
    """Renders the figures of the pages into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)
    us = np.linspace(0.0, 4.0, 401)

    # the basis functions, with simple knots then with a double knot
    for knots, name in ((KNOTS, "co_basis.png"), (KNOTS_DOUBLE, "co_basis_double.png")):
        fig, ax = rd.figure(size=(1200, 520))
        values = np.array([basis(knots, DEGREE, float(u)) for u in us])
        colors = rd.PALETTE + ["#8d6e63", "#444444"]
        for i in range(values.shape[1]):
            ax.plot(us, values[:, i], color=colors[i], lw=2, label=f"$N_{{{i},3}}$")
        for k in sorted(set(knots)):
            ax.axvline(k, color="#bbbbbb", lw=0.8, zorder=0)
        ax.set_xlabel("u")
        ax.set_xticks(sorted(set(knots)))
        ax.set_ylim(0.0, 1.22)
        ax.set_yticks([0.0, 0.5, 1.0])
        ax.legend(ncol=values.shape[1], loc="upper center", frameon=False, fontsize=9)
        rd.save_figure(fig, folder / name)

    # a curve with a double knot: its control polygon, and the points at the knots
    curve, _ = continuity()
    fig, ax = rd.figure(size=(1200, 560))
    pts = rd.curve_points(curve, 300)
    poles = np.array(curve.poles())
    ax.plot(poles[:, 0], poles[:, 1], "-o", color=rd.POLYGON, lw=1, ms=4)
    ax.plot(pts[:, 0], pts[:, 1], color=rd.CURVE, lw=2.5)
    for k, m in zip(curve.knots(), curve.mults()):
        p = curve.value(k)
        ax.plot(p[0], p[1], "o", color=rd.ACCENT if m == 2 else rd.POINT, ms=9 if m == 2 else 6)
        ax.annotate(f"u = {k:g}", p, textcoords="offset points", xytext=(6, 8), fontsize=9)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "co_double_knot.png")

    # the quarter circle and the polynomial curve of the same poles
    arc, parabola, poles, weights = quarter_circle()
    fig, ax = rd.figure(size=(900, 800))
    t = np.linspace(0.0, math.pi / 2, 100)
    a, b = rd.curve_points(arc, 100), rd.curve_points(parabola, 100)
    ax.plot(*np.array(poles).T, "-o", color=rd.POLYGON, lw=1, ms=5)
    ax.plot(b[:, 0], b[:, 1], "--", color=rd.PALETTE[1], lw=2, label="all weights 1")
    ax.plot(a[:, 0], a[:, 1], color=rd.CURVE, lw=2.5, label=r"middle weight $\sqrt{2}/2$")
    for p, w in zip(poles, weights):
        ax.annotate(f"w = {w:.4g}", p, textcoords="offset points", xytext=(8, 6), fontsize=10)
    ax.plot(0.0, 0.0, "+", color="#888888")
    ax.set_aspect("equal")
    ax.set_xlim(-0.08, 1.3)
    ax.set_ylim(-0.08, 1.15)
    ax.legend(loc="lower left", frameon=False)
    rd.save_figure(fig, folder / "co_rational.png")

    # the three parametrizations: the curves, then their speeds
    result = parametrizations()
    fig, ax = rd.figure(size=(1200, 520))
    for k, (name, (u, crv)) in enumerate(result.items()):
        pts = rd.curve_points(crv, 300)
        ax.plot(pts[:, 0], pts[:, 1], color=rd.PALETTE[k], lw=2, label=name)
    ax.plot(*np.array(POINTS).T, "o", color=rd.POINT, ms=7, zorder=5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.legend(loc="upper right", frameon=False)
    rd.save_figure(fig, folder / "co_parametrization.png")

    fig, ax = rd.figure(size=(1200, 520))
    ts = np.linspace(0.0, 1.0, 301)
    for k, (name, (u, crv)) in enumerate(result.items()):
        ax.plot(ts, [math.hypot(*crv.value(float(t), 1)) for t in ts], color=rd.PALETTE[k], lw=2, label=name)
        ax.plot(u, [math.hypot(*crv.value(t, 1)) for t in u], "o", color=rd.PALETTE[k], ms=5)
    ax.set_xlabel("u")
    ax.set_ylabel("|C'(u)|")
    ax.set_ylim(0.0, None)
    ax.legend(frameon=False)
    rd.save_figure(fig, folder / "co_speed.png")

    # the net of poles of a surface, numbered
    surface, poles, _ = surface_poles()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=(4, 2))
    for j in range(2):
        rd.add_polygon(p, poles[3 * j:3 * j + 3])
    for i in range(3):
        rd.add_polygon(p, [poles[i], poles[i + 3]])
    p.add_point_labels(np.array(poles), [f"{k}" for k in range(6)], font_size=28, text_color="black",
                       shape=None, show_points=False, always_visible=True)
    rd.frame(p, view=(0.35, -1.0, 1.1), zoom=1.2)
    rd.save(p, folder / "co_surface_poles.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the pages")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("concepts: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
