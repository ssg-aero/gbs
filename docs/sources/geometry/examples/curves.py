"""Curves: the examples of the chapter `docs/sources/geometry/guide/02_curves.md`.

    python curves.py            # runs the examples and checks their results
    python curves.py --render   # also renders the figures of the chapter

A B-spline curve is read, evaluated and edited (knots, degree, trimming, reversal); then the
curves built on another curve: trimmed, reversed, extended, reparametrized, offset, on a surface.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import pickle
import sys

import numpy as np

import pygbs.gbs as gbs

# True when the pygbs module loaded has the corrections made after the documented version (the
# defects of docs/sources/geometry/limits.md): the checks below then expect the corrected results
FIXED = gbs.rotate([1.0, 0.0], 0.0) is not None
# True when the module has the corrections of the review of pull request 247 as well
REVIEWED = hasattr(gbs.BSCurve2d, "set_pole")

POLES = [[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.5], [6.0, 0.0], [7.0, 2.0]]
KNOTS = [0.0, 0.0, 0.0, 0.0, 1 / 3, 2 / 3, 1.0, 1.0, 1.0, 1.0]


def base_curve():
    """The cubic curve of the plane used through the chapter: 6 poles, 3 spans."""
    return gbs.BSCurve2d(POLES, KNOTS, 3)


def reading():
    """What a B-spline curve gives of itself."""
    # [reading]
    curve = base_curve()
    curve.degree()          # 3
    curve.bounds()          # [0.0, 1.0]
    curve.poles()           # the 6 poles
    curve.pole(1)           # [1.0, 2.0]
    curve.knotsFlats()      # the 10 flat knots
    curve.knots()           # [0.0, 1/3, 2/3, 1.0]
    curve.mults()           # [4, 1, 1, 4]
    # [/reading]
    return curve


def evaluating():
    """Points and derivatives, one at a time and many at once."""
    curve = base_curve()
    # [evaluating]
    point = curve.value(0.5)                # a point: a list of 2 numbers
    first = curve.value(0.5, 1)             # the first derivative
    second = curve(0.5, 2)                  # a curve can be called: the same as value
    start, end = curve.begin(), curve.end()             # the points at the bounds
    end_tangent = curve.end(1)

    # many parameters at once: a NumPy array, one row per parameter
    us = np.linspace(0.0, 1.0, 101)
    points = curve.value(us)                # shape (101, 2)
    tangents = curve.value(us, 1)

    # derivatives with respect to the arc length
    unit_tangent = curve.d_dm(0.5)          # of length 1
    curvature_vector = curve.d_dm2(0.5)     # normal to the curve, of length the curvature
    # [/evaluating]
    return dict(point=point, first=first, second=second, start=start, end=end, end_tangent=end_tangent,
                points=points, tangents=tangents, unit_tangent=unit_tangent, curvature_vector=curvature_vector)


def refining():
    """A knot inserted, the degree raised: more poles, the same curve."""
    curve = base_curve()
    # [refining]
    with_knot = gbs.BSCurve2d(curve)        # a copy: the methods below edit in place
    with_knot.insertKnot(0.5)               # 7 poles
    with_knot.insertKnot(0.85, 2)           # twice: 9 poles

    raised = gbs.BSCurve2d(curve)
    raised.increaseDegree()                 # degree 4, 9 poles
    # [/refining]
    return curve, with_knot, raised


def simplifying():
    """Knots removed and the degree lowered, within a tolerance."""
    curve = base_curve()
    # [simplifying]
    refined = gbs.BSCurve2d(curve)
    refined.insertKnot(0.5)
    refined.removeKnot(0.5, 1e-9)           # removed: the curve does not need it
    refined.removeKnot(1 / 3, 1e-9)         # kept: removing it would move the curve

    raised = gbs.BSCurve2d(curve)
    raised.increaseDegree()
    ok, bound = raised.reduceDegree(1e-9)   # True: back to the cubic curve

    cubic = gbs.BSCurve2d(curve)
    refused, needed = cubic.reduceDegree(1e-3)      # False, 0.345: unchanged
    # [/simplifying]
    return dict(refined=refined, raised=raised, ok=ok, bound=bound, cubic=cubic, refused=refused, needed=needed)


def cutting():
    """A curve trimmed, reversed, moved to other bounds, its poles replaced."""
    curve = base_curve()
    # [cutting]
    piece = gbs.BSCurve2d(curve)
    piece.trim(0.2, 0.7)                    # the part between 0.2 and 0.7, with its own poles

    back = curve.reversed()                 # a new curve, run the other way
    again = gbs.BSCurve2d(curve)
    again.reverse()                         # the same, in place

    moved = gbs.BSCurve2d(curve)
    poles = [[x, y + 1.0] for x, y in moved.poles()]
    moved.copyPoles(poles)                  # same number of poles
    # [/cutting]
    return dict(piece=piece, back=back, again=again, moved=moved)


def scalar_function():
    """A B-spline whose values are numbers."""
    # [function]
    # a law going from 0.2 to 0.1 through a bump
    law = gbs.BSCfunction([0.2, 0.5, 0.1], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)
    law.value(0.5)          # 0.325
    law(0.5, 1)             # its derivative: -0.1
    # [/function]
    return law


def derived_curves():
    """Curves defined from another curve, which they share."""
    curve = base_curve()
    law = scalar_function()
    # [derived]
    part = gbs.CurveTrimmed2d(curve, 0.2, 0.7)      # the same points, on [0.2, 0.7]
    other_way = gbs.CurveReversed2d(curve)          # value(u) is curve.value(1 - u)
    beyond = gbs.CurveExtended2d(curve)             # continued by its end tangents
    held = gbs.CurveExtended2d(curve, True)         # or held at its end points

    # the curve run by another parameter m: the point at m is curve.value(f(m))
    f = gbs.BSCfunction([0.0, 0.1, 1.0], [0.0, 0.0, 0.0, 2.0, 2.0, 2.0], 2)
    slow_start = gbs.CurveReparametrized2d(curve, f)        # on [0, 2]
    # [/derived]

    # [offset]
    # at the distance 0.3 on the left of the curve
    def distance(u, d):
        return 0.3 if d == 0 else 0.0       # the distance and its derivatives of order d

    parallel = gbs.CurveOffset2d_func(curve, distance)
    # at a distance that varies along the curve, given by a BSCfunction
    varying = gbs.CurveOffset2d_bs(curve, law)
    # [/offset]
    return dict(curve=curve, part=part, other_way=other_way, beyond=beyond, held=held, f=f,
                slow_start=slow_start, parallel=parallel, varying=varying, law=law)


def lines_and_circles():
    """The line and the circle of the plane."""
    # [lines]
    line = gbs.Line2d([0.0, 0.0], [2.0, 2.0])       # through two points; unbounded
    line.value(1.0)                                 # at the distance 1 from the first point
    circle = gbs.Circle2d(2.0, [1.0, 1.0])          # radius, centre; on [0, 2 pi]
    circle.value(math.pi / 2)                       # [1.0, 3.0]
    # [/lines]
    return line, circle


def curve_on_surface():
    """A curve of the parameter plane of a surface, carried onto the surface."""
    # [on_surface]
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0]]
    knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
    surface = gbs.BSSurface3d(poles, knots, knots, 2, 2)
    # a curve of the (u, v) plane, within the bounds of the surface
    uv = gbs.interpolate_cn([[0.1, 0.1], [0.8, 0.3], [0.3, 0.6], [0.9, 0.9]], 3,
                            gbs.KnotsCalcMode.CHORD_LENGTH)
    on_surface = gbs.CurveOnSurface3d(uv, surface)
    point = on_surface.value(0.5)           # surface.value(u, v) with (u, v) = uv.value(0.5)
    # [/on_surface]
    return surface, uv, on_surface, point


def check_curve_on_surface():
    """The derivatives of the curve on a surface, against finite differences."""
    _, _, on_surface, _ = curve_on_surface()
    h = 1e-6
    first = [(a - b) / (2 * h) for a, b in zip(on_surface.value(0.5 + h), on_surface.value(0.5 - h))]
    second = [(a - b) / (2 * h) for a, b in zip(on_surface.value(0.5 + h, 1), on_surface.value(0.5 - h, 1))]
    assert math.dist(on_surface.value(0.5, 1), first) < 1e-8
    assert np.allclose(second, [-1.186, 1.122, -13.606], atol=1e-3)
    if FIXED:
        assert math.dist(on_surface.value(0.5, 2), second) < 1e-7
    else:
        # the second derivative of the documented version is wrong
        assert np.allclose(on_surface.value(0.5, 2), [-1.186, -1.186, -13.815], atol=1e-3)
    try:
        on_surface.value(0.5, 3)
    except RuntimeError:
        pass
    else:
        raise AssertionError("a curve on a surface gives two derivatives only")


def verify():
    """Runs the chapter and checks every result it states."""
    curve = reading()
    assert curve.degree() == 3 and curve.bounds() == [0.0, 1.0]
    assert curve.poles() == POLES and curve.pole(1) == [1.0, 2.0]
    # pole returns a copy; set_pole, added after the documented version, replaces a pole
    curve.pole(1)[0] = 9.0
    assert curve.pole(1) == [1.0, 2.0]
    if REVIEWED:
        edited = base_curve()
        edited.set_pole(1, [1.0, 2.5])
        assert edited.pole(1) == [1.0, 2.5] and edited.poles()[2:] == POLES[2:]
    assert curve.knotsFlats() == KNOTS and curve.knots() == [0.0, 1 / 3, 2 / 3, 1.0] and curve.mults() == [4, 1, 1, 4]

    r = evaluating()
    assert r["start"] == POLES[0] and r["end"] == POLES[-1]
    assert r["second"] == curve.value(0.5, 2)
    # at the ends of a clamped curve, the tangent is along the last side of the polygon:
    # degree / (last span) times the side
    assert np.allclose(r["end_tangent"], [9.0, 18.0])
    assert r["points"].shape == (101, 2) and r["tangents"].shape == (101, 2)
    assert np.allclose(r["points"][50], r["point"]) and np.allclose(r["tangents"][50], r["first"])
    t, k = r["unit_tangent"], r["curvature_vector"]
    assert abs(math.hypot(*t) - 1.0) < 1e-14 and abs(t[0] * k[0] + t[1] * k[1]) < 1e-12
    d1, d2 = r["first"], curve.value(0.5, 2)
    assert abs(math.hypot(*k) - abs(d1[0] * d2[1] - d1[1] * d2[0]) / math.hypot(*d1) ** 3) < 1e-12

    def gap(a, b, n=101):
        u1, u2 = b.bounds()
        return max(math.dist(a.value(u), b.value(u)) for u in np.linspace(u1, u2, n))

    # raising the degree: exact up to 12; beyond, only with the corrections
    for degree, wrong in ((12, None), (13, 13.667), (14, 397.03)):
        high = base_curve()
        high.increaseDegree(degree - 3)
        assert high.degree() == degree
        if FIXED or wrong is None:
            assert gap(high, curve) < 1e-13
        else:
            assert abs(gap(high, curve) - wrong) < 0.01

    curve, with_knot, raised = refining()
    assert len(with_knot.poles()) == 9 and with_knot.mults() == [4, 1, 1, 1, 2, 4] and gap(curve, with_knot) < 1e-14
    assert raised.degree() == 4 and len(raised.poles()) == 9 and raised.mults() == [5, 2, 2, 5]
    assert gap(curve, raised) < 1e-14

    r = simplifying()
    assert r["refined"].mults() == [4, 1, 1, 4] and gap(curve, r["refined"]) < 1e-14
    assert r["ok"] and r["bound"] < 1e-14 and r["raised"].degree() == 3 and len(r["raised"].poles()) == 6
    assert not r["refused"] and abs(r["needed"] - 0.3448) < 1e-4 and r["cubic"].degree() == 3
    assert r["cubic"].poles() == POLES

    r = cutting()
    assert r["piece"].bounds() == [0.2, 0.7] and len(r["piece"].poles()) == 6 and gap(curve, r["piece"]) < 1e-14
    assert r["back"].bounds() == [0.0, 1.0] and r["back"].poles() == r["again"].poles()
    assert max(math.dist(r["back"].value(u), curve.value(1.0 - u)) for u in np.linspace(0.0, 1.0, 21)) < 1e-14
    assert max(abs(r["moved"].value(u)[1] - curve.value(u)[1] - 1.0) for u in np.linspace(0.0, 1.0, 21)) < 1e-14
    try:
        r["moved"].copyPoles(POLES[:-1])
    except ValueError:
        pass
    else:
        raise AssertionError("copyPoles must refuse another number of poles")
    # a curve can be pickled
    assert pickle.loads(pickle.dumps(curve)).poles() == POLES

    law = scalar_function()
    assert abs(law.value(0.5) - 0.325) < 1e-15 and abs(law(0.5, 1) + 0.1) < 1e-14 and law.bounds() == [0.0, 1.0]

    r = derived_curves()
    assert r["part"].bounds() == [0.2, 0.7] and r["part"].value(0.5) == curve.value(0.5)
    assert r["other_way"].bounds() == [0.0, 1.0] and r["other_way"].value(0.3) == curve.value(0.7)
    assert np.allclose(r["other_way"].value(0.3, 1), [-x for x in curve.value(0.7, 1)])
    # beyond the end: the end point plus (u - 1) times the end tangent
    assert np.allclose(r["beyond"].value(1.5), [7.0 + 0.5 * 9.0, 2.0 + 0.5 * 18.0])
    assert r["held"].value(1.5) == [7.0, 2.0] and r["beyond"].value(0.4) == curve.value(0.4)
    assert r["slow_start"].bounds() == [0.0, 2.0]
    assert math.dist(r["slow_start"].value(1.0), curve.value(r["f"].value(1.0))) < 1e-14
    # the offsets: on the left of the curve, at the distance asked
    for u in np.linspace(0.0, 1.0, 21):
        p, tg = curve.value(u), curve.value(u, 1)
        n = [-tg[1] / math.hypot(*tg), tg[0] / math.hypot(*tg)]
        assert math.dist(r["parallel"].value(u), [p[0] + 0.3 * n[0], p[1] + 0.3 * n[1]]) < 1e-13
        d = r["law"].value(u)
        assert math.dist(r["varying"].value(u), [p[0] + d * n[0], p[1] + d * n[1]]) < 1e-13
    # the derivative of an offset is exact: compared with a finite difference
    h = 1e-6
    fd = (np.array(r["varying"].value(0.4 + h)) - np.array(r["varying"].value(0.4 - h))) / (2 * h)
    assert np.allclose(r["varying"].value(0.4, 1), fd, atol=1e-7)

    line, circle = lines_and_circles()
    assert np.allclose(line.value(1.0), [math.sqrt(0.5), math.sqrt(0.5)])
    assert circle.bounds() == [0.0, 2 * math.pi] and np.allclose(circle.value(math.pi / 2), [1.0, 3.0])
    assert np.allclose(circle.value(0.0, 1), [0.0, 2.0])

    surface, uv, on_surface, point = curve_on_surface()
    assert on_surface.bounds() == uv.bounds()
    check_curve_on_surface()
    for u in np.linspace(0.0, 1.0, 21):
        assert on_surface.value(u) == surface.value(*uv.value(u))
    fd = (np.array(on_surface.value(0.5 + h)) - np.array(on_surface.value(0.5 - h))) / (2 * h)
    assert np.allclose(on_surface.value(0.5, 1), fd, atol=1e-7)


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)

    def plane(ax, crv, color=rd.CURVE, lw=2.5, n=300, **kw):
        pts = rd.curve_points(crv, n, kw.pop("bounds", None))
        ax.plot(pts[:, 0], pts[:, 1], color=color, lw=lw, **kw)

    def polygon(ax, crv, color=rd.POLYGON, **kw):
        poles = np.array(crv.poles())
        ax.plot(poles[:, 0], poles[:, 1], "-o", color=color, lw=1, ms=5, **kw)

    def clean(ax):
        ax.set_aspect("equal")
        ax.axis("off")

    # the curve, its polygon and the points at its knots
    curve = base_curve()
    fig, ax = rd.figure(size=(1200, 560))
    polygon(ax, curve)
    plane(ax, curve)
    for k in curve.knots():
        ax.plot(*curve.value(k), "o", color=rd.POINT, ms=7)
        ax.annotate(f"u = {k:.3g}", curve.value(k), textcoords="offset points", xytext=(8, -14), fontsize=9)
    clean(ax)
    rd.save_figure(fig, folder / "cu_curve.png")

    # knots inserted, degree raised: the polygons
    curve, with_knot, raised = refining()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(8, 3.6), dpi=150)
    for ax, other, title in ((axes[0], with_knot, "knots inserted at 0.5 and 0.85 (twice)"),
                             (axes[1], raised, "degree raised to 4")):
        polygon(ax, curve, color="#bbbbbb")
        polygon(ax, other, color=rd.PALETTE[1])
        plane(ax, curve)
        ax.set_title(title, fontsize=10)
        clean(ax)
    rd.save_figure(fig, folder / "cu_refine.png")

    # trimmed, and extended
    r = cutting()
    d = derived_curves()
    fig, ax = rd.figure(size=(1200, 620))
    plane(ax, d["beyond"], color=rd.PALETTE[1], lw=1.5, bounds=(-0.06, 1.06), ls="--")
    plane(ax, curve, color="#999999", lw=2)
    plane(ax, r["piece"])
    polygon(ax, r["piece"])
    clean(ax)
    rd.save_figure(fig, folder / "cu_trim_extend.png")

    # the offsets
    fig, ax = rd.figure(size=(1200, 620))
    plane(ax, curve, color="#555555", lw=2)
    plane(ax, d["parallel"], color=rd.PALETTE[1], lw=2)
    plane(ax, d["varying"], color=rd.CURVE, lw=2.5)
    for u in np.linspace(0.0, 1.0, 21):
        a, b = curve.value(float(u)), d["varying"].value(float(u))
        ax.plot([a[0], b[0]], [a[1], b[1]], color=rd.CURVE, lw=0.7)
    clean(ax)
    rd.save_figure(fig, folder / "cu_offset.png")

    # a curve on a surface
    surface, uv, on_surface, point = curve_on_surface()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=(5, 5))
    rd.add_curve(p, on_surface, width=6)
    rd.add_points(p, [point], color=rd.ACCENT, size=20)
    rd.frame(p, view=(0.6, -1.0, 0.9), zoom=1.0)
    rd.save(p, folder / "cu_on_surface.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("curves: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
