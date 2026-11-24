"""Editing and joining: the examples of the chapter
`docs/sources/geometry/guide/08_editing_and_joining.md`.

    python joining.py            # runs the examples and checks their results
    python joining.py --render   # also renders the figures of the chapter

Curves joined end to end, connected by a smooth bridge, extended; surfaces split, joined and
extended; a curve and a surface moved to pass through a point.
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
# True when gbs.join takes a tolerance on the distance between the two ends, added after the
# documented version
JOIN_TOLERANCE = "tol:" in gbs.join.__doc__

CHORD = gbs.KnotsCalcMode.CHORD_LENGTH


def two_curves():
    """Two cubic curves, the second starting where the first ends, at an angle."""
    first = gbs.interpolate_cn([[0.0, 0.0], [1.0, 0.8], [2.0, 0.6], [3.0, 1.2]], 3, CHORD)
    second = gbs.interpolate_cn([[3.0, 1.2], [4.0, 1.9], [5.0, 1.0], [6.5, 1.4]], 3, CHORD)
    return first, second


def joining():
    """Two curves as one."""
    first, second = two_curves()
    # [join]
    whole = gbs.join(first, second)
    whole.bounds()              # [0.0, 2.0]: the parameters of the second curve follow the first
    whole.mults()               # [4, 3, 4]: a knot of multiplicity 3 where they meet
    # [/join]

    # [join_curves]
    # a curve cut in two at u = 0.45 ...
    curve = gbs.interpolate_cn([[0.0, 0.0], [1.0, 0.8], [2.0, 0.6], [3.0, 1.2],
                                [4.0, 1.9], [5.0, 1.0], [6.5, 1.4]], 3, CHORD)
    left, right = gbs.BSCurve2d(curve), gbs.BSCurve2d(curve)
    left.trim(0.0, 0.45)
    right.trim(0.45, 1.0)
    # ... and joined again: the knot of the cut is removed, within the tolerance
    again = gbs.join_curves(left, right, 1e-9)
    again.knots_removed         # 3: the curve is smooth again
    again.deviation             # the move of the curve, about 1e-15
    again.curve                 # the curve itself

    kept = gbs.join_curves(first, second, 1e-9)     # these two meet at an angle
    kept.knots_removed          # 0: nothing can be removed
    # [/join_curves]
    return dict(first=first, second=second, whole=whole, curve=curve, left=left, right=right,
                again=again, kept=kept)


def connecting():
    """A smooth bridge between two curves that do not touch."""
    # [connect]
    first = gbs.interpolate_cn([[0.0, 0.0], [1.0, 0.8], [2.0, 0.9], [3.0, 0.5]], 3, CHORD)
    second = gbs.interpolate_cn([[4.5, 0.1], [5.5, 0.4], [6.5, 0.3], [7.5, 0.6]], 3, CHORD)
    # the bridge takes the derivatives of the curves as they are: bring both to their arc length
    first.changeBounds(0.0, gbs.length(first))
    second.changeBounds(0.0, gbs.length(second))
    bridge = gbs.c3_connect(first, second)      # from the end of the first to the start of the second
    bridge.degree()             # 7
    one = gbs.join(gbs.join(first, bridge), second)
    # [/connect]
    return first, second, bridge, one


def extending():
    """A curve made longer."""
    first, _ = two_curves()
    # [extend]
    # by a length of 1 at its end: (curve, length, at_end, relative, natural_end)
    longer = gbs.extended(first, 1.0, True, False, True)
    longer.bounds()             # [0.0, 1.19]: the same curve on [0, 1], more beyond
    # by half its length, at its start
    before = gbs.extended(first, 0.5, False, True, True)
    # up to a point
    reaching = gbs.extended_to_point(first, [4.0, 0.5], True, True)
    # the added piece alone
    piece = gbs.extention_to_point(first, [4.0, 0.5], 1.0, True)
    # [/extend]
    return dict(first=first, longer=longer, before=before, reaching=reaching, piece=piece)


POLES = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
         [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
         [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]


def base_surface():
    return gbs.BSSurface3d(POLES, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)


def surfaces():
    """A surface split, joined again, and extended."""
    surface = base_surface()
    # [split]
    low, high = gbs.split_u(surface, 0.4)       # the parts u < 0.4 and u > 0.4
    # joined again along the side they share; the knot of the cut is removed within the tolerance
    joined = gbs.join_surfaces(low, high, 1e-9)
    joined.surface              # the surface
    joined.knots_removed        # 3
    joined.side_a, joined.side_b        # SurfaceSide.u_max of low, SurfaceSide.u_min of high
    # [/split]

    # [extend_surface]
    # up to a curve, beyond the side u = 1
    target = gbs.BSCurve3d([[4.0, 0.0, 0.2], [4.2, 1.0, 0.8], [4.0, 2.0, 0.3]],
                           [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)
    to_curve = gbs.extended_to_curve(surface, target, True)
    # across v, by the same polynomials: 0.2 before v = 0 and 0.3 after v = 1
    wider = gbs.extrapolated_v(surface, [0.2, 0.3])
    wider.bounds()              # [0.0, 1.0, -0.2, 1.3]
    # [/extend_surface]
    return dict(surface=surface, low=low, high=high, joined=joined, target=target, to_curve=to_curve, wider=wider)


def shaping():
    """A curve and a surface pulled to a point."""
    # [shape]
    curve = gbs.BSCurve2d([[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.5], [6.0, 0.0], [7.0, 2.0]],
                          [0.0, 0.0, 0.0, 0.0, 1 / 3, 2 / 3, 1.0, 1.0, 1.0, 1.0], 3)
    pulled = gbs.moved_to_point(curve, [3.0, 2.5], 0.5)     # passes through the point at u = 0.5
    # near an end, with the end poles held
    held = gbs.moved_to_point(curve, [0.5, 0.0], 0.05, True)

    surface = base_surface()
    raised = gbs.moved_to_point(surface, [1.5, 1.0, 1.2], 0.5, 0.5)
    # several constraints at once on a surface: (u, v, value, order along u, order along v)
    both = gbs.moved_to_constraints(surface, [(0.25, 0.5, [0.75, 1.0, 1.2], 0, 0),
                                              (0.75, 0.5, [2.25, 1.0, 0.2], 0, 0)])
    # [/shape]
    return dict(curve=curve, pulled=pulled, held=held, surface=surface, raised=raised, both=both)


def verify():
    """Runs the chapter and checks every result it states."""
    r = joining()
    first, second, whole = r["first"], r["second"], r["whole"]
    assert whole.bounds() == [0.0, 2.0] and whole.mults() == [4, 3, 4] and len(whole.poles()) == 7
    ts = np.linspace(0.0, 1.0, 21)
    assert max(math.dist(whole.value(t), first.value(t)) for t in ts) < 1e-14
    assert max(math.dist(whole.value(1.0 + t), second.value(t)) for t in ts) < 1e-14
    # the tangent jumps at the junction
    assert math.dist(whole.value(1.0 - 1e-9, 1), whole.value(1.0 + 1e-9, 1)) > 1.0
    again = r["again"]
    assert again.knots_removed == 3 and again.deviation < 1e-13
    assert len(again.curve.poles()) == len(r["curve"].poles()) and again.curve.mults() == r["curve"].mults()
    assert max(math.dist(again.curve.value(t), r["curve"].value(t)) for t in ts) < 1e-13
    assert r["kept"].knots_removed == 0 and r["kept"].curve.mults() == [4, 3, 4]
    # curves that do not meet: join_curves returns None; join averages the two ends without a word
    far = gbs.interpolate_cn([[3.5, 1.2], [4.0, 1.9], [5.0, 1.0], [6.5, 1.4]], 3, CHORD)
    assert gbs.join_curves(first, far, 1e-6) is None
    assert math.dist(gbs.join(first, far).value(1.0), [3.25, 1.2]) < 1e-14
    if JOIN_TOLERANCE:
        # with a tolerance, join refuses curves whose ends are farther apart
        assert gbs.join(first, second, tol=1e-6).poles() == whole.poles()
        try:
            gbs.join(first, far, tol=1e-6)
        except ValueError as error:
            assert "do not meet" in str(error)
        else:
            raise AssertionError("join with a tolerance refuses curves that do not meet")

    first, second, bridge, one = connecting()
    assert bridge.degree() == 7 and len(bridge.poles()) == 8
    for d in range(4):
        assert math.dist(bridge.begin(d), first.end(d)) < 1e-12 and math.dist(bridge.end(d), second.begin(d)) < 1e-12
    # the three curves as one: continuous with its first three derivatives across the two junctions
    k1, k2 = one.knots()[1], one.knots()[2]
    for k in (k1, k2):
        for d in range(4):
            assert math.dist(one.value(k - 1e-9, d), one.value(k + 1e-9, d)) < 1e-4

    r = extending()
    first, longer = r["first"], r["longer"]
    assert longer.bounds()[0] == 0.0 and abs(longer.bounds()[1] - 1.1855) < 1e-3
    assert max(math.dist(longer.value(t), first.value(t)) for t in ts) < 1e-14
    assert abs(gbs.length(longer) - gbs.length(first) - 1.0) < 2e-3
    # C2 where the extension starts, and a zero second derivative at its far end
    for d in (1, 2):
        assert math.dist(longer.value(1.0 - 1e-9, d), longer.value(1.0 + 1e-9, d)) < 1e-5
    assert math.hypot(*longer.end(2)) < 1e-9
    before = r["before"]
    assert before.bounds()[1] == 1.0 and before.bounds()[0] < 0.0 and math.dist(before.end(), first.end()) < 1e-14
    assert abs(gbs.length(before) / gbs.length(first) - 1.5) < 0.06
    assert math.dist(r["reaching"].end(), [4.0, 0.5]) < 1e-14
    piece = r["piece"]
    assert math.dist(piece.begin(), first.end()) < 1e-14 and math.dist(piece.end(), [4.0, 0.5]) < 1e-14

    def gap(a, b, box):
        u1, u2, v1, v2 = box
        return max(math.dist(a.value(u, v), b.value(u, v)) for u in np.linspace(u1, u2, 7) for v in np.linspace(v1, v2, 5))

    r = surfaces()
    surface, joined = r["surface"], r["joined"]
    assert r["low"].bounds() == [0.0, 0.4, 0.0, 1.0] and r["high"].bounds() == [0.4, 1.0, 0.0, 1.0]
    assert joined.knots_removed == 3 and joined.deviation < 1e-13
    assert joined.side_a == gbs.SurfaceSide.u_max and joined.side_b == gbs.SurfaceSide.u_min
    assert (joined.surface.nPolesU(), joined.surface.nPolesV()) == (4, 3)
    assert gap(joined.surface, surface, (0.0, 1.0 - 1e-12, 0.0, 1.0)) < 1e-13
    # gbs.join glues the two parts and keeps the knot of the cut
    glued = gbs.join(r["low"], r["high"])
    assert glued.multsU() == [4, 3, 4] and gap(glued, surface, surface.bounds()) < 1e-13
    to_curve = r["to_curve"]
    assert to_curve.bounds()[1] > 1.0 and gap(to_curve, surface, surface.bounds()) < 1e-14
    for t in np.linspace(0.0, 1.0, 11):
        assert math.dist(to_curve.value(to_curve.bounds()[1], t), r["target"].value(t)) < 1e-13
    # gbs.extended on a surface: the documented version returns the strip added alone, on u from 1;
    # with the corrections, the surface with its strip
    strip = gbs.extended(surface, 0.5, gbs.SurfaceBound.U_END, True)
    assert abs(strip.bounds()[1] - 1.1547) < 1e-4
    if FIXED:
        assert strip.bounds()[0] == 0.0 and gap(strip, surface, surface.bounds()) < 1e-13
        # at a start, the strip comes before the bounds of the surface, which keeps its parameters
        for location, k, first in ((gbs.SurfaceBound.U_START, 0, -0.1366), (gbs.SurfaceBound.V_START, 2, -0.2167)):
            at_start = gbs.extended(surface, 0.5, location, True)
            bounds = at_start.bounds()
            assert abs(bounds[k] - first) < 1e-4 and all(bounds[i] == surface.bounds()[i] for i in range(4) if i != k)
            assert gap(at_start, surface, surface.bounds()) < 1e-13
    else:
        assert strip.bounds()[0] == 1.0
        whole_again = gbs.join(surface, strip)
        assert whole_again.bounds()[:2] == [0.0, strip.bounds()[1]]
        assert gap(whole_again, surface, surface.bounds()) < 1e-13
    wider = r["wider"]
    assert np.allclose(wider.bounds(), [0.0, 1.0, -0.2, 1.3]) and wider.nPolesV() == 3
    assert gap(wider, surface, surface.bounds()) < 1e-14

    r = shaping()
    curve, pulled, held = r["curve"], r["pulled"], r["held"]
    assert math.dist(pulled.value(0.5), [3.0, 2.5]) < 1e-14
    moved = [math.dist(p, q) for p, q in zip(curve.poles(), pulled.poles())]
    assert moved[0] == 0.0 and moved[-1] == 0.0 and max(moved) == moved[2] == moved[3]
    assert math.dist(held.value(0.05), [0.5, 0.0]) < 1e-14 and held.begin() == curve.begin()
    # without holding the ends, the first pole moves and the curve leaves its starting point
    assert gbs.moved_to_point(curve, [0.5, 0.0], 0.05).begin() != curve.begin()
    # moved_to_constraints of a curve: the documented version moves the curve by the value given,
    # not to it
    constrained = gbs.moved_to_constraints(curve, [(0.5, [3.0, 2.5], 0)])
    if FIXED:
        assert math.dist(constrained.value(0.5), [3.0, 2.5]) < 1e-14
    else:
        assert math.dist(constrained.value(0.5), [a + b for a, b in zip(curve.value(0.5), [3.0, 2.5])]) < 1e-14
    assert math.dist(r["raised"].value(0.5, 0.5), [1.5, 1.0, 1.2]) < 1e-14
    assert math.dist(r["both"].value(0.25, 0.5), [0.75, 1.0, 1.2]) < 1e-13
    assert math.dist(r["both"].value(0.75, 0.5), [2.25, 1.0, 0.2]) < 1e-13


def curvature_comb(curve, n=120, scale=0.35):
    """The points of the curve and the ends of the teeth of its curvature comb."""
    u1, u2 = curve.bounds()
    us = np.linspace(u1, u2, n)
    pts = np.array([curve.value(float(u)) for u in us])
    k = np.array([curve.d_dm2(float(u)) for u in us])
    return pts, pts - scale * k


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)

    def draw(ax, curve, bounds=None, **kw):
        xy = rd.curve_points(curve, 300, bounds)
        ax.plot(xy[:, 0], xy[:, 1], **kw)

    def clean(ax):
        ax.set_aspect("equal")
        ax.axis("off")

    # two curves joined: the junction
    r = joining()
    fig, ax = rd.figure(size=(1200, 520))
    draw(ax, r["whole"], bounds=(0.0, 1.0), color=rd.CURVE, lw=2.5)
    draw(ax, r["whole"], bounds=(1.0, 2.0), color=rd.PALETTE[1], lw=2.5)
    poles = np.array(r["whole"].poles())
    ax.plot(poles[:, 0], poles[:, 1], "-o", color=rd.POLYGON, lw=1, ms=5)
    ax.plot(*r["whole"].value(1.0), "o", color=rd.ACCENT, ms=11, zorder=5)
    clean(ax)
    rd.save_figure(fig, folder / "jo_join.png")

    # the bridge and the curvature of the whole
    first, second, bridge, one = connecting()
    fig, ax = rd.figure(size=(1200, 560))
    pts, tips = curvature_comb(one, 240)
    for a, b in zip(pts, tips):
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#bbbbbb", lw=0.6)
    ax.plot(tips[:, 0], tips[:, 1], color="#888888", lw=1)
    draw(ax, first, color=rd.POINT, lw=2.5)
    draw(ax, second, color=rd.POINT, lw=2.5)
    draw(ax, bridge, color=rd.CURVE, lw=2.5)
    clean(ax)
    rd.save_figure(fig, folder / "jo_connect.png")

    # the extensions
    r = extending()
    fig, ax = rd.figure(size=(1200, 520))
    draw(ax, r["longer"], bounds=(1.0, r["longer"].bounds()[1]), color=rd.CURVE, lw=2.5, label="by a length of 1")
    draw(ax, r["before"], bounds=(r["before"].bounds()[0], 0.0), color=rd.PALETTE[1], lw=2.5, label="by half its length, at the start")
    draw(ax, r["piece"], color=rd.PALETTE[4], lw=2.5, label="to a point")
    draw(ax, r["first"], color="#555555", lw=2.5)
    ax.plot(4.0, 0.5, "o", color=rd.ACCENT, ms=10)
    ax.legend(frameon=False, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.12))
    clean(ax)
    rd.save_figure(fig, folder / "jo_extend.png")

    # the surface extended to a curve and across v
    r = surfaces()
    p = rd.plotter()
    rd.add_surface(p, r["wider"], iso=None, color="#c9d6dd", bounds=(0.0, 1.0, -0.2, 0.0))
    rd.add_surface(p, r["wider"], iso=None, color="#c9d6dd", bounds=(0.0, 1.0, 1.0, 1.3))
    rd.add_surface(p, r["to_curve"], iso=None, color="#e6a8a0", bounds=(1.0, r["to_curve"].bounds()[1], 0.0, 1.0))
    rd.add_surface(p, r["surface"], iso=(6, 4))
    rd.add_curve(p, r["target"], width=7)
    rd.frame(p, view=(0.45, -1.0, 0.8), zoom=1.15)
    rd.save(p, folder / "jo_surface.png")

    # the curve pulled to a point
    r = shaping()
    fig, ax = rd.figure(size=(1200, 560))
    for crv, color in ((r["curve"], "#999999"), (r["pulled"], rd.CURVE)):
        poles = np.array(crv.poles())
        ax.plot(poles[:, 0], poles[:, 1], "--o", color=color, lw=0.8, ms=4)
        draw(ax, crv, color=color, lw=2.5)
    ax.plot(3.0, 2.5, "o", color=rd.ACCENT, ms=11, zorder=5)
    clean(ax)
    rd.save_figure(fig, folder / "jo_shape.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("joining: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
