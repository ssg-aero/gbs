"""Transformations: the examples of the chapter `docs/sources/geometry/guide/12_transformations.md`.

    python transformations.py            # runs the examples and checks their results
    python transformations.py --render   # also renders the figures of the chapter

Curves and surfaces translated, rotated and scaled in place; points; and the general way, by the
poles, which also serves the rational curves and any affine map.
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


def base_curve():
    return gbs.BSCurve3d([[1.0, 0.0, 0.0], [2.0, 1.0, 0.0], [3.0, 0.0, 1.0]], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)


def in_place():
    """The three functions, which change the curve they are given."""
    curve = base_curve()
    # [in_place]
    moved = gbs.BSCurve3d(curve)                        # a copy: the functions edit in place
    gbs.translate(moved, [1.0, 2.0, 3.0])

    turned = gbs.BSCurve3d(curve)
    gbs.rotate(turned, math.pi / 2, [0.0, 0.0, 1.0])    # a quarter turn about the axis z through the origin

    larger = gbs.BSCurve3d(curve)
    gbs.scale(larger, 2.0, [1.0, 0.0, 0.0])             # twice as large, the point (1, 0, 0) fixed
    # [/in_place]
    return curve, moved, turned, larger


def points():
    """Points transformed: the functions that return the result."""
    # [points]
    p = gbs.translated([1.0, 0.0, 0.0], [0.0, 2.0, 0.0])                # [1, 2, 0]
    q = gbs.rotated([1.0, 0.0, 0.0], math.pi / 2, [0.0, 0.0, 1.0])      # [0, 1, 0]
    r = gbs.scaled([1.0, 2.0, 3.0], 2.0, [1.0, 0.0, 0.0])               # [1, 4, 6]
    # [/points]
    return p, q, r


def by_the_poles():
    """Any affine map, applied to the poles."""
    # [poles]
    def mapped(point, angle, shift):
        """A rotation about z followed by a translation."""
        c, s = math.cos(angle), math.sin(angle)
        x, y, z = point
        return [c * x - s * y + shift[0], s * x + c * y + shift[1], z + shift[2]]

    curve = base_curve()
    image = gbs.BSCurve3d([mapped(p, 0.5, [0.0, 0.0, 1.0]) for p in curve.poles()],
                          curve.knotsFlats(), curve.degree())

    # a rational curve: map the poles without their weights, and keep the weights
    arc = gbs.build_circle_arc(1.0, 0.0, math.pi)
    arc_image = gbs.BSCurveRational3d([mapped(p, 0.5, [1.0, 0.0, 2.0]) for p in arc.polesProjected()],
                                      arc.knotsFlats(), arc.weights(), arc.degree())
    # [/poles]
    return curve, image, arc, arc_image, mapped


def to_space():
    """A curve of the plane as a curve of space."""
    # [lift]
    flat = gbs.BSCurve2d([[1.0, 0.0], [2.0, 1.0]], [0.0, 0.0, 1.0, 1.0], 1)
    lifted = gbs.to_bscurve_3d(flat, 1.5)               # in the plane z = 1.5
    # [/lift]
    return flat, lifted


def verify():
    """Runs the chapter and checks every result it states."""
    curve, moved, turned, larger = in_place()
    ts = np.linspace(0.0, 1.0, 11)
    for t in ts:
        x, y, z = curve.value(t)
        assert math.dist(moved.value(t), [x + 1.0, y + 2.0, z + 3.0]) < 1e-14
        assert math.dist(turned.value(t), [-y, x, z]) < 1e-14
        assert math.dist(larger.value(t), [1.0 + 2.0 * (x - 1.0), 2.0 * y, 2.0 * z]) < 1e-14
    # the length of the axis does not count
    again = gbs.BSCurve3d(curve)
    gbs.rotate(again, math.pi / 2, [0.0, 0.0, 2.0])
    assert np.allclose(again.poles(), turned.poles())
    # the rational curves are refused by these functions
    try:
        gbs.translate(gbs.build_circle_arc(1.0, 0.0, 1.0), [1.0, 0.0, 0.0])
    except TypeError:
        pass
    else:
        raise AssertionError("translate takes polynomial curves only")

    p, q, r = points()
    assert p == [1.0, 2.0, 0.0] and np.allclose(q, [0.0, 1.0, 0.0]) and r == [1.0, 4.0, 6.0]
    # the in-place forms do nothing to a Python list: it is copied on its way to C++. The
    # documented version returns nothing; with the corrections, the point moved
    point = [1.0, 0.0]
    turned = gbs.rotate(point, math.pi / 2)
    grown = gbs.scale([1.0, 2.0, 0.0], 2.0, [1.0, 0.0, 0.0])
    assert point == [1.0, 0.0]
    if FIXED:
        assert np.allclose(turned, [0.0, 1.0], atol=1e-15) and grown == [1.0, 4.0, 0.0]
        assert np.allclose(turned, gbs.rotated(point, math.pi / 2), atol=1e-15)
    else:
        assert turned is None and grown is None

    curve, image, arc, arc_image, mapped = by_the_poles()
    for t in ts:
        assert math.dist(image.value(t), mapped(curve.value(t), 0.5, [0.0, 0.0, 1.0])) < 1e-14
    for t in np.linspace(0.0, math.pi, 11):
        assert math.dist(arc_image.value(t), mapped(arc.value(t), 0.5, [1.0, 0.0, 2.0])) < 1e-14
        assert abs(math.dist(arc_image.value(t), [1.0, 0.0, 2.0]) - 1.0) < 1e-14

    flat, lifted = to_space()
    assert lifted.poles() == [[1.0, 0.0, 1.5], [2.0, 1.0, 1.5]]


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)
    # a petal turned eleven times and scaled down: a rosette
    petal = gbs.interpolate_cn([[0.3, 0.0, 0.0], [1.2, 0.35, 0.0], [2.0, 0.0, 0.0], [1.2, -0.35, 0.0], [0.3, 0.0, 0.0]],
                               3, gbs.KnotsCalcMode.CHORD_LENGTH)
    fig, ax = rd.figure(size=(1000, 800))
    for k in range(12):
        copy = gbs.BSCurve3d(petal)
        gbs.rotate(copy, 2 * math.pi * k / 12, [0.0, 0.0, 1.0])
        if k % 2:
            gbs.scale(copy, 0.6)
        xy = rd.curve_points(copy, 200)
        ax.plot(xy[:, 0], xy[:, 1], color=rd.CURVE if k == 0 else rd.PALETTE[1] if k % 2 else rd.PALETTE[3], lw=3 if k == 0 else 1.8)
    ax.plot(0.0, 0.0, "+", color="#555555", ms=12)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "tr_copies.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("transformations: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
