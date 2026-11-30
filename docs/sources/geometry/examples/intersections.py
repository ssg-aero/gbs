"""Intersections: the examples of the chapter `docs/sources/geometry/guide/11_intersections.md`.

    python intersections.py            # runs the examples and checks their results
    python intersections.py --render   # also renders the figures of the chapter

Two curves that cross, touch and overlap; a curve through a surface; pairs of surfaces: a plane
and a sphere, two cylinders, a sphere and a cylinder tangent to it, two B-spline surfaces, and
the cases where surfaces only touch or coincide.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs

intersect = gbs.intersect
PI = math.pi
CHORD = gbs.KnotsCalcMode.CHORD_LENGTH
Z = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]


def two_curves():
    """Crossings, a tangent contact and a common portion of curves of the plane."""
    # [curves]
    wave = gbs.interpolate_cn([[0.0, 0.0], [1.0, 1.0], [2.0, -1.0], [3.0, 1.0], [4.0, 0.0]], 3, CHORD)
    line = gbs.BSCurve2d([[-0.5, 0.2], [4.5, 0.2]], [0.0, 0.0, 1.0, 1.0], 1)
    result = intersect.curves(wave, line)
    len(result.hits)                    # 4 crossings
    hit = result.hits[0]
    hit.t1, hit.t2, hit.p               # the parameter on each curve, and the point
    hit.tangent                         # False: the curves cross
    result.complete                     # True: nothing was left out
    # [/curves]

    # [tangent]
    circle = gbs.build_circle_arc(1.0, 0.0, 2 * PI, [0.0, 0.0])
    touching = gbs.BSCurve2d([[-2.0, 1.0], [2.0, 1.0]], [0.0, 0.0, 1.0, 1.0], 1)
    contact = intersect.curves(circle, touching).hits   # one hit, at the top of the circle
    contact[0].tangent                  # True
    # [/tangent]

    # [overlap]
    piece = gbs.BSCurve2d(wave)
    piece.trim(0.3, 0.6)                # a part of the wave, as another curve
    common = intersect.curves(wave, piece)
    len(common.hits)                    # 0
    lap = common.overlaps[0]
    lap.t1a, lap.t1b                    # 0.3, 0.6: where the first curve lies on the second
    lap.t2a, lap.t2b                    # and the parameters of the second there
    # [/overlap]

    # [range]
    first_half = intersect.curves(wave, line, range1=[0.0, 0.5])    # 2 crossings
    # [/range]
    return dict(wave=wave, line=line, result=result, circle=circle, touching=touching, contact=contact,
                piece=piece, common=common, first_half=first_half)


def base_surface(flip=False):
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
    if flip:
        poles = [[x, y, 0.9 - z] for x, y, z in poles]
    return gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)


def curve_and_surface():
    """A segment through a surface, and a curve lying on it."""
    surface = base_surface()
    # [curve_surface]
    segment = gbs.BSCurve3d([[-0.5, 0.3, 0.3], [3.5, 1.7, 0.6]], [0.0, 0.0, 1.0, 1.0], 1)
    result = intersect.curve_surface(segment, surface)
    for hit in result.hits:
        hit.t                           # the parameter on the curve
        hit.u, hit.v                    # the parameters on the surface
        hit.p                           # the point

    # a curve that lies on the surface: no crossing, one portion
    lying = surface.isoV(0.5)
    portion = intersect.curve_surface(lying, surface).portions[0]
    portion.ta, portion.tb              # 0.0, 1.0: the whole curve
    # [/curve_surface]
    return surface, segment, result, lying, portion


def primitives():
    """Pairs of primitives."""
    # [exact]
    sphere = gbs.SphericalSurface(1.0, Z)
    plane = gbs.Plane([[0.0, 0.0, 0.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-2.0, 2.0, -2.0, 2.0])
    result = intersect.surfaces(sphere, plane)
    circle = result.curves[0]
    circle.curve                        # an EllipseCurve: the exact circle of radius 0.866
    circle.a, circle.b                  # its interval: a full turn
    circle.closed                       # True
    circle.pc1, circle.pc2              # the same curve in the (u, v) of the sphere and of the plane
    circle.deviation                    # how far the three agree: 4e-8
    # [/exact]

    # [cylinders]
    upright = gbs.CylindricalSurface(1.0, [[0.0, 0.0, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [0.0, 2 * PI, 0.0, 4.0])
    lying = gbs.CylindricalSurface(1.0, [[-2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [0.0, 2 * PI, 0.0, 4.0])
    crossed = intersect.surfaces(upright, lying)        # two cylinders of the same radius
    len(crossed.curves)                 # 4 pieces of the two ellipses they share
    # a thinner one goes through: two closed curves, cut where they cross the seam of a cylinder
    thin = gbs.CylindricalSurface(0.6, [[-2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [0.0, 2 * PI, 0.0, 4.0])
    through = intersect.surfaces(upright, thin)
    # [/cylinders]

    # [viviani]
    # a cylinder of half the radius of the sphere, through its centre and tangent to it inside
    inner = gbs.CylindricalSurface(0.5, [[0.5, 0.0, -1.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [0.0, 2 * PI, 0.0, 3.0])
    viviani = intersect.surfaces(sphere, inner)         # a figure of eight, in 4 pieces
    # [/viviani]
    return dict(sphere=sphere, plane=plane, result=result, upright=upright, lying=lying, crossed=crossed,
                thin=thin, through=through, inner=inner, viviani=viviani)


def contacts():
    """Surfaces that touch or coincide."""
    sphere = gbs.SphericalSurface(1.0, Z)
    # [contacts]
    beside = gbs.SphericalSurface(1.0, [[2.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    touch = intersect.surfaces(sphere, beside)
    len(touch.curves), touch.points[0].p        # 0, [1, 0, 0]: one point of contact

    cylinder = gbs.CylindricalSurface(1.0, [[0.0, 0.0, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [0.0, 2 * PI, 0.0, 4.0])
    wall = gbs.Plane([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [-2.0, 2.0, -2.0, 2.0])
    along = intersect.surfaces(cylinder, wall)
    line = along.curves[0]              # the line of contact
    line.tangent, line.exact            # True, True

    same = intersect.surfaces(sphere, gbs.SphericalSurface(1.0, Z))
    same.coincident                     # True, and no curve
    # [/contacts]
    return dict(sphere=sphere, beside=beside, touch=touch, cylinder=cylinder, wall=wall, along=along, same=same)


def two_bsplines():
    """Two B-spline surfaces."""
    # [bsplines]
    lower = base_surface()
    upper = base_surface(flip=True)             # the same, upside down
    result = intersect.surfaces(lower, upper)
    curve = result.curves[0]
    curve.curve                         # a BSCurve3d of 150 poles
    curve.pc1.value(1.0)                # the (u, v) on `lower` of the point curve.curve.value(1.0)
    curve.deviation                     # 4e-7
    # [/bsplines]
    return lower, upper, result


def verify():
    """Runs the chapter and checks every result it states."""
    r = two_curves()
    wave, line, result = r["wave"], r["line"], r["result"]
    assert len(result.hits) == 4 and not result.overlaps and result.complete
    for h in result.hits:
        assert math.dist(wave.value(h.t1), h.p) < 1e-9 and math.dist(line.value(h.t2), h.p) < 1e-9
        assert abs(h.p[1] - 0.2) < 1e-9 and not h.tangent
    assert [h.t1 for h in result.hits] == sorted(h.t1 for h in result.hits)
    contact = r["contact"]
    assert len(contact) == 1 and contact[0].tangent and math.dist(contact[0].p, [0.0, 1.0]) < 1e-6
    common = r["common"]
    assert not common.hits and len(common.overlaps) == 1
    lap = common.overlaps[0]
    assert abs(lap.t1a - 0.3) < 1e-9 and abs(lap.t1b - 0.6) < 1e-9 and abs(lap.t2a - 0.3) < 1e-9 and abs(lap.t2b - 0.6) < 1e-9
    assert len(r["first_half"].hits) == 2

    surface, segment, result, lying, portion = curve_and_surface()
    assert len(result.hits) >= 1 and not result.portions and result.complete
    for h in result.hits:
        assert math.dist(segment.value(h.t), h.p) < 1e-9 and math.dist(surface.value(h.u, h.v), h.p) < 1e-9
    assert (portion.ta, portion.tb) == (0.0, 1.0) and abs(portion.va - 0.5) < 1e-9 and abs(portion.vb - 0.5) < 1e-9

    def on_both(c, s1, s2, n=60, tol=1e-6):
        for t in np.linspace(c.a, c.b, n):
            p = c.curve.value(float(t))
            assert math.dist(p, s1.value(*c.pc1.value(float(t)))) < tol
            assert math.dist(p, s2.value(*c.pc2.value(float(t)))) < tol

    r = primitives()
    res = r["result"]
    assert len(res.curves) == 1 and not res.points and not res.coincident and not res.singular and res.complete
    circle = res.curves[0]
    assert isinstance(circle.curve, gbs.EllipseCurve) and circle.closed and not circle.tangent
    assert abs(circle.curve.radius1() - math.sqrt(0.75)) < 1e-12 and abs(circle.b - circle.a - 2 * PI) < 1e-12
    assert circle.deviation < 1e-6
    on_both(circle, r["sphere"], r["plane"])
    crossed = r["crossed"]
    assert len(crossed.curves) == 4 and crossed.complete
    for c in crossed.curves:
        on_both(c, r["upright"], r["lying"])
        # the common curves of two equal cylinders of axes z and x are in the planes z = x and z = -x
        for t in np.linspace(c.a, c.b, 30):
            x, y, z = c.curve.value(float(t))
            assert min(abs(z - x), abs(z + x)) < 5e-6
    assert sum(len(c.branch_spans) for c in crossed.curves) == 2
    through = r["through"]
    assert len(through.curves) == 4 and through.complete
    for c in through.curves:
        on_both(c, r["upright"], r["thin"])
    viviani = r["viviani"]
    assert len(viviani.curves) == 4 and viviani.complete
    for c in viviani.curves:
        on_both(c, r["sphere"], r["inner"])
    # the pieces of Viviani's curve meet at the point of tangency (1, 0, 0)
    ends = [c.curve.value(t) for c in viviani.curves for t in (c.a, c.b)]
    assert sum(math.dist(e, [1.0, 0.0, 0.0]) < 1e-5 for e in ends) == 4

    r = contacts()
    assert not r["touch"].curves and len(r["touch"].points) == 1 and math.dist(r["touch"].points[0].p, [1.0, 0.0, 0.0]) < 1e-9
    along = r["along"]
    assert len(along.curves) == 1 and along.curves[0].tangent and along.curves[0].exact
    assert isinstance(along.curves[0].curve, gbs.LineCurve)
    assert r["same"].coincident and not r["same"].curves

    lower, upper, result = two_bsplines()
    assert len(result.curves) == 1 and result.complete and not result.singular
    c = result.curves[0]
    assert isinstance(c.curve, gbs.BSCurve3d) and c.deviation < 1e-6 and not c.closed
    on_both(c, lower, upper)
    # the two surfaces are mirror images in the plane z = 0.45: their intersection lies in it
    assert max(abs(c.curve.value(float(t))[2] - 0.45) for t in np.linspace(c.a, c.b, 60)) < 1e-6


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd
    import pyvista as pv

    folder = rd.images(out)

    def add_ix(p, c, color=rd.CURVE, width=7):
        pts = [c.curve.value(float(t)) for t in np.linspace(c.a, c.b, 200)]
        p.add_mesh(rd.polyline(pts), color=color, line_width=width, lighting=False)

    # two curves: crossings, and a common portion
    r = two_curves()
    fig, ax = rd.figure(size=(1200, 520))
    xy = rd.curve_points(r["wave"], 300)
    ax.plot(xy[:, 0], xy[:, 1], color="#555555", lw=2.5)
    xy = rd.curve_points(r["line"], 2)
    ax.plot(xy[:, 0], xy[:, 1], color=rd.PALETTE[1], lw=2)
    for h in r["result"].hits:
        ax.plot(*h.p, "o", color=rd.CURVE, ms=9, zorder=5)
    lap = r["common"].overlaps[0]
    xy = rd.curve_points(r["wave"], 100, (lap.t1a, lap.t1b))
    ax.plot(xy[:, 0], xy[:, 1], color=rd.ACCENT, lw=7, alpha=0.7, zorder=1)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "ix_curves.png")

    # a segment through a surface
    surface, segment, result, lying, portion = curve_and_surface()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=(6, 4), opacity=0.9)
    rd.add_curve(p, segment, color=rd.PALETTE[1], width=5)
    rd.add_points(p, [h.p for h in result.hits], color=rd.CURVE, size=20)
    rd.frame(p, view=(0.45, -1.0, 0.45), zoom=1.2)
    rd.save(p, folder / "ix_curve_surface.png")

    # pairs of primitives
    r = primitives()
    p = pv.Plotter(off_screen=True, window_size=(1500, 620), shape=(1, 3), border=False)
    p.set_background("white")
    cases = [((r["sphere"], r["plane"]), r["result"].curves),
             ((r["upright"], r["lying"]), r["crossed"].curves),
             ((r["sphere"], r["inner"]), r["viviani"].curves)]
    for k, (surfaces, curves) in enumerate(cases):
        p.subplot(0, k)
        for s, color in zip(surfaces, (rd.SURFACE, "#d9c9a3")):
            rd.add_surface(p, s, iso=None, color=color, opacity=0.55, nu=72, nv=36)
        for j, c in enumerate(curves):
            add_ix(p, c, color=rd.PALETTE[j % len(rd.PALETTE)] if k else rd.CURVE)
        p.view_vector((1.0, -0.8, 0.55), viewup=(0.0, 0.0, 1.0))
        p.reset_camera()
        p.camera.zoom(1.25)
    rd.save(p, folder / "ix_primitives.png")

    # two B-spline surfaces, and the curve in the parameters of the first
    lower, upper, result = two_bsplines()
    c = result.curves[0]
    p = rd.plotter()
    rd.add_surface(p, lower, iso=(6, 4))
    rd.add_surface(p, upper, iso=None, color="#d9c9a3", opacity=0.7)
    add_ix(p, c)
    rd.frame(p, view=(0.45, -1.0, 0.6), zoom=1.2)
    rd.save(p, folder / "ix_bsplines.png")

    fig, ax = rd.figure(size=(900, 620))
    uv = np.array([c.pc1.value(float(t)) for t in np.linspace(c.a, c.b, 300)])
    ax.plot(uv[:, 0], uv[:, 1], color=rd.CURVE, lw=2.5)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_xlabel("u")
    ax.set_ylabel("v")
    ax.set_aspect("equal")
    rd.save_figure(fig, folder / "ix_pcurve.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("intersections: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
