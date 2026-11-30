"""Surfaces: the examples of the chapter `docs/sources/geometry/guide/03_surfaces.md`.

    python surfaces.py            # runs the examples and checks their results
    python surfaces.py --render   # also renders the figures of the chapter

A B-spline surface is read, evaluated and edited; then the surfaces of revolution and the offset
surfaces.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs

# 4 poles along u, 3 along v: the rows of constant v one after the other
POLES = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
         [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
         [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
KNOTS_U = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]     # cubic along u
KNOTS_V = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]               # quadratic along v


def base_surface():
    """The surface used through the chapter: cubic along u, quadratic along v."""
    return gbs.BSSurface3d(POLES, KNOTS_U, KNOTS_V, 3, 2)


def reading():
    """What a B-spline surface gives of itself."""
    # [reading]
    surface = base_surface()
    surface.bounds()                            # [0.0, 1.0, 0.0, 1.0]: u1, u2, v1, v2
    surface.degreeU(), surface.degreeV()        # 3, 2
    surface.nPolesU(), surface.nPolesV()        # 4, 3
    surface.poles()                             # the 12 poles, row by row
    surface.knotsFlatsU(), surface.knotsFlatsV()
    surface.knotsU(), surface.multsU()          # [0.0, 1.0], [4, 4]
    # [/reading]
    return surface


def evaluating():
    """Points, partial derivatives, normals; one at a time and many at once."""
    surface = base_surface()
    # [evaluating]
    point = surface.value(0.5, 0.5)
    s_u = surface.value(0.5, 0.5, 1, 0)         # the derivative along u
    s_v = surface.value(0.5, 0.5, 0, 1)         # along v
    s_uv = surface(0.5, 0.5, 1, 1)              # the mixed derivative; a surface can be called
    normal = gbs.normal_direction(surface, 0.5, 0.5)    # unit, along s_u x s_v

    # many points at once: the parameters as pairs, not as a grid
    us = np.linspace(0.0, 1.0, 11)
    diagonal = surface.value(us, us)            # 11 points, at (u_k, u_k)
    uu, vv = np.meshgrid(us, us)
    grid = surface.value(uu.ravel(), vv.ravel())        # 121 points
    # [/evaluating]

    # [iso]
    along_v = surface.isoU(0.3)                 # the curve u = 0.3, a function of v
    along_u = surface.isoV(0.6)                 # the curve v = 0.6, a function of u
    # [/iso]
    return dict(surface=surface, point=point, s_u=s_u, s_v=s_v, s_uv=s_uv, normal=normal,
                diagonal=diagonal, grid=grid, along_v=along_v, along_u=along_u)


def editing():
    """The methods of the curves, once per direction."""
    surface = base_surface()
    # [editing]
    refined = gbs.BSSurface3d(surface)          # a copy
    refined.insertKnotU(0.5)                    # one more pole in every row: 5 x 3
    refined.insertKnotV(0.25, 2)                # two more rows: 5 x 5

    raised = gbs.BSSurface3d(surface)
    raised.increaseDegreeU()                    # degrees 4 x 2
    ok, bound = raised.reduceDegreeU(1e-9)      # back to 3 x 2

    patch = gbs.BSSurface3d(surface)
    patch.trimU(0.2, 0.8)
    patch.trimV(0.1, 0.5)                       # the part [0.2, 0.8] x [0.1, 0.5]

    swapped = gbs.BSSurface3d(surface)
    swapped.invertUV()                          # u and v exchanged: the normal is reversed
    mirrored = gbs.BSSurface3d(surface)
    mirrored.reverseU()                         # run the other way along u: reversed too
    # [/editing]
    return dict(surface=surface, refined=refined, raised=raised, ok=ok, bound=bound, patch=patch,
                swapped=swapped, mirrored=mirrored)


def rational_surface():
    """The same poles with one heavier."""
    # [rational]
    weights = [1.0] * 12
    weights[5] = 3.0                            # the pole 1 along u, 1 along v
    heavy = gbs.BSSurfaceRational3d(POLES, weights, KNOTS_U, KNOTS_V, 3, 2)
    # [/rational]
    return heavy, weights


def revolution():
    """A curve of the plane turned around an axis."""
    # [revolution]
    # the meridian: (distance along the axis, radius)
    meridian = gbs.interpolate_cn([[0.0, 0.5], [1.0, 1.0], [2.0, 0.6], [3.0, 0.9]], 3,
                                  gbs.KnotsCalcMode.CHORD_LENGTH)
    vase = gbs.SurfaceOfRevolution(meridian)    # around z, a full turn
    vase.bounds()                               # [0.0, 1.0, 0.0, 2 pi]: u on the meridian, v the angle

    # around another axis, half a turn: the frame is [origin, axis, direction of the angle 0]
    frame = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    half = gbs.SurfaceOfRevolution(meridian, frame, 0.0, math.pi)
    # [/revolution]
    return meridian, vase, half


def offsets():
    """Surfaces at a distance of another."""
    surface = base_surface()
    # [offset]
    above = gbs.OffsetSurface(surface, 0.2)     # at 0.2 along the normal
    below = gbs.OffsetSurface(surface, -0.2)
    above.basis(), above.distance()             # the surface it holds, 0.2

    # how far from folding: the least value of 1 - d k over the principal curvatures k, and where
    margin, where = gbs.offset_margin(surface, 0.2)     # 0.877: regular
    folded, _ = gbs.offset_margin(surface, -2.0)        # -0.503: this offset folds

    # the offset as a surface, or None when it folds
    result = gbs.offset_surface(surface, 0.2)
    regular, shift = result                     # an OffsetSurface here, and 0.0
    nothing = gbs.offset_surface(surface, -2.0) # None
    # [/offset]
    return dict(surface=surface, above=above, below=below, margin=margin, where=where, folded=folded,
                regular=regular, shift=shift, nothing=nothing)


def scalar_function():
    """A B-spline of two parameters whose values are numbers."""
    # [function]
    # bilinear between the values 1, 2 (v = 0) and 3, 4 (v = 1)
    f = gbs.BSSfunction([1.0, 2.0, 3.0, 4.0], [0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0], 1, 1)
    f(0.5, 0.5)                                 # 2.5
    # [/function]
    return f


def verify():
    """Runs the chapter and checks every result it states."""
    surface = reading()
    assert surface.bounds() == [0.0, 1.0, 0.0, 1.0]
    assert (surface.degreeU(), surface.degreeV(), surface.nPolesU(), surface.nPolesV()) == (3, 2, 4, 3)
    assert surface.poles() == POLES and surface.knotsFlatsU() == KNOTS_U and surface.knotsFlatsV() == KNOTS_V
    assert surface.knotsU() == [0.0, 1.0] and surface.multsU() == [4, 4]
    # the corners of the surface are the corner poles
    assert surface.value(0.0, 0.0) == POLES[0] and surface.value(1.0, 0.0) == POLES[3]
    assert surface.value(0.0, 1.0) == POLES[8] and surface.value(1.0, 1.0) == POLES[11]

    r = evaluating()
    assert np.allclose(r["point"], [1.5, 1.0, 0.58125])
    n = np.cross(r["s_u"], r["s_v"])
    assert np.allclose(r["normal"], n / np.linalg.norm(n)) and abs(np.linalg.norm(r["normal"]) - 1.0) < 1e-14
    h = 1e-6
    fd = (np.array(surface.value(0.5 + h, 0.5, 0, 1)) - np.array(surface.value(0.5 - h, 0.5, 0, 1))) / (2 * h)
    assert np.allclose(r["s_uv"], fd, atol=1e-8)
    assert r["diagonal"].shape == (11, 3) and r["grid"].shape == (121, 3)
    assert np.allclose(r["diagonal"][5], r["point"]) and np.allclose(r["grid"][60], r["point"])
    along_v, along_u = r["along_v"], r["along_u"]
    assert (along_v.degree(), len(along_v.poles()), along_u.degree(), len(along_u.poles())) == (2, 3, 3, 4)
    for t in np.linspace(0.0, 1.0, 11):
        assert math.dist(along_v.value(t), surface.value(0.3, t)) < 1e-14
        assert math.dist(along_u.value(t), surface.value(t, 0.6)) < 1e-14
    # outside the bounds
    try:
        surface.value(0.5, 1.5)
    except ValueError:
        pass
    else:
        raise AssertionError("a value outside the bounds must raise")

    def gap(a, b):
        u1, u2, v1, v2 = b.bounds()
        return max(math.dist(a.value(u, v), b.value(u, v)) for u in np.linspace(u1, u2, 9) for v in np.linspace(v1, v2, 9))

    r = editing()
    assert (r["refined"].nPolesU(), r["refined"].nPolesV()) == (5, 5)
    assert r["refined"].multsU() == [4, 1, 4] and r["refined"].multsV() == [3, 2, 3] and gap(surface, r["refined"]) < 1e-13
    assert r["ok"] and r["bound"] < 1e-14 and (r["raised"].degreeU(), r["raised"].degreeV()) == (3, 2)
    assert gap(surface, r["raised"]) < 1e-14
    assert r["patch"].bounds() == [0.2, 0.8, 0.1, 0.5] and gap(surface, r["patch"]) < 1e-13
    normal = gbs.normal_direction(surface, 0.5, 0.5)
    assert (r["swapped"].degreeU(), r["swapped"].degreeV()) == (2, 3)
    assert math.dist(r["swapped"].value(0.6, 0.3), surface.value(0.3, 0.6)) < 1e-14
    assert np.allclose(gbs.normal_direction(r["swapped"], 0.5, 0.5), [-x for x in normal])
    assert math.dist(r["mirrored"].value(0.7, 0.6), surface.value(0.3, 0.6)) < 1e-14
    assert np.allclose(gbs.normal_direction(r["mirrored"], 0.5, 0.5), [-x for x in normal])

    heavy, weights = rational_surface()
    assert heavy.weights() == weights and np.allclose(heavy.polesProjected(), POLES) and len(heavy.poles()[5]) == 4
    # the heavier pole pulls the surface: the point at the middle is closer to it
    assert math.dist(heavy.value(0.5, 0.5), POLES[5]) < math.dist(surface.value(0.5, 0.5), POLES[5])
    assert heavy.value(0.0, 0.0) == POLES[0]

    meridian, vase, half = revolution()
    assert vase.bounds() == [0.0, 1.0, 0.0, 2 * math.pi] and half.bounds() == [0.0, 1.0, 0.0, math.pi]
    # around z: the first coordinate of the meridian goes along z, the second is the radius
    for u in np.linspace(0.0, 1.0, 11):
        z, radius = meridian.value(u)
        for v in np.linspace(0.0, 2 * math.pi, 9):
            assert math.dist(vase.value(u, v), [radius * math.cos(v), radius * math.sin(v), z]) < 1e-14
    assert np.allclose(half.value(0.0, 0.0), [0.0, 0.5, 0.0]) and np.allclose(half.value(0.0, math.pi / 2), [0.0, 0.0, 0.5])

    r = offsets()
    for u, v in ((0.5, 0.5), (0.1, 0.9), (0.8, 0.2)):
        n = np.array(gbs.normal_direction(surface, u, v))
        assert np.allclose(r["above"].value(u, v), np.array(surface.value(u, v)) + 0.2 * n, atol=1e-14)
        assert np.allclose(r["below"].value(u, v), np.array(surface.value(u, v)) - 0.2 * n, atol=1e-14)
    assert r["above"].distance() == 0.2 and r["above"].bounds() == surface.bounds()
    fd = (np.array(r["above"].value(0.5 + h, 0.5)) - np.array(r["above"].value(0.5 - h, 0.5))) / (2 * h)
    assert np.allclose(r["above"].value(0.5, 0.5, 1, 0), fd, atol=1e-8)
    assert abs(r["margin"] - 0.8773) < 1e-4 and abs(r["folded"] + 0.5026) < 1e-4
    assert isinstance(r["regular"], gbs.OffsetSurface) and r["shift"] == 0.0 and r["nothing"] is None

    assert scalar_function()(0.5, 0.5) == 2.5


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)
    view = (0.55, -1.0, 0.75)
    surface = base_surface()

    def net(p, poles, n_u, n_v):
        for j in range(n_v):
            rd.add_polygon(p, poles[n_u * j:n_u * (j + 1)])
        for i in range(n_u):
            rd.add_polygon(p, [poles[i + n_u * j] for j in range(n_v)])

    # the surface and its net of poles
    p = rd.plotter()
    rd.add_surface(p, surface, iso=(6, 4))
    net(p, POLES, 4, 3)
    rd.frame(p, view=view, zoom=1.2)
    rd.save(p, folder / "su_surface.png")

    # two isoparametric curves, and normals
    r = evaluating()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=None)
    rd.add_curve(p, r["along_v"], color=rd.CURVE, width=6)
    rd.add_curve(p, r["along_u"], color=rd.PALETTE[1], width=6)
    rd.add_points(p, [surface.value(0.3, 0.6)], color=rd.ACCENT, size=20)
    for u in np.linspace(0.1, 0.9, 5):
        for v in np.linspace(0.1, 0.9, 4):
            a = np.array(surface.value(u, v))
            b = a + 0.35 * np.array(gbs.normal_direction(surface, u, v))
            p.add_mesh(rd.polyline([a, b]), color="#333333", line_width=2.5, lighting=False)
    rd.frame(p, view=view, zoom=1.2)
    rd.save(p, folder / "su_iso_normals.png")

    # the rational surface over the polynomial one
    heavy, _ = rational_surface()
    p = rd.plotter()
    rd.add_surface(p, surface, iso=None, opacity=0.45)
    rd.add_surface(p, heavy, iso=(6, 4), color="#e6a8a0")
    net(p, POLES, 4, 3)
    rd.add_points(p, [POLES[5]], color=rd.ACCENT, size=22)
    rd.frame(p, view=view, zoom=1.2)
    rd.save(p, folder / "su_rational.png")

    # the surfaces of revolution
    meridian, vase, half = revolution()
    p = rd.plotter()
    rd.add_surface(p, vase, iso=(6, 12), nv=96, bounds=(0.0, 1.0, 0.0, 1.5 * math.pi))
    rd.add_curve(p, gbs.CurveOnSurface3d(gbs.BSCurve2d([[0.0, 0.0], [1.0, 0.0]], [0.0, 0.0, 1.0, 1.0], 1), vase), width=7)
    p.add_mesh(rd.polyline([[0.0, 0.0, -0.4], [0.0, 0.0, 3.4]]), color="#333333", line_width=2, lighting=False)
    rd.frame(p, view=(1.0, -0.8, 0.45), zoom=1.2)
    rd.save(p, folder / "su_revolution.png")

    # a section of the surface and of its offsets: regular, then folded
    fig, ax = rd.figure(size=(1200, 620))
    us = np.linspace(0.0, 1.0, 301)
    for d, color, lw, label in ((0.0, "#555555", 2.5, "surface"), (0.2, rd.PALETTE[1], 2, "offset 0.2"),
                                (-0.2, rd.PALETTE[3], 2, "offset -0.2"), (-2.0, rd.CURVE, 2, "offset -2.0: folded")):
        s = surface if d == 0.0 else gbs.OffsetSurface(surface, d)
        pts = s.value(us, np.full_like(us, 0.5))
        ax.plot(pts[:, 0], pts[:, 2], color=color, lw=lw, label=label)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("z")
    ax.legend(frameon=False, loc="center left")
    rd.save_figure(fig, folder / "su_offset.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("surfaces: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
