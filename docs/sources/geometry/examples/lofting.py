"""Building surfaces: the examples of the chapter
`docs/sources/geometry/guide/07_building_surfaces.md`.

    python lofting.py            # runs the examples and checks their results
    python lofting.py --render   # also renders the figures of the chapter

A surface lofted through sections, with the parameters of the sections computed or imposed; a
blade lofted through closed profiles; a Gordon surface through a network of curves.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs


CHORD = gbs.KnotsCalcMode.CHORD_LENGTH

HEIGHTS = [0.0, 0.4, 1.0, 2.0, 3.0]     # sections closer together at the bottom
RADII = [1.0, 1.15, 1.1, 0.8, 0.6]


def section(z, radius):
    """Half an oval at the height z, through 9 points."""
    points = [[radius * math.cos(t), 0.6 * radius * math.sin(t), z] for t in np.linspace(0.0, math.pi, 9)]
    return gbs.interpolate_cn(points, 3, CHORD)


def lofts():
    """The surface through four sections, their parameters computed, then imposed."""
    # [loft]
    sections = [section(z, r) for z, r in zip(HEIGHTS, RADII)]
    surface = gbs.loft(sections)                # cubic across the sections
    surface.degreeV(), surface.nPolesV()        # 3, 5: one row of poles per section
    # [/loft]

    # [imposed]
    v = [0.0, 0.25, 0.5, 0.75, 1.0]
    even = gbs.loft(sections, v, 3)             # the section k is the curve v = v[k]
    # [/imposed]
    return sections, surface, even, v


def other_sections():
    """Sections that are not polynomial B-splines."""
    # [converted]
    low = gbs.build_circle_arc(1.0, 0.0, math.pi)       # a rational arc
    high = gbs.build_circle_arc(0.5, 0.0, math.pi, [[0.0, 0.0, 2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    cone = gbs.loft([low, high])        # each arc converted to a polynomial B-spline
    closer = gbs.loft([low, high], 3, 1e-5)     # more samples of each arc, the same fit tolerances
    # [/converted]
    return low, high, cone, closer


def profile():
    """A closed cubic profile of chord 1 through 201 points, from the trailing edge and back."""
    points = []
    for k in range(201):
        beta = 2.0 * math.pi * k / 200
        x = 0.5 * (1.0 + math.cos(beta))
        half = 0.6 * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4)
        mean = 0.25 * (0.8 * x - x * x) if x < 0.4 else 0.04 / 0.36 * (0.2 + 0.8 * x - x * x)
        points.append([x, mean + half if beta <= math.pi else mean - half])
    return gbs.approx(points, 3, CHORD, True, 1e-4, 1e-5)


def blade():
    """A twisted, tapered blade through four copies of a profile."""
    # [blade]
    foil = profile()                            # a curve of the plane, with its poles

    def placed(z, scale, twist):
        """The profile scaled, turned about its quarter chord and set at the height z."""
        c, s = math.cos(twist), math.sin(twist)
        poles = [[scale * (c * (x - 0.25) - s * y), scale * (s * (x - 0.25) + c * y), z] for x, y in foil.poles()]
        return gbs.BSCurve3d(poles, foil.knotsFlats(), foil.degree())

    stations = [(0.0, 1.0, 0.0), (1.0, 0.85, 0.2), (2.0, 0.65, 0.45), (3.0, 0.4, 0.8)]
    sections = [placed(z, scale, twist) for z, scale, twist in stations]
    surface = gbs.loft(sections, [0.0, 1 / 3, 2 / 3, 1.0], 3)
    # [/blade]
    return foil, sections, surface


def stacked():
    """A contour cut in two pieces, at two heights, skinned along a curved stacking line."""
    # [spine]
    def contour(z):
        """An oval at the height z, cut in two pieces sharing their ends."""
        k = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]
        upper = gbs.BSCurve3d([[1.0, 0.0, z], [1.0, 0.6, z], [-1.0, 0.6, z], [-1.0, 0.0, z]], k, 2)
        lower = gbs.BSCurve3d([[-1.0, 0.0, z], [-1.0, -0.6, z], [1.0, -0.6, z], [1.0, 0.0, z]], k, 2)
        return upper, lower

    bottom, top = contour(0.0), contour(3.0)
    pieces = [[bottom[0], top[0]], [bottom[1], top[1]]]     # pieces[k][i]: the piece k at the section i
    # the stacking line, read at the parameters of the sections: spine(0) and spine(1) are on them
    spine = gbs.BSCurve3d([[0.0, 0.0, 0.0], [0.6, 0.0, 1.5], [0.0, 0.0, 3.0]], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)
    guided = gbs.loft_pieces(pieces, spine, [0.0, 1.0])      # cubic across, leaving along the spine
    straight = gbs.loft_pieces(pieces, [0.0, 1.0])           # straight between the two sections
    # [/spine]
    return pieces, spine, guided, straight


def twisted():
    """Five sections of the oval turning along the spine: the tangents along the spine or relative to it."""
    # [relative]
    spine = gbs.BSCurve3d([[0.0, 0.0, 0.0], [0.6, 0.0, 1.5], [0.0, 0.0, 3.0]], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)
    v = [0.0, 0.25, 0.5, 0.75, 1.0]

    def section(t):
        """The oval in two pieces, turned by 1.2 t rad and set on the spine at spine(t)."""
        c, s = math.cos(1.2 * t), math.sin(1.2 * t)
        x0, y0, z0 = spine.value(t)
        k = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]
        sides = ([(1.0, 0.0), (1.0, 0.6), (-1.0, 0.6), (-1.0, 0.0)], [(-1.0, 0.0), (-1.0, -0.6), (1.0, -0.6), (1.0, 0.0)])
        return [gbs.BSCurve3d([[x0 + c * x - s * y, y0 + s * x + c * y, z0] for x, y in side], k, 2) for side in sides]

    sections = [section(t) for t in v]
    pieces = [[sec[k] for sec in sections] for k in range(2)]
    relative = gbs.loft_pieces(pieces, spine, v)    # the default: relative to the feet on the spine
    along = gbs.loft_pieces(pieces, spine, v, tangent=gbs.LoftSpineTangent.along_spine)  # forced along the spine
    # [/relative]
    return pieces, spine, v, along, relative


def kappa_l(surfaces, span):
    """The largest curvature along v of the surfaces, times the span."""
    kmax = 0.0
    for s in surfaces:
        u1, u2, v1, v2 = s.bounds()
        for a in np.linspace(u1, u2, 11):
            for b in np.linspace(v1, v2, 201):
                d1, d2 = np.array(s.value(a, b, 0, 1)), np.array(s.value(a, b, 0, 2))
                kmax = max(kmax, np.linalg.norm(np.cross(d1, d2)) / np.linalg.norm(d1) ** 3)
    return kmax * span


XS = [0.0, 1.0, 2.5, 4.0]
YS = [0.0, 1.2, 2.0, 3.0]


def height(x, y):
    return 0.5 * math.sin(0.9 * x) * math.cos(0.8 * y) + 0.1 * x


def network():
    """Four curves along x and four along y that cross at 16 points, each family with the same
    parameters at the crossings. The curves along y bulge between the crossings."""
    # [network]
    grid = [[[x, y, height(x, y)] for x in XS] for y in YS]     # grid[j][i]: the crossing (i, j)
    u = [0.0, 0.25, 0.625, 1.0]         # the parameter of the crossing i on every curve along x
    v = [0.0, 0.4, 2 / 3, 1.0]          # the parameter of the crossing j on every curve along y
    along_x = [gbs.interpolate_cn(row, u, 3) for row in grid]

    def rib(i):
        """The curve along y number i: through its 4 crossings at the parameters v, and through
        a raised point between each pair of them."""
        points, params = [grid[0][i]], [v[0]]
        for j in range(1, 4):
            x, y = XS[i], 0.5 * (YS[j - 1] + YS[j])
            points += [[x, y, height(x, y) + 0.15], grid[j][i]]
            params += [0.5 * (v[j - 1] + v[j]), v[j]]
        return gbs.interpolate_cn(points, params, 3)

    along_y = [rib(i) for i in range(4)]
    # [/network]
    return grid, u, v, along_x, along_y


def gordon():
    """The surface through the network."""
    grid, u, v, along_x, along_y = network()
    # [gordon]
    surface = gbs.gordonbs(along_x, along_y)
    # the curve along x number j is the curve v = v[j] of the surface, and so on
    # [/gordon]
    return grid, u, v, along_x, along_y, surface


def gordon_parts():
    """The three surfaces a Gordon surface is made of."""
    grid, u, v, along_x, along_y = network()
    # [parts]
    through_x = gbs.loft(along_x, v, 3)         # holds the curves along x only
    through_y = gbs.loft(along_y, u, 3)         # holds the curves along y; its u runs along y
    through_y.invertUV()
    points = [p for row in grid for p in row]
    # holds the 16 crossings only
    poles = gbs.build_poles(points, gbs.build_simple_mult_flat_knots(u, 3),
                            gbs.build_simple_mult_flat_knots(v, 3), u, v, 3, 3)
    through_points = gbs.BSSurface3d(poles, gbs.build_simple_mult_flat_knots(u, 3),
                                     gbs.build_simple_mult_flat_knots(v, 3), 3, 3)
    # [/parts]
    return through_x, through_y, through_points


def verify():
    """Runs the chapter and checks every result it states."""
    def gap(surface, curve, v):
        return max(math.dist(surface.value(t, v), curve.value(t)) for t in np.linspace(0.0, 1.0, 21))

    sections, surface, even, v = lofts()
    assert surface.bounds() == [0.0, 1.0, 0.0, 1.0] and (surface.degreeV(), surface.nPolesV()) == (3, 5)
    # the parameters computed for the sections follow their spacing
    found = [gbs.extrema_surf_pnt(surface, c.value(0.5), 1e-10)[1] for c in sections]
    assert np.allclose(found, [0.0, 0.1370, 0.3329, 0.6695, 1.0], atol=5e-4)
    assert max(gap(surface, c, t) for c, t in zip(sections, found)) < 1e-9
    assert max(gap(even, c, t) for c, t in zip(sections, v)) < 1e-13
    # the degree across is capped by the number of sections
    assert gbs.loft(sections[:2]).degreeV() == 1 and gbs.loft(sections, 2).degreeV() == 2
    # loftbs is loft for B-spline curves
    same = gbs.loftbs(sections, 3)
    assert max(math.dist(same.value(a, b), surface.value(a, b)) for a in (0.2, 0.7) for b in (0.1, 0.5, 0.9)) == 0.0

    low, high, cone, closer = other_sections()
    assert isinstance(cone, gbs.BSSurface3d)

    def off_circle(s):
        u1, u2, _, _ = s.bounds()
        return max(abs(math.hypot(*s.value(t, 0.0)[:2]) - 1.0) for t in np.linspace(u1, u2, 101))

    # both fits already meet the tolerances of the conversion: more samples do not bring it closer
    assert off_circle(cone) < 1e-4 and off_circle(closer) < 1e-4 and closer.nPolesU() == cone.nPolesU()
    # the same arcs a thousand times larger: the converted sections run from 0 to 3141
    large = [gbs.build_circle_arc(1000.0, 0.0, math.pi),
             gbs.build_circle_arc(500.0, 0.0, math.pi, [[0.0, 0.0, 2000.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])]
    big = gbs.loft(large)
    u1, u2, _, _ = big.bounds()
    assert abs(u2 - 3141.46) < 0.01
    off = max(abs(math.hypot(*big.value(t, 0.0)[:2]) - 1000.0) for t in np.linspace(u1, u2, 2001))
    assert big.nPolesU() == 18 and off < 2e-4
    try:
        gbs.loftbs([low, high], 3)
    except TypeError:
        pass
    else:
        raise AssertionError("loftbs takes polynomial B-splines only")

    foil, sections, surface = blade()
    assert math.dist(foil.begin(), foil.end()) < 1e-14
    for c, t in zip(sections, [0.0, 1 / 3, 2 / 3, 1.0]):
        u1, u2 = c.bounds()
        assert max(math.dist(surface.value(a, t), c.value(a)) for a in np.linspace(u1, u2, 41)) < 1e-12
    u1, u2, _, _ = surface.bounds()
    # the blade is closed around: its two sides in u are the same curve
    assert max(math.dist(surface.value(u1, t), surface.value(u2, t)) for t in np.linspace(0.0, 1.0, 11)) < 1e-13

    pieces, spine, guided, straight = stacked()
    assert guided[0].degreeV() == 3 and straight[0].degreeV() == 1

    def off_stacked(surfaces):
        """The farthest the surfaces pass from the bottom contour moved along the spine."""
        return max(math.dist(s.value(a, b), np.add(piece[0].value(a), np.subtract(spine.value(b), spine.value(0.0))))
                   for s, piece in zip(surfaces, pieces) for a in np.linspace(0.0, 1.0, 11) for b in np.linspace(0.0, 1.0, 11))

    # the spine bulges by 0.3 at v = 0.5: the straight surfaces miss it by that much, the guided
    # ones (a cubic across, reproducing the parabola of the spine) follow it
    assert abs(off_stacked(straight) - 0.3) < 1e-12 and off_stacked(guided) < 1e-12
    # the two pieces share their boundaries, pole for pole
    n, m = guided[0].nPolesU(), guided[1].nPolesU()
    assert all(guided[0].poles()[n - 1 + j * n] == guided[1].poles()[j * m] for j in range(guided[0].nPolesV()))

    pieces, spine, v, along, relative = twisted()
    plain = gbs.loft_pieces(pieces, v)
    # kappa L, the largest curvature along v times the span: 1.10 without the spine, 13.4 along
    # the spine's tangent (the surfaces swing between the sections), 1.10 relative to the feet
    assert kappa_l(relative, 3.0) < 1.01 * kappa_l(plain, 3.0) and kappa_l(along, 3.0) > 10.0
    for k, s in enumerate(relative):
        assert max(math.dist(s.value(a, t), pieces[k][i].value(a)) for i, t in enumerate(v) for a in (0.0, 0.5, 1.0)) < 1e-12

    grid, u, v, along_x, along_y, surface = gordon()
    assert surface.bounds() == [0.0, 1.0, 0.0, 1.0]
    for j, c in enumerate(along_x):
        assert max(math.dist(surface.value(t, v[j]), c.value(t)) for t in np.linspace(0.0, 1.0, 21)) < 1e-12
    for i, c in enumerate(along_y):
        assert max(math.dist(surface.value(u[i], t), c.value(t)) for t in np.linspace(0.0, 1.0, 21)) < 1e-12
    # Gordon: the sum of the two lofts less the surface through the crossings
    through_x, through_y, through_points = gordon_parts()
    for a in np.linspace(0.0, 1.0, 7):
        for b in np.linspace(0.0, 1.0, 7):
            s = np.array(through_x.value(a, b)) + np.array(through_y.value(a, b)) - np.array(through_points.value(a, b))
            assert np.allclose(surface.value(a, b), s, atol=1e-12)
    # a lofted surface alone misses the curves of the other family
    assert max(math.dist(through_x.value(u[1], t), along_y[1].value(t)) for t in np.linspace(0.0, 1.0, 21)) > 1e-3

    # a network whose curves do not cross, or cross at parameters that differ, is refused
    lifted = [gbs.BSCurve3d([[x, y, z + 0.01] for x, y, z in c.poles()], c.knotsFlats(), 3) for c in along_y]
    free = [gbs.interpolate_cn(row, 3, CHORD) for row in grid]
    for bad in (lambda: gbs.gordonbs(along_x, lifted), lambda: gbs.gordonbs(free, along_y)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("an incompatible network must be refused")


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd
    import pyvista as pv

    folder = rd.images(out)

    def panels(n, size):
        p = pv.Plotter(off_screen=True, window_size=size, shape=(1, n), border=False)
        p.set_background("white")
        return p

    def look(p, view, zoom):
        p.view_vector(view, viewup=(0.0, 0.0, 1.0))
        p.reset_camera()
        p.camera.zoom(zoom)

    # the two lofts: parameters computed, parameters imposed
    sections, surface, even, v = lofts()
    p = panels(2, (1300, 760))
    for k, s in enumerate((surface, even)):
        p.subplot(0, k)
        rd.add_surface(p, s, iso=(6, 12))
        for c in sections:
            rd.add_curve(p, c, width=6)
        look(p, (0.25, 1.0, 0.25), 1.0)
    rd.save(p, folder / "lo_loft.png")

    # the blade
    foil, sections, surface = blade()
    p = rd.plotter(size=(1200, 760))
    rd.add_surface(p, surface, iso=None, nu=240, nv=60)
    for c in sections:
        rd.add_curve(p, c, width=5, n=400)
    rd.frame(p, view=(-0.6, -1.0, 1.1), zoom=1.1)
    rd.save(p, folder / "lo_blade.png")

    # the network and its surface
    grid, u, v, along_x, along_y, surface = gordon()
    view = (0.55, -1.0, 0.85)
    p = rd.plotter()
    rd.add_surface(p, surface, iso=None)
    for c in along_x:
        rd.add_curve(p, c, color=rd.CURVE, width=6)
    for c in along_y:
        rd.add_curve(p, c, color=rd.PALETTE[1], width=6)
    rd.add_points(p, [q for row in grid for q in row], color="#222222", size=14)
    rd.frame(p, view=view, zoom=1.0)
    rd.save(p, folder / "lo_gordon.png")

    # the three surfaces of the Gordon sum
    through_x, through_y, through_points = gordon_parts()
    p = panels(3, (1500, 480))
    for k, s in enumerate((through_x, through_y, through_points)):
        p.subplot(0, k)
        rd.add_surface(p, s, iso=None)
        for c in (along_x if k == 0 else along_y if k == 1 else []):
            rd.add_curve(p, c, color=rd.CURVE if k == 0 else rd.PALETTE[1], width=5)
        if k == 2:
            rd.add_points(p, [q for row in grid for q in row], color="#222222", size=12)
        look(p, view, 0.95)
    rd.save(p, folder / "lo_gordon_parts.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("lofting: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
