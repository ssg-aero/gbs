"""Getting started with the curves and surfaces of gbs: the examples of the chapter
`docs/sources/geometry/guide/01_getting_started.md`.

    python getting_started.py            # runs the examples and checks their results
    python getting_started.py --render   # also renders the figures of the chapter

A curve is built from its poles, another through points; they are evaluated and measured; a surface
is lofted through four sections; the curve and the surface are written to an IGES file.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys
import tempfile

import pygbs.gbs as gbs

POLES = [[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 2.0, 1.0], [4.0, 0.0, 1.0], [6.0, 1.0, 0.0]]

POINTS = [[0.0, 0.0, 0.0], [1.0, 1.2, 0.0], [2.5, 1.0, 0.5],
          [3.5, -0.3, 0.8], [5.0, 0.4, 0.2], [6.0, 1.5, 0.0]]

HEIGHTS = [0.0, 1.0, 2.2, 3.0]
RADII = [1.0, 0.7, 1.1, 0.5]
BULGES = [0.0, 0.3, 0.1, 0.0]


def curve_from_poles():
    """A cubic B-spline curve of space given by its five poles."""
    # flat knots: each knot repeated as many times as its multiplicity.
    # The first and the last, repeated degree + 1 times, make the curve
    # start at the first pole and end at the last one
    knots = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]
    return gbs.BSCurve3d(POLES, knots, 3)


def curve_through_points():
    """The cubic curve through POINTS."""
    return gbs.interpolate_cn(POINTS, 3, gbs.KnotsCalcMode.CHORD_LENGTH)


def section(z, radius, bulge):
    """A half ring in the plane of height z, through 9 points."""
    points = []
    for k in range(9):
        t = math.pi * k / 8
        r = radius * (1.0 + bulge * math.cos(2.0 * t))
        points.append([r * math.cos(t), radius * math.sin(t), z])
    return gbs.interpolate_cn(points, 3, gbs.KnotsCalcMode.CHORD_LENGTH)


def lofted_surface():
    """The sections and the surface through them."""
    sections = [section(z, r, b) for z, r, b in zip(HEIGHTS, RADII, BULGES)]
    return sections, gbs.loft(sections)


def tutorial(out: pathlib.Path):
    """The steps of the chapter, in order; returns what the figures and the checks need."""
    # [evaluate]
    curve = curve_from_poles()
    u1, u2 = curve.bounds()                 # 0.0, 1.0
    middle = curve.value(0.5)               # the point at u = 0.5
    tangent = curve.value(0.5, 1)           # the first derivative there
    print(curve.degree(), len(curve.poles()))   # 3 5
    print(curve.knots(), curve.mults())     # [0.0, 0.5, 1.0] [4, 1, 4]
    # [/evaluate]

    # [interpolate]
    through = curve_through_points()
    print(len(through.poles()))             # 6: as many poles as points
    # [/interpolate]

    # [measure]
    length = gbs.length(through)
    # the point of the curve nearest to a point of space: its parameter and its distance
    target = [3.0, 1.5, 1.5]
    u, distance = gbs.extrema_curve_point(through, target, 1e-9)
    foot = through.value(u)
    # [/measure]

    # [surface]
    sections, surface = lofted_surface()
    ua, ub, va, vb = surface.bounds()       # 0.0, 1.0, 0.0, 1.0
    point = surface.value(0.5, 0.5)
    normal = gbs.normal_direction(surface, 0.5, 0.5)
    print(surface.degreeU(), surface.degreeV())     # 3 3
    print(surface.nPolesU(), surface.nPolesV())     # 17 4
    # [/surface]

    # [files]
    writer = gbs.IgesWriter()
    writer.add_geometry(through, "curve")
    writer.add_geometry(surface, "surface")
    writer.write(str(out / "getting_started.igs"))
    text = repr(through)                    # the curve as JSON
    # [/files]

    return dict(curve=curve, bounds=(u1, u2), middle=middle, tangent=tangent, through=through,
                length=length, target=target, u=u, distance=distance, foot=foot,
                sections=sections, surface=surface, surface_bounds=(ua, ub, va, vb), point=point,
                normal=normal, text=text, iges=out / "getting_started.igs")


def distance(a, b):
    return math.dist(list(a), list(b))


def verify():
    """Runs the chapter and checks every result it states."""
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        r = tutorial(pathlib.Path(folder))
        curve, through, surface = r["curve"], r["through"], r["surface"]

        # the curve given by its poles
        assert r["bounds"] == (0.0, 1.0)
        assert curve.degree() == 3 and len(curve.poles()) == 5
        assert curve.knots() == [0.0, 0.5, 1.0] and curve.mults() == [4, 1, 4]
        assert distance(curve.value(0.0), POLES[0]) == 0.0 and distance(curve.value(1.0), POLES[-1]) == 0.0
        assert distance(r["middle"], [2.75, 1.5, 0.75]) < 1e-14
        assert distance(r["tangent"], [4.5, -3.0, 1.5]) < 1e-13
        # outside its bounds, a curve refuses to be evaluated
        try:
            curve.value(1.5)
        except ValueError:
            pass
        else:
            raise AssertionError("a value outside the bounds must raise")

        # the curve through the points: as many poles as points, and it passes through each
        assert through.degree() == 3 and len(through.poles()) == len(POINTS)
        for p in POINTS:
            assert gbs.extrema_curve_point(through, p, 1e-10)[1] < 1e-12
        assert abs(r["length"] - LENGTH) < 1e-6, r["length"]
        assert abs(r["distance"] - DISTANCE) < 1e-6, r["distance"]
        assert abs(distance(r["foot"], r["target"]) - r["distance"]) < 1e-12
        # the nearest point: the segment to it is normal to the curve
        d = [a - b for a, b in zip(r["target"], r["foot"])]
        t = through.value(r["u"], 1)
        assert abs(sum(x * y for x, y in zip(d, t))) < 1e-6

        # the lofted surface: its first and last sections are its sides v = 0 and v = 1
        assert r["surface_bounds"] == (0.0, 1.0, 0.0, 1.0)
        assert (surface.degreeU(), surface.degreeV()) == (3, 3)
        assert (surface.nPolesU(), surface.nPolesV()) == (17, 4)
        for section_curve, v in ((r["sections"][0], 0.0), (r["sections"][-1], 1.0)):
            for k in range(21):
                assert distance(surface.value(k / 20, v), section_curve.value(k / 20)) < 1e-12
        # and it holds the sections between: each is a curve v = constant of the surface
        for section_curve in r["sections"][1:-1]:
            v = gbs.extrema_surf_pnt(surface, section_curve.value(0.5), 1e-10)[1]
            for k in range(21):
                assert distance(surface.value(k / 20, v), section_curve.value(k / 20)) < 1e-9
        assert abs(math.hypot(*r["normal"]) - 1.0) < 1e-12

        # the files
        assert r["iges"].stat().st_size > 0
        data = json.loads(r["text"])
        assert data["degree"] == 3 and data["dim"] == 3 and len(data["poles"]) == len(POINTS)
    return r


# the values the chapter states
LENGTH = 8.388191
DISTANCE = 1.190860


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)
    with tempfile.TemporaryDirectory() as tmp:
        r = tutorial(pathlib.Path(tmp))

    # the curve and its control polygon
    p = rd.plotter()
    rd.add_curve(p, r["curve"])
    rd.add_polygon(p, r["curve"].poles())
    rd.add_points(p, [r["middle"]], color=rd.ACCENT, size=20)
    rd.frame(p, view=(-0.35, -1.0, 0.9), zoom=1.5)
    rd.save(p, folder / "gs_poles.png")

    # the curve through the points, and the nearest point to the target
    p = rd.plotter()
    rd.add_curve(p, r["through"])
    rd.add_points(p, POINTS)
    rd.add_points(p, [r["target"], r["foot"]], color=rd.ACCENT, size=20)
    p.add_mesh(rd.polyline([r["target"], r["foot"]]), color=rd.ACCENT, line_width=3, lighting=False)
    rd.frame(p, view=(-0.35, -1.0, 0.9), zoom=1.5)
    rd.save(p, folder / "gs_through.png")

    # the lofted surface and its sections
    p = rd.plotter()
    rd.add_surface(p, r["surface"], iso=(8, 6))
    for s in r["sections"]:
        rd.add_curve(p, s, width=6)
    rd.frame(p, view=(0.7, 1.0, 0.5), zoom=1.1)
    rd.save(p, folder / "gs_loft.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("getting_started: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
