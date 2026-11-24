"""Conic sections and fillets of constant chord, in the native BREP of gbs: the examples of the
section "Conic sections and constant chord" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python conics.py            # runs the examples and checks their results
    python conics.py --render   # also renders the figures of the section

The behaviour is the one of pull request #242 (stage 7, PR 2), merged into master after the
version these pages describe: `available()` tells whether the module loaded has it. The edge of a
box filleted with conics of several rho, a law of rho, the fillets of constant chord of a prism on
a pentagon and of the rim of a cylinder cut by a tilted plane, the refusals.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

from fillets import box, edge_near, faces, prism, surfaces, volume
from pockets import tilted_cut

brep = gbs.brep

RHO_CIRCLE = math.cos(math.pi / 4) / (1.0 + math.cos(math.pi / 4))   # 0.4142...
PENTAGON = [(0.0, 0.0), (2.0, 0.0), (2.6, 0.6), (2.6, 1.6), (0.0, 1.6)]


def available():
    """Whether the module loaded has conic sections (pull request #242)."""
    return hasattr(brep, "fillet_chordal")


def conic_area(r, rho, n=20000):
    """The area between the edge of a right angle and the conic of `rho`
    tangent to its faces at r from it (Green, on its rational form)."""
    w = rho / (1.0 - rho)
    pts = []
    for k in range(n + 1):
        t = k / n
        a, c = (1.0 - t) ** 2, t * t
        d = a + 2.0 * w * t * (1.0 - t) + c
        pts.append((r * a / d, r * c / d))
    return 0.5 * abs(sum(x0 * y1 - x1 * y0
                         for (x0, y0), (x1, y1) in zip(pts, pts[1:])))


def radius_and_chord(g, t):
    """The radius (centre to contact) and the chord of a fillet at t."""
    a, b = (ct.curve.value(t) for ct in g.contacts)
    return math.dist(a, g.spine.value(t)), math.dist(a, b)


def chapter():
    m = brep.Model()

    # [conic]
    s = box(m, 2.0, 1.0, 1.0)
    edge = edge_near(m, s, (2.0, 0.5, 1.0))           # along y, on top
    o = brep.FilletOptions()
    taken = {}
    for rho in (0.3, 0.5, 0.7):
        o.section = brep.BlendSection.conic(rho)
        taken[rho] = volume(m, s) - volume(m, brep.fillet(m, s, [edge], 0.3, o))
    print(taken)   # {0.3: 0.02563..., 0.5: 0.015..., 0.7: 0.00658...}
    # rho = 0.5, a parabola: r^2 / 6 = 0.015 per unit of length
    # [/conic]

    # [conic_geometry]
    o.section = brep.BlendSection.conic(0.7)
    g = brep.fillet_geometry(m, s, edge, 0.3, o)
    print(type(g.surface).__name__, g.exact, g.circular)
    # BSSurfaceRational3d True False: an extrusion of degree (2, 1)
    print([round(math.hypot(p[0] - 2.0, p[2] - 1.0), 12)
           for p in (ct.curve.value(0.0) for ct in g.contacts)])
    # [0.3, 0.3]: the contacts of the fillet of radius 0.3
    # [/conic_geometry]

    # [rho_law]
    P = brep.BlendPoint                     # (edge, fraction, value)
    peak = brep.BlendLaw([P(edge, 0.0, 0.3), P(edge, 0.5, 0.7),
                          P(edge, 1.0, 0.3)], brep.BlendVariation.Linear)
    o.section = brep.BlendSection.conic(peak)
    ridge = brep.fillet(m, s, [edge], 0.3, o)
    print(faces(m, ridge) - faces(m, s))    # 2: a piece on each side
    print(len(brep.fillet_geometry(m, s, edge, 0.3, o).pieces))   # 2
    # [/rho_law]

    # [chordal]
    pentagon = prism(m, PENTAGON, 1.0)      # angles 90, 135, 135, 90, 90
    upright = [edge_near(m, pentagon, (x, y, 0.5)) for x, y in PENTAGON]
    even = brep.fillet_chordal(m, pentagon, upright, 0.3)
    for e in upright[:3]:
        g = brep.fillet_chordal_geometry(m, pentagon, e, 0.3)
        print([round(v, 6) for v in radius_and_chord(g, 0.5 * (g.t1 + g.t2))])
    # [0.212132, 0.3]  the radius c / (2 sin 45 deg) at a right angle
    # [0.391969, 0.3]  c / (2 sin 22.5 deg) where the faces turn by 45
    # [0.391969, 0.3]
    # [/chordal]

    # [chordal_rim]
    cut, rim = tilted_cut(m, 3.0)           # one elliptic edge
    g = brep.fillet_chordal_geometry(m, cut, rim[0], 0.2)
    radii = [radius_and_chord(g, g.t1 + (g.t2 - g.t1) * k / 32)[0]
             for k in range(33)]
    print(round(min(radii), 4), round(max(radii), 4))   # 0.1155 0.2
    lip = brep.fillet_chordal(m, cut, rim, 0.2)
    # [/chordal_rim]

    # [conic_refused]
    R = brep.RadiusPoint
    kinked = brep.RadiusLaw([R(edge, 0.0, 0.2), R(edge, 0.5, 0.35),
                             R(edge, 1.0, 0.2)], brep.RadiusVariation.Linear)
    o.section = brep.BlendSection.conic(0.6)
    try:
        brep.fillet(m, s, [edge], kinked, o)
    except brep.BRepError as error:
        print(error)      # ... a conic fillet whose radius law kinks ...
        refused = error
    # [/conic_refused]

    return dict(m=m, s=s, edge=edge, taken=taken, g=g, peak=peak, ridge=ridge,
                pentagon=pentagon, upright=upright, even=even, cut=cut, rim=rim,
                radii=radii, lip=lip, refused=refused)


def verify():
    """Checks every claim of the section (requires pull request #242)."""
    r = chapter()
    m, s, edge = r["m"], r["s"], r["edge"]
    for k in ("ridge", "even", "lip"):
        assert brep.check(m, r[k]).ok(), k

    # the material taken off: the area between the conic and the edge, times the length (1)
    for rho, v in r["taken"].items():
        assert abs(v - conic_area(0.3, rho)) < 1e-9, (rho, v)
    assert abs(r["taken"][0.5] - 0.09 / 6.0) < 1e-9
    assert r["taken"][0.3] > r["taken"][0.5] > r["taken"][0.7]
    # rho of the circle gives the circle
    o = brep.FilletOptions()
    o.section = brep.BlendSection.conic(RHO_CIRCLE)
    arc = brep.fillet(m, s, [edge], 0.3)
    assert abs(volume(m, brep.fillet(m, s, [edge], 0.3, o)) - volume(m, arc)) < 1e-9
    assert abs(conic_area(0.3, RHO_CIRCLE) - (1.0 - math.pi / 4.0) * 0.09) < 1e-10

    # an exact extrusion of degree (2, 1), the contacts of the circle
    o.section = brep.BlendSection.conic(0.7)
    g = brep.fillet_geometry(m, s, edge, 0.3, o)
    assert type(g.surface).__name__ == "BSSurfaceRational3d" and g.exact and not g.circular
    assert (g.surface.degreeU(), g.surface.degreeV()) == (2, 1)
    for t in (g.t1, 0.0, g.t2):
        for ct in g.contacts:
            p = ct.curve.value(t)
            assert abs(math.hypot(p[0] - 2.0, p[2] - 1.0) - 0.3) < 1e-12

    # the law of rho with a peak: two pieces, a fillet face each; the volume of rho from 0.3 to
    # 0.7 once (the same values of rho, taken as often), within approx_tol
    assert faces(m, r["ridge"]) == faces(m, s) + 2
    assert len(brep.fillet_geometry(m, s, edge, 0.3, brep.FilletOptions()).pieces) == 0
    o.section = brep.BlendSection.conic(brep.BlendLaw.linear(edge, 0.3, 0.7))
    linear = brep.fillet(m, s, [edge], 0.3, o)
    assert abs(volume(m, r["ridge"]) - volume(m, linear)) < 1e-5
    n = 400
    mean = sum(conic_area(0.3, 0.3 + 0.4 * (k + 0.5) / n, 2000) for k in range(n)) / n
    assert abs(volume(m, s) - volume(m, linear) - mean) < 1e-5

    # the chord: the contacts c apart along the whole edge, the radius c / (2 sin(phi / 2))
    expected = [0.15 * math.sqrt(2.0), 0.15 / math.sin(math.pi / 8), 0.15 / math.sin(math.pi / 8),
                0.15 * math.sqrt(2.0), 0.15 * math.sqrt(2.0)]
    for e, radius in zip(r["upright"], expected):
        g = brep.fillet_chordal_geometry(m, r["pentagon"], e, 0.3)
        for k in range(9):
            rr, c = radius_and_chord(g, g.t1 + (g.t2 - g.t1) * k / 8)
            assert abs(c - 0.3) < 1e-7 and abs(rr - radius) < 1e-7, (rr, c)
    assert faces(m, r["even"]) == faces(m, r["pentagon"]) + 5
    # the chord of the box edge: the fillet of radius c / sqrt(2)
    box_chord = brep.fillet_chordal(m, s, [edge], 0.4)
    assert abs(volume(m, box_chord) - volume(m, brep.fillet(m, s, [edge], 0.4 / math.sqrt(2.0)))) < 1e-7
    # its surface: in this version a rational B-spline on the cylinder of that radius; once fixed,
    # the cylinder itself, exact
    g = brep.fillet_chordal_geometry(m, s, edge, 0.4)
    assert (type(g.surface).__name__ == "BSSurfaceRational3d" and not g.exact and g.variable) or (
        type(g.surface).__name__ == "CylindricalSurface" and g.exact and not g.variable)
    u1, u2, v1, v2 = g.surface.bounds()
    rc = 0.4 / math.sqrt(2.0)
    for i in range(11):
        for j in range(11):
            q = g.surface.value(u1 + (u2 - u1) * i / 10, v1 + (v2 - v1) * j / 10)
            assert abs(math.hypot(q[0] - 2.0 + rc, q[2] - 1.0 + rc) - rc) < 1e-11

    # the rim of the cut cylinder: the chord held, the radius varying
    g = brep.fillet_chordal_geometry(m, r["cut"], r["rim"][0], 0.2)
    for k in range(33):
        assert abs(radius_and_chord(g, g.t1 + (g.t2 - g.t1) * k / 32)[1] - 0.2) < 1e-6
    assert max(r["radii"]) - min(r["radii"]) > 0.05

    # the refusals, the model as it was
    assert r["refused"].code == brep.BuildErrc.non_generic_configuration
    assert "conic fillet whose radius law kinks" in str(r["refused"]), str(r["refused"])
    before = m.count(brep.ShapeType.Solid)
    for rho in (0.0, 1.0, -0.2, 1.5):
        o.section = brep.BlendSection.conic(rho)
        try:
            brep.fillet(m, s, [edge], 0.3, o)
            raise AssertionError(rho)
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.invalid_bounds, error
    assert m.count(brep.ShapeType.Solid) == before


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m, s, edge = r["m"], r["s"], r["edge"]
    fine = brep.MeshOptions(deflection=2e-4)

    def options(section):
        o = brep.FilletOptions()
        o.section = section
        return o

    # the sections across the box edge for rho 0.3, of the circle, 0.5 and 0.7, at y = 0
    p = rd.plotter()
    corner = np.array([2.0, 0.0, 1.0])
    p.add_mesh(pv.Line(np.array([1.55, 0.0, 1.0]), corner), color="#222222", line_width=4)
    p.add_mesh(pv.Line(corner, np.array([2.0, 0.0, 0.55])), color="#222222", line_width=4)
    for k, rho in enumerate((0.3, RHO_CIRCLE, 0.5, 0.7)):
        g = brep.fillet_geometry(m, s, edge, 0.3, options(brep.BlendSection.conic(rho)))
        (v1, v2), t = g.surface.bounds()[2:], g.t1          # the section at y = 0
        v = v1 + (t - g.a) / (g.b - g.a) * (v2 - v1)
        pts = np.array([g.surface.value(i / 96, v) for i in range(97)])
        p.add_mesh(pv.lines_from_points(pts), color=rd.PALETTE[k], line_width=6)
    p.enable_parallel_projection()
    p.camera.position, p.camera.focal_point = (1.8, -5.0, 0.78), (1.8, 0.0, 0.78)
    p.camera.up = (0.0, 0.0, 1.0)
    p.camera.parallel_scale = 0.27
    rd.save(p, out / "cn_sections.png")

    def shape(name, shapes, camera, zoom, shift=(0.0, 0.0, 0.0)):
        p = rd.plotter()
        for k, x in enumerate(shapes):
            move = brep.Placement.frame([k * a for a in shift], [1, 0, 0], [0, 1, 0], [0, 0, 1])
            rd.add_shape(p, m, brep.copy_shape(m, x, move) if k else x, options=fine)
        p.camera_position = camera
        p.reset_camera()
        p.camera.zoom(zoom)
        rd.save(p, out / name)

    # the box: rho = 0.3 on its edge at x = 0, 0.7 on its edge at x = 2
    first = brep.fillet(m, s, [edge_near(m, s, (0.0, 0.5, 1.0))], 0.3,
                        options(brep.BlendSection.conic(0.3)))
    both = brep.fillet(m, first, [edge_near(m, first, (2.0, 0.5, 1.0))], 0.3,
                       options(brep.BlendSection.conic(0.7)))
    view = [(2.2, -3.6, 2.4), (1.0, 0.5, 0.5), (0.0, 0.0, 1.0)]
    shape("cn_box.png", [both], view, 1.3)
    # the law of rho with a peak at the middle of the edge: two pieces
    shape("cn_ridge.png", [r["ridge"]], [(4.2, -1.6, 2.6), (1.8, 0.5, 0.75), (0.0, 0.0, 1.0)], 1.15)
    # the prism on a pentagon, its vertical edges at a chord of 0.3
    shape("cn_chordal.png", [r["even"]], [(1.3, -1.2, 4.0), (1.3, 0.8, 0.5), (0.0, 1.0, 0.0)], 1.2)
    # the rim of the cut cylinder at a chord of 0.2, beside the cylinder as cut
    shape("cn_rim.png", [r["cut"], r["lip"]], [(-1.6, -3.0, 2.6), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)],
          1.15, (2.3, -1.2, 0.0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
