"""Fillets of continuous curvature (G2 sections), in the native BREP of gbs: the examples of the
section "Fillets of continuous curvature" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python g2.py            # runs the examples and checks their results
    python g2.py --render   # also renders the figures of the section

The behaviour is the one of pull request #245 (stage 7, PR 3), merged into master after the
version these pages describe: `available()` tells whether the module loaded has it. The edge of a
box filleted with the arc and with the G2 quartic, the contacts and the curvature across, the
corner of three G2 fillets, a radius law, the refusals.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

from fillets import box, edge_near, faces, surfaces, volume

brep = gbs.brep

# the area of the G2 section of rule C at right angles, over r^2 (the arc: 1 - pi / 4);
# design note brep7_pr03_g2_sections.md, recomputed without gbs by its test
G2_AREA = 0.23208374949396718


def available():
    """Whether the module loaded has the G2 section (pull request #245)."""
    return hasattr(brep.SectionKind, "G2") if hasattr(brep, "SectionKind") else False


def curvature(surface, u, v):
    """The curvature at (u, v) of the iso v of `surface` (the section of a
    fillet whose u runs across)."""
    d1, d2 = surface.value(u, v, 1, 0), surface.value(u, v, 2, 0)
    cross = [d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2],
             d1[0] * d2[1] - d1[1] * d2[0]]
    return math.hypot(*cross) / math.hypot(*d1) ** 3


def chapter():
    m = brep.Model()

    # [g2]
    s = box(m, 2.0, 1.0, 1.0)
    edge = edge_near(m, s, (2.0, 0.5, 1.0))           # along y, on top
    o = brep.FilletOptions()
    o.section = brep.BlendSection.g2()
    smooth = brep.fillet(m, s, [edge], 0.3, o)
    arc = brep.fillet(m, s, [edge], 0.3)              # the arc of circle
    print(volume(m, s) - volume(m, smooth))   # 0.0208875..., 0.232084 r^2
    print(volume(m, s) - volume(m, arc))      # 0.0193141..., (1 - pi/4) r^2
    # [/g2]

    # [g2_geometry]
    g = brep.fillet_geometry(m, s, edge, 0.3, o)
    print(type(g.surface).__name__, g.exact, g.circular)
    # BSSurfaceRational3d True False: an extrusion of degree (4, 1)
    print(g.surface.degreeU(), g.surface.degreeV())   # 4 1: u across
    for ct in g.contacts:            # at the middle of the edge, y = 0.5
        p = ct.curve.value(0.0)
        print(round(math.hypot(p[0] - 2.0, p[2] - 1.0), 6))
    # 0.391598 twice: 1.3053 r from the edge (0.3 for the arc)
    print([round(curvature(g.surface, u, 0.0) * 0.3, 4)
           for u in (0.0, 0.5, 1.0)])
    # [0.0, 1.2341, 0.0]: 0 at the contacts, 1.234 / r in the middle
    # [/g2_geometry]

    # [g2_corner]
    cube = box(m, 1.0, 1.0, 1.0)
    corner = [edge_near(m, cube, p) for p in ((0.5, 1.0, 1.0),
                                              (1.0, 0.5, 1.0),
                                              (1.0, 1.0, 0.5))]
    rounded = brep.fillet(m, cube, corner, 0.2, o)
    print(faces(m, rounded),
          surfaces(m, rounded).count("SphericalSurface"))
    # 10 0: three G2 fillets and a vertex blend, no sphere
    # [/g2_corner]

    # [g2_law]
    law = brep.RadiusLaw.linear(edge, 0.2, 0.35)
    swelling = brep.fillet(m, s, [edge], law, o)
    print(volume(m, s) - volume(m, swelling))     # between those of 0.2, 0.35
    # [/g2_law]

    # [g2_refused]
    P = brep.RadiusPoint
    kinked = brep.RadiusLaw([P(edge, 0.0, 0.2), P(edge, 0.5, 0.35),
                             P(edge, 1.0, 0.2)], brep.RadiusVariation.Linear)
    try:
        brep.fillet(m, s, [edge], kinked, o)
    except brep.BRepError as error:
        print(error)      # ... a G2 fillet whose radius law kinks ...
        refused = error
    # [/g2_refused]

    return dict(m=m, s=s, edge=edge, o=o, smooth=smooth, arc=arc, g=g, cube=cube,
                corner=corner, rounded=rounded, law=law, swelling=swelling, refused=refused)


def verify():
    """Checks every claim of the section (requires pull request #245)."""
    r = chapter()
    m, s, edge, o, g = r["m"], r["s"], r["edge"], r["o"], r["g"]
    for k in ("smooth", "arc", "rounded", "swelling"):
        assert brep.check(m, r[k]).ok(), k

    # the material taken off: the area of the section times the length of the edge (1)
    assert abs(volume(m, s) - volume(m, r["smooth"]) - G2_AREA * 0.09) < 1e-9
    assert abs(volume(m, s) - volume(m, r["arc"]) - (1.0 - math.pi / 4.0) * 0.09) < 1e-9
    assert faces(m, r["smooth"]) == faces(m, s) + 1

    # an exact extrusion of degree (4, 1), u across; the contacts at 1.3053 r
    assert type(g.surface).__name__ == "BSSurfaceRational3d" and g.exact and not g.circular
    assert (g.surface.degreeU(), g.surface.degreeV()) == (4, 1)
    for t in (g.t1, 0.0, g.t2):
        for ct in g.contacts:
            p = ct.curve.value(t)
            assert abs(math.hypot(p[0] - 2.0, p[2] - 1.0) - 1.30533 * 0.3) < 1e-5
    # the curvature across: 0 at the contacts (that of the planes), 1.234 / r in the middle
    k = [curvature(g.surface, u, 0.0) * 0.3 for u in (0.0, 0.5, 1.0)]
    assert abs(k[0]) < 1e-9 and abs(k[2]) < 1e-9 and abs(k[1] - 1.234) < 1e-3, k
    # the sag of the arc: the middle of the section as far from the edge as that of the arc
    mid = g.surface.value(0.5, 0.0)
    sag = math.hypot(mid[0] - 2.0, mid[2] - 1.0)
    assert abs(sag - 0.3 * (math.sqrt(2.0) - 1.0)) < 1e-9, sag

    # the corner: no sphere, a vertex blend
    assert faces(m, r["rounded"]) == 10
    assert surfaces(m, r["rounded"]).count("SphericalSurface") == 0

    # the law: between the fillets of its end radii
    taken = volume(m, s) - volume(m, r["swelling"])
    assert G2_AREA * 0.04 < taken < G2_AREA * 0.35**2, taken

    # the refusals, the model as it was
    assert r["refused"].code == brep.BuildErrc.non_generic_configuration
    assert "G2 fillet whose radius law kinks" in str(r["refused"]), str(r["refused"])
    before = m.count(brep.ShapeType.Solid)
    try:
        brep.fillet_chordal(m, s, [edge], 0.4, o)
        raise AssertionError("not refused")
    except brep.BRepError as error:
        assert "constant chord with a G2 section" in str(error), str(error)
    assert m.count(brep.ShapeType.Solid) == before


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m, s, o = r["m"], r["s"], r["o"]
    fine = brep.MeshOptions(deflection=2e-4)
    arc_color, g2_color = rd.PALETTE[0], rd.PALETTE[1]

    # the box with the arc on its edge at x = 0 and the G2 quartic on the edge at x = 2
    left = edge_near(m, s, (0.0, 0.5, 1.0))
    first = brep.fillet(m, s, [left], 0.3)
    both = brep.fillet(m, first, [edge_near(m, first, (2.0, 0.5, 1.0))], 0.3, o)
    p = rd.plotter()
    rd.add_shape(p, m, both, options=fine)
    p.camera_position = [(2.2, -3.6, 2.4), (1.0, 0.5, 0.5), (0.0, 0.0, 1.0)]
    p.reset_camera()
    p.camera.zoom(1.3)
    rd.save(p, out / "g2_box.png")

    # the two sections across the edge, at y = 0, with their curvature combs (teeth along the
    # normal, of length proportional to the curvature), the arc moved left of the quartic
    scale, shift = 0.06, -1.1
    p = rd.plotter()
    g2 = brep.fillet_geometry(m, s, r["edge"], 0.3, o)
    ga = brep.fillet_geometry(m, s, r["edge"], 0.3)
    t = (g2.t1 if abs(g2.contacts[0].curve.value(g2.t1)[1]) < 1e-9 else g2.t2)
    ta = (ga.t1 if abs(ga.contacts[0].curve.value(ga.t1)[1]) < 1e-9 else ga.t2)

    def section_points(geometry, tt, n=96):
        """Points, curvatures and normals toward the centre of curvature of the section."""
        if geometry.circular:
            c = np.array(geometry.spine.value(tt))
            a, b = (np.array(ct.curve.value(tt)) - c for ct in geometry.contacts)
            angle = math.acos(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))
            axis = np.cross(a, b) / np.linalg.norm(np.cross(a, b))
            pts = [c + a * math.cos(angle * i / n) + np.cross(axis, a) * math.sin(angle * i / n)
                   for i in range(n + 1)]
            return pts, [1.0 / 0.3] * (n + 1), [(c - q) / np.linalg.norm(c - q) for q in pts]
        v = geometry.surface.bounds()[2] + (tt - geometry.a) / (geometry.b - geometry.a) * (
            geometry.surface.bounds()[3] - geometry.surface.bounds()[2])
        pts, ks, ns = [], [], []
        for i in range(n + 1):
            u = i / n
            d1 = np.array(geometry.surface.value(u, v, 1, 0))
            d2 = np.array(geometry.surface.value(u, v, 2, 0))
            tan = d1 / np.linalg.norm(d1)
            normal = d2 - np.dot(d2, tan) * tan
            pts.append(np.array(geometry.surface.value(u, v)))
            ks.append(curvature(geometry.surface, u, v))
            ns.append(normal / np.linalg.norm(normal))
        return pts, ks, ns

    for geometry, tt, color, dx in ((ga, ta, arc_color, shift), (g2, t, g2_color, 0.0)):
        pts, ks, ns = section_points(geometry, tt)
        move = np.array([dx, 0.0, 0.0])
        first, last = pts[0] + move, pts[-1] + move
        # the faces of the box in the section, past the contacts
        on_top = first if abs(first[2] - 1.0) < 1e-9 else last
        on_side = last if on_top is first else first
        p.add_mesh(pv.Line(on_top, np.array([1.2 + dx, 0.0, 1.0])), color="#222222", line_width=4)
        p.add_mesh(pv.Line(on_side, np.array([2.0 + dx, 0.0, 0.2])), color="#222222", line_width=4)
        curve = np.array([q + move for q in pts])
        teeth = np.array([q + move - scale * k * nn for q, k, nn in zip(pts, ks, ns)])
        for a, b in zip(curve[::3], teeth[::3]):
            p.add_mesh(pv.Line(a, b), color="#999999", line_width=1.5)
        p.add_mesh(pv.Line(curve[0], teeth[0]), color="#999999", line_width=1.5)
        p.add_mesh(pv.Line(curve[-1], teeth[-1]), color="#999999", line_width=1.5)
        p.add_mesh(pv.lines_from_points(teeth), color=color, line_width=3)
        p.add_mesh(pv.lines_from_points(curve), color=color, line_width=6)
    p.enable_parallel_projection()
    p.camera_position = [(1.4, -5.0, 0.8), (1.4, 0.0, 0.8), (0.0, 0.0, 1.0)]
    p.reset_camera()
    p.camera.zoom(1.3)
    rd.save(p, out / "g2_combs.png")

    # the corner of three G2 fillets: a vertex blend
    p = rd.plotter()
    rd.add_shape(p, m, r["rounded"], options=fine)
    rd.frame(p, 1.1)
    rd.save(p, out / "g2_corner.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
