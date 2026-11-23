"""Fillets that swallow a pocket, in the native BREP of gbs: the examples of the section
"Pockets swallowed by a fillet" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python pockets.py            # runs the examples and checks their results
    python pockets.py --render   # also renders the figures of the section

The behaviour is the one of pull request #244, merged into master after the version these pages
describe: `available()` tells whether the module loaded has it. The rim of a cylinder cut by a tilted plane
(a sliver of the top between the arcs of the rim), a shallow flat across the edge of a box, a bump
in the inner corner of an L.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

brep = gbs.brep

C30, S30 = math.cos(math.pi / 6), math.sin(math.pi / 6)
TILT_Z = [S30, 0.0, C30]           # the normal of the tilted plane
TILT_X = [C30, 0.0, -S30]


def prism(m, points, z0, height):
    """The polygon `points` (counter-clockwise) of the plane z = z0,
    extruded along z by `height`."""
    vertices = [brep.make_vertex(m, [x, y, z0]) for x, y in points]
    n = len(vertices)
    edges = [brep.make_edge(m, vertices[i], vertices[(i + 1) % n])
             for i in range(n)]
    plane = gbs.Plane([[0.0, 0.0, z0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-10.0, 10.0, -10.0, 10.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_prism(m, face, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def box(m, a, b, c):
    """The box [0, a] x [0, b] x [0, c]."""
    return prism(m, [(0.0, 0.0), (a, 0.0), (a, b), (0.0, b)], 0.0, c)


def cylinder(m, radius, height):
    """The cylinder of axis z on the plane z = 0, its seam at x = radius."""
    frame = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    edge = brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)
    r = 2.0 * radius
    disk = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]),
                          brep.make_wire(m, [edge]))
    sweep = brep.make_prism(m, disk, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def tilted_cut(m, height):
    """The cylinder of radius 1 and `height`, cut above the plane through
    (0, 0, 1.5) tilted by 30 degrees about y; the edges of the cut face."""
    # the box [0, 6] x [0, 6] x [0, 3] in the frame of the plane
    origin = [-3.0 * TILT_X[0], -3.0, 1.5 - 3.0 * TILT_X[2]]
    frame = brep.Placement.frame(origin, TILT_X, [0.0, 1.0, 0.0], TILT_Z)
    cutter = brep.explore_solids(
        m, brep.copy_shape(m, box(m, 6.0, 6.0, 3.0), frame))[0]
    s = brep.cut(m, cylinder(m, 1.0, height), cutter).solids[0]
    face = next(f for f in brep.explore_faces(m, s) if on_tilted_plane(m, f))
    return s, list(brep.explore_edges(m, face))


def on_tilted_plane(m, shape):
    """Whether the edges of `shape` lie on the tilted plane (5 points each)."""
    for e in brep.explore_edges(m, shape):
        edge = m.edge(e)
        for k in range(5):
            p = edge.curve.value(edge.u1 + (edge.u2 - edge.u1) * k / 4)
            if abs(sum(a * b for a, b in zip(p, TILT_Z)) - 1.5 * C30) > 1e-9:
                return False
    return True


def vertical_edges(m, s, a, b):
    """The edges of `s` on the vertical line x = a, y = b."""
    def on_line(v):
        p = m.vertex(v).pnt
        return math.hypot(p[0] - a, p[1] - b) < 1e-9
    return [e for e in brep.explore_edges(m, s)
            if on_line(m.edge(e).v1) and on_line(m.edge(e).v2)]


def notched_box(m, depth):
    """The box [0, 2]^3, a flat at 45 degrees across its vertical edge at
    (2, 2), from z = 0.8 to 1.2, at `depth` from the edge."""
    c = 4.0 - depth * math.sqrt(2.0)
    notch = prism(m, [(c - 3.0, 3.0), (3.0, c - 3.0), (3.0, 3.0)], 0.8, 0.4)
    return brep.cut(m, box(m, 2.0, 2.0, 2.0), notch).solids[0]


def l_block(m):
    """The box [0, 2]^3 minus the quarter x > 1, y > 1: an L, its inner
    (concave) edge on the line x = y = 1."""
    corner = brep.explore_solids(m, brep.copy_shape(
        m, box(m, 2.0, 2.0, 4.0),
        brep.Placement.frame([1.0, 1.0, -1.0], [1.0, 0.0, 0.0],
                             [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])))[0]
    return brep.cut(m, box(m, 2.0, 2.0, 2.0), corner).solids[0]


def bumped_l(m):
    """The L with a bump in its inner corner, from z = 0.8 to 1.2, 0.1 deep
    along the bisector."""
    c = 2.0 + 0.1 * math.sqrt(2.0)
    bump = prism(m, [(0.5, c - 0.5), (c - 0.5, 0.5), (0.5, 0.5)], 0.8, 0.4)
    return brep.fuse(m, l_block(m), bump).solids[0]


def volume(m, s, n=128):
    """The volume of the solid `s`."""
    return brep.signed_volume(m, m.solid(s).outer, n)


def faces(m, s):
    return len(brep.explore_faces(m, s))


def available():
    """Whether the module loaded swallows pockets (pull request #244): the
    rim of the cut cylinder is filleted at r = 0.14, refused before."""
    m = brep.Model()
    s, rim = tilted_cut(m, 2.0)
    try:
        brep.fillet(m, s, rim, 0.14)
    except brep.BRepError:
        return False
    return True


def chapter():
    m = brep.Model()

    # [rim]
    s, rim = tilted_cut(m, 2.0)       # the plane cuts the top too
    print(len(rim))                   # 3: two elliptic arcs, a segment
    filleted = brep.fillet(m, s, rim, 0.14)
    print(faces(m, s), faces(m, filleted))   # 4 6: the sliver gone
    # [/rim]

    # the reference: the cylinder of height 3, cut by the same plane
    s3, rim3 = tilted_cut(m, 3.0)
    reference = brep.fillet(m, s3, rim3, 0.14)

    # [arcs]
    arcs = [e for e in rim
            if type(m.edge(e).curve).__name__ != "LineCurve"]
    by_arcs = brep.fillet(m, s, arcs, 0.14)   # the segment not given
    # [/arcs]

    # [regimes]
    mitred = brep.fillet(m, s, rim, 0.03)     # mitres, the sliver kept
    try:
        brep.fillet(m, s, rim, 0.08)
    except brep.BRepError as error:
        print(error.code)   # BuildErrc.non_generic_configuration
        print(error)        # ... rolls over a sharp edge ... (overflow ...)
        overflow = error
    # [/regimes]

    # [flat]
    notched = notched_box(m, 0.1)
    pieces = vertical_edges(m, notched, 2.0, 2.0)   # 2: below, above
    rounded = brep.fillet(m, notched, pieces, 0.5)
    print(volume(m, rounded))         # 7.892699..., 8 - 2 (1 - pi/4) r^2
    # [/flat]

    plain = box(m, 2.0, 2.0, 2.0)
    plain_round = brep.fillet(m, plain, vertical_edges(m, plain, 2.0, 2.0), 0.5)
    deep = notched_box(m, 0.3)
    deep_pieces = vertical_edges(m, deep, 2.0, 2.0)

    ell = l_block(m)
    ell_round = brep.fillet(m, ell, vertical_edges(m, ell, 1.0, 1.0), 0.5)
    bumped = bumped_l(m)
    bumped_round = brep.fillet(m, bumped, vertical_edges(m, bumped, 1.0, 1.0), 0.5)

    return dict(m=m, s=s, rim=rim, filleted=filleted, s3=s3, reference=reference, arcs=arcs,
                by_arcs=by_arcs, mitred=mitred, overflow=overflow, notched=notched, pieces=pieces,
                rounded=rounded, plain=plain, plain_round=plain_round, deep=deep,
                deep_pieces=deep_pieces, ell=ell, ell_round=ell_round, bumped=bumped,
                bumped_round=bumped_round)


def verify():
    """Checks every claim of the section (requires pull request #244)."""
    r = chapter()
    m = r["m"]
    for k in ("filleted", "reference", "by_arcs", "mitred", "rounded", "plain_round", "ell_round",
              "bumped_round"):
        assert brep.check(m, r[k]).ok(), k

    # the cut cylinder: three edges, two arcs and a segment
    kinds = sorted(type(m.edge(e).curve).__name__ for e in r["rim"])
    assert len(kinds) == 3 and kinds.count("LineCurve") == 1, kinds
    assert len(r["arcs"]) == 2
    # the sliver of the top swallowed: one face out, three fillet faces in
    assert faces(m, r["s"]) == 4 and faces(m, r["filleted"]) == 6
    # the same solid as the fillet of the cylinder of height 3 (no sliver)
    v3 = volume(m, r["reference"])
    assert abs(volume(m, r["filleted"]) - v3) < 1e-6
    assert abs(volume(m, r["by_arcs"]) - v3) < 1e-6
    assert faces(m, r["by_arcs"]) == 6
    # a law with a point on each edge, the swallowed segment included (no effect)
    law = brep.RadiusLaw([brep.RadiusPoint(e, 0.5, 0.14) for e in r["rim"]])
    f = brep.fillet(m, r["s"], r["rim"], law)
    assert brep.check(m, f).ok() and abs(volume(m, f) - v3) < 1e-6
    # r = 0.03: three fillets, mitres at the corners, the sliver kept
    assert faces(m, r["mitred"]) == faces(m, r["s"]) + 3
    # r = 0.08: refused as an overflow, the model as it was
    assert r["overflow"].code == brep.BuildErrc.non_generic_configuration
    assert "overflow" in str(r["overflow"]), str(r["overflow"])
    for radius in (0.05, 0.105):
        try:
            brep.fillet(m, r["s"], r["rim"], radius)
            raise AssertionError(radius)
        except brep.BRepError as error:
            assert "overflow" in str(error)
    for radius in (0.11, 0.2):
        f = brep.fillet(m, r["s"], r["rim"], radius)
        s3, rim3 = tilted_cut(m, 3.0)
        g = brep.fillet(m, s3, rim3, radius)
        assert brep.check(m, f).ok() and abs(volume(m, f) - volume(m, g)) < 1e-6, radius

    # the flat on the box: two pieces, swallowed, the fillet of the box
    assert len(r["pieces"]) == 2
    exact = 8.0 - 2.0 * (1.0 - math.pi / 4.0) * 0.5**2
    assert abs(volume(m, r["rounded"]) - exact) < 1e-9
    assert abs(volume(m, r["rounded"]) - volume(m, r["plain_round"])) < 1e-9
    assert faces(m, r["rounded"]) == faces(m, r["plain_round"]) + 2
    # the model keeps the result only, not the filled copy
    before = m.count(brep.ShapeType.Solid)
    brep.fillet(m, r["notched"], r["pieces"], 0.5)
    assert m.count(brep.ShapeType.Solid) == before + 1

    # a flat deeper than r (sqrt 2 - 1): met, not swallowed
    f = brep.fillet(m, r["deep"], r["deep_pieces"], 0.2)     # free ends
    assert brep.check(m, f).ok() and faces(m, f) == faces(m, r["deep"]) + 2
    try:
        brep.fillet(m, r["deep"], r["deep_pieces"], 0.5)
        raise AssertionError("not refused")
    except brep.BRepError as error:
        assert "overflow" in str(error)

    # concave: the bump in the inner corner of the L swallowed (material added)
    assert volume(m, r["bumped_round"]) > volume(m, r["bumped"])
    assert abs(volume(m, r["bumped_round"]) - volume(m, r["ell_round"])) < 1e-9


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    fine = brep.MeshOptions(deflection=2e-4)

    def row(name, shapes, shift, eye, zoom, height=None):
        """`shapes` side by side, the k-th moved by k `shift`, seen from
        `eye` (a direction), framed on all of them (centred at `height`)."""
        p = rd.plotter()
        for k, s in enumerate(shapes):
            move = brep.Placement.frame([k * a for a in shift], [1, 0, 0], [0, 1, 0], [0, 0, 1])
            rd.add_shape(p, m, brep.copy_shape(m, s, move) if k else s, options=fine)
        p.camera_position = [eye, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]
        p.reset_camera()
        if height is not None:   # the camera moved up or down, the same view
            x, y, z = p.camera.focal_point
            px, py, pz = p.camera.position
            p.camera.focal_point = (x, y, height)
            p.camera.position = (px, py, pz + height - z)
        p.camera.zoom(zoom)
        rd.save(p, out / name)

    # the cut cylinder; mitres at r = 0.03 (the sliver kept); r = 0.14 (swallowed)
    row("po_tilted_rim.png", [r["s"], r["mitred"], r["filleted"]], [1.3, -2.05, 0.0],
        (-1.6, -1.0, 2.6), 1.6, 1.1)
    # the flat across the edge of the box, and the box filleted through it
    row("po_flat.png", [r["notched"], r["rounded"]], [-3.0, 3.0, 0.0], (1.0, 1.0, 0.6), 1.15)
    # the bump in the inner corner of the L, and the L filleted through it
    row("po_concave.png", [r["bumped"], r["bumped_round"]], [-3.0, 3.0, 0.0], (1.0, 1.0, 0.6), 1.15)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
