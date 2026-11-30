"""Booleans, sections and splits of the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/06_booleans_sections.md`.

    python booleans.py            # runs the examples and checks their results
    python booleans.py --render   # also renders the figures of the chapter

A box and a cylinder lying across its top are fused, cut and intersected; stacked boxes are fused
with and without the unification of their faces; solids touching at a point and along a line are
fused; points are classified against a solid; a part is cut by successive planes; faces are split
by a plane, by another shape and by an edge.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

brep = gbs.brep


def box(m, origin, size):
    """The box [origin, origin + size]: a rectangle extruded along z."""
    (x, y, z), (dx, dy, dz) = origin, size
    corners = [[x, y, z], [x + dx, y, z], [x + dx, y + dy, z], [x, y + dy, z]]
    v = [brep.make_vertex(m, p) for p in corners]
    wire = brep.make_wire(m, [brep.make_edge(m, v[i], v[(i + 1) % 4])
                              for i in range(4)])
    plane = gbs.Plane([[x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-1.0, dx + 1.0, -1.0, dy + 1.0])
    prism = brep.make_prism(m, brep.make_face(m, plane, wire), [0, 0, dz])
    return brep.explore_solids(m, prism.shape)[0]


def cylinder(m, base, axis, x, radius, length):
    """The cylinder of `radius` from `base` along the unit vector `axis`;
    its seam is at base + radius x."""
    frame = [base, axis, x]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    edge = brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)
    r = 2.0 * radius
    disk = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]),
                          brep.make_wire(m, [edge]))
    prism = brep.make_prism(m, disk, [length * a for a in axis])
    return brep.explore_solids(m, prism.shape)[0]


def ball(m, center, radius):
    """The sphere of `radius` at `center`: a half disk of the plane y = 0
    turned around the vertical axis through `center`."""
    cx, cy, cz = center
    top = brep.make_vertex(m, [cx, cy, cz + radius])
    bottom = brep.make_vertex(m, [cx, cy, cz - radius])
    frame = [[cx, cy, cz], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]]
    half = gbs.EllipseCurve(radius, radius, frame, -math.pi / 2, math.pi / 2)
    arc = brep.make_edge(m, half, -math.pi / 2, math.pi / 2, bottom, top)
    wire = brep.make_wire(m, [arc, brep.make_edge(m, top, bottom)])
    r = 2.0 * radius
    disk = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]), wire)
    turn = brep.make_revolution(m, disk, list(center), [0.0, 0.0, 1.0])
    return brep.explore_solids(m, turn.shape)[0]


def volume(m, shape, n=128):
    """Volume of the solids of `shape`: outer shells and cavities."""
    total = 0.0
    for s in brep.explore_solids(m, shape):
        solid = m.solid(s)
        for shell in [solid.outer, *solid.voids]:
            total += brep.signed_volume(m, shell, n)
    return total


def faces(m, shape):
    """How many faces `shape` has."""
    return len(brep.explore_faces(m, shape))


# [constants]
# the box [0, 3] x [0, 2] x [0, 1.5]; the cylinder of radius 0.7 along x
# whose axis lies on its top, along its middle
SIZE, RADIUS = (3.0, 2.0, 1.5), 0.7
X, DOWN = [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]
# [/constants]


def tutorial():
    """The steps of the chapter, in order; returns what the figures and the
    checks need."""
    # [operands]
    m = brep.Model()
    a = box(m, (0.0, 0.0, 0.0), SIZE)
    # 4 long, from x = -0.5; its seam at the bottom, inside the box
    b = cylinder(m, [-0.5, 1.0, 1.5], X, DOWN, RADIUS, 4.0)
    # [/operands]

    # [operations]
    union = brep.fuse(m, a, b)
    groove = brep.cut(m, a, b)          # a minus b
    inside = brep.common(m, a, b)
    for r in (union, groove, inside):
        print(len(r.solids), faces(m, r.shape), brep.check(m, r.shape).ok())
    # 1 10 True / 1 8 True / 1 4 True
    print(volume(m, groove.shape))      # 6.690929..., 9 - 3 pi 0.7^2 / 2
    # [/operations]

    # [origin]
    origin = [o for _, o in union.faces]
    print(origin.count(brep.FaceOrigin.A),
          origin.count(brep.FaceOrigin.B))        # 7 3
    same = brep.boolean(m, brep.BooleanOp.Cut, a, b)
    print(faces(m, same.shape))                   # 8, as brep.cut
    # [/origin]

    # [unify]
    top = box(m, (0.0, 0.0, 1.5), SIZE)           # on the top of a
    stacked = brep.fuse(m, a, top)
    raw = brep.fuse(m, a, top, unify=False)
    print(faces(m, stacked.shape), faces(m, raw.shape))    # 6 10
    print(len(brep.common(m, a, top).solids))     # 0: they only touch
    # [/unify]

    # [contacts]
    sphere = ball(m, (1.5, 1.0, 2.5), 1.0)        # touches the top centre
    lying = cylinder(m, [-0.5, 1.0, 2.0], X, DOWN, 0.5, 4.0)
    at_point = brep.fuse(m, a, sphere)
    along_line = brep.fuse(m, a, lying)
    print(len(at_point.solids), len(along_line.solids))     # 2 2
    print(type(along_line.shape).__name__)                  # CompoundId
    # [/contacts]

    # [classify]
    solid = groove.solids[0]
    for p in ([1.5, 1.0, 0.5], [1.5, 1.0, 1.0], [0.0, 1.0, 0.5]):
        print(brep.classify(m, solid, p))
    # Location.In, Location.Out (in the groove), Location.On (a side)
    f = brep.explore_faces(m, a)[0]
    uv = brep.interior_point(m, f)
    print(brep.classify(m, f, uv))                # Location.In
    print(brep.classify_face(m, f, b))            # Location.Out
    # [/classify]

    # [section]
    plane = gbs.Plane([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                      [-5.0, 5.0, -5.0, 5.0])     # the plane x = 1
    cut_by_plane = brep.section(m, union.shape, plane)
    print(len(cut_by_plane.edges), len(cut_by_plane.wires))  # 6 1
    print(m.wire(cut_by_plane.wires[0]).closed)              # True
    meet = brep.section(m, a, b)
    print(len(meet.edges), len(meet.wires), meet.complete)   # 6 1 True
    # [/section]

    # [slices]
    hole = cylinder(m, [1.5, 1.0, -0.5], [0.0, 0.0, 1.0], X, 0.4, 3.0)
    drilled = brep.cut(m, union.shape, hole).solids[0]
    slices = []
    for k in range(10):
        x = 0.15 + 0.3 * k
        at_x = gbs.Plane([[x, 0.0, 0.0], X, [0.0, 1.0, 0.0]],
                         [-5.0, 5.0, -5.0, 5.0])
        slices.append(brep.section(m, drilled, at_x))
    print([len(s.wires) for s in slices])
    # [1, 1, 1, 1, 2, 2, 1, 1, 1, 1]: two where the plane crosses the hole
    # [/slices]

    # [split]
    plate = box(m, (0.0, 0.0, 0.0), SIZE)
    tilted = gbs.Plane([[1.5, 1.0, 0.75], [0.2, 0.1, 1.0], [1.0, 0.0, -0.2]],
                       [-10.0, 10.0, -10.0, 10.0])
    pieces = brep.split(m, plate, tilted)
    print(len(pieces.faces), faces(m, plate))     # 4 sides split: 10
    print(len(brep.explore_solids(m, plate)))     # 1: still one solid
    grooved = box(m, (0.0, 0.0, 0.0), SIZE)
    by_shape = brep.split(m, grooved, b)          # b is not changed
    print(len(by_shape.faces), faces(m, grooved))           # 3 10
    # [/split]

    # [split_face]
    slab = box(m, (0.0, 0.0, 0.0), SIZE)
    upper = [f for f in brep.explore_faces(m, slab)
             if all(m.vertex(v).pnt[2] == 1.5
                    for v in brep.explore_vertices(m, f))][0]
    # the plane of the top face: (u, v) = (x, y)
    edge = brep.make_edge(m, [1.0, 0.0, 1.5], [2.0, 2.0, 1.5])
    e = m.edge(edge)
    pcurve = gbs.BSCurve2d([[1.0, 0.0], [2.0, 2.0]],
                           [e.u1, e.u1, e.u2, e.u2], 1)
    halves = brep.split_face(m, upper, [(edge, pcurve)])
    print(len(halves.faces), faces(m, slab))      # 2 7
    # [/split_face]

    # [error]
    try:
        brep.fuse(m, a, f)          # f is a face, not a solid
    except brep.BRepError as error:
        print(error.code)           # BuildErrc.invalid_id
    # [/error]

    # [off_box]
    om = brep.Model()
    bar = box(om, (0.0, 0.0, 0.0), (2.0, 1.0, 1.0))
    bottom = [f for f in brep.explore_faces(om, bar)
              if all(om.vertex(v).pnt[2] == 0.0 for v in brep.explore_vertices(om, f))][0]
    edited = om.face(bottom)                          # edited by hand: its plane
    edited.surface = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                               [0.0, 1.0, 0.0, 1.0])  # bounded to x <= 1
    om.set_face(bottom, edited)
    print(brep.check(om, bar).ok())                   # True: check does not see it
    pin = cylinder(om, [1.5, 0.5, -0.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.2, 2.0)
    try:
        brep.cut(om, bar, pin)      # the hole at x = 1.5, beyond the box
    except brep.BRepError as error:
        print(error.code, error.shapes == (bottom,))  # BuildErrc.edge_off_surface True
    reread = brep.read_brep_text(brep.write_brep_text(om))
    print(reread.face(bottom).surface.bounds())       # [-0.2, 2.2, 0.0, 1.0]: grown
    drilled_bar = brep.cut(reread, bar, pin).shape    # 2 - 0.04 pi
    # [/off_box]

    return dict(om=om, bar=bar, bottom=bottom, pin=pin, reread=reread, drilled_bar=drilled_bar,
                m=m, a=a, b=b, union=union, groove=groove, inside=inside, top=top, stacked=stacked, raw=raw,
                sphere=sphere, lying=lying, at_point=at_point, along_line=along_line, solid=solid, face=f, uv=uv,
                plane=plane, cut_by_plane=cut_by_plane, meet=meet, plate=plate, pieces=pieces, grooved=grooved,
                by_shape=by_shape, slab=slab, upper=upper, halves=halves, drilled=drilled, slices=slices)


def counts(m):
    T = brep.ShapeType
    return [m.count(t) for t in (T.Vertex, T.Edge, T.Face, T.Wire, T.Shell, T.Solid, T.Compound)]


def grid():
    """Points of a grid around the box, on the planes of its faces too."""
    xs = [-0.5 + 0.5 * i for i in range(9)]
    ys = [-0.5 + 0.5 * j for j in range(7)]
    zs = [-0.25 + 0.25 * k for k in range(9)]
    return [[x, y, z] for x in xs for y in ys for z in zs]


def verify():
    """Runs the chapter and checks every result it states."""
    r = tutorial()
    m = r["m"]
    E = brep.BuildErrc
    a, b = r["a"], r["b"]
    half = math.pi * RADIUS**2 / 2.0
    # the three operations: volumes, faces, operands unchanged
    for key, n_faces, exact in (("union", 10, 9.0 + 2.5 * 2.0 * half), ("groove", 8, 9.0 - 3.0 * half),
                                ("inside", 4, 3.0 * half)):
        res = r[key]
        assert len(res.solids) == 1 and faces(m, res.shape) == n_faces and brep.check(m, res.shape).ok()
        assert isinstance(res.shape, brep.SolidId) and res.shape == res.solids[0]
        assert math.isclose(volume(m, res.shape), exact, rel_tol=1e-7), (key, volume(m, res.shape), exact)
    assert faces(m, a) == 6 and faces(m, b) == 3
    assert math.isclose(volume(m, a), 9.0, rel_tol=1e-12)
    assert math.isclose(volume(m, b), math.pi * RADIUS**2 * 4.0, rel_tol=1e-7)
    origin = [o for _, o in r["union"].faces]
    assert (origin.count(brep.FaceOrigin.A), origin.count(brep.FaceOrigin.B)) == (7, 3)
    assert {f for f, _ in r["union"].faces} == set(brep.explore_faces(m, r["union"].shape))
    for op, fn in ((brep.BooleanOp.Fuse, brep.fuse), (brep.BooleanOp.Cut, brep.cut), (brep.BooleanOp.Common, brep.common)):
        assert faces(m, brep.boolean(m, op, a, b).shape) == faces(m, fn(m, a, b).shape)
    # stacked boxes: one box 3 x 2 x 3 of 6 faces, or 10 without unify; nothing in common
    for key in ("stacked", "raw"):
        res = r[key]
        assert len(res.solids) == 1 and brep.check(m, res.shape).ok()
        assert math.isclose(volume(m, res.shape), 18.0, rel_tol=1e-9)
    assert faces(m, r["stacked"].shape) == 6 and faces(m, r["raw"].shape) == 10
    empty = brep.common(m, a, r["top"])
    assert empty.solids == [] and isinstance(empty.shape, brep.CompoundId) and faces(m, empty.shape) == 0
    # contacts: two solids each, valid, the volumes added
    for key, other in (("at_point", 4.0 / 3.0 * math.pi), ("along_line", math.pi * 0.25 * 4.0)):
        res = r[key]
        assert len(res.solids) == 2 and isinstance(res.shape, brep.CompoundId)
        assert all(brep.check(m, s).ok() for s in res.solids) and brep.check(m, res.shape).ok()
        # the two solids share no edge: their shells stay manifold
        e0, e1 = (set(brep.explore_edges(m, s)) for s in res.solids)
        assert not e0 & e1
        assert math.isclose(volume(m, res.shape), 9.0 + other, rel_tol=1e-7)
    assert brep.common(m, a, r["sphere"]).solids == [] and brep.common(m, a, r["lying"]).solids == []
    # classification
    L = brep.Location
    solid = r["solid"]
    assert [brep.classify(m, solid, p) for p in ([1.5, 1.0, 0.5], [1.5, 1.0, 1.0], [0.0, 1.0, 0.5])] == [L.In, L.Out, L.On]
    assert brep.classify(m, solid, [1.5, 1.0, 0.8]) == L.On  # the bottom of the groove
    assert brep.classify(m, r["face"], r["uv"]) == L.In
    assert brep.classify_face(m, r["face"], b) == L.Out
    for f, o in r["groove"].faces:  # the faces of a minus b: on a from a, inside a from b
        assert brep.classify_face(m, f, a) == (L.On if o == brep.FaceOrigin.A else L.In)
    # sections
    sec = r["cut_by_plane"]
    assert len(sec.edges) == 6 and len(sec.wires) == 1 and m.wire(sec.wires[0]).closed and sec.complete
    assert all(not e.face_b.valid() for e in sec.edges)  # a surface has no faces
    meet = r["meet"]
    assert len(meet.edges) == 6 and len(meet.wires) == 1 and m.wire(meet.wires[0]).closed
    assert meet.complete and not meet.singular and not meet.points and not meet.coincident
    assert {e.face_b for e in meet.edges} == set(brep.explore_faces(m, b)) - {f for f in brep.explore_faces(m, b) if type(m.face(f).surface).__name__ == "Plane"}
    on_top = brep.section(m, a, gbs.Plane([[0.0, 0.0, 1.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-5.0, 5.0, -5.0, 5.0]))
    assert len(on_top.edges) == 0 and len(on_top.boundary_edges) == 4 and len(on_top.coincident) == 1
    assert not on_top.coincident[0][1].valid()
    # a section adds its edges and wires to the model, the shapes are kept
    before = counts(m)
    n_faces = faces(m, a)
    brep.section(m, a, b)
    after = counts(m)
    assert after[1] > before[1] and after[3] > before[3] and faces(m, a) == n_faces
    # splits: still one solid, valid, the same volume
    for key, n_faces in (("plate", 10), ("grooved", 10)):
        shape = r[key]
        assert faces(m, shape) == n_faces and len(brep.explore_solids(m, shape)) == 1 and brep.check(m, shape).ok()
        assert math.isclose(volume(m, shape), 9.0, rel_tol=1e-9)
    assert len(r["pieces"].faces) == 4 and all(len(p) == 2 for _, p in r["pieces"].faces)
    assert sorted(len(p) for _, p in r["by_shape"].faces) == [2, 2, 3] and r["by_shape"].dangling == []
    assert faces(m, b) == 3 and math.isclose(volume(m, b), math.pi * RADIUS**2 * 4.0, rel_tol=1e-7)
    assert len(r["halves"].faces) == 2 and r["halves"].dangling == []
    top_plane = m.face(r["halves"].faces[0]).surface
    for u, v in ((0.0, 0.0), (1.0, 2.0), (3.0, 0.5)):
        assert list(top_plane.value(u, v)) == [u, v, 1.5]
    assert faces(m, r["slab"]) == 7 and brep.check(m, r["slab"]).ok()
    assert math.isclose(volume(m, r["slab"]), 9.0, rel_tol=1e-9)
    # refusals: an operand without solid; the model left as it was
    before = counts(m)
    for x, y in ((a, r["face"]), (r["face"], a)):
        try:
            brep.fuse(m, x, y)
            raise AssertionError("not refused")
        except brep.BRepError as error:
            assert error.code == E.invalid_id
    assert counts(m) == before
    # a face beyond the box of its surface: refused by every operation, named, the model as it was
    om, bar, pin = r["om"], r["bar"], r["pin"]
    assert brep.check(om, bar).ok()
    before = counts(om)
    for name, call in (("boolean", lambda: brep.cut(om, bar, pin)), ("boolean", lambda: brep.fuse(om, bar, pin)),
                       ("boolean", lambda: brep.common(om, bar, pin)), ("section", lambda: brep.section(om, bar, pin)),
                       ("split", lambda: brep.split(om, bar, pin)),
                       ("offset_solid", lambda: brep.offset_solid(om, bar, 0.1)),
                       ("make_thick", lambda: brep.make_thick(om, bar, [], -0.1))):
        try:
            call()
            raise AssertionError(name + " not refused")
        except brep.BRepError as error:
            assert error.code == E.edge_off_surface and list(error.shapes) == [r["bottom"]], (name, error)
            assert f"{name}: the box of the surface of a face does not cover its boundary" in str(error)
            assert "read the model again with read_brep" in str(error)
    assert counts(om) == before
    reread = r["reread"]
    again = brep.read_brep_text(brep.write_brep_text(om))
    assert not brep.equal(om, again)        # first difference: the box grown at reading
    assert brep.first_difference(om, again) == f"face {int(r['bottom'])}: surface bounds differ"
    assert reread.face(r["bottom"]).surface.bounds() == [-0.2, 2.2, 0.0, 1.0]
    assert brep.check(reread, r["drilled_bar"]).ok()
    assert abs(volume(reread, r["drilled_bar"]) - (2.0 - 0.04 * math.pi)) < 1e-7
    # the cloud of the figure: every location found
    found = {brep.classify(m, solid, p) for p in grid()}
    assert found == {L.In, L.Out, L.On}
    # the sections of the part: closed wires, two where the plane crosses the hole
    assert brep.check(m, r["drilled"]).ok()
    assert [len(sec.wires) for sec in r["slices"]] == [1, 1, 1, 1, 2, 2, 1, 1, 1, 1]
    for sec in r["slices"]:
        assert sec.complete and all(m.wire(w).closed for w in sec.wires)


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = tutorial()
    m = r["m"]
    red = "#d62728"
    fine = brep.MeshOptions(deflection=0.002)

    def views(n):
        p = pv.Plotter(off_screen=True, window_size=rd.SIZE, shape=(1, n), border=False)
        p.set_background("white")
        return p

    def titled(p, text):
        p.add_text(text, position="upper_edge", font_size=12, color="black")

    p = rd.plotter()
    rd.add_shape(p, m, r["a"], opacity=0.35, color="#4e79a7", options=fine)
    rd.add_shape(p, m, r["b"], opacity=0.8, color="#f28e2b", options=fine)
    rd.frame(p)
    rd.save(p, out / "bo_operands.png")

    p = views(3)
    for k, (key, title) in enumerate((("union", "fuse"), ("groove", "cut"), ("inside", "common"))):
        p.subplot(0, k)
        rd.add_shape(p, m, r[key].shape, options=fine)
        titled(p, title)
        rd.frame(p, zoom=0.85)
    rd.save(p, out / "bo_operations.png")

    p = views(2)
    for k, (key, title) in enumerate((("stacked", "unify=True: 6 faces"), ("raw", "unify=False: 10 faces"))):
        p.subplot(0, k)
        rd.add_shape(p, m, r[key].shape, options=fine)
        titled(p, title)
        rd.frame(p, zoom=0.9)
    rd.save(p, out / "bo_unify.png")

    p = views(2)
    for k, key in enumerate(("at_point", "along_line")):
        p.subplot(0, k)
        for s, color in zip(r[key].solids, ("#4e79a7", "#f28e2b")):
            rd.add_shape(p, m, s, color=color, options=fine)
        rd.frame(p, zoom=0.9)
    rd.save(p, out / "bo_contacts.png")

    # the points of a grid classified against the box with its groove
    L = brep.Location
    solid = r["solid"]
    pts = grid()
    where = [brep.classify(m, solid, q) for q in pts]
    p = rd.plotter()
    rd.add_shape(p, m, solid, opacity=0.15, color="#bbbbbb", options=fine)
    for loc, color, size in ((L.In, "#2ca02c", 12), (L.On, "#ff7f0e", 12), (L.Out, "#9e9e9e", 5)):
        q = np.array([x for x, w in zip(pts, where) if w == loc])
        p.add_mesh(pv.PolyData(q), color=color, point_size=size, render_points_as_spheres=True)
    rd.frame(p, zoom=1.3)
    rd.save(p, out / "bo_classify.png")

    # successive sections of a part by planes x = const
    p = rd.plotter()
    rd.add_shape(p, m, r["drilled"], opacity=0.2, color="#4e79a7", options=fine, edges=False)
    for sec in r["slices"]:
        p.add_mesh(rd.edge_lines(m, sec.compound), color=red, line_width=4)
    rd.frame(p, zoom=1.1)
    rd.save(p, out / "bo_sections.png")

    p = views(2)
    for k, key in enumerate(("plate", "grooved")):
        p.subplot(0, k)
        # every edge drawn: the cuts part pieces of one surface
        rd.add_shape(p, m, r[key], options=fine, seams=True)
        rd.frame(p, zoom=0.9)
    rd.save(p, out / "bo_split.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
