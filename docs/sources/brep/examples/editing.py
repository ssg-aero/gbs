"""Checking and editing shapes with the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/04_checking_and_editing.md`.

    python editing.py            # runs the examples and checks their results
    python editing.py --render   # also renders the figures of the chapter

A box is checked, broken on purpose and checked again; an edge is split; a shell is turned inside
out; a part is copied by rigid placements into a circular pattern; entities are named, erased,
compacted, and a model is appended to another.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

from building import Z_UP, box, cylinder, polygon_face

brep = gbs.brep
T = brep.ShapeType


def rotation_z(angle):
    """The rotation of `angle` (radians) about the axis z."""
    c, s = math.cos(angle), math.sin(angle)
    p = brep.Placement()
    p.r = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]  # the rows of R
    return p


def bracket(m):
    """An L-shaped bracket: an L of the plane z = 0 extruded along z."""
    corners = [[2.0, -0.4, 0.0], [3.6, -0.4, 0.0], [3.6, 0.4, 0.0],
               [3.2, 0.4, 0.0], [3.2, 0.0, 0.0], [2.0, 0.0, 0.0]]
    face = polygon_face(m, Z_UP, corners)
    sweep = brep.make_prism(m, face, [0.0, 0.0, 0.6])
    return brep.explore_solids(m, sweep.shape)[0]


def checking():
    # [check]
    m = brep.Model()
    part = box(m, 2.0, 1.5, 1.0)
    print(brep.check(m, part).ok())                 # True
    # move a corner by 1e-3 along x: a broken box
    corner = brep.explore_vertices(m, part)[0]
    v = m.vertex(corner)                            # a copy
    v.pnt = [v.pnt[0] + 1e-3, v.pnt[1], v.pnt[2]]
    m.set_vertex(corner, v)                         # written back
    report = brep.check(m, part)
    print(report.ok(), report.count(brep.Issue.vertex_off_curve))  # False 3
    for entry in report.entries:
        print(entry.issue, entry.shape, entry.detail)
    # Issue.vertex_off_curve EdgeId(4) v1 at 0.001000
    # Issue.vertex_off_curve EdgeId(5) v1 at 0.001000
    # Issue.vertex_off_curve EdgeId(16) v2 at 0.001000
    # [/check]

    # [topology_only]
    print(brep.check(m, part, geometry=False).ok())   # True
    # [/topology_only]
    entries = [(e.issue, e.shape, e.detail) for e in report.entries]
    v.pnt = [v.pnt[0] - 1e-3, v.pnt[1], v.pnt[2]]
    m.set_vertex(corner, v)                         # the box repaired

    # [reverse]
    shell = m.solid(part).outer
    inside_out = m.shell(shell)
    inside_out.faces = [brep.FaceUse(u.face, brep.reverse(u.orient))
                        for u in inside_out.faces]
    m.set_shell(shell, inside_out)
    print(brep.signed_volume(m, shell))             # -3.0
    report = brep.check(m, part)
    print(report.has(brep.Issue.solid_not_outward, part))   # True
    # [/reverse]
    turned = report
    inside_out.faces = [brep.FaceUse(u.face, brep.reverse(u.orient)) for u in inside_out.faces]
    m.set_shell(shell, inside_out)                  # back outwards

    # [split]
    edge = brep.explore_edges(m, part)[0]
    e = m.edge(edge)
    first, second, middle = brep.split_edge(m, edge, (e.u1 + e.u2) / 2)
    print(first == edge, m.vertex(middle).pnt)      # True [1.0, 0.0, 0.0]
    print(len(brep.explore_edges(m, part)))         # 13
    print(brep.check(m, part).ok())                 # True
    # [/split]
    return dict(m=m, part=part, corner=corner, entries=entries, turned=turned, edge=edge, first=first,
                second=second, middle=middle)


def placements():
    # [placement]
    move = brep.Placement()                 # the identity
    move.t = [5.0, 0.0, 0.0]                # a translation
    quarter = rotation_z(math.pi / 2)
    print((move * quarter).apply([1.0, 0.0, 0.0]))   # [5.0, 1.0, 0.0]
    print((quarter * move).apply([1.0, 0.0, 0.0]))   # [3.7e-16, 6.0, 0.0]
    # the frame of origin (0, 0, 0) and axes (y, -x, z): the same quarter
    frame = brep.Placement.frame([0.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                                 [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    print((frame * quarter.inverse()).is_identity())  # True
    # [/placement]
    return dict(move=move, quarter=quarter, frame=frame)


def pattern():
    # [copy]
    m = brep.Model()
    part = bracket(m)
    m.set_name(part, "bracket")
    edges = m.count(T.Edge)
    copy = brep.copy_shape(m, part, rotation_z(math.pi / 4))
    print(m.count(T.Edge) - edges)          # 18: the edges of the copy
    print(m.name(copy))                     # bracket
    print(brep.signed_volume(m, m.solid(copy).outer))   # 0.48, as the part
    # [/copy]

    # [pattern]
    hub = cylinder(m, 2.0, 0.6)
    copies = [brep.copy_shape(m, part, rotation_z(k * math.pi / 4))
              for k in range(2, 8)]
    wheel = brep.make_compound(m, [hub, part, copy] + copies)
    print(len(brep.explore_solids(m, wheel)))   # 9
    # [/pattern]

    # [instances]
    key = brep.new_part(m)
    brep.set_instance(m, part, brep.InstanceOf(key))   # at the identity
    moved = brep.copy_shape(m, part, rotation_z(math.pi))
    print(brep.instance(m, moved).part == key)          # True
    print(brep.instance(m, moved).place.r[0])           # [-1.0, -1.2e-16, 0.0]
    # [/instances]
    return dict(m=m, part=part, copy=copy, hub=hub, copies=copies, wheel=wheel, key=key, moved=moved, edges=edges)


def model_edits():
    # [names]
    m = brep.Model()
    part = box(m, 2.0, 1.5, 1.0)
    m.set_name(part, "block")
    m.set_external_id(part, 1234)
    print(m.name(part), m.external_id(part))     # block 1234
    m.set_external_id(part, None)                # removed
    print(m.external_id(part))                   # None
    # [/names]

    # [split_name]
    edge = brep.explore_edges(m, part)[0]
    m.set_name(edge, "rim")
    first, second, _ = brep.split_edge(m, edge, 0.5)
    print(m.name(first), m.name(second))         # rim rim
    # [/split_name]

    # [erase]
    other = box(m, 1.0, 1.0, 1.0)
    shell = m.solid(other).outer
    m.erase(other)
    print(m.alive(other), m.alive(shell))        # False True: no cascade
    # [/erase]

    # [compact]
    remap = m.compact()
    print(remap.map(other).valid())              # False: it was erased
    print(remap.map(part))                       # SolidId(0)
    # [/compact]

    # [append]
    target = brep.Model()
    box(target, 1.0, 1.0, 1.0)
    added = target.append(m)
    copy = added.map(part)                       # the block, in target
    print(copy, target.name(copy))               # SolidId(1) block
    # [/append]
    return dict(m=m, part=part, edge=edge, first=first, second=second, other=other, shell=shell, remap=remap,
                target=target, added=added, copy=copy)


def verify():
    """Runs the chapter and checks every result it states."""
    I = brep.Issue

    r = checking()
    m, part = r["m"], r["part"]
    assert r["entries"] == [(I.vertex_off_curve, brep.EdgeId(4), "v1 at 0.001000"),
                            (I.vertex_off_curve, brep.EdgeId(5), "v1 at 0.001000"),
                            (I.vertex_off_curve, brep.EdgeId(16), "v2 at 0.001000")], r["entries"]
    # the three edges at the corner moved
    idx = brep.TopologyIndex(m, part)
    assert sorted(idx.edges_of(r["corner"])) == [brep.EdgeId(4), brep.EdgeId(5), brep.EdgeId(16)]
    assert r["turned"].has(I.solid_not_outward, part) and r["turned"].count(I.solid_not_outward) == 1
    assert r["first"] == r["edge"] and m.vertex(r["middle"]).pnt == [1.0, 0.0, 0.0]
    assert len(brep.explore_edges(m, part)) == 13 and brep.check(m, part).ok()
    for w in (m.face(f).wires[0] for f in brep.TopologyIndex(m, part).faces_of(r["second"])):
        assert len(m.wire(w).coedges) == 5  # both faces along the edge use the two halves
    assert math.isclose(brep.signed_volume(m, m.solid(part).outer), 3.0, rel_tol=1e-12)
    # split_edge refuses a parameter outside the edge
    try:
        brep.split_edge(m, r["first"], 5.0)
        raise AssertionError("refused")
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_bounds
    # the tolerance of an edge above that of its vertices
    e = brep.explore_edges(m, part)[1]
    x = m.edge(e)
    x.tol = 1e-3
    m.set_edge(e, x)
    assert brep.check(m, part).has(I.tolerance_order_violated, e)

    r = placements()
    assert r["move"].apply([0.0, 0.0, 0.0]) == [5.0, 0.0, 0.0]
    assert [round(c, 12) for c in (r["move"] * r["quarter"]).apply([1.0, 0.0, 0.0])] == [5.0, 1.0, 0.0]
    assert [round(c, 12) for c in (r["quarter"] * r["move"]).apply([1.0, 0.0, 0.0])] == [0.0, 6.0, 0.0]
    assert (r["frame"] * r["quarter"].inverse()).is_identity(1e-15)
    assert r["move"].inverse().apply([5.0, 0.0, 0.0]) == [0.0, 0.0, 0.0]

    r = pattern()
    m, part, copy = r["m"], r["part"], r["copy"]
    assert m.count(T.Solid) == 10
    vol = brep.signed_volume(m, m.solid(part).outer)
    assert math.isclose(vol, (1.6 * 0.4 + 0.4 * 0.4) * 0.6, rel_tol=1e-12), vol  # the L times the height
    for c in [copy] + r["copies"]:
        assert brep.check(m, c).ok() and math.isclose(brep.signed_volume(m, m.solid(c).outer), vol, rel_tol=1e-12)
        assert [len(f(m, c)) for f in (brep.explore_faces, brep.explore_edges, brep.explore_vertices)] == [8, 18, 12]
        assert m.name(c) == "bracket"
    assert len(brep.explore_solids(m, r["wheel"])) == 9
    # the copy at 45 degrees: its box
    lo, hi = brep.bounding_box(m, copy)
    assert hi[0] < 3.6 and hi[1] > 2.0
    # the original is unchanged
    lo, hi = brep.bounding_box(m, part)
    assert abs(lo[0] - 2.0) < 1.1e-6 and abs(hi[0] - 3.6) < 1.1e-6
    inst = brep.instance(m, r["moved"])
    assert inst.part == r["key"] and inst.place.r[0][0] == -1.0
    assert brep.instance(m, part).place.is_identity()
    # copy_shape of a dead shape; a part key that new_part did not give
    try:
        brep.copy_shape(m, brep.SolidId(999), brep.Placement())
        raise AssertionError("refused")
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_id
    try:
        brep.set_instance(m, part, brep.InstanceOf(r["key"] + 100))
        raise AssertionError("refused")
    except brep.BRepError:
        pass

    r = model_edits()
    m, target = r["m"], r["target"]
    assert m.name(r["part"]) == "block" and m.external_id(r["part"]) is None
    remap = r["remap"]
    assert m.name(remap.map(r["first"])) == m.name(remap.map(r["second"])) == "rim"
    assert not r["remap"].map(r["other"]).valid() and r["remap"].map(r["part"]) == brep.SolidId(0)
    assert m.count(T.Solid) == 1 and m.count(T.Shell) == 2  # the shell of the erased solid is still there
    assert r["copy"] == brep.SolidId(1) and target.name(r["copy"]) == "block" and target.count(T.Solid) == 2
    assert brep.check(target, r["copy"]).ok()
    # append refuses another unit
    inches = brep.Model()
    inches.unit_scale = 25.4
    try:
        inches.append(m)
        raise AssertionError("refused")
    except brep.BRepError:
        pass
    # a name on a dead shape
    try:
        m.set_name(brep.FaceId(10_000), "x")
        raise AssertionError("refused")
    except brep.BRepError:
        pass


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = pattern()
    m = r["m"]
    p = rd.plotter()
    rd.add_shape(p, m, r["hub"], color="#bab0ac")
    for k, s in enumerate([r["part"], r["copy"]] + r["copies"]):
        rd.add_shape(p, m, s, color=rd.PALETTE[k % len(rd.PALETTE)])
    p.view_vector((0.6, -1.0, 1.2))
    p.reset_camera()
    p.camera.zoom(1.3)
    rd.save(p, out / "ed_pattern.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
