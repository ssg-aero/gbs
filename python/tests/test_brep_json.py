"""Exact files of a BREP model: brep.write_brep / read_brep (gbs-io/brep_json.h)."""
import copy
import json
import pickle

import pytest

import pygbs.gbs as gbs

brep = gbs.brep


def quad(a, b, c, d):
    return gbs.BSSurface3d([a, b, c, d], [0., 0., 1., 1.], [0., 0., 1., 1.], 1, 1)


def box(m, size=1.0):
    corner = lambda i: [size * (i & 1), size * ((i >> 1) & 1), size * ((i >> 2) & 1)]
    faces = []
    for axis in range(3):
        for side in range(2):
            a1, a2 = (axis + 1) % 3, (axis + 2) % 3
            idx = lambda u, v: (side << axis) | (u << a1) | (v << a2)
            faces.append(brep.make_face(m, quad(corner(idx(0, 0)), corner(idx(1, 0)), corner(idx(0, 1)), corner(idx(1, 1)))))
    return brep.make_solid(m, brep.sew(m, faces, tol=1e-6).shells[0])


def test_write_read(tmp_path):
    m = brep.Model()
    s = box(m, 2.0)
    m.set_name(s, "box")
    m.set_external_id(brep.FaceId(2), 42)
    dead = brep.make_vertex(m, [5., 5., 5.])
    m.erase(dead)
    m.unit_scale = 25.4
    path = tmp_path / "box.brep"
    brep.write_brep(m, path)
    back = brep.read_brep(path)
    assert brep.equal(m, back) and brep.first_difference(m, back) is None
    assert back.name(s) == "box" and back.external_id(brep.FaceId(2)) == 42
    assert not back.alive(dead)  # dead, at the same id
    assert brep.signed_volume(back, back.solid(s).outer) == brep.signed_volume(m, m.solid(s).outer)
    # the text: standard JSON, versioned, read again into the same text
    text = brep.write_brep_text(m)
    doc = json.loads(text)
    assert doc["format"] == "gbs-brep" and doc["version"] == 1 and doc["vertices"][int(dead)] is None
    assert brep.write_brep_text(brep.read_brep_text(text)) == text
    assert brep.equal(brep.read_brep_text(brep.write_brep_text(m, pretty=True)), m)
    # pickled exactly, through the same text
    assert brep.equal(pickle.loads(pickle.dumps(m)), m)
    assert brep.write_brep_text(copy.deepcopy(m)) == text
    # compacted: the dead vertex gone, the remap of compact()
    ctext, remap = brep.write_brep_compact_text(m)
    compacted = copy.deepcopy(m)
    compacted.compact()
    assert brep.equal(brep.read_brep_text(ctext), compacted)
    assert not remap.map(dead).valid() and remap.map(s) == s
    # a difference, described
    other = copy.deepcopy(m)
    other.set_name(s, "other")
    assert brep.first_difference(m, other) == "solid 0: names differ"


def test_read_errors(tmp_path):
    m = brep.Model()
    box(m)
    text = brep.write_brep_text(m)
    with pytest.raises(brep.BRepError) as e:
        brep.read_brep_text(text[:100])
    assert e.value.code == brep.BuildErrc.invalid_file
    doc = json.loads(text)
    doc["version"] = 2
    with pytest.raises(brep.BRepError) as e:
        brep.read_brep_text(json.dumps(doc))
    assert e.value.code == brep.BuildErrc.unsupported_version and "/version: version 2 of the format" in str(e.value)
    doc["version"] = 1
    doc["edges"][0]["v"][0] = 10_000
    with pytest.raises(brep.BRepError) as e:
        brep.read_brep_text(json.dumps(doc))
    assert e.value.code == brep.BuildErrc.invalid_file and ": /edges/0/v/0: " in str(e.value)
    with pytest.raises(brep.BRepError) as e:
        brep.read_brep(tmp_path / "missing.brep")
    assert e.value.code == brep.BuildErrc.invalid_file


def test_write_errors():
    # an old Circle2d as a pcurve: its constructor normalizes, it cannot be read back exactly
    m = brep.Model()
    box(m)
    wid = m.face(brep.FaceId(0)).wires[0]
    w = m.wire(wid)
    coedges = list(w.coedges)
    coedges[0].pcurve = gbs.Circle2d(1.0, [0., 0.])
    w.coedges = coedges
    m.set_wire(wid, w)
    with pytest.raises(brep.BRepError) as e:
        brep.write_brep_text(m)
    assert e.value.code == brep.BuildErrc.unsupported_entity and e.value.shapes == (wid,)
    assert "co-edge 0" in str(e.value)


def test_old_file_plane_box_grown():
    # a file written before the box of a plane followed its face (issue #260): the planes of the
    # bottom and top of a slab 2 x 1 x 1 with the box [0, 1]^2. Read back, their box is grown as
    # make_face grows it, and a post through the part of the slab beyond the old box is cut out
    # (the cut ignored it before: volume 2, check ok)
    import math
    m = brep.Model()
    pts = [[0., 0., 0.], [2., 0., 0.], [2., 1., 0.], [0., 1., 0.]]
    edges = [brep.make_edge(m, pts[i], pts[(i + 1) % 4]) for i in range(4)]
    base = brep.make_face(m, gbs.Plane([[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]], [0., 1., 0., 1.]), brep.make_wire(m, edges))
    brep.make_prism(m, base, [0., 0., 1.])
    doc = json.loads(brep.write_brep_text(m))
    old = 0
    for g in doc["geometry"]:
        if g["type"] == "plane" and abs(abs(g["frame"][3][2]) - 1.) < 1e-12:
            g["box"] = [0., 1., 0., 1.]
            old += 1
    assert old >= 2
    back = brep.read_brep_text(json.dumps(doc))
    slab = back.ids(brep.ShapeType.Solid)[0]
    assert brep.check(back, slab).ok()
    frame = [[1.5, 0.5, -0.5], [0., 0., 1.], [1., 0., 0.]]
    circle = gbs.EllipseCurve(0.2, 0.2, frame, 0., 2. * math.pi)
    v = brep.make_vertex(back, list(circle.value(0.)))
    disk = brep.make_face(back, gbs.Plane(frame, [-1., 1., -1., 1.]),
                          brep.make_wire(back, [brep.make_edge(back, circle, 0., 2. * math.pi, v, v)]))
    post = brep.explore_solids(back, brep.make_prism(back, disk, [0., 0., 2.]).shape)[0]
    r = brep.cut(back, slab, post)
    assert brep.check(back, r.shape).ok()
    assert brep.signed_volume(back, back.solid(r.solids[0]).outer, 256) == pytest.approx(2. - 0.04 * math.pi, abs=1e-6)
