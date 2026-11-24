"""Exploring shapes with the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/03_exploring.md`.

    python exploring.py            # runs the examples and checks their results
    python exploring.py --render   # also renders the figures of the chapter

An assembly is read from a STEP file of the tests, its entities are listed by type, walked up
from an edge to its faces, named and placed; an open shell is queried; boxes, volumes, areas in
(u, v) and the closure of surfaces are measured; a plate in inches keeps its unit.
"""
from __future__ import annotations

import argparse
import math
import pathlib
from collections import Counter

import pygbs.gbs as gbs

from building import cube_faces

brep = gbs.brep
# the STEP files of the tests
STEP = pathlib.Path(__file__).resolve().parents[4] / "tests" / "in" / "step"


def surface_kinds(m, shape):
    """The number of faces of `shape` on each kind of surface."""
    return Counter(type(m.face(f).surface).__name__
                   for f in brep.explore_faces(m, shape))


def assembly():
    # [read]
    m = brep.Model()
    root, report = brep.read_step(m, str(STEP / "assembly.stp"))
    print(brep.shape_type(root), m.name(root))   # ShapeType.Compound ASM
    print(report.solids, report.faces, report.check.ok())   # 3 15 True
    # [/read]

    # [explore]
    for explore in (brep.explore_compounds, brep.explore_solids,
                    brep.explore_shells, brep.explore_faces,
                    brep.explore_wires, brep.explore_edges,
                    brep.explore_vertices):
        print(explore.__name__, len(explore(m, root)))
    # explore_compounds 2
    # explore_solids 3
    # explore_shells 3
    # explore_faces 15
    # explore_wires 15
    # explore_edges 27
    # explore_vertices 18
    # [/explore]

    # [kinds]
    print(surface_kinds(m, root))
    # Counter({'Plane': 14, 'CylindricalSurface': 1})
    # [/kinds]

    # [names]
    for s in brep.explore_solids(m, root):
        place = brep.instance(m, s)
        print(m.name(s), m.external_id(s), place.part, place.place.t)
    # BOX 159 1 [10.0, 0.0, 0.0]
    # BOX 159 1 [0.0, 20.0, 0.0]
    # CYL 228 2 [5.0, 5.0, 10.0]
    # [/names]

    # [index]
    box = brep.explore_solids(m, root)[0]
    index = brep.TopologyIndex(m, box)
    edge = brep.explore_edges(m, box)[0]
    print(index.faces_of(edge))          # the two faces along the edge
    corner = brep.explore_vertices(m, box)[0]
    print(len(index.edges_of(corner)))   # 3
    wire, i = index.coedges_of(edge)[0]  # a wire, the index of the co-edge
    face = index.face_of(wire)
    print(index.shells_of(face) == [m.solid(box).outer])   # True
    # [/index]

    # [box]
    cyl = brep.explore_solids(m, root)[2]
    print(brep.bounding_box(m, cyl))            # 10 samples per edge
    # ([4.0603..., 4.0151..., 9.99999...], [6.00000..., 5.9848..., 15.00000...])
    print(brep.bounding_box(m, cyl, n_samples=100)[0])
    # [4.0005..., 4.0001..., 9.99999...]
    # [/box]

    # [volume]
    shell = m.solid(cyl).outer
    print(brep.signed_volume(m, shell))          # 15.70796236...
    print(brep.signed_volume(m, shell) / (5 * math.pi) - 1)   # -5.7e-08
    # [/volume]

    # [closure]
    lateral = [f for f in brep.explore_faces(m, cyl)
               if type(m.face(f).surface).__name__ == "CylindricalSurface"][0]
    closure = brep.surface_closure(m.face(lateral).surface, 1e-6)
    print(closure.closed_u, closure.closed_v)    # True False
    sphere = brep.surface_closure(gbs.SphericalSurface(1.0), 1e-6)
    print(sphere.closed_u, sphere.degenerate_v1, sphere.degenerate_v2)
    # True True True
    # [/closure]
    return dict(m=m, root=root, report=report, box=box, index=index, edge=edge, corner=corner, wire=wire, i=i,
                face=face, cyl=cyl, shell=shell, lateral=lateral, closure=closure, sphere=sphere)


def open_shell():
    # [open]
    m = brep.Model()
    faces = cube_faces(m, [0.0, 0.0, 0.0], 1.0)[:5]     # no lid
    shell = brep.sew(m, faces).shells[0]
    print(brep.is_closed(m, shell))       # False
    print(brep.is_manifold(m, shell), brep.is_orientable(m, shell))
    # True True
    free = brep.free_edges(m, shell)
    print(len(free))                      # 4: the rim of the box
    # [/open]

    # [wires]
    rim = brep.make_wire(m, free)
    print(brep.is_closed(m, rim), brep.is_chained(m, rim))   # True True
    a = brep.make_edge(m, [0.0, 0.0, 2.0], [1.0, 0.0, 2.0])
    b = brep.make_edge(m, [1.0, 0.0, 2.0], [1.0, 1.0, 2.0])
    chain = brep.make_wire(m, [a, b])
    print(brep.is_closed(m, chain), brep.is_chained(m, chain))  # False True
    # [/wires]

    # [orientable]
    turned = m.shell(shell)              # a copy of the shell
    uses = list(turned.faces)            # its face uses, as a list
    uses[0] = brep.FaceUse(uses[0].face, brep.reverse(uses[0].orient))
    turned.faces = uses
    m.set_shell(shell, turned)           # written back
    print(brep.is_orientable(m, shell))   # False: one face turned
    # [/orientable]
    return dict(m=m, faces=faces, shell=shell, free=free, rim=rim, chain=chain)


def plate_in_inches():
    # [units]
    m = brep.Model()
    root, report = brep.read_step(m, str(STEP / "plate_inch.stp"),
                                  target_unit_mm=25.4)
    print(m.unit_scale, report.length_unit)   # 25.4 INCH
    print(brep.bounding_box(m, root)[1])      # [4.000001, 2.000001, ...]
    face = brep.explore_faces(m, root)[0]
    outer, hole = m.face(face).wires
    print(brep.uv_signed_area(m, outer))      # 8.0 (to the rounding)
    print(brep.uv_signed_area(m, hole))       # -0.7626...
    print(brep.uv_signed_area(m, hole, 1024))  # -0.78539...: pi 0.5^2
    # [/units]

    # [mm]
    other = brep.Model()
    plate, _ = brep.read_step(other, str(STEP / "plate_inch.stp"))
    print(other.unit_scale, brep.bounding_box(other, plate)[1][0])
    # 1.0 101.60000254: the lengths converted to millimetres
    # [/mm]
    return dict(m=m, root=root, report=report, face=face, outer=outer, hole=hole, other=other, plate=plate)


def verify():
    """Runs the chapter and checks every result it states."""
    T = brep.ShapeType
    r = assembly()
    m, root = r["m"], r["root"]
    assert brep.shape_type(root) == T.Compound and m.name(root) == "ASM"
    assert r["report"].solids == 3 and r["report"].faces == 15 and r["report"].check.ok()
    counts = [len(f(m, root)) for f in (brep.explore_compounds, brep.explore_solids, brep.explore_shells,
                                        brep.explore_faces, brep.explore_wires, brep.explore_edges,
                                        brep.explore_vertices)]
    assert counts == [2, 3, 3, 15, 15, 27, 18], counts
    # the shape explored is listed when it is of the type; no duplicates; nothing above it
    assert brep.explore_compounds(m, root)[0] == root
    assert len(set(brep.explore_edges(m, root))) == 27
    assert brep.explore_solids(m, r["box"]) == [r["box"]] and brep.explore_compounds(m, r["box"]) == []
    assert surface_kinds(m, root) == Counter({"Plane": 14, "CylindricalSurface": 1})
    # names, STEP ids and instances
    solids = brep.explore_solids(m, root)
    names = [(m.name(s), m.external_id(s), brep.instance(m, s).part, brep.instance(m, s).place.t) for s in solids]
    assert names == [("BOX", 159, 1, [10.0, 0.0, 0.0]), ("BOX", 159, 1, [0.0, 20.0, 0.0]),
                     ("CYL", 228, 2, [5.0, 5.0, 10.0])], names
    turned = brep.instance(m, solids[1]).place
    assert turned.r == [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
    assert brep.instance(m, root).place.is_identity()
    assert brep.instance(m, m.ids(T.Face)[0]) is None
    some_edge = brep.explore_edges(m, root)[0]
    assert m.name(some_edge) == "" and isinstance(m.external_id(some_edge), int)  # its EDGE_CURVE
    built = brep.make_vertex(m, [0.0, 0.0, 0.0])
    assert m.name(built) == "" and m.external_id(built) is None
    try:
        m.edge(brep.EdgeId(10_000))
        raise AssertionError("a dead id raises")
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_id
    # adjacency
    index = r["index"]
    assert len(index.faces_of(r["edge"])) == 2 and len(index.edges_of(r["corner"])) == 3
    for e in brep.explore_edges(m, r["box"]):
        assert len(index.faces_of(e)) == 2 and len(index.coedges_of(e)) == 2
    assert m.wire(r["wire"]).coedges[r["i"]].edge == r["edge"]
    assert r["face"] in index.faces_of(r["edge"])
    assert index.shells_of(r["face"]) == [m.solid(r["box"]).outer]
    # sampled box of the cylinder (radius 1 at (5, 5), from z = 10 to 15)
    lo, hi = brep.bounding_box(m, r["cyl"])
    assert 4.06 < lo[0] < 4.061 and 4.015 < lo[1] < 4.016 and abs(lo[2] - 10.0) < 1e-5
    lo100 = brep.bounding_box(m, r["cyl"], n_samples=100)[0]
    assert 4.0005 < lo100[0] < 4.0006
    lo_box, hi_box = brep.bounding_box(m, r["box"])  # a box: its edges are straight, the box is exact to tol
    assert max(abs(a - b) for a, b in zip(lo_box + hi_box, [10.0, 0.0, 0.0, 12.0, 3.0, 4.0])) <= 1.1e-6
    # volumes
    v = brep.signed_volume(m, r["shell"])
    assert -5.8e-8 < v / (5 * math.pi) - 1 < -5.6e-8, v / (5 * math.pi) - 1
    for n in (128, 256):  # a finer integration does not change it: the pcurves bound it
        assert abs(brep.signed_volume(m, r["shell"], n) / (5 * math.pi) - 1 + 5.73e-8) < 1e-10
    assert math.isclose(brep.signed_volume(m, m.solid(r["box"]).outer), 24.0, rel_tol=1e-12)
    # the circles of the cylinder of the file: projected pcurves, edge tolerance 2.6e-6
    assert max(m.edge(e).tol for e in brep.explore_edges(m, r["cyl"])) > 2.6e-6
    c, s = r["closure"], r["sphere"]
    assert c.closed_u and not c.closed_v and not (c.degenerate_u1 or c.degenerate_u2 or c.degenerate_v1 or c.degenerate_v2)
    assert s.closed_u and not s.closed_v and s.degenerate_v1 and s.degenerate_v2

    r = open_shell()
    m, shell = r["m"], r["shell"]
    assert len(r["free"]) == 4
    for e in r["free"]:
        a, b = m.vertex(m.edge(e).v1).pnt, m.vertex(m.edge(e).v2).pnt
        assert a[2] == 1.0 and b[2] == 1.0  # the rim at z = 1
    assert not brep.is_closed(m, shell) and brep.is_manifold(m, shell)
    assert not brep.is_orientable(m, shell)  # after the turn
    assert brep.is_closed(m, r["rim"]) and brep.is_chained(m, r["rim"])
    assert not brep.is_closed(m, r["chain"]) and brep.is_chained(m, r["chain"])
    # sewn again, the faces are oriented consistently
    again = brep.sew(m, r["faces"])
    assert again.orientable and brep.is_orientable(m, again.shells[0])
    # check sees the same: a face turned
    assert brep.check(m, shell).count(brep.Issue.shell_not_orientable) > 0

    r = plate_in_inches()
    m = r["m"]
    assert m.unit_scale == 25.4 and r["report"].length_unit == "INCH"
    hi = brep.bounding_box(m, r["root"])[1]
    assert abs(hi[0] - 4.0) < 1.1e-6 and abs(hi[1] - 2.0) < 1.1e-6
    assert abs(brep.uv_signed_area(m, r["outer"]) - 8.0) < 1e-12
    area = brep.uv_signed_area(m, r["hole"])
    assert -0.763 < area < -0.762
    assert abs(brep.uv_signed_area(m, r["hole"], 1024) + math.pi * 0.25) < 1e-5
    assert (math.pi * 0.25 + area) / (math.pi * 0.25) > 0.02  # 3 % under with 16 points
    other = r["other"]
    assert other.unit_scale == 1.0
    assert abs(brep.bounding_box(other, r["plate"])[1][0] - 101.6) < 1e-5
    # a model of another unit refuses the file read in a different one
    try:
        brep.read_step(other, str(STEP / "plate_inch.stp"), target_unit_mm=25.4)
        raise AssertionError("a different unit is refused")
    except brep.BRepError as error:
        # invalid_file in this version, invalid_options once fixed
        assert error.code in (brep.BuildErrc.invalid_file, brep.BuildErrc.invalid_options)
    try:
        m.unit_scale = 0.0
        raise AssertionError("a unit of 0 is refused")
    except brep.BRepError:
        pass


# ---------------------------------------------------------------------------- figures
KIND_COLORS = {"Plane": ("#4e79a7", "blue"), "BSSurface3d": ("#59a14f", "green"),
               "ToroidalSurface": ("#e15759", "red"), "CylindricalSurface": ("#f28e2b", "orange")}


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES

    # an open shell, its free edges in red
    m = brep.Model()
    shell = brep.sew(m, cube_faces(m, [0.0, 0.0, 0.0], 1.0)[:5]).shells[0]
    p = rd.plotter()
    colors = ["#4e79a7", "#59a14f", "#76b7b2", "#edc948", "#b07aa1"]  # (no red: the red is for the free edges)
    for f, color in zip(brep.explore_faces(m, shell), colors):
        rd.add_shape(p, m, f, color=color)
    for e in brep.free_edges(m, shell):
        p.add_mesh(rd.edge_lines(m, e), color="#d62728", line_width=10, render_lines_as_tubes=True)
    p.view_vector((1.0, -0.8, 1.1))
    p.reset_camera()
    p.camera.zoom(0.95)
    rd.save(p, out / "ex_free_edges.png")

    # faces colored by the kind of their surface: two solids written by OpenCascade
    p = pv.Plotter(off_screen=True, window_size=rd.SIZE, shape=(1, 2), border=False)
    p.set_background("white")
    for k, name in enumerate(("occt_loft.stp", "occt_partial_torus.stp")):
        p.subplot(0, k)
        mk = brep.Model()
        root, _ = brep.read_step(mk, str(STEP / name))
        for f in brep.explore_faces(mk, root):
            rd.add_shape(p, mk, f, color=KIND_COLORS[type(mk.face(f).surface).__name__][0])
        kinds = surface_kinds(mk, root)
        legend = "\n".join(f"{KIND_COLORS[kind][1]}: {kind} ({n})" for kind, n in sorted(kinds.items()))
        p.add_text(f"{name}\n{legend}", font_size=11, color="black")
        p.view_vector((1.0, 1.0, 0.8) if k == 0 else (-0.2, -1.0, 0.9))
        p.reset_camera()
        p.camera.zoom(1.0)
    rd.save(p, out / "ex_surface_kinds.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
