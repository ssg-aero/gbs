"""Getting started with the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/01_getting_started.md`.

    python getting_started.py            # runs the examples and checks their results
    python getting_started.py --render   # also renders the figures of the chapter

A plate is built from a rectangle extruded along z, a hole is cut through it with a cylinder, its
four vertical edges are filleted; the part is checked, measured, meshed, written to STEP and STL,
and the STEP file is read back.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import tempfile

import pygbs.gbs as gbs

brep = gbs.brep


def plate(m, length, width, thickness):
    """The plate [0, length] x [0, width] x [0, thickness]: a rectangle
    of the plane z = 0, extruded along z."""
    corners = [[0.0, 0.0, 0.0], [length, 0.0, 0.0],
               [length, width, 0.0], [0.0, width, 0.0]]
    vertices = [brep.make_vertex(m, p) for p in corners]
    edges = [brep.make_edge(m, vertices[i], vertices[(i + 1) % 4])
             for i in range(4)]
    wire = brep.make_wire(m, edges)
    # the plane z = 0: its frame [origin, normal, x direction], then
    # the bounds of its parameters (u, v)
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-1.0, length + 1.0, -1.0, width + 1.0])
    face = brep.make_face(m, plane, wire)
    # a face extruded: a solid
    sweep = brep.make_prism(m, face, [0.0, 0.0, thickness])
    return brep.explore_solids(m, sweep.shape)[0]


def cylinder(m, base, radius, height):
    """The cylinder of axis z standing on the point `base`: a disk
    extruded along z."""
    frame = [list(base), [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    # a closed edge: it starts and ends at the vertex v
    v = brep.make_vertex(m, list(circle.value(0.0)))
    edge = brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)
    r = 2.0 * radius
    disk = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]),
                          brep.make_wire(m, [edge]))
    sweep = brep.make_prism(m, disk, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def corner_edges(m, solid, length, width):
    """The vertical edges of `solid` at the corners of the rectangle
    [0, length] x [0, width]."""
    corners = {(0.0, 0.0), (length, 0.0), (length, width), (0.0, width)}
    found = []
    for e in brep.explore_edges(m, solid):
        edge = m.edge(e)
        a, b = m.vertex(edge.v1).pnt, m.vertex(edge.v2).pnt
        if (a[0], a[1]) == (b[0], b[1]) and (a[0], a[1]) in corners:
            found.append(e)
    return found


LENGTH, WIDTH, THICKNESS = 4.0, 3.0, 0.5
HOLE_RADIUS, FILLET_RADIUS = 0.6, 0.4


def tutorial(out: pathlib.Path):
    """The steps of the chapter, in order; returns what the figures and the
    checks need."""
    # [model]
    m = brep.Model()
    p = plate(m, LENGTH, WIDTH, THICKNESS)
    print(brep.check(m, p).ok())                    # True: a valid solid
    print(brep.signed_volume(m, m.solid(p).outer))  # 6.0
    # [/model]

    # [cut]
    # the tool is longer than the plate is thick
    tool = cylinder(m, [2.0, 1.5, -0.5], HOLE_RADIUS, 1.5)
    result = brep.cut(m, p, tool)        # p minus tool; p and tool are kept
    drilled = result.solids[0]
    print(len(result.solids))                        # 1
    print(len(brep.explore_faces(m, drilled)))       # 7
    # [/cut]

    # [fillet]
    edges = corner_edges(m, drilled, LENGTH, WIDTH)
    part = brep.fillet(m, drilled, edges, FILLET_RADIUS)   # a new solid
    report = brep.check(m, part)
    print(report.ok(), len(brep.explore_faces(m, part)))   # True 11
    volume = brep.signed_volume(m, m.solid(part).outer, 128)
    print(volume)                                          # 5.36584...
    # [/fillet]

    # [error]
    try:
        brep.fillet(m, drilled, edges, 1.6)
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration
    # [/error]

    # [mesh]
    mesh = brep.mesh(m, part, brep.MeshOptions(deflection=0.005))
    print(len(mesh.triangles), mesh.open_sides())   # about 520, 0
    print(mesh.volume())                            # 5.36605...
    # [/mesh]

    # [export]
    step_path = out / "plate.stp"
    written = brep.write_step(m, part, str(step_path))   # AP214
    print(written.solids, written.faces)                 # 1 11
    brep.write_stl(mesh, str(out / "plate.stl"))         # binary STL
    # [/export]

    # [read]
    other = brep.Model()
    root, read = brep.read_step(other, str(step_path))
    print(read.solids, read.faces, read.check.ok())      # 1 11 True
    copy = brep.explore_solids(other, root)[0]
    print(brep.signed_volume(other, other.solid(copy).outer, 128))
    # [/read]

    return dict(m=m, plate=p, tool=tool, drilled=drilled, edges=edges, part=part, report=report, volume=volume, mesh=mesh,
                written=written, read=read, other=other, copy=copy)


def verify():
    """Runs the chapter and checks every result it states."""
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        r = tutorial(pathlib.Path(tmp))
        m = r["m"]
        assert brep.check(m, r["plate"]).ok()
        assert math.isclose(brep.signed_volume(m, m.solid(r["plate"]).outer), LENGTH * WIDTH * THICKNESS, rel_tol=1e-9)
        assert len(brep.explore_faces(m, r["drilled"])) == 7
        assert len(r["edges"]) == 4
        assert r["report"].ok()
        assert len(brep.explore_faces(m, r["part"])) == 11
        # a radius above half the width of the plate is refused, the model left as it was
        T = brep.ShapeType
        for radius, refused in ((1.49, False), (1.51, True)):
            counts = [m.count(t) for t in (T.Vertex, T.Edge, T.Face, T.Shell, T.Solid)]
            try:
                brep.fillet(m, r["drilled"], r["edges"], radius)
                assert not refused
            except brep.BRepError as error:
                assert refused and error.code == brep.BuildErrc.non_generic_configuration
                assert [m.count(t) for t in (T.Vertex, T.Edge, T.Face, T.Shell, T.Solid)] == counts
        brep.fillet(m, r["drilled"], r["edges"][:1], 1.6)  # one corner alone: nothing overlaps
        exact = (LENGTH * WIDTH - math.pi * HOLE_RADIUS**2 - 4 * (1 - math.pi / 4) * FILLET_RADIUS**2) * THICKNESS
        assert math.isclose(r["volume"], exact, rel_tol=1e-8)
        assert r["mesh"].open_sides() == 0 and r["mesh"].folded == []
        assert math.isclose(r["mesh"].volume(), exact, rel_tol=1e-4)
        assert r["written"].solids == 1 and r["written"].faces == 11
        assert r["read"].check.ok() and r["read"].solids == 1 and r["read"].faces == 11
        other = r["other"]
        assert math.isclose(brep.signed_volume(other, other.solid(r["copy"]).outer, 128), exact, rel_tol=1e-8)
        assert (pathlib.Path(tmp) / "plate.stl").stat().st_size > 0


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    with tempfile.TemporaryDirectory() as tmp:
        r = tutorial(pathlib.Path(tmp))
    m = r["m"]

    p = rd.plotter()
    rd.add_shape(p, m, r["plate"])
    rd.frame(p)
    rd.save(p, out / "gs_plate.png")

    p = rd.plotter()
    rd.add_shape(p, m, r["plate"], opacity=0.35, color="#4e79a7")
    rd.add_shape(p, m, r["tool"], opacity=0.8, color="#f28e2b")
    rd.frame(p)
    rd.save(p, out / "gs_tool.png")

    p = rd.plotter()
    rd.add_shape(p, m, r["drilled"])
    for e in r["edges"]:  # the edges to fillet, in red
        p.add_mesh(rd.edge_lines(m, e), color="#d62728", line_width=5)
    rd.frame(p)
    rd.save(p, out / "gs_drilled.png")

    p = rd.plotter()
    rd.add_shape(p, m, r["part"])
    rd.frame(p)
    rd.save(p, out / "gs_part.png")

    p = rd.plotter()
    rd.add_mesh_triangles(p, m, r["part"], brep.MeshOptions(deflection=0.005))
    rd.frame(p)
    rd.save(p, out / "gs_mesh.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
