"""Python bindings of stage 3 of the BREP kernel (gbs.brep): triangle meshes, STL and OBJ."""
import math
import os
import pathlib
import subprocess
import sys

import numpy as np
import pytest

import pygbs.gbs as gbs

brep = gbs.brep
STEP_DIR = os.path.join(os.path.dirname(__file__), "..", "..", "tests", "in", "step")


def read(m, name):
    root, report = brep.read_step(m, os.path.join(STEP_DIR, name))
    assert report.check.ok()
    return root


def test_mesh_of_a_cylinder():
    # the cylinder R 5 h 10: a closed mesh facing outwards, within the deflection
    m = brep.Model()
    root = read(m, "cylinder.stp")
    mesh = brep.mesh(m, root, brep.MeshOptions(deflection=1e-2))
    v, t = mesh.vertices, mesh.triangles
    assert v.shape[1] == 3 and t.shape[1] == 3
    assert t.dtype == np.uint32 and t.max() < len(v)
    assert mesh.uv.shape == (3 * len(t), 2)
    assert mesh.normals.shape == (3 * len(t), 3)
    assert np.allclose(np.linalg.norm(mesh.normals, axis=1), 1.0)
    assert mesh.open_sides() == 0
    assert mesh.incomplete == []
    assert mesh.folded == []
    assert sum(f.count for f in mesh.faces) == len(t)
    exact = math.pi * 25.0 * 10.0
    assert mesh.volume() == pytest.approx(exact, abs=mesh.area() * 1e-2)
    assert mesh.volume() < exact  # (inscribed)
    # the volume again from the arrays
    a, b, c = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    assert np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0 == pytest.approx(mesh.volume())


def test_options_and_errors():
    o = brep.MeshOptions()
    assert o.deflection == 0.0 and o.angle == 0.5 and o.max_edge == 0.0 and o.max_points == 200000
    assert o.min_angle == pytest.approx(math.radians(20.0))
    m = brep.Model()
    root = read(m, "box.stp")
    mesh = brep.mesh(m, root, brep.MeshOptions(max_edge=0.5))
    assert len(mesh.triangles) > 12
    sides = mesh.vertices[mesh.triangles[:, [1, 2, 0]]] - mesh.vertices[mesh.triangles]
    assert np.linalg.norm(sides, axis=2).max() <= 0.5 + 1e-12
    with pytest.raises(brep.BRepError):
        brep.write_stl(mesh, os.path.join("no_such_directory", "x.stl"))
    # the limit of points: the face reported (on the sphere: the fan of the cone from its apex to
    # its base circle is exact, its face needs no inner point and is complete with its boundary)
    root = read(m, "sphere.stp")
    assert len(brep.mesh(m, root, brep.MeshOptions(deflection=1e-4, max_points=300)).incomplete) > 0
    root = read(m, "cone.stp")
    assert brep.mesh(m, root, brep.MeshOptions(deflection=1e-4, max_points=100)).incomplete == []


def test_stl_and_obj(tmp_path):
    m = brep.Model()
    root = read(m, "sphere.stp")
    mesh = brep.mesh(m, root)
    n = len(mesh.triangles)
    stl = tmp_path / "sphere.stl"
    brep.write_stl(mesh, str(stl))
    assert stl.stat().st_size == 84 + 50 * n
    data = np.frombuffer(stl.read_bytes()[84:], dtype=np.dtype([("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")]))
    assert np.allclose(data["p"][:, 0], mesh.vertices[mesh.triangles[:, 0]], atol=1e-5)
    ascii_stl = tmp_path / "sphere_ascii.stl"
    brep.write_stl(mesh, str(ascii_stl), binary=False)
    assert ascii_stl.read_text().count("facet normal") == n
    obj = tmp_path / "sphere.obj"
    brep.write_obj(mesh, str(obj))
    lines = obj.read_text().splitlines()
    assert sum(l.startswith("v ") for l in lines) == len(mesh.vertices)
    assert sum(l.startswith("f ") for l in lines) == n


def test_vtk_and_pyvista():
    m = brep.Model()
    mesh = brep.mesh(m, read(m, "sphere.stp"), brep.MeshOptions(deflection=1e-2))
    actor = gbs.make_actor(mesh)
    poly = actor.GetMapper().GetInput()
    assert poly.GetNumberOfCells() == len(mesh.triangles)
    assert poly.GetNumberOfPoints() == 3 * len(mesh.triangles)
    pytest.importorskip("pyvista")
    from pygbs.vistaplot import mesh_to_polydata

    poly = mesh_to_polydata(mesh)
    assert poly.n_cells == len(mesh.triangles)
    assert poly.volume == pytest.approx(mesh.volume(), rel=1e-9)
    # the normals of the surfaces, as the active normals: as a plain array, VTK would not shade
    # with them, and each triangle would be drawn flat (no two share a point)
    assert poly.point_data.active_normals_name == "Normals"
    assert np.allclose(poly.point_data.active_normals, mesh.normals)


def test_options_out_of_range():
    # a negative deflection was taken as the default one; an angle of 0 raised ValueError
    m = brep.Model()
    root = read(m, "box.stp")
    with pytest.raises(brep.BRepError) as err:
        brep.mesh(m, root, brep.MeshOptions(deflection=-1.))
    assert err.value.code == brep.BuildErrc.invalid_tolerance
    with pytest.raises(brep.BRepError) as err:
        brep.mesh(m, root, brep.MeshOptions(angle=0.))
    assert err.value.code == brep.BuildErrc.invalid_options


def test_paths(tmp_path):
    m = brep.Model()
    mesh = brep.mesh(m, read(m, "box.stp"))
    brep.write_stl(mesh, tmp_path / "box.stl")
    brep.write_obj(mesh, tmp_path / "box.obj")
    assert (tmp_path / "box.stl").stat().st_size == 84 + 50 * len(mesh.triangles)
    assert (tmp_path / "box.obj").exists()


def test_vtk_actor_without_vtk_imported():
    # make_actor returned None when no VTK module had been imported yet (a fresh interpreter)
    code = (
        "import os, pygbs.gbs as gbs\n"
        "m = gbs.brep.Model()\n"
        f"root, _ = gbs.brep.read_step(m, {os.path.join(STEP_DIR, 'box.stp')!r})\n"
        "actor = gbs.make_actor(gbs.brep.mesh(m, root), [1., 0., 0.])\n"
        "print(actor.GetMapper().GetInput().GetNumberOfCells())\n"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                         env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path)))
    assert out.returncode == 0, out.stderr
    assert int(out.stdout.split()[-1]) == 12


def test_polygon_mesh_obj(tmp_path):
    # a cube of quadrangles, an edge as a line, a corner as a point: written and read back exactly
    v = [[i & 1, (i >> 1) & 1, (i >> 2) & 1] for i in range(8)]
    faces = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]
    mesh = brep.PolygonMesh(np.array(v, dtype=float) / 3.0, faces, lines=[[0, 1]], points=[7])
    path = tmp_path / "cube.obj"
    brep.write_obj(mesh, path, comment="a cube")
    back, skipped = brep.read_obj(path)
    assert back == mesh and skipped == []
    assert back.vertices.shape == (8, 3) and back.faces[0] == [0, 2, 3, 1] and back.lines == [[0, 1]] and back.points == [7]
    text = brep.write_obj_text(mesh)
    assert text.startswith("v ") and brep.read_obj_text(text)[0] == mesh
    # what a modeller adds is skipped and counted; a fault names its line
    _, skipped = brep.read_obj_text("o Part\nvn 0 0 1\nv 0 0 0\nv 1 0 0\nv 0 1 0\nf 1//1 2//1 3//1\n")
    assert skipped == [("o", 1), ("vn", 1)]
    with pytest.raises(ValueError, match="line 2: a face needs 3 vertices or more"):
        brep.read_obj_text("v 0 0 0\nf 1 1\n")
    with pytest.raises(brep.ObjError) as fault:
        brep.read_obj_text("v 0 0 0\nv 1 0 0\n\nf 1 2 x\n")
    assert fault.value.line == 4 and fault.value.reason == 'malformed vertex reference "x"'
    # the attributes are copies: a whole new value changes the mesh, an element of a copy does not
    m = brep.PolygonMesh(mesh.vertices, mesh.faces)
    m.faces.append([0, 1, 2])
    assert len(m.faces) == 6
    m.faces = m.faces + [[0, 1, 2]]
    m.points = [3]
    assert len(m.faces) == 7 and m.points == [3]
    with pytest.raises(ValueError):
        brep.write_obj(brep.PolygonMesh(v, [[0, 9, 1]]), tmp_path / "bad.obj")
    with pytest.raises(OSError):
        brep.read_obj(tmp_path / "none.obj")
    with pytest.raises(OSError):
        brep.write_obj(mesh, tmp_path / "no_such_directory" / "x.obj")


def test_default_deflection_on_the_exact_box():
    # the sphere of radius 3: the default deflection 1e-3 of the diagonal of [-3, 3]^3, not of the
    # sampled box (2.5 % smaller)
    m = brep.Model()
    root = read(m, "sphere.stp")
    lo, hi = brep.exact_bounding_box(m, root)
    assert lo == pytest.approx([-3.0] * 3, abs=1e-9) and hi == pytest.approx([3.0] * 3, abs=1e-9)


def test_stl_zones(tmp_path):
    # a cylinder, its ends named, its side not: written in zones, read back closed, the zones
    # meeting node to node
    m = brep.Model()
    root = read(m, "cylinder.stp")
    mesh = brep.mesh(m, root, brep.MeshOptions(deflection=1e-2))
    m.set_name(mesh.faces[0].face, "inlet")
    m.set_name(mesh.faces[1].face, "outlet")
    zoned = brep.stl_zones(m, mesh, default="wall")
    assert [z.name for z in zoned.zones] == ["inlet", "outlet", "wall"]
    assert sum(z.count for z in zoned.zones) == len(mesh.triangles)
    path = tmp_path / "duct.stl"
    assert brep.write_stl(zoned.mesh, path, zones=zoned.zones, binary=False) == (0, 0)
    back = brep.read_stl(path)
    assert [z.name for z in back.zones] == ["inlet", "outlet", "wall"]
    assert [tuple(z) for z in back.zones] == [tuple(z) for z in zoned.zones]
    assert back.report.open_sides == 0
    assert back.report.degenerate == 0
    assert back.report.non_manifold == 0
    assert len(back.report.borders) == 2
    assert len(back.mesh.vertices) == len(mesh.vertices)  # the nodes of the edges shared, not doubled
    # binary, the zones in the attributes
    data = brep.write_stl_bytes(zoned.mesh, zoned.zones, attribute_zones=True)
    assert len(data) == 84 + 50 * len(mesh.triangles)
    back = brep.read_stl_bytes(data, attribute_zones=True)
    assert [z.name for z in back.zones] == ["zone0", "zone1", "zone2"]
    assert back.report.binary and back.report.open_sides == 0
    assert brep.read_stl_bytes(data).report.attributes == zoned.zones[1].count + zoned.zones[2].count
    # zones as tuples, a polygon mesh of its own
    tet = brep.PolygonMesh([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]])
    text = brep.write_stl_bytes(tet, [("bottom", 0, 1), ("rest", 1, 3)], binary=False)
    assert brep.read_stl_bytes(text).zones == [brep.StlZone("bottom", 0, 1), brep.StlZone("rest", 1, 3)]


def test_stl_faults(tmp_path):
    with pytest.raises(brep.StlError) as err:
        brep.read_stl_bytes(b"solid x\nfoo\n")
    assert err.value.line == 2 and isinstance(err.value, ValueError)
    assert "facet" in err.value.reason
    with pytest.raises(OSError):
        brep.read_stl(tmp_path / "none.stl")
    quad = brep.PolygonMesh([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], [[0, 1, 2, 3]])
    with pytest.raises(ValueError):
        brep.write_stl(quad, tmp_path / "q.stl")
    assert not (tmp_path / "q.stl").exists()
    # a binary file whose header starts with "solid", a byte short: StlError with the size expected
    tet = brep.PolygonMesh([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]])
    data = b"solid " + brep.write_stl_bytes(tet)[6:]
    assert brep.read_stl_bytes(data).report.binary
    with pytest.raises(brep.StlError) as err:
        brep.read_stl_bytes(data[:-1])
    assert "asks for 284" in err.value.reason
    # one triangle, a byte short: the count in the singular
    one = brep.PolygonMesh([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]])
    with pytest.raises(brep.StlError) as err:
        brep.read_stl_bytes(brep.write_stl_bytes(one)[:-1])
    assert "count of 1 triangle at" in err.value.reason and err.value.line == 0 and err.value.offset == 0
    assert "line" in brep.StlError.__doc__
    # a zone name in Latin-1: read, its bytes that are not UTF-8 replaced, never raising
    latin = b"solid pi\xe8ce\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid\n"
    zone = brep.read_stl_bytes(latin).zones[0]
    assert zone.name == "pi\ufffdce"
    assert tuple(zone)[0] == "pi\ufffdce" and "pi" in repr(zone)
    # vertices merged in single precision: counted
    far = brep.PolygonMesh([[1e4, 0, 0], [1e4 + 1e-5, 0, 0], [1e4, 1, 0], [1e4, 0, 1]], [[0, 2, 3], [1, 3, 2]])
    assert brep.write_stl(far, tmp_path / "far.stl") == (0, 1)
    assert brep.write_stl(far, tmp_path / "far.stl", binary=False) == (0, 0)


def test_stl_counts_of_a_mesh(tmp_path):
    # write_stl of a Mesh returns (dropped, merged) as that of a PolygonMesh
    m = brep.Model()
    mesh = brep.mesh(m, read(m, "sphere.stp"))
    assert brep.write_stl(mesh, tmp_path / "sphere.stl") == (0, 0)
    assert brep.write_stl(mesh, tmp_path / "sphere.txt", binary=False) == (0, 0)
    # a plate 1e-4 thick, 1e4 from the origin: its two sides fused in single precision; the counts
    # are those of the PolygonMesh writer
    x, a = 1e4, 1e-4
    points = [[x, 0.0, 0.0], [x + a, 0.0, 0.0], [x + a, 1.0, 0.0], [x, 1.0, 0.0]]
    edges = [brep.make_edge(m, points[i], points[(i + 1) % 4]) for i in range(4)]
    face = brep.make_face(m, gbs.Plane([points[0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-1.0, 1.0, -1.0, 1.0]),
                          brep.make_wire(m, edges))
    plate = brep.explore_solids(m, brep.make_prism(m, face, [0.0, 0.0, 1.0]).shape)[0]
    far_mesh = brep.mesh(m, plate, brep.MeshOptions(max_edge=0.1))
    counts = brep.write_stl(far_mesh, tmp_path / "plate.stl")
    assert counts[1] > 0
    assert brep.write_stl(brep.stl_zones(m, far_mesh).mesh, tmp_path / "plate_zones.stl") == counts
    assert brep.write_stl(far_mesh, tmp_path / "plate.txt", binary=False) == (0, 0)
