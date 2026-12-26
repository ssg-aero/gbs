"""Triangle meshes of the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/10_meshing.md`.

    python meshing.py            # runs the examples and checks their results
    python meshing.py --render   # also renders the figures of the chapter

A sphere is meshed at several deflections, the arrays of the mesh are read, the options and the
errors are tried on a box and a cone, a boolean result is meshed, the mesh is written to STL and
OBJ files and passed to numpy and PyVista; the volume of the mesh of the sphere converges to that
of the sphere.
"""
from __future__ import annotations

import argparse
import importlib.util
import math
import pathlib
import tempfile

import numpy as np
import pygbs.gbs as gbs

brep = gbs.brep
# PyVista is installed with the package gbs, not with gbs-base: without it, the parts of the chapter
# that use it are skipped, with a message, and the others still run
HAS_PYVISTA = importlib.util.find_spec("pyvista") is not None


# ---------------------------------------------------------------- shapes
def plane_face(m, points, normal, x):
    """The planar face bounded by the polygon `points`, on the plane of
    normal `normal` through its first point."""
    v = [brep.make_vertex(m, p) for p in points]
    n = len(v)
    edges = [brep.make_edge(m, v[i], v[(i + 1) % n]) for i in range(n)]
    plane = gbs.Plane([points[0], normal, x], [-10.0, 10.0, -10.0, 10.0])
    return brep.make_face(m, plane, brep.make_wire(m, edges))


def box(m, corner, size):
    """The box [corner, corner + size]: a rectangle extruded along z."""
    (x, y, z), (a, b, c) = corner, size
    rect = [[x, y, z], [x + a, y, z], [x + a, y + b, z], [x, y + b, z]]
    f = plane_face(m, rect, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    return brep.explore_solids(m, brep.make_prism(m, f, [0, 0, c]).shape)[0]


def sphere(m, radius, center=(0.0, 0.0, 0.0)):
    """The sphere of `radius` around `center`, its poles along z: a half
    disk of the plane y = 0 turned around the axis z."""
    cx, cy, cz = center
    frame = [[cx, cy, cz], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    arc = gbs.EllipseCurve(radius, radius, frame, 0.0, math.pi)
    top = brep.make_vertex(m, [cx, cy, cz + radius])
    bottom = brep.make_vertex(m, [cx, cy, cz - radius])
    edges = [brep.make_edge(m, arc, 0.0, math.pi, top, bottom),
             brep.make_edge(m, bottom, top)]
    plane = gbs.Plane([[cx, cy, cz], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]],
                      [-2 * radius, 2 * radius, -2 * radius, 2 * radius])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_revolution(m, face, list(center), [0.0, 0.0, 1.0])
    return brep.explore_solids(m, sweep.shape)[0]


def cone(m, radius, height, base=(0.0, 0.0, 0.0)):
    """The cone of axis z, base `radius` on `base`, apex at `height`."""
    x, y, z = base
    pts = [[x, y, z], [x + radius, y, z], [x, y, z + height]]
    f = plane_face(m, pts, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
    sweep = brep.make_revolution(m, f, list(base), [0.0, 0.0, 1.0])
    return brep.explore_solids(m, sweep.shape)[0]


def cylinder(m, radius, height):
    """The cylinder of axis z standing on the origin: a disk extruded."""
    frame = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    edge = brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)
    r = 2.0 * radius
    disk = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]),
                          brep.make_wire(m, [edge]))
    sweep = brep.make_prism(m, disk, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


DEFLECTIONS = (1e-1, 1e-2, 1e-3, 1e-4)


def convergence(m, solid, exact, deflections=DEFLECTIONS):
    """The meshes of `solid` at each deflection: (deflection, triangles,
    volume, error of the volume, error over area times deflection)."""
    rows = []
    for d in deflections:
        mesh = brep.mesh(m, solid, brep.MeshOptions(deflection=d))
        error = exact - mesh.volume()
        rows.append((d, len(mesh.triangles), mesh.volume(), error,
                     error / (mesh.area() * d)))
    return rows


def tutorial(out: pathlib.Path):
    """The steps of the chapter, in order; returns what the figures and the
    checks need."""
    r = {}
    # [mesh]
    m = brep.Model()
    s = sphere(m, 1.0)
    mesh = brep.mesh(m, s, brep.MeshOptions(deflection=1e-2))
    print(len(mesh.triangles), mesh.open_sides())   # 1162 0
    print(mesh.volume(), 4 / 3 * math.pi)           # 4.13736... 4.18879...
    # [/mesh]
    r.update(model=m, sphere=s, mesh=mesh)

    # [default]
    o = brep.MeshOptions()
    print(o.deflection, o.angle, o.max_edge)        # 0.0 0.5 0.0
    print(o.max_points, math.degrees(o.min_angle))  # 200000 20.0
    lo, hi = brep.exact_bounding_box(m, s)          # [-1, 1]^3 for the unit sphere
    d0 = 1e-3 * np.linalg.norm(np.subtract(hi, lo))
    same = brep.mesh(m, s, brep.MeshOptions(deflection=d0))
    print(len(brep.mesh(m, s).triangles), len(same.triangles))  # 3468 3468
    # [/default]
    r.update(d0=d0)

    # [arrays]
    c = cylinder(m, 1.0, 2.0)
    mesh = brep.mesh(m, c, brep.MeshOptions(deflection=1e-2))
    n = len(mesh.triangles)
    print(mesh.vertices.shape, mesh.triangles.dtype)  # (88, 3) uint32
    print(mesh.uv.shape == (3 * n, 2), mesh.normals.shape == (3 * n, 3))
    # True True
    for fr in mesh.faces:                     # the triangles of each face
        tris = mesh.triangles[fr.first:fr.first + fr.count]
        print(fr.face, type(m.face(fr.face).surface).__name__, len(tris))
    # FaceId(3) CylindricalSurface 64, FaceId(4) Plane 54, FaceId(5) Plane 54
    print(mesh.incomplete, mesh.folded)       # [] []
    # [/arrays]
    r.update(cylinder=c, cyl_mesh=mesh)

    # [watertight]
    used = [set(mesh.triangles[fr.first:fr.first + fr.count].ravel())
            for fr in mesh.faces]
    for e, line in mesh.edges:                # line: vertices from v1 to v2
        print(e, len(line), sum(set(line) <= u for u in used))
    # EdgeId(6) 33 2, EdgeId(7) 2 1, EdgeId(8) 33 2: each circle is shared
    # by the side and a cap, the seam by the side alone (on both sides)
    # [/watertight]

    # [orientation]
    b = box(m, (0.0, 0.0, 0.0), (2.0, 1.5, 1.0))
    bottom = [fu for fu in m.shell(m.solid(b).outer).faces
              if fu.orient == brep.Orientation.Reversed][0]
    alone = brep.mesh(m, bottom.face)         # the face alone: its surface
    print(alone.normals[0], alone.open_sides())        # [0. 0. 1.] 4
    whole = brep.mesh(m, b)                   # in its solid: outward
    k = [fr.face for fr in whole.faces].index(bottom.face)
    print(whole.normals[3 * whole.faces[k].first])     # [ 0.  0. -1.]
    print(whole.volume())                              # 3.0
    # [/orientation]
    r.update(box=b, box_mesh=whole)

    # [options]
    fine = brep.mesh(m, b, brep.MeshOptions(max_edge=0.5))
    v, t = fine.vertices, fine.triangles
    sides = np.linalg.norm(v[t[:, [1, 2, 0]]] - v[t], axis=2)
    print(len(t), sides.max())                # 274 0.5
    limited = brep.mesh(m, s, brep.MeshOptions(deflection=1e-4,
                                               max_points=300))
    print(limited.incomplete, limited.open_sides())  # [FaceId(..)] 0
    # [/options]
    r.update(fine=fine, limited=limited)

    # [min_angle]
    k = cone(m, 1.0, 2.0)
    for a in (math.radians(20.0), 0.0):
        o = brep.MeshOptions(deflection=1e-2, min_angle=a)
        km = brep.mesh(m, k, o)
        print(len(km.triangles), km.open_sides())    # 84 0, then 62 0
    # [/min_angle]
    r.update(cone=k)

    # [errors]
    try:
        brep.mesh(m, b, brep.MeshOptions(deflection=-1.0))
    except brep.BRepError as error:
        print(error.code)                     # BuildErrc.invalid_tolerance
    try:
        brep.mesh(m, b, brep.MeshOptions(angle=0.0))
    except brep.BRepError as error:
        print(error.code)                     # BuildErrc.invalid_options
    # [/errors]

    # [boolean]
    cube = box(m, (0.0, 0.0, 0.0), (2.0, 3.0, 4.0))
    ball = sphere(m, 1.5, (2.0, 3.0, 4.0))    # centred on a corner
    cut = brep.cut(m, cube, ball).shape
    bm = brep.mesh(m, cut, brep.MeshOptions(deflection=1e-3))
    print(len(bm.faces), len(bm.triangles), bm.open_sides())  # 7 1930 0
    exact = 24.0 - math.pi * 1.5 ** 3 / 6     # minus an eighth of a ball
    print(bm.volume() - exact)                # 0.00172...
    # [/boolean]
    r.update(cut=cut, cut_mesh=bm, cut_exact=exact)

    # [files]
    sm = r["mesh"]
    brep.write_stl(sm, out / "sphere.stl")                 # binary
    brep.write_stl(sm, out / "sphere_ascii.stl", binary=False)
    brep.write_obj(sm, out / "sphere.obj")
    print((out / "sphere.stl").stat().st_size)  # 84 + 50 x 1162 = 58184
    # [/files]

    # [numpy]
    v, t = sm.vertices, sm.triangles
    a, b_, c_ = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    print(np.einsum("ij,ij->i", a, np.cross(b_, c_)).sum() / 6)  # volume
    # [/numpy]

    if HAS_PYVISTA:
        # [pyvista]
        import pyvista as pv

        cells = np.hstack([np.full((len(t), 1), 3), t]).ravel()
        poly = pv.PolyData(v, cells)
        print(poly.n_cells, poly.volume)          # 1162 4.13736...
        # [/pyvista]
        r.update(poly=poly)

    r["rows"] = convergence(m, s, 4 / 3 * math.pi)
    return r


def near(count, expected, rel=0.3):
    """A count of triangles of the order of the one the chapter states (within 30 % by default):
    the triangulation depends on the last bits of the floating-point arithmetic, which differ
    between platforms and compilers; what is checked besides are the relations between counts."""
    return abs(count - expected) <= rel * expected


def verify():
    """Runs the chapter and checks every result it states (counts of triangles of the order
    stated and the relations between them, see `near`)."""
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        out = pathlib.Path(tmp)
        r = tutorial(out)
        sm = r["mesh"]
        n = len(sm.triangles)
        # the files
        assert (out / "sphere.stl").stat().st_size == 84 + 50 * n and near(n, 1162), (n, (out / "sphere.stl").stat().st_size)
        head = (out / "sphere.stl").read_bytes()[:80]
        assert head.startswith(b"binary STL sphere") and not head.startswith(b"solid")
        data = np.frombuffer((out / "sphere.stl").read_bytes()[84:],
                             dtype=np.dtype([("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")]))
        assert np.allclose(data["p"][:, 0], sm.vertices[sm.triangles[:, 0]], atol=1e-6)
        text = (out / "sphere_ascii.stl").read_text(encoding="utf-8")
        assert text.startswith("solid sphere_ascii") and text.count("facet normal") == n, (n, text.count("facet normal"))
        lines = (out / "sphere.obj").read_text(encoding="utf-8").splitlines()
        assert sum(x.startswith("v ") for x in lines) == len(sm.vertices)
        assert sum(x.startswith("vn ") for x in lines) == 3 * n
        assert sum(x.startswith("f ") for x in lines) == n
        assert sum(x.startswith("g face") for x in lines) == 1
    m, s = r["model"], r["sphere"]
    exact = 4 / 3 * math.pi

    # the sphere at 1e-2
    assert near(n, 1162) and sm.open_sides() == 0 and sm.folded == [] and sm.incomplete == [], (n, sm.open_sides(), sm.folded, sm.incomplete)
    assert math.isclose(sm.volume(), 4.13736, abs_tol=2e-3) and sm.volume() < exact, sm.volume()
    if HAS_PYVISTA:
        assert math.isclose(r["poly"].volume, sm.volume(), rel_tol=1e-12)
        from pygbs.render.pyvista import mesh_to_polydata
        shaded = mesh_to_polydata(sm)
        assert shaded.n_points == 3 * n and shaded.n_cells == n
        assert np.array_equal(shaded.point_data["Normals"], sm.normals)
    v, t = sm.vertices, sm.triangles
    assert math.isclose(np.einsum("ij,ij->i", v[t[:, 0]], np.cross(v[t[:, 1]], v[t[:, 2]])).sum() / 6, sm.volume(),
                        rel_tol=1e-12)

    # the default options: the deflection 1e-3 of the diagonal of the exact box (exact_bounding_box:
    # [-1, 1]^3 on the unit sphere); the sampled box (bounding_box) is 2.5 % smaller
    o = brep.MeshOptions()
    assert (o.deflection, o.angle, o.max_edge, o.max_points) == (0.0, 0.5, 0.0, 200000)
    assert math.isclose(o.min_angle, math.radians(20.0))
    default = brep.mesh(m, s)
    d0 = r["d0"]
    lo, hi = brep.exact_bounding_box(m, s)
    assert np.allclose(lo, [-1.0] * 3, atol=1e-9) and np.allclose(hi, [1.0] * 3, atol=1e-9)
    assert math.isclose(d0, 1e-3 * np.linalg.norm(np.subtract(hi, lo)))
    lo, hi = brep.bounding_box(m, s)
    assert 0.97 < 1e-3 * np.linalg.norm(np.subtract(hi, lo)) / d0 < 0.98
    same = brep.mesh(m, s, brep.MeshOptions(deflection=d0))
    assert len(default.triangles) == len(same.triangles)
    assert np.array_equal(default.triangles, same.triangles)
    assert near(len(same.triangles), 3468), len(same.triangles)

    # the arrays of the cylinder
    cm = r["cyl_mesh"]
    n = len(cm.triangles)
    assert cm.vertices.shape[1] == 3 and cm.triangles.dtype == np.uint32
    assert cm.uv.shape == (3 * n, 2) and cm.normals.shape == (3 * n, 3)
    assert np.allclose(np.linalg.norm(cm.normals, axis=1), 1.0)
    assert sum(fr.count for fr in cm.faces) == n and len(cm.faces) == 3
    assert [fr.first for fr in cm.faces] == [0, cm.faces[0].count, cm.faces[0].count + cm.faces[1].count]
    kinds = [(type(m.face(fr.face).surface).__name__, fr.count) for fr in cm.faces]
    assert [k for k, _ in kinds] == ["CylindricalSurface", "Plane", "Plane"]
    assert all(near(c, e) for (_, c), e in zip(kinds, (64, 54, 54))) and near(len(cm.vertices), 88), (kinds, len(cm.vertices))
    assert kinds[1][1] == kinds[2][1], kinds          # the two caps alike
    # watertight: the points of each circle are shared by the side and its cap, the seam by the side only
    used = [set(cm.triangles[fr.first:fr.first + fr.count].ravel()) for fr in cm.faces]
    shares = sorted(sum(set(line) <= u for u in used) for _, line in cm.edges)
    assert shares == [1, 2, 2] and cm.open_sides() == 0, (shares, cm.open_sides())
    # the two circles alike (33 points here), the seam its 2 end points
    lines = sorted(len(line) for _, line in cm.edges)
    assert lines[0] == 2 and lines[1] == lines[2] and near(lines[1], 33), lines
    # every triangle turns counter-clockwise seen from outside: along the corner normals
    tri_n = np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]])
    assert np.all(np.einsum("ij,ij->i", np.repeat(tri_n, 3, axis=0), sm.normals) > 0)

    # orientation of a face Reversed in its shell
    whole = r["box_mesh"]
    assert len(whole.triangles) == 12 and len(whole.vertices) == 8 and whole.open_sides() == 0
    assert math.isclose(whole.volume(), 3.0, rel_tol=1e-12) and math.isclose(whole.area(), 13.0, rel_tol=1e-12)
    b = r["box"]
    bottom = [fu for fu in m.shell(m.solid(b).outer).faces if fu.orient == brep.Orientation.Reversed]
    assert len(bottom) == 1
    alone = brep.mesh(m, bottom[0].face)
    assert np.allclose(alone.normals, [0.0, 0.0, 1.0]) and alone.open_sides() == 4
    k = [fr.face for fr in whole.faces].index(bottom[0].face)
    fr = whole.faces[k]
    assert np.allclose(whole.normals[3 * fr.first:3 * (fr.first + fr.count)], [0.0, 0.0, -1.0])

    # options
    fine = r["fine"]
    sides = np.linalg.norm(fine.vertices[fine.triangles[:, [1, 2, 0]]] - fine.vertices[fine.triangles], axis=2)
    assert near(len(fine.triangles), 274) and sides.max() <= 0.5 + 1e-12, (len(fine.triangles), sides.max())
    limited = r["limited"]
    assert len(limited.incomplete) == 1 and limited.open_sides() == 0, (limited.incomplete, limited.open_sides())
    assert limited.folded == []          # stopped early: listed in incomplete only
    cone_meshes = [brep.mesh(m, r["cone"], brep.MeshOptions(deflection=1e-2, min_angle=a))
                   for a in (math.radians(20.0), 0.0)]
    cone_counts = [len(x.triangles) for x in cone_meshes]
    assert all(near(c, e) for c, e in zip(cone_counts, (84, 62))) and cone_counts[0] > cone_counts[1], cone_counts
    assert all(x.open_sides() == 0 and x.folded == [] for x in cone_meshes), [(x.open_sides(), x.folded) for x in cone_meshes]
    # the side, the fan from the apex (about 32 triangles: one per side of the polygon of the base
    # circle), the same either way; the planar base, about 52 or 30 (the split between the faces
    # varies with the platform, as the total does)
    per_face = [{type(m.face(fr.face).surface).__name__: fr.count for fr in x.faces} for x in cone_meshes]
    assert all(sorted(f) == ["ConicalSurface", "Plane"] for f in per_face), per_face
    assert per_face[0]["ConicalSurface"] == per_face[1]["ConicalSurface"] and near(per_face[0]["ConicalSurface"], 32), per_face
    assert near(per_face[0]["Plane"], 52) and near(per_face[1]["Plane"], 30), per_face
    assert per_face[0]["Plane"] > per_face[1]["Plane"], per_face       # min_angle costs triangles on the base
    # monotone in the deflection, since its base is a plane: 208, 84 and 32 triangles over 25
    # deflections from 2e-3 to 3e-2, complete each time (524 at 6e-3 and 2658 at 7e-3 on its base
    # of revolution before)
    sweep = [brep.mesh(m, r["cone"], brep.MeshOptions(deflection=float(d))) for d in np.geomspace(2e-3, 3e-2, 25)]
    counts = [len(x.triangles) for x in sweep]
    # (208, 84 and 32 here: a few counts, falling with the deflection, of that order elsewhere)
    assert counts == sorted(counts, reverse=True) and len(set(counts)) <= 6, counts
    assert near(counts[0], 208) and near(counts[-1], 32) and counts[0] > 3 * counts[-1], counts
    assert all(x.incomplete == [] and x.folded == [] for x in sweep), [(x.incomplete, x.folded) for x in sweep]
    for bad, code in (((-1.0, 0.5, 0.0, 0.0), brep.BuildErrc.invalid_tolerance),
                      ((0.0, 0.5, -1.0, 0.0), brep.BuildErrc.invalid_tolerance),
                      ((0.0, 0.0, 0.0, 0.0), brep.BuildErrc.invalid_options),
                      ((0.0, 0.5, 0.0, -0.1), brep.BuildErrc.invalid_options)):
        d, a, e, ma = bad
        try:
            brep.mesh(m, b, brep.MeshOptions(deflection=d, angle=a, max_edge=e, min_angle=ma))
            assert False
        except brep.BRepError as error:
            assert error.code == code
    try:
        brep.write_stl(whole, pathlib.Path(tempfile.gettempdir()) / "no_such_folder_gbs" / "x.stl")
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_file

    # the boolean result
    bm = r["cut_mesh"]
    assert len(bm.faces) == 7 and near(len(bm.triangles), 1930) and bm.open_sides() == 0 and bm.folded == [], \
        (len(bm.faces), len(bm.triangles), bm.open_sides(), bm.folded)
    assert 0.0 < bm.volume() - r["cut_exact"] < 2e-3, bm.volume() - r["cut_exact"]

    # convergence of the volume of the sphere: the error goes down with the deflection, near 0.40 area x deflection
    rows = r["rows"]
    assert all(near(row[1], e) for row, e in zip(rows, (252, 1162, 12460, 126334))), rows
    assert all(row[1] < next_row[1] for row, next_row in zip(rows, rows[1:])), rows     # finer, more triangles
    assert all(row[3] > 0 for row in rows), rows                 # inscribed: below the volume of the sphere
    assert all(0.35 < row[4] < 0.45 for row in rows[1:]), rows   # error / (area x deflection), 0.40 here
    assert rows[0][4] < 0.25, rows
    # the table of the chapter (on the platform that rendered it: counts of that order, volumes
    # within 15 % of their error, ratios within 0.05 elsewhere)
    table = [(252, 3.96130, 2.27e-1, 0.19), (1162, 4.13736, 5.14e-2, 0.41),
             (12460, 4.18375, 5.04e-3, 0.40), (126334, 4.18828, 5.08e-4, 0.40)]
    for (d, count, vol, err, ratio), (c, v, e, q) in zip(rows, table):
        assert near(count, c) and abs(vol - v) <= 0.15 * e and abs(err - e) <= 0.15 * e and abs(ratio - q) <= 0.05, \
            (d, count, vol, err, ratio)


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from PIL import Image

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    m = brep.Model()

    # the sphere at three deflections, left to right
    p = rd.plotter()
    for k, d in enumerate((1e-1, 1e-2, 1e-3)):
        s = sphere(m, 1.0, (2.4 * k, 0.0, 0.0))
        rd.add_mesh_triangles(p, m, s, brep.MeshOptions(deflection=d))
    p.view_xz()
    p.camera.elevation = 20
    p.reset_camera()
    p.camera.zoom(1.45)
    rd.save(p, out / "me_sphere.png")

    # the cone with (left) and without (right) the smallest angle, seen from below: its side is the
    # same fan from the apex in both, its base differs
    p = rd.plotter()
    for k, a in enumerate((math.radians(20.0), 0.0)):
        c = cone(m, 1.0, 2.0, (2.6 * k, 0.0, 0.0))
        o = brep.MeshOptions(deflection=1e-2, min_angle=a)
        rd.add_mesh_triangles(p, m, c, o)
    p.view_xz()
    p.camera.elevation = -35
    p.reset_camera()
    p.camera.zoom(1.3)
    rd.save(p, out / "me_cone.png")

    # the box minus a ball
    cube = box(m, (0.0, 0.0, 0.0), (2.0, 3.0, 4.0))
    cut = brep.cut(m, cube, sphere(m, 1.5, (2.0, 3.0, 4.0))).shape
    p = rd.plotter()
    rd.add_mesh_triangles(p, m, cut, brep.MeshOptions(deflection=1e-3))
    p.add_mesh(rd.edge_lines(m, cut), color="#222222", line_width=3)
    rd.frame(p, zoom=0.95)
    rd.save(p, out / "me_boolean.png")

    # the triangles of the side of a cylinder and of a sphere in their parameter space
    fig, axes = plt.subplots(1, 2, figsize=(12, 8), dpi=100)
    cases = ((cylinder(m, 1.0, 2.0), "CylindricalSurface", "side of a cylinder r 1, h 2"),
             (sphere(m, 1.0), "SphericalSurface", "sphere r 1"))
    for ax, (shape, kind, title) in zip(axes, cases):
        mesh = brep.mesh(m, shape, brep.MeshOptions(deflection=1e-2))
        fr = [f for f in mesh.faces if type(m.face(f.face).surface).__name__ == kind][0]
        uv = mesh.uv[3 * fr.first:3 * (fr.first + fr.count)].reshape(-1, 3, 2)
        ax.add_collection(PolyCollection(uv, facecolors="#a6cee3", edgecolors="#2b5a7d", linewidths=0.5))
        ax.autoscale()
        ax.set_xlabel("u (radians)")
        ax.set_ylabel("v (length)" if kind == "CylindricalSurface" else "v (radians)")
        ax.set_title(f"{title}: {fr.count} triangles, deflection 1e-2")
    fig.tight_layout()
    path = out / "me_uv.png"
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    with Image.open(path) as image:
        small = image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    small.save(path, optimize=True)
    print(f"written {path} ({path.stat().st_size // 1024} kB)", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked" if HAS_PYVISTA else "checked, but those of PyVista, not installed (gbs-base): skipped")
    if args.render:
        render(args.out)
