"""Data exchange of the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/11_data_exchange.md`.

    python exchange.py            # runs the examples and checks their results
    python exchange.py --render   # also renders the figures of the chapter

STEP files of the test suite (`tests/in/step`) are read: a box, a plate in inches, a torus elbow
without seam edge, a box with an unsupported face, an assembly. Shapes are written to STEP and
read back, a face on a surface of revolution shows what the writer approximates, a B-spline with
two knots 1e-13 apart shows the knot cleanup. Shapes are exported to IGES, a polygon mesh is
written to OBJ and read back, the mesh of a duct is written to STL in zones and
read back, and a model is written to an exact file of gbs and read back as it
was.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import pickle
import re
import tempfile
from copy import deepcopy

import pygbs.gbs as gbs

brep = gbs.brep

# the STEP files of the test suite, at the root of the repository
STEP_DIR = pathlib.Path(__file__).resolve().parents[4] / "tests" / "in" / "step"


def volume(m, shape):
    """The volume of the solids of `shape`."""
    return sum(brep.signed_volume(m, m.solid(s).outer, 128)
               for s in brep.explore_solids(m, shape))


def seam_edges(m, face):
    """The edges that the wires of `face` use twice: its seams."""
    seen, seams = set(), []
    for w in m.face(face).wires:
        for coedge in m.wire(w).coedges:
            if coedge.edge in seen:
                seams.append(coedge.edge)
            seen.add(coedge.edge)
    return seams


def make_box(m, corner, size):
    """A box from `corner`, of sides `size` along x, y and z: a rectangle swept along z."""
    (x, y, z), (a, b, c) = corner, size
    points = [[x, y, z], [x + a, y, z], [x + a, y + b, z], [x, y + b, z]]
    edges = [brep.make_edge(m, points[i], points[(i + 1) % 4]) for i in range(4)]
    face = brep.make_face(m, gbs.Plane([points[0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-1.0, 1.0, -1.0, 1.0]),
                          brep.make_wire(m, edges))
    return brep.explore_solids(m, brep.make_prism(m, face, [0.0, 0.0, c]).shape)[0]


def vase(m):
    """A face on a surface of revolution: the profile, a B-spline in the
    half-plane (z, r), turned about the axis z."""
    profile = gbs.BSCurve2d([[0.0, 1.0], [0.8, 2.0], [1.6, 0.6], [2.5, 1.2]],
                            [0, 0, 0, 0, 1, 1, 1, 1], 3)
    return brep.make_face(m, gbs.SurfaceOfRevolution(profile), 1e-7)


def close_knots(m):
    """A face on a B-spline surface whose v knots hold 0.5 and 0.5 + 1e-13:
    a span of 1e-13, valid for gbs, merged by some readers."""
    poles = [[i / 3.0, j / 5.0, 0.1 * math.sin(i + j)]
             for j in range(6) for i in range(4)]
    v_knots = [0, 0, 0, 0, 0.5, 0.5 + 1e-13, 1, 1, 1, 1]
    surface = gbs.BSSurface3d(poles, [0, 0, 0, 0, 1, 1, 1, 1], v_knots, 3, 3)
    return brep.make_face(m, surface, 1e-7)


def reading():
    """Reading STEP files: a box, units, analytic geometry, partial import."""
    # [read]
    m = brep.Model()
    box, report = brep.read_step(m, STEP_DIR / "box.stp")
    print(type(box).__name__, m.name(box))              # SolidId BOX
    print(report.solids, report.faces, report.edges)    # 1 6 12
    print(report.length_unit, report.file_tolerance)    # MILLI METRE 1e-07
    print(report.check.ok())                            # True
    print(round(volume(m, box), 9))                     # 24.0
    # [/read]

    # [names]
    faces = brep.explore_faces(m, box)
    print([m.name(f) for f in faces])   # ['', '', '', '', '', 'TOP']
    print(m.external_id(faces[5]))      # 153: its #id in the file
    # [/names]

    # [units]
    mm = brep.Model()                   # a new model is in millimetres
    plate, report = brep.read_step(mm, STEP_DIR / "plate_inch.stp")
    print(report.length_unit, report.length_factor)     # INCH 25.4
    low, high = brep.bounding_box(mm, plate)    # tolerances included
    print(round(high[0] - low[0], 4), round(high[1] - low[1], 4))
    # 101.6 50.8

    inch = brep.Model()
    plate_in, report = brep.read_step(inch, STEP_DIR / "plate_inch.stp",
                                      target_unit_mm=25.4)
    print(report.length_factor, inch.unit_scale)        # 1.0 25.4
    low, high = brep.bounding_box(inch, plate_in)
    print(round(high[0] - low[0], 4), round(high[1] - low[1], 4))
    # 4.0 2.0
    # [/units]

    # [elbow]
    t = brep.Model()
    elbow, report = brep.read_step(t, STEP_DIR / "torus_elbow.stp")
    for f in brep.explore_faces(t, elbow):
        print(type(t.face(f).surface).__name__, len(seam_edges(t, f)))
    # ToroidalSurface 1
    # Plane 0
    # Plane 0
    print(report.edges)                 # 3: two circles and the seam
    print(volume(t, elbow))             # 24.674..., 5 pi^2 / 2
    # [/elbow]

    # [partial]
    p = brep.Model()
    shell, report = brep.read_step(p, STEP_DIR / "box_unsupported_face.stp")
    print(type(shell).__name__, report.faces)   # ShellId 5
    for issue in report.unsupported + report.failed:
        print(issue.id, issue.type)
    # 147 SURFACE_REPLICA
    # 154 ADVANCED_FACE
    # 156 MANIFOLD_SOLID_BREP
    # [/partial]

    # [strict]
    s = brep.Model()
    try:
        brep.read_step(s, STEP_DIR / "box_unsupported_face.stp", strict=True)
    except brep.BRepError as error:
        print(error.code)                       # BuildErrc.unsupported_entity
    print(s.count(brep.ShapeType.Face))         # 0: the model is unchanged
    # [/strict]

    return dict(m=m, box=box, faces=faces, mm=mm, plate=plate, inch=inch, plate_in=plate_in,
                t=t, elbow=elbow, p=p, shell=shell, partial=report, s=s)


def assembly():
    """Reading an assembly: compounds named after the products, instances."""
    # [assembly]
    m = brep.Model()
    asm, report = brep.read_step(m, STEP_DIR / "assembly.stp")
    print(type(asm).__name__, m.name(asm), report.solids)  # CompoundId ASM 3
    members = m.compound(asm).shapes
    print([m.name(s) for s in members])         # ['BOX', 'BOX', 'SUB']
    first = brep.instance(m, members[0])
    second = brep.instance(m, members[1])
    print(first.part == second.part)            # True: one part, twice
    print(second.place.apply([0.0, 0.0, 0.0]))  # [0.0, 20.0, 0.0]
    # [/assembly]
    return dict(m=m, asm=asm, members=members, first=first, second=second, report=report)


def writing(out: pathlib.Path):
    """Writing STEP files: a round trip, options, approximations, assemblies,
    the knot cleanup."""
    # [write]
    m = brep.Model()
    loft, _ = brep.read_step(m, STEP_DIR / "occt_loft.stp")
    path = out / "loft.stp"
    report = brep.write_step(m, loft, path)     # AP214
    print(report.parts, report.solids, report.faces)    # 1 1 7
    print(report.approximated_curves, report.approximated_surfaces)  # 0 0

    back = brep.Model()
    copy, read = brep.read_step(back, path)
    print(read.faces, read.edges, read.vertices)        # 7 15 10
    print(volume(m, loft), volume(back, copy))          # 109.803... twice
    # [/write]

    # [text]
    text, report = brep.write_step_text(m, loft, schema="AP242",
                                        author="me", organization="gbs")
    print(text.splitlines()[4])
    # FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF ...
    other = brep.Model()
    shape, read = brep.read_step_text(other, text)
    print(read.faces)                           # 7
    # [/text]

    # [approximated]
    v = brep.Model()
    face = vase(v)
    text, report = brep.write_step_text(v, face)
    print(report.approximated_surfaces)         # 1: the surface of revolution
    print(report.approximated_curves)           # 3: its two circles, its seam
    print(report.over_tolerance)                # 0: all within approx_tol
    print(report.max_deviation)                 # 6.4e-06
    print(report.uncertainty)                   # 6.4e-06
    # [/approximated]

    # [assembly-write]
    a = brep.Model()
    asm, _ = brep.read_step(a, STEP_DIR / "assembly.stp")
    text, report = brep.write_step_text(a, asm)
    print(report.parts, report.assemblies, report.occurrences)   # 2 2 4
    print(report.solids)                        # 2: BOX is written once
    text, report = brep.write_step_text(a, asm, flatten=True)
    print(report.parts, report.assemblies, report.solids)        # 1 0 3
    # [/assembly-write]

    # [knots]
    k = brep.Model()
    face = close_knots(k)
    text, report = brep.write_step_text(k, face, knot_tol=0.0)
    print("(0.,0.5,0.5000000000001,1.)" in text)    # True: as it is
    text, report = brep.write_step_text(k, face)    # knot_tol: 1e-6
    print("(4,2,4),(0.,0.5,1.)" in text)            # True: one knot, twice
    print(report.knot_cleanup.cleaned_surfaces,
          report.knot_cleanup.removed_spans)        # 1 3
    print(report.knot_cleanup.max_deviation)        # 4.4e-14
    # [/knots]

    return dict(m=m, loft=loft, back=back, copy=copy, path=path, v=v, a=a, asm=asm, k=k)


def iges(out: pathlib.Path):
    """IGES export of a shape read from STEP."""
    # [iges]
    m = brep.Model()
    cylinder, _ = brep.read_step(m, STEP_DIR / "cylinder.stp")
    writer = gbs.IgesWriter()
    report = writer.add_brep(m, cylinder, "cyl")
    writer.write(str(out / "cylinder.igs"))
    print(report.faces, report.wires, report.free_edges)    # 3 3 0
    print(report.approximated_surfaces)         # 0: exact NURBS
    print(report.approximated_curves)           # 5: pcurves on the cylinder
    print(report.lost_segments)                 # 0: every boundary whole
    # [/iges]
    return dict(m=m, cylinder=cylinder, report=report, path=out / "cylinder.igs")


def obj(out: pathlib.Path):
    """OBJ files of polygon meshes."""
    # [obj]
    pyramid = brep.PolygonMesh(
        [[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [1, 1, 1.5]],
        faces=[[0, 3, 2, 1], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
    brep.write_obj(pyramid, out / "pyramid.obj", comment="a pyramid")
    back, skipped = brep.read_obj(out / "pyramid.obj")
    print(back == pyramid, skipped)             # True []
    print(back.faces[0])                        # [0, 3, 2, 1]: a quad
    # [/obj]

    # [obj-skipped]
    # what a modeller adds: an object name, normals, a material
    text = ("o Part\nv 0 0 0\nv 2 0 0\nv 2 2 0\n"
            "vn 0 0 1\nf 1//1 2//1 3//1\nusemtl steel\n")
    mesh, skipped = brep.read_obj_text(text)
    print(mesh.faces, skipped)
    # [[0, 1, 2]] [('o', 1), ('vn', 1), ('usemtl', 1)]
    try:
        brep.read_obj_text("v 0 0 0\nv 1 0 0\nf 1 2\n")
    except brep.ObjError as error:
        print(error.line, error.reason)   # 3 a face needs 3 vertices or more
    # [/obj-skipped]
    return dict(pyramid=pyramid, back=back, mesh=mesh, skipped=skipped)


def stl(out: pathlib.Path):
    """STL files in zones: written from the named faces of a duct, read back, checked."""
    # [stl]
    m = brep.Model()
    duct, _ = brep.read_step(m, STEP_DIR / "torus_elbow.stp")     # a pipe elbow, two disc ends
    inlet, outlet = [f for f in brep.explore_faces(m, duct) if isinstance(m.face(f).surface, gbs.Plane)]
    m.set_name(inlet, "inlet")
    m.set_name(outlet, "outlet")                                 # the torus left without a name
    mesh = brep.mesh(m, duct)
    zoned = brep.stl_zones(m, mesh, default="wall")              # the triangles grouped by name
    print([tuple(z) for z in zoned.zones])
    # [('wall', 0, 1530), ('inlet', 1530, 54), ('outlet', 1584, 54)]
    brep.write_stl(zoned.mesh, out / "duct.stl", zones=zoned.zones, binary=False)
    back = brep.read_stl(out / "duct.stl")
    print([z.name for z in back.zones], back.report.open_sides, back.report.borders)
    # ['wall', 'inlet', 'outlet'] 0 [(0, 1, 32), (0, 2, 32)]: closed, 32 sides round each end
    # [/stl]

    # [stl-binary]
    dropped, merged = brep.write_stl(zoned.mesh, out / "duct_binary.stl", zones=zoned.zones)
    print(dropped, merged, [tuple(z) for z in brep.read_stl(out / "duct_binary.stl").zones])
    # 0 0 [('', 0, 1638)]: faithful, but one solid without a name
    brep.write_stl(zoned.mesh, out / "duct_zones.stl", zones=zoned.zones, attribute_zones=True)
    tagged = brep.read_stl(out / "duct_zones.stl", attribute_zones=True)
    print([tuple(z) for z in tagged.zones], tagged.report.borders)
    # [('zone0', 0, 1530), ('zone1', 1530, 54), ('zone2', 1584, 54)] [(0, 1, 32), (0, 2, 32)]
    # [/stl-binary]

    # [stl-float]
    # a plate 1e-4 thick, 1e4 from the origin, where two floats are 9.8e-4 apart
    p = brep.Model()
    plate = make_box(p, [1e4, 0.0, 0.0], [1e-4, 1.0, 1.0])
    thin = brep.stl_zones(p, brep.mesh(p, plate, brep.MeshOptions(max_edge=0.1)), default="plate")
    dropped, merged = brep.write_stl(thin.mesh, out / "plate.stl")
    report = brep.read_stl(out / "plate.stl").report
    print(len(thin.mesh.faces), dropped, merged, report.open_sides, report.non_manifold)
    # 1122 128 74 0 30: not faithful (merged), the sides of the plate fused
    brep.write_stl(thin.mesh, out / "plate_ascii.stl", binary=False)
    report = brep.read_stl(out / "plate_ascii.stl").report
    print(report.facets, report.open_sides, report.non_manifold)
    # 1122 0 0: the ASCII form keeps every vertex
    # [/stl-float]

    # [stl-errors]
    text = "solid a\n facet normal 0 0 1\n  outer loop\n   vertex 0 0 0\n   vertex 1 0 0\n  endloop\n endfacet\nendsolid a\n"
    try:
        brep.read_stl_bytes(text.encode())
    except brep.StlError as error:
        print(error.line, error.reason)          # 2 a facet has 2 vertices, not 3
    # [/stl-errors]
    return dict(m=m, duct=duct, mesh=mesh, zoned=zoned, back=back, tagged=tagged, thin=thin, plate=plate, p=p)


def brep_files(out: pathlib.Path):
    """Exact files of a model: written and read back as it was."""
    # [brep_write]
    m = brep.Model()
    box, _ = brep.read_step(m, STEP_DIR / "box.stp")
    rounded = brep.fillet(m, box, brep.explore_edges(m, box)[:1], 0.5)
    m.set_name(rounded, "rounded box")
    m.erase(box)                                # the box given: dead, its id kept
    brep.write_brep(m, out / "part.brep")       # JSON, written whole or not at all
    back = brep.read_brep(out / "part.brep")
    print(brep.equal(back, m))                  # True: the same model
    print(back.alive(box), back.alive(rounded), back.name(rounded))
    # False True rounded box: the same ids
    # [/brep_write]

    # [brep_text]
    text = brep.write_brep_text(m)
    doc = json.loads(text)                      # standard JSON
    print(doc["format"], doc["version"], doc["real"])    # gbs-brep 1 double
    print(doc["solids"][int(box)])              # None: a dead entity
    print(brep.write_brep_text(brep.read_brep_text(text)) == text)   # True
    # [/brep_text]

    # [brep_compact]
    compact_text, remap = brep.write_brep_compact_text(m)
    print(remap.map(box).valid(), remap.map(rounded))   # False SolidId(0)
    compacted = brep.read_brep_text(compact_text)
    print(compacted.name(remap.map(rounded)))   # rounded box
    # [/brep_compact]

    # [brep_equal]
    other = pickle.loads(pickle.dumps(m))       # a Model pickles exactly
    print(brep.first_difference(m, other))      # None
    other.set_name(rounded, "other")
    print(brep.first_difference(m, other))      # solid 1: names differ
    # [/brep_equal]

    # [brep_refused]
    for damaged in (text[: len(text) // 2], text.replace('"version":1', '"version":2')):
        try:
            brep.read_brep_text(damaged)
        except brep.BRepError as error:
            print(error.code)
    # BuildErrc.invalid_file: cut short (the message says where)
    # BuildErrc.unsupported_version: written by a newer gbs
    # [/brep_refused]
    return dict(m=m, box=box, rounded=rounded, back=back, text=text, doc=doc, remap=remap,
                compacted=compacted, other=other, path=out / "part.brep")


def verify():
    """Runs the chapter and checks every result it states."""
    T = brep.ShapeType
    r = reading()
    m, box = r["m"], r["box"]
    assert isinstance(box, brep.SolidId) and m.name(box) == "BOX"
    rep = brep.read_step(brep.Model(), STEP_DIR / "box.stp")[1]
    assert (rep.solids, rep.shells, rep.faces, rep.edges, rep.vertices) == (1, 1, 6, 12, 8)
    assert rep.length_unit == "MILLI METRE" and rep.angle_unit == "RADIAN" and rep.length_factor == 1.0
    assert rep.file_tolerance == 1e-7 and rep.check.ok()
    assert rep.schemas == ["AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }"]
    assert not rep.unsupported and not rep.failed and rep.sense_mismatches == 0 and rep.raised_tolerances == 0
    assert rep.max_tolerance == 1e-6  # vertex and edge tolerance: max(1e-6, file uncertainty)
    assert math.isclose(volume(m, box), 24.0, rel_tol=1e-12)
    assert [m.name(f) for f in r["faces"]] == ["", "", "", "", "", "TOP"]
    assert m.external_id(r["faces"][5]) == 153
    assert "#153=ADVANCED_FACE('TOP'" in (STEP_DIR / "box.stp").read_text(encoding="utf-8")
    # units
    mm, inch = r["mm"], r["inch"]
    rep_mm = brep.read_step(brep.Model(), STEP_DIR / "plate_inch.stp")[1]
    assert rep_mm.length_unit == "INCH" and rep_mm.length_factor == 25.4 and mm.unit_scale == 1.0
    assert math.isclose(rep_mm.file_tolerance, 2.54e-6, rel_tol=1e-12)
    lo, hi = brep.bounding_box(mm, r["plate"])
    assert (round(hi[0] - lo[0], 4), round(hi[1] - lo[1], 4)) == (101.6, 50.8)
    rep_in = brep.read_step(brep.Model(), STEP_DIR / "plate_inch.stp", target_unit_mm=25.4)[1]
    assert rep_in.length_factor == 1.0 and inch.unit_scale == 25.4 and rep_in.file_tolerance == 1e-7
    lo, hi = brep.bounding_box(inch, r["plate_in"])
    assert (round(hi[0] - lo[0], 4), round(hi[1] - lo[1], 4)) == (4.0, 2.0)
    assert isinstance(r["plate"], brep.ShellId)
    # a non-empty model only reads files into its own unit
    try:
        brep.read_step(mm, STEP_DIR / "box.stp", target_unit_mm=25.4)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_options
    # angles in degrees
    assert brep.read_step(brep.Model(), STEP_DIR / "cone.stp")[1].angle_unit == "DEGREE"
    # torus elbow: analytic surfaces, a seam inserted
    t, elbow = r["t"], r["elbow"]
    kinds = [(type(t.face(f).surface).__name__, len(seam_edges(t, f))) for f in brep.explore_faces(t, elbow)]
    assert kinds == [("ToroidalSurface", 1), ("Plane", 0), ("Plane", 0)]
    assert "SEAM_CURVE" not in (STEP_DIR / "torus_elbow.stp").read_text(encoding="utf-8")
    assert brep.read_step(brep.Model(), STEP_DIR / "torus_elbow.stp")[1].edges == 3
    assert math.isclose(volume(t, elbow), 2.5 * math.pi**2, rel_tol=1e-6)
    assert brep.check(t, elbow).ok()
    # partial import
    part = r["partial"]
    assert isinstance(r["shell"], brep.ShellId) and part.faces == 5 and part.solids == 0
    assert [(i.id, i.type) for i in part.unsupported] == [(147, "SURFACE_REPLICA")]
    assert [(i.id, i.type) for i in part.failed] == [(154, "ADVANCED_FACE"), (156, "MANIFOLD_SOLID_BREP")]
    assert "the shell is returned instead of the solid" in part.failed[1].message
    assert part.check.ok()
    assert r["s"].count(T.Face) == 0 and r["s"].count(T.Vertex) == 0
    try:
        brep.read_step(brep.Model(), STEP_DIR / "box_unsupported_face.stp", strict=True)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.unsupported_entity
    # a reading that fails gives back the part keys it took: assembly.stp with the surface of its
    # cylinder unknown takes four keys when read partially, none when the strict reading fails
    text = (STEP_DIR / "assembly.stp").read_text(encoding="utf-8")
    assert text.count("CYLINDRICAL_SURFACE(") == 1
    text = text.replace("CYLINDRICAL_SURFACE(", "UNKNOWN_SURFACE(")
    for strict, taken in ((False, 4), (True, 0)):
        keys = brep.Model()
        first = brep.new_part(keys)
        try:
            brep.read_step_text(keys, text, strict=strict)
            assert not strict
        except brep.BRepError as error:
            assert strict and error.code == brep.BuildErrc.unsupported_entity
        assert brep.new_part(keys) == first + 1 + taken
    # errors of the whole reading
    for call, code in ((lambda: brep.read_step_text(brep.Model(), "not a step file"), brep.BuildErrc.invalid_file),
                       (lambda: brep.read_step(brep.Model(), STEP_DIR / "no_such_file.stp"), brep.BuildErrc.invalid_file),
                       (lambda: brep.read_step(brep.Model(), STEP_DIR / "box.stp", target_unit_mm=0.0), brep.BuildErrc.invalid_tolerance),
                       (lambda: brep.read_step(brep.Model(), STEP_DIR / "box.stp",
                                               face_options=brep.MakeFaceOptions(pcurve_degree=0)), brep.BuildErrc.invalid_options)):
        try:
            call()
            assert False
        except brep.BRepError as error:
            assert error.code == code
    # a file written by OpenCascade: one loop against same_sense
    occt = brep.read_step(brep.Model(), STEP_DIR / "occt_partial_torus.stp")[1]
    assert occt.sense_mismatches == 1 and occt.check.ok()

    a = assembly()
    am, asm = a["m"], a["asm"]
    assert isinstance(asm, brep.CompoundId) and am.name(asm) == "ASM" and a["report"].solids == 3
    assert [am.name(s) for s in a["members"]] == ["BOX", "BOX", "SUB"]
    assert a["first"].part == a["second"].part
    assert a["first"].place.apply([0.0, 0.0, 0.0]) == [10.0, 0.0, 0.0]
    assert a["second"].place.apply([0.0, 0.0, 0.0]) == [0.0, 20.0, 0.0]
    sub = a["members"][2]
    cyl = am.compound(sub).shapes[0]
    assert am.name(cyl) == "CYL"
    assert brep.instance(am, cyl).place.apply([0.0, 0.0, 0.0]) == [5.0, 5.0, 10.0]
    assert brep.instance(am, asm).place.is_identity()
    # the #id of a compound is that of its PRODUCT_DEFINITION
    assert "#247=PRODUCT_DEFINITION(" in (STEP_DIR / "assembly.stp").read_text(encoding="utf-8") and am.external_id(asm) == 247
    # instances placed by mapped items: no provenance
    mi = brep.Model()
    root = brep.read_step(mi, STEP_DIR / "mapped_items.stp")[0]
    assert [brep.instance(mi, s) for s in mi.compound(root).shapes] == [None, None]
    # read_step_text
    tm = brep.Model()
    root, rep = brep.read_step_text(tm, (STEP_DIR / "cylinder.stp").read_text(encoding="utf-8"))
    assert math.isclose(volume(tm, root), 250 * math.pi, rel_tol=1e-6)

    # exact files of a model
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        out = pathlib.Path(tmp)
        b = brep_files(out)
        m, back, box, rounded, text = b["m"], b["back"], b["box"], b["rounded"], b["text"]
        assert brep.equal(back, m) and brep.first_difference(back, m) is None
        assert not back.alive(box) and back.alive(rounded) and back.name(rounded) == "rounded box"
        assert [back.count(t) for t in T.__members__.values()] == [m.count(t) for t in T.__members__.values()]
        assert volume(back, rounded) == volume(m, rounded)        # bit for bit
        assert b["path"].read_text(encoding="utf-8") == text
        # the members of the format, version 1, in the order written
        assert list(b["doc"]) == ["format", "version", "real", "unit_scale", "next_part", "geometry", "vertices",
                                  "edges", "wires", "faces", "shells", "solids", "compounds"]
        assert b["doc"]["solids"][int(box)] is None and len(b["doc"]["solids"]) == 2
        assert brep.write_brep_text(m) == text                     # deterministic
        pretty = brep.write_brep_text(m, pretty=True)
        assert pretty != text and brep.equal(brep.read_brep_text(pretty), m)
        # compacted: the model as compact() makes it, m untouched
        compacted = deepcopy(m)
        assert compacted.compact().map(rounded) == b["remap"].map(rounded) == brep.SolidId(0)
        assert brep.equal(b["compacted"], compacted) and not brep.equal(compacted, m)
        assert m.alive(rounded) and not m.alive(box)
        # pickling and deepcopy go through the same text
        assert brep.equal(deepcopy(m), m) and brep.first_difference(m, b["other"]) == "solid 1: names differ"
        # the part keys and the instances, the unit
        k = brep.new_part(m)
        brep.set_instance(m, rounded, brep.InstanceOf(k, brep.Placement.frame([1.0, 2.0, 3.0], [1.0, 0.0, 0.0],
                                                                            [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])))
        m.unit_scale = 25.4
        again = brep.read_brep_text(brep.write_brep_text(m))
        assert brep.equal(again, m) and again.unit_scale == 25.4
        assert brep.instance(again, rounded).part == k and brep.new_part(again) == k + 1
        # what the operations put in a model: the offset of a B-spline face, a thick solid
        g = brep.Model()
        box_g = brep.read_step(g, STEP_DIR / "box.stp")[0]
        brep.offset_face(g, close_knots(g), 0.01)
        brep.make_thick(g, box_g, [brep.explore_faces(g, box_g)[5]], 0.1)
        g_text = brep.write_brep_text(g)
        assert brep.equal(brep.read_brep_text(g_text), g)
        assert {"offset_surface", "plane"} <= {x["type"] for x in json.loads(g_text)["geometry"]}
        # 0 and -0 differ
        z1, z2 = brep.Model(), brep.Model()
        brep.make_vertex(z1, [0.0, 0.0, 0.0])
        brep.make_vertex(z2, [-0.0, 0.0, 0.0])
        assert brep.first_difference(z1, z2) == "vertex 0: points or tolerances differ"
        # refusals at reading: the code, and where
        def refused(text_read):
            try:
                brep.read_brep_text(text_read)
            except brep.BRepError as error:
                return error.code, str(error)
            raise AssertionError("read")
        code, msg = refused(text[: len(text) // 2])
        assert code == brep.BuildErrc.invalid_file and "line 1, column" in msg
        newer = dict(b["doc"], version=2, future=[])          # checked before anything else
        code, msg = refused(json.dumps(newer))
        assert code == brep.BuildErrc.unsupported_version
        assert "/version: version 2 of the format, newer than this reader (version 1)" in msg
        code, msg = refused(json.dumps(dict(b["doc"], colour="red")))
        assert code == brep.BuildErrc.invalid_file and 'unknown member "colour"' in msg
        wrong = json.loads(text)
        wrong["edges"][0]["v"][0] = 10_000
        code, msg = refused(json.dumps(wrong))
        assert code == brep.BuildErrc.invalid_file and "/edges/0/v/0: a vertex index below" in msg
        wrong = json.loads(text)
        wrong["edges"][0]["curve"] = wrong["faces"][0]["surface"]      # a reference of the wrong kind
        code, msg = refused(json.dumps(wrong))
        assert code == brep.BuildErrc.invalid_file and "a 3D curve expected, geometry" in msg
        code, msg = refused("[" * 1_000_000)                            # no recursion in the parser
        assert code == brep.BuildErrc.invalid_file
        empty = dict(b["doc"], geometry=[], vertices=[], edges=[], wires=[], faces=[], shells=[], solids=[], compounds=[])
        chain = [{"type": "line", "dim": 3, "origin": [0.0, 0.0, 0.0], "vector": [1.0, 0.0, 0.0], "range": [0.0, 1.0]}]
        chain += [{"type": "reversed_curve", "dim": 3, "basis": k} for k in range(256)]
        brep.read_brep_text(json.dumps(dict(empty, geometry=chain[:256])))          # 256 levels
        code, msg = refused(json.dumps(dict(empty, geometry=chain)))                # 257
        assert code == brep.BuildErrc.invalid_file and "/geometry/256: a geometry nested at most 256" in msg
        ahead = [{"type": "reversed_curve", "dim": 3, "basis": 1}, chain[0]]         # a geometry after it
        code, msg = refused(json.dumps(dict(empty, geometry=ahead)))
        assert code == brep.BuildErrc.invalid_file and "/geometry/0/basis: an index of a geometry below 0" in msg
        # every finite double, subnormals and -0 included, bit for bit
        sub = brep.Model()
        brep.make_vertex(sub, [5e-324, -0.0, 1.0 / 3.0])
        assert brep.equal(brep.read_brep_text(brep.write_brep_text(sub)), sub)
        (out / "cut.brep").write_text(text[:5000], encoding="utf-8")
        try:
            brep.read_brep(out / "cut.brep")
            raise AssertionError("read")
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.invalid_file and "cut.brep: line 1, column 5001" in str(error)
        # refusals at writing: the entity named, the file in place left as it was
        before = b["path"].read_bytes()
        wire = m.face(brep.explore_faces(m, rounded)[0]).wires[0]
        w = m.wire(wire)
        coedges = list(w.coedges)
        coedges[0].pcurve = gbs.Circle2d(1.0, [0.0, 0.0])    # the old circle: not held exactly
        w.coedges = coedges
        m.set_wire(wire, w)
        try:
            brep.write_brep(m, b["path"])
            raise AssertionError("written")
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.unsupported_entity and error.shapes == (wire,)
        assert b["path"].read_bytes() == before
        # the bounds of the format: a B-spline of degree 24 at most, geometry 256 levels deep at most
        def edge_model(curve, t1, t2):
            e = brep.Model()
            brep.make_edge(e, curve, t1, t2, brep.make_vertex(e, list(curve.value(t1))),
                           brep.make_vertex(e, list(curve.value(t2))))
            return e
        for degree, held in ((24, True), (25, False)):
            poles = [[float(i), 0.1 * (i % 2), 0.0] for i in range(degree + 1)]
            e = edge_model(gbs.BSCurve3d(poles, [0.0] * (degree + 1) + [1.0] * (degree + 1), degree), 0.0, 1.0)
            try:
                brep.write_brep_text(e)
                assert held
            except brep.BRepError as error:
                assert not held and error.code == brep.BuildErrc.unsupported_entity and "degree 25" in str(error)
        for turns, held in ((255, True), (256, False)):       # a line and its reversals
            c = gbs.LineCurve([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.0, 1.0)
            for _ in range(turns):
                c = gbs.CurveReversed3d(c)
            try:
                brep.write_brep_text(edge_model(c, *c.bounds()))
                assert held
            except brep.BRepError as error:
                assert not held and "deeper than 256 levels" in str(error)

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        out = pathlib.Path(tmp)
        w = writing(out)
        m, loft, back, copy = w["m"], w["loft"], w["back"], w["copy"]
        rep = brep.write_step(m, loft, out / "again.stp")
        assert (rep.parts, rep.assemblies, rep.occurrences, rep.solids, rep.faces) == (1, 0, 0, 1, 7)
        assert (rep.approximated_curves, rep.approximated_surfaces, rep.over_tolerance) == (0, 0, 0) and rep.skipped == []
        assert rep.entities > 0 and rep.uncertainty == 1e-6
        rb = brep.read_step(brep.Model(), w["path"])[1]
        assert (rb.solids, rb.faces, rb.edges, rb.vertices) == (1, 7, 15, 10) and rb.check.ok() and not rb.failed
        orig = brep.read_step(brep.Model(), STEP_DIR / "occt_loft.stp")[1]
        assert (orig.faces, orig.edges, orig.vertices) == (7, 15, 10)
        assert math.isclose(volume(m, loft), volume(back, copy), rel_tol=1e-9)
        assert math.isclose(volume(m, loft), 109.803209, rel_tol=1e-6)
        # text, schema, header
        text, rep = brep.write_step_text(m, loft, schema="AP242", author="me", organization="gbs")
        assert text.splitlines()[4] == "FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }'));"
        assert re.search(r"FILE_NAME\('','[0-9T:-]+',\('me'\),\('gbs'\),'gbs','gbs',''\);", text)
        assert brep.read_step_text(brep.Model(), text)[1].faces == 7
        text, _ = brep.write_step_text(m, loft)
        assert "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }" in text and "PCURVE" in text
        assert "PCURVE" not in brep.write_step_text(m, loft, pcurves=False)[0]
        try:
            brep.write_step_text(m, loft, schema="AP203")
            assert False
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.invalid_file
        try:
            brep.write_step(m, loft, out / "no" / "such" / "folder.stp")
            assert False
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.invalid_file
        for bad in (3, [loft, "x"]):
            try:
                brep.write_step_text(m, bad)
                assert False
            except TypeError:
                pass
        # names: the face name survives, an unnamed shape gets part<n> or product_name
        bm = brep.Model()
        b = brep.read_step(bm, STEP_DIR / "box.stp")[0]
        bm2 = brep.Model()
        b2 = brep.read_step_text(bm2, brep.write_step_text(bm, b)[0])[0]
        assert bm2.name(b2) == "BOX" and [bm2.name(f) for f in brep.explore_faces(bm2, b2)][5] == "TOP"
        um = brep.Model()
        sheet = brep.make_face(um, gbs.Plane([[0, 0, 0], [0, 0, 1], [1, 0, 0]], [0, 1, 0, 1]), 1e-7)
        assert re.findall(r"PRODUCT\('([^']*)'", brep.write_step_text(um, sheet)[0]) == ["part1"]
        assert re.findall(r"PRODUCT\('([^']*)'", brep.write_step_text(um, sheet, product_name="sheet")[0]) == ["sheet"]
        # free edges are skipped and listed
        fa, fb = brep.make_vertex(um, [0, 0, 0]), brep.make_vertex(um, [1, 0, 0])
        free = brep.make_edge(um, fa, fb)
        rep = brep.write_step_text(um, [sheet, free])[1]
        assert rep.skipped == [free] and rep.parts == 1
        # a dead shape
        um.erase(sheet)
        try:
            brep.write_step_text(um, sheet)
            assert False
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.invalid_id
        # units written: the model unit
        im = brep.Model()
        p = brep.read_step(im, STEP_DIR / "plate_inch.stp", target_unit_mm=25.4)[0]
        text = brep.write_step_text(im, p)[0]
        assert "CONVERSION_BASED_UNIT('INCH'" in text
        mm2 = brep.Model()
        p2, rep = brep.read_step_text(mm2, text)
        assert rep.length_unit == "INCH" and rep.length_factor == 25.4
        # degenerate edges are left out: the sphere bounded by its seam
        sm = brep.Model()
        sp = brep.read_step(sm, STEP_DIR / "sphere.stp")[0]
        assert brep.read_step(brep.Model(), STEP_DIR / "sphere.stp")[1].edges == 3
        assert sorted(sm.edge(e).degenerate for e in brep.explore_edges(sm, sp)) == [False, True, True]
        assert (STEP_DIR / "sphere.stp").read_text(encoding="utf-8").count("=EDGE_CURVE(") == 1
        rep = brep.write_step_text(sm, sp)[1]
        assert rep.edges == 1 and rep.vertices == 2
        # approximations
        v = w["v"]
        rep = brep.write_step_text(v, v.ids(T.Face)[0])[1]
        assert (rep.approximated_surfaces, rep.approximated_curves, rep.over_tolerance) == (1, 3, 0)
        assert 1e-6 < rep.max_deviation < 1e-5 and rep.uncertainty == rep.max_deviation
        assert abs(rep.max_deviation - 6.4e-6) < 0.2e-6, rep.max_deviation        # (6.376e-6 here: the fit of an approximation)
        rep = brep.write_step_text(v, v.ids(T.Face)[0], approx_tol=1e-3)[1]
        assert rep.max_deviation <= 1e-3 and rep.over_tolerance == 0
        assert isinstance(brep.read_step_text(brep.Model(), brep.write_step_text(v, v.ids(T.Face)[0])[0])[0], brep.ShellId)
        # assemblies
        a, asm = w["a"], w["asm"]
        rep = brep.write_step_text(a, asm)[1]
        assert (rep.parts, rep.assemblies, rep.occurrences, rep.solids) == (2, 2, 4, 2)
        back = brep.Model()
        broot, brep_ = brep.read_step_text(back, brep.write_step_text(a, asm)[0])
        assert brep_.solids == 3 and back.name(broot) == "ASM"
        assert math.isclose(volume(back, broot), volume(a, asm), rel_tol=1e-9)
        bm = back.compound(broot).shapes
        assert brep.instance(back, bm[0]).part == brep.instance(back, bm[1]).part
        rep = brep.write_step_text(a, asm, flatten=True)[1]
        assert (rep.parts, rep.assemblies, rep.solids) == (1, 0, 3)
        rep = brep.write_step_text(mi, mi.ids(T.Compound)[0])[1]
        assert (rep.parts, rep.assemblies, rep.occurrences, rep.solids) == (2, 1, 2, 2)
        # knots
        k = w["k"]
        kf = k.ids(T.Face)[0]
        text, rep = brep.write_step_text(k, kf, knot_tol=0.0)
        assert "(4,1,1,4),(0.,0.5,0.5000000000001,1.)" in text and rep.knot_cleanup.removed_spans == 0
        text, rep = brep.write_step_text(k, kf)
        kc = rep.knot_cleanup
        assert "(4,2,4),(0.,0.5,1.)" in text
        assert (kc.cleaned_surfaces, kc.cleaned_curves, kc.cleaned_pcurves, kc.removed_spans, kc.kept_spans) == (1, 2, 0, 3, 0)
        # (4.4e-14 here, a few rounding errors: its digits vary with the platform)
        assert 0 < kc.max_deviation < 1e-13, kc.max_deviation
        assert rep.uncertainty == 1e-6
        rb = brep.read_step_text(brep.Model(), text)[1]
        assert rb.faces == 1 and not rb.failed and rb.check.ok()
        # with an uncertainty given, knot_tol is at most its half
        rep = brep.write_step_text(k, kf, uncertainty=1e-3)[1]
        assert rep.uncertainty == 1e-3

        g = iges(out)
        rep = g["report"]
        # a wire through its first vertex starts in the middle of a co-edge: one pcurve more (5)
        # than the co-edges on the cylinder, two composite segments more; nothing lost
        assert (rep.faces, rep.wires, rep.free_edges, rep.approximated_surfaces, rep.approximated_curves) == (
            3, 3, 0, 0, 5)
        assert rep.lost_segments == 0
        assert rep.over_tolerance == 0 and 0 < rep.max_deviation <= 1e-5
        entities = {}
        lines = [x for x in g["path"].read_text(encoding="utf-8").splitlines() if len(x) >= 73 and x[72] == "D"]
        for i in range(0, len(lines), 2):
            entities[int(lines[i][0:8])] = entities.get(int(lines[i][0:8]), 0) + 1
        assert entities == {102: 6, 126: 14, 128: 3, 142: 3, 144: 3}
        # a box: no approximation at all
        bm = brep.Model()
        rep = gbs.IgesWriter().add_brep(bm, brep.read_step(bm, STEP_DIR / "box.stp")[0])
        assert (rep.faces, rep.approximated_curves, rep.approximated_surfaces) == (6, 0, 0)

        o = obj(out)
        assert o["back"] == o["pyramid"] and o["back"].faces[0] == [0, 3, 2, 1]
        assert o["mesh"].faces == [[0, 1, 2]] and o["skipped"] == [("o", 1), ("vn", 1), ("usemtl", 1)]
        assert (out / "pyramid.obj").read_text(encoding="utf-8").startswith("# a pyramid\nv 0 0 0\n")
        try:
            brep.read_obj_text("v 0 0 0\nv 1 0 0\nf 1 2\n")
            assert False
        except brep.ObjError as error:
            assert isinstance(error, ValueError) and error.line == 3 and error.reason == "a face needs 3 vertices or more"
        try:
            brep.write_obj_text(brep.PolygonMesh([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 9]]))
            assert False
        except ValueError:
            pass
        try:
            brep.read_obj(out / "none.obj")
            assert False
        except OSError:
            pass

        # STL in zones: the three zones, closed, joined node to node, the ASCII exact
        t = stl(out)
        zoned, back, mesh = t["zoned"], t["back"], t["mesh"]
        assert [tuple(z) for z in zoned.zones] == [("wall", 0, 1530), ("inlet", 1530, 54), ("outlet", 1584, 54)]
        assert len(zoned.mesh.faces) == len(mesh.triangles) and zoned.mesh.vertices.tolist() == mesh.vertices.tolist()
        rep = back.report
        assert [tuple(z) for z in back.zones] == [tuple(z) for z in zoned.zones]
        assert (rep.binary, rep.facets, rep.degenerate, rep.open_sides, rep.non_manifold, rep.flipped) == (False, 1638, 0, 0, 0, 0)
        assert rep.borders == [(0, 1, 32), (0, 2, 32)]
        # every vertex read back as written, bit for bit; the nodes of an end shared with the wall
        assert sorted(map(tuple, back.mesh.vertices.tolist())) == sorted(map(tuple, mesh.vertices.tolist()))
        nodes = lambda z: {tuple(back.mesh.vertices[v]) for f in back.mesh.faces[z.first:z.first + z.count] for v in f}
        wall, inlet, outlet = back.zones
        assert len(nodes(inlet) & nodes(wall)) == 32 and len(nodes(outlet) & nodes(wall)) == 32
        text = (out / "duct.stl").read_text(encoding="utf-8")
        assert [line for line in text.splitlines() if "solid" in line] == [
            "solid wall", "endsolid wall", "solid inlet", "endsolid inlet", "solid outlet", "endsolid outlet"]
        # binary: 84 + 50 bytes per triangle, nothing dropped; zones by the attribute, named zone<k>
        assert (out / "duct_binary.stl").stat().st_size == 84 + 50 * 1638
        b = brep.read_stl(out / "duct_binary.stl")
        assert [tuple(z) for z in b.zones] == [("", 0, 1638)] and b.report.binary and b.report.open_sides == 0
        assert b.report.attributes == 0
        tagged = t["tagged"]
        assert [z.name for z in tagged.zones] == ["zone0", "zone1", "zone2"] and tagged.report.attributes == 108
        assert brep.read_stl(out / "duct_zones.stl").report.attributes == 108   # counted, not read
        # the thin plate far away: 128 triangles dropped, 74 vertices merged; 0 open sides, 30
        # sides of more than two triangles; the ASCII exact
        assert brep.write_stl_bytes(t["thin"].mesh, name="plate") == (out / "plate.stl").read_bytes()
        assert (out / "plate.stl").stat().st_size == 84 + 50 * (1122 - 128)
        rep = brep.read_stl(out / "plate.stl").report
        assert (rep.facets, rep.open_sides, rep.non_manifold) == (994, 0, 30)
        assert brep.write_stl(t["thin"].mesh, out / "plate_ascii.stl", binary=False) == (0, 0)
        # 5e-4 thick, beyond half the spacing of the floats there: faithful
        q = brep.Model()
        thicker = brep.stl_zones(q, brep.mesh(q, make_box(q, [1e4, 0.0, 0.0], [5e-4, 1.0, 1.0]),
                                              brep.MeshOptions(max_edge=0.1)), default="plate")
        assert brep.write_stl(thicker.mesh, out / "thicker.stl") == (0, 0)
        # faults
        try:
            brep.read_stl_bytes(brep.write_stl_bytes(zoned.mesh)[:-1])
            assert False
        except brep.StlError as error:
            assert isinstance(error, ValueError) and "where the count of 1638 triangles" in error.reason
        try:
            brep.write_stl(zoned.mesh, out / "bad.stl", zones=[("inlet ", 0, 1638)], binary=False)
            assert False
        except ValueError as error:
            assert "blank" in str(error) and not (out / "bad.stl").exists()
        try:
            brep.read_stl(out / "none.stl")
            assert False
        except OSError:
            pass
        latin = brep.read_stl_bytes("solid caf\xe9\nendsolid\n".encode("latin-1"))
        assert latin.zones[0].name == "caf\ufffd"

    # a file written before the elementary surfaces were unbounded: its boxes grown at reading
    o = old_file()
    assert o["written"].count('"box":[-0.2,2.2,0.0,1.0]') == 3     # three planes grown by make_face
    old, slab = o["old"], o["slab"]
    assert brep.check(old, slab).ok()
    grown = [old.face(f).surface.bounds() for f in brep.explore_faces(old, slab)
             if old.face(f).surface.bounds() == [-0.2, 2.2, 0.0, 1.0]]
    assert len(grown) == 2                                       # the bottom and the top
    assert all(old.vertex(v).pnt[2] == 0.0 for v in brep.explore_vertices(old, o["bottom"]))
    assert brep.check(old, o["drilled"]).ok()
    assert abs(volume(old, o["drilled"]) - (2.0 - math.pi * 0.04)) < 1e-7    # the hole cut


def old_file():
    """A file written before make_face grew the box of the planes, read back."""
    sm = brep.Model()
    corners = [brep.make_vertex(sm, q) for q in ([0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0])]
    outline = brep.make_wire(sm, [brep.make_edge(sm, corners[i], corners[(i + 1) % 4]) for i in range(4)])
    floor_ = brep.make_face(sm, gbs.Plane([[0, 0, 0], [0, 0, 1], [1, 0, 0]]), outline)
    brep.make_prism(sm, floor_, [0, 0, 1])
    # the planes as gbs wrote them then: the box [0, 1]^2, smaller than the slab 2 x 1
    written = brep.write_brep_text(sm)
    text = written.replace('"box":[-0.2,2.2,0.0,1.0]', '"box":[0.0,1.0,0.0,1.0]')
    # [brep_old_file]
    old = brep.read_brep_text(text)             # a file whose planes have the box [0, 1]^2
    slab = old.ids(brep.ShapeType.Solid)[0]     # a slab 2 x 1 x 1
    bottom = brep.explore_faces(old, slab)[1]
    print(old.face(bottom).surface.bounds())    # [-0.2, 2.2, 0.0, 1.0]: grown at reading
    frame = [[1.5, 0.5, -0.5], [0, 0, 1], [1, 0, 0]]
    disk = brep.make_face(old, gbs.Plane(frame), brep.make_wire(old, [brep.make_edge(old, gbs.EllipseCurve(0.2, 0.2, frame))]))
    pin = brep.explore_solids(old, brep.make_prism(old, disk, [0, 0, 2]).shape)[0]
    drilled = brep.cut(old, slab, pin).shape    # the hole at x = 1.5 is cut
    # [/brep_old_file]
    return dict(written=written, text=text, old=old, slab=slab, bottom=bottom, drilled=drilled)


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    fine = brep.MeshOptions(deflection=0.002)
    r = reading()
    a = assembly()

    def view(p, vector, zoom=1.2):
        p.view_vector(vector)
        p.reset_camera()
        p.camera.zoom(zoom)

    # the assembly: one color per part, the two instances of BOX alike
    m, asm = a["m"], a["asm"]
    colors = {}
    p = rd.plotter()
    for s in brep.explore_solids(m, asm):
        key = brep.instance(m, s).part
        color = colors.setdefault(key, rd.PALETTE[len(colors) % len(rd.PALETTE)])
        rd.add_shape(p, m, s, color=color, options=fine)
    rd.frame(p, zoom=1.35)
    rd.save(p, out / "dx_assembly.png")

    # the plate read from a file in inches, in a model in millimetres
    p = rd.plotter()
    rd.add_shape(p, r["mm"], r["plate"])
    view(p, (0.0, -0.35, 1.0), 1.3)
    rd.save(p, out / "dx_plate_inch.png")

    # the torus elbow, the seam inserted by the reader in red
    t, elbow = r["t"], r["elbow"]
    p = rd.plotter()
    rd.add_shape(p, t, elbow, options=fine)
    for f in brep.explore_faces(t, elbow):
        for e in seam_edges(t, f):
            p.add_mesh(rd.edge_lines(t, e, seams=True), color="#d62728",
                       line_width=8, render_lines_as_tubes=True)
    view(p, (1.0, -0.3, 0.45), 1.4)
    rd.save(p, out / "dx_torus_elbow.png")

    # partial import: the shell of five faces returned instead of the solid
    p = rd.plotter()
    rd.add_shape(p, r["p"], r["shell"])
    view(p, (1.0, -0.8, 1.4), 0.9)
    rd.save(p, out / "dx_partial.png")

    # round trip: the loft read from OpenCascade's file, and read back from the file gbs wrote
    with tempfile.TemporaryDirectory() as tmp:
        w = writing(pathlib.Path(tmp))
    m, loft, back, copy = w["m"], w["loft"], w["back"], w["copy"]
    (lo, hi) = brep.bounding_box(m, loft)
    shift = 1.4 * (hi[0] - lo[0])
    moved = brep.copy_shape(back, copy, brep.Placement.frame([shift, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]))
    p = rd.plotter()
    rd.add_shape(p, m, loft, options=fine)
    rd.add_shape(p, back, moved, options=fine)
    rd.frame(p)
    rd.save(p, out / "dx_round_trip.png")

    # an approximated face: the surface of revolution
    p = rd.plotter()
    rd.add_shape(p, w["v"], w["v"].ids(brep.ShapeType.Face)[0], options=fine)
    view(p, (1.0, -1.0, 0.45), 1.1)
    rd.save(p, out / "dx_vase.png")

    # the STL file of the duct read back, one color per zone, the triangles drawn; then close to
    # the edge between the inlet and the wall, the nodes the two zones share in yellow
    import numpy as np
    import pyvista as pv

    with tempfile.TemporaryDirectory() as tmp:
        back = stl(pathlib.Path(tmp))["back"]
    points = np.asarray(back.mesh.vertices)
    faces = np.asarray(back.mesh.faces)
    zone = lambda z: pv.PolyData(points, np.hstack([np.full((z.count, 1), 3), faces[z.first:z.first + z.count]]).ravel())
    colors = {"wall": rd.PALETTE[0], "inlet": rd.PALETTE[1], "outlet": rd.PALETTE[2]}
    p = rd.plotter()
    for z in back.zones:
        p.add_mesh(zone(z), color=colors[z.name], show_edges=True, edge_color="#333333", line_width=0.5,
                   label=z.name, **rd.LIGHTING)
    p.add_legend(bcolor="white", size=(0.16, 0.14), face="rectangle")
    view(p, (-1.0, -1.0, 0.8), 1.2)              # from inside the bend: both ends
    rd.save(p, out / "dx_stl_zones.png")

    wall, inlet = back.zones[0], back.zones[1]
    nodes = lambda z: {tuple(points[v]) for f in faces[z.first:z.first + z.count] for v in f}
    shared = np.array(sorted(nodes(inlet) & nodes(wall)))
    c = shared[0]
    size = np.linalg.norm(points.max(0) - points.min(0))
    p = rd.plotter()
    for z in (wall, inlet):
        p.add_mesh(zone(z), color=colors[z.name], show_edges=True, edge_color="black", line_width=1.5, **rd.LIGHTING)
    p.add_points(pv.PolyData(shared), color="#ffd92f", point_size=14, render_points_as_spheres=True)
    p.camera.focal_point = c
    p.camera.position = c + 0.1 * size * np.array([1.0, 0.6, 0.8])
    rd.save(p, out / "dx_stl_edge.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
