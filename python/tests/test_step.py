"""Python bindings of the STEP reader (gbs.brep.read_step)."""
import math
import os
import pathlib

import pytest

import pygbs.gbs as gbs

brep = gbs.brep
STEP_DIR = os.path.join(os.path.dirname(__file__), "..", "..", "tests", "in", "step")


def step_file(name):
    return os.path.join(STEP_DIR, name)


def volume(m, root):
    return sum(brep.signed_volume(m, m.solid(s).outer, 256) for s in brep.explore_solids(m, root))


def test_read_box():
    m = brep.Model()
    root, report = brep.read_step(m, step_file("box.stp"))
    assert isinstance(root, brep.SolidId)
    assert report.solids == 1 and report.faces == 6 and report.edges == 12 and report.vertices == 8
    assert report.check.ok()
    assert not report.failed and not report.unsupported
    assert report.length_unit == "MILLI METRE"
    assert report.file_tolerance == pytest.approx(1e-7)
    assert m.name(root) == "BOX"
    assert m.external_id(root) is not None
    assert volume(m, root) == pytest.approx(24., abs=1e-9)
    assert "solids=1" in repr(report)


def test_units_and_text():
    m = brep.Model()
    root, report = brep.read_step(m, step_file("plate_inch.stp"), target_unit_mm=25.4)
    assert m.unit_scale == 25.4
    assert report.length_unit == "INCH"
    assert report.length_factor == pytest.approx(1.)
    with open(step_file("cylinder.stp")) as f:
        text = f.read()
    m2 = brep.Model()
    root2, report2 = brep.read_step_text(m2, text)
    assert volume(m2, root2) == pytest.approx(math.pi * 25 * 10, abs=0.2)


def test_assembly_and_copies():
    m = brep.Model()
    root, report = brep.read_step(m, step_file("assembly.stp"))
    assert isinstance(root, brep.CompoundId)
    assert m.name(root) == "ASM"
    assert report.solids == 3
    shapes = m.compound(root).shapes
    assert [m.name(s) for s in shapes] == ["BOX", "BOX", "SUB"]
    # a further copy, moved by a placement
    p = brep.Placement.frame([0., 0., 100.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.])
    c = brep.copy_shape(m, shapes[0], p)
    (lo0, _), (lo1, _) = brep.bounding_box(m, shapes[0]), brep.bounding_box(m, c)
    assert lo1[2] - lo0[2] == pytest.approx(100., abs=1e-6)
    assert (p * p.inverse()).is_identity()


def test_partial_strict_and_errors():
    m = brep.Model()
    root, report = brep.read_step(m, step_file("box_unsupported_face.stp"))
    assert isinstance(root, brep.ShellId)
    assert report.unsupported[0].type == "SURFACE_REPLICA"
    assert len(report.failed) == 2
    ms = brep.Model()
    with pytest.raises(brep.BRepError):
        brep.read_step(ms, step_file("box_unsupported_face.stp"), strict=True)
    assert ms.count(brep.ShapeType.Face) == 0
    with pytest.raises(brep.BRepError):
        brep.read_step(ms, step_file("no_such_file.stp"))
    with pytest.raises(brep.BRepError):
        brep.read_step_text(ms, "not a step file")


def test_assembly_provenance():
    m = brep.Model()
    root, report = brep.read_step(m, step_file("assembly.stp"))
    s = m.compound(root).shapes
    i1, i2 = brep.instance(m, s[0]), brep.instance(m, s[1])
    assert i1.part == i2.part
    assert i1.place.apply([0., 0., 0.]) == pytest.approx([10., 0., 0.])
    k = brep.new_part(m)
    brep.set_instance(m, s[2], brep.InstanceOf(k))
    assert brep.instance(m, s[2]).part == k
    brep.set_instance(m, s[2], None)
    assert brep.instance(m, s[2]) is None


def test_write_and_read_back(tmp_path):
    m = brep.Model()
    root, _ = brep.read_step(m, step_file("cylinder.stp"))
    path = str(tmp_path / "cyl.stp")
    report = brep.write_step(m, root, path)
    assert report.parts == 1 and report.solids == 1
    assert report.approximated_surfaces == 0
    m2 = brep.Model()
    root2, r2 = brep.read_step(m2, path)
    assert r2.check.ok()
    assert volume(m2, root2) == pytest.approx(volume(m, root), rel=1e-6)
    text, report = brep.write_step_text(m, [root], schema="AP242", product_name="tube")
    assert "AP242" in text
    m3 = brep.Model()
    root3, r3 = brep.read_step_text(m3, text)
    assert r3.solids == 1


def test_write_assembly_and_errors(tmp_path):
    m = brep.Model()
    root, _ = brep.read_step(m, step_file("assembly.stp"))
    text, report = brep.write_step_text(m, root)
    assert report.assemblies == 2 and report.solids == 2 and report.occurrences == 4
    text, report = brep.write_step_text(m, root, flatten=True)
    assert report.parts == 1 and report.assemblies == 0
    with pytest.raises(brep.BRepError):
        brep.write_step_text(m, root, schema="AP203")
    with pytest.raises(brep.BRepError):
        brep.write_step(m, root, str(tmp_path / "no" / "such" / "dir.stp"))


def test_write_instances_given_at_the_first_level():
    # instances of a part given themselves, not in their assembly: each written at its place (issue #276)
    m = brep.Model()
    root, _ = brep.read_step(m, step_file("assembly.stp"))
    s = m.compound(root).shapes
    boxes = [s[0], s[1]]
    for flatten, parts in ((False, 2), (True, 1)):
        text, report = brep.write_step_text(m, boxes, flatten=flatten)
        assert (report.parts, report.assemblies, report.occurrences, report.solids) == (parts, 0, 0, 2)
        assert not report.skipped
        m2 = brep.Model()
        root2, r2 = brep.read_step_text(m2, text)
        assert r2.check.ok()
        got = sorted(tuple(brep.bounding_box(m2, so)[0]) for so in brep.explore_solids(m2, root2))
        given = sorted(tuple(brep.bounding_box(m, b)[0]) for b in boxes)
        assert len(got) == 2
        for g, e in zip(got, given):
            assert g == pytest.approx(e, abs=1e-6)
        assert volume(m2, root2) == pytest.approx(48., abs=1e-9)

def test_paths_and_iterables(tmp_path):
    # os.PathLike paths were refused (TypeError); shapes may be any iterable
    m = brep.Model()
    root, _ = brep.read_step(m, pathlib.Path(step_file("box.stp")))
    rep = brep.write_step(m, {root}, tmp_path / "box.stp")
    assert rep.solids == 1
    m2 = brep.Model()
    root2, report = brep.read_step(m2, tmp_path / "box.stp")
    assert report.solids == 1
    text, rep = brep.write_step_text(m, (s for s in [root]))
    assert rep.solids == 1
    with pytest.raises(TypeError):
        brep.write_step_text(m, 3)
    with pytest.raises(TypeError):
        brep.write_step_text(m, [root, "x"])
    with pytest.raises(brep.BRepError) as err:
        brep.read_step(brep.Model(), step_file("box.stp"), face_options=brep.MakeFaceOptions(pcurve_degree=0))
    assert err.value.code == brep.BuildErrc.invalid_options


def _split_surface_with_ulp_span():
    # issue #213: a loft knot (0.85 + 0.9 + 0.95) / 3 = 0.9000000000000001 one ulp above the cut at 0.9; the
    # cut is now made at the knot, so the part after it as gbs 0.7.0 gave it is built here: 0.9 x 4, then the knot
    import numpy as np

    k_near = 0.9000000000000001
    poles = [[i / 3.0, j / 5.0, 0.1 * np.sin(i + j)] for j in range(6) for i in range(4)]
    srf = gbs.BSSurface3d(poles, [0, 0, 0, 0, 1, 1, 1, 1], [0, 0, 0, 0, 0.5, k_near, 1, 1, 1, 1], 3, 3)
    assert list(gbs.split_v(srf, 0.9)[1].knotsFlatsV()) == [k_near] * 4 + [1.0] * 4  # no span of an ulp
    srf.insertKnotV(0.9, 3)  # v knots 0 x 4, 0.5, 0.9 x 3, k_near, 1 x 4: 9 rows of 4 poles
    poles_after = list(srf.poles())[4 * 4:]  # the 5 last rows
    return gbs.BSSurface3d(poles_after, [0, 0, 0, 0, 1, 1, 1, 1], [0.9] * 4 + [k_near] + [1.0] * 4, 3, 3)


def test_write_step_knot_tol():
    # the spans shorter than knot_tol are removed from the B-splines written: by default the uncertainty
    m = brep.Model()
    face = brep.make_face(m, _split_surface_with_ulp_span(), 1e-7)
    text, report = brep.write_step_text(m, face, knot_tol=0.0)
    assert report.knot_cleanup.removed_spans == 0
    assert "(4,1,4),(0.9,0.9000000000000001,1.)" in text  # written as it is, each knot apart
    text, report = brep.write_step_text(m, face)
    assert report.knot_cleanup.cleaned_surfaces == 1
    assert report.knot_cleanup.removed_spans >= 1
    assert report.knot_cleanup.max_deviation < 1e-12
    assert "(4,4),(0.9,1.)" in text  # the v knots of the face: 0.9 and 1, multiplicity degree + 1
    m2 = brep.Model()
    root, read = brep.read_step_text(m2, text)
    assert len(read.failed) == 0
    assert len(brep.explore_faces(m2, root)) == 1

    w = gbs.IgesWriter()
    rep = w.add_brep(m, face, "")
    assert rep.knot_cleanup.cleaned_surfaces == 1
    assert gbs.IgesWriter().add_brep(m, face, knot_tol=0.0).knot_cleanup.removed_spans == 0


def test_offset_surface_round_trip():
    # a face on the offset of a B-spline: written as OFFSET_SURFACE of it, read back on an
    # OffsetSurface of the same points
    poles = [[2. * i / 3., j / 3., 0.4 if i in (1, 2) and j in (1, 2) else 0.] for j in range(4) for i in range(4)]
    bump = gbs.BSSurface3d(poles, [0., 0., 0., 0., 2., 2., 2., 2.], [0., 0., 0., 0., 1., 1., 1., 1.], 3, 3)
    off = gbs.OffsetSurface(bump, 0.3)
    m = brep.Model()
    face = brep.make_face(m, off, 1e-7)
    text, report = brep.write_step_text(m, face)
    assert "OFFSET_SURFACE" in text
    assert report.approximated_surfaces == 0
    m2 = brep.Model()
    root, read = brep.read_step_text(m2, text)
    assert read.check.ok()
    assert len(read.failed) == 0
    faces = brep.explore_faces(m2, root)
    assert len(faces) == 1
    back = m2.face(faces[0]).surface
    assert isinstance(back, gbs.OffsetSurface)
    assert back.distance() == pytest.approx(0.3, abs=1e-15)
    for u, v in [(0.3, 0.2), (1.5, 0.8), (2., 1.)]:
        assert back.value(u, v) == pytest.approx(off.value(u, v), abs=1e-12)


def test_keep_refused():
    # the top face of the box on a plane 0.5 above its edges
    with open(step_file("box.stp")) as f:
        text = f.read().replace("#142=CARTESIAN_POINT('',(0.,0.,4.));", "#142=CARTESIAN_POINT('',(0.,0.,4.5));")
    m = brep.Model()
    result = brep.read_step_text(m, text)
    root, report = result                       # the pair, as before
    assert isinstance(result, tuple) and len(result) == 2
    assert report.refused is None
    (face_issue, solid_issue), (face, solid) = report.failed, report.failed_details
    assert len(report.unsupported_details) == len(report.unsupported)
    assert face_issue.type == "ADVANCED_FACE"
    assert face.kept == [] and face.surfaces == []
    assert face.code == brep.BuildErrc.edge_off_surface
    assert solid.kept == [root]                 # the shell returned instead of the solid

    k = brep.Model()
    kroot, kreport = brep.read_step_text(k, text, keep_refused=True)
    assert kroot == root and kreport.faces == report.faces == 5
    assert isinstance(kreport.refused, brep.CompoundId)
    face, solid = kreport.failed_details
    assert list(k.compound(kreport.refused).shapes) == face.kept
    (wire,), (surface,) = face.kept, face.surfaces
    assert isinstance(wire, brep.WireId)
    assert k.name(wire) == "TOP" and k.external_id(wire) == kreport.failed[0].id
    assert face.deviation == pytest.approx(0.5)
    assert isinstance(surface, gbs.Plane)
    assert math.isnan(solid.deviation)
    assert solid.kept == [root]

    # strict: the option has no effect
    with pytest.raises(brep.BRepError):
        brep.read_step_text(brep.Model(), text, strict=True, keep_refused=True)

    # from a path, a file read whole
    _, whole = brep.read_step(brep.Model(), step_file("box.stp"), keep_refused=True)
    assert whole.refused is None and not whole.failed
