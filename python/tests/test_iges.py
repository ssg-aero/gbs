"""Python bindings of the IGES reader (gbs.read_iges, gbs.read_iges_text)."""
import math
import os

import pytest

import pygbs.gbs as gbs

IGES_DIR = os.path.join(os.path.dirname(__file__), "..", "..", "tests", "in", "iges")


def iges_file(name):
    return os.path.join(IGES_DIR, name)


def by_label(items, label):
    return next(i for i in items if i.source.label == label)


def test_read_curves():
    r = gbs.read_iges(iges_file("nurbs_curves.igs"))
    assert len(r.curves) == 4
    assert r.report.curves == 4
    assert not r.report.failed and not r.report.unsupported
    assert r.report.length_unit == "MM"
    assert r.report.global_section.file_name == "nurbs_curves.igs"
    bezier = by_label(r.curves, "BEZIER").curve
    assert isinstance(bezier, gbs.BSCurve3d)
    qc = by_label(r.curves, "QCIRCLE").curve
    assert isinstance(qc, gbs.BSCurveRational3d)
    for t in (0., 0.3, 0.7, 1.):
        assert math.dist(qc.value(t), (0., 0., 0.)) == pytest.approx(2., abs=1e-12)
    assert by_label(r.curves, "UNIFORM").curve.bounds() == [3., 4.]
    assert "curves=4" in repr(r.report)
    assert "QCIRCLE" in repr(by_label(r.curves, "QCIRCLE"))


def test_trimmed_surface():
    r = gbs.read_iges(iges_file("trimmed.igs"))
    assert len(r.trimmed_surfaces) == 2
    face = by_label(r.trimmed_surfaces, "FACE")
    assert face.parameter_space_exact
    assert len(face.outer.model_space) == 4 and len(face.outer.parameter_space) == 4
    assert len(face.holes) == 1 and len(face.holes[0].model_space) == 3
    uv = face.outer.parameter_space[1].value(1.)
    assert face.surface.value(uv[0], uv[1]) == pytest.approx(face.outer.model_space[1].value(1.), abs=1e-12)
    assert by_label(r.trimmed_surfaces, "NATURAL").outer is None


def test_units_points_and_text():
    r = gbs.read_iges(iges_file("units_inch.igs"))
    assert r.report.length_factor == 25.4
    assert r.points[0].point == pytest.approx([25.4, 25.4, 25.4])
    inch = gbs.read_iges(iges_file("units_inch.igs"), target_unit_mm=25.4)
    assert inch.points[0].point == pytest.approx([1., 1., 1.])
    with open(iges_file("revolution_tabcyl.igs")) as f:
        t = gbs.read_iges_text(f.read())
    assert len(t.surfaces) == 2
    assert isinstance(t.surfaces[0].surface, gbs.BSSurfaceRational3d)


def test_unsupported_and_strict():
    r = gbs.read_iges(iges_file("unsupported.igs"))
    assert [i.type for i in r.report.unsupported] == [186, 308, 999]
    assert r.report.ignored == {314: 1, 402: 1, 406: 1}
    assert len(r.points) == 1
    gbs.read_iges(iges_file("unsupported.igs"), strict=True)  # unsupported types are not fatal


def test_errors():
    with pytest.raises(gbs.IgesReadError, match="cannot open"):
        gbs.read_iges(iges_file("no_such_file.igs"))
    with pytest.raises(RuntimeError):
        gbs.read_iges_text("not an IGES file")


def test_round_trip_of_the_writer(tmp_path):
    c = gbs.BSCurve3d([[0., 0., 0.], [1., 2., 0.], [3., 1., 1.]], [0., 0., 0., 1., 1., 1.], 2)
    w = gbs.IgesWriter()
    w.add_geometry(c, "CRV")
    path = str(tmp_path / "crv.igs")
    w.write(path)
    r = gbs.read_iges(path)
    crv = by_label(r.curves, "CRV").curve
    for t in (0., 0.5, 1.):
        assert crv.value(t) == pytest.approx(c.value(t), abs=1e-9)
