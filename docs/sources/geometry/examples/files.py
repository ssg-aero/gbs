"""Files: the examples of the chapter `docs/sources/geometry/guide/14_files.md`.

    python files.py            # runs the examples and checks their results

Curves and surfaces written as JSON and read back, pickled, written to IGES; a curve fitted to
the points of a text file. The chapter has no figure.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import pickle
import tempfile

import pygbs.gbs as gbs


def shapes():
    """A curve, a rational curve and two surfaces to exchange."""
    curve = gbs.BSCurve3d([[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 2.0, 1.0], [4.0, 0.0, 1.0]],
                          [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3)
    arc = gbs.build_circle_arc(1.0, 0.0, 1.0)
    surface = gbs.BSSurface3d([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 1.0]],
                              [0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0], 1, 1)
    cylinder = gbs.build_cylinder(1.0, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], 0.0, 2.0)
    return curve, arc, surface, cylinder


# [from_json]
def from_json(text):
    """The B-spline curve or surface that a JSON description of gbs gives."""
    data = json.loads(text)
    kind = gbs.entity_type(data.pop("type")).name       # "BSCurve", "BSSurfaceRational"...
    dim = data.pop("dim")
    # the other fields are the arguments of the constructor, by their names
    return getattr(gbs, f"{kind}{dim}d")(**data)
# [/from_json]


def as_json():
    """Curves and surfaces to JSON and back."""
    curve, arc, surface, cylinder = shapes()
    # [json]
    text = repr(curve)
    # {"type":125,"degree":3,"dim":3,"knots":[0.0,1.0],"mults":[4,4],"poles":[[0.0,0.0,0.0],...]}
    again = from_json(text)
    # [/json]
    return {name: (shape, from_json(repr(shape)))
            for name, shape in (("curve", curve), ("arc", arc), ("surface", surface), ("cylinder", cylinder))}, text, again


def as_pickle():
    """Curves and surfaces through pickle."""
    curve, arc, surface, cylinder = shapes()
    # [pickle]
    copy = pickle.loads(pickle.dumps(surface))
    # [/pickle]
    return surface, copy, [(s, pickle.loads(pickle.dumps(s))) for s in (curve, arc, cylinder)]


def to_iges(folder: pathlib.Path):
    """Curves and surfaces written to an IGES file."""
    curve, arc, surface, cylinder = shapes()
    # [iges]
    writer = gbs.IgesWriter()
    writer.add_geometry(curve, "guide")         # a name for the entity
    writer.add_geometry(arc, "arc")
    writer.add_geometry(surface, "patch")
    writer.add_geometry(cylinder, "cylinder")
    writer.write(str(folder / "shapes.igs"))
    # [/iges]
    return folder / "shapes.igs"


def from_points(folder: pathlib.Path):
    """A curve fitted to the points of a text file."""
    # [points]
    # one point per line, its coordinates separated by a space
    lines = [f"{0.1 * k} {math.sin(0.1 * k)}" for k in range(60)]
    (folder / "points.dat").write_text("\n".join(lines), encoding="utf-8")

    curve = gbs.bscurve2d_approx_from_points(str(folder / "points.dat"), 3)     # degree 3
    # [/points]
    return curve


def verify():
    """Runs the chapter and checks every result it states."""
    pairs, text, again = as_json()
    data = json.loads(text)
    assert data["type"] == 125 and data["dim"] == 3 and data["degree"] == 3
    assert data["knots"] == [0.0, 1.0] and data["mults"] == [4, 4] and len(data["poles"]) == 4
    # the round trip is exact: the same poles, knots and weights, to the last bit
    for name, (shape, back) in pairs.items():
        assert type(back) is type(shape), name
        assert back.poles() == shape.poles(), name
        if hasattr(shape, "knotsFlats"):
            assert back.knotsFlats() == shape.knotsFlats()
        else:
            assert back.knotsFlatsU() == shape.knotsFlatsU() and back.knotsFlatsV() == shape.knotsFlatsV()
    # a rational curve is written with its poles and its weights apart
    arc_data = json.loads(repr(pairs["arc"][0]))
    assert arc_data["type"] == 126 and len(arc_data["poles"][0]) == 3 and len(arc_data["weights"]) == 3
    assert json.loads(repr(pairs["cylinder"][0]))["type"] == 128
    # what has no JSON description
    assert repr(gbs.Plane()).startswith("<pygbs.gbs.Plane object")

    surface, copy, others = as_pickle()
    assert copy.poles() == surface.poles() and copy.knotsFlatsU() == surface.knotsFlatsU()
    for shape, back in others:
        assert back.poles() == shape.poles()

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        folder = pathlib.Path(tmp)
        path = to_iges(folder)
        content = path.read_text(encoding="utf-8")
        assert content.count("\n") > 20 and "126" in content and "128" in content

        curve = from_points(folder)
        assert isinstance(curve, gbs.BSCurve2d) and curve.degree() == 3
        worst = max(gbs.extrema_curve_point(curve, [0.1 * k, math.sin(0.1 * k)], 1e-10)[1] for k in range(60))
        assert worst < 1e-3
        try:
            gbs.bscurve2d_approx_from_points(str(folder / "missing.dat"), 3)
        except RuntimeError:
            pass
        else:
            raise AssertionError("a missing file must raise")


def render(out=None):
    """The chapter has no figure."""


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="accepted for uniformity: the chapter has no figure")
    parser.add_argument("--out", help="unused")
    parser.parse_args()
    verify()
    print("files: all checks passed")


if __name__ == "__main__":
    main()
