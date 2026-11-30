"""The examples of the geometry guide (docs/sources/geometry/examples) run and give the results
their chapters state: each script checks them in its `verify()`. The figures are not rendered here
(render_all.py does it, off screen)."""
import importlib.util
import os
import pathlib
import sys

import pytest

EXAMPLES = pathlib.Path(__file__).parents[2] / "docs" / "sources" / "geometry" / "examples"

# the chapters whose examples themselves draw: they need PyVista and Plotly, and an OpenGL context
DRAWING = {"plotting"}


def load(name):
    """The example script `name`, loaded by its path: the BREP guide has scripts of the same names
    (getting_started, render_all), so that neither folder is put on sys.path."""
    spec = importlib.util.spec_from_file_location(f"doc_geometry_{name}", EXAMPLES / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("name", load("render_all").CHAPTERS)
def test_chapter_examples(name):
    if name in DRAWING:
        # the Windows runners of the CI have no OpenGL context (see test_notebooks.py)
        if sys.platform == "win32" and os.environ.get("CI"):
            pytest.skip("no OpenGL context on the Windows runners of the CI")
        pytest.importorskip("pyvista")
        pytest.importorskip("plotly")
    load(name).verify()


def test_python_reference_is_current():
    """docs/sources/geometry/reference/python.md lists every public name of pygbs.gbs and of
    pygbs.gbs.intersect, by theme (geometry_themes.py), and is the page make_geometry_reference.py
    writes: a binding added, renamed or removed shows here."""
    reference = EXAMPLES.parent / "reference"
    sys.path.insert(0, str(reference))
    import make_geometry_reference

    assert (reference / "python.md").read_text(encoding="utf-8") == make_geometry_reference.page()
