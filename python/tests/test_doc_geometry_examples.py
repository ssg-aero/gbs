"""The examples of the geometry guide (docs/sources/geometry/examples) run and give the results
their chapters state: each script checks them in its `verify()`. The figures are not rendered here
(render_all.py does it, off screen)."""
import importlib.util
import pathlib

import pytest

EXAMPLES = pathlib.Path(__file__).parents[2] / "docs" / "sources" / "geometry" / "examples"


def load(name):
    """The example script `name`, loaded by its path: the BREP guide has scripts of the same names
    (getting_started, render_all), so that neither folder is put on sys.path."""
    spec = importlib.util.spec_from_file_location(f"doc_geometry_{name}", EXAMPLES / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("name", load("render_all").CHAPTERS)
def test_chapter_examples(name):
    load(name).verify()
