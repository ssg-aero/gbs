"""The examples of the BREP guide (docs/sources/brep/examples) run and give the results their
chapters state: each script checks them in its `verify()`. The figures are not rendered here
(render_all.py does it, off screen)."""
import importlib
import pathlib
import sys

import pytest

EXAMPLES = pathlib.Path(__file__).parents[2] / "docs" / "sources" / "brep" / "examples"
sys.path.insert(0, str(EXAMPLES))

import render_all  # noqa: E402


@pytest.mark.parametrize("name", render_all.CHAPTERS)
def test_chapter_examples(name):
    importlib.import_module(name).verify()
