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


@pytest.mark.parametrize("name", render_all.NEWER)
def test_examples_newer(name):
    """The sections of pull requests merged after the version the pages describe: skipped while the module lacks their behaviour."""
    module = importlib.import_module(name)
    if not module.available():
        pytest.skip(f"{name}: the module loaded lacks its pull request")
    module.verify()


def test_python_reference_is_current():
    """docs/sources/brep/reference/python.md lists every public name of gbs.brep, by theme
    (python_themes.py), and is the page make_python_reference.py writes: a binding added, renamed
    or removed shows here."""
    sys.path.insert(0, str(EXAMPLES.parent / "reference"))
    import make_python_reference

    assert (EXAMPLES.parent / "reference" / "python.md").read_text() == make_python_reference.page()
