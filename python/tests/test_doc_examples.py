"""The examples of the BREP guide (docs/sources/brep/examples) run and give the results their
chapters state: each script checks them in its `verify()`. The figures are not rendered here
(render_all.py does it, off screen)."""
import importlib
import pathlib
import sys

import pytest

EXAMPLES = pathlib.Path(__file__).parents[2] / "docs" / "sources" / "brep" / "examples"


def load(name):
    """The example script `name` of this folder. The geometry guide has scripts of the same names
    (getting_started, concepts, conics, render_all), and its render_all puts its folder first on
    sys.path: this folder is put back first, and a module of one of these names loaded from
    elsewhere is forgotten, so that the scripts and their imports of one another (`from
    getting_started import ...`) are those of the BREP guide."""
    folder = str(EXAMPLES)
    if folder in sys.path:
        sys.path.remove(folder)
    sys.path.insert(0, folder)
    for script in EXAMPLES.glob("*.py"):
        module = sys.modules.get(script.stem)
        if module is not None and pathlib.Path(getattr(module, "__file__", None) or "").parent != EXAMPLES:
            del sys.modules[script.stem]
    module = importlib.import_module(name)
    assert pathlib.Path(module.__file__).parent == EXAMPLES
    return module


render_all = load("render_all")


@pytest.mark.parametrize("name", render_all.CHAPTERS)
def test_chapter_examples(name):
    load(name).verify()


@pytest.mark.parametrize("name", render_all.NEWER)
def test_examples_newer(name):
    """The sections of pull requests merged after the version the pages describe: skipped while the module lacks their behaviour."""
    module = load(name)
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
