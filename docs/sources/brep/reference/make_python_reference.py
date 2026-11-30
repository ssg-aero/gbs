"""Writes `python.md`, the Python reference of the BREP kernel: the names of `python_themes.THEMES`,
documented by autodoc from the docstrings of pygbs. Checks that every public name of gbs.brep is
listed once.

    python make_python_reference.py
"""
from __future__ import annotations

import inspect
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pygbs.gbs as gbs  # noqa: E402
from python_themes import THEMES  # noqa: E402

INTRO = """# Python reference

The API of the BREP kernel in Python, by theme, in the order of the guide. Names without a module
are in `pygbs.gbs.brep`, imported as `brep` in the examples (`brep = gbs.brep`); the others are in
`pygbs.gbs`. The text comes from the docstrings of the bindings.

Functions that build or change shapes raise `BRepError` when they fail, with a `BuildErrc` code
(see [Invariants and errors](../concepts/invariants_and_errors.md)). The C++ API has the same
functions ([C++ reference](cpp.md)); the few names that differ are listed in
[Using the C++ API](../guide/12_cpp.md).
"""


def resolve(name):
    if name.startswith("gbs."):
        return f"pygbs.gbs.{name[4:]}", getattr(gbs, name[4:])
    return f"pygbs.gbs.brep.{name}", getattr(gbs.brep, name)


def directive(name):
    full, obj = resolve(name)
    if inspect.isclass(obj) and issubclass(obj, BaseException):
        return f".. autoexception:: {full}\n"
    if inspect.isclass(obj):
        return f".. autoclass:: {full}\n   :members:\n   :undoc-members:\n"
    return f".. autofunction:: {full}\n"


def page():
    """The text of python.md; raises AssertionError when python_themes.py misses a name of gbs.brep
    or lists one twice."""
    listed = [n for _, _, names in THEMES for n in names]
    duplicates = {n for n in listed if listed.count(n) > 1}
    assert not duplicates, duplicates
    public = {n for n in dir(gbs.brep) if not n.startswith("_")}
    missing = public - set(listed)
    assert not missing, f"names of gbs.brep missing from python_themes.py: {sorted(missing)}"
    for n in listed:
        resolve(n)  # every name exists
    parts = [INTRO]
    for title, chapter, names in THEMES:
        parts.append(f"\n## {title}\n\nSee [the chapter of the guide](../{chapter}.md).\n\n```{{eval-rst}}\n")
        parts.append("\n".join(directive(n) for n in names))
        parts.append("```\n")
    return "".join(parts)


def main():
    (HERE / "python.md").write_text(page(), encoding="utf-8")
    print(f"written {HERE / 'python.md'}")


if __name__ == "__main__":
    main()
