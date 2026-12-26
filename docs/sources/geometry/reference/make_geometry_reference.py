"""Writes `python.md`, the Python reference of the geometry: the names of `geometry_themes.THEMES`,
documented by autodoc from the docstrings of pygbs. Checks that every public name of pygbs.gbs and
of pygbs.gbs.intersect is listed once, here or in the reference of the BREP kernel.

    python make_geometry_reference.py
"""
from __future__ import annotations

import importlib.util
import inspect
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pygbs.gbs as gbs  # noqa: E402
from geometry_themes import IN_BREP, MODULES, THEMES  # noqa: E402

INTRO = """# Python reference

The API of the geometry in Python, by theme, in the order of the guide. Names without a module
are in `pygbs.gbs`, imported as `gbs` in the examples (`import pygbs.gbs as gbs`); the
intersections are in `pygbs.gbs.intersect`. The text comes from the docstrings of the bindings:
many of the older functions have a signature and no text, and the chapter of the guide named under
each title says what they do.

Classes and functions exist once per dimension, with the suffix `1d`, `2d` or `3d`, or as one
function overloaded on its arguments. Everything is in double precision. The C++ API has the same
functions ([C++ reference](cpp.md)); what exists in C++ only is listed at the end of each chapter
of the guide and in [Using the C++ API](../guide/16_cpp.md).

Some names double others ([Known limits](../limits.md)): `extention_to_point` and
`extention_to_curve` beside `extended_to_point` and `extended_to_curve`, `build_derivate` beside
`derivative_curve`, `loftbs` beside `loft`. `join` on two curves checks that they meet only when
given a tolerance (`tol`); `join_curves` always does.
"""

BREP = """
## Documented with the BREP kernel

These names of `pygbs.gbs` are in the
[Python reference of the BREP kernel](../../brep/reference/python.md), with the operations that use
them: {names}. So is everything in `pygbs.gbs.brep`.
"""

PLOT = """
## Plotting modules

The modules of `pygbs.render`, written in Python, see [the chapter of the guide](../guide/15_plotting.md).
Each needs its plotting library: `pygbs.render.pyvista` needs PyVista, `pygbs.render.plotly` needs
Plotly, and `pygbs.render.vtk` the rendering module of gbs, which the package `gbs` installs and,
from the next version, `gbs-base` (not on conda-forge yet) does not. `pygbs.vistaplot`, `pygbs.plotlyplot` and `pygbs.vtkplot` are the same modules
under their former names. `pygbs.render.vtk` also gives the functions of the section above.
`pygbs.render` itself loads no engine: its `surface_grid` discretizes a surface with gbs alone.

```{eval-rst}
"""


def resolve(name):
    if name.startswith("intersect."):
        return f"pygbs.gbs.{name}", getattr(gbs.intersect, name[10:])
    return f"pygbs.gbs.{name}", getattr(gbs, name)


def directive(name):
    full, obj = resolve(name)
    if inspect.isclass(obj) and issubclass(obj, BaseException):
        return f".. autoexception:: {full}\n"
    if inspect.isclass(obj):
        return f".. autoclass:: {full}\n   :members:\n   :undoc-members:\n"
    return f".. autofunction:: {full}\n"


def brep_names():
    """The names of pygbs.gbs listed in the Python reference of the BREP kernel."""
    path = HERE.parents[1] / "brep" / "reference" / "python_themes.py"
    spec = importlib.util.spec_from_file_location("brep_python_themes", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return {n[4:] for _, _, names in module.THEMES for n in names if n.startswith("gbs.")}


def page():
    """The text of python.md; raises AssertionError when geometry_themes.py misses a name of
    pygbs.gbs or of pygbs.gbs.intersect, or lists one twice."""
    listed = [n for _, _, names in THEMES for n in names]
    duplicates = {n for n in listed + IN_BREP if (listed + IN_BREP).count(n) > 1}
    assert not duplicates, duplicates
    assert set(IN_BREP) == brep_names(), set(IN_BREP) ^ brep_names()
    public = {n for n in dir(gbs) if not n.startswith("_")} - {"brep", "intersect"}
    public |= {f"intersect.{n}" for n in dir(gbs.intersect) if not n.startswith("_")}
    missing = public - set(listed) - set(IN_BREP)
    assert not missing, f"names of pygbs.gbs missing from geometry_themes.py: {sorted(missing)}"
    for n in listed:
        resolve(n)  # every name exists
    parts = [INTRO]
    for title, chapter, names in THEMES:
        parts.append(f"\n## {title}\n\nSee [{'the page on concepts' if chapter.startswith('concepts') else 'the chapter of the guide'}](../{chapter}.md).\n\n```{{eval-rst}}\n")
        parts.append("\n".join(directive(n) for n in names))
        parts.append("```\n")
    parts.append(PLOT)
    parts.append("\n".join(f".. automodule:: {m}\n   :members:\n   :undoc-members:\n" for m, _ in MODULES))
    parts.append("```\n")
    parts.append(BREP.format(names=", ".join(f"`{n}`" for n in IN_BREP)))
    return "".join(parts)


def main():
    (HERE / "python.md").write_text(page(), encoding="utf-8")
    print(f"written {HERE / 'python.md'}")


if __name__ == "__main__":
    main()
