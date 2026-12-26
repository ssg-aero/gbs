"""pygbs with and without its rendering module (pygbs._render, VTK): what is imported, the messages,
the former names.

Each check runs in an interpreter of its own: conftest.py loads pyvista and replaces gbs.plot_curves,
which would falsify what is imported and what the names are. The child gets the sys.path of this
process, so that it imports the pygbs under test (an older pygbs may be installed in the
environment), and checks it does. The absence of a module is simulated by a finder that refuses it
(`blocked`), so that the checks without the rendering module also run where it is installed.
"""
import importlib.util
import os
import subprocess
import sys
import textwrap

import pygbs
import pytest

from pygbs.render import VTK_NAMES

try:
    from pygbs.render import _load_vtk

    _load_vtk()
    HAS_RENDER = True
except ImportError:
    HAS_RENDER = False

HAS_PLOTLY = importlib.util.find_spec("plotly") is not None
HAS_PYVISTA = importlib.util.find_spec("pyvista") is not None
HAS_IPYWIDGETS = importlib.util.find_spec("ipywidgets") is not None

HEAVY = ("vtkmodules", "pyvista", "plotly", "ipywidgets", "pygbs._render", "pygbs.bsCurveEditor")

_PRELUDE = '''
import sys
class _Blocker:
    def __init__(self, names):
        self.names = names
    def find_spec(self, name, path=None, target=None):
        if any(name == n or name.startswith(n + ".") for n in self.names):
            raise ModuleNotFoundError(f"No module named {{name!r}} (blocked by the test)", name=name)
        return None
sys.meta_path.insert(0, _Blocker({blocked!r}))
import pygbs
assert pygbs.__file__ == {pygbs_file!r}, pygbs.__file__
'''


def run(code, blocked=()):
    """Runs code in a new interpreter with the sys.path of this one, the modules `blocked` refused."""
    prelude = _PRELUDE.format(blocked=tuple(blocked), pygbs_file=pygbs.__file__)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path), PYVISTA_OFF_SCREEN="true")
    # a timeout: a plot that opens a window by mistake must fail, not hang
    out = subprocess.run([sys.executable, "-c", prelude + textwrap.dedent(code)],
                         capture_output=True, text=True, env=env, timeout=300)
    assert out.returncode == 0, out.stdout + out.stderr
    return out.stdout


def test_import_is_light():
    # neither VTK, nor pyvista, plotly, ipywidgets, nor the rendering module, with or without it
    run(f"""
        import pygbs.gbs, pygbs.render
        loaded = [m for m in {HEAVY!r} if m in sys.modules]
        assert not loaded, loaded
        """)


def test_render_names_without_render():
    # pygbs._render refused: the names exist, and raise when called the ImportError that names the
    # package gbs and pygbs.render.plotly; `import *` and dir have them
    run(f"""
        import pygbs.gbs as gbs
        names = {VTK_NAMES!r}
        for n in names:
            assert hasattr(gbs, n), n
            assert n in dir(gbs), n
            f = getattr(gbs, n)
            assert callable(f) and f.__name__ == n
            try:
                f()
            except ImportError as e:
                message = str(e)
            else:
                raise AssertionError(n + " did not raise")
            assert "package gbs" in message and "gbs-base" in message, message
            assert "pygbs.render.plotly" in message, message
        assert getattr(gbs, "plot_curves") is gbs.plot_curves
        from pygbs.gbs import plot_curves
        ns = {{}}
        exec("from pygbs.gbs import *", ns)
        assert all(n in ns for n in names) and "BSCurve3d" in ns
        for module in ("pygbs.render.vtk", "pygbs.vtkplot"):
            try:
                __import__(module)
            except ImportError as e:
                assert "gbs-base" in str(e), str(e)
            else:
                raise AssertionError(module)
        assert "vtkmodules" not in sys.modules
        """, blocked=("pygbs._render",))


@pytest.mark.skipif(not HAS_RENDER, reason="needs the rendering module")
def test_render_names_with_render():
    # the functions of pybind11 themselves (doc, signatures, overloads), VTK loaded at the first use
    out = run(f"""
        import pygbs.gbs as gbs
        names = {VTK_NAMES!r}
        assert all(n in dir(gbs) for n in names)
        assert "vtkmodules" not in sys.modules and "pygbs._render" not in sys.modules
        import pygbs.render.vtk as vtk
        import pygbs._render as _render
        for n in names:
            f = getattr(gbs, n)
            assert f is getattr(vtk, n) is getattr(_render, n), n
            assert f.__doc__ and f.__doc__ == getattr(_render, n).__doc__
        from pygbs.gbs import plot_curves
        assert plot_curves is vtk.plot_curves
        ns = {{}}
        exec("from pygbs.gbs import *", ns)
        assert all(ns[n] is getattr(vtk, n) for n in names)
        # a name replaced in pygbs.render.vtk is replaced for pygbs.gbs too
        vtk.plot_curves = len
        assert gbs.plot_curves is len
        crv = gbs.BSCurve3d([[0., 0., 0.], [1., 1., 0.]], [0., 1.], [2, 2], 1)
        print(type(gbs.make_actor(crv)).__name__)
        print(gbs.make_actor.__doc__.count("make_actor("))
        """)
    actor, overloads = out.split()
    assert actor.endswith("Actor")
    assert int(overloads) >= 7


@pytest.mark.skipif(not HAS_RENDER, reason="needs the rendering module, to be broken")
def test_broken_render():
    # pygbs._render there but VTK not loadable: not the message of gbs-base, and the original error
    run(f"""
        import pygbs.gbs as gbs
        try:
            gbs.plot_curves([])
        except ImportError as e:
            message = str(e)
        else:
            raise AssertionError("no ImportError")
        assert "cannot be loaded" in message and "blocked by the test" in message, message
        assert "gbs-base" not in message, message
        """, blocked=("vtkmodules",))


@pytest.mark.skipif(not HAS_PLOTLY, reason="needs plotly")
def test_plotly_without_vtk():
    # pygbs.render.plotly plots a 2D curve, VTK and pyvista refused
    run("""
        import pygbs.gbs as gbs
        import pygbs.render.plotly as p
        crv = gbs.BSCurve2d([[0., 0.], [1., 1.], [2., 0.]], [0., 1.], [3, 3], 2)
        fig = p.plot_bs_curve_2d(crv)
        assert len(fig.data) >= 1
        import pygbs.plotlyplot
        assert pygbs.plotlyplot is p
        assert "vtkmodules" not in sys.modules and "pygbs._render" not in sys.modules
        """, blocked=("vtkmodules", "pyvista", "pygbs._render"))


def test_missing_engines():
    # plotly and pyvista refused: messages that say what to install
    run("""
        for module, words in (("pygbs.render.plotly", ("plotly",)), ("pygbs.plotlyplot", ("plotly",)),
                              ("pygbs.render.pyvista", ("pyvista", "package gbs")),
                              ("pygbs.vistaplot", ("pyvista", "package gbs"))):
            try:
                __import__(module)
            except ImportError as e:
                assert all(w in str(e) for w in words), (module, str(e))
            else:
                raise AssertionError(module)
        """, blocked=("plotly", "pyvista"))


def test_former_names():
    # the former modules are the modules of pygbs.render, the same objects
    run(f"""
        import pygbs.render
        pairs = []
        if {HAS_PLOTLY!r}:
            pairs.append(("plotlyplot", "plotly"))
        if {HAS_RENDER!r}:
            pairs.append(("vtkplot", "vtk"))
            if {HAS_PYVISTA!r}:
                pairs.append(("vistaplot", "pyvista"))
        import importlib
        for old, new in pairs:
            former = importlib.import_module("pygbs." + old)
            module = importlib.import_module("pygbs.render." + new)
            assert former is module and getattr(pygbs, old) is module, old
            exec(f"from pygbs import {{old}} as f", globals())
            assert f is module
            # a name replaced under the former name is replaced under the new one
            former.replaced_by_the_test = 1
            assert module.replaced_by_the_test == 1
        print(len(pairs))
        """)


def test_curve_editor_on_demand():
    # BsCurveEditor (ipywidgets) is imported at its first use, not with pygbs
    run(f"""
        assert "pygbs.bsCurveEditor" not in sys.modules and "ipywidgets" not in sys.modules
        assert ("BsCurveEditor" in dir(pygbs)) == {HAS_IPYWIDGETS!r}
        if {HAS_IPYWIDGETS!r}:
            from pygbs import BsCurveEditor
            assert BsCurveEditor is pygbs.BsCurveEditor
            assert BsCurveEditor.__module__ == "pygbs.bsCurveEditor"
        """)


def test_import_star_without_ipywidgets():
    # `from pygbs import *` gives BsCurveEditor only where ipywidgets is installed (not in gbs-base)
    run("""
        ns = {}
        exec("from pygbs import *", ns)
        assert "gbs" in ns and "BsCurveEditor" not in ns and "bsCurveEditor" not in ns
        assert "BsCurveEditor" not in dir(pygbs)
        assert "ipywidgets" not in sys.modules
        """, blocked=("ipywidgets",))
    if HAS_IPYWIDGETS:
        run("""
            assert "BsCurveEditor" in pygbs.__all__ and "bsCurveEditor" in pygbs.__all__
            """)


def test_render_failure_remembered():
    # without the rendering module, the import of pygbs.render.vtk is tried at the first rendering
    # name only; the function given still tries it when called
    run(f"""
        import importlib
        import pygbs.gbs as gbs
        first = gbs.make_actor
        tried = []
        real = importlib.import_module
        importlib.import_module = lambda name, *a: tried.append(name) or real(name, *a)
        assert gbs.make_actor is first
        for n in {VTK_NAMES!r}:
            getattr(gbs, n)
        assert tried == [], tried
        try:
            first()
        except ImportError:
            pass
        assert tried == ["pygbs.render.vtk"], tried
        """, blocked=("pygbs._render",))
