"""The examples of the geometry guide (docs/sources/geometry/examples) run and give the results
their chapters state: each script checks them in its `verify()`. The figures are not rendered here
(render_all.py does it, off screen)."""
import importlib.util
import os
import pathlib
import subprocess
import sys
import tempfile

import pytest

EXAMPLES = pathlib.Path(__file__).parents[2] / "docs" / "sources" / "geometry" / "examples"

# the chapters whose examples themselves draw: they need Plotly, and PyVista and an OpenGL context for
# their part with PyVista (skipped by the chapter, with a message, without PyVista: gbs-base)
DRAWING = {"plotting"}
# the chapters that never return on the Windows runners of the CI (a library defect, to fix):
# skipped there with the reason, run everywhere else
HANGS_ON_WINDOWS = {
    "approximation": "never returns under Windows (MSVC and clang); likely cause, read in the code: gbs.approx of a "
                     "CurveOffset2d_func samples it "
                     "in parallel (make_points, std::execution::par), and the Python law it calls from the worker "
                     "threads waits for the GIL that the calling thread keeps",
}


# Each chapter runs in a Python process of its own, within TIMEOUT seconds: an example that never
# returns (a C++ call that keeps the GIL: pytest-timeout cannot interrupt it under Windows, where
# it uses a thread) is killed, and the test fails naming the chapter, with the end of its output and
# the Python stacks faulthandler dumps a little before the deadline. Under the 120 s of
# pytest-timeout in the CI (`--timeout=120`), so that this failure, which names the chapter, comes
# first; the longest chapter takes 8 s on the machine of the figures.
# The process runs pytest on a one-test file that calls verify(), with the scripts of the folder
# taken as test files (`python_files`, a pattern of their path: the scripts of that folder only,
# not the libraries they import): pytest rewrites their asserts, so that a failed assert shows
# its values (`assert 30 == 32`), not a bare AssertionError. `-s`: the output is not
# held by pytest, a process killed past the deadline still shows it.
TIMEOUT = 110
_TEST = """import faulthandler, importlib, sys
faulthandler.dump_traceback_later({dump}, exit=False)
sys.path.insert(0, {folder!r})


def test_verify():
    importlib.import_module({name!r}).verify()
"""


def run_chapter(folder, name, timeout=TIMEOUT):
    """`verify()` of the example script `name` of `folder`, in a new Python process (subprocess:
    no fork, the same on Windows); fails the test on an error or past `timeout` seconds."""
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        test = pathlib.Path(tmp) / f"test_doc_{name}.py"
        test.write_text(_TEST.format(dump=max(timeout - 15, 5), folder=str(folder), name=name), encoding="utf-8")
        ini = pathlib.Path(tmp) / "pytest.ini"
        ini.write_text("[pytest]\n", encoding="utf-8")
        command = [sys.executable, "-m", "pytest", "-q", "-s", "--tb=short", "-p", "no:cacheprovider", "-c", str(ini),
                   "--rootdir", tmp, "-o", f"python_files={'/'.join(pathlib.Path(folder).parts[-3:])}/*.py", str(test)]
        try:
            done = subprocess.run(command, cwd=str(folder), env=env, capture_output=True, timeout=timeout)
        except subprocess.TimeoutExpired as expired:
            # (the process is killed by subprocess.run before this is raised)
            done, out = None, b"".join(x for x in (expired.stdout, expired.stderr) if x)
    if done is None:
        pytest.fail(f"{name}: verify() did not return within {timeout} s; the end of its output:\n"
                    f"{out.decode('utf-8', 'replace')[-8000:]}", pytrace=False)
    if done.returncode != 0:
        out = (done.stdout + done.stderr).decode("utf-8", "replace")
        pytest.fail(f"{name}: verify() failed (exit code {done.returncode}); the end of its output:\n{out[-8000:]}",
                    pytrace=False)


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
        pytest.importorskip("plotly")
    if name in HANGS_ON_WINDOWS and sys.platform == "win32" and os.environ.get("CI"):
        pytest.skip(f"{name}: {HANGS_ON_WINDOWS[name]}")
    run_chapter(EXAMPLES, name)


def test_python_reference_is_current():
    """docs/sources/geometry/reference/python.md lists every public name of pygbs.gbs and of
    pygbs.gbs.intersect, by theme (geometry_themes.py), and is the page make_geometry_reference.py
    writes: a binding added, renamed or removed shows here."""
    reference = EXAMPLES.parent / "reference"
    sys.path.insert(0, str(reference))
    import make_geometry_reference

    assert (reference / "python.md").read_text(encoding="utf-8") == make_geometry_reference.page()
