# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
# import os
# import sys
# sys.path.insert(0, os.path.abspath('.'))
import subprocess, os

read_the_docs_build = os.environ.get('READTHEDOCS', None) == 'True'

if read_the_docs_build:
    # the Doxyfile is in this folder and writes xml/ next to it, where breathe reads it
    subprocess.call('doxygen Doxyfile', shell=True, cwd=os.path.dirname(os.path.abspath(__file__)))

# -- Project information -----------------------------------------------------

project = 'GBS'
copyright = '2020, SSG AERO S.A.S.'
author = 'Sébastien Raymond'

# Single source of truth: the project() VERSION of the top-level CMakeLists.txt
import re
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'CMakeLists.txt')) as f:
    release = re.search(r'project\(gbs\s+VERSION\s+([0-9.]+)', f.read()).group(1)
version = '.'.join(release.split('.')[:2])


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    'breathe',
    "sphinx.ext.intersphinx",
    "sphinx.ext.autodoc",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "myst_parser",
]

# MyST Markdown pages (the BREP guide), next to the reStructuredText ones
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
myst_enable_extensions = ["colon_fence", "deflist", "dollarmath"]
myst_heading_anchors = 3
# the Python reference: types and functions named without their module (pygbs.gbs.brep)
add_module_names = False
python_use_unqualified_type_names = True
# Breathe Configuration
breathe_projects = {
    "GBS":"../docs/xml/",
    }
breathe_default_project = 'GBS'
# every doxygenfile declares its namespaces (gbs, gbs::brep...) again: a duplicate by design
suppress_warnings = ["duplicate_declaration.cpp"]
# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'html', 'xml',
                    # the design notes (in French) are sources of the documentation, linked on
                    # GitHub, not pages of it
                    'sources/design/**']


# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
# html_theme = 'alabaster'
html_theme = "piccolo_theme"
html_theme_options = {
    "source_url": "https://github.com/ssg-aero/gbs",
}

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']

html_css_files = ["custom.css"]


def _escape_pybind11_docstrings(app, what, name, obj, options, lines):
    """pybind11 writes the signatures of an overloaded function in its docstring: the `*` that
    marks its keyword-only arguments would open an emphasis in reStructuredText. So would a norm
    written between bars, `|x|`, open a substitution."""
    for i, line in enumerate(lines):
        line = line.replace(", *, ", ", \\*, ")
        lines[i] = re.sub(r"\|(\S[^|\s]*)\|", r"\\|\1\\|", line)


def setup(app):
    app.connect("autodoc-process-docstring", _escape_pybind11_docstrings)
