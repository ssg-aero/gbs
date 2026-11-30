"""Renders the figure of the C++ chapter of the geometry guide from what its examples compute.

    python cpp_figures.py --exe <build>/tests/tests_doc_geometry_examples

The test executable of the C++ examples (`cpp/*.cpp`) is run with the environment variable
GBS_DOC_FIGURES set to a temporary folder: it writes there the triangulation of
`cpp/mesh_and_files.cpp`, which is drawn here. Not part of `render_all.py`, which needs no
compiled example.
"""
from __future__ import annotations

import argparse
import os
import pathlib
import subprocess
import sys
import tempfile

import numpy as np


def read_triangulation(path):
    """The points and the triangles written by the C++ example."""
    with open(path) as f:
        n_points, n_triangles = map(int, f.readline().split())
        points = np.array([list(map(float, f.readline().split())) for _ in range(n_points)])
        triangles = np.array([list(map(int, f.readline().split())) for _ in range(n_triangles)])
    return points, triangles


def render(exe, out=None):
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    with tempfile.TemporaryDirectory() as folder:
        subprocess.run([str(exe)], check=True, env={**os.environ, "GBS_DOC_FIGURES": folder}, stdout=subprocess.DEVNULL)
        points, triangles = read_triangulation(pathlib.Path(folder) / "delaunay.txt")

    fig, ax = rd.figure(size=(1000, 800))
    ax.triplot(points[:, 0], points[:, 1], triangles, color="#2b5a7d", lw=0.8)
    ax.plot(points[:, 0], points[:, 1], "o", color=rd.POINT, ms=3)
    # the two constrained boundaries: the first 24 and the next 12 points
    for start, count in ((0, 24), (24, 12)):
        loop = np.vstack([points[start:start + count], points[start]])
        ax.plot(loop[:, 0], loop[:, 1], color=rd.CURVE, lw=2.2)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, rd.images(out) / "cx_delaunay.png")
    return len(points), len(triangles)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--exe", required=True, help="the test executable tests_doc_geometry_examples")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    render(args.exe, args.out)


if __name__ == "__main__":
    main()
