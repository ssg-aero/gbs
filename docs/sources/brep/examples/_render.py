"""Rendering of the figures of the BREP guide: PyVista off screen, one color per face, the edges
of the BREP in black (not the seams of the periodic surfaces), white background; the PNG images
are reduced to 256 colors so that they stay small enough to be committed.

The helpers that draw a shape are those of the gallery (`docs/sources/examples/gbs_examples.py`).
"""
from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "examples"))

import gbs_examples as ex  # noqa: E402

edge_lines = ex.edge_lines
face_polydata = ex.face_polydata
PALETTE = ex.PALETTE

IMAGES = pathlib.Path(__file__).resolve().parent.parent / "images"
SIZE = (1200, 800)


# lighter than the defaults of PyVista, so that the faces turned away from the light keep their color
LIGHTING = dict(ambient=0.3, diffuse=0.7, specular=0.15, specular_power=20)


def add_shape(plotter, m, shape, opacity=1.0, color=None, edges=True, options=None, seams=False):
    """Adds `shape` to `plotter`: one color per face (or `color`), its edges as black lines (the
    seams of the periodic surfaces too when `seams`); returns its mesh."""
    import numpy as np

    poly, mesh = face_polydata(m, shape, options)
    if poly is not None:
        if color is None:
            rgb = np.array([[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in PALETTE], dtype=np.uint8)
            poly.cell_data["rgb"] = rgb[poly.cell_data["face"] % len(PALETTE)]
            plotter.add_mesh(poly, scalars="rgb", rgb=True, opacity=opacity, smooth_shading=True, **LIGHTING)
        else:
            plotter.add_mesh(poly, color=color, opacity=opacity, smooth_shading=True, **LIGHTING)
    if edges:
        lines = edge_lines(m, shape, seams=seams)
        if lines is not None:
            plotter.add_mesh(lines, color="#222222", line_width=2)
    return mesh


def add_mesh_triangles(plotter, m, shape, options=None):
    """Adds the triangles of the mesh of `shape`, flat shaded, their sides drawn."""
    poly, mesh = face_polydata(m, shape, options)
    plotter.add_mesh(poly, color="#a6cee3", show_edges=True, edge_color="#2b5a7d", line_width=0.6, smooth_shading=False, **LIGHTING)
    return mesh


def frame(plotter, zoom=1.2):
    """Isometric view, the shape filling the picture."""
    plotter.view_isometric()
    plotter.reset_camera()
    plotter.camera.zoom(zoom)


def plotter(size=SIZE):
    """An off-screen plotter on a white background."""
    import pyvista as pv

    p = pv.Plotter(off_screen=True, window_size=size)
    p.set_background("white")
    p.enable_anti_aliasing("ssaa")
    return p


def save(p, path):
    """Writes the picture of `p` to `path` (PNG reduced to 256 colors) and closes `p`."""
    from PIL import Image

    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    p.screenshot(str(path))
    p.close()
    with Image.open(path) as image:
        small = image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    small.save(path, optimize=True)
    print(f"written {path} ({path.stat().st_size // 1024} kB)", flush=True)
