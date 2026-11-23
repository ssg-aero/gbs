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



def seam_edges(m, shape):
    """The seams of `shape`: the edges that one face runs twice, once in each sense, where its
    periodic surface closes on itself. (The gallery also hides the edges between two faces on the
    same surface; the guide draws them, since a split or a boolean without unification makes them
    real edges of the BREP.)"""
    seams = set()
    for f in ex.brep.explore_faces(m, shape):
        seen = set()
        for w in m.face(f).wires:
            for ce in m.wire(w).coedges:
                (seams if ce.edge.index in seen else seen).add(ce.edge.index)
    return seams


def edge_lines(m, shape, samples=48, seams=False):
    """The edges of `shape` as a PyVista polyline set, without the degenerate edges of the poles and
    apexes, and without the seams unless `seams`."""
    import numpy as np
    import pyvista as pv

    hidden = set() if seams else seam_edges(m, shape)
    points, lines = [], []
    for e in ex.brep.explore_edges(m, shape):
        ed = m.edge(e)
        if ed.degenerate or ed.curve is None or e.index in hidden:
            continue
        start = len(points)
        for k in range(samples + 1):
            points.append(np.asarray(ed.curve.value(ed.u1 + (ed.u2 - ed.u1) * k / samples)))
        lines.append([samples + 1, *range(start, start + samples + 1)])
    if not points:
        return None
    return pv.PolyData(np.array(points), lines=np.hstack(lines))


def face_polydata(m, shape, options=None):
    """The mesh of `shape` as PyVista polydata (three points per triangle, a `face` cell array),
    its exact normals at the corners (`Mesh.normals`) set as the active normals; returns
    (polydata, mesh). Draw it with `**SHADE`."""
    poly, mesh = ex.face_polydata(m, shape, options)
    if poly is not None:
        poly.point_data.active_normals = mesh.normals
    return poly, mesh
PALETTE = ex.PALETTE

IMAGES = pathlib.Path(__file__).resolve().parent.parent / "images"
SIZE = (1200, 800)


# lighter than the defaults of PyVista, so that the faces turned away from the light keep their color
LIGHTING = dict(ambient=0.3, diffuse=0.7, specular=0.15, specular_power=20)
# shading by the exact normals of the mesh. smooth_shading=True would make PyVista compute its own
# normals, and since no two triangles share a point, each corner would get the normal of its
# triangle: a faceted picture
SHADE = dict(smooth_shading=False, interpolation="phong")


def add_shape(plotter, m, shape, opacity=1.0, color=None, edges=True, options=None, seams=False):
    """Adds `shape` to `plotter`: one color per face (or `color`), its edges as black lines (the
    seams of the periodic surfaces too when `seams`); returns its mesh."""
    import numpy as np

    poly, mesh = face_polydata(m, shape, options)
    if poly is not None:
        if color is None:
            rgb = np.array([[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in PALETTE], dtype=np.uint8)
            poly.cell_data["rgb"] = rgb[poly.cell_data["face"] % len(PALETTE)]
            plotter.add_mesh(poly, scalars="rgb", rgb=True, opacity=opacity, **SHADE, **LIGHTING)
        else:
            plotter.add_mesh(poly, color=color, opacity=opacity, **SHADE, **LIGHTING)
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

    from vtkmodules.vtkRenderingCore import vtkMapper

    # the edges lie on the faces: without an offset of the polygons, VTK hides them where the faces
    # meet tangentially (a fillet and its faces, the zones of a revolution)
    vtkMapper.SetResolveCoincidentTopologyToPolygonOffset()
    vtkMapper.SetResolveCoincidentTopologyPolygonOffsetParameters(2.0, 8.0)
    p = pv.Plotter(off_screen=True, window_size=size)
    p.set_background("white")
    # anti-aliased by the multisampling of the render window (8 samples by default): the
    # supersampling of VTK (enable_anti_aliasing("ssaa")) replaces its render passes and disables
    # the depth peeling of the translucent faces (see save)
    return p


def save(p, path):
    """Writes the picture of `p` to `path` (PNG reduced to 256 colors) and closes `p`."""
    from PIL import Image

    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    # transparency independent of the order of the triangles (depth peeling): without it,
    # translucent faces are blended in the order of their triangles and show blotches
    p.enable_depth_peeling(number_of_peels=16, occlusion_ratio=0.0)
    p.screenshot(str(path))
    p.close()
    with Image.open(path) as image:
        small = image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    small.save(path, optimize=True)
    print(f"written {path} ({path.stat().st_size // 1024} kB)", flush=True)
