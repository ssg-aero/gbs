"""Rendering of the figures of the geometry guide: PyVista off screen for the curves and surfaces
in space, Matplotlib for the plane plots; white background, pictures of 1200 x 800 reduced to 256
colors so that they stay small enough to be committed (the conventions of the BREP guide,
`docs/sources/brep/examples/_render.py`).
"""
from __future__ import annotations

import pathlib

import numpy as np

IMAGES = pathlib.Path(__file__).resolve().parent.parent / "images"
SIZE = (1200, 800)

CURVE = "#d1495b"      # a curve
POLYGON = "#555555"    # a control polygon, a control net
POINT = "#1b4965"      # data points
SURFACE = "#8fbcd4"    # a surface
ISO = "#2b5a7d"        # its isoparametric curves
ACCENT = "#edae49"     # what the figure points at
PALETTE = [CURVE, "#00798c", ACCENT, "#30638e", "#6a4c93", "#3a7d44"]

LIGHTING = dict(ambient=0.3, diffuse=0.7, specular=0.15, specular_power=20)


def images(out=None) -> pathlib.Path:
    """The folder of the figures: `out`, or `docs/sources/geometry/images`."""
    return pathlib.Path(out) if out else IMAGES


def curve_points(curve, n=200, bounds=None):
    """`n` + 1 points of `curve`, evenly spaced in its parameter, as an (n + 1, 3) array (a plane
    curve is laid in z = 0)."""
    u1, u2 = bounds if bounds else curve.bounds()
    pts = np.array([curve.value(u1 + (u2 - u1) * k / n) for k in range(n + 1)], dtype=float)
    return to3d(pts)


def to3d(pts):
    """Points of the plane or of space as an (n, 3) array."""
    pts = np.atleast_2d(np.asarray(pts, dtype=float))
    if pts.shape[1] == 2:
        pts = np.column_stack([pts, np.zeros(len(pts))])
    return pts


def polyline(pts):
    import pyvista as pv

    pts = to3d(pts)
    return pv.PolyData(pts, lines=np.hstack([[len(pts)], np.arange(len(pts))]))


def plotter(size=SIZE):
    """An off-screen plotter on a white background."""
    import pyvista as pv
    from vtkmodules.vtkRenderingCore import vtkMapper

    # curves drawn on a surface lie on it: without an offset of the polygons, VTK hides them in
    # places
    vtkMapper.SetResolveCoincidentTopologyToPolygonOffset()
    vtkMapper.SetResolveCoincidentTopologyPolygonOffsetParameters(2.0, 8.0)
    p = pv.Plotter(off_screen=True, window_size=size)
    p.set_background("white")
    return p


def add_curve(p, curve, color=CURVE, width=5, n=200, bounds=None):
    """Adds `curve` to the plotter `p` as a line."""
    p.add_mesh(polyline(curve_points(curve, n, bounds)), color=color, line_width=width, lighting=False)


def add_polygon(p, poles, color=POLYGON, width=2, size=11):
    """Adds a control polygon: its sides and its poles."""
    pts = to3d(poles)
    p.add_mesh(polyline(pts), color=color, line_width=width, lighting=False)
    add_points(p, pts, color=color, size=size)


def add_points(p, pts, color=POINT, size=16):
    """Adds points, drawn as discs of `size` pixels."""
    import pyvista as pv

    p.add_mesh(pv.PolyData(to3d(pts)), color=color, point_size=size, render_points_as_spheres=True, lighting=False)


def surface_grid(surface, nu=60, nv=60, bounds=None):
    """`surface` sampled on a grid of its parameters, as a PyVista structured grid with the unit
    normals of the grid at its points."""
    import pyvista as pv

    u1, u2, v1, v2 = bounds if bounds else surface.bounds()
    us, vs = np.linspace(u1, u2, nu + 1), np.linspace(v1, v2, nv + 1)
    pts = np.array([[surface.value(u, v) for u in us] for v in vs], dtype=float)
    grid = pv.StructuredGrid(pts[:, :, 0], pts[:, :, 1], pts[:, :, 2])
    return grid.extract_surface(algorithm="dataset_surface").compute_normals(auto_orient_normals=False, split_vertices=False)


def add_surface(p, surface, color=SURFACE, opacity=1.0, iso=(6, 6), nu=60, nv=60, bounds=None):
    """Adds `surface` to the plotter `p`, with iso[0] + 1 curves of constant u and iso[1] + 1
    curves of constant v (none when `iso` is None)."""
    p.add_mesh(surface_grid(surface, nu, nv, bounds), color=color, opacity=opacity, smooth_shading=True, **LIGHTING)
    if iso:
        u1, u2, v1, v2 = bounds if bounds else surface.bounds()
        for u in np.linspace(u1, u2, iso[0] + 1):
            p.add_mesh(polyline([surface.value(u, v) for v in np.linspace(v1, v2, nv + 1)]), color=ISO, line_width=1.5, lighting=False)
        for v in np.linspace(v1, v2, iso[1] + 1):
            p.add_mesh(polyline([surface.value(u, v) for u in np.linspace(u1, u2, nu + 1)]), color=ISO, line_width=1.5, lighting=False)


def frame(p, view="iso", zoom=1.2):
    """Sets the camera: "iso", "xy" (seen from +z), "xz" (seen from -y) or a view vector."""
    if view == "iso":
        p.view_isometric()
    elif view == "xy":
        p.view_xy()
        p.enable_parallel_projection()
    elif view == "xz":
        p.view_xz()
        p.enable_parallel_projection()
    else:
        p.view_vector(view, viewup=(0.0, 0.0, 1.0))
    p.reset_camera()
    p.camera.zoom(zoom)


def quantize(path):
    """Reduces the PNG at `path` to 256 colors, in place."""
    from PIL import Image

    path = pathlib.Path(path)
    with Image.open(path) as image:
        small = image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    small.save(path, optimize=True)
    print(f"written {path} ({path.stat().st_size // 1024} kB)", flush=True)


def save(p, path):
    """Writes the picture of the plotter `p` to `path` and closes `p`."""
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    p.enable_depth_peeling(number_of_peels=16, occlusion_ratio=0.0)
    p.screenshot(str(path))
    p.close()
    quantize(path)


def figure(size=SIZE):
    """A Matplotlib figure of `size` pixels, drawn without a display; returns (figure, axes)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(size[0] / 150, size[1] / 150), dpi=150)
    ax.spines[["top", "right"]].set_visible(False)
    return fig, ax


def save_figure(fig, path):
    """Writes the Matplotlib figure `fig` to `path` and closes it."""
    import matplotlib.pyplot as plt

    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    quantize(path)
