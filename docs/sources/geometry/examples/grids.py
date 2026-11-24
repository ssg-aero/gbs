"""Structured meshes: the examples of the chapter `docs/sources/geometry/guide/13_meshing.md`.

    python grids.py            # runs the examples and checks their results
    python grids.py --render   # also renders the figures of the chapter

A channel bounded by four curves is meshed by transfinite interpolation, with an inner curve
held, then smoothed; a surface is meshed along its isoparametric curves.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs

# True when the pygbs module loaded has the corrections made after the documented version (the
# defects of docs/sources/geometry/limits.md): the checks below then expect the corrected results
FIXED = gbs.rotate([1.0, 0.0], 0.0) is not None

CHORD = gbs.KnotsCalcMode.CHORD_LENGTH
N_ACROSS, N_ALONG = 13, 31


def channel():
    """The four sides of a channel with a bump on its floor."""
    # [channel]
    floor = gbs.interpolate_cn([[0.0, 0.0], [1.0, 0.0], [1.5, 0.35], [2.0, 0.0], [3.0, 0.0]], 3, CHORD)
    roof = gbs.interpolate_cn([[0.0, 1.0], [1.0, 1.05], [2.0, 1.2], [3.0, 1.2]], 3, CHORD)
    # the inlet and the outlet join the ends of the floor and of the roof
    inlet = gbs.BSCurve2d([floor.begin(), roof.begin()], [0.0, 0.0, 1.0, 1.0], 1)
    outlet = gbs.BSCurve2d([floor.end(), roof.end()], [0.0, 0.0, 1.0, 1.0], 1)
    # [/channel]
    return floor, roof, inlet, outlet


def as_grid(points, n_fast, n_slow):
    """The list of points of a mesh as an array [slow index][fast index][coordinate]."""
    return np.array(points).reshape(n_slow, n_fast, -1)


def transfinite():
    """The mesh of the channel between its four sides."""
    floor, roof, inlet, outlet = channel()
    # [tfi]
    # the curves across, then the curves along; 13 points across, 31 along
    points, n_across, n_along, _, _ = gbs.tfi_mesh([inlet, outlet], [floor, roof], N_ACROSS, N_ALONG, 1e-6)
    len(points)                         # 403 = 13 x 31
    # the point number k across and i along is points[k + n_across * i]
    grid = np.array(points).reshape(n_along, n_across, 2)      # grid[i][k]
    # [/tfi]
    return points, n_across, n_along, grid


def with_inner_curve():
    """The same with a curve inside that the mesh must follow."""
    floor, roof, inlet, outlet = channel()
    # [inner]
    # from 40 % of the inlet to 40 % of the outlet, over the bump
    middle = gbs.interpolate_cn([inlet.value(0.4), [1.5, 0.62], outlet.value(0.4)], 2, CHORD)
    points, n_across, n_along, parts, _ = gbs.tfi_mesh([inlet, outlet], [floor, middle, roof],
                                                       N_ACROSS, N_ALONG, 1e-6)
    parts                               # [6, 8]: points across below and above the middle curve
    # [/inner]
    return middle, points, n_across, n_along, parts


def smoothed():
    """The first mesh, smoothed."""
    points, n_across, n_along, grid = transfinite()
    # [smooth]
    # the inner points of the whole grid, up to 2000 sweeps, until no point moves by more than 1e-9
    relaxed = gbs.elliptic_structured_smoothing(points, n_across, 0, n_along - 1, 0, n_across - 1, 2000, 1e-9)
    # [/smooth]
    return points, relaxed, n_across, n_along


def skewness(grid):
    """The mean and the largest cosine of the angle between the two families of grid lines."""
    values = []
    for i in range(1, grid.shape[0] - 1):
        for k in range(1, grid.shape[1] - 1):
            a, b = grid[i + 1, k] - grid[i - 1, k], grid[i, k + 1] - grid[i, k - 1]
            values.append(abs(float(np.dot(a, b))) / float(np.linalg.norm(a) * np.linalg.norm(b)))
    return sum(values) / len(values), max(values)


def smallest_cell(grid):
    """The smallest signed area of the corner triangles of the cells: positive if no cell is folded."""
    smallest = math.inf
    for i in range(grid.shape[0] - 1):
        for k in range(grid.shape[1] - 1):
            a, b = grid[i + 1, k] - grid[i, k], grid[i, k + 1] - grid[i, k]
            smallest = min(smallest, float(a[0] * b[1] - a[1] * b[0]))
    return smallest


def on_a_surface():
    """A surface meshed along its isoparametric curves."""
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
    surface = gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)
    # [surface]
    stations = [0.0, 0.25, 0.5, 0.75, 1.0]      # the curves u = constant and v = constant that are held
    points, n_fast, n_slow, _, _ = gbs.tfi_mesh(surface, stations, stations, 21, 11)
    # between the curves held the points are near the surface, not on it: put each on it
    on_surface = [surface.value(*gbs.extrema_surf_pnt(surface, p, 1e-9)[:2]) for p in points]
    # [/surface]
    return surface, points, on_surface, n_fast, n_slow


def verify():
    """Runs the chapter and checks every result it states."""
    floor, roof, inlet, outlet = channel()
    points, n_across, n_along, grid = transfinite()
    assert (n_across, n_along, len(points)) == (N_ACROSS, N_ALONG, N_ACROSS * N_ALONG)
    assert points[3 + n_across * 7] == list(grid[7, 3])

    def off(curve, pts):
        return max(gbs.extrema_curve_point(curve, list(p), 1e-10)[1] for p in pts)

    # the four sides of the grid are on the four curves
    assert off(inlet, grid[0]) < 1e-12 and off(outlet, grid[-1]) < 1e-12
    assert off(floor, grid[:, 0]) < 1e-12 and off(roof, grid[:, -1]) < 1e-12
    # the points are evenly spaced in arc length along each side
    steps = [float(np.linalg.norm(grid[i + 1, 0] - grid[i, 0])) for i in range(n_along - 1)]
    assert max(steps) / min(steps) < 1.02
    assert smallest_cell(grid) > 0.0

    middle, points2, n1, n2, parts = with_inner_curve()
    assert parts == [6, 8] and (n1, n2) == (13, 31)
    grid2 = as_grid(points2, n1, n2)
    assert off(middle, grid2[:, parts[0] - 1]) < 1e-12 and smallest_cell(grid2) > 0.0

    points, relaxed, n_across, n_along = smoothed()
    before, after = as_grid(points, n_across, n_along), as_grid(relaxed, n_across, n_along)
    # the sides do not move, the inside does
    for side in (np.s_[0], np.s_[-1], np.s_[:, 0], np.s_[:, -1]):
        assert np.array_equal(before[side], after[side])
    assert np.abs(after - before).max() > 0.1
    assert smallest_cell(after) > 0.0
    mean_before, worst_before = skewness(before)
    mean_after, worst_after = skewness(after)
    assert abs(mean_before - 0.288) < 5e-3 and abs(mean_after - 0.152) < 5e-3
    assert worst_after < worst_before
    # one more sweep moves nothing: the smoothing has converged
    again = gbs.elliptic_structured_smoothing(relaxed, n_across, 0, n_along - 1, 0, n_across - 1, 1, 0.0)
    assert np.abs(np.array(again) - np.array(relaxed)).max() < 1e-8

    surface, points, on_surface, n_fast, n_slow = on_a_surface()
    assert len(points) == n_fast * n_slow

    def gap(pts):
        return max(gbs.extrema_surf_pnt(surface, p, 1e-9)[2] for p in pts)

    assert 1e-4 < gap(points) < 2e-3 and gap(on_surface) < 1e-9
    # project_points: the list is copied on its way to C++, and stays as it was. The documented
    # version returns nothing; with the corrections, the points on the surface
    before = [list(p) for p in points]
    projected = gbs.project_points(surface, before, 1e-9)
    assert before == [list(p) for p in points]
    if FIXED:
        assert len(projected) == len(points) and gap(projected) < 1e-9
        assert max(math.dist(p, q) for p, q in zip(projected, on_surface)) < 1e-9
    else:
        assert projected is None
    # with the four sides only, the mesh is much farther from the surface
    rough = gbs.tfi_mesh(surface, [0.0, 1.0], [0.0, 1.0], 21, 11)[0]
    assert gap(rough) > 5e-2


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd
    import matplotlib.pyplot as plt

    folder = rd.images(out)
    floor, roof, inlet, outlet = channel()

    def draw_grid(ax, grid, color="#2b5a7d", lw=0.7):
        for i in range(grid.shape[0]):
            ax.plot(grid[i, :, 0], grid[i, :, 1], color=color, lw=lw)
        for k in range(grid.shape[1]):
            ax.plot(grid[:, k, 0], grid[:, k, 1], color=color, lw=lw)

    def draw_sides(ax, extra=()):
        for c in (floor, roof, inlet, outlet, *extra):
            xy = rd.curve_points(c, 200)
            ax.plot(xy[:, 0], xy[:, 1], color=rd.CURVE, lw=2.2)
        ax.set_aspect("equal")
        ax.axis("off")

    # the transfinite mesh
    points, n_across, n_along, grid = transfinite()
    fig, ax = rd.figure(size=(1200, 520))
    draw_grid(ax, grid)
    draw_sides(ax)
    rd.save_figure(fig, folder / "gr_tfi.png")

    # with the inner curve
    middle, points2, n1, n2, parts = with_inner_curve()
    fig, ax = rd.figure(size=(1200, 520))
    draw_grid(ax, as_grid(points2, n1, n2))
    draw_sides(ax, extra=(middle,))
    rd.save_figure(fig, folder / "gr_inner.png")

    # before and after smoothing
    points, relaxed, n_across, n_along = smoothed()
    fig, axes = plt.subplots(2, 1, figsize=(8, 6.2), dpi=150)
    for ax, pts, title in ((axes[0], points, "transfinite interpolation"), (axes[1], relaxed, "smoothed")):
        draw_grid(ax, as_grid(pts, n_across, n_along))
        draw_sides(ax)
        ax.set_title(title, fontsize=10)
    rd.save_figure(fig, folder / "gr_smooth.png")

    # the mesh of a surface
    surface, points, on_surface, n_fast, n_slow = on_a_surface()
    grid3 = as_grid(on_surface, n_fast, n_slow)
    p = rd.plotter()
    rd.add_surface(p, surface, iso=None)
    for i in range(grid3.shape[0]):
        p.add_mesh(rd.polyline(grid3[i]), color="#1b3a57", line_width=1.5, lighting=False)
    for k in range(grid3.shape[1]):
        p.add_mesh(rd.polyline(grid3[:, k]), color="#1b3a57", line_width=1.5, lighting=False)
    rd.frame(p, view=(0.55, -1.0, 0.75), zoom=1.2)
    rd.save(p, folder / "gr_surface.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("grids: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
