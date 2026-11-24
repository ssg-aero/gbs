# Meshing

gbs builds two kinds of meshes from curves and surfaces:

- **structured grids** of a patch bounded by curves, by transfinite interpolation, with a
  smoother. This chapter shows them, in Python;
- **constrained Delaunay triangulations** of a domain of the plane, in C++ only.

The triangle meshes of solids, built on the second, belong to the BREP kernel:
[Meshing shapes](../../brep/guide/10_meshing.md).

```{image} ../images/gr_smooth.png
:alt: A channel with a wavy floor meshed by a structured grid, twice: by transfinite interpolation, with grid lines that lean, and after smoothing, with lines that cross closer to a right angle
```

Every line of code below comes from the script
[`grids.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/grids.py),
which the tests run.

## A patch between four curves

```{literalinclude} ../examples/grids.py
:start-after: "# [channel]"
:end-before: "# [/channel]"
:dedent: 4
```

```{literalinclude} ../examples/grids.py
:start-after: "# [tfi]"
:end-before: "# [/tfi]"
:dedent: 4
```

`gbs.tfi_mesh(curves_1, curves_2, n_1, n_2, tol)` meshes the patch between two families of
curves that cross: here the inlet and the outlet, then the floor and the roof.

- `n_1` is the number of points along each curve of the first family, `n_2` along each curve of
  the second.
- `tol` is the distance within which the curves of one family must meet those of the other; a
  `ValueError` is raised otherwise.
- The result is a tuple: the list of points, the two numbers of points, and two lists described
  below.
- The points are in one list, the points along the first family running fastest: the point of
  rank k along the inlet and i along the floor is at `k + n_1 * i`.

The points are evenly spaced in arc length along each of the four sides, and the sides of the grid
lie on the curves exactly. Inside, each point is blended from the four sides: this is the
transfinite interpolation. Nothing in it prevents grid lines from crossing; on a patch whose sides
are far from parallel, check the cells.

All the curves of a family must have the same bounds.

The same function takes curves of space.

## Holding curves inside the patch

```{literalinclude} ../examples/grids.py
:start-after: "# [inner]"
:end-before: "# [/inner]"
:dedent: 4
```

```{image} ../images/gr_inner.png
:alt: The channel with a third curve running from the inlet to the outlet between the floor and the roof; a grid line follows it
```

A family can have more than two curves: those between the first and the last are held by the mesh,
a grid line following each. The points of the other direction are shared out between the gaps in
proportion to their lengths: the fourth value returned gives the number of points across each
gap, 6 below the middle curve and 8 above, the point on the curve being counted in both.

The inner curve must cross the curves of the other family, as the sides do.

## Smoothing

```{literalinclude} ../examples/grids.py
:start-after: "# [smooth]"
:end-before: "# [/smooth]"
:dedent: 4
```

`elliptic_structured_smoothing(points, n_fast, i1, i2, j1, j2, n_it, tol)` relaxes the inner
points of a grid of the plane so that its lines spread evenly and cross closer to a right angle.

- `n_fast` is the number of points along the fast index of the list, 13 here.
- `i1, i2, j1, j2` bound the block to smooth, in the slow index then in the fast one. The points
  on the sides of the block do not move.
- It sweeps until no point moves by more than `tol` (the sum of the moves along x and y), or
  `n_it` times.
- It returns the new list of points.

On the channel, the mean cosine of the angle between the two families of lines falls from 0.29 to
0.15, and no cell folds.

It is for grids of the plane. It has no control of the spacing: it pulls the points away from the
concave sides, so that a grid refined next to a wall loses its refinement.

## A surface

```{literalinclude} ../examples/grids.py
:start-after: "# [surface]"
:end-before: "# [/surface]"
:dedent: 4
```

```{image} ../images/gr_surface.png
:alt: A wavy surface covered by a structured grid of 21 by 11 points
```

Given a surface, `tfi_mesh(surface, u_stations, v_stations, n_u, n_v)` takes its curves of
constant u and of constant v at the stations given as the two families.

The transfinite interpolation blends these curves in space: between them, the points are near the
surface, not on it. With the four sides only they are up to 0.065 away on this surface; with five
stations each way, 1.3e-3. The example puts each point back on the surface by a closest-point
search ([Closest points](10_closest_points.md)).

:::{note} Fixed after this version
In this version, `gbs.project_points(surface, points)`, meant for this, does nothing in Python:
the list of points is copied on its way to C++, the copy is what is projected, and nothing is
returned. With the correction, it returns the points projected, `on_surface =
gbs.project_points(surface, points, 1e-9)`; the list given still does not change.
:::

## Drawing and exporting a grid

`gbs.make_structuredgrid(points, n_fast, n_slow)` turns the list into a VTK structured grid, which
PyVista wraps (`pyvista.wrap`) and VTK writes to its file formats. The script reshapes the list
with NumPy instead: `numpy.array(points).reshape(n_slow, n_fast, 2)`.

## Triangulations

The constrained Delaunay triangulation of gbs, `gbs::ConstrainedDelaunay` (header
`gbs-mesh/cdt.h`), is a C++ class with no Python binding. It triangulates points of the plane,
keeps given edges, and removes what lies outside a boundary, holes included. The chapter on the
C++ API shows it, and [How the meshing works](../algorithms/meshing.md) describes it.

## In C++ only

| Function or class | What it does |
|---|---|
| `gbs::ConstrainedDelaunay<T>` | the constrained Delaunay triangulation of the plane |
| `gbs::msh_edge<T, dim>` | points spread along a curve by a law of sizes: first cell and growth ratio at each end |
| `gbs::tfi_mesh_2d` with `P`, `Q` above 1 | a transfinite interpolation that also holds derivatives across the curves |
| `gbs::elliptic_structured_smoothing` | the same smoothing in place, returning the number of sweeps and the last move |
| `gbs::project_points_on_surface` | the projection that does not work from Python in this version |

## Limits

- Structured grids only cover patches with four sides, in one block. There is no multi-block
  mesher, no unstructured quadrilateral mesher, no volume mesh.
- No refinement law in Python: the points are evenly spaced in arc length along the curves. The
  law of sizes of `msh_edge` is C++ only.
- The transfinite interpolation can fold on patches that are far from a rectangle; nothing checks
  it.
- The smoother works in the plane, with fixed sides and no control of the spacing, and in Python
  does not say whether it converged.
- A mesh of a surface is not on the surface (above).
- The names are those of the code: `ksi` and `eth` for the two directions ξ and η, and
  `iso_ksi` for the curves along which ξ is constant.
