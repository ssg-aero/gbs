# Meshing

`mesh` turns the faces of a shape into triangles: to draw it, to measure it, to write it to an STL
or OBJ file, or to hand it to numpy or PyVista. The triangles stay within a **deflection** of the
surfaces (a largest distance) and turn by less than an **angle** across each triangle. Two faces
that share an edge share the vertices of the mesh along it, so that the mesh of a closed solid is
closed.

```{image} ../images/me_sphere.png
:alt: A sphere of radius 1 meshed at the deflections 1e-1, 1e-2 and 1e-3, from left to right
```

Every line of code below comes from the script
[`meshing.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/meshing.py),
which the tests run.

## Meshing a shape

The sphere of this chapter is a half disk turned around its diameter:

```{literalinclude} ../examples/meshing.py
:pyobject: sphere
```

`mesh(model, shape, options)` takes any shape (a face, a shell, a solid, a compound) and returns a
`Mesh`. `MeshOptions` sets its precision.

```{literalinclude} ../examples/meshing.py
:start-after: "# [mesh]"
:end-before: "# [/mesh]"
:dedent: 4
```

At a deflection of 1e-2 the sphere has 1162 triangles and no open side. The triangles are inscribed
in the sphere: the volume of the mesh is below that of the sphere. The figure at the top shows the
same sphere at 1e-1, 1e-2 and 1e-3 (252, 1162 and 12460 triangles). The mesh is computed without
the Python GIL.

The counts of triangles in this chapter come from the platform that rendered it (macOS on Apple
silicon). The triangulation depends on the last bits of the floating-point arithmetic, so another
platform or compiler may give other counts, of the same order; what holds everywhere are the
relations between them (on these simple shapes, more triangles at a finer deflection; more with
`min_angle`).

## Options

| Option | Default | Meaning |
|---|---|---|
| `deflection` | 0 | largest distance between the mesh and the geometry; 0 is 1e-3 of the diagonal of the exact box of the shape |
| `angle` | 0.5 | largest turn, in radians, of the tangent between two consecutive segments of an edge, and of the normals of the surface between the corners of a triangle |
| `max_edge` | 0 | longest segment of an edge or side of a triangle; 0 is none |
| `max_points` | 200000 | most points of a face; beyond, the refinement of the face stops and the face is listed in `Mesh.incomplete` |
| `min_angle` | 20° (in radians) | triangles whose smallest angle is under it are refined, the angle measured in the scaled parameter space of the face; 0 is none |

In C++, `MeshOptions::stop` stops a long mesh on request, between two faces and two passes of the
refinement of a face (`Cancelled`; see [Stopping a long operation](12_cpp.md#stopping-a-long-operation));
it is not exposed in Python.

The default deflection is relative to the whole shape: 1e-3 of the diagonal of
`exact_bounding_box(model, shape, tol=1e-6)`, the extrema of each coordinate along the edges and
inside the faces, sampled then refined by Brent's method:

```{literalinclude} ../examples/meshing.py
:start-after: "# [default]"
:end-before: "# [/default]"
:dedent: 4
```

`bounding_box(model, shape)` is sampled (10 points per edge, a 10 × 10 grid per face): faster, and
a little smaller than the exact box (2.5 % on the diagonal of a sphere).

`max_edge` bounds the length of every side, the segments along the edges included. `max_points`
bounds the work spent on one face:

```{literalinclude} ../examples/meshing.py
:start-after: "# [options]"
:end-before: "# [/options]"
:dedent: 4
```

With `max_points` at 300 and a deflection of 1e-4, the face of the sphere stops early: it is listed
in `incomplete`, and the mesh is still closed. It is not within the deflection, and it may hold
triangles against the surface; a face stopped at `max_points` is listed in `incomplete` only,
not in `folded`.

`min_angle` keeps the triangles from getting too thin. It costs triangles on the faces that need
few: a cone at a deflection of 1e-2 has about 84 triangles with the default 20°, and 62 without it. Its
side is the exact fan from its apex to its base circle either way (about 32 triangles, one per side
of the polygon of the circle); its base, a planar disc, gets about 52 triangles of 20° or more with
points inside, against about 30 thin triangles across the polygon of its circle without it.

```{literalinclude} ../examples/meshing.py
:pyobject: cone
```

```{literalinclude} ../examples/meshing.py
:start-after: "# [min_angle]"
:end-before: "# [/min_angle]"
:dedent: 4
```

```{image} ../images/me_cone.png
:alt: Two cones at a deflection of 1e-2 seen from below: on the left, with the smallest angle of 20 degrees, the base filled with triangles of fair shape round a few inner points; on the right, without it, the base cut by long thin triangles across the polygon of its circle; the side a fan from the apex in both
```

## The mesh

A `Mesh` holds numpy arrays and lists:

| Attribute | Content |
|---|---|
| `vertices` | (n, 3) array of the vertices |
| `triangles` | (m, 3) array of `uint32`: the vertices of each triangle, counter-clockwise seen from outside |
| `uv` | (3 m, 2) array: the (u, v) of each corner of each triangle on its face |
| `normals` | (3 m, 3) array: the unit normal of the surface at each corner, oriented like the triangle |
| `faces` | one `MeshFaceRange` per face: `face` (its `FaceId`), `first`, `count`; its triangles are `triangles[first:first + count]` |
| `incomplete` | the faces whose refinement stopped at `max_points` |
| `folded` | the faces with a triangle against the normal of the surface at one of its corners (a defect) |
| `edges` | the non-degenerate edges of the shape: `(EdgeId, array of the vertices along it from its v1 to its v2)` |
| `area()` | the sum of the areas of the triangles |
| `volume()` | the volume enclosed by a closed mesh, positive when it faces outward |
| `open_sides()` | the sides of triangles not used once in each sense: 0 for a closed mesh, consistently oriented |

`uv` and `normals` have one entry per corner, three per triangle: a vertex on an edge has a
different normal on each of its faces, so that a sharp edge stays sharp when the mesh is shaded.
The faces come in the order of the triangles.

```{literalinclude} ../examples/meshing.py
:pyobject: cylinder
```

```{literalinclude} ../examples/meshing.py
:start-after: "# [arrays]"
:end-before: "# [/arrays]"
:dedent: 4
```

### Watertight

Each edge of the model is cut into segments once, and every face that uses the edge gets the same
points, hence the same vertices of the mesh. `Mesh.edges` gives these points, which is also how to
draw the edges of the shape over its mesh:

```{literalinclude} ../examples/meshing.py
:start-after: "# [watertight]"
:end-before: "# [/watertight]"
:dedent: 4
```

The two circles of the cylinder have the same number of points (33 here), shared by the side and by a cap. The seam of
the side, from the bottom circle to the top one, has its 2 end points, used by the side on both
sides of the seam. `open_sides()` is 0: every side of a triangle is used once in each sense.

### Orientation

The triangles of a face turn counter-clockwise around the normal of its surface, $S_u \times S_v$.
In the mesh of a shell or a solid, a face used `Reversed` in its shell has its triangles and its
normals turned over, so that the mesh of a solid faces outward. A face takes the orientation of
its first use in a shell of the shape, `Forward` when it is in none. The bottom of the box is the
profile of the extrusion; its surface faces up, and its shell uses it `Reversed`:

```{literalinclude} ../examples/meshing.py
:pyobject: box
```

```{literalinclude} ../examples/meshing.py
:start-after: "# [orientation]"
:end-before: "# [/orientation]"
:dedent: 4
```

Meshed alone, the face has its 2 triangles along its surface (normal up) and 4 open sides; in the
solid, its normal points down, out of the box, and the volume of the mesh, 3.0, is positive. See
[Orientation](../concepts/orientation.md).

## A boolean result

The trimmed faces of a boolean are meshed like the others:

```{literalinclude} ../examples/meshing.py
:start-after: "# [boolean]"
:end-before: "# [/boolean]"
:dedent: 4
```

```{image} ../images/me_boolean.png
:alt: The mesh of a box 2 x 3 x 4 minus a ball of radius 1.5 centred on its corner, at a deflection of 1e-3
```

The box minus an eighth of a ball has 7 faces; its mesh at 1e-3 is closed. Its volume is above the
exact one by 0.0017: on the face of the ball, the triangles are chords inside the ball, and the
mesh cuts a little less than the ball away.

## Writing files

`write_stl(mesh, path, binary=True)` writes an STL file, `write_obj(mesh, path)` a Wavefront OBJ
file; `path` is a `str` or a `pathlib.Path`. `write_stl` returns `(dropped, merged)`, the triangles
left out and the vertices fused in single precision: the binary file is faithful while `merged` is
0 (see [Data exchange](11_data_exchange.md#stl-files-in-zones)).

```{literalinclude} ../examples/meshing.py
:start-after: "# [files]"
:end-before: "# [/files]"
:dedent: 4
```

- **Binary STL**: an 80-byte header `binary STL <name of the file>` (never `solid`, which readers
  take for the ASCII form), the number of triangles, then 50 bytes per triangle: the normal of the
  triangle and its three corners in single precision, little endian whatever the computer. A
  triangle two of whose corners round to the same point in single precision is left out, and so
  is its neighbour across the side that collapsed: the file has 84 + 50 bytes per triangle
  written, which is the number of triangles of the mesh unless some were left out.
- **ASCII STL**: `solid <name>`, one `facet normal` per triangle, `endsolid <name>`.
- **OBJ**: the vertices once (`v`), the normal of each corner (`vn`), one group per face of the
  model (`g face<index>`), the triangles as `f v//vn`; the vertices of a shared edge are shared.

The numbers of the text formats are written in their shortest form that reads back exactly, with a
point whatever the locale. The files are written whole or not at all: a file that existed is
replaced only once the new one is complete. A path that cannot be written raises `BRepError` with
the code `invalid_file`.

These files hold the mesh as one solid. To write it in named zones (an inlet, an outlet, a wall,
from the names of the faces), make them with `stl_zones` and write its `PolygonMesh`; `read_stl`
reads STL files back into a `PolygonMesh` and its zones, and `read_obj` reads OBJ files: see
[Data exchange](11_data_exchange.md#stl-files-in-zones). No function reads a file back into a
`Mesh`.

## Numpy and PyVista

The arrays are numpy arrays. The volume, recomputed from them:

```{literalinclude} ../examples/meshing.py
:start-after: "# [numpy]"
:end-before: "# [/numpy]"
:dedent: 4
```

A PyVista mesh of the triangles, with shared vertices:

```{literalinclude} ../examples/meshing.py
:start-after: "# [pyvista]"
:end-before: "# [/pyvista]"
:dedent: 4
```

Its volume is that of `Mesh.volume()`. To shade each face with the normals of its surface, give
each triangle its own three points and the corner normals, as the figures of this guide do
(`face_polydata` in
[`gbs_examples.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/examples/gbs_examples.py));
`pygbs.vistaplot.mesh_to_polydata(mesh)` does the same.

## Convergence

The volume of the mesh of the sphere of radius 1, against $4\pi/3 = 4.18879$, as the deflection
goes down:

| Deflection | Triangles | Volume | Exact − volume | (Exact − volume) / (area × deflection) |
|---|---|---|---|---|
| 1e-1 | 252 | 3.96130 | 2.27e-1 | 0.19 |
| 1e-2 | 1162 | 4.13736 | 5.14e-2 | 0.41 |
| 1e-3 | 12460 | 4.18375 | 5.04e-3 | 0.40 |
| 1e-4 | 126334 | 4.18828 | 5.08e-4 | 0.40 |

The error of the volume goes down like the deflection, at about 0.40 times the area times the
deflection; the number of triangles goes up like the inverse of the deflection. The volume of the
mesh stays below that of the sphere at every deflection.

## Errors

`mesh` raises `brep.BRepError`; its `code` is a `BuildErrc`:

| Code | When |
|---|---|
| `invalid_tolerance` | `deflection` or `max_edge` negative or not finite |
| `invalid_options` | `angle` not above 0 or not finite; `min_angle` negative or not finite |
| `missing_pcurve` | a co-edge of a face has no pcurve |
| `not_same_parameter` | an edge whose pcurves do not have its parameter |
| `degenerate_wire` | the boundary of a face encloses no area |
| `non_generic_configuration` | a face that does not triangulate (its boundary crosses itself in (u, v)) |
| `invalid_file` | `write_stl` or `write_obj` cannot write the file |

The first face that cannot be meshed gives its error. An invalid model is refused, not repaired:
check it first (see [Checking and editing](04_checking_and_editing.md)).

```{literalinclude} ../examples/meshing.py
:start-after: "# [errors]"
:end-before: "# [/errors]"
:dedent: 4
```

## Limits

- **The deflection is checked at four points per triangle** (the middles of its inner sides and
  its centroid): the deviation measured densely exceeds the deflection by 4 % at most on the test
  faces, by 29 % on a large B-spline face of a propeller blade, where the triangles are long.
- **One scaling per face.** A face whose curvature varies a lot (a widening fillet, an uneven
  B-spline) is refined as finely as its mean curvature asks, where its curvature differs from the
  mean.
- **Near a pole**, triangles of 20° in the scaled parameter space are narrow in 3D.
- **The boundary of a face is never refined by its triangulation**: each edge is cut beforehand
  until every face along it accepts its segments as sides of its triangles (see
  [the architecture](../architecture/meshing.md#edges-cut-once-shared)). A face that narrows
  between two of its own edges (a thin slot) can still see the chord of one edge cross the other.
- **The count of triangles is not always monotone in the deflection**: up to 2.21 times more
  triangles at a coarser deflection on the NASA Rotor 37 compressor of the design note
  `brep3_mesh_convergence.md` (§ 5.3). The cone of [Options](#options), whose base is a planar
  disc, is monotone: about 208, 84 and 32 triangles over 25 deflections from 2e-3 to 3e-2.
- **`min_angle` costs triangles**: on a cylinder and a cone, the default 20° gives two to three
  times the triangles of OpenCascade at the same deflection (424 against 212 on a cylinder; 252
  without it).
- **Not handled**: with `angle` at 0.35 and a deflection looser than 1.8 times the default one, the
  refinement can stop on a folded triangle (it shows in `folded`); with a `min_angle` of 30°, above
  the 20.7° that guarantee that Ruppert's refinement stops, a few deflections out of a sweep of 362
  gave a defective mesh of a test cone.
- **Triangles only**: no volume mesh, no quadrangles, no remeshing, no repair; the mesh is a list
  of indexed triangles, without an adjacency structure.
- **STL** stores single-precision floats: a volume read back from a binary STL file is good to
  about 1e-4 of it. Two vertices that round to the same point are one node once read back: the
  binary file is faithful only while they stay distinct (see
  [Binary files](11_data_exchange.md#binary-files)); the ASCII form is exact.

## See also

- [Meshing (architecture)](../architecture/meshing.md): how the edges are cut, how a face is
  triangulated and refined, what the mesh guarantees.
- [Getting started](01_getting_started.md): a part meshed and written to STL.
- [Data exchange](11_data_exchange.md): STEP and IGES files, polygon meshes in OBJ files, STL files
  in zones.
- [Orientation](../concepts/orientation.md), [Pcurves](../concepts/pcurves.md),
  [Invariants and errors](../concepts/invariants_and_errors.md).
- [Limits](../limits.md), [Python reference](../reference/python.md).
- Design note:
  [`brep_palier3_mesh.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier3_mesh.md).
