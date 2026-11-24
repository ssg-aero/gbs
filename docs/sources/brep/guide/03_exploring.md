# Exploring

This chapter reads a shape and asks questions about it: what entities it holds, which faces meet
at an edge, whether a shell is closed, how large the shape is, what its surfaces are. The example
is an assembly read from a STEP file of the tests.

```{image} ../images/ex_surface_kinds.png
:alt: Two solids read from STEP files written by OpenCascade, their faces colored by the kind of their surface: planes in blue, B-spline surfaces in green, a torus in red
```

Every line of code below comes from the script
[`exploring.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/exploring.py),
which the tests run. `STEP` is the folder `tests/in/step` of the repository; `cube_faces` comes
from the [previous chapter](02_building_shapes.md#sewing-faces-into-shells).

## Reading a shape

The file `assembly.stp` holds an assembly `ASM`: a box `BOX` placed twice, once turned a quarter
about z, and a sub-assembly `SUB` that holds a cylinder `CYL`.

```{literalinclude} ../examples/exploring.py
:start-after: "# [read]"
:end-before: "# [/read]"
:dedent: 4
```

`read_step` returns the root shape, here a compound, with a report. `shape_type` tells the type of
any identifier. Reading and writing files have their own chapter:
[Data exchange](11_data_exchange.md).

## Entities by type

`explore_vertices`, `explore_edges`, `explore_wires`, `explore_faces`, `explore_shells`,
`explore_solids` and `explore_compounds` list the entities of one type under a shape:

```{literalinclude} ../examples/exploring.py
:start-after: "# [explore]"
:end-before: "# [/explore]"
:dedent: 4
```

- Each entity is listed once, even when it is shared: an edge between two faces, a vertex at the
  end of three edges.
- The shape itself is listed when it is of the type: `explore_compounds` counts the root `ASM`
  and `SUB`.
- The walk goes down only: `explore_compounds(m, box)` is empty for a solid in a compound.
- The order is that of a depth-first walk of the shape.

The surface of each face tells its kind:

```{literalinclude} ../examples/exploring.py
:pyobject: surface_kinds
```

```{literalinclude} ../examples/exploring.py
:start-after: "# [kinds]"
:end-before: "# [/kinds]"
:dedent: 4
```

The figure above colors the faces of two files written by OpenCascade by the kind of their
surface: a loft from a circle to a square (5 B-spline faces between two planes) and a part of a
torus closed by two planar faces.

## Names, identifiers, instances

A shape read from a file keeps its name (`m.name`) and the `#id` of its STEP entity
(`m.external_id`). The reader also records, for each instance of a part, which part it is and its
placement in the model:

```{literalinclude} ../examples/exploring.py
:start-after: "# [names]"
:end-before: "# [/names]"
:dedent: 4
```

The two boxes are two copies of one part (key 1): the reader places a copy of the part's solid
for each instance. `brep.instance(m, shape)` returns a `brep.InstanceOf` with the `part` key and
its `place`, a `brep.Placement` (rotation rows `r`, translation `t`); it is `None` for a shape that
is no instance. The second box is turned: its `place.r` is the quarter turn about z. The root is
an instance too, at the identity.

A name that was not set is the empty string; an external id that was not set is `None`. Setting
them is shown in [Checking and editing](04_checking_and_editing.md).

## Adjacency: `TopologyIndex`

The entities point down only: a face knows its wires, a wire its edges, an edge its vertices. To
go up, `TopologyIndex(model, root)` indexes the entities under `root` once:

```{literalinclude} ../examples/exploring.py
:start-after: "# [index]"
:end-before: "# [/index]"
:dedent: 4
```

| Query | Returns |
|---|---|
| `faces_of(edge)` | the faces whose boundary uses the edge |
| `edges_of(vertex)` | the edges that end at the vertex |
| `coedges_of(edge)` | the uses of the edge, as `(wire, index)` pairs: `m.wire(wire).coedges[index]` |
| `face_of(wire)` | the face that the wire bounds |
| `shells_of(face)` | the shells that use the face |

The index is not updated when the model changes: build it again after any change.

## Shells and wires

A shell sewn of five faces of a cube is open; its four free edges are the rim of the box:

```{literalinclude} ../examples/exploring.py
:start-after: "# [open]"
:end-before: "# [/open]"
:dedent: 4
```

```{image} ../images/ex_free_edges.png
:alt: A box without lid, the four edges of its rim in red
```

The queries count the uses of each edge in the faces of the shell (the degenerate edges are left
out):

| Query | True when |
|---|---|
| `free_edges(m, shell)` | (lists) the edges used once |
| `is_closed(m, shell)` | every edge is used exactly twice |
| `is_manifold(m, shell)` | no edge is used more than twice |
| `is_orientable(m, shell)` | the two uses of every edge run in opposite senses, the face uses applied |

`is_orientable` tells whether the face uses are consistent *now*, not whether they could be made
so. One face turned is enough to make it false; sewing the faces again would turn it back.

```{literalinclude} ../examples/exploring.py
:start-after: "# [orientable]"
:end-before: "# [/orientable]"
:dedent: 4
```

The accessors of the model return copies. To change an entity, change the copy and write it
back with `set_shell`, `set_edge` and so on. The lists inside a copy are copies too: assigning to
`shell.faces[0]` changes nothing; assign the whole list, made with `list(...)` as above.

:::{note}
**Fixed after this version.** `Shell.faces`, `Wire.coedges`, `Face.wires`, `Solid.voids` and
`Compound.shapes` return tuples: `shell.faces[0] = ...` raises instead of changing nothing, and a
comparison with a list is false (`solid.voids == []`); compare `list(solid.voids)`. They are still
replaced by assigning a sequence.
:::

For a wire, `is_closed` tells whether the last co-edge ends where the first one starts, and
`is_chained` whether each co-edge ends where the next one starts:

```{literalinclude} ../examples/exploring.py
:start-after: "# [wires]"
:end-before: "# [/wires]"
:dedent: 4
```

## Measures

### Bounding box

`bounding_box(m, shape, n_samples=10)` returns `(min, max)`. It samples: the vertices, `n_samples`
points of each edge and a grid on each face, each grown by its tolerance. A curve or a surface
can bulge between the samples, so the box can be smaller than the shape. The cylinder of the
assembly, of radius 1 around x = 5, y = 5:

```{literalinclude} ../examples/exploring.py
:start-after: "# [box]"
:end-before: "# [/box]"
:dedent: 4
```

### Volume

`signed_volume(m, shell, n=64)` integrates over the faces of a shell. It is positive when the
shell is turned outwards, negative for a cavity. On planar faces with straight boundaries it is
exact to the rounding: 24 for each box. On faces bounded by projected pcurves it is bounded by
their accuracy: the cylinder of the file, whose circles have projected pcurves, is 5.7e-8 below
5π, whatever `n`.

```{literalinclude} ../examples/exploring.py
:start-after: "# [volume]"
:end-before: "# [/volume]"
:dedent: 4
```

### Area in (u, v)

`uv_signed_area(m, wire, n_per_coedge=16)` is the area enclosed by a wire of a face in the
(u, v) space of its surface: positive for the outer wire, which turns counter-clockwise, negative
for a hole. It is computed on a polygon of 16 points per co-edge: enough for a sign, not for a
measure. On the plate below, read in inches, the outer wire encloses 8 in²; the round hole of
radius 0.5 encloses π/4, which the polygon of 16 points underestimates by 3 %.

```{literalinclude} ../examples/exploring.py
:start-after: "# [units]"
:end-before: "# [/units]"
:dedent: 4
```

### Surfaces

`surface_closure(surface, tol, n_samples=9)` tells whether a surface closes on itself along u or v
(a seam), and which sides of its rectangle of parameters collapse to a point (a pole, an apex).
It samples the four sides of the rectangle: it does not depend on the kind of the surface.

```{literalinclude} ../examples/exploring.py
:start-after: "# [closure]"
:end-before: "# [/closure]"
:dedent: 4
```

The fields are `closed_u`, `closed_v`, `degenerate_u1`, `degenerate_u2`, `degenerate_v1`,
`degenerate_v2`. A degenerate side is never a seam. `make_face` relies on it to build the seams
and the degenerate edges of a natural face.

## Units

`m.unit_scale` is the length of one model unit in millimetres (1 by default). It declares the
unit; it converts nothing. `read_step` converts the lengths of the file to the unit of the model;
`target_unit_mm` sets that unit on an empty model. Above, the plate keeps its inches. Read into
a new model without `target_unit_mm`, it is in millimetres:

```{literalinclude} ../examples/exploring.py
:start-after: "# [mm]"
:end-before: "# [/mm]"
:dedent: 4
```

A unit of 0 or less is refused, and so is a file read with `target_unit_mm` into a model of
another unit (`invalid_file`; `invalid_options` once fixed after this version).

## Errors

The queries of this chapter raise nothing on a valid model. An identifier that is dead, or never
was, raises `brep.BRepError` with the code `invalid_id` when an accessor (`m.edge(e)`…) is
called with it.

## Limits

| Limit | Status | Source |
|---|---|---|
| The bounding box is sampled: a curve or a surface can bulge out of it | below the target | design note `brep_pr02_explore.md` § 3.4 |
| `TopologyIndex` is not updated when the model changes | as OCCT (`TopExp::MapShapesAndAncestors`) | design note `brep_pr02_explore.md` § 3.2 |
| `is_orientable` tells the present consistency, not whether the shell could be oriented | by design | design note `brep_pr02_explore.md` § 3.3 |
| `surface_closure` samples 9 points per side: a closure between two samples can be missed | below the target | design note `brep_pr04_face_natural.md` § 3.1 |
| `uv_signed_area` with 16 points per co-edge: a sign, not a measure (3 % under for a circle) | by design | design note `brep_pr05_face_wire.md` § 6 |
| `signed_volume` is bounded by the accuracy of the projected pcurves | below the target | design note `brep_volume_faces_with_holes.md` § 6 |
| A sphere natural face alone is a closed shell: the degenerate edges count for no use | by design | design note `brep_pr04_face_natural.md` § 2 |
| Python: `bounding_box` returns `(min, max)` only | — | `python/gbsBindBrep.cpp` |

## See also

- [The data model](../concepts/data_model.md) and [Orientation](../concepts/orientation.md).
- [Invariants and errors](../concepts/invariants_and_errors.md).
- [Checking and editing](04_checking_and_editing.md), [Data exchange](11_data_exchange.md).
- The [Python reference](../reference/python.md).
