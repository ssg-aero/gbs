# The data model

A shape of the BREP kernel is a set of entities that refer to each other: a solid is bounded by
shells, a shell is made of faces, a face lies on a surface and is bounded by wires, a wire chains
edges, an edge lies on a curve and ends at vertices. This page describes these entities as Python
sees them, how they are shared, erased and copied, and the attributes they can carry.

The code comes from the script
[`concepts.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/concepts.py),
which the tests run.

## The model and its identifiers

Every entity lives in a model, `brep.Model()`. The model is an arena: it owns all the entities,
in one table per type, and the entities refer to each other by identifiers, never by pointers
(design note `brep_core.md` § 2.3). The geometry (curves and surfaces) stays outside the arena: it
is shared between entities, between models and with the rest of gbs.

There is one identifier type per entity type: `VertexId`, `EdgeId`, `WireId`, `FaceId`, `ShellId`,
`SolidId` and `CompoundId`. An identifier is an index into the table of its type: it owns nothing
and counts no reference. It stays valid as long as its model has not erased the entity nor been
compacted. It means nothing without its model.

In Python an identifier is a small value:

- `VertexId()` is invalid (`valid()` is false); `VertexId(3)` names the vertex of index 3;
- `int(id)` and `id.index` give the index;
- identifiers can be compared, hashed, sorted, copied and pickled; identifiers of two types are
  never equal (`VertexId(3) != EdgeId(3)`);
- the functions that accept any shape take any of the seven types (`ShapeId` in C++), and
  `brep.shape_type(id)` gives its `ShapeType`.

The arena is the model of Parasolid (a partition and its tags) rather than that of OpenCascade
(shapes held by reference-counted handles). Unlike Parasolid, gbs stores no pointer back from an
entity to its parents: the adjacency is an index computed on demand, `TopologyIndex`, as
`TopExp::MapShapesAndAncestors` does in OpenCascade (design note `brep_core.md` § 2.3).

## The entities

```{image} ../images/cn_data_model.svg
:alt: The entities of a model from the compound down to the vertex, the fields that link them, the geometry they point to, and one edge shared by two faces through two co-edges
```

| Entity | Fields (Python) | Meaning |
|---|---|---|
| `Vertex` | `pnt`, `tol` | a point and the radius of its tolerance ball |
| `Edge` | `curve`, `u1`, `u2`, `v1`, `v2`, `tol`, `degenerate`, `same_parameter` | the part `[u1, u2]` of a 3D curve, from the vertex `v1` to `v2`; `curve` is `None` only for a degenerate edge |
| `CoEdge` | `edge`, `orient`, `pcurve` | a use of an edge by a wire, in a sense, with its curve in the parameter space of the face (`None` in a free wire) |
| `Wire` | `coedges`, `closed` | co-edges chained end to end |
| `Face` | `surface`, `wires`, `tol`, `natural_bounds` | the region of a surface bounded by its wires: `wires[0]` is the outer boundary, the others are holes |
| `FaceUse` | `face`, `orient` | a use of a face by a shell, in a sense |
| `Shell` | `faces` (a list of `FaceUse`), `closed` | faces joined along their edges |
| `Solid` | `outer`, `voids` | the outer shell and the shells of the cavities |
| `Compound` | `shapes` | any identifiers, compounds included |

The entities are plain data; what they do is in the functions of `gbs.brep`, which take the model
first. A few points of the design (`brep_core.md` § 2.5):

- There is no separate loop entity. A wire is either free (an input of the builders, possibly open,
  without pcurves) or the boundary of one face (closed, every co-edge with its pcurve).
- A co-edge has no identifier: it is a value inside its wire, named by the pair (wire, index).
- `Shell.closed` and `Wire.closed` are flags set by the builders; `brep.is_closed` computes the
  closure.
- `Face.natural_bounds` is true for a face that covers the whole parameter rectangle of its
  surface (built by `make_face(model, surface)`).
- `Face.surface_id`, read-only, is the identity of the surface object: faces that share one
  surface (the pieces of a split face) have the same value.
- An edge, a face and a vertex carry their own tolerance: see [Tolerances](tolerances.md). The
  senses of co-edges and face uses are described in [Orientation](orientation.md), the pcurves in
  [Curves on faces](pcurves.md).

The walk below goes down a box from its solid to a vertex. `box` extrudes a rectangle, as the
plate of the first chapter:

```{literalinclude} ../examples/concepts.py
:pyobject: box
```

```{literalinclude} ../examples/concepts.py
:start-after: "# [walk]"
:end-before: "# [/walk]"
:dedent: 4
```

`m.solid(s)` gives the entity named by `s`; its fields are identifiers that `m.shell`, `m.face`,
`m.wire`, `m.edge` and `m.vertex` resolve in turn. The first edge of the wire runs from the
corner (0, 0, 0) along x, from u = 0 to u = 3.

## Sharing

Entities are shared, not copied: a vertex is the end of several edges, an edge bounds two faces of
a closed shell. Each face uses the edge through a co-edge of its own wire, with its own sense and
its own pcurve.

```{literalinclude} ../examples/concepts.py
:start-after: "# [sharing]"
:end-before: "# [/sharing]"
:dedent: 4
```

The `explore_*` functions list the entities of a type under a shape, each once: the box has 8
vertices, 12 edges and 6 faces. `TopologyIndex(model, root)` gives the adjacency under `root`:
`faces_of(edge)` the faces that use an edge, `coedges_of(edge)` its co-edges as pairs (wire, index),
and `edges_of`, `face_of`, `shells_of`. The index is computed once: any change of the model makes it
stale, and it is not updated (`brep_pr02_explore.md` § 3.2).

```{image} ../images/cn_shared_edge.png
:alt: A box: one edge of its top in red, the two faces that share it in blue and green, its eight vertices in black
```

A model holds more than one shape. Here it also holds the rectangle that `make_prism` extruded:
12 vertices and 7 faces in the model, 8 and 6 under the solid. A shape is what its root reaches.

The geometry is shared too: a curve or a surface can be used by several edges or faces, and the
copies of a model use the same curves and surfaces as the original.

## Reading and writing an entity

In Python, `m.vertex(v)`, `m.edge(e)` and the other accessors return a copy of the entity. A change
of the copy reaches the model only when it is written back by `set_vertex`, `set_edge`, `set_wire`,
`set_face`, `set_shell`, `set_solid` or `set_compound`.

```{literalinclude} ../examples/concepts.py
:start-after: "# [copies]"
:end-before: "# [/copies]"
:dedent: 4
```

The copies are deliberate: a Python reference into a table of the model would dangle as soon as an
entity is added (`brep_pr10_python.md` § 3.3). `set_edge` refuses an edge that is not degenerate
and has no curve (`BuildErrc.null_curve`), `set_face` a face without surface
(`BuildErrc.null_surface`); the other setters write what they are given. After an edit,
`brep.check` tells whether the shape is still valid (see
[Invariants and errors](invariants_and_errors.md)).

An accessor given an identifier that is invalid, or names an erased entity, raises
`brep.BRepError` with the code `BuildErrc.invalid_id`.

## Erasing, compacting, appending

`m.erase(shape)` marks an entity dead: `m.alive(shape)` becomes false, `m.count(type)` no longer
counts it, its name and other attributes are removed. The other identifiers stay valid. Erasing
does not cascade: erasing a face leaves its wires and edges in the model, and the entities that
referred to it keep the dead identifier (`check` reports them as `dead_reference`).

```{literalinclude} ../examples/concepts.py
:start-after: "# [erase]"
:end-before: "# [/erase]"
:dedent: 4
```

The builders erase too. `make_prism` sews the faces of the extrusion, and the edges merged by the
sewing stay in the table as dead entries: the model has 16 live edges, and the last one is
`EdgeId(19)`.

`m.compact()` removes the dead entries and renumbers every table. The identifiers stored in the
model are rewritten; those held outside must be translated by the returned `IdRemap`:
`remap.map(old)` gives the new identifier, an invalid one for an entity that was dead. Compacting is
the only operation that changes identifiers. A stale identifier is not detected: after the compaction
above, `a` (index 0) names the vertex that was `b`.

```{literalinclude} ../examples/concepts.py
:start-after: "# [append]"
:end-before: "# [/append]"
:dedent: 4
```

`m.append(other)` copies the live entities of `other` into `m` and returns the `IdRemap` from the
identifiers of `other` to those of `m`. The geometry is shared, not duplicated; names, external
identifiers and instances follow. Two models of different units are refused: `append` raises
`BRepError` (with no code). `copy.copy(m)` and `copy.deepcopy(m)` give another model with the same
entities and the same geometry objects; erasing in one leaves the other unchanged. `pickle` goes
through the exact file of the model ([Data exchange](../guide/11_data_exchange.md#exact-files-of-a-model)):
the model unpickled is equal to it, with geometry objects of its own.

## Comparing two models

`brep.equal(a, b)` tells whether two models are exactly the same, and `brep.first_difference(a,
b)` describes the first difference, `None` when there is none:

```{literalinclude} ../examples/concepts.py
:start-after: "# [equal]"
:end-before: "# [/equal]"
:dedent: 4
```

They compare the tables (the same sizes, the same live and dead entries, every field, every
number bit for bit: 0 and −0 differ, the identifiers stored), the attributes (names, external
identifiers, instances and their placements), the next part key and the unit; the geometry, of
the same exact class with the same defining data, bit for bit, and the same values and
derivatives at sample parameters; and the sharing: an object held by two entities on one side is
held by the two matching entities on the other. A model and its copy are equal, and so are a
model and the model read back from its exact file. In C++: `gbs::brep::equal` and
`gbs::brep::first_difference`, in `gbs-brep/equal.h` (design note `io_brep_json.md` § 7).

## Attributes

An entity can carry a name and an external identifier; the model carries its unit.

```{literalinclude} ../examples/concepts.py
:start-after: "# [attributes]"
:end-before: "# [/attributes]"
:dedent: 4
```

- `set_name(shape, name)` names an entity, an empty name removes it; `name(shape)` is `""` for an
  entity without name.
- `set_external_id(shape, id)` records an integer identifier from an external source, such as the
  `#id` of a STEP entity; `None` removes it, and `external_id(shape)` is `None` when there is none.
- `unit_scale` is the length of one model unit in millimetres: 1 by default, 25.4 for inches. It is
  declarative: setting it scales nothing, it records what the coordinates mean. It must be finite
  and positive (`BRepError` otherwise). `read_step` sets it (see
  [Data exchange](../guide/11_data_exchange.md)).

The attributes are kept in sparse tables beside the entities and follow `erase`, `compact` and
`append` (`step_pr02_attributes.md` § 3).

## Instances

An assembly places the same part several times. The model records it as an attribute: a shape is
an instance of a part, at a placement.

```{literalinclude} ../examples/concepts.py
:start-after: "# [instances]"
:end-before: "# [/instances]"
:dedent: 4
```

- `brep.new_part(m)` gives a part key, unique in the model.
- `brep.InstanceOf(part, place)` pairs a key with a `Placement`, which maps the coordinates of the
  part to those of the model (`Placement.frame(origin, x, y, z)` builds one from a frame; it does
  not normalise its axes).
- `brep.set_instance(m, shape, instance)` records it, `None` removes it; `brep.instance(m, shape)`
  reads it, `None` for a shape that is not an instance. A key that `new_part` did not give is
  refused (`BRepError`).

The geometry of each instance is its own: the record only tells which shapes are the same part,
so that a writer can write the part once with the placements of its instances. `copy_shape`
composes the placement of an instance it copies; `append` shifts the part keys of the appended
model after those of the target (`step_p2_instances.md` § 3). Unlike `set_name`, these three are
functions of `gbs.brep`, not methods of `Model`.

Every key below the next key `new_part` will give has been given. The model keeps that next key,
and so does its exact file: a model read back gives new keys after those of its instances. In
C++, `Model::nextPart()` reads it and `Model::reservePartKeys(next)` marks every key below `next`
as given, as the reader of the exact files does (it never lowers the next key); they are not in
Python.

## Limits

| Limit | Status | Source |
|---|---|---|
| No internal or external edges and vertices in a face (the `INTERNAL` and `EXTERNAL` orientations of OpenCascade), no `CompSolid` | below the target | `brep_core.md` § 2.4, § 2.5 |
| `erase` does not cascade: the entities that refer to an erased one are left to the caller | by design; `check` reports the dead references | `brep_pr01_model.md` § 3.2 |
| `TopologyIndex` is not updated when the model changes | as OpenCascade (`TopExp::MapShapesAndAncestors`) | `brep_pr02_explore.md` § 3.2 |
| An identifier kept across `compact` is not detected as stale | by design: translate it with the `IdRemap` | `model.h` |
| Python: accessors return copies; entities are created only by the builders (`Model.add` is not exposed); the kernel is bound for `double` only | — | `brep_pr10_python.md` § 3.3 |

## See also

- [Orientation](orientation.md): the senses of co-edges, wires, faces and shells.
- [Curves on faces](pcurves.md) and [Tolerances](tolerances.md).
- [Exploring shapes](../guide/03_exploring.md): `explore_*`, `TopologyIndex`, `bounding_box`.
- [Checking and editing](../guide/04_checking_and_editing.md): `check`, `split_edge`,
  `copy_shape`.
- Design notes: [brep_core.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_core.md),
  [brep_pr01_model.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr01_model.md),
  [step_p2_instances.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_p2_instances.md).
- [Python reference](../reference/python.md).
