# Checking and editing

This chapter checks a shape for the invariants of the model, breaks one on purpose to read the
report, and edits shapes: an edge split, a shell turned inside out, copies placed by rigid
placements, names, erasures, a model compacted or appended to another.

```{image} ../images/ed_pattern.png
:alt: A disk with eight L-shaped brackets around it, each a copy of one bracket turned by a multiple of 45 degrees, one color per copy
```

Every line of code below comes from the script
[`editing.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/editing.py),
which the tests run. `box`, `cylinder`, `polygon_face` and `Z_UP` come from the script of
[Building shapes](02_building_shapes.md).

## Checking a shape

`check(model, shape)` visits every entity under the shape once and returns a `CheckReport` of all
the invariants they break, without stopping at the first one. It never changes the model and
never raises on a broken one: a dead reference is reported, not followed.

A box is valid. Moving one of its corners by 1e-3 breaks it: the curves of the three edges that
end there no longer end in the ball of the vertex.

```{literalinclude} ../examples/editing.py
:start-after: "# [check]"
:end-before: "# [/check]"
:dedent: 4
```

Each `CheckEntry` names the entity at fault (`shape`), the `Issue`, and a `detail` that says what
was measured. The issue is reported on the edges, not on the vertex: the edge holds the curve
whose end is measured. `report.ok()` (or `bool(report)`) is true when there is no entry;
`report.count(issue)` counts the entries of an issue; `report.has(issue, shape)` tells whether an
entity has it.

### What is checked

| Entity | Issues |
|---|---|
| any | `dead_reference`: an identifier that is dead or invalid |
| vertex | `invalid_tolerance` (not finite or not > 0), `invalid_point` (not finite) |
| edge | `invalid_tolerance`, `edge_bounds_inverted` (`u1 >= u2`), `edge_without_curve`, `invalid_degenerate_edge` (a curve, or two vertices), `vertex_off_curve`, `tolerance_order_violated` (a vertex tolerance below that of its edge) |
| wire | `wire_not_chained`, `wire_not_closed` (when its `closed` flag is set, or when it bounds a face) |
| face | `invalid_tolerance`, `face_without_surface`, `face_without_boundary`, `co_edge_without_pcurve`, `pcurve_range_mismatch` (a pcurve that does not cover the range of its edge), `same_parameter_violated`, `tolerance_order_violated` (an edge tolerance below that of the face) |
| face, in (u, v) | `outer_wire_not_direct` (not counter-clockwise), `inner_wire_not_indirect` (not clockwise), `inner_wire_outside_outer`, `inner_wires_overlap` |
| shell | `non_manifold_edge` (an edge used more than twice), `shell_not_orientable` (two uses of an edge in the same sense), `shell_not_closed` (when its `closed` flag is set, or when it bounds a solid) |
| solid | `solid_not_outward` (the outer shell has a negative volume), `void_not_inward` (a cavity has a positive one), `void_outside_outer` (a cavity is not inside the outer shell) |

An open wire, or an open shell, is valid on its own: it is required to close only when its flag
says so or when its role needs it.

The checks on the geometry are sampled: the same parameter on 9 points per co-edge
(`n_samples`), the senses and the inclusions of the wires on polygons of 16 points per co-edge.
They find gross errors. `check(m, shape, geometry=False)` keeps only the topological checks:
nothing is evaluated, and the corner moved above goes unseen.

```{literalinclude} ../examples/editing.py
:start-after: "# [topology_only]"
:end-before: "# [/topology_only]"
:dedent: 4
```

`check` does not look for a wire that crosses itself in (u, v), for faces that intersect each
other, nor at the validity of the surfaces themselves.

## Turning a shell inside out

The sense of a face in a shell is that of its `FaceUse`. `brep.reverse` turns an orientation.
Reversing every use of the outer shell of the box turns its normals inwards:

```{literalinclude} ../examples/editing.py
:start-after: "# [reverse]"
:end-before: "# [/reverse]"
:dedent: 4
```

The accessors of the model return copies: the shell is changed in Python, then written back by
`set_shell`. `make_solid` on such a shell would turn it outwards again.

## Splitting an edge

`split_edge(model, edge, u)` cuts an edge at its parameter `u`, strictly inside its range. It
returns the two halves and the new vertex. The edge keeps its identifier and becomes the first
half; a new edge covers the second; both share the curve.

```{literalinclude} ../examples/editing.py
:start-after: "# [split]"
:end-before: "# [/split]"
:dedent: 4
```

Every wire of the model that uses the edge is updated: a `Forward` co-edge becomes the two halves
in order, a `Reversed` one the two halves in the opposite order, both keeping the pcurve of the
co-edge (it is parametrized like the edge). The two faces along the edge now have five co-edges
each, and the box is still valid. A compound that holds the edge gets the new edge after it; the
name and the external id of the edge are copied to the new one. A closed edge becomes two edges
between its vertex and the new one.

## Placements

A `brep.Placement` is a rigid placement p → R p + t: a rotation `r` (its rows) and a translation
`t`. `Placement()` is the identity. `a * b` applies `b` first; `inverse()` undoes a placement;
`Placement.frame(origin, x, y, z)` maps the local coordinates of a frame to global ones.

```{literalinclude} ../examples/editing.py
:pyobject: rotation_z
```

```{literalinclude} ../examples/editing.py
:start-after: "# [placement]"
:end-before: "# [/placement]"
:dedent: 4
```

`frame` does not normalize its axes, and `inverse` assumes that R is orthonormal: give unit,
orthogonal axes.

## Copies

`copy_shape(model, shape, placement)` copies a shape and all its sub-shapes, moved by the
placement. The copy is a new shape of the same model; the original is left as it was.

```{literalinclude} ../examples/editing.py
:pyobject: bracket
```

```{literalinclude} ../examples/editing.py
:start-after: "# [copy]"
:end-before: "# [/copy]"
:dedent: 4
```

- The geometry is moved exactly. The elementary curves and surfaces move their frame; B-spline
  curves and surfaces are transformed; a curve on a surface follows its surface; any other curve
  or surface is wrapped in a moved one.
- The pcurves are shared: the parametrization does not change.
- What is shared inside the shape stays shared in the copy: an edge between two faces is copied
  once.
- Names and external ids are copied.

A circular pattern is a list of copies, grouped in a compound:

```{literalinclude} ../examples/editing.py
:start-after: "# [pattern]"
:end-before: "# [/pattern]"
:dedent: 4
```

### Instances

A shape can record that it is an instance of a part: `brep.new_part(m)` gives a key unique in the
model, `brep.set_instance(m, shape, brep.InstanceOf(key, place))` records it (`None` removes it).
A copy of an instance stays an instance of the same part, its placement composed with that of the
copy. The STEP writer uses this to write a part once and place its instances.

```{literalinclude} ../examples/editing.py
:start-after: "# [instances]"
:end-before: "# [/instances]"
:dedent: 4
```

A key that `new_part` did not give is refused. The geometry of each instance is a full copy in
the model: the instances are an attribute, not placements in the topology.

## Names and identifiers

Any entity can carry a name and an external identifier (for example the `#id` of a STEP entity).
They are methods of the model; `set_external_id(shape, None)` removes the identifier.

```{literalinclude} ../examples/editing.py
:start-after: "# [names]"
:end-before: "# [/names]"
:dedent: 4
```

`split_edge` copies the name to the new half:

```{literalinclude} ../examples/editing.py
:start-after: "# [split_name]"
:end-before: "# [/split_name]"
:dedent: 4
```

Naming a dead entity raises `BRepError`.

## Erasing, compacting, appending

`m.erase(shape)` marks one entity dead. It does not cascade: the shell, faces, edges and vertices
of an erased solid stay alive. No identifier changes: the dead entity leaves a hole in its table.

```{literalinclude} ../examples/editing.py
:start-after: "# [erase]"
:end-before: "# [/erase]"
:dedent: 4
```

`m.compact()` removes the dead entities and renumbers the living ones. It is the only operation
that changes identifiers. It returns a `brep.IdRemap`: `remap.map(old)` is the new identifier, an
invalid one for an entity that was dead.

```{literalinclude} ../examples/editing.py
:start-after: "# [compact]"
:end-before: "# [/compact]"
:dedent: 4
```

`m.append(other)` copies the living entities of another model into `m` and returns the
`IdRemap` of their identifiers. The geometry is shared, not copied; names, external ids and
instances follow, the part keys shifted after those of `m`. Both models must have the same
`unit_scale`, else `BRepError`.

```{literalinclude} ../examples/editing.py
:start-after: "# [append]"
:end-before: "# [/append]"
:dedent: 4
```

## Errors

| Code | Raised when |
|---|---|
| `invalid_id` | `split_edge`, `copy_shape` or an accessor on a dead or invalid identifier |
| `invalid_bounds` | `split_edge` at a parameter not strictly inside the edge |
| `degenerate_edge` | `split_edge` on a degenerate edge |
| `invalid_point` | `split_edge` where the curve is not finite |

`check` raises nothing: what it finds is in its report.

## Limits

| Limit | Status | Source |
|---|---|---|
| `check` does not look for a wire crossing itself in (u, v), for faces that intersect, nor at the surfaces themselves | below the target; the scope of OCCT's `BRepCheck_Wire::SelfIntersect` and `BOPAlgo_ArgumentAnalyzer` | design note `brep_core.md` § 5.4 |
| The geometric checks are sampled (9 and 16 points): gross errors only | below the target | design note `brep_pr06_check.md` § 3.4 |
| `erase` does not cascade | by design | design note `brep_pr01_model.md` § 3.2 |
| `Placement.frame` does not normalize; `inverse` assumes an orthonormal R | by design | design note `step_p2_instances.md` § 7 |
| Instances are an attribute: each instance is a full copy of the geometry | below the target (no placement in the topology) | design note `step_p2_instances.md` § 3.1 |
| The `repr` of a `CheckEntry` gives the index of the entity, not its type (`vertex off curve on #4`) | fixed after this version (`vertex off curve on EdgeId(4)`) | `python/gbsBindBrep.cpp` |

## See also

- [Invariants and errors](../concepts/invariants_and_errors.md): every invariant that `check`
  tests.
- [Orientation](../concepts/orientation.md) and [Tolerances](../concepts/tolerances.md).
- [The data model](../concepts/data_model.md): the arena, identifiers, erasure.
- [Builders and sewing](../architecture/builders_and_sewing.md).
- The [Python reference](../reference/python.md).
