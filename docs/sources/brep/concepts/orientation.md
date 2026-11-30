# Orientation

A BREP tells on which side of each face the material is. gbs puts the senses on the uses of the
entities, not on the entities: a `CoEdge` is a use of an edge by a wire, a `FaceUse` a use of a face
by a shell, and each carries an `Orientation`, `Forward` or `Reversed` (design note `brep_core.md`
§ 2.4). A `CoEdge` is what Parasolid calls a fin and STEP an `oriented_edge`; a `FaceUse` is the
`oriented_face` of STEP.

The code comes from the script
[`concepts.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/concepts.py),
which the tests run.

## Edges

An edge runs from its vertex `v1` to its vertex `v2` as the parameter of its curve grows from `u1`
to `u2`, with `u1 < u2`. An edge is never stored reversed: running it the other way is the role of
its co-edges. A closed edge, a full circle for instance, has `v1 == v2`.

## Co-edges and wires

A co-edge `Forward` runs its edge from `v1` to `v2`, a co-edge `Reversed` from `v2` to `v1`. The
co-edges of a wire are chained end to end, each in its own sense: the end of one is the start of
the next.

`make_wire` takes edges in any order and any sense and chains them. The first edge given heads
the wire, `Forward`; the senses of the others follow.

```{literalinclude} ../examples/concepts.py
:start-after: "# [wire]"
:end-before: "# [/wire]"
:dedent: 4
```

The wire goes round the rectangle from v2: v2 → v3 (edge 2), v3 → v0 (edge 3, built from v0 to
v3, hence `Reversed`), v0 → v1, v1 → v2. `make_wire_ordered` takes the co-edges with their senses
given, as pairs `(EdgeId, Orientation)`, for the readers that know them. `brep.is_chained(m, wire)`
and `brep.is_closed(m, wire)` test the chain.

## The wires of a face

The wires of a face are oriented in the parameter space (u, v) of its surface:

- the outer wire, `wires[0]`, runs counter-clockwise: its signed area is positive;
- each hole runs clockwise (negative signed area), lies inside the outer wire, and overlaps no
  other hole.

The material of the face is thus on the left of each co-edge, in (u, v).

```{literalinclude} ../examples/concepts.py
:pyobject: holed_face
```

```{literalinclude} ../examples/concepts.py
:start-after: "# [face]"
:end-before: "# [/face]"
:dedent: 4
```

The wires were given the other way: the outer one clockwise, the holes counter-clockwise. The face
builders measure the signed area of each wire in (u, v) and turn the wires that run the wrong way,
by reversing the order and the senses of their co-edges; they never turn the face or its surface
(`brep_pr05_face_wire.md` § 3.5). `make_face_use` returns the use of the new face with a sense:
`Reversed` when the outer wire was turned, that is when the side the wire was given on is
opposite to the normal of the surface. `make_face` returns the face alone.

```{image} ../images/cn_face_wires_uv.png
:alt: The face in the (u, v) plane, its outer rectangle running counter-clockwise, its round and triangular holes clockwise, with arrows on each co-edge
```

`brep.uv_signed_area(m, wire)` is the signed area of the polygon of 16 points per co-edge, in
(u, v): enough for a sign, not for a measure. The round hole of radius 0.6 gives -1.098, 3 % less
than its area π 0.6² = 1.131 (`brep_pr05_face_wire.md` § 6).

A face built on the whole rectangle of its surface (`make_face(m, surface)`) has its outer wire
counter-clockwise by construction: see [Curves on faces](pcurves.md). `check` reports a wire that
breaks these rules: `outer_wire_not_direct`, `inner_wire_not_indirect`,
`inner_wire_outside_outer`, `inner_wires_overlap`.

## Faces in a shell

The normal of a surface S(u, v) is $S_u \times S_v$. A `FaceUse` `Forward` means that this normal
points out of the shell; `Reversed` means that it points in. The same face can be used in either
sense without touching its surface or its wires.

```{image} ../images/cn_face_uses.png
:alt: A box seen in transparency, an arrow on each face along the normal of its surface: green and pointing out for the five faces used Forward, red and pointing in for the bottom face used Reversed
```

In the box above, the bottom face is the rectangle that was extruded: its plane has the normal +z,
which points into the box, so the shell uses it `Reversed` (red). The five other faces are used
`Forward` (green).

An edge used by a face of a shell has an effective sense: that of its co-edge, composed with that
of the face use (`Reversed` composed with `Reversed` gives `Forward`). gbs does not bind this
composition in Python; it is one line:

```{literalinclude} ../examples/concepts.py
:pyobject: compose
```

In a closed shell oriented consistently, each edge (degenerate edges aside) is used exactly twice,
in opposite effective senses:

```{literalinclude} ../examples/concepts.py
:start-after: "# [shell]"
:end-before: "# [/shell]"
:dedent: 4
```

A shell is manifold when no edge has more than two uses, closed when each has exactly two, and
orientable when the two uses of each edge have opposite effective senses (`brep.is_manifold`,
`brep.is_closed`, `brep.is_orientable`). `is_orientable` tells whether the shell is consistent as it
is: one face turned over makes it false, even though sewing would turn the face back
(`brep_pr02_explore.md` § 3.3). `sew` orients the faces of each shell consistently, relative to
each other; which side is out is decided by `make_solid` (`brep_pr07_sew.md` § 3).

## Solids and cavities

The outer shell of a solid is turned outwards: its signed volume is positive. A cavity is turned
inwards: its signed volume is negative (`brep_core.md` § 2.6).

```{literalinclude} ../examples/concepts.py
:start-after: "# [cavity]"
:end-before: "# [/cavity]"
:dedent: 4
```

Cutting a smaller box out of the middle of the box leaves a solid with one cavity: its outer shell
encloses +6, its cavity -0.5.

`make_solid(m, outer, voids)` turns whole shells to meet the rule: the outer shell when its volume
is negative, a cavity when its volume is positive. `check` reports an outer shell turned inwards
as `solid_not_outward` and a cavity turned outwards as `void_not_inward`:

```{literalinclude} ../examples/concepts.py
:start-after: "# [flip]"
:end-before: "# [/flip]"
:dedent: 4
```

`make_solid` checks that the shells are closed and orientable and enclose a volume; it does not
check that the cavities lie inside the outer shell. `check` does, with its geometric tests
(`void_outside_outer`; `brep_pr08_solid.md` § 3.3, `brep_pr06_check.md` § 7).

## The results of the operations

The operations that return solids follow the same rules. In the booleans, the faces of the
results keep the sense of their use in the operand they come from, except the faces of the second
operand kept by `cut`, which are turned over; the shells are then oriented by the sign of their
volume, outwards for a solid and inwards for a cavity (design note `brep2_pr09_boolean.md` § 3.2).
The cut above shows it: the cavity, made of faces of the second box, is turned inwards. See
[Booleans](../architecture/booleans.md).

## Limits

| Limit | Status | Source |
|---|---|---|
| Two senses only: no `INTERNAL` or `EXTERNAL` edges or vertices inside a face | below the target | `brep_core.md` § 2.4 |
| `is_orientable` tests the current senses: a face turned over gives `False` even when sewing would repair it | by design | `brep_pr02_explore.md` § 3.3 |
| `make_solid` does not check that the cavities are inside the outer shell (`check` does) | below the target | `brep_pr08_solid.md` § 3.3 |
| `uv_signed_area` samples 16 points per co-edge: the area of a curved wire is underestimated (3 % for a circle) | a sign, not a measure | `brep_pr05_face_wire.md` § 6 |
| The effective sense (`compose`) is not bound in Python | — | `gbsBindBrep.cpp` |

## See also

- [The data model](data_model.md), [Curves on faces](pcurves.md).
- [Invariants and errors](invariants_and_errors.md): what `check` reports.
- [Building shapes](../guide/02_building_shapes.md): `make_wire`, `make_face`, `sew`, `make_solid`.
- [Booleans](../architecture/booleans.md).
- Design notes: [brep_core.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_core.md),
  [brep_pr05_face_wire.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr05_face_wire.md),
  [brep_pr08_solid.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr08_solid.md).
