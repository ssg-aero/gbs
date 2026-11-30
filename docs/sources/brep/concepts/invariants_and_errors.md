# Invariants and errors

A valid shape obeys a few rules: its edges fit its vertices, its pcurves fit its edges, its wires
close, its shells close the right way round. The builders and operations keep these rules, and
`brep.check` finds the shapes that break them. An operation that cannot be done raises
`brep.BRepError` with a code, and in most cases leaves the model as it was. This page lists the
invariants, what `check` verifies, the error codes and the guarantee of the operations.

The code comes from the script
[`concepts.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/concepts.py),
which the tests run.

## The invariants

The builders guarantee these invariants and `check` verifies them (design note `brep_core.md`
§ 2.6, `brep_pr06_check.md` § 2):

1. **Vertex**: a finite point, a finite tolerance > 0.
2. **Edge**: `u1 < u2`; a curve, unless the edge is degenerate; a degenerate edge has no curve and
   `v1 == v2`; the ends of the curve lie in the tolerance balls of `v1` and `v2`;
   `vertex.tol >= edge.tol`.
3. **Wire**: its co-edges are chained; it is closed when its flag `closed` is set or when it bounds
   a face.
4. **Face**: a surface and at least one wire; each co-edge has a pcurve that covers the range of its
   edge and stays within `edge.tol` of it; the outer wire runs counter-clockwise in (u, v), the
   holes clockwise, inside the outer wire, without overlapping; `edge.tol >= face.tol`.
5. **Shell**: no edge used more than twice; the two uses of an edge have opposite senses; every edge
   is used twice when the flag `closed` is set or the shell bounds a solid.
6. **Solid**: the outer shell is turned outwards (positive signed volume), the cavities inwards
   (negative), and the cavities lie inside the outer shell.

The senses are described in [Orientation](orientation.md), the pcurves in
[Curves on faces](pcurves.md), the tolerances in [Tolerances](tolerances.md).

## Checking a shape

`brep.check(model, shape, geometry=True, n_samples=9)` visits every entity under `shape`, each
once, and returns a `CheckReport` of every invariant broken, without stopping at the first. It never
modifies the model and never raises, even on an inconsistent model: a dead reference is reported,
not followed (`brep_pr06_check.md` § 3).

- `report.ok()`, or `bool(report)`, is true when there is no entry;
- `report.entries` lists `CheckEntry` values: `shape` (the entity at fault), `issue` (a
  `brep.Issue`) and `detail` (a text: a distance, a number of uses, an edge);
- `report.count(issue)` counts the entries of an issue, `report.has(issue, shape)` tests one.

The rules depend on the role of an entity: a free wire may be open, a free shell too, but not the
wire of a face nor the shell of a solid (`brep_pr06_check.md` § 3.3). `check` decides the role from
the shape it is given.

A box broken on purpose: a vertex moved by 1e-3, an edge given a tolerance wider than its vertices,
a face turned over in the shell.

```{literalinclude} ../examples/concepts.py
:start-after: "# [broken]"
:end-before: "# [/broken]"
:dedent: 4
```

```text
vertex off curve on #4 (v1 at 0.001000)
vertex off curve on #5 (v1 at 0.001000)
tolerance order violated on #12 (vertex tolerance below edge tolerance)
tolerance order violated on #12 (vertex tolerance below edge tolerance)
vertex off curve on #16 (v2 at 0.001000)
shell not orientable on #0 (edge 5)
shell not orientable on #0 (edge 14)
shell not orientable on #0 (edge 16)
shell not orientable on #0 (edge 19)
```

The moved vertex is off the three edges that end at it. The wide edge is reported once for each of
its vertices. The face turned over makes its four edges used twice in the same sense: the shell
(`#0`) is reported once per edge. An entry prints as the issue, `#` and the index of the entity,
and the detail.

### Options

- `geometry=False` keeps the topological tests only: no curve or surface is evaluated. The ends of
  the curves, the same parameter, the senses of the wires in (u, v), the volumes of the solids and
  the position of the cavities are not tested. On the box above, the moved vertex is no longer
  seen; the tolerance order and the face turned over still are.
- `n_samples` is the number of parameters per co-edge where the same parameter is tested (9 by
  default, at least 2).
- The number of points per co-edge of the polygons that test the senses of the wires (16) is an
  option in C++ (`CheckOptions::n_uv_polygon`), not in Python.

`check` releases the Python GIL: no other thread may modify the model meanwhile.

### What `check` reports

| `brep.Issue` | Reported on | Rule broken |
|---|---|---|
| `dead_reference` | the entity holding the reference | an identifier of a dead or invalid entity (detail: what it refers to: `vertex`, `edge`, `wire`, `face`, `outer shell`, `void shell`, `compound member`, or `root` for the shape checked) |
| `invalid_tolerance` | vertex, edge, face | a tolerance not finite or not > 0 |
| `invalid_point` | vertex | a coordinate not finite |
| `edge_without_curve` | edge | an edge that is not degenerate has no curve |
| `invalid_degenerate_edge` | edge | a degenerate edge with a curve, or with two different vertices |
| `edge_bounds_inverted` | edge | `u1 >= u2` |
| `vertex_off_curve` | edge | an end of the curve outside the tolerance ball of its vertex (with a relative margin of 1e-9) |
| `tolerance_order_violated` | edge | the tolerance of a vertex below that of the edge, or the tolerance of the edge below that of a face using it |
| `wire_not_chained` | wire | empty, or two consecutive co-edges do not share their vertex |
| `wire_not_closed` | wire | chained but not closed, while its flag says closed or it bounds a face |
| `face_without_surface` | face | no surface |
| `face_without_boundary` | face | no wire |
| `co_edge_without_pcurve` | wire | a co-edge of a face wire without pcurve |
| `pcurve_range_mismatch` | wire | the bounds of a pcurve do not cover those of its edge (to `knot_eps` times their magnitude) |
| `same_parameter_violated` | wire | the surface at the pcurve farther than `edge.tol` from the edge curve, at one of `n_samples` parameters (detail: the edge and the deviation) |
| `outer_wire_not_direct` | wire | the outer wire does not run counter-clockwise in (u, v) |
| `inner_wire_not_indirect` | wire | a hole does not run clockwise in (u, v) |
| `inner_wire_outside_outer` | wire | a point of a hole outside the outer wire |
| `inner_wires_overlap` | wire | two holes overlap (detail: the other wire) |
| `non_manifold_edge` | edge | an edge used more than twice in a shell (detail: the number of uses) |
| `shell_not_closed` | shell | an edge used once, while the flag says closed or the shell bounds a solid |
| `shell_not_orientable` | shell | the two uses of an edge have the same effective sense (detail: the edge) |
| `solid_not_outward` | solid | the signed volume of the outer shell is not positive |
| `void_not_inward` | shell | the signed volume of a cavity is not negative |
| `void_outside_outer` | shell | a point inside a face of a cavity is not inside the outer shell |

The degenerate edges are not counted in the uses of a shell. The volumes are computed only on
shells that are closed and orientable, with surfaces and pcurves everywhere; the position of a
cavity is not reported when the classification cannot decide it (`check.h`).

### What `check` does not test

On purpose, `check` tests neither the self-intersection of a wire in (u, v), nor the intersection
of two faces, nor the validity of the surfaces themselves; its geometric tests sample (9 parameters
for the same parameter, 16 points per co-edge for the senses) and catch gross errors
(`check.h`; `brep_core.md` § 5.4; `brep_pr06_check.md` § 3.4). OpenCascade tests the
self-intersection of wires (`BRepCheck_Wire`) and the intersections between faces
(`BOPAlgo_ArgumentAnalyzer`; `brep_core.md` § 5.4).

## Errors

In C++, the builders and operations return a `BuildResult`, a `std::expected` holding the result or
a `BuildError` (a code, a message and the entities involved). In Python, every failure raises
`brep.BRepError`, a subclass of `RuntimeError`, with four attributes:

- `code`: a `brep.BuildErrc`, or `None` for an error that has no code;
- `shapes`: the identifiers of the entities involved, possibly none;
- `reason`: a `brep.RefusalReason`, what a refusal of a fillet or a chamfer comes from
  (`RefusalReason.unspecified` for every other failure with a code, `None` without a code);
- `limit`: the limit of the size asked (a radius) when the refusal knows it, NaN otherwise.

`reason` and `limit` are for an interface that tells the user what to change; the chapter
[Fillets and chamfers](../guide/08_fillets_and_chamfers.md#the-reason-of-a-refusal) lists the
reasons.

The message starts with `brep: `, then the code and the reason, as in
`brep: invalid id: invalid vertex id 10000`.

### The codes

| `brep.BuildErrc` | Meaning | Raised by (main) |
|---|---|---|
| `invalid_id` | a dead or invalid identifier in the input | every operation; the accessors of `Model`; `copy_shape` |
| `invalid_tolerance` | a tolerance not finite or not > 0 | builders, `sew`, `mesh` (deflection, longest side), `read_step` |
| `invalid_point` | a point with a coordinate not finite | builders, `split_edge` |
| `null_curve` | no curve given | `make_edge`, `Model.set_edge` |
| `unbounded_curve` | an infinite parameter range (a line) without bounds | `make_edge` |
| `invalid_bounds` | `u1 >= u2`, bounds outside the curve, or a parameter out of its range | builders, `split_edge`, `make_prism` (null direction), `make_revolution` (angle, axis), `make_pipe`, offsets, fillets |
| `degenerate_edge` | the edge would be shorter than the tolerance | `make_edge`, `split_edge` |
| `vertex_off_curve` | a vertex given is farther from the end of the curve than allowed | `make_edge` |
| `empty_input` | nothing given (no edge, no face) | `make_wire`, `sew`, `sewn_shell`, sweeps, fillets |
| `duplicate_edge` | the same edge given twice | `make_wire` |
| `degenerate_edge_in_wire` | a degenerate edge given to a wire builder: they belong to face wires | `make_wire`, `make_wire_ordered` |
| `branching` | more than two edges meet at a vertex | `make_wire` |
| `disconnected` | the edges do not form one chain, or the faces one shell | `make_wire`, `sewn_shell`, `split_face`, sweeps |
| `null_surface` | no surface given | `make_face`, `sew`, `section`, `Model.set_face`, `write_step` |
| `unbounded_surface` | an infinite or empty parameter rectangle | `make_face` |
| `degenerate_surface` | the whole surface collapses (its four sides degenerate) | `make_face` |
| `wire_not_closed` | the boundary of a face is not a closed wire | `make_face` |
| `wire_in_use` | the wire already bounds a face, or is given twice | `make_face` |
| `edge_off_surface` | an edge farther than `pcurve_tol` from the surface; an operand with a face whose wires go beyond the box of its surface | `make_face`, `read_step`; booleans, `section`, `split`, `offset_solid`, `make_thick` |
| `crosses_seam` | an edge or a wire goes across the seam of a closed surface | `make_face` |
| `pcurve_approximation` | a pcurve could not reach `pcurve_tol` | `make_face`, sweeps, `make_pipe`, `offset_face`, `read_step` |
| `degenerate_wire` | a boundary encloses no area in (u, v) | `make_face`, `mesh`, `read_step` |
| `hole_outside_outer` | a hole is not inside the outer boundary | `make_face`, `split_face`, booleans, `read_step` |
| `shell_not_closed` | a solid needs closed shells | `make_solid`, booleans |
| `shell_not_orientable` | a solid needs shells oriented consistently | `make_solid`, `sewn_shell`, booleans |
| `zero_volume` | the shell encloses no volume | `make_solid`, booleans |
| `invalid_file` | a file that cannot be read, parsed or written, or holds no shape | `read_step`, `write_step`, `write_stl` |
| `unsupported_entity` | an entity of the file that the reader does not support (strict reading) | `read_step` |
| `non_generic_configuration` | a configuration the operation does not handle: tangent or coincident faces, a singular intersection, a blend wider than a face | booleans, fillets and chamfers, `make_pipe`, offsets, `mesh`, `classify` |
| `missing_pcurve` | a co-edge of a face has no pcurve | `mesh`, fillets, the IGES writer |
| `not_same_parameter` | an edge is not parametrized like its pcurves | `mesh` |
| `invalid_options` | an option out of its range: a degree, a number of samples, an angle of a mesh | `make_face` (`pcurve_degree`), `mesh` |
| `unsupported_version` | a file written in a newer version of its format than the reader knows | `read_brep` |
| `cancelled` | the caller asked the operation to stop (C++: the `stop` of its options); the model is left as it was | booleans, `section`, `split`, sweeps, `make_pipe`, fillets and chamfers, `mesh`, `read_step` |

The meanings come from `BuildErrc` in `gbs-brep/model.h`; the last column lists where the code is
raised in the sources (`gbs-brep/`, `gbs-io/`).

### Errors without a code

A few checks of the model raise `BRepError` without code (`code` is `None`, `shapes` is empty):
setting `unit_scale` to a value not finite or not positive, `append` of a model of another unit,
`set_instance` with a key that `new_part` did not give.

```{literalinclude} ../examples/concepts.py
:start-after: "# [no_code]"
:end-before: "# [/no_code]"
:dedent: 4
```

### Functions that raise in C++ too

In C++ most functions return a `BuildResult` and leave the choice to the caller; a few raise a
`BuildFailure` (the C++ exception that Python sees as `BRepError` with its code and shapes)
instead. In Python, where every failure raises, the difference shows only in what the functions
return:

- the accessors of `Model` (`m.vertex(id)` and the others) and the attributes (`name`,
  `set_name`, ...) raise `invalid_id` on a dead or invalid identifier;
- `copy_shape` raises `invalid_id` on a dead shape;
- `classify(model, face, uv)` and `classify(model, solid, point)` return a `Location` and raise
  `non_generic_configuration` when every ray they cast was capped; `classify_face` returns `None`
  in that case, and for a face without inside;
- `check` never raises.

## The strong guarantee

A builder that fails leaves the model unchanged: it validates everything before writing, or it
erases what it added (`brep_pr03_builders_wire.md` § 3.2). The operations built on copies record
the size of each table of the model and, on failure, erase every entity added since, including
when a step raised (`detail::rollback` in `gbs-brep/builders.h`).

```{literalinclude} ../examples/concepts.py
:start-after: "# [failure]"
:end-before: "# [/failure]"
:dedent: 4
```

The fillet of the first chapter with a radius too large: the operation fails, and the counts of
the model are those before it.

| Operation | Model unchanged on failure |
|---|---|
| builders: `make_vertex`, `make_edge`, `make_wire`, `make_wire_ordered`, `make_face`, `make_face_use`, `make_face_from_pcurves`, `make_solid`, `make_compound` | yes |
| `sew`, `sewn_shell`, `split_edge` | yes |
| booleans: `fuse`, `cut`, `common`, `boolean` | yes |
| sweeps: `make_prism`, `make_revolution`, `make_pipe` | yes |
| `offset_face`, `offset_solid`, `make_thick` | yes |
| `fillet`, `chamfer`, `fillet_full_round` | yes |
| `read_step` | yes (the unit of the model too) |
| `section` | no: its result is added to the model, and what it added before a failure stays; stopped on request, it erases what it added |
| `split`, `split_face` | no |

`section` and `split` record no table size and erase nothing on a failure
(`gbs-brep/section.h`, `gbs-brep/split.h`), except `section` when it is stopped on request. Even when it succeeds, `section` adds its vertices, edges, wires and compound
to the model, while it modifies neither operand:

```{literalinclude} ../examples/concepts.py
:start-after: "# [section]"
:end-before: "# [/section]"
:dedent: 4
```

### Entities named by a failed operation

After a failure that was rolled back, `BRepError.shapes` names entities of the model as it was
before the operation, alive after the rollback: in the fillet above, `EdgeId(42)` and
`EdgeId(41)`, a given edge and its neighbour where the blend is too wide. A fillet or a chamfer
names entities of the solid, a boolean those of its operands, a thickening the faces of the
solid whose offsets intersect or make an invalid solid; a sweep drops the entities of its
attempt. `shapes` is a tuple, empty or not: compare `list(error.shapes)` to a list.

## Limits

| Limit | Status | Source |
|---|---|---|
| `check` tests neither the self-intersection of a wire nor the intersection of two faces, nor the validity of the surfaces | below the target, below OpenCascade | `check.h`; `brep_core.md` § 5.4 |
| The geometric tests of `check` sample: 9 parameters per co-edge, 16 points per co-edge | gross errors only | `brep_pr06_check.md` § 3.4 |
| `check` does not report a face whose wires go beyond the box of its surface; the booleans, `section`, `split`, `offset_solid` and `make_thick` refuse it | below the target | `brep_silent_wrong_results.md` § 2.4, § 9 point 2 |
| `section`, `split` and `split_face` have no rollback | below the target | `gbs-brep/section.h`, `gbs-brep/split.h` |
| `BRepError.shapes` can name entities erased by the rollback | as observed | this page (`concepts.py`, `verify`) |
| `n_uv_polygon` cannot be set from Python | — | `python/gbsBindBrep.cpp` |

## See also

- [Checking and editing](../guide/04_checking_and_editing.md): `check` in use, editing shapes.
- [The data model](data_model.md), [Orientation](orientation.md), [Curves on faces](pcurves.md),
  [Tolerances](tolerances.md).
- [Limits](../limits.md).
- Design notes: [brep_pr06_check.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr06_check.md),
  [brep_pr03_builders_wire.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr03_builders_wire.md).
- [Python reference](../reference/python.md).
