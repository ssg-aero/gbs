# Building shapes

This chapter builds shapes from their parts: vertices, edges, wires, faces, shells, solids. It
then builds the five elementary solids (box, cylinder, cone, sphere, torus) by extruding and
revolving planar faces.

```{image} ../images/bd_elementary.png
:alt: A box, a cylinder, a cone, a sphere and a torus, one color per face
```

There is no `make_box`, `make_cylinder` or `make_sphere` in gbs. The elementary *surfaces* exist
(`gbs.Plane`, `gbs.CylindricalSurface`, `gbs.ConicalSurface`, `gbs.SphericalSurface`,
`gbs.ToroidalSurface`); a solid is made from faces on them, by sewing or by sweeping a planar face.

Every line of code below comes from the script
[`building.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/building.py),
which the tests run. It starts with (`math` imported):

```{literalinclude} ../examples/building.py
:start-after: "# [setup]"
:end-before: "# [/setup]"
```

Every builder takes the model first and returns the identifier of what it made. A builder that
fails raises `brep.BRepError`, whose `code` is a `brep.BuildErrc` and whose `shapes` lists the
entities at fault; the model is then left as it was.

## Vertices

A vertex is a point and a tolerance, the radius of a ball around the point. The tolerance is
1e-6 by default.

```{literalinclude} ../examples/building.py
:start-after: "# [vertices]"
:end-before: "# [/vertices]"
:dedent: 4
```

## Edges

An edge is a bounded part `[u1, u2]` of a 3D curve, from a vertex `v1` at `u1` to a vertex `v2` at
`u2`. The edge holds the bounds: the curve itself is not trimmed, and several edges can share it.
`make_edge` has five forms.

```{literalinclude} ../examples/building.py
:start-after: "# [edges]"
:end-before: "# [/edges]"
:dedent: 4
```

- From two points: a straight segment (a degree 1 B-spline parametrized by arc length) with two
  new vertices.
- From two vertices: the same segment, ending on the vertices given.
- From a curve: the edge covers the whole range of the curve. The vertices are made at its ends;
  when the ends are within the tolerance, the edge is closed and has a single vertex
  (`e5`, a full circle).
- From a curve, two parameters and two vertices: each vertex must lie within
  `max(tol, vertex.tol)` of its end of the curve. The tolerance of the vertex is then raised to
  contain the end of the curve, and to be at least that of the edge.
- From a curve and two parameters, without vertices: the vertices are made.

A curve without bounds, such as a line, needs its bounds:

```{literalinclude} ../examples/building.py
:start-after: "# [unbounded]"
:end-before: "# [/unbounded]"
:dedent: 4
```

A degenerate edge is reduced to a vertex: the pole of a sphere, the apex of a cone. It has no
curve. The face builders make these edges themselves where a face needs them, and the wire
builders refuse them (`degenerate_edge_in_wire`).

```{literalinclude} ../examples/building.py
:start-after: "# [degenerate]"
:end-before: "# [/degenerate]"
:dedent: 4
```

## Wires

A wire is a chain of co-edges: each co-edge is a use of an edge, in a sense, `Forward` (from `v1`
to `v2`) or `Reversed`. `make_wire` chains edges given in any order and in any sense:

```{literalinclude} ../examples/building.py
:start-after: "# [wire]"
:end-before: "# [/wire]"
:dedent: 4
```

- The ends closer than `max(tol, tol_a + tol_b)` are merged: the vertex of the smallest index
  survives, its point is not moved, its tolerance grows to contain the ends of the curves. Every
  edge of the model that pointed to a merged vertex is redirected to the survivor.
- The first edge given leads the wire, `Forward`; the senses of the others follow. Here `top` was
  drawn from left to right, so the wire runs it `Reversed`.
- The wire is closed when the chain is a cycle. An open chain gives an open wire.
- No edge is moved or trimmed, and the co-edges carry no curve in the parameter space of a
  surface (no *pcurve*): the wire is *free*. It gets its pcurves when it bounds a face.

`make_wire_ordered` takes the co-edges in their order and sense, and does not reorder them. Each
co-edge must end where the next one starts. An edge can be used twice, once in each sense: it is
then the seam of a closed surface. The side of a cylinder is bounded by its two circles and by
the seam that joins them:

```{literalinclude} ../examples/building.py
:pyobject: circle_edge
```

```{literalinclude} ../examples/building.py
:start-after: "# [ordered]"
:end-before: "# [/ordered]"
:dedent: 4
```

A third use of an edge, or two uses in the same sense, is refused:

```{literalinclude} ../examples/building.py
:start-after: "# [ordered_error]"
:end-before: "# [/ordered_error]"
:dedent: 4
```

## Faces on a whole surface

`make_face(model, surface)` makes the face that covers the whole rectangle of parameters of the
surface: its *natural* bounds. Its wire has four co-edges, one per side of the rectangle, turning
counter-clockwise in (u, v). Each edge lies exactly on the surface: its 3D curve is the image of
its pcurve by the surface.

The face finds out whether the surface closes on itself or collapses to a point
([`surface_closure`](03_exploring.md#surfaces)), and builds its topology accordingly:

- a side reduced to a point (pole, apex) becomes a degenerate edge;
- two opposite sides that meet (a cylinder closing in u) become one edge, the *seam*, used twice;
- corners within the tolerance share a vertex.

```{literalinclude} ../examples/building.py
:pyobject: surfaces
```

```{literalinclude} ../examples/building.py
:pyobject: topology
```

```{literalinclude} ../examples/building.py
:start-after: "# [natural]"
:end-before: "# [/natural]"
:dedent: 4
```

| Surface | Vertices | Edges | Seams | Degenerate edges | Closed alone |
|---|---|---|---|---|---|
| plane | 4 | 4 | 0 | 0 | no |
| cylinder | 2 | 3 | 1 | 0 | no |
| cone, to its apex | 2 | 3 | 1 | 1 | no |
| sphere | 2 | 3 | 1 | 2 | yes |
| torus | 1 | 2 | 2 | 0 | yes |

"Closed alone" says whether the shell of that one face is closed. A seam is used twice by its
face, and a degenerate edge counts for no use: the sphere and the torus are closed shells of a
single face.

```{image} ../images/bd_natural.png
:alt: The natural faces of a plane, a cylinder, a cone, a sphere and a torus, their seams in red and their degenerate edges as yellow points
```

## Faces bounded by wires

`make_face(model, surface, outer, holes)` bounds a surface by a closed wire and by holes, each a
closed free wire whose edges lie on the surface. Here a plate with a round hole and a triangular
one:

```{literalinclude} ../examples/building.py
:pyobject: polygon_wire
```

```{literalinclude} ../examples/building.py
:pyobject: circle_wire
```

```{literalinclude} ../examples/building.py
:start-after: "# [holes]"
:end-before: "# [/holes]"
:dedent: 4
```

For every co-edge, `make_face` computes the pcurve:

- when the 3D curve of the edge is a `CurveOnSurface` on this very surface object, its 2D curve is
  the pcurve, exact;
- when the surface is a `gbs.Plane` and the curve a B-spline (a straight edge is one), the pcurve
  is exact too: its poles are mapped into the plane (and checked within the box of the plane);
- otherwise the edge is sampled, the samples are projected on the surface and interpolated at the
  parameters of the edge, until the pcurve is within `pcurve_tol` (1e-5) of the edge. The
  tolerance of the edge is raised to the deviation measured.

The wires need no particular sense. `make_face` turns the outer wire counter-clockwise in (u, v)
and the holes clockwise, by reversing the order and the senses of their co-edges; it never turns
the surface. Each hole must lie inside the outer wire. The wires given become the wires of the
face: a wire bounds one face only.

On a closed surface the pcurves are made continuous across the seam. An edge or a wire that goes
around the seam is refused (`crosses_seam`): split it at the seam first. At a pole or an apex,
where two consecutive co-edges meet in 3D but not in (u, v), `make_face` inserts a degenerate edge
between them.

### The box of the surface

The elementary surfaces are not bounded in their **open directions**: a `gbs.Plane` in u and v, a
cylinder and a cone along their axis (v). Their box is only a working rectangle. When the wires
go beyond it, `make_face` builds the face on a copy of the surface whose box covers them, with a
tenth of their extent on each side; the surface given is never changed. Within the box, the face
shares the surface given. As in CATIA, SolidWorks or OpenCascade, a plane is bounded by the wires
of its face only:

```{literalinclude} ../examples/building.py
:start-after: "# [beyond]"
:end-before: "# [/beyond]"
:dedent: 4
```

So `face.surface is plane` holds only when the wires fit in the box of the plane. The **closed
directions** stay bounded by the box: the angle of a cylinder, a cone, a sphere or a torus (a
cylinder whose box covers half a turn takes no wire beyond it). A cone is not continued past its
apex, where it would go on into its second sheet. The other surfaces, B-splines, surfaces of
revolution and offset surfaces, are bounded by their box. A wire beyond a bound is refused
(`edge_off_surface`) with the message "edge beyond the bounds of the surface", whatever its curves.

### From loops of 2D curves

`make_face_from_pcurves` takes the boundaries as loops of 2D curves in the (u, v) space of the
surface. Each curve becomes an edge whose 3D curve is a `CurveOnSurface`, so that every pcurve is
exact. This is the path of the operations that compute their boundaries in (u, v), such as the
intersections of the booleans.

```{literalinclude} ../examples/building.py
:start-after: "# [pcurves]"
:end-before: "# [/pcurves]"
:dedent: 4
```

```{image} ../images/bd_trimmed.png
:alt: Left, a rectangular plate with a round hole and a triangular hole; right, a part of a cylinder with a round window, bounded by curves of its (u, v) space
```

### The sense of the face: `make_face_use`

`make_face` turns the outer wire counter-clockwise around the normal of the surface, and so
loses the sense in which the wire was given. `make_face_use` builds the same face and returns a
`FaceUse`: `Reversed` when the outer wire had to be turned. Composed with the use, each co-edge
keeps the sense it was given, which is what a reader of files needs (a STEP face whose
`same_sense` is false).

```{literalinclude} ../examples/building.py
:start-after: "# [face_use]"
:end-before: "# [/face_use]"
:dedent: 4
```

The wire of the cylinder side above, built with `make_wire_ordered`, turns counter-clockwise in
(u, v): its `make_face_use` is `Forward`.

## Options of the faces

`brep.MakeFaceOptions` sets how faces are made from wires:

| Option | Default | Meaning |
|---|---|---|
| `tol` | 1e-6 | tolerance of the face; the edges are raised to it at least |
| `pcurve_tol` | 1e-5 | largest distance between a projected pcurve, on the surface, and its edge |
| `pcurve_degree` | 3 | degree of the projected pcurves (1 at least) |
| `n_samples_min` | 9 | samples of an edge to start the projection |
| `n_samples_max` | 1025 | samples at most; beyond, `pcurve_approximation` |
| `sense` | `Forward` | sense of the wires, for a seam between two poles |

A circle on a plane given as a B-spline patch is not a curve on that surface: its pcurve is
projected. Its edge gets the tolerance of the deviation measured; a tighter `pcurve_tol` gives a
pcurve closer to the edge, and the edge keeps the tolerance of the face.

```{literalinclude} ../examples/building.py
:start-after: "# [options]"
:end-before: "# [/options]"
:dedent: 4
```

The surface is closed, for the face, when it closes within `max(tol, pcurve_tol)`. `sense` only
matters for a co-edge that runs along the seam from one pole to the other (a half sphere bounded
by its seam).

## Sewing faces into shells

`sew` joins faces made apart into shells. Each face of a cube below is the natural face of a
plane: it has its own four edges and four vertices.

```{literalinclude} ../examples/building.py
:pyobject: cube_faces
```

```{literalinclude} ../examples/building.py
:start-after: "# [sew]"
:end-before: "# [/sew]"
:dedent: 4
```

Two free edges are merged when their ends coincide within `tol` and when each curve stays within
`tol` of the other, measured on `n_samples` points (10) both ways. The pairs are merged from the
closest to the farthest, each edge once, so that the result is always manifold. The edge of the
smaller id survives with its curve; the co-edge of the other is redirected to it, and its pcurve
is rebuilt in the parameter of the survivor. The vertices at the merged ends are merged in the same
way. The faces are then grouped into one shell per connected component, oriented consistently.

The `SewReport` describes what happened:

| Field | Content |
|---|---|
| `shells` | one shell per connected component of faces |
| `merged` | the pairs (survivor, absorbed edge) |
| `free_edges` | the edges used once after sewing |
| `rejected` | pairs whose ends coincide but whose curves part by more than `tol` |
| `ambiguous` | valid pairs left aside because one edge was already sewn |
| `orientable` | false when a component cannot be oriented (a Möbius strip) |

`sew` orients the faces relative to each other only: the face of the smallest id is kept
`Forward`. Here its normal points into the cube, so the signed volume of the shell is negative.
The sense outwards is decided by `make_solid`.

Nothing is moved: a gap between the faces is absorbed in the tolerances of the edges and
vertices. Two squares 4e-4 apart are not sewn at the default tolerance, and are at 1e-3; the
merged edge takes the tolerance of the gap:

```{literalinclude} ../examples/building.py
:start-after: "# [gap]"
:end-before: "# [/gap]"
:dedent: 4
```

`sew` fails only on invalid input (no face, a dead face, a tolerance not > 0, a face without
pcurves). Otherwise it returns its report, even when nothing could be sewn.

### `sewn_shell`

`sewn_shell` makes the natural face of each surface and sews them into one shell. It fails, and
erases every face it made, when the faces do not sew into one shell (`disconnected`) or into an
orientable one (`shell_not_orientable`). A capsule is a cylinder and two half spheres:

```{literalinclude} ../examples/building.py
:start-after: "# [sewn_shell]"
:end-before: "# [/sewn_shell]"
:dedent: 4
```

Only the two circles are sewn: each seam is used twice by its own face, and the poles are
degenerate edges, so neither is a free edge. The volume is exact to the rounding: 10.471975511965976.

```{literalinclude} ../examples/building.py
:start-after: "# [sewn_error]"
:end-before: "# [/sewn_error]"
:dedent: 4
```

The faces are made with the tolerance `min(tol, 1e-6)`: a sewing tolerance wider than a thin face
does not collapse the face.

```{image} ../images/bd_sewing.png
:alt: Left, the six faces of a cube drawn apart; right, the sewn cube in transparency with a cube-shaped cavity inside
```

## Solids and compounds

`make_solid(model, outer, voids)` bounds a solid by a closed shell and by cavities. Each shell must
be closed and consistently oriented, and enclose a volume. The outer shell is turned outwards (a
positive signed volume) and each cavity inwards (negative), by reversing all the face uses of the
shell when needed: a face is never turned alone.

```{literalinclude} ../examples/building.py
:start-after: "# [solid]"
:end-before: "# [/solid]"
:dedent: 4
```

`make_solid` does not check that a cavity lies inside the outer shell. `check` does
(`void_outside_outer`, see [Checking and editing](04_checking_and_editing.md)).

`make_compound` groups any shapes, compounds included. It keeps them as given: no duplicate is
removed, and an empty compound is accepted.

```{literalinclude} ../examples/building.py
:start-after: "# [compound]"
:end-before: "# [/compound]"
:dedent: 4
```

## The elementary solids

The five elementary solids are planar faces swept: `make_prism` extrudes a face into a solid,
`make_revolution` revolves it around an axis (a full turn by default). Each returns a
`SweepResult`, whose `shape` holds the solid.

```{literalinclude} ../examples/building.py
:pyobject: solid_of
```

```{literalinclude} ../examples/building.py
:pyobject: polygon_face
```

```{literalinclude} ../examples/building.py
:pyobject: disk_face
```

```{literalinclude} ../examples/building.py
:pyobject: box
```

```{literalinclude} ../examples/building.py
:pyobject: cylinder
```

```{literalinclude} ../examples/building.py
:pyobject: cone
```

```{literalinclude} ../examples/building.py
:pyobject: sphere
```

```{literalinclude} ../examples/building.py
:pyobject: torus
```

```{literalinclude} ../examples/building.py
:start-after: "# [elementary]"
:end-before: "# [/elementary]"
:dedent: 4
```

The sweeps keep the elementary surfaces: the side of the cylinder is a `CylindricalSurface`, the
sphere a `SphericalSurface`, the torus a `ToroidalSurface`, the side of the cone a
`ConicalSurface`. The base of the cone, the revolution of a segment normal to the axis, is a
`Plane`, as the disks of the cylinder. The volumes are those of the formulas within 1e-7; the cylinder is the
farthest (6e-8), its disks being bounded by projected pcurves. Sweeps have their own chapter:
[Sweeps](05_sweeps.md).

## Errors

The codes of `BuildErrc` raised by the builders of this chapter:

| Code | Raised when |
|---|---|
| `invalid_tolerance` | a tolerance is not finite or not > 0 |
| `invalid_id` | a dead or invalid identifier is given |
| `unbounded_curve` | an edge on a curve without bounds, its bounds not given |
| `invalid_bounds` | `u1 < u2` fails, or the bounds leave the range of the curve |
| `degenerate_edge` | a segment shorter than the tolerance; a curve that stays within the tolerance of its start |
| `vertex_off_curve` | a vertex given is farther than `max(tol, vertex.tol)` from its end of the curve |
| `empty_input` | no edge, no face, no surface |
| `duplicate_edge` | an edge given twice to `make_wire`; used twice in the same sense by `make_wire_ordered` |
| `degenerate_edge_in_wire` | a degenerate edge given to a wire builder |
| `branching` | more than two edges meet at a vertex of `make_wire` |
| `disconnected` | the edges do not form one chain; the faces of `sewn_shell` do not sew into one shell |
| `null_surface` | no surface |
| `wire_not_closed` | a face bounded by an open wire |
| `wire_in_use` | a wire that bounds a face already, or given twice |
| `edge_off_surface` | an edge farther than `pcurve_tol` from the surface, or beyond the bounds of the surface (a closed direction, a cone past its apex, a B-spline, revolution or offset surface) |
| `crosses_seam` | an edge or a wire that goes around the seam of a closed surface |
| `pcurve_approximation` | a pcurve not within `pcurve_tol` after `n_samples_max` samples |
| `degenerate_wire` | a boundary that encloses no area in (u, v) |
| `hole_outside_outer` | a hole not inside the outer wire |
| `invalid_options` | `pcurve_degree` below 1 |
| `shell_not_closed` | `make_solid` on an open shell |
| `shell_not_orientable` | `make_solid` on a shell whose faces are not oriented consistently; `sewn_shell` on faces that sew into such a shell |
| `zero_volume` | `make_solid` on a shell that encloses no volume |

```{literalinclude} ../examples/building.py
:start-after: "# [face_error]"
:end-before: "# [/face_error]"
:dedent: 4
```

## Limits

| Limit | Status | Source |
|---|---|---|
| No edge is cut by the sewing: a T junction, a vertex on an edge, a partial overlap stay free | below the target; OCCT does the same without its *cutting* option | design note `brep_pr07_sew.md` § 4 |
| Closed edges are sewn only when their start points coincide | below the target | design note `brep_pr07_sew.md` § 4 |
| An edge or wire around the seam of a closed surface is refused; split it first | below the target | design note `brep_pr05_face_wire.md` § 3.3, § 4 |
| A `CurveOnSurface` wrapped in a `CurveTrimmed` or `CurveReversed`, or on an equal but distinct surface, gets a projected pcurve, not an exact one | below the target | design note `brep_pr05_face_wire.md` § 3.1 |
| `make_solid` does not check that the cavities lie inside the outer shell, nor that they do not intersect | below the target; `check` reports a cavity outside | design note `brep_pr08_solid.md` § 3.3, § 7 |
| `make_wire` merges in O(s²) on the vertices of the wire and redirects every edge of the model at each merge; `make_face` looks for its wires in every face of the model | accepted cost | design notes `brep_pr03_builders_wire.md` § 8, `brep_pr05_face_wire.md` § 8 |
| No `make_box`, `make_cylinder`… : the elementary solids are built by sweeps | by design | this chapter |
| A face whose wires go beyond the box of an elementary surface holds its own copy of it: two such faces on one plane write two planes in STEP and in the exact files | by design | design note `brep_pcurve_unbounded_primitives.md` § 5 |
| A face whose wires go beyond the box of its surface, built by hand (`Model.set_face`) or read from a file written before the elementary surfaces were unbounded (November 2026) on a surface that the reading does not grow: `check` does not report it; the booleans, `section`, `split`, `offset_solid` and `make_thick` refuse it with `edge_off_surface` (see [Booleans](06_booleans_sections.md#errors)). `read_brep` grows the planes, cylinders and cones of such a file as `make_face` does ([Data exchange](11_data_exchange.md#exact-files-of-a-model)) | below the target | design note `brep_silent_wrong_results.md` § 2 |

## See also

- [The data model](../concepts/data_model.md): vertices, edges, co-edges, wires, faces, shells.
- [Orientation](../concepts/orientation.md): co-edges, face uses, the sense of a shell.
- [Curves on faces (pcurves)](../concepts/pcurves.md) and [Tolerances](../concepts/tolerances.md).
- [Builders and sewing](../architecture/builders_and_sewing.md): how the builders and the sewing
  work, and why.
- [Exploring](03_exploring.md) and [Checking and editing](04_checking_and_editing.md).
- The [Python reference](../reference/python.md).
