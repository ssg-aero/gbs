# How builders and sewing work

This page explains how the builders of `gbs-brep/builders.h` and the sewing of `gbs-brep/sew.h`
work: the steps of each algorithm, the decisions taken and their reasons. The decisions come from
the design notes of the BREP kernel (in French), cited by section; where a note was superseded by
a later review, the code is described, and the review cited. The use of these functions is shown
in [Building shapes](../guide/02_building_shapes.md).

## Common rules

1. **Errors are values.** Every builder returns a `BuildResult<Id>`, that is a
   `std::expected<Id, BuildError>`. A failure that can be foreseen (edges that do not chain, an
   edge off its surface) is a value the caller tests, with a `BuildErrc` code, a message and the
   entities at fault. `unwrap()` turns it into an exception; Python raises `brep.BRepError`.
   Exceptions are kept for programming errors, such as reading a dead identifier. *Reason:* one
   convention for the readers of files and the sewing, which try and go on, and for the callers
   who want exceptions (design note `brep_pr03_builders_wire.md` § 3.1, which replaces question 13
   of `brep_core.md`).
2. **Strong guarantee.** A builder that fails leaves the model as it was. Each builder validates
   everything before its first write, or computes on copies (`make_face` computes its pcurves on
   copies of the co-edges), or erases what it added (`make_face_from_pcurves`, `sewn_shell`).
   Erased entities leave tombstones: the tables of the model do not shrink until `compact`
   (`brep_pr03_builders_wire.md` § 3.2; `step_pr05_ordered_wire.md` § 3.3).
3. **Geometry is never moved.** No builder changes a curve or a surface. Gaps are absorbed in
   the tolerances of the edges and vertices, which only grow (`brep_core.md` § 4.3).
4. **Tolerances in order.** Each builder keeps `vertex.tol ≥ edge.tol ≥ face.tol`, raising the
   vertices to contain the ends of the curves (`brep_core.md` § 4.1). See
   [Tolerances](../concepts/tolerances.md).

## Edges and wires

### `make_edge`

1. Check the curve, the tolerance, and the bounds: finite, `u1 < u2`, inside the range of the
   curve within `knot_eps`. A parameter beyond `max / 16` denotes a curve without bounds, such
   as a line (`unbounded_curve`).
2. Without vertices given: refuse a curve that stays within `tol` of its start, sampled at the
   quarters (`degenerate_edge`); make one vertex at each end, a single one when the ends are
   within `tol` (a closed edge).
3. With vertices given: each must lie within `max(tol, vertex.tol)` of its end of the curve
   (`vertex_off_curve`); its tolerance is then raised to contain that end and to be at least
   `tol`. An edge shorter than `tol` is accepted: its ends are given (readers of files, splitting
   of edges) (`brep_pr03_builders_wire.md` § 8, comment 6).

The edge shares the curve it is given: it is neither copied nor trimmed (§ 3.4).

### `make_wire`

1. **Validate**: at least one edge, all alive, no edge twice, no degenerate edge.
2. **Merge the vertices** of the ends (union-find): two ends merge when
   `‖pa − pb‖ ≤ max(tol, tol_a + tol_b)`, the closest pairs first. A merge that would join the
   two ends of an edge shorter than the merge distance is skipped: the short edge keeps its two
   vertices.
3. **Chain** on the merged vertices: more than two edges at a vertex is `branching`; more than
   one component, or other than 0 or 2 free ends, is `disconnected`. No free end: the wire is
   closed.
4. **Orient**: the first edge given is `Forward` and, for a cycle, leads the wire; an open chain
   is turned so that it holds.
5. **Write**: every edge *of the model* that pointed to an absorbed vertex is redirected to the
   survivor, then the absorbed vertices are erased. The survivor is the vertex of the smallest
   index; its point is not moved; its tolerance grows to contain the ends of the curves.

Decisions (`brep_pr03_builders_wire.md`):

- The criterion `max(tol, tol_a + tol_b)`: two vertices whose balls already overlap are the same
  point for the model (§ 4).
- The survivor is not moved. OCCT moves it to the barycentre and takes a tolerance that holds
  both; keeping a point of the input makes the result predictable (§ 7, point 3).
- Every edge of the model is redirected, not only those of the wire: otherwise an edge outside
  the wire would point to a tombstone (§ 3.5, point 5). The cost is one pass on the edges of the
  model for each wire that merges (§ 8: 0.93 s for 10 000 wires), accepted.
- Degenerate edges are refused: they belong to the boundaries of faces, which the face builders
  make themselves (§ 3.5).
- The short edge kept whole: merging its two ends made it closed and the wire branching (§ 8,
  comment 4).

### `make_wire_ordered`

The co-edges are taken in their order and sense (a STEP `edge_loop`). Each must end where the
next starts, the same vertex or vertices within `max(tol, tol_a + tol_b)`, then merged as in
`make_wire`. An edge may be used twice in opposite senses: the seam of a closed surface. A third
use, or two in the same sense, is `duplicate_edge` (`step_pr05_ordered_wire.md` § 3.1).

## Natural faces: `make_face(surface)`

1. Check the bounds of the surface: finite, a rectangle that is not empty.
2. `surface_closure(surface, tol)`: sample the four sides of the rectangle (9 points each) to
   find the closed directions and the sides that collapse to a point. Refuse a surface whose
   four sides collapse (`degenerate_surface`).
3. Evaluate the four corners; group the corners within `tol` (one vertex each group, its
   tolerance covering the gaps).
4. Make the four sides, counter-clockwise in (u, v): `v = v1` (u increasing, `Forward`),
   `u = u2` (`Forward`), `v = v2` (`Reversed`), `u = u1` (`Reversed`). Each pcurve is a degree 1
   B-spline whose knots `[t1, t1, t2, t2]` repeat the parameter of the edge; each 3D curve is the
   `CurveOnSurface` of that pcurve.
5. A collapsed side becomes a degenerate edge (no curve), which keeps its pcurve on the co-edge.
   A closed direction makes one edge for both opposite sides: the seam, used `Reversed` with the
   pcurve `u = u1` and `Forward` with the pcurve `u = u2`.
6. Write the face, `natural_bounds = true`.

Decisions (`brep_pr04_face_natural.md`):

- **Closure found numerically**, without a virtual method on `Surface`: it works on every
  surface, B-spline, revolution, offset or elementary, without knowing its kind. A closure
  between two samples can be missed; the count of samples is a parameter (§ 3.1; `brep_core.md`
  question 7).
- **A degenerate side is never a seam**: the two poles of a sphere would otherwise be taken for
  a seam (§ 3.1, § 4).
- **`CurveOnSurface` for every surface**, B-splines included, rather than their iso curves: one
  path, exact by construction (no deviation); the conversion to B-splines is left to the
  writers of files (§ 3.2).
- **The degenerate edge keeps its pcurve**: it bounds the face in (u, v) (§ 3.3).

The result, for the elementary surfaces, is the table of
[Building shapes](../guide/02_building_shapes.md#faces-on-a-whole-surface) (`brep_pr04_face_natural.md` § 2).

## Faces bounded by wires: `make_face(surface, outer, holes)`

1. **Validate**: the options, the bounds of the surface, each wire alive, closed (its flag and
   `is_closed`), without pcurves, bounding no face, without degenerate edges, given once.
2. **Closure** of the surface, at `max(tol, pcurve_tol)`.
3. **The box.** The open directions of the elementary surfaces are not bounded: a `Plane` in u
   and v, a cylinder and a cone in v. `detail::unbounded_box` measures the parameters of the wires
   on the surface (64 points per edge, those on the surface within `max(tol, pcurve_tol)`); if
   they leave the box in an open direction, the face is built on a copy of the surface
   (`with_box`) whose box covers them, a tenth of their extent wider on each side (as the box of a
   face read from STEP), never past the apex of a cone. Otherwise the surface given is shared. The
   surface given is never changed. The closed directions (the angle of a cylinder, a cone, a
   sphere, a torus) and the other surfaces (B-spline, revolution, offset) stay bounded: a pcurve
   beyond their box is `edge_off_surface`, "edge beyond the bounds of the surface"
   (`PCurveErrc::BeyondBounds`). This path is that of `make_face`, `make_face_use` and
   `make_face_from_pcurves` (design note `brep_pcurve_unbounded_primitives.md` § 3, § 4).
4. **Pcurves**, computed on copies of the co-edges, the wires left untouched:
   - *extraction*: when the 3D curve of the edge is a `CurveOnSurface` on this very surface
     object, its 2D curve is the pcurve, exact;
   - *plane*: when the surface is a `Plane` and the curve a B-spline, the poles of the curve
     mapped into the plane give an exact pcurve (`plane_pcurve`), checked within the box at 257
     points;
   - *projection*: otherwise the edge is sampled (`n_samples_min` points), the samples are
     projected on the surface, made continuous across the seams and at the poles, and
     interpolated at the parameters of the edge. The deviation is measured at the middles, the
     quarters and the top of the parabola through them; while it exceeds `pcurve_tol`, the
     sampling is doubled (`n ← 2n − 1`) up to `n_samples_max`. A sample farther than
     `pcurve_tol` from the surface is `edge_off_surface`; a jump across the seam is
     `crosses_seam`.
5. **Sides of the seam.** A co-edge lying on the seam of a closed direction can be on either
   side. It takes the side of the neighbour it touches, unless that junction is a pole; it is
   repeated until nothing changes. A co-edge left undecided goes opposite to the other use of its
   edge; else an exact pcurve stays where it is; else the side follows `sense`. An exact pcurve
   moved to the other side is shifted by one period and stays exact.
6. **Poles.** Where two consecutive co-edges meet at the same vertex but not at the same (u, v),
   differing in one coordinate where the surface is singular (a pole, an apex), a degenerate
   co-edge is inserted between them.
7. **Continuity and sense.** Consecutive pcurves must meet: a jump of more than half the range
   is `crosses_seam` in a closed direction, `pcurve_approximation` in an open one. The signed area
   of each wire in (u, v) decides its sense: the outer wire is turned counter-clockwise, the holes
   clockwise, by reversing the order and the senses of their co-edges. A wire of no area is
   `degenerate_wire`.
8. **Holes inside.** The points of each hole must lie inside the outer wire (`UVRegion`), else
   `hole_outside_outer`.
9. **Write**: the co-edges of the wires receive their pcurves (and their new order); each edge
   tolerance becomes `max(tol, deviation, options.tol)`, the vertices follow; the face is added,
   `natural_bounds = false`. The degenerate edges inserted at step 6 are erased if a later step
   fails.

Decisions (`brep_pr05_face_wire.md` unless stated):

- **Planes unbounded, as in CATIA, SolidWorks and OpenCascade** (issue #260): a `Plane` accepted
  a B-spline edge beyond its box and refused a circle there. A copy with a larger box keeps the
  invariant that the pcurves of a face lie in the rectangle of its surface; the cost is a face
  that no longer shares the surface object, so that two faces beyond the box of one plane write
  two planes (`brep_pcurve_unbounded_primitives.md` § 5). `unify_faces` still recognizes two
  copies of a plane as one surface, by their geometry.

- **Identity of the surface by pointer** for the exact extraction: two equal but distinct
  surfaces go through the projection. A `CurveOnSurface` wrapped in a `CurveTrimmed` or
  `CurveReversed` is not recognized either, and is projected: correct, but approximate (§ 3.1).
- **Projection by Gauss-Newton** from the previous (u, v), a global search for the first sample
  and when the seeded one fails: a few evaluations per point instead of hundreds (§ 3.2).
- **No unwrapping beyond the bounds** of a periodic parameter: a B-spline evaluated outside its
  domain raises in gbs. The pcurves stay in the rectangle, and a wire around the seam is refused:
  it must be split at the seam first (§ 3.3, § 4).
- **Interpolation at the parameters of the edge**: the pcurve is parametrized like the edge, and
  `S(pcurve(t_i)) = C(t_i)` holds exactly at the samples (§ 3.4). The deviation was first
  measured at the middles only, which left the tolerance of the edge 9 % under the true gap for a
  circle; the quarters and the top of the parabola bring it within 0.02 % (§ 9).
- **Sense by the signed area, never by turning the face**: the shell, which would tell the sense
  of the face, is not known yet (§ 3.5).
- **The wire given becomes the wire of the face**: it receives the pcurves in place, so a wire
  bounds one face only. Two faces that share edges are built from two wires on the same edges
  (§ 3.6). Looking for the wire in every face of the model costs 0.23 s for 10 000 faces,
  accepted (§ 8).
- **Closure at `max(tol, pcurve_tol)`**: edges are accepted on the surface within `pcurve_tol`,
  so a surface open by less than that must have a seam, or a pcurve jumps across the rectangle
  (§ 8, comment 2).
- **Seam sides by the neighbours, then opposite to the other use** (`step_pr05_ordered_wire.md`
  § 3.2); **an exact pcurve on the seam can move** by a period (§ 8, comment 5); **`sense`
  decides a co-edge between two poles**, as on a half sphere bounded by its seam, which was
  otherwise always put at u1 and gave a zero volume (§ 8, comment 1).
- **Holes tested against a refined polygon**: a coarse polygon first; a point of a hole within
  two sags of it is decided on a polygon refined to a sag of 1e-7 of its box, built at most once.
  The inscribed polygon of 16 points per co-edge cut convex arcs (a hole at 0.99 R refused) and
  overhung concave ones (a hole outside accepted) (§ 8, comment 3).
- **Overlapping holes are not tested** here; `check` reports them (§ 3.5).

### `make_face_from_pcurves`

Each 2D curve becomes an edge whose 3D curve is `CurveOnSurface(curve, surface)`; each loop
becomes a wire by `make_wire` (its vertices merged within `options.tol`); then
`make_face(surface, outer, holes)` extracts every pcurve exactly. On failure every entity made is
erased (`brep_pr05_face_wire.md` § 3.7). It is the path of the operations that compute their
boundaries in (u, v).

### `make_face_use`

`make_face` turns the outer wire counter-clockwise in (u, v), around the normal of the surface.
STEP orients it counter-clockwise around the normal of the face, which is opposite when
`same_sense` is false. `make_face_use` builds the same face and returns its use, `Reversed` when
the outer wire was turned: composed with the use, every co-edge keeps the sense it was given, so
that two neighbouring faces run their common edge in opposite senses
(`step_pr05_ordered_wire.md` § 3.4).

## Sewing: `sew(faces)`

1. **Candidates**: the free edges of the faces (used once, not degenerate). Each gets its
   bounding box, grown by `tol`; the boxes are sorted along x.
2. **Pairs**: for boxes that overlap (a sweep along x), the ends must coincide within `tol`, in
   the same or the opposite sense. Then `n_samples` points of each curve are projected on the
   other, both ways; the pair is valid if every distance is within `tol`, else it is listed in
   `rejected`.
3. **Merge**, the closest pairs first, each edge once; a valid pair whose edge is already sewn
   goes to `ambiguous`. The edge of the smaller id survives with its curve. The co-edge of the
   absorbed edge is redirected to it, its sense composed with the relative sense, its pcurve
   rebuilt in the parameter of the survivor. The vertices at the matched ends are merged
   (union-find, the smaller id survives, its point not moved), every edge of the model
   redirected. The edge tolerance becomes `max(tol₁, tol₂, distance, pcurve deviation)`; the
   vertices grow to contain the ends of the curves.
4. **Orient**: the faces are grouped by connected component; from the face of the smallest id,
   `Forward`, a breadth-first walk gives each neighbour the sense that makes the two uses of their
   common edge opposite. A face reached with two contrary senses makes the component not
   orientable (`orientable = false`); its shell is made all the same. One shell per component, its
   `closed` flag computed.

`sew` fails only on invalid input; otherwise it returns its `SewReport`, even when nothing was
sewn.

Decisions (`brep_pr07_sew.md`):

- **No edge is cut** (question 12 of `brep_core.md`): T junctions, a vertex on an edge, partial
  overlaps stay free. OCCT's `BRepBuilderAPI_Sewing` does the same without its *cutting* option.
  Measuring the distance **both ways** is what rejects partial overlaps: a short edge on a long
  one passes one way only (§ 3.1).
- **The sense of two closed edges** (circles) is decided by the sign of the dot product of their
  tangents at their common start: the distance between the curves does not depend on the sense.
  A first version chose the sense of the smaller distance, which the rounding decided (§ 3.1).
- **Two edges of the same face may be sewn**: that is how a face that wraps around gets its seam
  (§ 3.1).
- **Greedy, closest first, each edge once**: the result is always manifold; the conflicts are
  reported in `ambiguous` (§ 3.2). There is no `allow_non_manifold` option (§ 4).
- **The pcurve of the absorbed edge is composed, not reparametrized**: `q(t) = p₂(φ(t))`, where
  `φ(t)` is the parameter of the projection of `C₁(t)` on `C₂`. An affine reparametrization is
  wrong as soon as the two curves are parametrized differently (an angular circle and a rational
  one). The two ends of `φ` are pinned and each sample starts from the previous one, so that `φ`
  stays continuous and monotonic on a closed curve (§ 3.3). When the face is on a plane and the
  survivor is a B-spline, its pcurve is computed exactly instead (`plane_pcurve` in `sew.h`). The deviation is measured as for the
  projected pcurves, the quarters and the parabola included (§ 7, comment 1).
- **Relative orientation only**: the sense outwards needs the signed volume, which is the work of
  `make_solid` (§ 3.5).
- **A deterministic order**: the uses of the edges are kept in a `std::map`, in the order of the
  edge ids; the order of the faces in the shells does not depend on the standard library (§ 7,
  comment 2).

### `sewn_shell`

`sewn_shell(surfaces)` makes the natural face of each surface, with the tolerance
`min(tol, 1e-6)`, and sews them. It fails when a surface makes no face, when the faces sew into
more than one shell (`disconnected`) or into a shell that is not orientable
(`shell_not_orientable`), and then erases every entity it made. *Reason:* the faces are exact; a
sewing tolerance wider than a thin face (a blunt trailing edge) would otherwise collapse its sides.
No design note covers `sewn_shell`; this is the contract written in `gbs-brep/sew.h`.

## Solids: `make_solid(outer, voids)`

1. For each shell, the outer one and each cavity: alive, given once, its faces alive, closed
   (`shell_not_closed`), consistently oriented (`shell_not_orientable`), with a signed volume
   that is finite and not zero (`zero_volume`).
2. **Write**: reverse every face use of the outer shell if its volume is negative, of a cavity if
   its volume is positive; set the `closed` flag of each shell; add the solid.

Decisions (`brep_pr08_solid.md`):

- **Orientation by the signed volume**, `V = ⅓ ∮ S · n dA`. OCCT orients a solid by classifying a
  point at infinity (`BRepLib::OrientClosedSolid`); the volume is simpler to write with what gbs
  offers and robust on trimmed faces (§ 3.1; `brep_core.md` § 6.4). The volume was first a
  midpoint rule on a grid in (u, v); it is now an integral on the boundaries of each face (the
  theorem of Green, Gauss-Legendre quadratures), exact on planar faces with straight pcurves,
  holes included (`brep_volume_faces_with_holes.md` § 3.1).
- **Whole shells are turned**, never a face alone, never the geometry. A shell that is not
  consistently oriented is refused: the sewing or the caller must fix it (§ 3.2).
- **The cavities are oriented, their inclusion is not checked**: it needs the classification of
  a point against a solid. `check` reports a cavity outside its solid (`void_outside_outer`);
  `make_solid` still does not (§ 3.3, § 7; `brep_core.md` question 15).
- **Strong guarantee**: every volume is computed before the first write; a failing cavity leaves
  the outer shell as it was (§ 3.4).

### `make_compound`

Each member must be alive. A compound may hold any shape, compounds included, or nothing; members
given twice are kept, the explorer removing the duplicates when it walks (`brep_pr08_solid.md`
§ 3.6).

## Known limits

| Limit | Status | Source |
|---|---|---|
| The sewing cuts no edge: T junctions, a vertex on an edge, partial overlaps stay free; coplanar faces are not merged | below the target; OCCT `BRepBuilderAPI_Sewing` does the same without *cutting* | `brep_core.md` § 6.3, question 12; `brep_pr07_sew.md` § 4 |
| Closed edges are sewn only when their start points coincide | below the target | `brep_pr07_sew.md` § 4 |
| A wire or an edge around the seam of a closed surface is refused; it must be split first | below the target | `brep_pr05_face_wire.md` § 3.3, § 4 |
| The exact pcurve is found only for a `CurveOnSurface` on the same surface object, not wrapped | below the target | `brep_pr05_face_wire.md` § 3.1 |
| `surface_closure` samples 9 points per side | below the target | `brep_pr04_face_natural.md` § 3.1 |
| `make_solid` checks neither the inclusion of the cavities nor their intersection | below the target; `check` reports a cavity outside | `brep_pr08_solid.md` § 3.3, § 7 |
| `make_face` does not test overlapping holes | below the target; `check` reports them | `brep_pr05_face_wire.md` § 3.5 |
| `make_wire` redirects every edge of the model at each merge; `make_face` looks for its wires in every face | accepted cost | `brep_pr03_builders_wire.md` § 8; `brep_pr05_face_wire.md` § 8 |
| A failed build leaves tombstones (erased entities) in the tables until `compact` | by design | `step_pr05_ordered_wire.md` § 3.3 |
| `sewn_shell` has no design note | documentation | `gbs-brep/sew.h` |
| Python: `SewOptions.n_pcurve_max` and the `n_volume` of `make_solid` cannot be set | — | `python/gbsBindBrep.cpp` |

## Design notes

- [`brep_core.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_core.md):
  the design of the kernel, sections 4 (tolerances) and 6 (builders); dated in places, see the
  notes of the PRs.
- [`brep_pr03_builders_wire.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr03_builders_wire.md):
  vertices, edges, wires.
- [`brep_pr04_face_natural.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr04_face_natural.md):
  natural faces and the closure of surfaces.
- [`brep_pr05_face_wire.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr05_face_wire.md):
  faces bounded by wires, pcurves.
- [`step_pr05_ordered_wire.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr05_ordered_wire.md):
  ordered wires, poles, `make_face_use`.
- [`brep_pr07_sew.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr07_sew.md):
  the sewing.
- [`brep_pr08_solid.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr08_solid.md):
  solids, compounds.
- [`brep_volume_faces_with_holes.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_volume_faces_with_holes.md):
  the signed volume.

## See also

- [Building shapes](../guide/02_building_shapes.md), [Checking and editing](../guide/04_checking_and_editing.md).
- [Curves on faces (pcurves)](../concepts/pcurves.md), [Tolerances](../concepts/tolerances.md),
  [Orientation](../concepts/orientation.md), [Invariants and errors](../concepts/invariants_and_errors.md).
- [Limits](../limits.md).
