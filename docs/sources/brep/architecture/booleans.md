# How booleans work

The booleans of gbs are built in layers, each usable on its own:

| Layer | Header | Python |
|---|---|---|
| classification of a point against a face or a solid | `gbs-brep/classify.h` | `classify`, `classify_face`, `interior_point` |
| section of two shapes, or of a shape by a surface | `gbs-brep/section.h` | `section` |
| split of a face by edges, of a shape by a surface or a shape | `gbs-brep/split.h` | `split_face`, `split` |
| imprint of coincident faces and of edges lying on faces | `gbs-brep/coincident.h` | (inside the booleans) |
| faces coincident on a part of their overlap | `gbs-brep/partial.h` | (inside the booleans) |
| booleans | `gbs-brep/boolean.h` | `boolean`, `fuse`, `cut`, `common` |
| unification of the faces of a result | `gbs-brep/unify.h` | `unify_faces`, `unify=` |

They rest on the intersections of `gbs/intersect` (curve-curve, curve-surface, surface-surface),
which return every solution on bounded ranges and say whether the search was complete
([how they work](../../geometry/algorithms/intersections.md)). The use of
the guide is in chapter [Booleans, sections and splits](../guide/06_booleans_sections.md).

## One tolerance, one confusion radius

Each operation has one tolerance `tol` (1e-6 by default). Two derived distances follow it:

- the **confusion radius** R = 10 `tol` (`brep_confusion_factor`): vertices closer than R are one
  vertex, faces closer than R on their common part are coincident, imprinted edges cross and end
  within R. The ends of intersection curves found by marching are interpolated and may lie a few
  `tol` from where they should; R is the gap they can have;
- **2R**: a piece of a coincident face is looked for within 2R among the pieces of the faces it
  coincides with. Each test at R admits R, so two coincident faces can be up to 2R apart.

The results are tolerant: an edge imprinted on a face at a distance d ≤ R carries a tolerance d,
and the tolerances of the created entities rise as the rule vertex ≥ edge ≥ face requires.

Decision (design note `brep2b_pr15_confusion_radius.md` § 4): one radius for vertices and faces.
Before, faces were coincident within `tol` and vertices within 10 `tol`; between the two, faces
were neither the same nor apart, and booleans of boxes 1 to 10 `tol` apart failed. Merging
vertices at 2 `tol` instead would have separated the ends of marched curves. A radius in option,
as the fuzzy value of OCCT, was left out: R follows `tol`.

## Classification

### A point in a face

1. **Bounds.** Parameters out of the bounds of the surface are `Out`.
2. **Boundary.** If the point of the surface is within `tol`, or the tolerance of the edge, of an
   edge of the boundary, the answer is `On`. The test is made in 3D, so that the tolerance has the
   same meaning everywhere, seams and poles included.
3. **Box.** Parameters out of the box that envelops the pcurves of the face are `Out`.
4. **Parity.** A ray from (u, v) is crossed with every pcurve of the wires; an odd number of
   crossings is `In`. The two sides of a seam and the pcurves of the degenerate edges of the poles
   are part of the boundary in (u, v) and count as the others.
5. **Ambiguous rays.** A ray through a vertex, tangent to a pcurve or along one, is dropped and the
   next of a fixed sequence of 8 irregular angles is tried. The first clean ray decides.

### A point in a solid

1. **Box.** Out of the bounding box of the solid (widened by 5 % and `tol`): `Out`.
2. **On a face.** The point is projected on the faces near it; within `tol` of a face, it is `On`.
3. **Rays.** A ray from the point is crossed with the surface of every face, on the box of its
   pcurves; each hit is classified in its face. A hit `Out` is ignored; a hit within `tol` of the
   point makes it `On`; a hit on an edge, tangent to a face, or a ray along a face, makes the ray
   ambiguous.
4. **Directions.** 16 fixed directions spread on the sphere (golden spiral), none along an axis.
5. **Cavities.** Their faces are faces of the solid: the parity counts them with no special case.

### An interior point of a face

Along 7 lines v = constant of the box of the pcurves, the crossings with the pcurves give the
chords inside the face. The middle of the longest chord, checked `In`, is the interior point.
`classify_face` takes the interior points from the longest chord down, and the first that is not
on the boundary of the solid decides; the face is `On` only when all are.

### Decisions

- **Deterministic rays** (design note `brep2_pr05_classify.md` § 3.1): the directions follow a
  fixed sequence, so that a result does not depend on chance.
- **Boundary in 3D** (same paragraph): the tolerance of the edges is a 3D distance; a test in (u, v)
  would change meaning near a pole.
- **A capped ray is never counted** (design note `brep2_pr02_curve_surface.md` § 7, comment 1): an
  intersection that reached `max_pairs` may have missed crossings; the ray is dropped, and when
  every ray is capped the classification fails (`BRepError`, `nullopt` for a face against a
  solid).
- **The box of a face envelops its pcurves** (design note `brep2_pr05_classify.md` § 7, comment 1):
  a box of sample points cut the bulge of a curved boundary, and a point there was `Out`.
- **Several interior points** (design note `brep2b_pr01_contacts.md` § 2.1): a sphere resting on a
  box touches the centre of its top face, exactly the first interior point; that point is `On`,
  and the face would have been dropped.
- **`FaceClassifier`** keeps the boxes of a face between calls (design note
  `brep2_pr05_classify.md` § 7): the partial coincidences classify 36 points per patch; the fusion
  of two plates of 36 holes went from 31 s to 6.3 s.

## Section

1. **Pairs of faces** whose 3D boxes, widened by 5 %, overlap. For a surface, every face.
2. **Coincidence first.** Two faces that lie on each other within R are reported in `coincident`
   and not intersected (see [Coincident faces](#coincident-faces)).
3. **Intersection** of the surfaces of each pair on the boxes of the pcurves of the faces, not on
   the bounds of the surfaces: closed forms for pairs of primitives, marching otherwise.
4. **Restriction to the faces.** Each curve is cut where its pcurves cross the pcurves of the
   boundaries of the two faces, and where curves cross at a branch point. Parameters closer than
   `tol` along the curve are merged; a crossing of a boundary wins over an end of the curve; the
   two ends of a closed curve are one point but not one cut. Pieces shorter than R are dropped.
5. **Pieces.** The middle of each piece is classified in both faces within 2 `tol` (a point within
   `tol` of two perpendicular surfaces is √2 `tol` from their common edge):
   - `Out` in one face: nothing;
   - `On` the boundary, where the curve-curve intersection found an overlap: an edge of the
     boundary (`boundary_edges`, and `edges_on_faces` with the face of the other shape);
   - `On` the boundary without overlap: a contact, nothing;
   - inside, within R of an edge of the boundary along its whole length: that edge;
   - otherwise a new edge, its vertices taken from a pool merged at R, its tolerance raised to the
     deviation of its curve and the distance to its vertices.
6. **Points** of contact classified not `Out` in both faces go to `points`.
7. **Wires.** The edges are grouped by connected components of their vertices and chained; a
   component that branches stays as free edges in the compound.

### Decisions

- **Boxes of the pcurves** (design note `brep2_pr06_section.md` § 3.1): the surfaces are
  intersected where the faces are, not on their whole bounds.
- **Boundary edges reported, not duplicated** (same paragraph, point 4): a plane through two
  edges of a box, or through the seam of a cylinder, follows existing edges.
- **An overlap for an edge on a boundary** (design note `brep2b_pr01_contacts.md` § 2.2): the
  circle where a side of a box meets a cylinder lying on it is tangent to the top edge; reduced to
  the face, it is a tiny arc within tolerance of the edge. Without the overlap test it was taken
  for an edge lying on the face.
- **Coincident faces only reported** (design note `brep2_pr06_section.md` § 3.2): their common
  split is the job of the booleans.
- **No rollback**: the section adds its edges, wires and compound to the model; it does not
  change the shapes.

## Split

### A face

1. **Tolerances.** A cut rises to the tolerance of the face, its vertices to that of the cut.
2. **Cuts crossing each other** are split at a common vertex.
3. **Boundary edges.** Where a cut ends inside an edge of the boundary, the edge is split
   (`split_edge`) at the vertex of the cut, in every wire that uses it: the neighbour face gets the
   same pieces and the shell stays closed. A degenerate edge of a pole is split at the u where the
   cut arrives.
4. **Half-edges in (u, v).** Each co-edge of the boundary gives one, in the sense that keeps the
   face on its left (deduced from the signed area of the outer wire, so that faces read from
   files are accepted); each cut gives two. Nodes are vertices **at a position** (u, v): the two
   sides of a seam are two nodes of one vertex. Positions are compared within 1e-3 of the diagonal
   of the box, since interpolated pcurves do not meet exactly.
5. **Dangling cuts** (an end that meets nothing) are removed one after the other and reported.
6. **Loops.** From each half-edge, the next one is the first outgoing half-edge clockwise from the
   way back: the smallest region stays on the left. Directions are measured on chords of 1e-6 of
   the parameter, then 1e-2 and 0.2 in case of a tie, so that tangent curves are told apart by
   their curvature.
7. **Faces.** Loops of positive area are outer boundaries, loops of negative area holes, each hole
   given to the smallest outer loop around a test point beside it. The new faces share the surface
   of the face, keep its name, and replace it in its shells (same rank, same sense) and compounds.

### A shape

`split` computes the section, groups its edges by face, and splits each face. A solid split by a
surface stays one solid with its faces split: separating it needs closing faces, which is a
boolean (design note `brep2_pr07_split.md` § 3.2).

### Decisions

- **Two nodes on a seam** (design note `brep2_pr07_split.md` § 3.1, point 3): the arrangement is
  planar in (u, v), where the two sides of a seam are apart.
- **A test point beside the hole** (design note `brep2b_pr07_tangent_tolerances.md` § 4): a hole
  that shares edges with another loop (two slivers touching) could be given to the wrong loop.

## Coincident faces

### Detection

| Pair of faces | Test |
|---|---|
| two planes | the largest distance where the faces face each other, at the corners of a convex polygon (the rectangle of one cut by the sides of the other), within R both ways |
| two other primitives | closed forms within R (coaxial, same meridian), confirmed by points of the faces |
| a pair with a B-spline | 6 × 6 interior points of each face projected on the surface of the other: one point beyond R means apart; at least 3 facing points within R means coincident; otherwise undecided |

An undecided pair whose intersection is singular, with a boundary edge of one running along the
other surface and every curve on a boundary, is coincident: the flat sides of two stacked boxes
touch only by their edges.

### Imprint

1. **Crossings of the boundaries.** The boundary edges of both faces are crossed in 3D; an edge is
   split where an edge of the other crosses it, starts or ends on it, with vertices from the pool
   of the section. Repeated until nothing is left to split; the number of steps is bounded by
   1000 + 8 nₐ n_b, and reaching it is a failure.
2. **Overlapping edges** (same vertices, same middle within R) are merged into one; the co-edges
   of the absorbed edge get a pcurve computed on their face, shifted by one period to stay on the
   side of the seam of the old one.
3. **Cuts.** The boundary edges of each face that lie inside the other become cuts of it.

An edge of one operand lying on a face of the other, away from coincident faces, is imprinted the
same way (`imprint_edge`): split where it crosses the boundary, merged with the boundary edges it
runs along, a cut inside. A vertex lying on a face splits nothing.

### Partial coincidence

A B-spline face may lie on the other face on a part of their overlap only. A Bézier patch is
analytic: lying on an analytic surface on an open set, it lies on it everywhere. The common region
is then a union of patches of the B-spline face, bounded by its knot lines.

1. **Detection.** The patches whose Bézier box reaches the other face are sampled (6 × 6) and
   projected on it: lying (every point within R), off, or without counterpart.
2. **Border.** The segments of knot lines between a lying patch and an off patch.
3. **Split before the section.** The B-spline face is split once along every border; a lying piece
   is then a total coincidence, which the imprint handles.
4. **Crossings.** On the off patches, the sign of the distance to the other surface is read
   (certified by the Bézier poles against a plane, sampled otherwise); the off pieces are
   intersected with the other face only on the patches where it changes sign.

Decision (design note `brep2b_pr14_partial_coincidence.md` § 2): the border on the knot lines is
exact and does not move with the tolerance. The line where the distance reaches the tolerance
would move with it, and would be ill-conditioned where the distance grows slowly (as x³).

## Contacts

- **A point** of contact splits nothing.
- **A line of tangency** is a section edge marked `tangent`. It splits the face it crosses and may
  end inside the face it touches without splitting it: such a dangling cut is accepted when
  tangent, and refused otherwise, since a section edge that crosses a face without splitting it
  betrays a missed intersection (design note `brep_palier2bis.md` § 3.2).
- **A tangency that ends.** Where the surfaces stop bending alike (a geometric test, independent
  of `tol`), the tangency ends. Beyond it, either the surfaces part, and the tangent edge has a
  free end (accepted), or they cross, and two transverse curves leave the end of the tangency:
  the intersection stays `singular` and the boolean is refused (design note
  `brep2b_pr13_tangency_parting.md` § 1, § 3).
- **More than two faces at an edge.** Solids touching along a line keep four faces around the
  common edge, which a manifold shell cannot hold. Each face is located by its angle around the
  edge, at a point at a distance h = 1 % of the chord of the edge (+ 1e-6) into the face, where
  tangent faces part by their curvature. Each face is paired with its neighbour across its
  material; the pairing must be symmetric. Every pair but the first gets its own copy of the edge
  (design note `brep_palier2bis.md` § 3.3). Two solids touching at a point or along a line give
  two solids, as OCCT does.

## Branch points and poles

- **Branch points.** Where two branches of an intersection cross (equal crossed cylinders), the
  marching steps straight over the point and reports the span it stepped over (`branch_spans`).
  The section crosses these spans with each other and cuts the curves there; the four ends meet
  at one vertex of the pool, a node of degree 4 that the split handles (design note
  `brep2b_pr03_branch_points.md`, `brep_palier2bis.md` § 5).
- **Poles.** A curve through the pole of a sphere, or the apex of a cone, arrives in two branches
  sharing the vertex of the pole, already the end of its degenerate edge. The degenerate edge is
  split in (u, v) at the u of the cuts; at an apex the angle of a pcurve is extrapolated from its
  neighbours (design note `brep2b_pr04_poles.md`, `brep_palier2bis.md` § 6).

## The steps of a boolean

0. **Copies.** The operands are copied (`copy_shape`, identity placement). They are never
   modified: the result is made of the faces of the copies.
1. **Partial coincidences.** The B-spline faces lying on a part of a face of the other copy are
   split along the border of the common region (`split_partial_coincidences`), and the section is
   restricted to the patches where their other pieces cross.
2. **Section** of the copies. A singular or incomplete section is refused (`NonGeneric`).
3. **Imprint and split.** Coincident faces are imprinted on each other, then the edges lying on a
   face of the other operand; the cuts are deduplicated and the faces of **both** copies are split
   by the **same** edges. Each section edge is then shared by four pieces, two on each side. A
   dangling cut is accepted only when tangent.
4. **Classification** of every face against the other operand. A piece of a coincident face is
   looked for within 2R among the pieces of its partner faces (`same_side`), the others by an
   interior point (`classify_face`; a face is inside a compound when it is inside one of its
   solids).
5. **Selection, then assembly.**

### Selection

| Operation | Faces kept |
|---|---|
| fuse | A outside B, B outside A |
| common | A inside B, B inside A |
| cut | A outside B, B inside A **reversed** |

For a piece of a coincident face (`On`), the outward normals are compared:

| Operation | Same side | Opposite sides (contact) |
|---|---|---|
| fuse | A's piece, once | none: the face of contact disappears |
| common | A's piece, once | none |
| cut | none: B takes the material above | A's piece |

B's coincident pieces are never kept: A's piece stands for both (design note
`brep2_pr09b_coincident.md` § 3).

### Assembly

1. **Radial pairing** of the edges kept by more than two faces (see [Contacts](#contacts)).
2. **Unification** (`unify=True`): adjacent faces of one surface merged (`unify_faces`); the
   origin of a merged face is that of its first piece.
3. **Shells** are the connected components of the kept faces by shared edges; there is no
   sewing, since the faces already share their edges. Each must be closed and orientable, with a
   non-null signed volume.
4. **Solids and cavities.** A shell of positive volume is a solid; a shell of negative volume is a
   cavity, given to the smallest solid that holds a point of one of its faces (the solids taken
   without their cavities).
5. **Cleaning.** The copies, the wires and compound of the section, and the edges and vertices
   created by the operation and not used by the result are erased. `shape` is the solid, or a
   compound of the solids.

### Rollback

The tables of the model only grow. The operation records their sizes at the start; on any failure
everything added since is erased, also when a step throws `BRepError`. A `BuildFailure` keeps its
code and its entities; any other error becomes `NonGeneric`. The operands are never touched, since
the operation works on their copies (design note `brep2_pr09_boolean.md` § 7, comment 2). The
entities of a failure on the copies are brought back to the operands before
those of the attempt are dropped, so that the error names entities alive after the rollback.

### Decisions

- **Copies** (design note `brep2_pr09_boolean.md` § 3.1): the inputs stay intact and the rollback is
  simple.
- **Both sides split by the same edges, no sewing** (same note, § 3.2): the kept faces already
  share their edges; shells are found by connectivity.
- **Cavities by a point** (same note, § 7, comment 1): a cavity given to the smallest solid whose
  box held it went, in a measured case, to a thin ring around the solid.
- **Volumes once** (same note, § 7, comment 3): the sign of the volume orients the shells; the
  solids are made from them directly, instead of computing every volume twice (95 % of the time
  of a fusion of 880 faces).
- **Solids that touch stay apart** (design note `brep_palier2bis.md` § 11, question 1): a
  copy of the edge per pair keeps the shells manifold, rather than a non-manifold shell.
- **Unification after every boolean** (design note `brep4_pr01_unify.md` § 1): CATIA and
  SolidWorks give one face per region; the pieces of a face split by a seam, coplanar or coaxial
  faces of both operands are merged.
- **An explicit refusal rather than a wrong result** (design note `brep2_pr09_boolean.md`
  § 3.3): what the algorithm cannot handle gives `NonGeneric`. That table is historical: most of
  its cases (coincident faces, contacts, edges on faces, tangencies, branch points) were handled
  later, in stage 2 bis.

## Comparison with OCCT

A comparison suite (`gbs-occt/tests/tests_brep2_occt.cpp`, outside the fast CI) runs 27 pairs of
solids × fuse, cut, common against `BRepAlgoAPI` unified by `ShapeUpgrade_UnifySameDomain`: same
volumes within 2e-3, the same numbers of solids and faces except documented gaps, every result of
gbs read back as valid by OCCT. Where gbs gives fewer faces (the face under a line of contact kept
whole; the side of a cylinder pinched at the double point of a Viviani curve) or finds a contact
that OCCT does not see (a partial coincidence: OCCT returns the operands unchanged), the gap is
in favour of gbs (design notes `brep_palier2bis.md` § 12.2, `brep4_pr01_unify.md` § 3.2).

## Known limits

| Limit | Status | Source |
|---|---|---|
| A tangency along a curve followed, beyond its end, by two transverse curves (a branch point at the end of a tangent edge): `singular`, refused | below the target | `brep_palier2bis.md` § 12.5; `brep2b_pr13_tangency_parting.md` § 1 |
| Partial coincidence out of reach: knot lines of two B-splines crossing in the common region; a crossing patch bordering the common region by a tangency; against a surface that is not a plane, the sign of a patch read on 6 × 6 samples (a narrower crossing missed) | below the target; OCCT does not see the partial contact at all | `brep2b_pr14_partial_coincidence.md` § 7 |
| Faces exactly at R from each other: the tests at the radius compute one distance with different roundings and can contradict each other (window of about 1e-16): refused | below the target | `brep2b_pr15_confusion_radius.md` § 8, point 4 |
| Two cylinders whose axes are more than R apart, nearly tangent along a generatrix: refused | below the target | `brep2b_pr15_confusion_radius.md` § 8, point 4 |
| An operand with a face whose wires go beyond the box of its surface is refused before anything is done (`edge_off_surface`, the face named), not repaired: beyond the box the intersections are not searched. A curve of intersection that leaves the box of a valid face (`BeyondBounds`) is outside the face and taken as no cut. `check` does not report such a face. A pcurve that leaves the box between two samples (33 per co-edge, and the knots and 4 points per span of a B-spline) can escape the refusal | below the target | `brep_silent_wrong_results.md` § 2, § 7, § 9 |
| Fixed confusion radius (10 `tol`), no option | below the target; OCCT has a fuzzy value | `brep2b_pr15_confusion_radius.md` § 4 |
| Solids whose faces are less than R apart touch: stacked boxes 1 to 10 `tol` apart fuse into one solid | by design | `brep2b_pr15_confusion_radius.md` § 8, point 3 |
| A solid split by a surface stays one solid | OCCT does the same (`BOPAlgo_Splitter`) | `brep2_pr07_split.md` § 3.2 |
| Grazing crossings of the exact restriction of analytic curves: ends off the pcurves by their gap divided by the angle | below the target | `brep2b_pr06_exact_restriction.md` § 4; `brep_palier2bis.md` § 12.5 |
| Circles of the closed forms on a plane: interpolated pcurve (their parameter is the angle; an exact 2D ellipse would need a 2D primitive) | below the target | `brep2b_pr08_exact_plane_pcurves.md` § 5 |
| Boundary crossings within 1e-9 of the box, nodes of the split within 1e-3 of its diagonal: interpolated pcurves that do not meet exactly | by design | `brep2_pr07_split.md` § 3.1, point 3 |
| Tangency not followed on a surface without second derivatives (`OffsetSurface`): `singular` | below the target | `brep2b_pr11_tangent_curves.md` § 7 |
| A contact of order 3 (tangency at an inflexion point) taken for an overlap of curves | below the target | `brep2_pr01_intersect_curves.md` § 7, comment 3 |
| A plane 1e-8 under a bump: four contacts and `singular` (a tangency within the tolerance rather than a loop) | below the target | `brep2_pr04_marching.md` § 7 |
| A NURBS cylinder converted by OCCT and read from STEP has pcurves 5e-6 off its edges: refused by the check on reading (quality of the input) | input quality | `brep2b_pr05_coincident_nurbs.md` § 5 |
| Cost: the classification is about 15 % of a fusion of 880 faces; the 3D boxes of the solid and of its faces are computed again at each call | below the target | `brep2_pr05_classify.md` § 7 |
| Unification: two faces a few tolerances apart are not merged | by design: OCCT merges them by raising the tolerances | `brep4_pr01_unify.md` § 4 |
| Unification: two distinct B-splines of the same geometry that are not planes (stacked closed B-spline cylinders) are not merged | below the target | `brep4_pr01_unify.md` § 4 |
| A face that goes all the way round keeps a seam; a sphere holding both its poles keeps its degenerate edges | below the target | `brep4_pr01_unify.md` § 4 |
| OCCT does not split its NURBS face along a tangency (`tangent_slivers_nurbs`): compared on the primitives | above OCCT | `brep_palier2bis.md` § 12.2 |

## Design notes

The notes are in French. The tables "Revue de code" hold the defects found after the merge and
their fixes.

- [`brep_palier2.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier2.md): design of stage 2 (dated in places).
- [`brep2_pr05_classify.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr05_classify.md): classification.
- [`brep2_pr06_section.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr06_section.md): section.
- [`brep2_pr07_split.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr07_split.md): split.
- [`brep2_pr09_boolean.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr09_boolean.md): booleans (its table of refusals is historical).
- [`brep2_pr09b_coincident.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr09b_coincident.md): coincident faces.
- [`brep_palier2bis.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier2bis.md): design and outcome of stage 2 bis (contacts, edges on faces, branch points, poles, coincidences).
- [`brep2b_pr01_contacts.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2b_pr01_contacts.md) to [`brep2b_pr15_confusion_radius.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2b_pr15_confusion_radius.md): the 15 PRs of stage 2 bis, listed in § 12.1 of `brep_palier2bis.md`.
- [`brep4_pr01_unify.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr01_unify.md): unification of the faces of a result.
