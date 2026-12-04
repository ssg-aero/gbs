# Known limits

This page gathers the limits of the BREP kernel, theme by theme. Each chapter of the guide and each
page of [How it works](index.md#how-it-works) gives the limits of its own subject in more detail.

The quality aimed at is that of the kernels of CATIA and SolidWorks; OpenCascade (OCCT) is a point
of comparison, not the reference. Each limit has one of these statuses:

| Status | Meaning |
|---|---|
| **Below target** | CATIA or SolidWorks do better, or the limit would not be accepted there. |
| **As OCCT, below target** | OpenCascade has the same limit. That does not make it acceptable: it stays below the target. |
| **By design** | A choice of the design notes, with its reason; it may be revisited. |
| **Above OCCT** | A case measured where gbs does better than OpenCascade (given for comparison). |
| **Python** | The C++ API has it; the Python bindings do not expose it. |

The sources are the design notes of `docs/sources/design/` (in French, on
[GitHub](https://github.com/ssg-aero/gbs/tree/master/docs/sources/design)), cited by name and
paragraph, the headers, and the example scripts of this guide where a behaviour was measured.

## Model, building and checking

| Limit | Status | Source |
|---|---|---|
| No INTERNAL or EXTERNAL orientation, no CompSolid. | Below target | `brep_core.md` § 2.4-2.5 |
| `erase` does not cascade to the sub-entities; an id kept across `compact` silently names another entity. | By design | `brep_pr01_model.md` § 3.2; `model.h` |
| `TopologyIndex` is not updated when the model changes. | As OCCT, below target | `brep_pr02_explore.md` § 3.2 |
| `bounding_box` samples the shape (10 points per edge): the box can be smaller than the shape (4.0603 instead of 4.0 on a cylinder of radius 1). | Below target | `brep_pr02_explore.md` § 3.4; [Exploring](guide/03_exploring.md) |
| An edge or a wire going round the seam of a closed surface is refused. | Below target | `brep_pr05_face_wire.md` § 3.3, § 4 |
| A face whose wires go beyond the box of a plane, a cylinder or a cone (along its axis) holds a copy of the surface with a larger box, not the surface given; two such faces write two surfaces to the files. The other surfaces, and the closed directions, stay bounded by their box. | By design | `brep_pcurve_unbounded_primitives.md` § 3, § 5; [Building shapes](guide/02_building_shapes.md#the-box-of-the-surface) |
| Exact pcurves only for a `CurveOnSurface` on the same surface and for a B-spline on a plane. A circle on a plane gets a projected pcurve (edge tolerance about 1.6e-6), which bounds `signed_volume` of a cylinder to about 6e-8. | Below target | `pcurve.h`; `brep_volume_faces_with_holes.md` § 6; [Curves on faces](concepts/pcurves.md) |
| `make_face` does not test holes that overlap; `make_solid` does not test that cavities are inside the outer shell or apart. | Below target | `brep_pr05_face_wire.md` § 3.5; `brep_pr08_solid.md` § 3.3, § 7 |
| Sewing never splits an edge (T junction, vertex on an edge, partial overlap). | As OCCT, below target | `brep_pr07_sew.md` § 4 |
| Closed edges are sewn only when their starting points coincide. | Below target | `brep_pr07_sew.md` § 4 |
| `check` tests neither the self-intersection of a wire, nor the intersection of faces, nor the validity of a surface; OCCT has the first two. Its geometric tests sample 9 and 16 points, and do not see the deviation of a projected pcurve, whose samples fall on its interpolation nodes. | Below target, and below OCCT | `brep_core.md` § 5.4; `brep_pr06_check.md` § 3.4; [Invariants and errors](concepts/invariants_and_errors.md) |
| No rollback in `section`, `split` and `split_face`: a failure can leave new entities in the model. | Below target | `section.h`, `split.h` |
| A failed operation leaves erased entities in the tables until `compact`. | By design | `step_pr05_ordered_wire.md` § 3.3 |
| The confusion radius is fixed at 10 times the tolerance; OCCT lets it be set (its fuzzy value). | Below target, and below OCCT | `brep2b_pr15_confusion_radius.md` § 4 |
| Instances are attributes: the geometry is copied for each instance. | Below target | `step_p2_instances.md` § 3.1 |

## Booleans, sections, splits

| Limit | Status | Source |
|---|---|---|
| A tangency followed by a crossing (a branch point at the end of a tangent edge) is refused (`non_generic_configuration`). | Below target | `brep_palier2bis.md` § 12.5; `brep2b_pr13_tangency_parting.md` |
| Partial coincidence out of reach: knot lines of two B-splines crossing in the common region, a patch crossing along a tangency, a narrow crossing on a non-planar surface. OCCT does not see partial contacts at all. | Below target; above OCCT | `brep2b_pr14_partial_coincidence.md` § 7 |
| Faces exactly at the confusion radius: rounding contradictions; cylinders whose axes are just over it, nearly tangent: refused. | Below target | `brep2b_pr15_confusion_radius.md` § 8 |
| Solids 1 to 10 tolerances apart touch: two stacked boxes give one solid. | By design | `brep2b_pr15_confusion_radius.md` § 8 |
| A solid split by a surface stays one solid. | As OCCT, below target | `brep2_pr07_split.md` § 3.2 |
| Grazing crossings: the end of a section edge is off by the deviation over the angle. Circles of the closed forms on a plane get interpolated pcurves. | Below target | `brep2b_pr06_exact_restriction.md` § 4; `brep2b_pr08_exact_plane_pcurves.md` § 5 |
| A tangency on a surface without second derivatives (`OffsetSurface`) is not followed (`singular`). A contact of order 3 is taken for an overlap. | Below target | `brep2b_pr11_tangent_curves.md` § 7; `brep2_pr01_intersect_curves.md` § 7 |
| Classification is about 15 % of a fusion of 880 faces; the 3D boxes are computed again at each call. | Below target | `brep2_pr05_classify.md` § 7 |
| A face whose boundary runs beyond the box of its surface (a model built by hand, or a face that the reading of an old exact file does not repair): booleans, `section`, `split`, `offset_solid` and `make_thick` refuse it (`edge_off_surface`, the face named) rather than repair it; `check` does not report it. | Below target | `brep_silent_wrong_results.md` § 2, § 9; [Booleans](guide/06_booleans_sections.md#errors) |
| Unification keeps faces a few tolerances apart (OCCT merges them by raising tolerances), distinct non-planar B-splines of the same geometry, rational surfaces, T junctions; it keeps the seam of a face going round, the poles of a sphere, the pole of a cap larger than a hemisphere. | Below target (the first by design) | `brep4_pr01_unify.md` § 2.1, § 4; `brep4_pr01ter_join_bsplines.md` § 5 |
| gbs splits a NURBS face along a tangency where OCCT does not (`tangent_slivers_nurbs`), and gives fewer faces than OCCT (face under a line of contact, Viviani's curve). | Above OCCT | `brep_palier2bis.md` § 12.2; `brep4_pr01_unify.md` § 3.2 |

## Sweeps and offsets

| Limit | Status | Source |
|---|---|---|
| `make_prism` and `make_revolution` keep the profile face alive in the model. | By design | `sweep.h` |
| A curve that cannot be approximated in 4096 spans is refused. | Below target | `brep2_pr08_sweep_offset.md` § 7 |
| Pipe: G1 paths only; no mitred corners, variable section, second rail or twist law. | Below target | `brep_palier4.md` § 1.2; `brep4_pr02_pipe.md` § 4.5 |
| Pipe: self-intersection tested on polylines (an overlap below about 2 % of the radius of curvature can escape); a closed non-planar path is approximated; beyond 65 536 frame stations or 4096 skinning stations, refused. | Below target | `brep4_pr02_pipe.md` § 3, § 4.2-4.5, § 8.6 |
| Offsets of solids: sharp joints only, no rounded offset, no thickened open shell. | Below target | `brep_palier4.md` § 1.2, § 9 |
| The apex of a cone is refused by `offset_solid` and `make_thick` (CATIA continues to it); an edge partly tangent, a removed face tangent to a wall, a pole covered by the offset: refused. | Below target | `brep4_pr04_offset_solid.md` § 6, § 9.6, § 9.7, § 9.9 |
| More than three sharp faces at a vertex must agree within tol/10; self-intersections are seen only between faces without a common vertex, and are refused, never repaired. | Below target | `brep4_pr04_offset_solid.md` § 4.3, § 9.4, § 9.5; `brep_palier4.md` § 8 |
| B-splines are not continued across their seam nor past a pole; other surfaces are not continued. | Below target | `brep4_pr04_offset_solid.md` § 9.10 |
| Folds of an offset surface are found by sampling (a narrow fold can escape); derivatives are extrapolated near a pole (about 1e-7). | Below target | `brep4_pr03_offset_surfaces.md` § 3, § 11 |
| `offset_solid` succeeds where OCCT fails: NURBS cylinder, lune, half ball. | Above OCCT | `brep4_pr04_offset_solid.md` § 8 |
| `approx_tol` of `make_prism` and `make_revolution`, `OffsetOptions.intersect`: not exposed. | Python | `gbsBindBrepOps.cpp` |

## Fillets and chamfers

| Limit | Status | Source |
|---|---|---|
| Conic sections: refused on a radius law that kinks; a kinked law of ρ in pieces for a constant radius, refused with a radius law. | Below target | `brep7_pr02_conic_chordal.md` § 8; `conics.py` |
| G2 sections: vertex blends between them G1 only; no constant chord; G2 fillets that do not join at a chain vertex where the radius law changes slope are refused; a crease where a contact crosses a knot below C3 or a non-periodic seam of a B-spline face. | Below target | `brep7_pr03_g2_sections.md` § 8 |
| The root of a blade in faces joined tangentially (G1) is filleted as one chain, the fillets of two edges joining on the ball that touches the edge between the faces of the blade. Refused, to come: a sharp edge of the blade at its root, from 0.1 to 90 degrees, at a radius over its thickness (*two blends at a vertex that neither cut one another nor meet on the sharp edge*; built once the edges of the blade are rounded first); a leading or trailing edge narrower than the ball (*a contact runs off its face*). | Below target | `brep_fillet_blade_root.md` § 8 |
| An overflow (a fillet rolling over a sharp edge next to it) is refused. A fillet passing under small faces swallows them, but not under a chamfer, across the seam of a face, or between the two ends of one edge. | Below target | `brep_swallowed_faces.md` § 0, § 5; `brep_swallowed_faces_pr01.md` § 5 |
| Fillets between two faces: over two strips the smaller one, without a refusal; a chamfer ending on another chamfer refused; a strip that is not next to the common edges, and strips on both sides of a common edge, refused. | Below target | `brep8_pr01_face_blends.md` § 8; `brep8_pr02_partial_strips_laws.md` § 10 |
| Full round fillets on sets of faces (each side and the middle faces joined tangentially): open chains and loops (PR 7b: a wall whose edge follows a stadium, the rim of a plate with rounded corners or of a disc in two halves, the end of a tube whose one flank is closed by its seam on a cylinder and the other in faces). A flank closed by its seam on a closed B-spline (the prism of an ellipse) with the other flank in several faces is refused, saying so: fillet the edges of the middle (built). One face on each side, each meeting the middle along one closed edge, builds, but `unify_faces` does not lead there from a flank in faces (it merges the faces, not their edges: refused then for several edges). Refused for now, saying what to do: the same face on both sides with sets (one face each, `unify_faces`); a set of faces with both edges of the middle with the sides closed (reached by a flank of revolution in two bands: one face each, built; or fillet the edges of the middle; the end of a tube whose top is cut in two faces between two closed flanks is built, one torus); an end of several faces, some tangent to a side, that are not one rounded end (a flat end with its edges rounded: the fillet of all the edges of the middle, one tangent chain, under the radii of the faces of the end; other ends in several faces are built, PR 7c). A set given in part is refused, naming the faces to add (`full_round_sets` completes them; each side stops at a rounded end, in one face or in several (PR 7c): tangent to its neighbours at the ends of its edge with the middle, the middle between them, its normals there opposite once their component along the normal of the middle is taken off, a half cylinder or the half cone of a drafted rib (measured from 0.5 to 15 degrees).). `full_round_sets` refuses at once (`invalid_id`) a face in two sets, a side with no edge with the middle given, and a face of `faces1` joined tangentially to a face of `faces2` along an edge that ends on the middle (both on one flank; `fillet_full_round` refuses it the same way). Round a loop, the fillets of two pieces that do not meet along a crease within the tolerances are refused, saying to lower `tol`: the stadium wall whose outer arcs are 0.05 or 0.1 off centre at `tol` 1e-7 of its size, built at 1e-8; its outer arcs 0.1 to 1000 `tol` off centre at `tol` 1e-6 and 1e-5 and the scales 1e-3, 1, 1e3: half built at once, half after `tol` lowered once, none refused after. Breaks of the middle and of the first side within 100 `tol` along their edge are refused (merge the faces with `unify_faces`); a narrow face of the first side alone is rounded. Breaks of two sets between `tol` and 200 `tol` apart elsewhere are refused where the blends of the pieces cannot be joined within the tolerances (measured on a rib and an L wall at the scales 1e-3, 1 and 1e3, `tol` from 1e-7 to 1e-5 of the size: from 1.5 `tol` to about 100 `tol` on flanks cut upright, up to 101 `tol` on a flank cut obliquely across the contact; from 2 or 2.5 `tol` to about 100 `tol` on a curved break; built from 120 `tol`; at the scale 1e-3 with the default options, refused from 0.5 `tol` on; the L wall at the scale 1e3 with the default options refused "not settled" from 1 to 1000 `tol`, as before this PR; the blends of edges of stage 4 bring a joint within 100 `tol` of an edge onto it): lower `tol` (and `approx_tol`) as the message says, merge a face narrower than the breaks (`unify_faces`), or move them 200 `tol` apart. Measured cases where the advice followed once is refused again (clean refusals, the model unchanged): the rib at the scale 1e-3 and `tol` 1e-9 or 1e-10, flanks (and the top with the second flank) cut 1.5 to 30 `tol` apart, a flank cut obliquely 1 to 2 `tol` apart; at the scale 1e-3 with the default options, flanks cut 0.5 to 1 `tol` apart and an oblique flank 50 to 200 `tol` apart; the L wall, its bend 2.5 to 30 `tol` off concentric, at the scale 1e-3 (`tol` 1e-9, 1e-10) and 1e3 (`tol` 1e-3, 1e-4): move the breaks 200 `tol` apart, or fillet the edges of the middle. Where the blends of two pieces meet across a lune of their ball under 10 `tol` wide (sections of a cylinder and of a skin more than 10 `tol` + `approx_tol` apart; a solid holding one, however narrow, was neither meshed nor read back from STEP), the lune is dropped when the faces either side join within `angular_tol` (its edge then carries a polyline pcurve of a few thousand poles: 1 433 to 23 317 measured, STEP files up to 4.9 MB, about twice the time); a lune turned back, or whose neighbours do not join, is refused: fillet the edges of the middle with the sides instead (stage 5, `blend.h`, to correct apart). Measured on the L wall whose bend is off concentric: at `tol` 1e-7 of the size, and often after a lowered `tol`, at the scales 1e-3, 1 and 1e3. At the scale 1e-3, the fillet of the edges is itself refused in some of these cases: there is no advice that builds; give the part at a scale near 1 (a size about 1), or `tol` 1e-6 of the size. A blade in patches cut near its tip (v = 0.95 or more), where a contact runs off a patch, is refused: merge the patches (`unify_faces`). A blade in patches with a tangent leading edge cut at v = 0.7 is refused, no ball found near the cut: merge the patches (`unify_faces`), as the message says. The fillet is one face per piece where the faces holding the contacts are the same: pieces on one primitive are merged, skins are not (the blade in patches: five faces). Round a loop with breaks of the two sets a few `tol` to a few hundred `tol` apart, the number of tori merged varies with `tol` (measured on a ring whose breaks are 1e-5 rad apart: one, two or three tori from `tol` 5e-8 to 2e-8, not monotonic): the solid is valid and its volume that of the closed form, its faces are not fewer. Every full round is checked before it is returned: a fault that `check` finds on the faces it made and the faces sharing an edge with them (with the tolerances `check` reads) is refused, naming the faces of the solid given that they cut and saying to fillet the edges of the middle. This check is face by face: a fault of the shell (orientation, an open shell) is not looked for there. A face given that fails `check` already is named first in any refusal of the full round ("a face given fails check … repair it first"), the refusal it caused after it; a face given with a fault that does not stop the full round is not refused for it. On the open arc of a wall whose breaks are 6e-6 apart, the fillet of the edges is itself refused (a contact runs off a face 6e-6 wide); no refusal advises it there: that arc builds at the `tol` the refusal advises. | Below target | `brep8_pr07_full_round_face_sets.md` § 4, § 9; `brep8_pr07b_full_round_chain_loops.md` § 4, § 6 |
| Full round fillets with rounded ends (an end face tangent to both sides within `angular_tol`): closed by the sphere of the last ball, the end in one face or in several (PR 7c). Refused, saying what to do: an end face tangent to one side only (fillet the edges of the middle face), an end with a piece 10 to 1000 `tol` wide that `make_prism` has made a plane (off tangent to the rest, as a set given in part or as balls that nest: the refusal gives the `angular_tol` that makes it a rounded end in pieces, followed, built; filleting the edges does not build there), an end the last ball does not touch along a circle or not coaxial with it; an end nearly tangent to both sides whose free end fails gives, in one refusal, the `angular_tol` and the `tol` that make it a rounded end. The behaviour of CATIA and SolidWorks is taken from their documentation, not compared. | Below target (one side only) | `brep8_pr06_rounded_end.md` § 4, § 9 |
| Full round fillets, refused by nature: a middle face ending in a point, where the radius tends to zero (a prow between sides that do not meet is built, PR 7c). | By nature | `brep8_pr03_full_round.md` § 9 point 4; `brep8_pr07c_full_round_end_faces.md` |
| Fillets and chamfers of edges whose contact ends on a vertex of the solid next to the end of their edge are built (PR 7c), within `tol` of that vertex; refused: the end face shorter than the radius by more than `tol` (the contact past the vertex, an overflow), a vertex where another blend ends, a new edge within `tol` of the boundary of a face it bounds, away from their common vertices (a face taken whole, the border in one edge or several, a contact landing then running along the border, a rounded end on a step as high as its ball), as before PR 7c. Landing is tried only where the edge next to it would not be split. A flat full round end in three faces whose middle one, centred, is a strip 0.5 to 30 `tol` wide is refused ("a blend meeting several edges at their common vertex"), the model unchanged (built at 1000 `tol`). Full round ends in several faces several of whose edges leave the same vertex of the top are refused ("out of turn") where that vertex is in the middle of the top, where the ball touches it, or where the fillet meets the edges out of turn (a flat end in a fan from the middle, a pyramid, a prow with several edges down from its point): fillet the edges of the middle; a flat end in a fan from a vertex off the middle is built. Older than PR 7c: a contact that leaves its face between two of the stations where it is checked, or runs along a border without reaching a vertex, gives a solid whose faces have no inside, though `check` passes (to correct). | Below target | `brep8_pr07c_full_round_end_faces.md` § 4 |
| Full round fillets, refused for now, worked round by splitting the face: a middle face with a hole or meeting a side along several edges; the same face on both sides when it cannot be cut halfway between its edges with the middle face; a guide that kinks. | Below target | `brep8_pr03_full_round.md` § 9 points 4, 10; `brep8_pr04_full_round_loops.md` § 3.1 |
| Full round fillets round a loop whose sides have their seams at different places: the side whose seam moves must be a band between its edge with the middle face and one other closed edge (give the other side first, or align the seams); `full_round_geometry` refuses every such loop. | Below target | `brep8_pr05_full_round_seam.md` |
| Full round fillets: circular section only. | Below target | `brep8_pr03_full_round.md` § 9 point 12 |
| A tangent chain taken in part is refused, not propagated. | Below target | `brep4_pr06_fillet_topology.md` § 9.3 |
| Vertex blends are G1 only (curvature 14.3 at the side against 3.75 inside); no corner mode chosen by the user. | Below target | `brep6_pr03_vertex_blends.md` § 8; `brep_palier6_vertex_blends.md` § 1.2 |
| Mitres only for two blends at a vertex of three edges; fillets and chamfers are not mixed in one operation; mixed convex and concave mitres or spheres refused. | Below target | `brep6_pr01_mitres.md` § 8 |
| Three chamfers at a corner meet at a point; OpenCascade adds a triangular facet (d³/12 less). What CATIA and SolidWorks do is not checked. | By design, not compared | `brep6_pr01_mitres.md` § 7, § 9.1 |
| End curves are always interpolated B-splines, even where an exact arc exists. | Below target | `brep4_pr06_fillet_topology.md` § 8; `brep4_pr07_fillet_corners.md` § 8 |
| The reason of a refusal (`RefusalReason`) is given by the fillets and chamfers of edges only: `fillet_faces` itself and `fillet_full_round` say `unspecified`, but a set of faces given in part to `fillet_full_round` (`partial_chain`). | Below target | `brep_blend_gui_needs.md` § 3 |
| Vanishing fillets are not handled with a law; a linear law continued with its slope can turn negative (refused: reduce `extension`); a G0 edge gives a thin lune. | Below target | `brep5_pr01_variable_geometry.md` § 5, § 7; `brep5_pr02_variable_topology.md` § 7 |
| A grazing edge (about 19°) on a B-spline support is refused; around closed non-periodic faces, only a looping contact crosses the seam. | Below target | `brep4_pr06_fillet_topology.md` § 8; `brep4_pr07_fillet_corners.md` § 8 |
| Empirical thresholds in vertex blends (a volume jump of about 1e-4 where they switch); up to 128 spans, 400 MB and 5 s for a corner; a setback assumes the parameter of the fillet follows that of its edge. | Below target | `brep6_pr03_vertex_blends.md` § 7, § 8 |
| `angular_tol` cannot go much below 1e-6. | Below target | `brep4_pr05_fillet_geometry.md` § 4.4; measured in `fillets.py` |
| `fill_n_sided` is not the sphere on an octant (4 to 8 % without a guide sphere); its precision is a few 1e-6; a non-convex corner of the hole is refused. | Below target | `brep6_pr02_nsided.md` § 8 |
| Tee of equal cylinders, blade root, crossed cylinders: valid in gbs, invalid or off the rolling ball in OpenCascade. | Above OCCT | `brep4_pr06_fillet_topology.md` § 7; `brep4_pr07_fillet_corners.md` § 7; `brep4_pr05_fillet_geometry.md` § 8 |
| `FilletOptions.intersect` and `BlendLune.deviation`: not exposed. | Python | `gbsBindBrepOps.cpp` |
| The limit of a chamfer whose contact would fold past the centre of curvature of its edge is exact on a plane, a bound elsewhere; the fold is looked for at the stations of the edge only, not on its continuation past its vertices. | Below target | `brep_silent_wrong_results.md` § 3.2, § 7 |

## Meshing

| Limit | Status | Source |
|---|---|---|
| The deflection is tested at 4 points per triangle: up to 4 % over it on the test faces, 29 % on a large B-spline face with long triangles (OpenCascade: 69 % over on the torus). | Below target; above OCCT | `brep_palier3_mesh.md` § 9.2, § 9.5 |
| One scaling of the parameter space per face; quality judged in the scaled space (narrow triangles in 3D near the poles); the boundary is never refined by the triangulation, only cut beforehand for each face along it, which leaves a face thin between two of its own edges incomplete at loose deflections. | Below target | `brep_palier3_mesh.md` § 9.5; `brep3_pr03_faces.md` § 2.3, § 5.1; `brep3_mesh_convergence.md` § 7 |
| The count of triangles is not always monotone in the deflection: up to 2.21 times more at a coarser deflection on Rotor 37. | Below target | [Meshing](guide/10_meshing.md#limits); `brep3_mesh_convergence.md` § 5.3 |
| `min_angle` is not guaranteed (a triangle whose circumcentre falls on the boundary is left) and its face is not reported. | Below target | `mesh.h`; [Meshing](guide/10_meshing.md) |
| `min_angle` 20°: 2 to 3 times the triangles of OpenCascade on cylinders and cones (it has no such criterion). An angle of 0.35 with a loose deflection can fold a triangle; `min_angle` 30° gives defective meshes. | Below target | `brep_palier3_mesh.md` § 9.2, § 10 |
| No volume mesh, quadrangles, remeshing or repair; no adjacency. | Below target | `brep_palier3_mesh.md` § 1.2 |
| Binary STL stores single precision (volume to 1e-4). | Format | test `stl_and_obj` |

## Data exchange

| Limit | Status | Source |
|---|---|---|
| Not read: HYPERBOLA, PARABOLA, OFFSET_CURVE_3D, PCURVE as an edge curve, BOUNDED_PCURVE, nested trimmed curves, SURFACE_REPLICA, CURVE_BOUNDED_SURFACE, FACETED_BREP and POLY_LOOP; the offset of the lemon of a degenerate torus. | Below target | `step_reader.md` § 13; `step_pr11_offset_surfaces.md` § 3, § 8 |
| Colours, layers, PMI, validation properties, tessellated shapes of AP242: neither read nor written. | Below target | `step_reader.md` § 1.2; `step_writer.md` § 1.2 |
| Loops winding both ways round a torus without a seam edge, more than two winding loops: the face fails. | Below target | `step_pr07_seam.md` § 3.2, § 7 |
| The pcurves of the file are recomputed, never used. | Below target | `step_p1_primitives.md` § 3.4 |
| The writer gives an uncertainty of 1e-6 at least: a model at the scale 1e-3 written with a smaller tolerance does not read back as it was. `StepReadOptions::max_tolerance` (1e-2 by default) refuses a model at the scale 1e3 whose tolerance is 1 or more. | Below target | `step_writer.md`; `step_reader.md` |
| The senses of a RECTANGULAR_TRIMMED_SURFACE do not turn its parametrization over; the offset of a trimmed surface keeps the parametrization of its basis. | As OCCT, below target | `step_pr04_geometry.md` § 7; `step_pr11_offset_surfaces.md` § 2 |
| Assemblies are flattened, the geometry copied for each instance; MAPPED_ITEM instances keep no provenance and are written back as separate parts; instances given to the writer at the first level, not in a compound, are written as separate parts too, each at its place. | Below target | `step_p2_instances.md` § 3.1, § 3.4; `step_writer.md` § 13 |
| AP203 is not written. | Below target | `step_writer.md`, question 7 |
| Written approximated: surfaces of revolution and extrusion, curves on surfaces off their iso lines, the offset of a basis that is not C1 (OpenCascade refuses that offset), a self-intersecting torus over both its parts. | Below target | `step_wpr02_geometry.md` § 3.1, § 7; `step_pr11_offset_surfaces.md` § 4 |
| Free wires, edges and vertices are not written (`skipped`). | Below target | `step_writer.md`, question 8 |
| IGES: no BREP entities (186), no face sense, no IGES reader, 8-character labels; pcurves on non-planar primitives approximated. | Below target | `brep_pr09_iges.md` § 3.1, § 4, § 7 |
| STEP, IGES, STL and OBJ files are written in place, not atomically. | Below target | `base_utilities.md` § 7 |
| Exact files written before #263: `read_brep` grows the box of a plane, a cylinder or a cone (along its axis) that does not cover the wires of its face, as `make_face` would; the model read is then not `brep::equal` to the one written. A face beyond the box of another surface, or of a closed direction, is read as written, and the booleans refuse it (see above). | By design | `brep_silent_wrong_results.md` § 2.2; [Data exchange](guide/11_data_exchange.md#exact-files-of-a-model) |
| Files written by OpenCascade with loops against their `same_sense` (repaired there by ShapeFix) are read valid without repair. | Above OCCT | `step_pr08_occt_compare.md` § 3.4 |

## C++ API and packaging

| Limit | Status | Source |
|---|---|---|
| The STEP reader and writer take `Model<double>` only; Python binds `double` only. | Below target | `reader.h`, `writer.h`; `brep_pr10_python.md` § 3.1 |
| `find_package(GBS)` requires libIGES, even without IGES. | Below target | `cmake/GbsConfig.cmake.in` |
| Header-only: every translation unit instantiates the templates; each example file of the C++ chapter takes 14 to 43 s to compile in Release. | Below target | measured on `tests_doc_examples` |
| The model accessors, `unwrap`, `copy_shape`, `coedge_uv` and `classify` throw `BuildFailure` instead of returning a `BuildResult`. | By design | `brep_pr03_builders_wire.md` § 3.1; `brep_pr10_python.md` § 8 |
| The cooperative stop (`stop` of the options, `BuildErrc::Cancelled`) is in C++ only; Python has the code but no `stop` option. Not stopped yet: `check`, the volume and area integrals, the writing of STEP and of exact files, the offsets and thick solids, the `*_geometry` functions of the blends. | Below target | `brep_cooperative_stop.md`; [Using the C++ API](guide/12_cpp.md#stopping-a-long-operation) |
| The message of an operation stopped on request can name another operation than the one called: `fuse` says `boolean`, `fillet_faces` says `fillet`. | Below target | found while writing this guide |

## Defects found while writing this guide

The defects found while running the examples of this guide were fixed by pull requests #248
(the entities named by a failure, the IGES boundaries of natural faces, the codes of the STEP
reader and writer, the message of a fillet refused for its `angular_tol`, the constant chord
between planes, the default deflection of the mesh, the tuples of the Python accessors) and #253
(`fillet_faces` over a strip on the far side of the faces given), then #258 (the full round of
the rim of a disc, refused when the top was given first). They are listed, with their
measures, in the notes
[`brep_doc_defects.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_doc_defects.md)
and
[`brep_face_blend_far_side.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_face_blend_far_side.md)
(in French).
