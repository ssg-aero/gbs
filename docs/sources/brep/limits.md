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
| Unification keeps faces a few tolerances apart (OCCT merges them by raising tolerances), distinct non-planar B-splines of the same geometry, rational surfaces, T junctions; it keeps the seam of a face going round, the poles of a sphere, the pole of a cap larger than a hemisphere. | Below target (the first by design) | `brep4_pr01_unify.md` § 2.1, § 4; `brep4_pr01ter_join_bsplines.md` § 5 |
| gbs splits a NURBS face along a tangency where OCCT does not (`tangent_slivers_nurbs`), and gives fewer faces than OCCT (face under a line of contact, Viviani's curve). | Above OCCT | `brep_palier2bis.md` § 12.2; `brep4_pr01_unify.md` § 3.2 |

## Sweeps and offsets

| Limit | Status | Source |
|---|---|---|
| The revolution of a segment normal to the axis gives a rational B-spline with a pole, not a plane. | Below target | `brep2_pr08_sweep_offset.md` § 7 |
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
| Circular sections only in this version; conic sections, constant chord (pull request #242) and G2 sections (pull request #245) merged after it. | Below target | `brep_palier5_variable_fillets.md` § 1.2; `brep_palier7_blend_sections.md` § 9 |
| Conic sections (pull request #242): refused on a radius law that kinks; a kinked law of ρ in pieces for a constant radius, refused with a radius law. Constant chord: a B-spline, not the cylinder, between planes (fixed after this version). | Below target | `brep7_pr02_conic_chordal.md` § 8; `conics.py` |
| G2 sections (pull request #245): vertex blends between them G1 only; no constant chord; G2 fillets that do not join at a chain vertex where the radius law changes slope are refused; a crease where a contact crosses a knot below C3 or a non-periodic seam of a B-spline face. | Below target | `brep7_pr03_g2_sections.md` § 8 |
| Chamfers at constant distances only (laws and distance-angle merged after this version, pull request #241). | Below target | `brep_palier6_vertex_blends.md` § 1.2 |
| An overflow (a fillet rolling over a sharp edge next to it) is refused; a fillet passing under small faces is refused in this version. Pull request #244, merged after this version, swallows such pockets, not yet under a chamfer, across the seam of a face, or between the two ends of one edge. | Below target | `brep_swallowed_faces.md` § 0, § 5; `brep_swallowed_faces_pr01.md` § 5 |
| No face blend in this version; `fillet_faces` (pull request #246) merged after it. | Below target | `brep_palier4.md` § 9 |
| Fillets between two faces (pull request #246): constant radius only (laws, sections and partial strips next to a common edge merged after this version, pull request #249); over two strips the smaller one, without a refusal; a chamfer ending on another chamfer refused; a strip that is not next to the common edges, and strips on both sides of a common edge, refused. | Below target | `brep8_pr01_face_blends.md` § 8; `brep8_pr02_partial_strips_laws.md` § 10 |
| Full round fillets (pull request #251, merged after this version), to come: several faces on a side or in the middle; a middle face closed on itself (the rim of a disc, the leading edge of a blade); the rounded end of a rib, where CATIA and SolidWorks build a quarter of a sphere. | Below target | `brep_palier8_face_blends.md` § 9; `brep8_pr03_full_round.md` § 9 |
| Full round fillets, refused by nature: a middle face ending in a point or in a prow, where the radius tends to zero. | By nature | `brep8_pr03_full_round.md` § 9 point 4 |
| Full round fillets, refused for now, worked round by splitting the face: a middle face with a hole or meeting a side along several edges; the same face on both sides when it cannot be cut halfway between its edges with the middle face. | Below target | `brep8_pr03_full_round.md` § 9 points 4, 10 |
| Full round fillets: circular section only; the torus of a curved rib approximated. | Below target | `brep8_pr03_full_round.md` § 9 point 12 |
| A tangent chain taken in part is refused, not propagated. | Below target | `brep4_pr06_fillet_topology.md` § 9.3 |
| Vertex blends are G1 only (curvature 14.3 at the side against 3.75 inside); no corner mode chosen by the user. | Below target | `brep6_pr03_vertex_blends.md` § 8; `brep_palier6_vertex_blends.md` § 1.2 |
| Mitres only for two blends at a vertex of three edges; fillets and chamfers are not mixed in one operation; mixed convex and concave mitres or spheres refused. | Below target | `brep6_pr01_mitres.md` § 8 |
| Three chamfers at a corner meet at a point; OpenCascade adds a triangular facet (d³/12 less). What CATIA and SolidWorks do is not checked. | By design, not compared | `brep6_pr01_mitres.md` § 7, § 9.1 |
| End curves are always interpolated B-splines, even where an exact arc exists. | Below target | `brep4_pr06_fillet_topology.md` § 8; `brep4_pr07_fillet_corners.md` § 8 |
| One reference face for all the edges of an unequal chamfer; OpenCascade takes one per edge. | Below OCCT | `brep4_pr06_fillet_topology.md` § 9.1 |
| Vanishing fillets are not handled with a law; a linear law continued with its slope can turn negative (refused: reduce `extension`); a G0 edge gives a thin lune. | Below target | `brep5_pr01_variable_geometry.md` § 5, § 7; `brep5_pr02_variable_topology.md` § 7 |
| A grazing edge (about 19°) on a B-spline support is refused; around closed non-periodic faces, only a looping contact crosses the seam. | Below target | `brep4_pr06_fillet_topology.md` § 8; `brep4_pr07_fillet_corners.md` § 8 |
| Empirical thresholds in vertex blends (a volume jump of about 1e-4 where they switch); up to 128 spans, 400 MB and 5 s for a corner; a setback assumes the parameter of the fillet follows that of its edge. | Below target | `brep6_pr03_vertex_blends.md` § 7, § 8 |
| `angular_tol` cannot go much below 1e-6. | Below target | `brep4_pr05_fillet_geometry.md` § 4.4; measured in `fillets.py` |
| `fill_n_sided` is not the sphere on an octant (4 to 8 % without a guide sphere); its precision is a few 1e-6; a non-convex corner of the hole is refused. | Below target | `brep6_pr02_nsided.md` § 8 |
| Tee of equal cylinders, blade root, crossed cylinders: valid in gbs, invalid or off the rolling ball in OpenCascade. | Above OCCT | `brep4_pr06_fillet_topology.md` § 7; `brep4_pr07_fillet_corners.md` § 7; `brep4_pr05_fillet_geometry.md` § 8 |
| `FilletOptions.intersect` and `BlendLune.deviation`: not exposed. | Python | `gbsBindBrepOps.cpp` |

## Meshing

| Limit | Status | Source |
|---|---|---|
| The deflection is tested at 4 points per triangle: up to 4 % over it (OpenCascade: 69 % over on the torus). | Below target; above OCCT | `brep_palier3_mesh.md` § 9.2, § 9.5 |
| One scaling of the parameter space per face; quality judged in the scaled space (narrow triangles in 3D near the poles); the boundary is never refined by the triangulation. | Below target | `brep_palier3_mesh.md` § 9.5; `brep3_pr03_faces.md` § 2.3, § 5.1 |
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
| The senses of a RECTANGULAR_TRIMMED_SURFACE do not turn its parametrization over; the offset of a trimmed surface keeps the parametrization of its basis. | As OCCT, below target | `step_pr04_geometry.md` § 7; `step_pr11_offset_surfaces.md` § 2 |
| Assemblies are flattened, the geometry copied for each instance; MAPPED_ITEM instances keep no provenance and are written back as separate parts. | Below target | `step_p2_instances.md` § 3.1, § 3.4; `step_writer.md` § 13 |
| AP203 is not written. | Below target | `step_writer.md`, question 7 |
| Written approximated: surfaces of revolution and extrusion, curves on surfaces off their iso lines, the offset of a basis that is not C1 (OpenCascade refuses that offset), a self-intersecting torus over both its parts. | Below target | `step_wpr02_geometry.md` § 3.1, § 7; `step_pr11_offset_surfaces.md` § 4 |
| Free wires, edges and vertices are not written (`skipped`). | Below target | `step_writer.md`, question 8 |
| IGES: no BREP entities (186), no face sense, no IGES reader, 8-character labels; pcurves on non-planar primitives approximated. | Below target | `brep_pr09_iges.md` § 3.1, § 4, § 7 |
| STEP, IGES, STL and OBJ files are written in place, not atomically. | Below target | `base_utilities.md` § 7 |
| Files written by OpenCascade with loops against their `same_sense` (repaired there by ShapeFix) are read valid without repair. | Above OCCT | `step_pr08_occt_compare.md` § 3.4 |

## C++ API and packaging

| Limit | Status | Source |
|---|---|---|
| The STEP reader and writer take `Model<double>` only; Python binds `double` only. | Below target | `reader.h`, `writer.h`; `brep_pr10_python.md` § 3.1 |
| `find_package(GBS)` requires libIGES, even without IGES. | Below target | `cmake/GbsConfig.cmake.in` |
| Header-only: every translation unit instantiates the templates; each example file of the C++ chapter takes 14 to 43 s to compile in Release. | Below target | measured on `tests_doc_examples` |
| The model accessors, `unwrap`, `copy_shape`, `coedge_uv` and `classify` throw `BuildFailure` instead of returning a `BuildResult`. | By design | `brep_pr03_builders_wire.md` § 3.1; `brep_pr10_python.md` § 8 |

## Defects found while writing this guide

Behaviours that are not limits by choice but defects, found while running the examples. They are
fixed after this version: the right column says what changes. The examples check both
behaviours.

| Defect | Where | After this version |
|---|---|---|
| After a failure, `BRepError.shapes` can name entities of the attempt that the rollback erased (`m.alive` is false for them), instead of the entities given. | fillet of the drilled plate, [Invariants and errors](concepts/invariants_and_errors.md) | fixed: entities of the model as it was, alive (fillets and chamfers: the solid; booleans: the operands; thickening: the faces of the solid), as a tuple |
| IGES: on a natural face of a surface of revolution (seam, circle, seam reversed, circle), libIGES drops the last segment of each boundary, and `IgesExportReport` does not say so. | `iges_brep.h`, [Data exchange](guide/11_data_exchange.md) | fixed: the wire starts in the middle of a co-edge; `lost_segments` counts what libIGES still refuses |
| `IgesWriter.add_brep` on a dead shape returns a report of 0 faces instead of raising. | `gbsbind.cpp` | fixed: raises `invalid_id` |
| The STEP writer skips a co-edge without pcurve silently, where its design note announces an error. | `writer.h`; `step_writer.md` § 7 | fixed: `missing_pcurve` when the pcurves are written |
| `read_step` with `target_unit_mm` into a non-empty model of another unit raises `invalid_file`, a misleading code. | `reader.h` | fixed: `invalid_options` |
| A fillet refused for its `angular_tol` reports that the surface cannot be approximated within `approx_tol`. | `fillet.h` | fixed: the message names the tolerance missed |
| A fillet of constant chord between two planes is a B-spline (`exact` false), where its design note (§ 4.3) and the gallery announce a cylinder. | `fillet.h`; `brep7_pr02_conic_chordal.md` § 4.3 | fixed: an exact `CylindricalSurface` |
| The default deflection, 1e-3 of the diagonal, is taken on the sampled bounding box: 2.5 % smaller than announced on a sphere. | `mesh.h`, [Meshing](guide/10_meshing.md) | fixed: the diagonal of the exact box (`exact_bounding_box`); `bounding_box` stays sampled |
| `fillet_faces` (pull requests #246 and #249) between faces that meet, once continued, on the far side of the faces between them (the flanks of a rib in undercut) returns a wrong solid, most of its faces and of its volume gone, which passes `check`. | `face_blend.h`, [Fillets and chamfers](guide/08_fillets_and_chamfers.md#fillets-between-two-faces) | fixed (pull request #253): refused, the message names the full round fillet |
| A face stopped at `max_points` is listed both in `incomplete` and in `folded`. | `mesh.h` | fixed: in `incomplete` only |
| In Python, `shell.faces[0] = ...` changes a copy and does nothing; the `repr` of a `CheckEntry` does not say the type of its entity; `IgesExportReport` has no `repr` and `IgesWriter.model()` is not bound (IGES files are always in millimetres). | `gbsBindBrep.cpp`, `gbsbind.cpp` | fixed: tuples (assign a sequence), both `repr`, `IgesWriter.model()` bound |
