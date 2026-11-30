# How sweeps and offsets work

This page describes how the kernel builds extrusions, revolutions and pipes, offsets of faces and
solids, thick solids, and how it unifies the faces of one surface: the steps, the decisions and
the reasons for them. The user's side is in the chapters [Sweeps](../guide/05_sweeps.md) and
[Offsets and thick solids](../guide/07_offsets_and_thick.md).

| Header | Role |
|---|---|
| `gbs-brep/sweep.h` | `make_prism`, `make_revolution`, and the construction they share with `make_pipe` |
| `gbs/movingframe.h` | the moving frames of a curve: rotation-minimizing, Frenet, fixed binormal |
| `gbs-brep/pipe.h` | `make_pipe` |
| `gbs/offsets.h` | `OffsetSurface`, `offset_surface` (exact offsets), `offset_margin` (folds) |
| `gbs-brep/offset.h` | `offset_face` |
| `gbs-brep/thick.h` | `offset_solid`, `make_thick` |
| `gbs-brep/unify.h` | `unify_faces` and its steps |

Every operation of this page leaves the model as it was when it fails: it records the size of the
tables of the model, and erases everything added after it (`detail::rollback`), also when a step
raises `BRepError` on the way.

## Prism and revolution

`make_prism(m, profile, d)` and `make_revolution(m, profile, axis, angle)` sweep an edge into a
face, a wire into a shell, a face into a solid. Both run `sweep_detail::sweep` with the surface
swept by one edge as a parameter.

1. **Check.** The profile is alive and is an edge, a wire or a face (`invalid_id`). The direction of
   a prism is longer than `tol`; the angle of a revolution is in (0, 2π] and its axis not null
   (`invalid_bounds`).
2. **One natural face per edge of the profile.** Each non-degenerate edge gives its swept surface,
   and the face bounded by the iso lines of that surface (`make_face` of the surface):

   | Edge | Prism along d | Revolution around the axis |
   |---|---|---|
   | segment | a **plane** if normal to d; else the exact NURBS extrusion | in a half plane of the axis: a **cylinder** (parallel to it), a **cone** (oblique); normal to the axis: a **plane** (a disc, an annulus, a sector), bounded by wires (below); on the axis: nothing |
   | circle | a **cylinder** if its axis is along d; else the NURBS extrusion | in a plane of the axis: a **sphere** (centre on the axis), a **torus** (off it) |
   | B-spline, other primitive | the exact NURBS extrusion (`build_extrusion`) | the exact NURBS revolution (`build_revolution`) |
   | any other curve | the extrusion of its interpolation | the revolution of its interpolation |

   An edge lies on the axis when 9 points of it are within `tol` of it. A segment normal to the
   axis is the exception to the natural faces: its face is bounded by the circles its ends
   describe (and, for a partial turn, by the two radii at its ends), their pcurves on the plane
   interpolated within 1e-10 of the radius. These planar faces are made and sewn first, so that
   their edges survive the sewing; they come first among the faces of the result.
3. **Approximation of the other curves.** A curve that is neither a primitive nor a B-spline is
   interpolated by a cubic B-spline on the parameter of the edge, the number of points doubled from
   64 to 4096 until the interpolation is within `approx_tol` of the curve (middles, quarters, and
   the top of the parabola through them). Each approximated curve is counted in
   `SweepResult.approximated`, the largest deviation reached in `SweepResult.deviation`. Beyond
   4096 intervals: `pcurve_approximation`.
4. **Caps.** A face profile is closed by two copies of itself (`copy_shape`): one in place, one
   moved by d or turned by the angle. A complete revolution has no caps. `copy_shape` moves any
   curve and surface exactly (`MovedCurve`, `MovedSurface`).
5. **Sewing.** The faces are sewn (`sew`) at the largest of `tol`, the deviation of the
   approximations, and a sewing tolerance given by the caller (the gaps a pipe leaves at its
   junctions).
6. **Result.** An edge profile that gives one face returns that face; a wire profile must give one
   shell (`disconnected` otherwise). A face profile gives a solid: the shell of largest volume is
   its outer shell, the others are its voids. A face with holes turned completely gives one shell
   per hole: the voids of the solid.

### Decisions

- **Primitives where the geometry allows it.** The swept faces stay analytic: STEP writes them as
  they are, and the booleans that follow use their closed-form intersections (design note
  `brep2_pr08_sweep_offset.md` § 3.1).
- **A segment normal to the axis gives a plane bounded by wires.** An annulus cannot be the natural
  face of a plane, whose iso lines are straight; the NURBS revolution chosen first (same note, § 7,
  comment 6) had a seam and a pole: a boolean kept a piece crossed by its seam as two faces on one
  surface, and a fillet of a circle of a cylinder of revolution was refused (issue #257, design
  note `brep_blend_gui_needs.md` § 1). The volumes stay exact within 1e-11.
- **Sewing rather than edges shared by construction.** The faces are natural faces, built one by
  one, then sewn. Sewing handles the seams, the poles and the edges on the axis without special
  cases, and it is the tested sewing of stage 1 (same note, § 3.2).
- **The interpolation follows `approx_tol`.** It used to take 65 points whatever the tolerance; a
  wavy curve was then off by 1.1e-2 for an `approx_tol` of 1e-5. The sides are now sewn at the
  deviation reached, so that they meet the exact caps (same note, § 7, comment 1).
- **The holes of a face turned completely are voids.** The comparison with OpenCascade found the
  case: two closed shells where one was expected (design note `brep2_pr10_occt_python.md` § 3).

## Pipe

`make_pipe(m, profile, path, options)` sweeps a profile along a path, an edge or a G1 wire. The
profile is carried by the rigid motion of a moving frame of the path: the frame at the start of
the path is the reference, and the profile need not lie in the normal plane nor touch the path
(like `BRepOffsetAPI_MakePipe` of OpenCascade; design note `brep4_pr02_pipe.md` § 4.1).

1. **Check.** The profile is an edge, a wire or a face, checked before any measure; the path an
   edge or a wire (`invalid_id`); `tol` and `approx_tol` positive (`invalid_bounds`).
2. **The path as one curve.** Edge k of the wire runs on the parameters [k, k + 1], in the sense of
   the wire (a reversed edge from its u2 to its u1). Each edge of the path is swept by its own
   frame up to its end, taken as the limit from the left: a tolerated corner or a jump of the frame
   at a junction does not pass from one edge to the next.
3. **The size of the profile**, ρ: the largest distance of the profile from the start of the path.
4. **Corners.** At each junction (and at the closure of a closed path), the angle between the
   tangents times ρ must stay within the tolerance of the junction: the largest of `tol` and the
   tolerance of its vertex. Otherwise: `non_generic_configuration`.
5. **The frame** (`gbs::MovingFrame`):
   - **rotation-minimizing** (the default): double reflection from station to station (Wang,
     Jüttler, Zheng, Liu), the stations doubled from 8 per piece until the frame moves by less
     than `approx_tol / ρ` at the stations two passes share; between stations, a double
     reflection from the previous one. On a closed path, the residual angle (the holonomy of the
     path) is spread linearly along it;
   - **Frenet**: refused where the curvature vanishes, on a path without second derivatives, or
     where the binormal turns over (also across a junction);
   - **fixed binormal**: refused where the tangent is along the binormal; a null binormal is
     `invalid_bounds`.

   The vector that carries the law (the Frenet binormal, the projected fixed binormal) is followed
   from point to point, intervals halved while it turns by more than π/8: an inflection between
   two sample points is found (same note, § 3).
6. **Jumps and closure.** The profile placed at the end of an edge and at the start of the next one
   must agree within the tolerance of the junction; on a closed path, the profile must come back
   onto itself.
7. **Folds.** At 65 points per path edge and for each point q of the placed profile, the speed of q
   along the path has the tangent component $1 - \vec\kappa \cdot (q - c)$; it must stay above
   1e-9. A path without second derivatives gets its curvature by differences of the tangent.
8. **Self-intersection.** Polylines of the profile (one segment for a straight edge, 16 otherwise)
   are placed at stations about ρ/2 apart, at most 200 000 quadrilaterals; two quadrilaterals more
   than πρ (plus two steps) apart along the path must not cross. Closer ones are left to the folds.
9. **Surfaces**, decided once per path edge, on the motion of the frame and not on its law:

   | Path edge | Motion along it | Surface |
   |---|---|---|
   | a segment (recognized on its points, at `tol`) | a translation (checked at 4 points) | the prism of the placed profile edge, as `make_prism`: plane, cylinder, exact NURBS extrusion |
   | an arc of circle (a circle through three of 49 points of the edge, all within `tol` of it) | a rotation around the axis of the circle (checked at 4 points) | the revolution of the placed profile edge, as `make_revolution`: cylinder, cone, sphere, torus, exact NURBS revolution |
   | anything else | — | a B-spline (below) |

   The arc is recognized on its points, whatever the type of its curve: an arc given as a rational
   B-spline gives the same torus as an exact circle.
10. **Approximated surfaces.** The profile edge, as a NURBS, is placed by the frame at n + 1
    stations of the path edge and skinned (`loft`, cubic across, the stations at fixed v). The
    deviation is measured between the stations (quarters, middles, three quarters), at 5 points
    per knot span of the profile, against the exact sweep: the profile placed by the frame at the
    same parameter. n starts at 4 and doubles while the deviation exceeds `approx_tol`, up to
    4096; beyond, `pcurve_approximation`. Neighbouring surfaces share the placed profile at their
    junction exactly.
11. **Topology**, that of `make_prism` (`sweep_detail::sweep`, steps 4 to 6 above): the caps are the
    profile and its copy placed at the end; a closed path has no caps. The sewing tolerance covers
    the gaps measured at the junctions.

### Decisions

- **The exact case is recognized on the motion, not on the law of the frame.** Any profile along an
  arc gives an exact surface of revolution, with the rotation-minimizing frame as with Frenet
  (design note `brep4_pr02_pipe.md` § 8, point 1).
- **Between stations, a double reflection rather than an interpolated angle**: the same accuracy,
  without a reference angle to choose (same note, § 8, point 2).
- **The deviation is measured on the surface**, against the profile placed by the same frame; the
  frame is computed to `approx_tol / ρ`, so that it does not move the profile by more than
  `approx_tol` (same note, § 4.3, § 8, point 3).
- **A tolerated corner**: an angle that, times the size of the profile, stays within the tolerance
  of the junction. The path is G1; mitred corners are not built (design note `brep_palier4.md`
  § 8, question 4).
- **A global self-intersection test.** Before it, a square of 0.4 swept along a helix of pitch 0.2
  gave a solid declared valid, its overlap counted twice in its volume (`brep4_pr02_pipe.md` § 9,
  point 1).

## Offset of a face

`offset_face(m, f, d, tol)` builds the face at the distance d along the normal of its surface,
$S_u \times S_v$ (design note `brep4_pr03_offset_surfaces.md` § 8).

1. **The offset surface**, on the box of the pcurves of the face (`offset_surface`):
   - a primitive gives the exact primitive (`primitive_offset`): the plane moved, the cylinder,
     sphere or cone of another radius (the cone shifts its v by $-d \sin\alpha$), the torus of
     another minor radius;
   - an `OffsetSurface` gives the offset of its basis at the sum of the distances, if its own
     offset does not fold;
   - any other surface gives `OffsetSurface(S, d)`.

   Where the offset folds on the box, `offset_surface` returns nothing and `offset_face` fails with
   `invalid_bounds`.
2. **The folds.** With $k_1$, $k_2$ the principal curvatures, $P_u \times P_v = (1 - d\,k_1)(1 -
   d\,k_2)\,S_u \times S_v$: the offset is regular while both factors are positive (Maekawa).
   `offset_margin` returns the smallest $1 - d\,k$: sampled on 33 values per direction plus 4 per
   knot span, then refined by a pattern search around the 4 lowest samples to 1e-6 of a step. The
   threshold is 1e-9, that of `make_pipe`. The curvatures come from the second fundamental form
   written on an orthonormal basis of the tangent plane; the usual $H \pm \sqrt{H^2 - K}$ loses
   half the digits at an umbilic. A primitive is checked on the box: a torus keeps $r + d > 0$ and
   its circle of centres away from the axis; a cone keeps one nappe and a positive radius at both
   ends of the box (same note, § 4, § 5).
3. **The edges.** Each pcurve is reused, shifted by the dv of the cone. Each edge of the face gives
   a new edge, the `CurveOnSurface` of its pcurve on the offset surface, at the parameters of the
   old one; its tolerance is the largest of `tol` and the old one.
4. **The vertices.** A vertex of the face gives one vertex per point it moves to, reused within its
   tolerance: the apex of a sector of a cone becomes an arc between two vertices.
5. **The poles.** A degenerate edge stays degenerate when its offset is a point (8 samples within
   the tolerance): the poles of a sphere. The apex of a cone becomes a closed edge, a circle.

### `OffsetSurface`

$P = S + d\,n$, $n = N / w$, $N = S_u \times S_v$, $w = |N|$. Its derivatives are exact at any
order: Leibniz's rule on $N$, $w^2 = N \cdot N$ and $N = w\,n$ gives each $P^{(a,b)}$ from the
derivatives of S up to $(a + 1, b + 1)$, in one pass on S. Near a pole (S_u or S_v vanishing within
1e-4 of the bounds), the derivatives lose the digits of the distance to the pole: they are
extrapolated, cubically, from four points 5e-4 away. A basis without second derivatives gives first
derivatives by central differences, and nothing beyond (same note, § 3).

### Decisions

- **The same parametrization.** The offset keeps (u, v): the pcurves are reused as they are,
  shifted for the cone (design note `brep2_pr08_sweep_offset.md` § 3.3).
- **Exact derivatives** rather than finite differences: the marching of the intersections needs
  second derivatives to tell a tangency along a curve from an isolated contact. With differences, a
  plane tangent to an offset NURBS cylinder gave two points and a singular result; it now gives the
  tangent line (`brep4_pr03_offset_surfaces.md` § 6).
- **No intersection algorithm of its own.** The offsets of primitives are primitives (closed
  forms); the other offsets go through the marching (same note, § 11, point 6).
- **An offset that folds is refused**, for a primitive as for a B-spline. A sphere of radius 1
  offset by −1 used to give a face reduced to a point, and by −1.5 a sphere turned inside out, both
  valid for `check` (`brep2_pr08_sweep_offset.md` § 7, comment 5).
- **One vertex per point a vertex moves to.** Indexed by the old vertex, the two ends of the arc an
  apex of a half cone becomes shared one vertex, off two curves (same note, § 7, comment 4).

## Offset of a solid

`offset_solid(m, s, d, options)` moves every face of the solid, its voids included, by d along the
outward normal of the solid, with sharp joints (design note `brep4_pr04_offset_solid.md` § 4;
Rossignac and Requicha 1986). The steps of `thick_detail::offset_faces`:

1. **Faces and distances.** Each face gets its distance along the normal of its surface: d, signed
   by its orientation in its shell.
2. **Edges: tangent or sharp.** At 9 points of each edge, with $n_1$, $n_2$ the outward normals of
   its two faces and $d_1$, $d_2$ their distances: $|d_1 n_1 - d_2 n_2| \le$ `tol` at every point
   makes the edge tangent (faces tangent at the same distance, a seam, two faces removed by
   `make_thick`); at no point makes it sharp; at some points only, it is refused.
3. **How far the faces go on.** Past a sharp edge of angle a between the normals, the new edge is
   $|d_2 - d_1 \cos a| / \sin a$ from the old one along the first face. Each face is continued by
   twice the largest of these gaps plus 10 `tol` (the vertex of three faces goes further than its
   edges), at most `max_extension` × |d|; beyond, refused.
4. **The offset surfaces, continued.** `offset_surface` on each face, refused where it folds on
   the face. A primitive is continued on a wider box (a periodic parameter to one period at most,
   a sphere to its poles, a cone before its apex). A B-spline is continued by the polynomials of its
   end spans (`extrapolated_v`, then across by `invertUV`), except where it closes (its seam) and
   past a degenerate side (a pole). Other surfaces (a surface of revolution, a moved surface) are
   not continued. A length is turned into a parameter by the slowest speed of the side, at 9
   points, ignoring speeds within 1e-9 of the largest (a pole).
5. **Tangent edges.** The pcurve of the edge on the offset surface, continued past its ends by the
   polynomial of its end span (`extrapolated`), the length turned into a parameter by its speed on
   the offset at its slower end.
6. **Vertices**, the point common to the offsets around each vertex:
   - all its edges tangent: the offset of any of its faces at the same parameters (the poles of a
     sphere, the single vertex of a torus); the faces must agree;
   - a tangent edge and sharp ones: the point of the continued pcurve where the other faces meet
     it, by Gauss-Newton on its parameter and their (u, v); the other tangent edges must go through
     it within `tol` / 10;
   - all its edges sharp: Gauss-Newton on the point and the (u, v) of each face, started at the
     least-squares point of the offset tangent planes of smallest step (complete orthogonal
     decomposition). Three faces make a square system; more must agree within `tol` / 10;
   - two faces only (a vertex between two arcs of a circle, a vertex at a pole on a cut): the point
     of the intersection of the two offsets in the plane through the old vertex $p_0$ across it,
     $(x - p_0) \cdot (n_1 \times n_2) = 0$.

   Gauss-Newton starts at the parameters of the old vertex, or, at a pole (where the Jacobian is
   singular), at those of the starting point on the offset. A step is halved while it does not
   lower the residual or the residual cannot be evaluated (a continued pcurve out of its bounds).
   A face with a pole at a sharp vertex leaves the pole of its offset: its degenerate edge is left
   out of its wire, the neighbouring pcurves must meet in (u, v); if the pole of the offset lies
   behind the offsets of all the other faces, the face would cover it and change its topology:
   refused.
7. **New edges.** A tangent edge: its continued pcurve, checked for the two offsets meeting along
   it. A sharp edge: the intersection of the two continued offsets (`intersect`: closed forms
   between primitives, marching otherwise), the branch through the two new vertices within 10
   `tol`; among several, the one whose middle is nearest that of the old edge. A branch is a loop
   if it is closed or its ends meet (the box of a closed NURBS surface cuts the loop at its seam);
   on a loop, the edge is the arc, either way round, whose middle is nearest that of the old
   edge; a closed edge is the whole loop, run from its vertex. A face vanishes when a new edge is
   reduced to a point or turns back against the old one: refused.
8. **Faces**, on the offset surfaces with the new wires; the offset is checked regular on each new
   face (its continuation was not).
9. **Checks.** `check` of the new solid. Then the self-intersection: the section of each pair of
   new faces that share no vertex and whose boxes overlap must be empty (its debris erased).

### Decisions

- **Sharp joints**, the intersection of the continued offsets, as `BRepOffsetAPI_MakeThickSolid`
  with `GeomAbs_Intersection` in OpenCascade; no rounded joints (design note `brep_palier4.md` § 8,
  question 8).
- **An edge is classified at 9 points** by $|d_1 n_1 - d_2 n_2| \le$ `tol`; an edge partly tangent is
  refused (`brep4_pr04_offset_solid.md` § 9, point 1).
- **The faces are continued by twice the gap of the joint plus 10 `tol`**, at most 100 |d| by
  default; only primitives and B-splines are continued (same note, § 9, point 3).
- **No face at a vertex**: the vertex is the point where the offsets meet. More than three sharp
  faces must agree; otherwise refused (same note, § 9, point 4).
- **Self-intersections are found by sections between faces with no common vertex**, and only for
  the pairs whose boxes overlap: 165 ms for 162 planar faces before the filter, 36.5 ms after (same
  note, § 9, point 5, § 10).
- **The apex of a cone is refused**: the offset folds there, or the apex, whose offset is not a
  point, is named. Which check refuses first depends on whether the apex falls on the end of the
  box of the face or a rounding error past it (`primitive_offset` compares them exactly). CATIA
  would continue the face to the apex of the offset cone (same note, § 9, point 6).
- **Self-intersections are refused, never repaired** (`brep_palier4.md` § 8, question 10).

## Thick solids

`make_thick(m, s, removed, t)` is a boolean (design note `brep4_pr04_offset_solid.md` § 5):

1. Check the solid, the tolerance, the thickness (|t| > `tol`), and that each removed face is a face
   of the solid.
2. Offset the solid by −t (step 1 to 9 above), the removed faces by 0: they stay in place. An edge
   between two removed faces is tangent ($d_1 = d_2 = 0$) and stays where it is; a vertex between
   two removed faces and a wall is where that edge meets the offset wall.
3. `cut(s, offset)` for t > 0; `cut(offset, s)` for t < 0. The removed faces are coincident in
   both operands, and the boolean of coincident faces removes them: the shell opens there.
4. The result must be one solid ("the thick solid is not one solid" otherwise); the intermediate
   offset is erased.

Without a removed face, the cut leaves a solid with one void. A face removed tangent to a wall is
refused: its edge would be tangent between two faces at different distances.

### Decision

- **A boolean rather than building the two skins.** It reuses the booleans and the coincident
  faces of stage 2 (design note `brep_palier4.md` § 8, question 9).

## Unifying faces

`unify_faces(m, faces, tol)` merges adjacent faces of one domain (design note `brep4_pr01_unify.md`
§ 2.1; `brep4_pr01ter_join_bsplines.md` § 2.2). The booleans call it on the faces they keep
(`BooleanOptions::unify`, true by default), after the edges with more than two faces are split and
before the shells are formed.

1. **A work list of edges**, each with the faces that use it; a merge puts back only the edges of
   the new face.
2. **For each pair of faces across an edge, `merge_faces`:**
   1. *Domain.* The same surface object: the identity map of the parameters. Two primitives of the
      same kind: an affine map, fitted by least squares on samples of the boundary of the second
      face where it is regular, then checked at `tol` (coplanar planes: a rigid map of the plane;
      coaxial cylinders: a shift of the angle and the height). Periodic parameters are unwrapped
      around a first map taken from the derivatives at a regular point. The period is that of the
      primitive, whatever its box.
   2. *Sense.* The outward normals, orientation in the shell included, must agree.
   3. *Alignment.* The pcurves of the second face are mapped into the parameters of the first (exact
      for B-splines), shifted by whole periods so that the common edges lie at the same place.
   4. *Loops.* The common edges are dropped and the remaining co-edges chained into loops; a common
      edge used by a third face prevents the merge; there must be one loop of positive area.
      Parameters are compared one by one, each with its own tolerance (1e-6 of its extent, at most
      1e-6 of its period).
   5. *Window.* A face across the seam gets a window of the periodic parameter centred on it
      (`ElementarySurface::with_box`) and no seam; a face that goes exactly round opens its window
      on itself; one that goes past the period is refused.
3. **When `merge_faces` fails**: a face on a plane in B-spline form next to a coplanar face is put
   on the `Plane` primitive (`to_plane`, the surface affine on a 7 × 7 grid of its parameter
   rectangle) and the pair tried again; two faces on two distinct B-spline surfaces that join with
   C1 continuity at least along the side of their common edge (`join_surfaces`) are put on the
   joined surface and merged, or put back as they were if the merge fails. A pair that fails is
   remembered and not tried again.
4. **Faces of a sphere around a pole** (the face and its pole within an open hemisphere around the
   mean direction of its boundary, a margin of 0.05 on the cosine) are put on the sphere turned
   away from it (`reframe_pole`): no seam and no pole.
5. **Edges joined**: `join_edges` (two pieces of one curve, end to end at a vertex nothing else uses,
   with the same pcurve), `join_seams` (pieces of a seam of one face on a primitive), then
   `join_smooth_edges` (B-spline curves that join C1, or pcurves that join C1, giving a
   `CurveOnSurface` on the first face). The vertices at the ends are raised to the tolerance of
   the joined edge.
6. **Clean-up.** Edges and vertices no longer used are erased; the shells that hold the faces are
   updated.

### Decisions

- **One connected region of a surface is one face**, wherever the seam of the parametrization
  falls; a seam edge exists only where the face goes round the period (level 1: a shifted window,
  without changing the model). Level 2, a periodic topology without seam edges (as Parasolid and
  CGM do), is left to a later stage (design note `brep_palier4.md` § 0 ter, § 8, question 12).
- **Checked at `tol`, not at the confusion radius**: two faces a few tolerances apart stay two
  faces, where `ShapeUpgrade_UnifySameDomain` of OpenCascade merges them by raising the tolerances;
  the quality aimed at does not degrade the tolerances (`brep4_pr01_unify.md` § 2.1, § 4).
- **A plane in B-spline form is put on `Plane` only when a coplanar face is next to it**: an isolated
  planar face keeps its B-spline (same note, § 5, point 3).
- **B-splines are merged from C1 continuity on** (a knot removed); a C0 join, a kink, stays two
  faces (`brep4_pr01ter_join_bsplines.md` § 6, point 2).
- **On by default in the booleans**, compared to OpenCascade unified by
  `ShapeUpgrade_UnifySameDomain`: the same number of faces, or fewer where OpenCascade keeps two
  pieces of one face (a line of contact, the pinched side of Viviani's cylinder), never more
  (`brep4_pr01_unify.md` § 3.2).

## Known limits

| Limit | Status | Source |
|---|---|---|
| A curve neither primitive nor B-spline that 4096 intervals do not approximate within `approx_tol` is refused | below the target | same note, § 7, comment 1 |
| `approx_tol` of `make_prism` and `make_revolution` is not exposed in Python | below the target | `python/gbsBindBrepOps.cpp` (`make_prism`, `make_revolution`) |
| Pipe: G1 paths only, no mitred corners; no variable section, no two rails, no imposed twist | below the target | design notes `brep_palier4.md` § 1.2, § 8, question 4; `brep4_pr02_pipe.md` § 4.5 |
| Pipe: the self-intersection test works on polylines; an overlap smaller than their error (about 2 % of ρ for a circle) may be missed; the tolerance of a contact between two parts of the sweep is not `tol` | below the target | `brep4_pr02_pipe.md` § 4.5, § 8, point 6 |
| Pipe: a torus of null collar (R = r) is refused as a fold | below the target | same note, § 8, point 5 |
| Pipe: rotation-minimizing frame refused beyond 65 536 stations, skinning beyond 4096 stations | below the target | same note, § 3, § 4.3 |
| Pipe: on a closed path that is not planar, the holonomy correction turns the frame along the arcs: approximated surfaces, not exact ones | below the target | same note, § 4.2 |
| Offset surface: a fold narrower than a sample step, away from the 4 lowest samples, may be missed | below the target | `brep4_pr03_offset_surfaces.md` § 11, point 3 |
| Offset surface: derivatives near a pole extrapolated, to about 1e-7 | below the target | same note, § 11, point 2 |
| Offset surface of a basis without second derivatives: first derivatives only, by differences | below the target | same note, § 3 |
| A cone whose box crosses its apex (two nappes) is refused | below the target | same note, § 11, point 7 |
| `offset_solid`: the apex of a cone is refused | below the target (CATIA continues to the apex of the offset cone) | `brep4_pr04_offset_solid.md` § 9, point 6 |
| `offset_solid`: sharp joints only; no rounded offset, no offset of an open shell | below the target | `brep_palier4.md` § 1.2, § 9 |
| `offset_solid`: an edge partly tangent is refused; `make_thick`: a removed face tangent to a wall is refused | below the target | `brep4_pr04_offset_solid.md` § 6, § 9, point 7 |
| `offset_solid`: more than three sharp faces at a vertex must agree within `tol` / 10 (the apex of a regular pyramid: not tested) | below the target | same note, § 4.3, § 9, point 4 |
| `offset_solid`: a face whose offset would cover the pole of its sphere is refused (a change of topology) | below the target | same note, § 9, point 9 |
| `offset_solid`: a face that meets itself, or two neighbours that meet far from their common edge, are not seen | below the target | same note, § 9, point 5 |
| `offset_solid`: B-splines not continued across their seam or past a pole; other surfaces not continued | below the target | same note, § 9, point 10 |
| Self-intersections are refused, never repaired | below the target | `brep_palier4.md` § 8, question 10 |
| `offset_solid` on a NURBS cylinder, a lune and a half ball of `BRepPrimAPI_MakeSphere`: OpenCascade gives no valid solid, gbs does | above OpenCascade | `brep4_pr04_offset_solid.md` § 8 |
| `unify_faces`: two distinct B-splines of the same geometry other than planes (stacked NURBS cylinders) are not merged | below the target | `brep4_pr01_unify.md` § 4 |
| `unify_faces`: a face that goes round keeps a seam; a sphere holding both poles keeps its degenerate edges; the apex of a cone stays | OpenCascade often does the same; below the target | same note, § 4; `brep_palier4.md` § 0 ter |
| `unify_faces`: a cap of a sphere larger than a hemisphere keeps its pole | below the target | `brep4_pr01_unify.md` § 4 |
| `unify_faces`: rational surfaces not joined; a T junction is not seen by `sew`; a G1 join with different speeds stays two faces | below the target | `brep4_pr01ter_join_bsplines.md` § 5 |
| `unify_faces` is called by the booleans only; `split` and `sew` do not call it | below the target | `brep4_pr01_unify.md` § 4 |

## Design notes

- [`brep2_pr08_sweep_offset.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr08_sweep_offset.md):
  extrusion, revolution, face offset (its § 3.3 on `OffsetSurface` is replaced by
  `brep4_pr03_offset_surfaces.md`).
- [`brep2_pr10_occt_python.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr10_occt_python.md):
  the voids of a revolution.
- [`brep_palier4.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier4.md):
  the plan of stage 4 (pipes, offsets, thick solids, unified faces).
- [`brep4_pr01_unify.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr01_unify.md),
  [`brep4_pr01ter_join_bsplines.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr01ter_join_bsplines.md):
  unified faces.
- [`brep4_pr02_pipe.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr02_pipe.md):
  moving frames and pipes.
- [`brep4_pr03_offset_surfaces.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr03_offset_surfaces.md):
  offset surfaces.
- [`brep4_pr04_offset_solid.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr04_offset_solid.md):
  offset solids and thick solids.

## See also

- [Sweeps](../guide/05_sweeps.md), [Offsets and thick solids](../guide/07_offsets_and_thick.md).
- [How booleans work](booleans.md): the boolean behind `make_thick`, the call to `unify_faces`.
- [Builders and sewing](builders_and_sewing.md): the sewing that assembles the sweeps.
- [Known limits](../limits.md).
