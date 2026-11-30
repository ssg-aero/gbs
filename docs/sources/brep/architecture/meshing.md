# How meshing works

This page describes how `mesh` turns the faces of a shape into triangles: how the edges are cut,
how each face is triangulated and refined in its parameter space, how the faces are put together,
and what the result guarantees. The user's side is in the chapter [Meshing](../guide/10_meshing.md).

| Header | Role |
|---|---|
| `gbs-brep/mesh.h` | `MeshOptions`, `curve_parameters`, `MeshBuilder` (edges, boundaries, faces), `Mesh`, `mesh`, `area`, `volume`, `open_sides` |
| `gbs-mesh/cdt.h` | `ConstrainedDelaunay`: the constrained Delaunay triangulation of the plane, generic |
| `gbs-io/mesh_writer.h` | STL (binary and ASCII) and OBJ files of a `Mesh` |
| `gbs-io/real_format.h` | the shortest exact form of a number, with a point whatever the locale (shared with the STEP writer) |

The mesher depends on nothing but gbs: the triangulation is written in the repository.

## The algorithm

`mesh(m, s, options)`:

1. **Check the options.** A deflection or a `max_edge` negative or not finite gives
   `invalid_tolerance`; an angle not above 0 or not finite, a `min_angle` negative or not finite
   gives `invalid_options`.
2. **Resolve the deflection.** A deflection of 0 becomes 1e-3 of the diagonal of
   `exact_bounding_box(m, s)` (`classify.h`), not of the sampled `bounding_box(m, s)`: the extrema of each
   coordinate on the edges (sampled, then Brent) and inside the faces (the local extrema of a
   24 × 24 grid refined by Brent in u and v, kept when in the face).
3. **List the faces with their orientation.** The faces of the shells of the shape, each with its
   orientation in the first shell that uses it; then the faces in no shell, `Forward`.
4. **Mesh each face** (`MeshBuilder::face`, below). The first face that fails gives its error.
5. **Assemble.** The triangles of a face used `Reversed` are turned over (two corners swapped), and
   their normals with them. Each corner gets the normal of the surface there. The vertices used by
   the triangles are kept, in their order of creation; then `Mesh::edges` lists, for each
   non-degenerate edge of the shape, the vertices along it, adding those no triangle reaches.

The model is only read: `mesh` adds nothing to it.

## Edges: cut once, shared

Each edge of the model, not each co-edge, is cut once (`MeshBuilder::edge`), and its points are
kept. Every face that uses the edge reads the same parameters t on its pcurve, so that the points
along the edge are the same vertices of the mesh in every face: the mesh is watertight along the
shared edges by construction (design note `brep_palier3_mesh.md` § 0, § 3).

1. **The pieces of the curve** (`curve_parameters`): the Bézier segments of a B-spline
   (`CurvePieces`, cut at [u1, u2]); a curve that is not a B-spline is sampled instead.
2. **Split.** Each piece is halved (de Casteljau) while its poles may be farther than the
   deflection from its chord (the convex hull bounds the curve: a certified bound), while its
   control polygon turns by more than the angle, or while its chord is longer than `max_edge`.
   No piece is split below 1e-9 of the parameter range.
3. **Merge.** Consecutive pieces are merged while the same bounds, on their poles together and
   their junctions included, still hold. The length of a run is doubled while it holds, then
   bisected: O(k log k) tests of poles for a run of k pieces. A curve of intersection with hundreds
   of knots gets no more points than its shape asks for. A sampled piece is not merged.
4. **Refine on the faces** (`MeshBuilder::edge`). Each segment is halved, to a depth of 16, while
   on one of the faces of the edge:
   - the surface at the quarters or the middle of the chord of the pcurve is farther from the 3D
     chord than the deflection. The gap between the pcurve and the edge, measured at the ends, the
     quarters and the middle at the same parameters, is added to the deflection: a pcurve follows
     its surface only within its approximation;
   - the segment is longer than 1 in the [scaled space](#the-scaled-space) of the face: the
     boundary is cut to the size of the triangles the face wants against it;
   - the normals of the surface at its ends turn by more than the angle (a negligible normal, at a
     pole, counts as none);
   - its chord is farther from the surface than tan(angle / 2) times the spacing the face asks for
     there, from the curvature at the middle of the segment (the largest turn of the normal along u
     or v over a thousandth of the segment): a triangle that wide leans on the surface by half the
     angle at most, far from folding.

   The boundary of a face is never refined by its triangulation: it must already be what the
   triangulation asks of its sides (design note `brep3_mesh_convergence.md` § 4.1).
5. **Vertices.** The end vertices are those of the vertices of the model; the inner points are new
   vertices on the 3D curve of the edge.

A degenerate edge (a pole, the apex of a cone) has no 3D curve. Its points are taken on its
pcurve, as many as the angle asks for a full turn around the point, in proportion of the side of
the face it spans: 13 segments for a whole side at 0.5 radian. All of them are one vertex.

## Faces: a constrained Delaunay triangulation in a scaled (u, v) space

### The boundary

`MeshBuilder::boundary` gives one loop of (u, v) points per wire of the face, the outer one first:
the pcurve of each co-edge at the parameters of its edge, in the order and the sense of the wire,
each point with its vertex of the mesh. A seam appears twice in a loop, at u1 and at u2, with the
same vertices; the points of a degenerate edge are one vertex. A co-edge without pcurve gives
`missing_pcurve`; an edge whose pcurves do not share its parameter (`same_parameter` false) gives
`not_same_parameter`. A boundary whose box has no area gives `degenerate_wire`.

### The scaled space

The face is triangulated in $(a\,u, b\,v)$. With $\overline{|S_u|}$ the mean length of $S_u$ and
$k_u$ the mean normal curvature along u, both on a grid of 9 × 9 points of the box of the boundary:

$$
a = \frac{\overline{|S_u|}}{h_u}, \qquad
h_u = \min\left(\sqrt{\frac{8\,\delta}{k_u}},\ \frac{\alpha}{k_u},\ L\right)
$$

and likewise for b along v, with δ the deflection, α the angle and L the size of the face. $h_u$
is the spacing the chord of a curve of curvature $k_u$ needs to stay within the deflection and to
turn by less than the angle. The stretching is then bounded: $h_u$ is reduced until the sag of
its chord along the iso line, $k h_u^2 / 8$, stays under $\tan(\alpha / 2)\,h_v$, and likewise
along v, with k the curvature of the iso line in 3D (the turn of $S_u$, its geodesic curvature
included, or of the normals if larger). Otherwise a narrow strip curved along its length (the
rounded edge of a blade) got triangles 300 times longer than wide, whose chords stood up against
the surface and folded. The bound only acts where the deflection is large against the radius
across: on a cylinder or a sphere of ordinary size nothing changes. The grid is taken on the box
of the pcurves of the face, and the same scales serve to cut its edges (step 4 above). The curvature is the total turn of the normals between neighbouring
samples over the total length between them: a pole, where the normals turn over no length, weighs
nothing. A normal or a tangent under 1e-6 of the mean lengths is taken as zero: at the apex of a
cone, rounding left a reversed normal 3e-17 long, which made the cone look curved along its
generatrices. A sphere gets triangles about isotropic in 3D; a cylinder gets triangles long along its
generatrices, where nothing curves (design note `brep3_pr04_shapes.md` § 3.1).

```{image} ../images/me_uv.png
:alt: The triangles of the side of a cylinder and of a sphere in their (u, v) space, at a deflection of 1e-2: on the cylinder, long triangles along v; on the sphere, a jagged row at each pole, where the triangles with two corners on the pole were removed
```

On the left, the side of a cylinder of radius 1 and height 2 at a deflection of 1e-2: 64 triangles
from the bottom circle to the top one. On the right, the sphere of radius 1: the triangles that had
two corners on a pole are gone, which leaves the jagged rows at v = ±π/2.

### The triangulation

`ConstrainedDelaunay` (design note `brep3_pr02_cdt.md` § 2):

1. **Bowyer-Watson.** Points are inserted one at a time in a super-triangle 20 times the size of
   the box; the triangles whose circumcircle holds the point form a cavity, retriangulated as a fan
   around it. The point is located by a walk from the last triangle, or from a corner given (the
   mesher gives a corner of the triangle a centre belongs to). The cavity never crosses a
   constrained edge, except the one the point lies on, which is split. A point within 1000 ε of a
   vertex (ε the machine epsilon, times the size of the box) is that vertex.
2. **Constraints.** Each segment of the boundary is constrained. A segment missing from the
   triangulation is recovered by flipping the edges it crosses, found by a walk from its first end
   (Sloan); the new edges are then flipped back to Delaunay where they may. A vertex on the
   segment splits the constraint there; two constraints that cross raise an error, and the face
   fails with `non_generic_configuration`.
3. **The domain.** From the super-triangle, the parity of the number of constrained edges crossed
   tells the inside from the outside, holes and islands included. `domain()` and `place()` give
   this before any removal, so that the mesher can refine the domain: a point inserted inside keeps
   its cavity inside.
4. **Removal** of the triangles outside, at the end.

The orientation and incircle tests are Shewchuk's exact-sign predicates: the same decisions on
every platform. Triangles are counter-clockwise. The triangulation on its own, with its cost and
its limits, is in [Meshing](../../geometry/algorithms/meshing.md) of the geometry.

### The refinement

Passes over the triangles of the domain, until a pass inserts no point. A triangle found within
the options is kept in a table and not judged again: its corners do not move. The criteria, in the
order of the code (`MeshBuilder::triangulate`):

1. **Too small**: a triangle whose longest side is under 1e-9 of the scaled box is left as it is.
2. **Pole**: two corners at the same vertex (along a pole) — nothing to do; the triangle has no
   area and is left out of the mesh at the end.
3. **Folded**: the normal of the 3D triangle against $S_u \times S_v$ at its centroid, or, for a
   triangle with no side on the boundary, at one of its corners (more than 90°).
4. **Each inner side** (not a constrained boundary segment): longer than `max_edge` in 3D, or the
   surface at its middle farther than the deflection from the 3D triangle.
5. **Centroid**: the surface there farther than the deflection from the 3D triangle.
6. **Angle**: the normals of the surface at the two ends of a side turning by more than the angle
   (an unknown normal, at a pole, counts as none), except along a side of the boundary, which no
   inner point changes and step 4 of the edges holds.
7. **Quality**: the smallest angle of the triangle, in the scaled space, under `min_angle`.

Criteria 3 to 6 are defects of geometry, 7 of quality. The point given to a triangle:

- its **circumcentre** in the scaled space, when it lies inside the domain and does not encroach a
  boundary segment (it is not in the circle whose diameter is that segment: Ruppert);
- otherwise, for a defect of geometry only, a point inside the triangle: its **centroid**, or, at a
  pole, the point of its median from the pole whose free parameter stays between those of the other
  two corners; a folded triangle gets its centroid. A defect of quality alone gets nothing.

The points of a pass are inserted one by one, each only if its triangle still exists, up to
`max_points` points in the face. When a pass inserts nothing, the face is complete if no defect of
geometry is left; otherwise `Mesh::incomplete` lists it. Finally the triangles outside are removed,
and those with two corners at one vertex dropped.

### Poles and apexes

A corner at a pole or an apex is one 3D point whatever its free parameter (u at the pole of a
sphere, at the apex of a cone). A triangle with one corner there is measured where it is in 3D:
that corner takes the free parameter of the other two (`mesh_detail::combination`), the middle of
a side from the pole lies on the iso line of its other end, the centroid between the iso lines of
the other two corners. The same holds for the test of folding and for the normal at that corner in
the mesh: the normal of the surface just inside the triangle, (u, v) moved by 1e-3 toward its
centroid; failing that, the normal of the triangle.

## Orientation and normals

`FaceMesh::triangles` turn counter-clockwise in (u, v), that is along $S_u \times S_v$. In the
`Mesh`, the triangles of a face used `Reversed` in its shell are turned over, so that the mesh of a
solid faces outward ($V > 0$) and the mesh of a shell sewn facing inward has a negative volume.
Each corner has the unit normal of the surface, oriented likewise; where $S_u \times S_v$ is small
against $\max(|S_u|, |S_v|)^2$ (a pole), the normal from just inside the triangle. A normal of the
surface that points against its triangle is kept, and its face listed in `Mesh::folded`.

## What the mesh guarantees

- **Watertight along shared edges.** Two faces that share an edge share the vertices along it. The
  mesh of a closed shell is closed: `open_sides()` is 0, every side used once in each sense.
- **Oriented.** The triangles turn counter-clockwise seen from outside a solid; the corner normals
  are unit vectors on the same side as their triangle, except on the faces listed in `folded`.
- **On the geometry.** The vertices along an edge are on its 3D curve; the inner vertices of a face
  are on its surface.
- **Within the options**, on every face not listed in `incomplete`: at the four points tested per
  triangle, within the deflection; normals within the angle; sides within `max_edge`. The smallest
  angle is not guaranteed: a triangle under `min_angle` whose circumcentre encroaches the boundary
  keeps its angle, and its face is not listed in `incomplete` for it.

It does not guarantee:

- the deflection everywhere on a triangle: it is tested at four points (up to 4 % above it,
  measured);
- triangles of good shape in 3D near a pole (they are judged in the scaled space);
- a boundary refined for its faces beyond what step 4 of the edges gives (16 halvings at most):
  the triangulation never inserts a point on the boundary;
- anything on an invalid model: a missing pcurve, an edge not same-parameter, a boundary crossing
  itself in (u, v) are refused, not repaired.

The measures: `area` sums the areas of the triangles; `volume` sums the signed tetrahedra from the
origin, $\frac{1}{6}\sum p_0 \cdot (p_1 \times p_2)$, positive for a closed mesh facing outward;
`open_sides` counts the oriented sides not used once in each sense.

## Measured against OpenCascade

Shapes built by OpenCascade and read by gbs (STEP), and gbs booleans on them, meshed by gbs and by
`BRepMesh_IncrementalMesh` at the same absolute deflection (1e-3 of the diagonal) and the same
angle (0.5); the deviation measured by `BRepExtrema` at the centroids of 300 triangles (design note
`brep_palier3_mesh.md` § 9.2):

| Shape | gbs: triangles | gbs: deviation / deflection | OpenCascade: triangles | OpenCascade: deviation / deflection |
|---|---|---|---|---|
| box | 12 | 0 | 12 | 0 |
| cylinder R 5 h 10 | 424 | 0.31 | 212 | 0.43 |
| sphere R 3 | 3 796 | 0.98 | 2 836 | 0.76 |
| cone with apex | 1 574 | 0.22 | 511 | 0.57 |
| torus 3, 1 | 3 700 | 0.93 | 3 510 | 1.69 |
| box minus sphere (gbs boolean) | 846 | 0.68 | 837 | 0.54 |
| crossed cylinders (gbs boolean) | 444 | 0.67 | 406 | 0.43 |

Both meshes are closed. OpenCascade exceeds the deflection on the torus (1.69), and on the sphere
at 1e-2 of the diagonal (1.41); gbs stays under it (0.98 at most). gbs makes more triangles on the
cylinder and the cone because of the smallest angle of 20° (without it: 252 and 1 260).

These measures predate the convergence of the refinement on narrow curved faces: it leaves the
counts of planes, cylinders, tori and B-splines of the tests as they were, gives cones about 9
times fewer triangles (1 872 → 206 for the cone of the STEP tests at its default deflection, its
deviation 0.36 times the deflection) and spheres 5 to 30 % fewer. The rows of the cone and the
sphere are to be measured again (design note `brep3_mesh_convergence.md` § 5.4, § 7, point 4).

## Decisions

- **A constrained Delaunay written in the repository**, on an indexed structure. The half-edge
  Delaunay already in `inc/topology` links its elements by shared pointers and visits every face
  at each insertion: 6.8 s for 20 000 random points, against 0.05 s; its constrained version
  handles neither holes nor inner constraints (design note `brep_palier3_mesh.md` § 4.3).
- **Deflection and angle as OpenCascade's mesher**, the default deflection relative to the size of
  the shape (same note, § 8, question 2).
- **Each edge cut once**, rather than sewing independent meshes of the faces afterwards (same note,
  § 0).
- **The boundary is never refined by the triangulation of a face**: a point inserted on it would
  be a point of the edge, shared by the other face. The fineness of an edge is fixed for all its
  faces, refined on them beforehand (same note, § 8, question 3; design note `brep3_pr04_shapes.md`
  § 3.3, where a cut sphere showed pcurve chords 1.37 deflections off the surface).
- **Scaling by the curvature**, not by the lengths of $S_u$ and $S_v$ alone: with the lengths
  alone, the triangles were isotropic and 5 to 9 times as many as OpenCascade's on the cylinders;
  5 410 triangles became 256 on a cylinder of radius 1 and height 2 at 1e-3 (`brep3_pr04_shapes.md`
  § 3.1).
- **The curvature as total turn over total length**, not the mean of the ratios: near the apex of a
  cone, two samples almost at the same point with different normals gave a curvature of 1e23
  (same note, § 3.1).
- **The quality judged in the globally scaled space**, where the triangulation is Delaunay. A local
  metric (the lengths of $S_u$ and $S_v$ at the centroid) never stopped near a pole: 399 818
  triangles on a sphere at 1e-3, against 13 582 (design note `brep3_pr03_faces.md` § 2.3).
- **Sequential Ruppert**: a point is inserted only if its triangle still exists. Inserting every
  centre of a pass at once made the refinement of quality loop (same note, § 2.1).
- **No minimal size of triangle**: a rule "no refinement under the deflection" changed no test mesh
  and cancelled the angle criterion for a loose deflection (same note, § 2.4).
- **The triangles along a pole are dropped**: they have no area, and refined, they would insert
  their centroid ever closer to the pole (`brep_palier3_mesh.md` § 8, question 4; `brep3_pr03_faces.md`
  § 2.4).
- **A triangle at a pole measured where it is in 3D.** Measured in (u, v), the thin triangles along
  the seam at the apex of a cone had a deviation their 3D triangle does not have; their centroids
  folded new triangles ever closer to the corner. `cone.stp` at its default deflection gave 1 948
  triangles, and 196 414 at that deflection times 1 + 2e-7. Measured in 3D, a sweep of 1 162
  deflections on four test files finds no bad mesh (`brep_palier3_mesh.md` § 10).
- **Edges cut until every face accepts them, and stretching bounded.** On narrow strips very
  curved across (the rounded edges of a propeller blade and of NASA Rotor 37), the chord of an edge
  stood off the surface by more than the width of the triangles: a triangle folded against it got
  its centroid, closer still to the boundary, and the points piled up to `max_points`, about
  400 000 triangles and 4 s per face, at the default deflection when a deflection four times finer
  converged. After the fix, the whole of Rotor 37 has 2 835 triangles in 9 ms. Raising `max_points`,
  refusing points that fold a triangle on a boundary side, and a mean rather than local spacing did
  not converge. Over 4 100 meshes (41 deflections, four sets of options, 25 files), the meshes
  stopped at `max_points` went from 316 to 0, the incomplete ones from 591 to 2 (design note
  `brep3_mesh_convergence.md` § 3 to § 5).
- **A folded normal is reported, not hidden.** The normal of the triangle used to replace that of
  the surface wherever they disagreed, which let a folded triangle pass; it now replaces it only
  where $S_u \times S_v$ vanishes, and `Mesh::folded` reports the rest (`brep3_pr04_shapes.md`
  § 7.1).
- **Normals and (u, v) per corner**, three per triangle: the normals of two faces differ along their
  common edge, and a sharp edge stays sharp when shaded (same note, § 7, point 4).
- **A list of indexed triangles, no half-edges**: an adjacency structure can be built beside it when
  a use asks for one (`brep_palier3_mesh.md` § 8, question 5).
- **Files the same on every computer**: the binary STL is little endian whatever the host, its
  header never starts with `solid` (which readers take for the ASCII form); the numbers of the text
  formats are the shortest that read back exactly, with a point whatever the locale
  (`brep3_pr04_shapes.md` § 4, § 7.1).

## Known limits

| Limit | Status | Source |
|---|---|---|
| The deflection is tested at four points per triangle: up to 4 % above it on the test faces, 29 % on a large B-spline face of a blade with long triangles | above OpenCascade (1.69 on a torus), below the target | design notes `brep_palier3_mesh.md` § 9.2, § 9.5; `brep3_pr03_faces.md` § 5, point 2 |
| One scaling per face: a face of very uneven curvature (a widening fillet, an uneven B-spline) is refined isotropically where its curvature differs from the mean; an anisotropic Delaunay (a metric per point) would fix it | below the target | `brep_palier3_mesh.md` § 9.5 |
| Quality judged in the globally scaled space: near a pole, triangles of 20° in (u, v) are narrow in 3D | below the target | `brep3_pr03_faces.md` § 2.3, § 5, point 3 |
| The boundary is never refined by the triangulation; the edges are cut beforehand for each of their faces, but a face thin between two of its own edges (a slot in the hub of Rotor 37, at 4 and 6.3 times the default deflection) can see the chord of one edge cross the other, and stays incomplete | below the target | `brep3_pr03_faces.md` § 5, point 1; `brep3_mesh_convergence.md` § 7, point 1 |
| The count of triangles is not always monotone in the deflection: 2.21 times more at a coarser deflection on Rotor 37 at worst over the sweep of the design note (the cone of the guide, 5 times between 6e-3 and 7e-3 while its base was a B-spline of revolution, is monotone since its base is a plane) | below the target | `brep3_mesh_convergence.md` § 5.3; the guide, [Limits](../guide/10_meshing.md#limits) |
| A few meshes of Rotor 37 and of a blade (6 of 4 100) fold a triangle resting on a side of the boundary, at one corner (90.1° to 91.4°) | below the target | `brep3_mesh_convergence.md` § 7, point 2 |
| The default `min_angle` of 20° gives 2 to 3 times the triangles of OpenCascade on cylinders and cones (424 against 212; 252 without it) | OpenCascade has no such criterion | `brep_palier3_mesh.md` § 9.2; `brep3_pr04_shapes.md` § 7, point 3 |
| With `angle` at 0.35 and a deflection looser than 1.8 times the default one, the refinement can stop on a folded triangle; with `min_angle` at 30° (beyond the 20.7° that guarantee Ruppert's refinement stops), a few deflections of a sweep give a defective mesh of a cone | below the target | `brep_palier3_mesh.md` § 10, last row |
| A million points inserted in random order take 42 s (a walk of √n triangles per point); a Hilbert sort would fix a batch insertion | below the target | `brep3_pr02_cdt.md` § 4, § 5, point 3 |
| The super-triangle is finite: without a constrained boundary, an edge of the convex hull may be missing (the faces always constrain theirs) | no effect on the meshes of faces | `brep3_pr02_cdt.md` § 5, point 2 |
| No volume mesh, no quadrangles, no remeshing, no repair; an invalid model is refused | below the target | `brep_palier3_mesh.md` § 1.2, § 9.5 |
| No adjacency structure in `Mesh` | below the target | `brep_palier3_mesh.md` § 8, question 5 |
| Binary STL in single precision: a volume read back is good to about 1e-4 | the STL format | test `tests_brep_mesh.stl_and_obj` |

## Design notes

- [`brep_palier3_mesh.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier3_mesh.md):
  the plan of stage 3 and its review (its § 2 lists an option `relative` that does not exist; its
  `Mesh` of § 5 has neither `folded` nor `edges`).
- [`brep3_pr01_edges.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_pr01_edges.md):
  the edges and the boundaries of the faces.
- [`brep3_pr02_cdt.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_pr02_cdt.md):
  the constrained Delaunay triangulation.
- [`brep3_pr03_faces.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_pr03_faces.md):
  the triangulation of a face (its § 2.4 on the folded triangles at a cone apex is replaced by
  `brep_palier3_mesh.md` § 10).
- [`brep3_pr04_shapes.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_pr04_shapes.md):
  the mesh of a shape, the files, the comparison with OpenCascade.
- [`brep3_mesh_convergence.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep3_mesh_convergence.md):
  the convergence of the refinement on narrow curved faces: edges cut for their faces, stretching
  bounded.

## See also

- [Meshing](../guide/10_meshing.md), the user's side.
- [Pcurves](../concepts/pcurves.md): the curves of (u, v) that the boundaries are made of.
- [Orientation](../concepts/orientation.md): faces used `Reversed` in their shells.
- [Known limits](../limits.md).
