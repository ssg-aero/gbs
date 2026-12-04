# How fillets and chamfers work

This page describes how gbs builds fillets and chamfers: the geometry of a blend along one edge,
the topology that cuts it into a solid, the corners where blends meet, the radius laws and the
n-sided surface of the vertex blends. It gives the decisions taken and their reasons, from the
design notes, and the known limits. The use of the functions is in the guide:
[Fillets and chamfers](../guide/08_fillets_and_chamfers.md) and
[N-sided filling](../guide/09_n_sided_filling.md).

| File | Content |
|---|---|
| `gbs-brep/fillet.h` | `fillet_geometry`, `chamfer_geometry`, `FilletOptions`, `Setback`, `EdgeBlend` and its parts: the geometry only, the model not modified |
| `gbs-brep/radius_law.h` | `RadiusPoint`, `RadiusVariation`, `RadiusLaw`: the radius along the edges |
| `gbs-brep/blend.h` | `fillet`, `chamfer`: the topology, a new solid |
| `gbs/nsided.h` | `fill_n_sided`: the surface of an n-sided hole (core of gbs, no model) |

The design notes, in French, in the order of the work:
[stage 4](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier4.md) (§ 4),
[geometry](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr05_fillet_geometry.md),
[topology](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr06_fillet_topology.md),
[corners and blade root](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr07_fillet_corners.md);
[stage 5, radius laws](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier5_variable_fillets.md),
[their geometry](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep5_pr01_variable_geometry.md),
[their topology](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep5_pr02_variable_topology.md);
[stage 6, vertex blends](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier6_vertex_blends.md),
[mitres](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep6_pr01_mitres.md),
[n-sided surface](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep6_pr02_nsided.md),
[vertex blends](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep6_pr03_vertex_blends.md).
The stage documents were written before the work; where the work departed from them, the notes of
the pull requests say so, and this page follows the notes and the code.

## Geometry of a fillet

A fillet of radius r is the surface swept by a ball of radius r rolling between the two faces of
the edge, touching both (Rossignac and Requicha; Choi and Ju; see the sources at the head of
`fillet.h`). `fillet_geometry` builds it in four steps:

1. **Side of the ball.** At 9 points of the edge, with $n_1, n_2$ the outward normals of the faces
   and $b_1, b_2$ the directions of the faces away from the edge, the edge is convex where
   $b_1 \cdot n_2 < 0$: the ball rolls inside the material. Along a concave edge it rolls outside.
   Faces tangent along the edge ($|b_1 \cdot n_2| \le 10^{-6}$) and an edge convex in places and
   concave elsewhere are refused.
2. **Centre line.** The surfaces of the two faces, extended, are offset by r toward the ball
   (`offset_surface`, exact for the primitives, refused where the offset folds); their
   intersection (closed forms between primitives, marching otherwise) is the line of the centres
   of the ball. The branch nearest the edge is kept, continued past each vertex by `extension`
   times r.
3. **Contacts.** The ball touches each face at the foot of its centre, $c - r\,n$. The pcurve of
   a contact is that of the centre line on the offset surface. A contact must be inside its face
   at the middle of the edge, and may leave it toward a vertex only across an edge that touches
   that vertex: elsewhere the fillet is wider than the face.
4. **Surface.** Around a straight centre line the fillet is a cylinder of radius r; around a
   circular one, a torus of minor radius r, whatever the faces. Along any other centre line it is
   a rational B-spline: at stations of the centre line, the exact arc of circle between the
   contacts (quadratic, in one segment, or two beyond 120°), the homogeneous poles of the arcs
   interpolated along the line by cubic Hermite (C1, local). Each span between two stations is
   halved until, at its middle and at $1/2 \mp 1/(2\sqrt{3})$, the surface is within
   `approx_tol` / 2 of the exact arcs and its normal within `angular_tol` / 2 of theirs. A
   station is put where a contact crosses a knot of its face where the face is less than C3.

Decisions and their reasons:

- **The geometry is public, without the topology.** `fillet_geometry` and `chamfer_geometry` do
  not modify the model; `fillet` and `chamfer` are built on them (design note
  `brep4_pr05_fillet_geometry.md` § 9, point 1).
- **The centre line decides the exact surface.** The stage document had a table of surfaces by
  pair of faces; the rule "straight line, cylinder; circle, torus" covers it and the cases it
  missed (plane and sphere, parallel cylinders) (`brep4_pr05_fillet_geometry.md` § 4.4, § 9
  point 3).
- **Two tolerances, position and normal.** With a tolerance on position alone the refinement
  stopped with the normal 1e-4 off; `angular_tol` guarantees the tangency. Hermite interpolation
  of the arcs divides both gaps by about 5 at the same number of stations
  (`brep4_pr05_fillet_geometry.md` § 4.4, § 9 point 4). The default of 1e-5 (0.0006°) is set
  above the plateau of about 1e-6 that the normal reaches beyond 256 stations.
- **Stations put back on the rolling ball by Gauss-Newton.** The marched centre line is accurate
  only to its tolerance divided by the sine of the angle between the offsets. On a tee of
  cylinders of radii 0.99 and 1 its contacts were 3e-7 off near the points where the faces become
  tangent, the normal could not reach 1e-5 and the fillet was refused; after Gauss-Newton the gap
  is 5e-16 (`brep4_pr05_fillet_geometry.md` § 4.4, § 9 point 9).
- **Local Hermite, local refinement.** A global C2 cubic through the stations oscillated near the
  C2 knots of a blade section and stopped converging (3e-5 at 512 stations as at 2048); a local
  Hermite span depends on its two stations only, so only the spans out of tolerance are halved.
  The checks at half the tolerances keep a margin between the check points: two tangency tests
  passed slightly above `angular_tol` without it (`brep4_pr07_fillet_corners.md` § 4.3, § 4.4, § 9).
- **A fillet that vanishes.** Where the faces become tangent at a vertex (a tee of two cylinders
  of the same radius), the contacts meet there and the fillet ends in a point, not continued
  (`brep4_pr05_fillet_geometry.md` § 9 point 10).
- **Closed faces that are not periodic.** A closed B-spline (the skinned sections of a blade)
  cannot be evaluated past its seam: it is seen through a view that brings its parameters back
  by the width of its domain (`SeamlessSurface`), and the loop of a fillet round it starts where
  its contact crosses the seam (`brep4_pr07_fillet_corners.md` § 4.2, § 9 point 4).

## Geometry of a chamfer

The distances $d_1$ (on the reference face) and $d_2$ (on the other) are measured from the edge
in the plane normal to it: the contact on a face is the point of the face at the distance d from
the point of the edge, in that plane (Gauss-Newton from station to station, the pcurve
interpolated until within `tol` / 10 of the exact feet). The surface is ruled between the two
contacts: a plane between two lines in a plane; a plane, a cylinder or a cone between two coaxial
circles; a ruled B-spline otherwise.

- **Measured from the edge.** The stage document took the contact on one face where it meets the
  other face offset by $d_2$: that measures the distance to the other face, not to the edge, and
  the two agree only at right angles. CATIA (*Length1/Length2*), SolidWorks
  (*Distance-distance*) and OpenCascade measure from the edge
  (`brep4_pr05_fillet_geometry.md` § 5, § 9 point 6).
- **Contacts within `tol` / 10.** A primitive is kept only if the contacts lie on it within
  `tol`: recognised on the stations alone, a cone was called exact 1.18e-6 from its contacts
  (`brep4_pr05_fillet_geometry.md` § 9 point 11, § 10 point 2).
- **Cones of positive angle.** A cone is built from its smaller circle, its semi-angle positive
  as STEP has it: OpenCascade read back a cone of negative angle with a wrong volume (6.091 for
  6.216), and the STEP writer also writes any cone of negative angle as the same cone of positive
  angle (`brep4_pr06_fillet_topology.md` § 4.7).

One reference face per edge: `chamfer(m, s, edges, faces, d1, d2)` takes `faces[i]` for
`edges[i]`, so that edges without a common face are chamfered in one call; the overload with one
face for all the edges stays (design note `brep_blend_gui_needs.md` § 4). Each edge is the
chamfer of its own reference face; the rest of the topology is unchanged.

### Variable chamfers, distance and angle

The chamfers whose distances follow laws (`BlendLaw`, which `RadiusLaw` becomes, kept as an alias), and the
distance-angle chamfers (`chamfer_angle`), come from pull request #241. The contacts are computed piece by piece between the
kinks of the laws and joined C0, with a crease along the ruling at each kink; the angle is
measured in the plane normal to the edge from the tangent plane of the reference face at its
contact, and the second contact is where that line meets the other face; between two B-spline
contacts on planes, the ruled surface is built exactly on their poles. See the
[design note](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep7_pr01_variable_chamfers.md),
§ 4 and § 9.

## Topology

`fillet` and `chamfer` (`blend.h`) build a new solid:

1. **Copy.** The solid is copied; the blend of each edge is computed on the copy, continued past
   the vertices of its edge.
2. **Ends.** At each vertex of an open edge the blend ends free (the other faces at the vertex cut
   it, along an end curve marched across the blend), joined to the next blend of a chain of
   tangent edges (both end on the same arc), in a point (a vanishing fillet), on a sphere, in a
   mitre, or at a vertex blend. A closed edge has no end.
3. **Faces.** In the wire of each face of a blended edge, the run of co-edges between the ends of
   the contacts that holds the edge is replaced by the contacts; in the wire of a face at an end,
   the run through the vertex is replaced by the end curve.
4. **Blend faces.** The face of each blend lies on its surface, bounded by contact 0, its end at
   b, contact 1 reversed and its end at a, and is oriented as the faces of its edge. The edges
   left out are erased, every edge is made at least as loose as the faces it bounds, and the
   solid is checked. On any failure the model is put back as it was.

Decisions and their reasons:

- **Local topology rather than a boolean** with a tool solid: contacts tangent along their whole
  length are the most fragile configuration of the booleans (`brep_palier4.md` § 8, question 5).
- **Runs of co-edges replaced, faces not split.** The stage document split the faces along the
  contacts and removed the band. Along a concave edge the face at an end does not lose its corner,
  it gains it: replacing the run of co-edges handles convex and concave edges by one operation,
  with no pieces of faces to recognise afterwards (`brep4_pr06_fillet_topology.md` § 4.2, § 9
  point 2).
- **The blend continued further on demand.** A contact that does not meet the face at an end is
  tried again with the blend continued 2, 4 and 8 times further
  (`brep4_pr06_fillet_topology.md` § 9 point 5).
- **End curves interpolated** within `tol` / 10, without recognising the exact arcs
  (`brep4_pr06_fillet_topology.md` § 9 point 6).
- **Chains of tangent edges only, whole.** Blended edges meet along chains of tangent edges; a
  chain blended in part is refused, not completed as CATIA and SolidWorks do. Completing it was
  left as a possible option (`brep4_pr06_fillet_topology.md` § 9 point 3).
- **Edge tolerances raised to those of the faces.** After a boolean, a face can be looser than
  `tol`; contacts created at `tol` broke the order edge ≥ face that `check` demands
  (`brep4_pr07_fillet_corners.md` § 4.5).
- **Contacts ending on the boundary of a B-spline face.** The contacts and end curves are made on
  the faces continued; where they end off the boundary of a B-spline face, the pcurves are
  trimmed to their edges and their poles brought onto the bounds when the curve so moved stays
  within 100 `tol` of the edge (the reach a blend accepts at its ends), the edge as loose as the
  move. `check` and the tolerances of the new edges take the surface on its bounds within 1e-5 of
  their range. Seven of the fourteen edges of `occt_loft.stp` failed there with *Surface U eval
  out of bounds* (`brep_blend_gui_needs.md` § 2).
- **A reason with each refusal.** The refusals of the blends carry a `RefusalReason` beside their
  code, set where each refusal is made, and for a radius beyond a radius of curvature the limit:
  the radius at which the offset of a face folds, read on the margins of the offsets searched
  anyway, so that the refusal costs what a fillet built does (`brep_blend_gui_needs.md` § 3).
- **Stopped on request.** `FilletOptions::stop` is asked between two edges blended and between the
  stages of `fillet` and `chamfer`; when it returns true the copy is erased and the operation
  fails with `Cancelled` (`brep_cooperative_stop.md`).

## Corners

At a vertex where several edges are blended, the case is classified (design note
`brep6_pr01_mitres.md` § 4.1; n edges at the vertex, k of them blended):

| Case | Treatment |
|---|---|
| k = 1, n = 3 | free end, cut by the third face |
| k = 1, n > 3 | free end, cut by the n − 2 faces round the vertex, in turn |
| k = 2, tangent at the vertex | chain |
| k = 2, not tangent, n = 3 | mitre |
| k = n, fillets whose centre lines meet | sphere of n arcs |
| k = 3 = n, chamfers | mitre of the three, at their common point |
| k = n, fillets, no exact sphere or setbacks asked | vertex blend |
| other | refused |

**Sphere.** The n centre lines meet at the point at r from the n faces (Gauss-Newton on their
parameters). Each fillet ends on its arc through that point, a great circle of the sphere, and
the face of the sphere bounded by the arcs fills the corner, convex or concave alike. The pole of
the sphere is the one of 2048 directions farthest from the arcs, its seam in the largest gap of
longitudes they leave (`brep4_pr07_fillet_corners.md` § 4.1, `brep6_pr01_mitres.md` § 4.5).
The faces at the corner need not be orthogonal: the meeting of the centre lines and of the
contacts serves as the check (`brep4_pr07_fillet_corners.md` § 9 point 2).

**Mitre.** The contacts of the two blends cross on their common face at X. The narrower blend,
found by where its contact meets the other blend beyond the sharp edge, ends at P on the curve
where the two blends meet; the wider goes on, cut by the face beyond the sharp edge. The mitre
curve is marched from P: at X the two fillets are tangent to the face and to each other, and the
curve has a double point there, given rather than solved (`brep6_pr01_mitres.md` § 4.2, § 9). At
a convex corner the result is the intersection of the solids blended each alone, locally; at a
concave one their union, computed without a boolean (`brep_palier6_vertex_blends.md` § 3.1).

**Three chamfers** meet at the common point of their three surfaces, with no facet: it is the
intersection of the chamfered solids (`brep_palier6_vertex_blends.md` § 3.2). OpenCascade cuts
the corner by the plane of the three crossings of the contacts instead: one more face, a volume
smaller by exactly $d^3/12$. The two are choices; what CATIA and SolidWorks do there is still to
be checked (`brep6_pr01_mitres.md` § 7, § 9 point 1).

**Vertex blends** (design note `brep6_pr03_vertex_blends.md` § 4):

1. Without a setback asked, the sphere is tried first; where it is refused (centre lines that do
   not meet, a radius dropping toward the corner, convex and concave edges), the model is put back
   and the corner becomes a vertex blend. With a setback asked at the vertex, it is always a vertex
   blend.
2. Round the vertex, fillets and faces alternate. On each face, the contacts of the two fillets
   next to it cross at $X_i$. Each fillet stops on its section at the station farthest from the
   vertex among those where one of its contacts passes a crossing: the automatic setback. A
   setback asked moves that station back, along the edge.
3. Where two contacts on a face do not end at one point, a joining curve, a cubic Hermite in the
   parameters of the face tangent to both contacts, links them. The hole has n to 2n sides.
4. Where two contacts would end less than 7e-3 of the size of the hole apart: with nearly equal
   radii or contacts at right angles, both end at their crossing; with oblique contacts and
   different radii, both fillets move back a quarter of their mean radius and a joining curve
   rounds the corner of the face.
5. Each side carries a ribbon and the hole is filled by `fill_n_sided` (up to 128 spans, with a
   guide sphere where the sides nearly lie on one), trimmed by the polygon of its domain. The
   edges keep their exact curves; the gap to the B-spline goes into their tolerance.

Decisions and their reasons (`brep6_pr03_vertex_blends.md` § 4.3, § 4.4, § 9):

- **Ends at the crossings for nearly equal radii.** With sections alone, the joining curves
  measure about $\varepsilon r$ for radii $(r, r, r(1 + \varepsilon))$, yet each takes a whole
  side of the regular domain: the parametrisation pinches and the vertex blend was refused for
  $\varepsilon \le 10^{-3}$.
- **A quarter of the radius back for oblique contacts.** A section of a fillet is a line of
  curvature. Two sections meeting at a point impose two principal directions on the surface there,
  which must be orthogonal unless the curvatures are equal; otherwise no C2 surface is tangent
  along both. At the top of a pyramid (contacts at 58°) the angle was refused at 7.6e-5 with 64
  spans.
- **The guide sphere.** The surface of least bending energy lies 4 to 8 % of the radius off the
  sphere. A guide sphere, weighted by how well the sides agree with a sphere, makes the vertex
  blend tend to the sphere of the corner: within 4e-5 for $\varepsilon = 10^{-4}$. The volume
  jumps by about 1e-4 where the construction switches from ends at the crossings to sections.
- **Setbacks in arc length along the edge**, refused when shorter than the automatic setback.
  A setback is never brought back to the crossing; it is refused when it leaves joining curves too
  short to fill (under 7e-3 of the hole, or under 5 % on both faces of its fillet).
- Constructions tried and dropped: a domain with sides proportional to their lengths (the uniform
  grid does not fold on a side shorter than a span: refused for every ε); oblique ends everywhere
  (continuous toward the sphere, but not lines of curvature: refused from ε = 0.03).

## Radius laws

A law is a B-spline function of the arc length along an edge or a chain of tangent edges
(`radius_law.h`; design note `brep5_pr01_variable_geometry.md` § 4.1): degree 1 through the
points (`Linear`), or the cubic Hermite with the slopes of Fritsch and Carlson, written with double
knots (`Smooth`: C1, monotone between two points, flat at the ends of an open law). Past its first
and last points it goes on with its slope.

1. **Stations.** At each station the ball of radius $r(s)$ is centred in the plane normal to the
   edge and touches both faces: Gauss-Newton on the parameters of the two offset surfaces at
   $\pm r(s)$, the centre in the plane. The stations of each law are first marched from end to
   end in 512 steps, the step reduced where Gauss-Newton fails or a contact jumps.
2. **Envelope.** The section of the envelope of the balls is an arc of the characteristic circle,
   in the plane normal to $c'$ at $-r\,r'/\|c'\|$ from the centre; its centre is taken from the
   contacts, without $r'$. Where a ball would contain the next one, the radius varies faster than
   the centre moves: refused.
3. **Kinks.** Where the law, the edge or a join of the chain has a kink, two stations are
   computed, one on each side. If their arcs differ, a geometric test decides: the middle of the
   lune between the two arcs, on the ball there, is inside a neighbouring ball (a peak: the pieces
   meet along a crease) or not (a hollow: a lune of the sphere fills the gap).
4. **Chains.** The law runs along the arc length of the whole chain; at a vertex where the chain
   goes on, each fillet is continued at least 1.5 radii for the next one.

Decisions and their reasons:

- **Continued with its slope.** The stage document kept the radius constant past the extreme
  points; a linear law now goes on straight, and the smooth law, flat at its ends, joins a
  constant radius in C1. At validation, C1 laws were preferred: the smooth law is the default
  (`brep5_pr01_variable_geometry.md` § 9 point 3).
- **Lune at a hollow, crease at a peak, by a geometric test.** The first version always put a
  lune; at a peak that lune was sunk up to 3.5e-3 inside the neighbouring balls
  (`brep5_pr02_variable_topology.md` § 4.2, § 9 point 1).
- **Creases marched on Chebyshev points**, accepted at `tol` / 100: with 1024 even points the
  gap stayed at 5e-5 on the slab of the gallery, with these settings it falls to 2e-8
  (`brep5_pr02_variable_topology.md` § 4.2).
- **Stations marched first.** At the trailing edge of the blade root (radius of curvature 0.012
  for a fillet of 0.02 to 0.04) a station started far off jumped to the other side of the blade,
  and its neighbours followed (`brep5_pr02_variable_topology.md` § 4.3).
- **Validation.** On an edge of a box, the volume taken off is compared with an independent
  integration of the union of the balls, within 2e-7; outside the tests, the points of the lunes
  and creases were found on the boundary of that union within 1e-9
  (`brep5_pr02_variable_topology.md` § 6).

## The n-sided surface

`fill_n_sided` (`gbs/nsided.h`; design note `brep6_pr02_nsided.md` § 4) fills a hole bounded by
ribbons (a curve and a cross direction per side):

1. **Domain.** The regular polygon of n sides inscribed in the unit circle; side i is the image
   of ribbon i.
2. **Cross derivatives.** Along each side, $a(s)\,P'(s) + b(s)\,X(s)$, a and b linear, fixed at
   the corners by the tangents of the two curves meeting there.
3. **B-spline.** A bicubic B-spline of N × N uniform spans on $[-1, 1]^2$, of least bending
   energy over the polygon (a 6-point Dunavant rule on small triangles), by weighted least
   squares: points and normals on the sides (weight 1e5), cross derivatives near those of step 2
   (weight 1e3, none at the corners).
4. **Refinement.** N doubled from 4 until the sides are within `approx_tol` and `angular_tol` and
   the shape inside settles within `shape_tol`, up to `max_spans`.
5. **Guide sphere** (optional): each point pulled toward its foot on a sphere, the weight fading
   as the square of the distance to the sides.

Decisions and their reasons:

- **Least bending energy rather than a Kato surface.** Measured on holes cut in known surfaces, a
  Kato surface on linear ribbons sagged by 0.19 to 0.33 for a depth of 0.5; on quadratic ribbons
  it was 2.5 to 13 % off; energy with normals alone did not converge (the parameters slid along
  the sides). Energy with normals and compatible cross derivatives finds the quadrics within
  1e-5 (`brep6_pr02_nsided.md` § 4.1, § 9 point 1).
- **Cross derivatives held at the middle of the sides, released at the corners.** The twists that
  two sides ask for at their common corner seldom agree; imposed everywhere, they kept the sides
  4e-3 off the octant at 64 spans (`brep6_pr02_nsided.md` § 4.3).
- **The length of X counts by its variation.** Normalising X, tried at review, lost the quadrics
  (paraboloid beyond 1e-4, octant beyond 8.5 %) (`brep6_pr02_nsided.md` § 4.3).
- **Normal equations summed in a band.** Keeping the rows took 2.5 GB at 64 spans for three
  sides; summing them takes about 100 MB whatever the number of sides
  (`brep6_pr02_nsided.md` § 4.4).
- **Scale invariance, a shape criterion that extrapolates, a guide sphere.** Rows weighted
  differently with the size of the hole refused an octant of radius 0.1; all are now relative to
  the size. The guide pulls each coordinate on its own: a row along the radius alone coupled the
  three coordinates (up to 860 MB and 26 s instead of 340 MB and 7 s)
  (`brep6_pr03_vertex_blends.md` § 4.6).

## Pockets

A fillet that passes under small faces next to its edge swallows them, as CATIA and SolidWorks do
(pull request #244). The design note is
[`brep_swallowed_faces.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_swallowed_faces.md),
the note of the pull request
[`brep_swallowed_faces_pr01.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_swallowed_faces_pr01.md)
(both in French).

A **pocket** lies between two ends v and w of filleted edges bounded by the same two faces F₁
and F₂: the boundaries of F₁ and of F₂ both run from v to w through edges that are not filleted
(or given, but swallowed), and enclose small faces. Its **bridge** is the intersection of the
surfaces of F₁ and F₂ continued from v to w. `through_pockets`, a pass before the blend
(design note `brep_swallowed_faces_pr01.md` § 4.2):

1. **Candidates.** At an end v of a given edge, the boundaries of its two faces are followed
   away from it. A chain of tangent edges through v excludes it; only the given edges at v
   count.
2. **Samples.** Interior points of each face of the candidate, and seven points on each of its
   edges, on the solid given.
3. **Bridge.** The surfaces of the two faces continued (twice the extent of the pocket), their
   intersection, the branch through v and w within 10 tol, the arc on the side of the pocket. On
   a closed elementary curve (circle, ellipse) the curve is cut to that arc and its pcurves are
   made again from its start: the arc can cross the origin of the parameter. A candidate without
   a bridge, or whose bridge runs along an edge of both faces (the rest of the solid, seen from
   the other end), or that raises an exception, is dropped. No candidate left: the ordinary
   fillet, without a copy.
4. **Fill.** On a copy of the solid, the continued surfaces become those of the two faces, the
   bridge edge replaces the run of each face through the pocket (`replace_run`), the faces of the
   pocket leave the shell and are erased with their edges and vertices; the filled solid is
   checked.
5. **Fillet** of the filled solid, on the given edges outside the pockets and on the bridges.
   Laws (radius, rho) and setbacks are carried over to the copies of their edges and vertices,
   except those on swallowed edges; the bridge takes its value from the law by arc length, as a
   link of the chain.
6. **Checks.** The middle of the bridge gives the side expected: outside the result for a convex
   fillet, inside for a concave one. Every sample of the pocket must be on that side
   (`classify`), and the section of the result by each face of the pocket must be empty
   (`section`). The filled copy is then erased: the model keeps the result only.
7. A failure in steps 4 to 6 rolls the copy back and fillets the solid as it is. If step 6
   failed and that fillet is refused (`non_generic_configuration`), the refusal becomes *a blend
   that rolls over a sharp edge next to it (overflow, not handled)*.

Decisions and their reasons:

- **The pocket filled on a copy, not a virtual edge.** The design proposed to build one blend
  along a virtual edge (edge, bridge, edge). Filling makes that edge real: the material added
  lies between the pocket and the bridge, inside the volume the fillet takes off (for a concave
  edge, the material removed lies inside the volume it adds), so the result is the same, and
  the construction of fillets (ends, mitres, chains, corners) is unchanged. The chain keeps one
  fillet face per edge, the bridge included (`brep_swallowed_faces_pr01.md` § 4.1, § 8).
- **A section as well as points.** The sampled points alone let r = 0.105 through on the cut
  cylinder: the ball crosses the top by 5e-4 in a small area that no sample touches. The section
  of the result by the faces of the pocket sees it (§ 4.3).
- **Swallowed edges accepted, given or not.** A given edge swallowed disappears without error,
  as in CATIA and SolidWorks; `BuildResult` has no channel for a warning
  (`brep_swallowed_faces.md` § 8, questions 2 and 3).
- **Overflow refused, not built.** Rolling over a sharp edge changes the pair of faces along the
  fillet, with a point where the ball touches three faces: a separate piece of work (§ 5 of the
  design note).
- **Joints of chains.** Where a fillet of an edge and that of the bridge end on the same arc
  parametrized differently (one rational segment against two: 3.8e-3 apart at one parameter,
  1e-8 as curves), `joint` refused. It now checks that each point of the first arc lies on the
  second and projects the pcurve on the second fillet from the first (§ 4.4).

Measured (`tests_brep_fillet`, `pockets.py`): the rim of the cut cylinder of the guide matches the
fillet of the cylinder of height 3 within 3e-8, for r = 0.11, 0.14 and 0.2; the flat on the box
edge gives the filleted box within 1e-9, with a law (2e-5), conic sections (2e-5), all 13 edges
of the box (2.6e-9) or setbacks at a corner (1e-8); the bump in the corner of an L gives the
filleted L within 1e-9; a chip across the rim of a dome gives the filleted dome within 1e-8,
also where the bridge crosses the origin of the circle (§ 6).

## Conic sections and constant chord

Pull request #242. The decisions are in
[`brep_palier7_blend_sections.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier7_blend_sections.md)
(§ 4.1 to § 4.3), the work in
[`brep7_pr02_conic_chordal.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep7_pr02_conic_chordal.md)
(both in French). `BlendSection` (`SectionKind::Circular`, `Conic`, and `G2` since pull request
#245) is carried by `FilletOptions::section` and turned into the section of each edge by
`sections_on_edges` (`blend.h`) or `section_of_edge` (`fillet_geometry`).

**The conic.** At each station the circular fillet of the radius gives the centre, the two
contacts and the rational arc P₁, S, P₂ ([Arcs as NURBS](../../geometry/guide/04_conics_and_primitives.md#arcs-as-nurbs)),
S the corner of the tangents to the faces. The conic
keeps these poles and replaces the weight cos(φ/2) of S by w = ρ / (1 − ρ): no new geometry, the
contacts, the centre line and the topology are those of the circular fillet. `conic_section`
refuses an arc of more than 170°, where S goes too far.

**The surface.**

- **An exact extrusion** of degree (2, 1) when ρ is constant and the centre line straight: all
  the sections are the same conic, translated. At ρ = 0.414 and a right angle, it is within 1e-12
  of the cylinder of the circular fillet.
- **Elsewhere** the Hermite skin of stage 4 (`skinned`) through the conics, its normal checked
  against that of the exact sections next to it, not against the radius of the ball.
- **A law of ρ** is given on the parameter of the edge. For a fillet of constant radius the
  surface runs on the parameter of the centre line; the law is mapped onto it linearly between
  the vertices, where both match. Without that, ρ was read at the wrong place: the volume test
  found 0.071 taken off instead of 0.047.
- **Kinks of a law of ρ.** The true surface folds there (up to 6.5° for ρ = 0.3, 0.7, 0.3 at
  r = 0.3), which a smooth skin cannot follow. A fillet of constant radius is cut there into
  pieces, one skin each, sharing the section at the kink (an arc common in the solid); the centre
  line and the contacts are joined C0 across them. With a radius law (the chord included) a
  kinked law of ρ is refused.

**The constant chord.** At each parameter t of the edge, its continuations included, r(t) is the
radius of the ball that touches the two faces, in the plane normal to the edge, at two points c
apart:

- a secant on r, started from c / (2 sin(φ/2)), the value between planes;
- for each r, the ball placed by Gauss-Newton on the four parameters of the contacts, its centre
  common to both faces and in the normal plane;
- the balls **marched** from the middle of the edge in steps of 1/64. Starting from the nearest
  point made r jump to another solution in the continuation (0.178 instead of 0.117), and the
  surface could not be approximated;
- r known as far as `fillet_law` continues the fillet: max(`extension`, 1.5) times the larger of
  c and the radius, a quarter more for a growing radius; held constant beyond. With `extension`
  times max(c, r) only, every chain of edges failed (code review, § 10 of the note).

r(t) is then the law of a variable fillet of stage 5 (`fillet_law`, the envelope of the balls),
with the section of the options. Between two planes that law is constant, and the surface is not
skinned: it is the exact `CylindricalSurface` of the fillet of constant radius, its contacts
parametrized the same way.

**Corners.** `EdgeBlend::circular` is false for a conic section. A sphere is tried at a corner
only when all the fillets are arcs of circle; otherwise the corner is a vertex blend of stage 6,
its ribbons the sections at the setbacks, whatever their shape.

Measured (`tests_brep_blend_sections`, 11 cases, `conics.py`): ρ = 0.3, 0.5 and 0.7 on a box edge
against the area of the conic (Green) within 1e-9; a law of ρ within 1e-5; the rim of a cylinder
with a conic of 0.6 against Pappus within 1e-5; the chord at right angles and at 120° within
1e-7, on the rim of a cylinder within 1e-6, around a stadium slab (a chain) within 3e-8 of the
fillet of radius c/√2, along the elliptic rim of a tilted cut within 1e-6. Each radius of the
chord costs a secant of a few Gauss-Newton steps with a numerical Jacobian, cached: a few tenths
of a second per edge.

## G2 sections

The section of a fillet can be a quartic of continuous curvature with the faces
(`BlendSection::g2()`, `SectionKind::G2`; pull request #245). The decisions of stage 7 are in
[`brep_palier7_blend_sections.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier7_blend_sections.md)
(§ 4.4 for rule C, § 9 for the summary of the stage), the work in
[`brep7_pr03_g2_sections.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep7_pr03_g2_sections.md)
(both in French).

At each station, the ball of radius r gives the plane of the arc, the corner S_b where the
tangents of the arc at its contacts meet, and their distance L to S_b. The G2 section is built in
that plane (`g2_station`, § 4.1 of the note):

1. **Contacts.** On each face, the point of the plane whose projection on the tangent of the arc
   lies at m L from S_b: two equations, Newton on (u, v). Between two planes, the point at m L from
   the edge along the face.
2. **Tangents and curvatures.** At each contact, the tangent of the face in the plane, and the
   curvature of its section by the plane: the normal curvature along the tangent divided by the
   cosine of the angle between the normal of the face and the plane (Meusnier).
3. **Poles.** P₁, Q₁, Q₂, Q₃, P₂. Q₁ and Q₃ lie on the tangents, at λ of the way to their corner
   S; Q₂ at the height h = 4/3 κ a² above each tangent, a = |P Q₁|, which gives the quartic the
   curvature κ of the face at its end (*The NURBS Book* § 2.3). Between two planes, Q₂ = S.
4. **λ** minimises the integral of κ′(s)² (Gauss-Legendre, 8 points on 16 intervals): Brent to
   √ε, then Newton on a 5-point derivative of that energy to 1e-13. The skin differentiates the
   sections along the edge by finite differences: a λ stopped at the tolerance of Brent would add
   noise to them.
5. **m** by the secant, so that the middle of the quartic lies as far from S_b as that of the arc,
   r / cos(ψ/2) − r for an arc of angle ψ. A secant that does not reach that sag within 1e-10 is
   refused.

Across a right angle: λ = 0.3525, contacts at 1.3053 r, a peak of curvature of 1.234/r in the
middle. The test recomputes these without gbs.

The surface:

- **An exact extrusion** of degree (4, 1) when the centre line is straight and the contacts run
  straight in (u, v): between two planes, between a plane and a cylinder whose axis is along the
  edge. The middle of the edge is checked within tol / 10; otherwise the skin.
- **Elsewhere the skin** of the exact sections (`skinned`, Hermite), of degree 4 across, its normal
  checked against the sections next to it, as for the conic sections. The G2 contacts are wider
  than those of the ball: they are checked on the faces in turn.
- **Creases on B-spline faces.** Where a contact crosses a knot of a face below C3, or the seam of
  a face closed without being periodic, the curvature of the face kinks, and the section with it.
  These stations are looked for on the contacts of the section itself (64 stations, then
  bisection), since those of the ball cross the knots elsewhere; the skin is C0 there, its pieces
  interpolated apart with one-sided derivatives. On such a closed face the loop starts where the G2
  contact crosses the seam.

Decisions and their reasons:

- **Rule C, the sag of the arc.** The G2 fillet takes off as much material in its middle as the arc
  of the same radius; the radius keeps its meaning for the user, and the fillet is wider
  (§ 8 of the stage, validated).
- **Contacts by projection on the tangent of the arc.** Exact between planes and natural
  elsewhere, but no standard: CATIA and SolidWorks do not publish theirs (§ 8 of the note).
- **Radius laws on each ball; a kinked law refused.** The lunes of the ball between the pieces of a
  kinked law join arcs of circle only. The refusal comes before the skins (0.01 s instead of 23 s
  at the blade root).
- **Constant chord refused.** The contacts of the G2 section are not those of the ball: the chord
  would not be c.
- **Corners.** `EdgeBlend::circular` is false: a corner of G2 fillets is a vertex blend of stage 6,
  G1 on its sides; the sphere stays for arcs of circle.
- **Through the sections of each edge** (`sections_on_edges`, `section_of_edge`), as the conic: the
  bridge of a pocket takes the G2 section like the other edges.

Measured (`tests_brep_g2_sections`, 12 cases, `g2.py`): rule C to 1e-4 against the values of the
note and the curvature at the contact to 1e-12; box edge, acute and obtuse edges and concave edge
against the area of the quartic (Green) to 1e-9; plane and cylinder, curvature 1/R at the contact
to 1e-7; rim of a cylinder (Pappus) to 1e-5; blade root and a law along a B-spline prism, against
the circular fillet within 0.5 % (0.07 % and 0.02 % measured). Cost: 3 to 7 s at the blade root
against 0.1 s for the arc; 6 s for the 12 cases of the test.

## Fillets between two faces

`fillet_faces` (`gbs-brep/face_blend.h`, pull request #246) rounds two faces F₁ and F₂ that share no edge, over the
faces between them. The design notes are
[`brep_palier8_face_blends.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier8_face_blends.md)
for stage 8 and
[`brep8_pr01_face_blends.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep8_pr01_face_blends.md)
for the pull request (both in French). The steps follow those of the pockets: a copy, an edge in
place of what is swallowed, the fillet of that edge, a check (Choi and Ju, 1989, for blends of
faces by offset surfaces).

1. **Sides** (`sides`), before anything else: the faces belong to the solid, none is on both
   sides, and the faces of each side are joined by edges along which their normals stay within
   `angular_tol`. Otherwise `InvalidId`. Without this check first, a face given on both sides,
   next to itself along its edges, had all its edges filleted (code review, § 10 of the note).
2. **Faces that share edges**: if every face of each side shares an edge with the other side and
   no bounded strip joins them elsewhere, the result is the `fillet` of those edges; if they meet
   in places only, refused.
3. **Strips** (`strips`): from each face next to F₁, faces are walked without crossing F₁ or F₂.
   A face that touches both sides is an **end face**; the others join the strip. A second pass
   also puts in the strip the faces that touch both sides, for a strip going round a closed side
   (the conical chamfers round a stadium). The candidates are tried smallest first, and the first
   that passes the check gives the fillet.
4. **The copy closed over the strip** (`close_over`): the sides and the end faces are continued
   by twice the size of the strip. The edges that end on the strip between two kept faces (side
   and end face, two faces of one side, a seam) are continued and cut by the face across
   (Gauss-Newton, the nearest point); these points, merged where they coincide, are the vertices
   of a **virtual edge**, made of the arcs of the intersection of the sides between them. In each
   kept face the co-edges along the strip are replaced by the continued edges and the arcs; the
   strip and its edges are erased, and the copy must pass `check`.
5. **The fillet** of the virtual edge on the copy, by `fillet`: its free ends on the end faces,
   its chains, its sections. Its convexity gives the side: convex, it takes matter off; concave,
   it adds matter.
6. **The check**, as for pockets: every point of the strip must lie on the side the fillet takes
   off or adds, and no face of the strip may cut the result (`section`). A filled groove touches
   the result along its edges with the end faces: those contacts are admitted. Otherwise refused
   as an overflow; the copy is erased in every case.

**Measured** (design note § 6, § 7): a chamfered box edge at r = 0.2, 0.3 and 0.5 gives the volume
of the box with the edge filleted within 1e-9; the chamfered foot of a boss, the torus of the foot
filleted within 1e-8; the foot of a stadium, a closed chain of 4 fillets within 1e-7; a stepped
edge (a strip of 2 faces) and a V groove with a flat floor within 1e-9. On the chamfered box,
OpenCascade's `BRepFilletAPI_MakeFillet` on the edge before the chamfer gives the same faces and
volume within 1e-9; OpenCascade has no face blend of its own.

### A strip on the far side

A strip must lie between the sides and their sharp edge, not only away from the result (pull
request #253; design note
[`brep_face_blend_far_side.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_face_blend_far_side.md),
in French). Asking that every point of the strip be on the same side of the result as the
virtual edge is half of what is needed: a strip far from the fillet and outside the solid passes
that too. Between the flanks of a rib in undercut, the top is rightly refused (the flanks part
above it), but the plate is a candidate as well: the flanks meet below the rib, inside the
plate, the copy closed over the plate is the rib alone down to a sharp V, its fillet can be
built, and nothing of the plate is in the result. Without the check below, the solid returned
has 6 faces of 10 and passes `check`.

Once the copy is closed over the strip and before the fillet, every point of the strip must be
**inside the copy** where the virtual edge is convex (the fillet takes matter off), **outside
it** where it is concave: the volume between the strip and the virtual edge, which the fillet
must cross. No point of the strip there: refused, "on the far side". A part of it only (a bump
past the sides continued): refused, "in part beyond". The copy is checked first and its refusal
kept for after this one. Of the strips tried, the refusal returned is that of the one that went
furthest: its fillet refused, else its copy closed (invalid, or the strip not under the virtual
edge), the first of those. The pockets (`through_pockets` of `blend.h`) have the same check; no
wrong pocket was built without it. A concave strip on the far side (a dovetail groove) is
refused earlier, with the message of an invalid copy.

### Partial strips, laws by position

Pull request #249 (design note
[`brep8_pr02_partial_strips_laws.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep8_pr02_partial_strips_laws.md),
in French). Where the sides already share an edge e and a strip runs on from it, the strip is
swallowed instead of refused:

1. **The rule.** A face G is in the strip when it belongs to neither side, touches both, and its
   edges with them end on a vertex of e. The partial strip is the connected set of such faces
   and of the faces joining them, without crossing the sides or e. End faces stay those of PR 1:
   they touch both sides away from e. Without a strip next to e, the common edges are filleted
   as before.
2. **The merged edge.** On the copy, the virtual edge runs from the vertex of e where the strip
   ends to the end face; it is the intersection of the same two surfaces as e, so it continues e
   exactly. e and the virtual edge become one edge (e₁, the virtual edge and e₂ for a strip in
   the middle), its curve the intersection computed again over the union: a line or a circle
   where the surfaces allow it, a B-spline within `tol` otherwise. The fillet of that edge is in
   one piece. A common edge with both its ends on the strip (the rest of the foot of a boss
   chamfered over half a turn, where the chamfer covers the seam of the boss) lies under the
   virtual edge from end to end, which then closes on itself, as round a foot chamfered all the
   way (code review, § 10 of the note).
3. **The check** is that of the strips above, on the partial
   strip alone: the contacts on the sides, no face
   of the strip cut, its points on the side taken off or filled. Of several candidate strips,
   the refusal returned is that of the first one closed over its copy, not that of the first
   one tried: a smaller candidate, as the triangle closing a stopped chamfer, fails before it
   is closed, with a message about parallel faces that would mislead.
4. **`fillet` of an edge** does not cross a strip: its refusal at the end of the edge, where a
   partial strip runs on, ends with "faces between its faces there, fillet_faces swallows them".
5. **Laws by position.** A point (p, v) is resolved into (edge, fraction) before the law is used:
   for an edge fillet, on the given edge nearest to p; for a face fillet, on the virtual edge of
   the copy, after the closing over the strip. The (edge, fraction) points of a face fillet are
   first turned into positions on the given solid, since a fraction of a common edge has no
   meaning on the merged edge. Refused (`InvalidBounds`): a point farther than max(10 r, the size
   of the edge) from every edge, two points at the same foot with different values. The value of
   a constant law is read from the law once placed on the edge (`fillet_detail::edge_value`),
   not from its points as given: a point by position has no edge.
6. **Constant chord.** `fillet_faces_chordal` and `fillet_chordal` share one geometry
   (`blend_detail::chordal_blend`), so between two planes both give the exact cylinder of
   radius c/(2 sin(φ/2)).

**Measured** (note § 6): the U with a tapered face, a stopped chamfer or a chamfer in the middle,
at r = 0.3 and 0.5, gives the faces and the volume of the fillet of the sharp edge (difference
0), against OpenCascade's `BRepFilletAPI_MakeFillet` on the sharp edge within 1e-9; a law by
position on the chamfered box, that of the (edge, fraction) law on the box within 7e-14
(linear) and 1e-11 (smooth); conic, chord and G2 sections within 2e-13 of the same sections on
the sharp edge (within 1e-11 for the chord); the foot of a boss chamfered over half a turn, on
either side of its seam, the torus of the foot without the chamfer within 1e-8.

## Full round fillets

Pull request #251 (design note
[`brep8_pr03_full_round.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep8_pr03_full_round.md),
in French, and the summary of stage 8 in
[`brep_palier8_face_blends.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_palier8_face_blends.md)
§ 9), then pull requests #256 (loops and exact surfaces, [`brep8_pr04_full_round_loops.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep8_pr04_full_round_loops.md)) and #258 (loops in either order
of the sides, [`brep8_full_round_loop_order.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep8_full_round_loop_order.md)). `fillet_full_round` (`gbs-brep/full_round.h`) replaces a
face M between two faces F₁ and F₂ by the fillet tangent to the three (Vida, Martin and Várady,
1994, § 5, for blends of three surfaces).

1. **The station.** The guide is the edge g = M ∩ F₁; a station lies in the plane normal to g
   at g(t). Ten unknowns: the parameters of the three contacts, the centre c and the radius r.
   Ten equations: c on the offset of each surface by r, and (c − g(t)) · g′(t) = 0. Solved by
   Gauss-Newton, by the march of the [radius laws](#radius-laws): 512 steps along the edge, 256
   on each side of its middle, each halved (up to 10 times) where Gauss-Newton fails or the ball
   jumps; a contact must not move by more than 4 times what the guide makes it run over the step.
   The first station, and any one where Gauss-Newton fails from the previous one, starts from the
   circle inscribed in the tangents of the three faces. Beyond the vertices of an open guide, 32
   steps carry it by `extension` r plus the length by which the other edge M ∩ F₂ passes the ends
   of the guide (an oblique end), as long as a ball exists. A guide whose tangent turns at a knot
   (a polyline) is refused before the march: from the inscribed circle, the march could step over
   the kink.
2. **The side of the ball.** Inside the matter where M is convex along both its edges with the
   sides (a rib), outside where it is concave along both (a groove); one of each is refused.
3. **The section** is the arc of the **characteristic circle**, the circle through the three
   contacts, from the contact on F₁ to that on F₂ through that on M. At constant radius it is a
   great circle of the ball; at variable radius a ball touches its envelope along a circle that
   is not a great circle. The arc reaches 180° between parallel flanks and passes it where they
   close in: `arc_through(c, p1, p2, via)` of `fillet.h` builds the rational quadratic arc in
   two segments through a point, up to 300°, and `Station::via` makes `skinned` use it. The
   fillets of edges do not set `via` and are unchanged.
4. **The surface.** Read on the centres and the radii of 17 stations, whatever the faces: on a
   line with a constant radius, a `CylindricalSurface`; on a line with a radius linear along it,
   a `ConicalSurface`; on a circle through three centres with a constant radius, a
   `ToroidalSurface` (the envelopes of balls). The primitive is kept only if, at 129 stations, the
   9 points of the exact arc are on it within `approx_tol` / 2 and its normal within
   `angular_tol` / 2 of that of the ball, the contacts within `tol` at 257 points, the line of the
   centres within `tol`. The pcurves of the contacts are interpolated by pieces, between the knots
   of the guide below C³ and where a guide on a surface crosses its knots (the speed of a rational
   circle breaks there). Otherwise the Hermite skin of the sections, within `approx_tol` and
   `angular_tol`, which creases (its derivatives one-sided) where the curvature truly jumps: at a
   knot of the guide below C², where a guide crosses a knot of its surface or a contact a knot of
   its face; a knot where only the parameter breaks leaves it smooth. Between two stations,
   |Δr| ≥ |Δc| means a ball inside the other, no envelope: refused.
5. **Folds.** At the contacts of the 129 stations, the largest principal curvature of each face
   on the side of the ball is compared with 1/r: across, the arc would leave the face; along, the
   line of the centres would fold back. When the march stops, the fold along is looked for first
   on the edges of the three faces within 4 radii (plus the step) of the station that fails, at
   the radius of the nearest ball solved: the message names the face and its radius of curvature
   rather than saying that no ball exists. (The check of `fillet_law`, on the offset of the whole
   face, was tried and dropped: on a U of one smooth face it saw the fold of the bottom of the U,
   far from the fillet.)
6. **Loops.** M may go round with no end face: its two edges with the sides are closed, M a ring
   of two wires (the end of a tube) or closed by its seams (the rim of a disc, the floor of a
   groove). The geometry is not extended; the loop starts at the vertex of the guide and closes,
   the balls at both ends compared within 10 `tol`. Where the contact of a side closed by a seam
   (a B-spline closed but not periodic) crosses it, the loop starts there, the guide read beyond
   its vertex. Where the contacts of the two sides cross their seams at different stations, the
   loop starts where the contact of the first side crosses its seam, and the seam of the second
   side is moved there on the copy: a primitive is put on another turn of its box, a closed
   B-spline split at the new seam and joined the other way round (exact), a B-spline closing in v
   moved transposed; the side is built again on it, its pcurves projected, and its other closed
   edge restarted at the new seam, its curve and pcurves exact. Seams apart by less than the
   tolerance take the path of aligned seams. The side moved must be a band between its edge with
   M and one other closed edge; otherwise the refusal advises to give it first when the other
   side is a band, to align the seams otherwise (design note `brep8_pr05_full_round_seam.md`).
   `full_round_geometry`, which has no copy to change, still refuses such seams.
   The topology is that of a closed edge on the reduced copy. The use of the guide by F₂ on the
   copy is the use of F₂ for its edge with M, reversed if the guide runs against it, not the use
   by M: the bottom of a disc is reversed in its shell and its rim is not, and taken from M the
   guide was given backwards when the top came first (design note `brep8_full_round_loop_order.md` § 2).
7. **The topology.** On a copy, M is collapsed onto its guide: taken off its shell, the edge
   M ∩ F₂ replaced by the guide in F₂ (its pcurve built where the plane normal to the guide
   meets that edge), the edges of M with its end faces reduced to the vertices
   of the guide. The copy then has the topology of a sharp edge between F₁ and F₂, and the
   machinery of the fillets of edges does the rest with the geometry computed on the solid
   given: the sides cut along the contacts, a free end on each end face, the check. Nothing
   reads the geometry of the copy between F₂ and the guide.
8. **The same face on both sides** (a blade of one patch): reducing M would put the guide twice
   in that face, a seam. On the copy the face is first cut (`split_face`) along the
   isoparametric line halfway between its two edges with M (judged isoparametric within `tol`
   in space, at 17 points), from one crossing of its contour to the other; after the fillet the two pieces are merged (`merge_faces`) and the edges of the
   end faces joined again at the ends of the cut only (`join_edges`).
9. **The orientation of the face of a blend** (`blend.h`, all blends) is read at each
   contact, where the normal of the blend is that of the face it touches. The sum of the normals
   of the two faces, used before this pull request, vanishes between parallel flanks and points the wrong way
   beyond 180°; under 180° both rules agree.
10. **Rounded ends** (design note
   [`brep8_pr06_rounded_end.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep8_pr06_rounded_end.md)).
   At each end of M, the end face E is compared with F₁ and F₂ at the vertices of M on the
   guides: the sine of the angle of their normals against `angular_tol`. Tangent to both, E is a
   rounded end; tangent to one, refused; nearly tangent to both (a sine up to 0.05, about 3°), a
   free end, whose refusal, if any, starts with that end and gives the `angular_tol` and the
   `tol` that would make it a rounded end (the ball measured there as if it were one); tangent to
   neither, a free end as before. A gap or a turn up to 5 % of the radius (0.05 of a sine) is a
   rounded end drawn loosely, its refusal advising to raise the tolerance; beyond, a rounded end
   does not apply. The last ball is
   that of the station where the contact on F₁ crosses the edge E ∩ F₁ (Gauss-Newton on the two
   curves); it must touch F₂ on the edge E ∩ F₂ within `tol` (E coaxial with the ball), and E
   along the circle through its two contacts, within `tol` in space and `angular_tol` in normal
   at 11 points of the arc, inside E. Each check reads the geometry, not the type of E: a
   cylinder, a cone, a B-spline of revolution. On the copy, `cap_end` replaces the free end: the
   edges E ∩ F₁ and E ∩ F₂ are cut at the contacts, the fillet ends on the section of the last
   ball (a small circle where the radius varies), the face of its sphere is bounded by that
   section and the arc of contact, and the arc replaces, in the contour of E, the run through
   the vertex of the guide. No stop point is added: the cap costs 6 ms on the stadium rib.

**Measured** (note § 6, 22 cases in 0.4 s): the straight and the drafted rib, the radius within
1e-12 and the volume within 1e-9 of the closed form at `tol` = 1e-7 (the gap follows `tol`:
3e-9 at the default 1e-6, 1e-12 at 1e-9; it comes from the curves where the end faces cut the
fillet); the groove, oblique ends up to 88°, the same solid whichever side comes first within
1e-10; the narrowing rib on its cone within 2e-16; the curved rib within 4e-8 of the volume of
Pappus, the skin 1.4e-6 from the torus; the trailing edge of a blade, deviation 1.5e-7, the
blade of one patch within 4e-9 of the volume of that of three. Against `fillet_faces` between
the flanks of the rib drafted by 10°: refused (overflow) at the radius of the full round and
under it, and beyond it a volume that tends to that of the full round, linearly. OpenCascade has no full round
fillet: the rib lowered to the contacts and fused with the tangent cylinder gives the same
faces and the same volume within 1e-9.

Loops (#256, #258, 42 cases): the rim of a disc (R = 1, 0.3 thick), exact half torus, the volume
within 5.4e-10 of Pappus in 16 orientations of its faces in the shell and both orders of the
sides; the end of a tube within 2e-10; the groove of a shaft within 1.4e-10 (1.6e-11 with the
sides swapped); a curved rib, exact torus, within 2.7e-15; a hairpin narrowing to 0.004 accepted;
the edge of a fin 0.004 thick round the seam of its trailing edge, a smooth skin 4.8e-6 from
the sections. The straight rib takes 6 to 9 ms with the new march instead of 2. Seams at
different places (#268): the end of a tube whose seams are a quarter of a turn apart gives the
solid of aligned seams; OpenCascade, the ring fused with the torus, within 1e-8. The guide checks
it at four angles between the seams, in both orders, within 1e-9 of Pappus (`full_round.py`).

Rounded ends: π r³ / 6 taken off at each straight end, π r³ (1 − sin a)² / (6 (1 + sin a)) with a
draft a; the stadium rib on a plate and the keyway in a block against OpenCascade (the rib lowered
to the centres fused with the cylinder and the balls, the block cut by them), read back within
1.2e-10 of the closed forms at `tol` = 1e-7, 2e-9 at the default tolerance. The guide checks the
stadium rib alone within 1e-9 of its closed form at `tol` = 1e-7, follows each refusal to a
built solid, and the rounded tip of a rib that narrows (`full_round.py`).

**Sets of faces** (`brep8_pr07_full_round_face_sets.md`). Each side and the middle may be a set of
faces joined tangentially; the guide is then a chain of edges between the middle and the first
side, open. The breaks of the three sets need not fall at the same places along it. The chain is
cut in **pieces**, each a range of one edge of the guide where the same face of each set holds the
contact of the ball: a piece is marched as the full round of three faces, on the supports of its
faces continued, and cut where a contact leaves its face (bracketed over 33 stations, then
bisected on the side of the contact from the edge it crosses, to the precision of the stations,
not the tolerance of that edge), until nothing changes. Breaks of two sets within `tol` of each
other are one place. Between `tol` and 200 `tol` apart, the blends of stage 4, which bring a joint
within 100 `tol` of an edge onto it, cannot join the pieces within the tolerances: such a
refusal of the blends, and a result that turns by more than `angular_tol` where faces the full
round made meet nearly tangentially, or whose edges end more than 3 `tol` (plus `approx_tol` where
a fillet is a skin) from a vertex of such a face (`kept_within`: the faces made, merged fillets and
spheres included, not the entities given), are refused, saying to lower `tol` (and `approx_tol`),
to merge a face narrower than the breaks round it, or to move the breaks 200 `tol` apart. On a copy, the guide is split where the pieces
meet, the edges between the faces of a side are put where the contacts cross them, and the faces
of the middle are removed (the reduction of the middle of a single face, generalized). The blends
of the pieces join along the chain as a chain of fillets of edges; at its ends, the free end or the
rounded end. Fillets of neighbouring pieces on one primitive are merged, the
edges of their contacts joined at the vertices of the merge (`join_edges`, then
`join_smooth_edges` restricted to those vertices), B-spline skins are not. Before any of this, a set that stops inside a tangent chain along the middle is
refused, the faces to add named set by set. Measured: the L wall within 2e-10 of the closed form
at `tol` = 1e-7 (38 ms), with a rounded end; a top of three faces (flat, a hump, a ramp) within
8e-11 (22 ms); a top cut obliquely, one cylinder, the solid of `unify_faces` then one face within
2e-15; a blade cut at mid span on its three faces, five pieces, the volume of the blade uncut
within 9.4e-9 (145 ms against 30 ms uncut); the L wall against OpenCascade within 1e-8 relative. The guide
checks them in `full_round_sets.py`.

**Loops** (`brep8_pr07b_full_round_chain_loops.md`). Where the guide goes round a loop, the chain
has no end: every vertex of it is a joint, and the blend of the last piece joins the first, as a
closed chain of fillets of edges. Fillets of neighbouring pieces on one primitive are merged across
the start of the loop too: the rim of a disc in two halves gives one torus. A side closed along the
middle by its seam on a primitive, the other in faces, is taken first: the loop starts at its seam
(on a closed B-spline, refused in the setup: the contacts of the pieces are read past their ends,
across the seam). Every full round is checked before it is returned (`made_faults`: the checks of
`check`, with its tolerances, on the faces it made and their neighbours, about 5 % of the time of
the fillet on the stadium and the L wall): a fault is refused, the faces of the solid given that
the faulty faces cut named (face by face: a fault of the shell is not looked for). Any refusal
whose faces given fail `check` already says so first (`given_faults`). `merge_faces` moves the
window of a periodic parameter for any overshoot of the merged face beyond 64 ulp of the period (a
torus merged across pieces 1e-5 rad long was read 4e-6 off its edges; overshoots of 1e-19 to
1e-14, rounding of the pcurves, no longer widen the window to a whole period). `full_round_sets`
stops each side at a rounded end (`rounded_end_across`, and `rounded_ends_in_pieces` for an end in several faces: tangent to its neighbours at
the ends of its edge with the middle, the midpoint of those ends on the middle, its normals there
opposite once their component along the normal of the middle is taken off: a half cylinder, or the
half cone of a drafted rib), where the tangent chain of the side went round to the other side. The pieces of
`full_round_geometry` start at the first vertex of the first edge of the guide. Measured in the
guide: the stadium wall within 6.6e-11 of its closed form at the default `tol` (0.1 s), the disc in
two halves within 3e-12, the end of a tube whose top is in two faces within 4.5e-11.

**Ends in several faces** (PR 7c). `end_faces` puts the faces at an end in turn from the guide
(`Setup::end_faces`). Those that are one round (`round_run`: joined tangentially, their normals at
the middle toward one axis, read by the pcurves) make a cap: `cap_of` cuts the circle of the last
ball at the edges between them and checks each part on its face (`BlendCap::pieces`), `cap_end`
splits those edges and makes one face of the sphere. The others are left to `free_end_ring`, the
free end at a vertex of more than three edges: the collapse of the middle has made that vertex. Two
cases where the blend passes through a vertex are handled there, for every blend: the meeting of
the blend with each edge round the vertex is sought first, as for an end of one face; an edge the
blend does not meet inside itself, met where it starts, within `tol` (the edge between two end
faces, symmetric about the middle), is kept whole, the vertex moved onto it (`End::kept`); an edge met at its other vertex,
within `tol`, goes whole, the blend ending on that vertex (`land`, in `free_end` and `cap_end` too),
where the edge would otherwise not be split, provided no other blend ends there. Every face whose
boundary such an end replaced (or a cap or free end in several faces) is checked after the blend
(`refuse_touching`): no new edge within `tol` of another edge of the face away from their common
vertices.

## Known limits

The target is the quality of CATIA and SolidWorks. A limit that OpenCascade shares is still below
that target.

| Limit | Status | Source |
|---|---|---|
| Conic sections: refused on a radius law that kinks (in an edge or at a chain vertex); a kinked law of ρ in pieces for a constant radius, refused with a radius law; the law of ρ mapped linearly onto the centre line between the vertices, approximate on a curved edge | Below the target | `brep7_pr02_conic_chordal.md` § 8 |
| Constant chord: no G2 section | Below the target; OpenCascade has neither conic nor chord | `brep7_pr02_conic_chordal.md` § 8 |
| G2 sections: vertex blends between G2 fillets G1 only; no constant chord with a G2 section; at a chain vertex where the radius law changes slope, G2 fillets that do not join are refused; a crease where a contact crosses a knot below C3 or a non-periodic seam of a B-spline face; contacts defined by projection on the tangent of the arc, not compared with CATIA and SolidWorks on curved faces | Below the target (G2 vertex blends in CATIA); OpenCascade has no G2 fillet | `brep7_pr03_g2_sections.md` § 8, `brep_palier7_blend_sections.md` § 9 |
| An overflow (a fillet rolling over a sharp edge next to it) is refused | Below the target: CATIA and SolidWorks swallow pockets and offer *keep edge* or *keep surface* for an overflow | `brep_swallowed_faces.md` § 0, § 5 |
| Pockets (pull request #244): no pocket under a chamfer (its PR 2), crossed by the seam of a face, or bounded by the two ends of one edge; the cut cylinder filleted only when its seam is at the low point of the ellipse (older, not tied to pockets) | Below the target; OpenCascade not compared yet | `brep_swallowed_faces_pr01.md` § 5 |
| Fillets between two faces: strips on both sides of a common edge refused; over two strips the smaller one that passes the check, without a refusal; a chamfer ending on another chamfer refused (no end face touching both sides); an arc through the origin of a closed B-spline intersection not kept; each candidate refused costs a copy and a fillet; the tangency of a side judged within `angular_tol` | Below the target | `brep8_pr01_face_blends.md` § 8, `brep8_pr02_partial_strips_laws.md` § 10 |
| Full round fillets on sets of faces: open chains and loops (a wall whose edge follows a stadium, the rim of a plate with rounded corners or of a disc in two halves, the end of a tube). Refused for now: the same face on both sides with sets, an end of several faces, some tangent to a side, that are not one rounded end. A set given in part is refused, naming the faces to add, not completed by `fillet_full_round`; `full_round_sets` completes the sets, each side up to a rounded end, and refuses at once a face in two sets, a side away from the middle, two faces of one flank; breaks of two sets between tol and 200 tol apart refused where the blends cannot be joined within the tolerances (lower tol, or `unify_faces` a narrow face); B-spline fillets of neighbouring pieces are not merged (five faces on a blade in patches) | Below the target: CATIA and SolidWorks offer a propagation by tangency (from their documentation, not compared) | `brep8_pr07_full_round_face_sets.md` § 4, § 9 |
| Full round fillets at a rounded end (an end face tangent to both sides): built, closed by the sphere of the last ball, the end in one face or several; an end face tangent to one side only, an end not coaxial with the last ball or that it does not touch along a circle, refused | As CATIA and SolidWorks for the rounded end, from their documentation (not compared) | `brep8_pr06_rounded_end.md` |
| Full round fillets, refused by nature: a middle face ending in a point, where the radius tends to zero | `fillet_faces` takes a face ending in a point | `brep8_pr03_full_round.md` § 9 point 4 |
| Full round fillets, refused for now and worked round by splitting the face: a middle face with a hole or meeting a side along several edges; the same face on both sides whose edges with the middle face are not isoparametric in one direction, whose cut does not cross its contour exactly twice, or that closes across a seam | Below the target | `brep8_pr03_full_round.md` § 9 points 4, 10 |
| Full round fillets: the arc of circle only (no conic or G2 section); a guide that kinks refused (round the kink or split the middle face first) | Below the target | `brep8_pr03_full_round.md` § 9 point 12; `brep8_pr04_full_round_loops.md` § 3.1 |
| Full round fillets round a loop whose sides have their seams at different stations: the side whose seam moves must be a band between its edge with the middle face and one other closed edge, a primitive or a B-spline closing over its box, its other closed edge on a curve that can start elsewhere; `full_round_geometry` refuses every such loop | Below the target | `brep8_pr05_full_round_seam.md` |
| `fillet_faces` over a strip on the far side: a dovetail groove is refused with the message of an invalid copy, which does not name the cause | The message below the target | `brep_face_blend_far_side.md` § 1, § 5 |
| A chain of tangent edges blended in part is refused, not completed | Below the target: CATIA and SolidWorks complete it | `brep4_pr06_fillet_topology.md` § 9 point 3 |
| Vertex blends tangent (G1) only: curvature 14.3 on the side of the corner (0.5, 0.7, 0.9), 3.75 inside | Below the target: curvature continuity is an option of CATIA | `brep6_pr03_vertex_blends.md` § 8, `brep_palier6_vertex_blends.md` § 0 |
| No corner mode chosen by the user (a mitre where a vertex blend is possible, or the reverse) | Below the target | `brep_palier6_vertex_blends.md` § 1.2 |
| Empirical thresholds in the vertex blends (7e-3 of the hole, a quarter radius, 10 % and 5 % of the hole, guide weight 1e4); a volume jump of about 1e-4 at the switch between ends at crossings and sections | Not compared: OpenCascade's corner surface differs (4 % of the volume of the corner on the box 0.5, 0.7, 0.9) | `brep6_pr03_vertex_blends.md` § 7, § 8 |
| Cost of the vertex blends: up to 128 spans, about 400 MB and 5 s (suitcase corner); the top of the pyramid at 64 spans barely within (9e-6 for 1e-5) | Not compared | `brep6_pr03_vertex_blends.md` § 8 |
| A mitre joins two blends at a vertex of three edges only; at more edges, two blends not tangent are refused | Not compared | `brep6_pr01_mitres.md` § 8 |
| One operation does not mix fillets and chamfers at a corner | Not compared | `brep6_pr01_mitres.md` § 8 |
| Corners of convex and concave edges refused as mitre and as sphere (a vertex blend if all are fillets) | Not compared | `brep6_pr01_mitres.md` § 8, `brep_palier6_vertex_blends.md` § 0 |
| Three chamfers at a corner meet at a point; OpenCascade adds a triangular face ($d^3/12$ less) | A choice; CATIA and SolidWorks not checked | `brep6_pr01_mitres.md` § 7, § 9 point 1 |
| A free end at a vertex of more than three edges must meet the edges round it in turn | Not compared | `brep6_pr01_mitres.md` § 8 |
| An edge nearly grazing the face at its end (19° in the case measured) needs the blend continued about 3 r; past 2 r a B-spline support cannot be approximated: refused | Not compared | `brep4_pr06_fillet_topology.md` § 8 |
| End curves always B-splines within `tol` / 10, even where an exact arc exists; the pcurves of the arcs of a corner on its sphere interpolated | Not compared | `brep4_pr06_fillet_topology.md` § 8, `brep4_pr07_fillet_corners.md` § 8 |
| On a closed face that is not periodic, only a contact that loops crosses the seam; round two such faces, their seams must meet in one section of the fillet | Not compared | `brep4_pr07_fillet_corners.md` § 8 |
| Fillets that vanish (faces tangent at a vertex) not handled with a radius law | Not compared | `brep5_pr01_variable_geometry.md` § 7 |
| An edge with a kink (G0, the closure of the blade root) gives a thin lune (3.4e-5 wide) rather than a blend at the scale of the tolerance | Not compared | `brep5_pr02_variable_topology.md` § 7 |
| A linear law continued with its slope can fall to zero past a vertex: refused; a smaller `extension` avoids it | Not compared | `brep5_pr01_variable_geometry.md` § 5 |
| A setback assumes the parameter of the fillet follows that of the edge (true of the fillets of stages 4 and 5) | Not compared | `brep6_pr03_vertex_blends.md` § 8 |
| The reason of a refusal (`RefusalReason`, `BuildError::limit`) is set by the blends of edges only; `fillet_faces` itself and `fillet_full_round` give `Unspecified`, but a set of faces given in part to `fillet_full_round` (`PartialChain`). The limit is known for a radius beyond a radius of curvature only | Below the target | `brep_blend_gui_needs.md` § 3 |
| `angular_tol` cannot go much below 1e-6: the normal of the approximated fillets reaches a plateau there | Not compared | `brep4_pr05_fillet_geometry.md` § 4.4; measured by `fillets.py` |
| `fill_n_sided`: the least bending energy is not the sphere (4 to 8 % on an octant without a guide sphere); precision limited to a few 1e-6 by the weight of the sides; regular domain, slow near corners whose angles differ from it; a hole not convex at a corner refused | Not compared | `brep6_pr02_nsided.md` § 8, `gbs/nsided.h` |
| Python: `FilletOptions.intersect` and `BlendLune.deviation` are not exposed | Python only | `python/gbsBindBrepOps.cpp` |

### Comparisons with OpenCascade

The tests compare gbs with `BRepFilletAPI_MakeFillet` and `BRepFilletAPI_MakeChamfer` on the same
solids (those of gbs, read by OpenCascade). On the L-shaped block, the edges of a cylinder, the
boss, the stadium slab, the corners, the rounded box, the mitres and the pyramid, the results of
gbs read back by OpenCascade are valid, with the same faces and the same volume within 1e-6
(`brep4_pr06_fillet_topology.md` § 7, `brep4_pr07_fillet_corners.md` § 7,
`brep6_pr01_mitres.md` § 6). Where they differ:

| Case | gbs | OpenCascade | Source |
|---|---|---|---|
| Tee of two cylinders of the same radius (the fillet vanishes) | valid, 16.19 | not a valid solid, 16.98 | `brep4_pr06_fillet_topology.md` § 7 |
| Blade fused to its hub, fillet of its root | valid, 6 faces, 6.34191 | not a valid solid, 7 faces, 6.3560, for a fused solid of 6.3415 to which the fillet adds 3.8e-4 | `brep4_pr07_fillet_corners.md` § 7 |
| Crossed cylinders | contacts at r from the centre line within 1e-6 | its face 8e-5 off the rolling ball (approximation tolerance 1e-4 by default) | `brep4_pr05_fillet_geometry.md` § 8 |
| Linear radius law, 0.1 to 0.3 on a box edge | 0.01854 taken off, the rolling ball | 0.01895: neither the rolling ball nor arcs in the normal planes (0.01860) | `brep5_pr02_variable_topology.md` § 6 |
| Corner of radii 0.5, 0.7, 0.9 | 26.0370 | 26.0513, another corner surface | `brep6_pr03_vertex_blends.md` § 7 |
| Three chamfers at a corner | 9 faces | 10 faces, $d^3/12$ less | `brep6_pr01_mitres.md` § 7 |

On the first three cases gbs does better than OpenCascade; on the last three the definitions
differ.

## See also

- [Fillets and chamfers](../guide/08_fillets_and_chamfers.md) and
  [N-sided filling](../guide/09_n_sided_filling.md), in the guide.
- [Sweeps and offsets](sweeps_and_offsets.md): the offset surfaces the centre lines come from.
- [Booleans](booleans.md): the intersections of surfaces.
- [Tolerances](../concepts/tolerances.md) and [Invariants and errors](../concepts/invariants_and_errors.md).
- [Limits](../limits.md): every limit of the kernel.
