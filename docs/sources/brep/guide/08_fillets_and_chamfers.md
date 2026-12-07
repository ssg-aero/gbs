# Fillets and chamfers

A fillet replaces a sharp edge of a solid by a rounded face: the surface swept by a ball that
rolls along the edge, touching its two faces. A chamfer replaces the edge by a ruled face between
two curves drawn on the faces. `fillet` and `chamfer` take a solid and some of its edges and
return a new solid; the solid given is left as it was. `fillet_geometry` and `chamfer_geometry`
compute the blend of one edge and leave the model as it was, to inspect it.

```{image} ../images/fi_vertex_blend.png
:alt: The corner of a cube whose three edges are filleted at three radii, a vertex blend between them
```

Every line of code below comes from the script
[`fillets.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/fillets.py),
which the tests run. The shapes are prisms built as in [Getting started](01_getting_started.md):
a polygon of the plane z = 0 extruded along z (`prism`, `box` and `l_block` in the script). Three
short helpers of the script count the faces of a shape (`faces`), integrate the volume of a solid
(`volume`: `signed_volume` of its outer shell) and list the types of the surfaces of its faces
(`surfaces`).

## Picking edges

An operation takes edge identifiers. The script picks an edge by a point near it, and a face by
the height of its vertices:

```{literalinclude} ../examples/fillets.py
:pyobject: edge_near
```

```{literalinclude} ../examples/fillets.py
:pyobject: face_at
```

Each operation copies the solid before changing it: the edges of the result have new
identifiers. An edge of the solid given passed to an operation on the result is refused
(`BuildErrc.invalid_id`); pick the edges again on the result.

## Fillets of constant radius

The L-shaped block has convex edges outside and one concave edge in its inner corner. Along a
convex edge the ball rolls inside the material and the fillet takes material off; along a concave
edge it rolls outside and the fillet adds material.

```{literalinclude} ../examples/fillets.py
:start-after: "# [l_block]"
:end-before: "# [/l_block]"
:dedent: 4
```

The two outer edges are filleted in one call, then the inner edge, picked again on the first
result, in a second call. Each fillet is a quarter cylinder. At the ends of a convex fillet the
end faces lose a quarter disk; at the ends of the concave one they gain it. The volume is that of
the prism, minus two corners of $(1 - \pi/4)\,0.3^2$, plus one of $(1 - \pi/4)\,0.25^2$, each
along an edge of length 1; `signed_volume` gives it within 1e-9.

```{image} ../images/fi_l_block.png
:alt: The L-shaped block, its two outer top edges and its inner vertical edge rounded
```

## A rounded box

Every edge of a box, filleted at one radius, rounds the whole box. Three fillets of the same
radius meet at each corner, on an eighth of a sphere of that radius.

```{literalinclude} ../examples/fillets.py
:start-after: "# [rounded_box]"
:end-before: "# [/rounded_box]"
:dedent: 4
```

The result has 26 faces: 6 planes, 12 quarter cylinders, 8 spheres. Its volume matches the
closed form (core, slabs, quarter cylinders, eight eighths of a ball) within 1e-8.

```{image} ../images/fi_rounded_box.png
:alt: A box 2 x 1.5 x 1 with its twelve edges rounded at 0.2
```

## Chamfers

`chamfer` has three forms. `chamfer(model, solid, edges, distance)` puts the same distance on
both faces of each edge. `chamfer(model, solid, edges, face, d1, d2)` puts `d1` on `face`, the
reference face, and `d2` on the other face of each edge; the reference face must be a face of
every edge given. `chamfer(model, solid, edges, faces, d1, d2)` takes one reference face per edge,
`faces[i]` for `edges[i]` ([below](#one-reference-face-per-edge)). Laws along the edges and a
chamfer by distance and angle are [below](#variable-chamfers-distance-and-angle).

```{literalinclude} ../examples/fillets.py
:start-after: "# [chamfers]"
:end-before: "# [/chamfers]"
:dedent: 4
```

The distances are measured from the edge, in the plane normal to the edge: the contact on the top
face is 0.2 from the edge, the contact on the side 0.3. This is the definition of CATIA
(*Length1/Length2*) and SolidWorks (*Distance-distance*), and OpenCascade's too. The box loses a
prism of section $0.2 \times 0.3 / 2$ along 1.5: its volume is 2.955.

Three chamfers at a corner meet at one point, $(1 - d/2, 1 - d/2, 1 - d/2)$, with no facet: the
cube keeps 9 faces and its volume is $1 - 3d^2/2 + 3d^3/4 = 0.946$. OpenCascade cuts that corner
with one more triangular face, the tetrahedron of $d^3/12$ less; what CATIA and SolidWorks do
there has not been checked (design note `brep6_pr01_mitres.md` § 7).

```{image} ../images/fi_chamfers.png
:alt: Left, a cube with its three edges at a corner chamfered, meeting at a point; right, a box with one top edge chamfered at 0.2 and 0.3
```

The surface of a chamfer is a plane between two straight contacts in a plane, a plane, a cylinder
or a cone between two coaxial circles, and a ruled B-spline otherwise.

### One reference face per edge

Edges without a common face, the top edge at one end of the box and the bottom edge at the other,
cannot share a reference face. Give a list of faces, as long as the list of edges: `d1` goes on
`faces[i]` for the edge `edges[i]`, `d2` on its other face. This is how an interface passes the
face the user picked for each edge, in one operation.

```{literalinclude} ../examples/fillets.py
:start-after: "# [face_per_edge]"
:end-before: "# [/face_per_edge]"
:dedent: 4
```

Each edge loses its prism of section $0.2 \times 0.3 / 2$ along 1.5: the volume is 2.91. The
top edge has its 0.2 on the top face, the bottom edge on the bottom face:

```{image} ../images/fi_chamfer_faces.png
:alt: A box seen from the side, its top edge on the right and its bottom edge on the left chamfered, each with the shorter distance on the horizontal face
```

A face that is not a face of its edge is refused with `invalid_id` and the reason
`face_not_of_edge` ([Errors](#errors)), naming the edge and the face; a list of faces of another
length than the list of edges with `invalid_options`. Python and C++ take two numbers here, not
laws.

## Inspecting a blend

`fillet_geometry(model, solid, edge, radius)` computes the fillet of one edge and returns an
`EdgeBlend`; `chamfer_geometry(model, solid, edge, face, d1, d2)` does the same for a chamfer.
Neither changes the model.

| Field of `EdgeBlend` | Meaning |
|---|---|
| `surface` | the surface of the blend: cylinder, torus, plane, cone or B-spline; `None` for a fillet in pieces |
| `exact` | the surface is a primitive and the contacts lie on it within `tol` |
| `deviation` | otherwise, the largest distance of the surface from the exact blend |
| `spine` | the centre line of a fillet (the path of the centre of the ball); the edge, continued, of a chamfer |
| `a`, `b` | the parameters of the ends of the blend, continued past the vertices of the edge |
| `t1`, `t2` | the parameters at the vertices `v1` and `v2` of the edge; `t1 > t2` when the spine runs the other way |
| `convex`, `closed` | the blend takes material off (adds it along a concave edge); the edge is closed and the blend runs its whole loop |
| `variable` | a fillet whose radius follows a law |
| `contacts` | the two `BlendContact`: `face`, `support` (its surface, continued), `pcurve`, `curve` (in space), `on_blend` (on the surface of the blend), `deviation`; for a chamfer, the reference face first |
| `pieces`, `lunes`, `creases` | the parts of a fillet whose radius law has kinks (see below) |

Every curve of an `EdgeBlend` has the same parameter, on `[a, b]`.

```{literalinclude} ../examples/fillets.py
:start-after: "# [geometry]"
:end-before: "# [/geometry]"
:dedent: 4
```

The centre of the ball runs along the intersection of the two faces offset by the radius toward
the ball. The contacts are the feet of the centre on the faces, at the radius from it. The blend
goes past each vertex of the edge by `extension` times the radius (1 by default): here from −0.8
to 0.8 for an edge from 0.5 to −0.5, 0.3 past each end. The faces at the ends cut it there when
`fillet` builds the solid.

```{image} ../images/fi_geometry.png
:alt: The L-shaped block in transparency; the convex and concave fillets and the chamfer, continued past the ends of their edges, their contacts in red, their spines in black
```

The surface is decided by the centre line, whatever the faces: a straight centre line gives a
cylinder, a circular one a torus. Along any other centre line, the surface is a rational B-spline
through exact arcs of circle between the contacts, within `approx_tol` of the exact blend and with
its normal within `angular_tol` of the exact one. Where a cylinder stands on a lying one, the
centre line is a closed curve:

```{literalinclude} ../examples/fillets.py
:start-after: "# [crossed]"
:end-before: "# [/crossed]"
:dedent: 4
```

(`gbs_examples.cylinder` is the cylinder of the gallery of examples.) The fillet is a closed
rational B-spline, 5.4e-8 at most from the rolling ball.

## Radius laws

The radius of a fillet can vary along its edges. A `RadiusLaw` is a list of `RadiusPoint`: an
edge, a fraction `at` of its length from its first vertex `v1` (0 and 1 are its vertices), and a
radius. Between the points the radius varies along the arc length:

- `RadiusVariation.Smooth` (the default): a monotone cubic (Fritsch and Carlson), C1, never beyond
  the radii on either side, flat at the ends of an open law;
- `RadiusVariation.Linear`: straight between the points, its slope jumping at them.

Before the first point and after the last, the law goes on with its slope: constant for a smooth
law, straight on for a linear one. A law of one point is a constant radius: it gives the same
exact cylinder as `fillet` with a number. `RadiusLaw.linear(edge, r1, r2)` goes from `r1` at the
first vertex to `r2` at the second.

```{literalinclude} ../examples/fillets.py
:start-after: "# [linear]"
:end-before: "# [/linear]"
:dedent: 4
```

At each point of the edge, the ball of radius $r(s)$ is centred in the plane normal to the edge
and touches both faces. The fillet is the envelope of these balls: each of its sections is an arc
of the circle where the ball touches the envelope, and the surface is a rational B-spline within
`approx_tol` of it.

Where a linear law kinks, the fillet comes in pieces (`EdgeBlend.pieces`, its `surface` is `None`).
Where the radius peaks, the two pieces meet along a crease (`creases`). Where it is hollow, the
ball itself fills the gap between them: a lune of a sphere (`lunes`).

```{literalinclude} ../examples/fillets.py
:start-after: "# [law]"
:end-before: "# [/law]"
:dedent: 4
```

The box keeps its 6 planes and gets 4 B-spline pieces and one face of sphere: 11 faces.

```{image} ../images/fi_variable.png
:alt: A box whose two top edges along x are filleted with linear radius laws; on the near edge, two pieces meet along a crease
```

The tests compare the volume taken off by such a fillet with an independent integration of the
union of the balls, within 2e-7 (design note `brep5_pr02_variable_topology.md` § 6). OpenCascade's
linear law takes off 2 to 3 % more on the same edge: it is neither the rolling ball nor arcs in
the planes normal to the edge (`brep_palier5_variable_fillets.md` § 9).

## Chains of tangent edges

Filleted edges that meet tangentially at a vertex form a chain: their fillets end on the same
arc there and join without a gap. The rim of a stadium slab is a closed chain of four edges, two
segments and two half circles:

```{literalinclude} ../examples/fillets.py
:pyobject: stadium_slab
```

```{literalinclude} ../examples/fillets.py
:start-after: "# [chain]"
:end-before: "# [/chain]"
:dedent: 4
```

The fillets are two cylinders along the segments and two tori along the half circles. The volume
matches the closed form (Pappus along the half circles) within 1e-6.

A chain must be filleted whole: two of its four edges alone are refused with *a chain of tangent
edges blended in part (blend the whole chain)*. gbs does not add the rest of the chain itself, as
CATIA and SolidWorks do.

A radius law runs along the arc length of the whole chain. Here a smooth law goes from 0.08 at the
middle of one segment to 0.3 at the middle of the other:

```{literalinclude} ../examples/fillets.py
:start-after: "# [chain_law]"
:end-before: "# [/chain_law]"
:dedent: 4
```

Two lunes of the ball appear at joins of the chain where the radius is still varying. The volume
lies between those of the constant radii 0.3 and 0.08.

```{image} ../images/fi_chain.png
:alt: A stadium slab whose top rim is filleted with a radius growing from 0.08 to 0.3 along the chain
```

## Where blends meet at a vertex

What `fillet` and `chamfer` do at a vertex depends on the edges blended there:

| Edges at the vertex | Result |
|---|---|
| one blended | a free end: the other faces at the vertex cut the blend |
| two blended, tangent | a chain (above) |
| two blended out of three, the third sharp | a mitre |
| all, fillets whose centre lines meet at one point | a sphere |
| all, three chamfers | a point where the three meet |
| all, fillets with no exact sphere, or setbacks asked | a vertex blend |

Other cases are refused (design note `brep6_pr01_mitres.md` § 4.1, § 5).

### A sphere

The three edges at a corner of the cube, filleted at one radius:

```{literalinclude} ../examples/fillets.py
:start-after: "# [corner]"
:end-before: "# [/corner]"
:dedent: 4
```

The three centre lines meet at the centre of a sphere of the radius; each fillet ends on a great
circle of it, and one spherical face fills the corner. The volume matches the closed form within
1e-9. A concave corner (the inner corner of a pocket) gets the same sphere, the solid outside it;
the top of a pyramid, where four edges meet, a sphere of four arcs.

### A mitre

Two blends at a vertex of three edges, the third edge left sharp, meet in a mitre. The radii can
differ: a law with constant radii on each edge gives them.

```{literalinclude} ../examples/fillets.py
:start-after: "# [mitre]"
:end-before: "# [/mitre]"
:dedent: 4
```

Their contacts cross on the common face. The narrower fillet ends on the curve where the two
fillets meet; the wider goes on past it, cut by the face beyond the sharp edge. The volume
matches an independent integration within 1e-9. Two chamfers meet the same way; a convex and a
concave edge are refused.

```{image} ../images/fi_mitre.png
:alt: A box whose top edge is filleted at 0.15 and vertical edge at 0.3; the narrower fillet ends on the wider one
```

### Vertex blends

When all the edges at a vertex are filleted but no sphere fits (radii that differ, a radius that
drops toward the corner, convex and concave edges together), the corner becomes a vertex blend:

```{literalinclude} ../examples/fillets.py
:start-after: "# [vertex_blend]"
:end-before: "# [/vertex_blend]"
:dedent: 4
```

Each fillet stops on a section where the contacts of its neighbours cross its own. Where two
contacts on a face end at different points, a joining curve links them, tangent to both. The hole
left, of n to 2n sides, is filled by one B-spline face, tangent to the fillets and to the faces
round it ([N-sided filling](09_n_sided_filling.md)). Here the face has 5 sides: three ends of
fillets and two joining curves. On a corner of radii 0.5, 0.7 and 0.9 the tests measure the face
within 7.6e-7 of its sides and its normal within 1.7e-6 (sine of the angle) of theirs
(design note `brep6_pr03_vertex_blends.md` § 6). The figure at the top of this page shows it.

The same construction blends the four edges at the top of a pyramid at four radii, the concave
edge and the two convex edges at the inner top corner of the L-shaped block, and three radii that
drop from 0.25 to 0.08 toward a corner. A vertex blend costs more than the other cases: up to
128 × 128 spans, about 400 MB and 5 s for a suitcase corner (design note
`brep6_pr03_vertex_blends.md` § 8).

### Setbacks

A setback makes a fillet stop farther from the vertex than its automatic end, for a softer
corner. `Setback(vertex, edge, distance)` gives the distance from the vertex along the edge (arc
length). `FilletOptions.setbacks` is set by assigning a list; it reads back as a tuple, so that
appending to it fails instead of changing a copy.

```{literalinclude} ../examples/fillets.py
:start-after: "# [setbacks]"
:end-before: "# [/setbacks]"
:dedent: 4
```

The three fillets end 0.4 from the corner. Joining curves link their contacts on the three faces,
and the vertex blend has 6 sides: a suitcase corner. It takes more material off than the sphere
of radius 0.15.

```{image} ../images/fi_suitcase.png
:alt: The corner of a cube with fillets of 0.15 set back 0.4 from the corner, a six-sided vertex blend between them
```

A setback is refused when it is shorter than the automatic setback, longer than its edge, so
close to the automatic setback that its joining curves would be too short, at a vertex that has
no vertex blend, or on a chamfer.

## A blade on its hub

A blade fused to a cylindrical hub has one closed edge round its root. The blade is a B-spline
surface skinned through closed sections: it closes on itself without being periodic. The fillet
runs round the root across that seam. `blade_on_hub` is the construction of the gallery of
examples.

```{literalinclude} ../examples/fillets.py
:start-after: "# [blade]"
:end-before: "# [/blade]"
:dedent: 4
```

The fillet is a rational B-spline, refined where its contact sweeps round the small leading
edge. OpenCascade's fillet of the same root, on the same solid, is not a valid solid (design note
`brep4_pr07_fillet_corners.md` § 7).

```{image} ../images/fi_blade_root.png
:alt: Close view of the leading edge of a blade on its hub, the fillet of radius 0.03 round its root
```

### A blade in faces joined tangentially

A blade read from a file is rarely one face: its sides, its leading edge and its trailing edge are
faces joined tangentially (G1, not G2), and its root on the hub is a loop of several edges. That
loop is a chain: `fillet` takes it whole, at one radius, with no option. Where the faces of the
blade change, the fillets of two edges of the root join on the ball that touches the edge between
those faces, wherever the edge leans. The script
[`blade_root.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/blade_root.py)
checks the results of this section.

A sector of 60° of the fluid between a hub of radius 0.1 m and a shroud of radius 0.15 m, a blade
cut out of it: a prism along x of a stadium 1.2 mm thick, 20 mm between the centres of its ends, two planes and two half
cylinders. Its root is filleted at 2 mm, more than three times the half thickness of the blade:

```{literalinclude} ../examples/blade_root.py
:start-after: "# [tangent_root]"
:end-before: "# [/tangent_root]"
:dedent: 4
```

```{image} ../images/fi_blade_root_tangent.png
:alt: Seen from the fluid, the foot of a thin blade on its hub, the fillet of 2 mm round its root in four faces, one along each side and one round each rounded end
```

The volume taken off is that of the corner of the section, (1 − π/4) r² times the length of the
root, within 10 % (the hub is curved and the fillet goes round the ends). The solid is meshed
closed, written to STEP and read back with the same faces and volume, and the faces keep their
names (`set_name` on the hub before the fillet).

**Sharp corners.** A sharp edge between two faces of the blade (a blade whose profile is a
polygon, a trailing edge cut square) parts the fillets of the two edges of the root that meet
there. Each fillet ends where its ball touches the sharp edge, and the ball rolls round the edge
on the hub from one to the other: a face closes the corner, tangent to both fillets and to the
hub, narrowing to a point of the sharp edge at the height of the radius (to a short part of it
where the edge leans off the hub). The sharp edge stays sharp above. Below, the fillets are blue
and the faces rolled round the sharp edges orange:

```{literalinclude} ../examples/blade_root.py
:start-after: "# [sharp_corners]"
:end-before: "# [/sharp_corners]"
:dedent: 4
```

```{image} ../images/fi_blade_root_sharp.png
:alt: A corner of the foot of a blade of rectangular section filleted at 0.1 mm, seen close from the fluid, the hub and the blade grey: the fillets of the two sides (blue) end on the sharp edge of the blade, and the face rolled round it (orange) closes the corner, narrowing to a point of that edge
```

**When a corner is refused.** The face rolled round a sharp edge is only exact where that edge
stands along the normal of the hub. Where it leans toward the corner (a blade whose profile is a
polygon on a curved hub: the edges of the blade above are parallel, the normal of the hub is
radial), the face folds into itself near the edge, by about 0.13 lambda² r for a lean lambda: the
fold grows with the radius. The blade above is built up to 0.8 mm and refused from 0.9 mm, its
edges leaning 6e-3 rad toward its corners. The refusal says *turns back on itself*, gives the
fold, and ends with *fillet that edge first*; the model is left as it was. Its reason is
`approximation` where the normal of the face, turning fast next to the edge, cannot be
approximated (this blade), `geometry` where a sliver of the face is built facing the wrong way.
*That edge* is the sharp edge: `shapes` holds the two edges of the root that meet at the corner,
then the sharp edge, the third edge at their common vertex. Every refusal that advises to fillet
that edge first names its shapes in that order:

```{literalinclude} ../examples/blade_root.py
:start-after: "# [which_edge]"
:end-before: "# [/which_edge]"
:dedent: 4
```

The refusal names the first corner refused only: round all the sharp edges of the root at once,
as below, rather than one per refusal. The other refusals of a corner, all saying what failed,
are rarer: a sharp edge leaning by a few millionths of a radian (*its normal reversed at its
point nearest that edge*), or leaning away from the corner by 1e-5 to 5e-3 rad in some directions
(*cannot be approximated*); [the limits](../limits.md) give their ranges. A corner within 0.08 degree of flat
is rolled round as any other, or its fillets join as a chain, their kink that of the corner.

**Rounding the corners first.** To fillet the root at a radius where its corners are refused,
fillet the edges of the blade along its span first, under half its thickness: the root is then a
loop of edges joined tangentially, filleted at once. Here, rounded from 0.03 mm to 0.55 mm, the root
is built at 2 mm. Rounded at 0.02 mm, the root is refused (*blended edges meeting at a vertex but
not tangentially*); rounded at 0.59 mm, for a half thickness of 0.6 mm, the flat left between the
roundings is 0.02 mm wide and the root is refused (*the contacts do not bound a band of a face
along its blended edges*):

```{literalinclude} ../examples/blade_root.py
:start-after: "# [corners_first]"
:end-before: "# [/corners_first]"
:dedent: 4
```

```{image} ../images/fi_blade_root_corners.png
:alt: The foot of a blade of rectangular section whose four edges along its span are rounded first, then its root filleted at 2 mm, the fillet in eight faces
```

**A leading edge narrower than the ball.** The root of a rotor blade round its leading edge, read
from the test suite, has its leading edge 0.57 mm along the hub and 0.09 mm in radius, between
sharp edges of 9.4 and 12.3 degrees to the sides. At 0.5 mm and over, the ball is wider than that
face and rolls round it: the fillet of the leading edge is built at 0.5 and 1 mm, a face round
each sharp edge joining it to the fillets of the sides. It is refused at 2 mm, the piece being 6
mm across: the contact on the hub of the fillet of a side runs off the hub (*a contact runs off
its face*, `too_large`), the model unchanged:

```{literalinclude} ../examples/blade_root.py
:start-after: "# [narrow_nose]"
:end-before: "# [/narrow_nose]"
:dedent: 4
```

```{image} ../images/fi_blade_root_narrow.png
:alt: The root of a rotor blade round its narrow leading edge, filleted at 1 mm and seen from the fluid ahead of it: the hub and the blade grey, the fillet blue rolling round the leading edge, thin faces round the two sharp edges joining it to the fillets of the sides
```

Where the contact of a fillet runs off its face, `fillet` tries the edge once more, with the
surfaces of its faces continued as far as the reach of the ball measured on them, short of where
their normal turns back, and the centre line chosen nearest the balls solved across the edge. A
fillet built that way is checked as any other; refused again, the refusal is the first one.

## Pockets swallowed by a fillet

The script
[`pockets.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/pockets.py)
checks the results of this section.

A fillet can pass under a small face next to its edge without touching it. The two faces of the
edge meet again past the small face, along another edge between the same two faces. The small
faces, and the edges and vertices between them, form a **pocket**. Inside the radius, the result
CATIA and SolidWorks give is the fillet of the solid without the pocket: the pocket disappears and
the fillet runs from one edge to the other. `fillet`, with a radius or a law, does the same.

A cylinder of radius 1 and height 2 is cut above the plane through (0, 0, 1.5) tilted by 30°
about y (`tilted_cut` in the script). That plane also cuts the top, for x < −cos 30°: a sliver of
the top remains between the cut face and the circle of the top. The rim of the cut face is two
elliptic arcs and a segment, which meet at real corners of 34°.

```{literalinclude} ../examples/pockets.py
:start-after: "# [rim]"
:end-before: "# [/rim]"
:dedent: 4
```

At a radius of 0.14 the fillet of the arcs passes under the sliver. The sliver, the segment and
the arc of the top circle between them are swallowed. The result has the volume of the fillet of
the cylinder of height 3 cut by the same plane, whose rim is one closed edge: the two agree
within 1e-6. The fillet comes in three faces, one per edge of the chain (on the right below).

```{image} ../images/po_tilted_rim.png
:alt: Three cut cylinders, seen from the side of the sliver - as cut, the sliver of the top in green; filleted at 0.03, three small fillets meeting the sliver at mitres; filleted at 0.14, the sliver gone, the fillet in three faces round the whole ellipse
```

A swallowed edge needs not be given. The two arcs alone give the same solid, and a point of a
radius law on a swallowed edge has no effect:

```{literalinclude} ../examples/pockets.py
:start-after: "# [arcs]"
:end-before: "# [/arcs]"
:dedent: 4
```

The radius decides between three cases:

| Radius on the cut cylinder | Result |
|---|---|
| up to 0.03 | the fillet touches the sliver: three fillets, mitres at the corners (in the middle above) |
| 0.04 to 0.105 | the ball cuts the sliver without swallowing it: it rolls over the segment, from one pair of faces to another (an *overflow*), refused |
| from 0.108 | the ball passes under the sliver: swallowed |

The ball clears the top from r = 0.1057 (design note `brep_swallowed_faces.md` § 1.2). An
overflow is refused under its own message:

```{literalinclude} ../examples/pockets.py
:start-after: "# [regimes]"
:end-before: "# [/regimes]"
:dedent: 4
```

A shallow flat at 45° across the middle of a vertical edge of a box splits that edge in two
(`notched_box`). The flat lies 0.1 from the edge along the bisector, within the fillet of radius
0.5, which reaches $r(\sqrt{2} - 1) \approx 0.21$ from the edge. The fillet of the two pieces
swallows the flat and its two triangles:

```{literalinclude} ../examples/pockets.py
:start-after: "# [flat]"
:end-before: "# [/flat]"
:dedent: 4
```

The result has the volume of the filleted box within 1e-9, with two more faces: three faces of
fillet (the two pieces and the bridge between them) for one. The model gains the result only.
A flat 0.3 deep meets a fillet of 0.5: it is refused as an overflow. A fillet of 0.2 stays clear
of the flat and ends on its floor and its ceiling.

```{image} ../images/po_flat.png
:alt: Left, a box with a small flat across the middle of a vertical edge; right, the same box after the fillet of the two pieces of that edge, a rounded edge in three faces and no flat
```

A concave edge works the same way. A bump in the inner corner of an L, within the fillet of the
inner edge, is swallowed: the fillet adds material, and the result is the fillet of the L without
the bump within 1e-9.

```{image} ../images/po_concave.png
:alt: Left, an L-shaped block with a small bump in its inner vertical corner; right, the inner corner filleted in three faces, the bump gone
```

`fillet` fills the pocket on a copy of the solid, fillets the chain through the edge that fills
it, and keeps the result only if nothing of the pocket is left outside the material taken off
(or inside the material added). Otherwise it fillets the solid as it is; if that is refused too,
the refusal is the overflow. [Pockets](../architecture/fillets.md#pockets) gives the
steps.

Not swallowed yet: a pocket under a chamfer (the second pull request of the design); a pocket
crossed by the seam of one of the two faces; a pocket bounded by the two ends of a single edge.
An overflow is refused, where SolidWorks keeps the edge or the surface (*overflow type*) and CATIA
lets the user pick the edges to keep: below the target.

## Conic sections and constant chord

The script
[`conics.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/conics.py)
checks the results of this section.

`FilletOptions.section` takes the section of the fillets, a `BlendSection`:

| `BlendSection` | Section |
|---|---|
| `circular()` | the arc of circle (the default) |
| `conic(rho)` | the conic of parameter `rho`, within ]0, 1[, tangent to the faces at the contacts of the arc |
| `conic(law)` | `rho` following a `BlendLaw` along the edges |
| `g2()` | the quartic of continuous curvature ([below](#fillets-of-continuous-curvature-g2)) |

A conic section keeps the contacts of the fillet of radius r and its corner S, where the
tangents to the faces meet. It changes the weight of S: the arc is the rational quadratic of
poles P₁, S, P₂ ([Rational curves](../../geometry/concepts/rational.md)), the conic gives S the
weight ρ / (1 − ρ) (*The NURBS Book* § 7.5). ρ = 0.5 is a
parabola; ρ below that of the arc (0.4142 at a right angle) an ellipse, hollower; above it a
hyperbola, fuller, closer to the sharp edge. CATIA and SolidWorks call it the *conic parameter*
or *Conic Rho*.

```{literalinclude} ../examples/conics.py
:start-after: "# [conic]"
:end-before: "# [/conic]"
:dedent: 4
```

The material taken off is the area between the conic and the edge times the length of the edge,
within 1e-9 (the area computed in the script by the formula of Green on the rational form).
ρ = 0.4142 gives the volume of the arc. The sections below, the faces of the box in black: ρ = 0.3,
the arc, 0.5 and 0.7, all between the same contacts.

```{image} ../images/cn_sections.png
:alt: The sections of four fillets of radius 0.3 across a right-angled edge, all from the same contacts - rho 0.3 the hollowest, the arc of circle, the parabola rho 0.5, and rho 0.7 the closest to the sharp corner
```

```{image} ../images/cn_box.png
:alt: A box seen from the front, its two top edges filleted at r = 0.3 with conic sections, rho 0.3 on the left (hollow), rho 0.7 on the right (full)
```

The surface is an exact extrusion of degree (2, 1) along a straight centre line, with ρ
constant; elsewhere, the B-spline through the exact conics at stations, as for the arcs:

```{literalinclude} ../examples/conics.py
:start-after: "# [conic_geometry]"
:end-before: "# [/conic_geometry]"
:dedent: 4
```

`circular` is false. At a corner, conic fillets meet in a vertex blend, never a sphere; along a
chain of tangent edges they join.

ρ can follow a `BlendLaw` along the edges (`BlendPoint(edge, at, value)`, `at` the fraction of the
length of the edge), smooth or linear. Where a linear law of ρ kinks, the surface folds: the
sections are the same on both sides, but sweep differently past it. A fillet of constant radius
is then cut there into pieces that share their section, one face each:

```{literalinclude} ../examples/conics.py
:start-after: "# [rho_law]"
:end-before: "# [/rho_law]"
:dedent: 4
```

```{image} ../images/cn_ridge.png
:alt: The end of a box whose top edge is filleted at r = 0.3 with rho rising from 0.3 at the ends to 0.7 in the middle, in two faces that meet at the middle of the edge
```

This fillet takes off the volume of the linear law from 0.3 to 0.7 within 1e-5: both laws take
the same values of ρ as often. With a radius law (or a constant chord), a kinked law of ρ is
refused.

`fillet_chordal(model, solid, edges, chord)` keeps the contacts `chord` apart along the whole
edge; the radius follows the angle of the faces, c / (2 sin(φ/2)) between planes whose normals
make the angle φ. CATIA calls it a *chordal fillet*. On a prism whose vertical edges have angles of
90° and 135°, the fillets all have the same width:

```{literalinclude} ../examples/conics.py
:start-after: "# [chordal]"
:end-before: "# [/chordal]"
:dedent: 4
```

```{image} ../images/cn_chordal.png
:alt: A prism on a pentagon seen from above, its five vertical edges filleted at a chord of 0.3, the fillets of the right angles narrower in radius, those of the 135 degree angles wider in radius, all of the same width
```

Along a curved edge the radius varies. On the rim of the cylinder cut by a tilted plane (the
cylinder of height 3 of [Pockets swallowed by a fillet](#pockets-swallowed-by-a-fillet)), the
faces meet at angles that change along the ellipse: at a chord of 0.2 the radius goes from 0.1155
to 0.2, the chord held within 1e-6.

```{literalinclude} ../examples/conics.py
:start-after: "# [chordal_rim]"
:end-before: "# [/chordal_rim]"
:dedent: 4
```

```{image} ../images/cn_rim.png
:alt: Left, a cylinder cut by a plane tilted by 30 degrees; right, the same cylinder with the elliptic rim of its cut face filleted at a constant chord of 0.2
```

`fillet_chordal_geometry(model, solid, edge, chord)` returns its `EdgeBlend`. The radius is
found station by station: a secant on r, the ball placed on both faces by Gauss-Newton, the
balls marched from the middle of the edge; the fillet is then that of the radius law r(t), with
the section of the options (a conic too). Between two planes the radius is constant and the
fillet is the `CylindricalSurface` of radius c/(2 sin(φ/2)), exact (`exact` true, `variable`
false), its contact curves parametrized as those of the fillet of constant radius.

Refused: ρ out of ]0, 1[ (`invalid_bounds`); a conic section on a radius law that kinks, in an
edge or at a vertex of a chain, and a kinked law of ρ with a radius law
(`non_generic_configuration`):

```{literalinclude} ../examples/conics.py
:start-after: "# [conic_refused]"
:end-before: "# [/conic_refused]"
:dedent: 4
```

Also refused: an arc of more than 170° (faces nearly tangent), and a ball of the chord that does
not rest on both faces. OpenCascade has neither conic sections nor a constant chord.

## Fillets of continuous curvature (G2)

The script
[`g2.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/g2.py)
checks the results of this section. `FilletOptions.section` and `BlendSection` are those of
[Conic sections and constant chord](#conic-sections-and-constant-chord).

The section of a fillet of radius r is an arc of circle. Its curvature jumps from that of the
faces to 1/r at the contacts, and the reflections on the part break there. A **G2** section is
tangent to the faces and has their curvature across at its contacts: the curvature runs on
without a jump. SolidWorks calls it *curvature continuous*, CATIA a G2 section.

The G2 section of gbs is a quartic Bézier curve in the plane of the arc. Of the quartics that
meet the faces with their tangent and their curvature, it takes the smoothest, the one whose
curvature varies least along it. Its contacts are spread so that its middle lies as far from the
edge as that of the arc: the fillet keeps the *sag* of the radius r and is wider. This is rule C
of the design note of stage 7 (`brep_palier7_blend_sections.md` § 4.4). Across a right angle the
contacts lie at 1.305 r from the edge, and the curvature rises from 0 to 1.234/r in the middle.

`FilletOptions.section` takes `BlendSection.g2()`. The other arguments of `fillet` are the same:

```{literalinclude} ../examples/g2.py
:start-after: "# [g2]"
:end-before: "# [/g2]"
:dedent: 4
```

The G2 fillet takes off 0.232084 r² per unit of length, against 1 − π/4 = 0.2146 r² for the arc:
the volumes agree within 1e-9. On the right below, the G2 fillet of the same box; on the left, the
arc.

```{image} ../images/g2_box.png
:alt: A box seen from the front, its two top edges filleted at r = 0.3, the arc of circle on the left, the G2 quartic on the right, wider and flatter at its contacts
```

`fillet_geometry` returns the surface. Along a straight edge between two planes, it is an exact
extrusion of degree 4 across and 1 along:

```{literalinclude} ../examples/g2.py
:start-after: "# [g2_geometry]"
:end-before: "# [/g2_geometry]"
:dedent: 4
```

(`curvature` in the script evaluates the curvature of the iso-v curve of the surface from its
derivatives; for a curve, see [Tangent, normal, curvature](../../geometry/guide/09_analysis.md#tangent-normal-curvature).) `circular` is false: a G2 fillet is never a cylinder or a torus. The curvature combs
of the two sections show the difference. Each tooth lies along the normal, with a length that
follows the curvature. The comb of the arc (left) jumps from 0 to 1/r at the contacts; that of the
G2 section (right) starts from 0 and peaks in the middle.

```{image} ../images/g2_combs.png
:alt: The sections of the two fillets across the edge, the faces of the box in black; left, the arc with a comb of constant height that starts abruptly at the contacts; right, the G2 quartic, wider, with a comb that grows from zero at the contacts to a peak in the middle
```

Elsewhere the surface is a B-spline of degree 4 across, through the exact G2 sections at stations
along the edge, as for the arcs (see [Inspecting a blend](#inspecting-a-blend)). A G2 section
works with everything a fillet of circle does: a radius law, chains of tangent edges, pockets, a
blade on its hub. At a corner, the three G2 fillets meet in a vertex blend, never in a sphere:

```{literalinclude} ../examples/g2.py
:start-after: "# [g2_corner]"
:end-before: "# [/g2_corner]"
:dedent: 4
```

```{image} ../images/g2_corner.png
:alt: The corner of a cube with its three edges filleted with G2 sections at r = 0.2, and a vertex blend at the corner
```

A smooth radius law, or a linear one along an edge, takes the G2 section at each ball:

```{literalinclude} ../examples/g2.py
:start-after: "# [g2_law]"
:end-before: "# [/g2_law]"
:dedent: 4
```

A law that kinks is refused, before any surface is built:

```{literalinclude} ../examples/g2.py
:start-after: "# [g2_refused]"
:end-before: "# [/g2_refused]"
:dedent: 4
```

Also refused (`non_generic_configuration`): a constant chord with a G2 section
(`fillet_chordal`); at a vertex of a chain where the radius law changes its
slope, G2 fillets that do not join; an arc of more than 170° (faces nearly tangent).

On a B-spline face, the curvature of the face kinks where a contact crosses a knot below C3, or
the seam of a face closed without being periodic. The G2 section follows the face: the fillet
has a crease there, of 4e-5 rad at the root of the blade of the gallery. The vertex blends between
G2 fillets are tangent (G1) only, as all vertex blends: below the target, CATIA offers curvature
continuity there.

## Fillets between two faces

The script
[`face_blends.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/face_blends.py)
checks the results of this section.

`fillet_faces(model, solid, faces1, faces2, radius, options)` rounds two faces that share no
edge, as the face-face fillet of CATIA and the face fillet of SolidWorks. The faces between them,
the **strip**, are swallowed: a chamfer, a step, the flat floor of a groove. Each side is a face,
or faces joined tangentially (the flank of a stadium-shaped boss). The fillet is the one of the
edge where the two sides would meet if they were continued over the strip. It takes matter off
where that edge is convex, and adds matter where it is concave (it fills a groove or the chamfer
at the foot of a boss). The solid given is left as it was.

A box edge is chamfered at 0.1, then the top and the side are filleted at 0.3 over the chamfer:
the result is the box with that edge filleted, as if the chamfer had never been there.

```{literalinclude} ../examples/face_blends.py
:start-after: "# [face_fillet]"
:end-before: "# [/face_fillet]"
:dedent: 4
```

`face_where` is a helper of the script: the face whose vertices all pass a test. Here the top
face is the one at z = 1, and the side is the one at x = 2.

```{image} ../images/fb_box.png
:alt: Left, a box whose top edge at the right is chamfered; right, the same box after the fillet between its top and its right side over the chamfer, a quarter cylinder in place of the chamfer
```

At the foot of a boss the edge is concave: the fillet between the plate and the wall of the
cylinder fills the chamfer, and is a torus, the same as the fillet of the foot before the chamfer
(within 1e-8 in volume, at 0.12, 0.15 and 0.2).

```{literalinclude} ../examples/face_blends.py
:start-after: "# [face_fillet_boss]"
:end-before: "# [/face_fillet_boss]"
:dedent: 4
```

```{image} ../images/fb_boss.png
:alt: Left, a cylindrical boss on a plate, its foot chamfered; right, the same boss filleted between the plate and its wall, a torus round the foot in place of the chamfer
```

The arc of the fillet must cover the strip: a fillet that would cross a face of the strip spills
over it, and is refused. Over a chamfer of width d on a right angle the arc of radius r passes
r (√2 − 1) from the corner and the chamfer d / √2, so r must reach d / (2 − √2) ≈ 1.707 d: 0.17071
here. At 0.17 it is refused, at 0.171 accepted. The figure shows the arcs of 0.13 (blue, across
the chamfer, in grey), of that limit (orange, touching it) and of 0.3 (green).

```{image} ../images/fb_sections.png
:alt: The corner of the box in section, its chamfer in grey; three arcs tangent to the top and the side, of radius 0.13 crossing the chamfer, of radius 0.1707 touching it, of radius 0.3 inside
```

Two faces that already share edges get the fillet of those edges, if every face of both sides
shares an edge with the other side and no strip separates them elsewhere:

```{literalinclude} ../examples/face_blends.py
:start-after: "# [face_fillet_neighbours]"
:end-before: "# [/face_fillet_neighbours]"
:dedent: 4
```

Refused, the model left as it was:

```{literalinclude} ../examples/face_blends.py
:start-after: "# [face_fillet_refused]"
:end-before: "# [/face_fillet_refused]"
:dedent: 4
```

- `non_generic_configuration`:
  - a fillet that spills over the strip;
  - faces that do not meet once continued, such as parallel faces (a
    [full round fillet](#full-round-fillets) instead) or two ribs on a plate that no
    strip joins;
  - faces that meet, once continued, on the far side of the strip: the flanks of a rib in
    undercut, which meet below the rib and not above its top (see below); a strip
    that lies in part beyond the sides continued to their sharp edge (a bump past them);
  - a strip that runs round the rest of the solid, as when a chamfer ends on another chamfer: no
    end face touches both sides;
  - faces that share edges in places only, with a strip between them elsewhere (an edge
    chamfered along part of its length), when the strip is not next to those edges; a strip
    next to them is swallowed (see [below](#which-faces-a-face-fillet-swallows)). Strips on
    both sides of a common edge are refused too.
- `invalid_id`: a side without faces, a dead face, a face of another solid, a face on both sides,
  the faces of a side not joined tangentially: their normals along their common edge neither
  within `angular_tol` nor within 1e-6 of each other on their cosine, as the edges of a chain
  in `fillet`.

The flanks of a rib show which strip can be swallowed. With a draft of 10°, the flanks
continued meet above the top: `fillet_faces` swallows the top, for a radius larger than that of
the [full round fillet](#full-round-fillets), which is the limit where the arc touches the top.
In undercut (the rib wider at its top), they meet below the rib, inside the plate, on the far
side of the top: there is no fillet between them over the top.

```{literalinclude} ../examples/face_blends.py
:start-after: "# [face_fillet_far_side]"
:end-before: "# [/face_fillet_far_side]"
:dedent: 4
```

It is refused (`non_generic_configuration`), with a message that names the full round fillet: a
strip must lie under the sharp edge of the sides continued, in the volume the fillet takes off
or adds. Of several candidate strips, the refusal returned is that of the one that went
furthest.

The search of the strip, the copy closed over it and the check are in
[the architecture](../architecture/fillets.md#fillets-between-two-faces).

## Which faces a face fillet swallows

The script
[`partial_strips.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/partial_strips.py)
checks the results of this section.

`fillet_faces` swallows the **strip**: the faces between the two sides, crossed from one side
to the other without going through either. Two kinds of faces touch both sides:

- an **end face** touches both sides away from any edge they share, as the end of a box (the
  chamfered box [above](#fillets-between-two-faces)): it is kept, continued to meet the fillet,
  and cuts it;
- a face **under the common edge**: where the sides already meet along an edge e, a face G is
  swallowed when (1) G belongs to neither side, (2) G touches both sides, and (3) its edges with
  them end on a vertex of e. A face tapering to a point on e, the triangle closing a chamfer
  stopped on e, a chamfer in the middle of e.

The common edge and its continuation under the strip become one edge, so the fillet is in one
piece: one cylinder or one torus, the same as the fillet of the sharp edge. A U channel whose
corner between its wall (y = −0.6) and its floor (z = 0) holds a face 0.12 wide at x = 0,
tapering to a point on the corner at x = 1 (`with_tapered_face` in the script):

```{literalinclude} ../examples/partial_strips.py
:start-after: "# [tapered]"
:end-before: "# [/tapered]"
:dedent: 4
```

```{image} ../images/ps_tapered.png
:alt: Left, a U channel with a triangular face in the corner between the far wall and the floor, wide at the front and tapering to a point half way; right, the same channel filleted between the wall and the floor, one quarter cylinder along the whole corner
```

A chamfer stopped half way, closed by a triangular end, and a chamfer in the middle of the
corner, between two common edges, give the same solid:

```{literalinclude} ../examples/partial_strips.py
:start-after: "# [stopped]"
:end-before: "# [/stopped]"
:dedent: 4
```

```{image} ../images/ps_stopped.png
:alt: Left, the U channel with a chamfer in its corner from the front to half way, closed by a triangle; right, the channel filleted along the whole corner
```

```{image} ../images/ps_middle.png
:alt: Left, the U channel with a short chamfer in the middle of its corner; right, the channel filleted along the whole corner
```

A strip can also leave the common edge and come back to it. The foot of a boss chamfered over
half a turn only, filleted between the plate and the wall of the boss, gives one torus round
the foot, the fillet of the foot without the chamfer, whether the chamfer covers the seam of the
cylinder or not (checked by the script, without a figure).

The strip must fit under the fillet, or the fillet spills over it and is refused, the model
left as it was. In the corner of the U, a right angle, the arc of radius r passes r (√2 − 1)
from the corner; the face 0.12 wide is 0.12 / √2 from it, so r must reach
0.12 / (√2 (√2 − 1)) ≈ 1.707 × 0.12 = 0.205. At 0.2 it is refused, at 0.21 accepted:

```{literalinclude} ../examples/partial_strips.py
:start-after: "# [spills]"
:end-before: "# [/spills]"
:dedent: 4
```

The figure shows the end of the U in section, on the left, and the framed window enlarged, on
the right: the arcs of 0.2 (blue), of the limit (orange) and of 0.3 (green), the face in grey.
So close to the limit, the arc of 0.2 cuts into the face by 0.002 only, over 0.057 of its width;
the arc of the limit touches it.

```{image} ../images/ps_section.png
:alt: Left, the corner of the U in section at its open end, the wall and the floor in black, the face in the corner in grey, three arcs tangent to the wall and the floor, of radius 0.2, of the limit 0.205 and of 0.3, a window framed round the face; right, that window enlarged, where the arc of 0.2 crosses the face twice, the arc of the limit touches it and the arc of 0.3 passes beyond it
```

`fillet` of an edge does not cross a strip. The sharp part of the corner of the U, filleted as
an edge, is refused at the end of that edge, and the message says what to use:

```{literalinclude} ../examples/partial_strips.py
:start-after: "# [edge_refused]"
:end-before: "# [/edge_refused]"
:dedent: 4
```

The radius can follow a law, `fillet_faces(model, solid, faces1, faces2, law, options)`. A point
of a law can be given by position: `BlendPoint.at_point(point, value)`, the point placed on the
nearest point of the fillet's edge, here the merged edge of the U, where an (edge, fraction)
would have no meaning. A smooth law from 0.3 at the open end to 0.5 at the far end, the same
solid as that law on the sharp edge:

```{literalinclude} ../examples/partial_strips.py
:start-after: "# [law_by_position]"
:end-before: "# [/law_by_position]"
:dedent: 4
```

```{image} ../images/ps_law.png
:alt: Left, the U channel with the tapered face; right, the channel filleted along its corner with a radius growing from 0.3 at the front to 0.5 at the back
```

A law of a single point given by position is the constant law of its value, for `fillet` and
`fillet_geometry` of an edge as for `fillet_faces`. A point farther than max(10 r, the size of
the edge) from every edge, or two points with different values at the same place, are refused
(`invalid_bounds`).

The sections of stage 7 pass through the options (`FilletOptions.section`), and
`fillet_faces_chordal(model, solid, faces1, faces2, chord, options)` keeps a constant chord. Its
geometry is that of [`fillet_chordal`](#conic-sections-and-constant-chord) on the merged edge:
between the wall and the floor of the U, two planes at a right angle, a chord of 0.3 √2 gives
the cylinder of radius 0.3, the solid of `fillet_faces` at 0.3.

```{literalinclude} ../examples/partial_strips.py
:start-after: "# [chordal]"
:end-before: "# [/chordal]"
:dedent: 4
```

## Full round fillets

The script
[`full_round.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/full_round.py)
checks the results of this section.

`fillet_full_round(model, solid, faces1, middle, faces2, options)` replaces the face `middle` by
the fillet tangent to it and to the faces on both sides of it, as the tritangent fillet of CATIA
and the full round fillet of SolidWorks. **No radius is given**: it is that of the ball that
touches the three faces, and it follows them along the middle face. The middle face disappears,
the sides are cut along the contacts of the ball, and the faces at the ends of the middle face
are cut by the fillet. The solid given is left as it is. `faces1`, `middle` and `faces2` are lists:
one face each in the examples below, several faces joined tangentially in
[Sets of faces](#sets-of-faces).

The top of a rib 0.4 wide, between its flanks: a cylinder of radius 0.2, half the width, on an
arc of 180°. `full_round_geometry(model, solid, face1, middle, face2, options)` returns the
geometry alone, an `EdgeBlend` as [`fillet_geometry`](#inspecting-a-blend), on the parameter of
the edge between `middle` and `face1`; the radius at t is the distance from the centre line
(`spine`) to a contact.

```{literalinclude} ../examples/full_round.py
:start-after: "# [rib]"
:end-before: "# [/rib]"
:dedent: 4
```

```{image} ../images/fr_rib.png
:alt: Left, a rib with a flat top standing on a plate; right, the same rib with its top replaced by a half cylinder tangent to both flanks
```

With a draft α (the flanks leaning, the foot of the rib wider than its top for α > 0), the
radius is (w/2) cos α / (1 − sin α) and the arc covers 180° − 2α: more than half the width for
a positive draft, less, on more than a half turn, for a negative one. The surface stays a
cylinder.

```{literalinclude} ../examples/full_round.py
:start-after: "# [draft]"
:end-before: "# [/draft]"
:dedent: 4
```

```{image} ../images/fr_section.png
:alt: Three sections of a rib 0.4 wide at its top, with drafts of minus 10, 0 and 10 degrees; in each, the circle tangent to the top and to both flanks, its arc between the contacts on the flanks drawn in orange, of radius 0.1678, 0.2 and 0.2384
```

The middle face may be **concave** with its sides: the floor of a groove, where the fillet adds
matter. A middle face convex along one side and concave along the other is refused.

```{literalinclude} ../examples/full_round.py
:start-after: "# [groove]"
:end-before: "# [/groove]"
:dedent: 4
```

```{image} ../images/fr_groove.png
:alt: Left, a U channel with a flat floor; right, the same channel with its floor replaced by a half cylinder tangent to both walls
```

Where the middle face narrows, the radius varies. Between three planes that meet at a point,
the fillet is an exact cone with its apex there, the radius in proportion to the distance to the
apex. A rib whose top goes from 0.6 to 0.2 over a length of 2:

```{literalinclude} ../examples/full_round.py
:start-after: "# [narrowing]"
:end-before: "# [/narrowing]"
:dedent: 4
```

```{image} ../images/fr_narrowing.png
:alt: Left, a block narrowing along its length, with a flat top; right, the same block with its top replaced by a cone tangent to both sides, wide at the near end and narrow at the far end
```

**Round a loop.** The middle face may go all the way round, with no face at its ends: its two
edges with the sides are closed. The rim of a disc, between its bottom and its top, becomes half a
torus, exact; the result is the same whichever side is given first:

```{literalinclude} ../examples/full_round.py
:start-after: "# [disc]"
:end-before: "# [/disc]"
:dedent: 4
```

```{image} ../images/fr_disc.png
:alt: Left, a disc with a flat rim; right, the same disc with its rim replaced by half a torus tangent to the bottom and the top
```

The middle face may be a ring of two wires, the end of a tube between its outer and inner walls,
or concave, the floor of a groove round a shaft, where the fillet adds matter:

```{literalinclude} ../examples/full_round.py
:start-after: "# [tube]"
:end-before: "# [/tube]"
:dedent: 4
```

```{image} ../images/fr_tube.png
:alt: Left, a tube with a flat end; right, the same tube with its end replaced by half a torus tangent to the outer and the inner walls
```

```{literalinclude} ../examples/full_round.py
:start-after: "# [shaft]"
:end-before: "# [/shaft]"
:dedent: 4
```

```{image} ../images/fr_shaft.png
:alt: Left, a shaft with a square groove round it; right, the same shaft with the floor of the groove replaced by half a torus tangent to both walls
```

The edge of a thin fin, whose middle face is the closed B-spline face round a blade profile, is
filleted round its loop the same way.

**Seams at different places.** The loop starts at the vertex of the guide, or where the contact of
the first side crosses its seam. The seams of the two sides need not be aligned: in a file read
from another system, the walls of a tube often have their seams turned from one another. The seam
of the second side is then moved, on the copy, to where the loop starts: a cylinder, a cone, a
sphere or a torus is put on another turn of its box, a closed B-spline is split at the new seam and
joined the other way round, both exactly. The fillet is the same as with aligned seams, and so is
the result: here the seam of the inner wall is a quarter of a turn from that of the outer wall
(the seams in red on the left).

```{literalinclude} ../examples/full_round.py
:start-after: "# [seams]"
:end-before: "# [/seams]"
:dedent: 4
```

```{image} ../images/fr_seams.png
:alt: Left, a tube seen from above its end, the seam of its outer wall in red on the right and the seam of its inner wall in red at the back; middle, the same tube with its end replaced by half a torus, the seams of both walls now at the same place; right, the same with a small blind hole in the outer wall
```

The side whose seam moves must be a band: its edge with the middle face and one other closed edge,
nothing else. The outer wall with a hole in it is not, so it must not be the second side. The
message says which side to give first, or to align the seams when neither side is a band; the
error names the side at fault in `shapes`:

```{literalinclude} ../examples/full_round.py
:start-after: "# [not_band]"
:end-before: "# [/not_band]"
:dedent: 4
```

The inner seam moved, the outer wall keeps its hole and its seam (right, above): the volume is
that of the tube of the previous example less the hole, within 1e-9. With aligned seams nothing
moves, and the wall with a hole may be either side. `full_round_geometry` does not move seams: it
refuses sides whose seams the contacts cross at different places, saying to align them; build the
fillet with `fillet_full_round`, or inspect it on a copy whose seams are aligned.

**Exact surfaces.** Whatever the faces, the centres and the radii of the balls are read at 17
stations: on a line with a constant radius, the fillet is a cylinder; on a line with a radius
linear along it, a cone; on a circle with a constant radius, a torus. The primitive is kept only
if the arcs, the contacts and the line of the centres lie on it within the tolerances, checked
at 129 and 257 points. The top of a rib curved on an arc of radius 2 is an exact torus:

```{literalinclude} ../examples/full_round.py
:start-after: "# [curved_rib]"
:end-before: "# [/curved_rib]"
:dedent: 4
```

```{image} ../images/fr_curved_rib.png
:alt: Left, a rib curved on a third of a circle, with a flat top; right, the same rib with its top replaced by a quarter of a torus tangent to both flanks
```

Otherwise the surface is a rational B-spline through the sections, within `approx_tol` and
`angular_tol` as a [variable fillet](#radius-laws): the blunt trailing edge of a blade between
its B-spline sides. Along a guide that is only tangent continuous (a line then an arc), the skin
creases where the curvature jumps, and there only. The face of the
trailing edge of this blade is 0.08 wide at the root and 0.044 at the tip; the radius goes from
0.044 to 0.024, a little more than half the width since the sides close in toward the trailing
edge.

```{literalinclude} ../examples/full_round.py
:start-after: "# [blade]"
:end-before: "# [/blade]"
:dedent: 4
```

```{image} ../images/fr_blade.png
:alt: Left, a blade seen from behind its trailing edge and below its root, the trailing edge a flat narrow face; right, the same blade with the trailing edge rounded between its two sides
```

```{image} ../images/fr_blade_radius.png
:alt: Plot against the height along the blade, from 0 to 1.5: the radius of the full round falling smoothly from 0.044 to 0.024, and under it half the width of the face of the trailing edge, from 0.04 to 0.022
```

**The same face on both sides.** A blade lofted through open sections has one face for both
sides, which meets the face of the trailing edge along two edges. Give it twice: it is cut
between those two edges on a copy, filleted, and merged again, so the result has the faces of
the solid given.

```{literalinclude} ../examples/full_round.py
:start-after: "# [one_face]"
:end-before: "# [/one_face]"
:dedent: 4
```

**Ends.** The face at each end of the middle face cuts the fillet, square or oblique (up to 88°
from the square end in the tests), and the result does not depend on which side is given first
(an end face tangent to both sides is a [rounded end](#rounded-ends)):

```{literalinclude} ../examples/full_round.py
:start-after: "# [oblique]"
:end-before: "# [/oblique]"
:dedent: 4
```

```{image} ../images/fr_oblique.png
:alt: Left, a block whose near end is cut at 60 degrees, with a flat top; right, the same block with its top replaced by a half cylinder, the oblique end face cutting it along an arc of ellipse
```

A guide that kinks, its tangent turning at a knot of its curve (the flanks along a polyline), is
refused before any ball is looked for: no ball rolls round a kink. Round the kink first, or split
the middle face there:

```{literalinclude} ../examples/full_round.py
:start-after: "# [kinked]"
:end-before: "# [/kinked]"
:dedent: 4
```

Refused, the model left as it was:

```{literalinclude} ../examples/full_round.py
:start-after: "# [refused]"
:end-before: "# [/refused]"
:dedent: 4
```

- `non_generic_configuration`:
  - no ball touches the three faces, or the balls nest (a middle face that narrows faster than
    the ball moves): the message says to fillet the two edges of the middle face instead;
  - a face that bends along the guide more than the ball (the nose of a fin tighter than half its
    thickness, a corner of a side tighter than the ball): the line of the centres would fold back;
    the message gives the radius of curvature found and names the face;
  - a guide that kinks, as above;
  - round a loop whose sides have their seams at different places: a second side that is not a
    band between its edge with the middle face and one other closed edge, its seam a curve or a
    pcurve that cannot start elsewhere, a side neither a primitive nor a B-spline, or one that does
    not close over its box; the message says to give that side first when the other is a band, to
    align the seams otherwise; `full_round_geometry` refuses every such loop;
  - a contact off its face: a rib lower than the radius, as above;
  - an end face tangent to one side only, nearly tangent to both, or not
    touched by the last ball along a circle: see [Rounded ends](#rounded-ends);
  - a middle face too narrow at an end for the fillet to meet the end face;
  - a set of faces that stops inside a tangent chain, the faces of the middle meeting at a ridge,
    the same face on both sides with sets of faces: see [Sets of faces](#sets-of-faces);
  - shapes of the middle face not handled, in two ranks (see [Limits](#limits)): a middle face
    narrowing to a point (`fillet_faces` takes such a face), refused by
    nature; a middle face with a hole or meeting a side along several edges, refused for now, to
    be split first; a middle face ending on several faces, some tangent to a side, that are not
    one rounded end (a flat end with its upright edges rounded): see
    [Ends in several faces](#ends-in-several-faces);
  - the same face on both sides whose edges with the middle face are not isoparametric in one
    direction (within `tol` in space), whose cut would not cross its contour exactly twice, or
    that closes across a seam: the message says to split it (`split_face`) and to give each
    piece as a side.
- `invalid_bounds`: a conic or G2 section (the section is the arc of circle through the three
  contacts), setbacks.
- `invalid_id`: a side or the middle without a face, a face given both as a side and as the
  middle, a middle face without an edge with a side, the faces of a side not joined tangentially.

The volumes follow `FilletOptions.tol`: for the straight rib, 7e-10 from the closed form at the
default 1e-6, 5e-11 at 1e-7. The station of three faces, the section and the topology are in
[the architecture](../architecture/fillets.md#full-round-fillets).

### Rounded ends

A rib drawn as a stadium in a sketch ends on half cylinders tangent to its flanks; a keyway too.
There the end face is tangent to both sides, and no face cuts the fillet: the ball rolls up to the
end face and touches it. **The fillet ends on its last ball, and the face of the sphere of that
ball closes it**, a quarter of a sphere on a straight rib, as in CATIA and SolidWorks. Nothing
more is given: `fillet_full_round` finds the rounded end by itself, at either end or both.

The plate [−1, 3] × [−1, 1] × [0, 0.5] carries a stadium rib fused on it, 2 between the centres
of its ends, 0.5 wide and 1 high. Its top is replaced by a half cylinder of radius 0.25, and each
end by a quarter of a sphere of the same radius:

```{literalinclude} ../examples/full_round.py
:start-after: "# [stadium]"
:end-before: "# [/stadium]"
:dedent: 4
```

```{image} ../images/fr_stadium.png
:alt: Left, a plate carrying a stadium rib with a flat top; right, the same rib with its top replaced by a half cylinder and each rounded end closed by a quarter of a sphere
```

The solid has two faces more than the solid given: the two faces of the spheres. The top is gone,
each end face is cut along the circle where the last ball touches it, at the height of the
centres, and the flanks are cut along the contacts as before. The volume is that of the closed
form within 5e-8 (the volume integral is a few 1e-9 off on a plate made by a boolean): the rib
loses 2 r² (1 − π/4) along its straight part and π r³ / 6 at each end.

The ball is centred on the axis of the end face, where the contact on the first side crosses the
edge between the end face and that side. `full_round_geometry` gives the last balls in
`EdgeBlend.caps`, one `BlendCap` per rounded end (empty for the fillets of edges and for the
other ends):

| `BlendCap` | |
|---|---|
| `t` | the parameter of the last ball on the guide: the fillet ends on its section there |
| `face` | the end face (the first of several) |
| `sphere` | the sphere of the last ball, whose face closes the fillet |
| `arc` | the circle where the ball touches the end face, from the contact on the first side to the contact on the second |
| `on_face` | the pcurve of `arc` on the end face, on the same parameter |
| `deviation` | the largest distance of `arc` from the end face |
| `pieces` | the parts of `arc` on each face of the end in turn, each with its `face`, `arc`, `on_face` and `deviation` (one for an end of one face) |

The centre of the ball is `spine.value(t)` and its radius `sphere.radius()`:

```{literalinclude} ../examples/full_round.py
:start-after: "# [caps]"
:end-before: "# [/caps]"
:dedent: 4
```

```{image} ../images/fr_cap.png
:alt: A close view of the rounded end of the rib: the half cylinder of the fillet in blue ends on a half circle, the quarter of a sphere in orange closes it down to the circle where the ball touches the end face, drawn in red, and the end face in green is cut along that circle
```

The bottom of a keyway is filleted the same way, concave: material is added, a quarter of a
sphere at each end (13 faces, the volume of the closed form within 1e-7):

```{literalinclude} ../examples/full_round.py
:start-after: "# [keyway]"
:end-before: "# [/keyway]"
:dedent: 4
```

```{image} ../images/fr_keyway.png
:alt: Left, a block with a stadium keyway with a flat bottom; right, the same keyway with its bottom replaced by a half cylinder closed at each end by a quarter of a sphere
```

Any end face of revolution about the axis of the last ball does: a half cone at the end of a rib
of the same draft, a B-spline surface of revolution read from a file. The radius may vary up to
the end (the rounded tip of a rib that narrows), and the top may slope before it.

**Nearly tangent.** `angular_tol` decides which ends are rounded: the end face must be tangent to
both sides within it at their edges (the sine of the angle), and the ball tangent to the end face
along its circle within it. A file written by another system often has ends a little off: here
the arc of the end is 2.5e-11 too wide and meets the flanks at a sine of 1.4e-5 from tangent,
over the default 1e-5. Such an end is neither rounded nor free (the fillet would meet it at a
grazing angle). The refusal says so first, with the current `angular_tol`, and gives at once
what a rounded end there needs: `angular_tol` over the angle, and `tol` over the largest gap
between the circle of the ball and the end face when that gap is over `tol`. Raise both, and the
rounded end is built at the first try:

```{literalinclude} ../examples/full_round.py
:start-after: "# [nearly_tangent]"
:end-before: "# [/nearly_tangent]"
:dedent: 4
```

Raise them for that fillet only: `angular_tol` is also the tolerance of the normals of the
approximated fillets, and `tol` that of the result. An end face clearly off tangent (here an
arc 1e-4 of its radius too wide) is not a rounded end: the end face cuts the fillet as a square
end does.

**Refused**, the model left as it was, each message saying what to do:

- an end face tangent to one side only (rounded on one side, sharp on the other): fillet the
  edges of the middle face instead, at a radius under half its width;
- a rounded end the last ball does not touch along a circle: the message gives the largest gap
  (or the largest turn of the end face, as a sine) and the current `tol` (or `angular_tol`). Up to
  5 % of the radius of the ball (a sine of 0.05, about 3°, for the turn), the end is taken for a
  rounded end drawn loosely: the message says to raise the tolerance over that value, or to
  fillet the edges instead. Beyond, the end face is not of revolution about the axis of the ball
  (half an ellipse): the message says that a rounded end does not apply, and to fillet the edges;
- a rounded end not coaxial with the last ball (sides of different drafts, an end face askew):
  the message gives how far from its edge the contact on the second side meets the end face,
  with the same choice;
- a circle of contact that leaves the end face (the end face ends higher or lower than the
  ball there).

```{literalinclude} ../examples/full_round.py
:start-after: "# [one_side]"
:end-before: "# [/one_side]"
:dedent: 4
```

### Ends in several faces

An end of the middle may be in several faces: they are kept as they are, nothing is merged and
nothing is given for them. A rib 3 long, 0.8 wide and 1 high, flat at one end, its other end a
half cylinder imported in two quarters: the sides and the top are given as for one face, the
quarters are not part of any set. `full_round_sets` takes a face or a list of faces for each set, as
`full_round_geometry` does, and returns the sets to pass on, always as lists:

```{literalinclude} ../examples/full_round.py
:start-after: "# [rib_ends]"
:end-before: "# [/rib_ends]"
:dedent: 4
```


- **A rounded end in pieces** (an arc split by a vertex in the sketch, a half cylinder imported in
  quarters, a half cone in strips) is one rounded end: the circle where the last ball touches it is
  cut where it crosses the edges between its faces (`BlendCap.pieces`), one sphere closes the
  fillet.
- **Another end**, none of its faces tangent to a side, cuts the fillet by each face in turn: a
  flat end in several faces, a chamfered end, a prow, centred or not. Several edges of the end
  leaving the same vertex of the top are refused ("out of turn") where that vertex is in the
  middle of the top, where the ball touches it, or where the fillet meets them out of turn (a
  pyramid, a prow with several edges down from its point): fillet the edges of the middle. A flat
  end in a fan from a vertex off the middle is built.

The same rib, its flat end cut in two faces, chamfered, or ending in a prow off centre:

```{literalinclude} ../examples/full_round.py
:start-after: "# [other_ends]"
:end-before: "# [/other_ends]"
:dedent: 4
```

A prow and a half cylinder in two faces on one rib:

```{literalinclude} ../examples/full_round.py
:start-after: "# [split_end]"
:end-before: "# [/split_end]"
:dedent: 4
```

```{image} ../images/fr_ends_in_faces.png
:alt: At the back, a rib whose near end is a prow of two green faces and whose far end is a half cylinder in two orange faces; in front, the same rib with its top replaced by a full round fillet in blue, cut by each face of the prow, and closed at the far end by one piece of sphere in red
```

**A fillet of an edge whose contact lands on a vertex of the end.** The refusals above advise the
fillet of the edges of the middle. On an end in several faces, at a radius that puts the contact
on the top exactly on a vertex of the end (here half the width, on a flat end cut at its middle),
the fillet ends there, within `tol`: the end face is not narrower than the fillet. Past `tol`
the fillet is wider than the face at the end of its edge (`too_large`); two fillets whose contacts
land on the same vertex are refused (that is a full round: give the three faces to
`fillet_full_round`):

```{literalinclude} ../examples/full_round.py
:start-after: "# [end_vertex]"
:end-before: "# [/end_vertex]"
:dedent: 4
```

A flat end whose upright edges are rounded (faces tangent to the sides that are not one round) is
refused, the faces named: fillet the edges of the middle instead, under the radii of the faces
of the end. Its edges with the sides, with the rounded faces and with the flat end (and with a
rounded far end) are one chain of tangent edges: give them all (`brep.explore_edges` of the
middle face). The edges with the sides alone are refused as a chain blended in part:

```{literalinclude} ../examples/full_round.py
:start-after: "# [rounded_corners]"
:end-before: "# [/rounded_corners]"
:dedent: 4
```

The same advice, *fillet the edges of the middle*, holds for a flat end in a fan from the middle
of the top, a pyramid or a prow with several edges down from its point (refused "out of turn"; a
fan from a vertex off the middle is built). A piece of the end drawn between two points closer than the tolerance of
`make_prism` allows to tell from a segment becomes a plane, off tangent to the rest of the end: such
an end is refused, the message giving the `angular_tol` at which the end is one rounded end in pieces
(twice the turn of that plane from its neighbours, w / 2r for a piece w wide on an end of radius r);
with it, the fillet is built. Filleting the edges instead does not build there.

In C++, `fillet_full_round` asks `FilletOptions::stop` at the stop points of the fillet it builds
on its guide, not during the march of the balls ([the C++ chapter](12_cpp.md#a-full-round-with-rounded-ends)).

### Sets of faces

The script
[`full_round_sets.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/full_round_sets.py)
checks the results of this section.

A side or the middle is often more than one face: the flank of a wall bent in L is a plane, a
cylinder and a plane; the top of a rib can be cut in patches; a blade read from a file comes in
patches. **Each of `faces1`, `middle` and `faces2` may be a set of faces joined tangentially**, as
the face sets of the full round fillet of SolidWorks. The fillet follows the chain of edges between
the middle and the first side, open or round a loop, the faces holding the contacts of the ball
changing along it.

A wall 0.5 thick and 1 high, its two legs 2 long joined by a quarter of a ring between the radii
1 and 1.5; its flanks are given whole, its top is one face (in colour on the left, the inner flank
in blue, the top in orange, the outer flank in green):

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [l_wall]"
:end-before: "# [/l_wall]"
:dedent: 4
```

```{image} ../images/fr_l_wall.png
:alt: Left, a wall bent in L with a flat top, its inner flank in blue, its top in orange and its outer flank in green, each flank a plane, a quarter cylinder and a plane; right, the same wall with its top replaced by a half cylinder along each leg and half a torus round the bend
```

**The fillet is one face per piece of the chain** where the same faces hold the contacts: a half
cylinder of radius 0.25 along each leg and a quarter of a torus round the bend, of radii 1.25 and
0.25, all exact and joined tangentially. The volume taken off is the section 2 r² (1 − π/4) swept
along the middle line of the wall, 0.159972133404, within 5e-9 at the default `tol` and 2e-10 at
1e-7. Pieces whose fillets lie on one primitive are merged into one face (below, a top cut
obliquely); B-spline fillets are not.

The order of the faces within a set does not matter, nor which side comes first:

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [order]"
:end-before: "# [/order]"
:dedent: 4
```

**Each set must hold the whole tangent chain along the middle.** There is no option that adds
the faces joined tangentially to those given: a set that stops inside the chain is refused, and
the message names the faces to add, set by set. Here one plane of each flank is given:

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [incomplete]"
:end-before: "# [/incomplete]"
:dedent: 4
```

Added to their sets, they give the solid above. `full_round_sets` does it in one call (below,
[Completing the sets](#completing-the-sets)). `BRepError.shapes` holds all the faces to add in
one tuple, those of `faces1` first, then those of the middle, then those of `faces2`, in the
order of the message, whose form is stable: `add to faces1 FaceId(i), FaceId(j); and to middle
…; and to faces2 …`. Its `reason` is `partial_chain`. A contact running off a side given
in part away from the middle (a band of the flank along the top given alone) is refused as for one
face, the message naming the faces joined tangentially to that side to add. A face
of a set that is not joined tangentially to the others (the bottom of the wall given with a flank)
is refused as `invalid_id`, the face named in `shapes`.

**The ends of the chain** are those of a single middle face: an end face cuts the fillet, and an
end face tangent to both sides is a [rounded end](#rounded-ends). The same wall ending on a half
cylinder at y = 2: a quarter of a sphere closes the fillet, 13 faces, the volume taken off π r³ / 6
more, 0.168153364273, within the same tolerances (the end seen from beyond, below). The end face,
tangent to both flanks, is not part of a set: given with a side, it is refused, named, the message
saying to leave it out.

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [rounded_end]"
:end-before: "# [/rounded_end]"
:dedent: 4
```

```{image} ../images/fr_l_wall_rounded.png
:alt: Left, the wall bent in L ending on a half cylinder, its flanks and top in colour and the half cylinder in grey; right, the same wall with its top replaced by the full round, closed at the rounded end by a quarter of a sphere
```

**The breaks of the sets need not meet.** The blade of [Full round fillets](#full-round-fillets),
its suction side, its pressure side and the face of its trailing edge each cut at the middle of
their span, as read from a file in patches: the three cuts are at the same parameter, but the
contacts of the ball cross them at different stations along the trailing edge, 2.5e-3 and 1.3e-2
apart. The chain is cut wherever a contact passes to the next face of its set (found to the
precision of the stations, on which side of the edge crossed the contact is), and each piece is
the full round of three faces: five pieces here, five B-spline faces, not merged. The solid is the
blade uncut, filleted, within 2e-8 in volume (the approximation of the skins, `approx_tol`):

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [blade]"
:end-before: "# [/blade]"
:dedent: 4
```

```{image} ../images/fr_blade_patches.png
:alt: Left, the blade seen from behind its trailing edge, its pressure side in two green faces and its trailing edge in two orange faces cut at mid span; right, the same blade with its trailing edge rounded, the fillet in several faces whose breaks do not line up with the cut of the sides
```

**A middle of several faces.** The top of a rib 0.5 wide, flat, then going down over a hump, an arc
of radius 1 over 30°, then a ramp: three faces joined tangentially. The fillet is a half cylinder,
a part of a torus and a half cylinder, exact, the volume taken off 0.087414065828 (the section
swept along the line of its centroid) within 5e-9:

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [hump]"
:end-before: "# [/hump]"
:dedent: 4
```

```{image} ../images/fr_hump.png
:alt: Left, a rib seen from the side, its top in three orange faces, flat, curving down over a hump and sloping down to the far end; right, the same rib with its top replaced by a half cylinder, a part of a torus over the hump and a half cylinder along the slope
```

A top cut in two faces of one plane by an oblique line gives one cylinder: the fillets of both
pieces lie on it and are merged. The solid is the one `unify_faces` then a full round of one face
each give, within 1e-12 in volume:

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [oblique_top]"
:end-before: "# [/oblique_top]"
:dedent: 4
```

```{image} ../images/fr_oblique_top.png
:alt: Left, a straight rib whose top is two orange faces split by an oblique line; right, the same rib with its top replaced by a single half cylinder
```

**Round a loop.** A wall 0.3 thick and 1 high whose edge is a stadium: two straight runs of 2
between half circles, its inner flank at 0.6 from the runs and their ends, its outer flank at 0.9.
Each flank is two planes and two half cylinders, the top one face, a ring. The chain of edges
between the top and the inner flank has no end: it goes round, and the fillet with it. The call is
the one of an open chain (in colour on the left, the inner flank in blue, the top in orange, the
outer flank in green):

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [stadium]"
:end-before: "# [/stadium]"
:dedent: 4
```

```{image} ../images/fr_stadium_wall.png
:alt: Left, a wall whose edge is a stadium, its inner flank in blue, its top a ring in orange and its outer flank in green, each flank two planes and two half cylinders; right, the same wall with its top replaced by a half cylinder along each straight run and half a torus round each end, joined tangentially all the way round
```

The fillet is four faces: a half cylinder of radius 0.15 on each run and half a torus of radii
0.75 and 0.15 round each end, exact, joined tangentially, the last to the first. The two half tori
have different centres: they stay two faces. The volume taken off is the section r² (2 − π/2)
swept along the middle line of the wall, 0.084136260437, within 1e-9 at the default `tol`
(6.6e-11 measured); the sides swapped give the same solid within 1e-9. The call takes 0.1 s.
Where the fillets of all the pieces lie on one torus, they make one face: the disc of radius 1,
0.3 thick, whose rim is two half cylinders, filleted from its top to its bottom, gives one torus,
the volume taken off r² (2 − π/2) · 2π (1 − d), d the depth of the centroid of the section, within
1e-10:

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [disc]"
:end-before: "# [/disc]"
:dedent: 4
```

The rim of a plate 4 by 2 and 0.2 thick with corners of radius 0.5, four planes and four quarter
cylinders, gives a half cylinder on each side and a quarter of a torus at each corner, 10 faces,
the volume taken off within 1e-10 of its closed form 0.047217753815. The end of a tube between the
radii 0.6 and 0.9 whose inner flank is a closed cylinder and the outer two half cylinders gives one
torus. A flank closed by its seam on a closed B-spline (the prism of an ellipse) with the other
flank in several faces is refused, saying so: fillet the edges of the middle (it builds). One face
on each side, each meeting the middle along one closed edge, builds too, but such a part cannot be
had from the faces of the flank with `unify_faces`, which merges them and not their edges. A side closed along the
middle by its seam, with the other side in faces, is taken first, in whichever order the sides are
given: the loop starts at its seam. With both flanks closed cylinders and the top of the tube cut
in two faces by two radial lines, the fillet is one torus too, in both orders of the sides, the
volume taken off within 1e-10 of r² (2 − π/2) · 2π (Ri + r), Ri the inner radius.

A set given in part round a loop is refused as on an open chain, `partial_chain`, the faces to add
named set by set; added, the solid above.

### Completing the sets

`full_round_sets(model, solid, faces1, middle, faces2, options)` returns the three sets completed
from the faces given: for each, the faces given, then the faces joined tangentially to it along the
middle that its chain needs, those the refusal `partial_chain` would name. It is meant for a
*complete* action of an interface: the user picks one face of each set, the sets are filled in. The
model is not modified; the search took 5e-5 s on the stadium wall.

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [complete]"
:end-before: "# [/complete]"
:dedent: 4
```

It is not a propagation of tangency: the faces at the ends of the middle are not added. Each side
stops at a rounded end, a face along the middle whose normals at the two ends of its edge with the
middle are opposite, tangent there to its neighbours, with the middle between those ends (the end
of a rib or of a wall), in one face or in several: on the L wall with a rounded end, one plane of each flank gives the three
faces of each flank, the rounded end left out, and these sets build as they are returned. It checks the sets at once, refusing with `invalid_id`: an empty
set, a face in two sets, a side with no edge with the middle given (the bottom of a wall given as
`faces1`), a face of `faces1` joined tangentially to a face of `faces2` along an edge that ends on
the middle (two faces of one flank; `fillet_full_round` refuses them the same way).

`full_round_geometry` takes the sets as lists too and returns a list of `EdgeBlend`, one per piece
in the order of the chain, before the pieces on one primitive are merged (round a loop, from the
first vertex of the first edge of the guide); `edge` of each is an edge of the solid given between
the middle and `faces1`, `t1` and `t2` its range on it. The model is not modified:

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [loop_geometry]"
:end-before: "# [/loop_geometry]"
:dedent: 4
```

A set given in part is refused there as by `fillet_full_round` (`partial_chain`). Given one face
each (`full_round_geometry(model, solid, face1, middle, face2)`), on a chain it is refused, its
message saying to give the sets as lists and naming the faces they would need; that refusal has
the reason `partial_chain` too.

**Refused**, the model left as it was, each message saying what to do:

- a set that stops inside a tangent chain, as above: add the faces named (`non_generic_configuration`);
- the faces of a side not joined tangentially: `invalid_id`, the face named;
- the faces of the middle meeting at a ridge, where no ball is tangent: fillet the edges of the
  middle with the sides instead, at a radius under half the width (`non_generic_configuration`);
- the same faces given as both sides: a message of its own, saying that `faces1` and `faces2` are
  the faces on either side of the middle, and that a face on both sides (a blade of one patch) in
  several faces is not handled yet: one face on each side and one in the middle (`unify_faces`
  merges faces that lie on one surface);
- faces at an end of the chain tangent to a side
  that are not one rounded end (an end with a piece lying on a side), the faces named: merge the faces of the end first
  (`unify_faces`), then complete the sets (`full_round_sets`); followed, built (an end with a piece
  on a side is then an end face tangent to one side only: fillet the edges of the middle); faces
  at an end on different surfaces that merging does not help (a flat end with its upright edges
  rounded): fillet the edges of the middle, all of them, one tangent chain, under the radii of the
  faces of the end ([Ends in several faces](#ends-in-several-faces)); sides
  given in part before a rounded end, upright or drafted, are a set given in part
  (`partial_chain`, the faces to add named);
- a face of a side along the middle that holds no contact (a band narrower than the ball), or a
  face of a side holding a contact without reaching the middle (the contact passing onto it and
  back): the faces named, merge them with the faces of the side next to them (`unify_faces`, faces
  on one surface);
- breaks of the middle and of the first side within 100 `tol` of each other along their edge: the
  faces named, merge the faces on either side of one break (`unify_faces`), or move it further;
- breaks of two sets between `tol` and 200 `tol` apart along the guide, where the blends of the
  pieces cannot be joined within the tolerances (measured with `tol` from 1e-7 to 1e-5 of the size:
  from 1.5 to about 100 `tol` on flanks cut upright, up to 101 `tol` on a flank cut obliquely, from
  2 or 2.5 to about 100 `tol` on the bend of the L wall; built from 120 `tol`; see `limits.md` for
  the small scales at the default options): refused, the faces named, saying
  to lower `tol` (and `approx_tol` where the fillets are skins) to the figure given, or, when a face
  of a set is narrower than the breaks round it, to merge it with its neighbours (`unify_faces`), or,
  when no lower `tol` can tell them apart (pieces shorter than `tol`), to move them 200 `tol`
  apart. A lune of the ball the blends put between two pieces, under 10 `tol` wide, is dropped
  where the faces either side join tangentially; otherwise (turned back, a kink) the full round is
  refused: fillet the edges of the middle instead. Breaks within `tol` of each
  other are one place. On sets of faces, what the full round made is checked: its faces tangent
  within `angular_tol` where they meet nearly tangentially (the fillets of the pieces, the fillets
  and the sides, the spheres of rounded ends), the ends of the edges at their vertices within
  3 `tol`, plus `approx_tol` where a fillet is a skin; a result that would not is refused the same
  way. The entities given far from the fillets are not checked: an imported vertex a little off
  its edges does not stop the full round. What `check` sees on the faces the full round made and
  their neighbours is refused, the faces of the solid given that they cut named; a face given that
  fails `check` already is named first in the refusal it causes: `a face given fails check (…):
  repair it first`.

```{literalinclude} ../examples/full_round_sets.py
:start-after: "# [ridge]"
:end-before: "# [/ridge]"
:dedent: 4
```


## Variable chamfers, distance and angle

The distances of a chamfer can follow a law, and a chamfer can be given by a distance and an
angle:

- `BlendLaw`, `BlendPoint(edge, at, value)` and `BlendVariation`, a law for any size of a blend
  (a radius, a distance), with `BlendLaw.linear(edge, v1, v2)` and `BlendLaw.constant(edge,
  value)`. `RadiusLaw`, `RadiusPoint` and `RadiusVariation` remain, as the same classes, and the
  keywords `radius`, `r1` and `r2` stay accepted.
- `chamfer(model, solid, edges, face, d1, d2)` with two laws, and `chamfer(model, solid, edges,
  law)` with one law on both faces; `chamfer_geometry` with two laws. Where a linear law kinks,
  the chamfer comes in pieces with a crease between them.
- `chamfer_angle(model, solid, edges, face, d1, angle)`: the distance `d1` (a number or a law) on
  `face`, and a constant angle in radians, within ]0, π/2[, from the tangent plane of that face at
  the contact; `chamfer_angle_geometry` with a constant `d1`.
- A ruled surface built exactly on the poles of its contacts when both are B-splines on planes
  (a hyperbolic paraboloid for a linear law along a straight edge), marked `exact`.

Source: design note `brep7_pr01_variable_chamfers.md`, § 3 to § 5.

## Options

`FilletOptions` holds the options of `fillet`, `chamfer`, `fillet_geometry` and
`chamfer_geometry`:

| Option | Default | Meaning |
|---|---|---|
| `tol` | 1e-6 | tolerance of the result; the contacts of a chamfer are within `tol` / 10 |
| `approx_tol` | 1e-5 | largest distance of an approximated surface from the exact blend |
| `angular_tol` | 1e-5 | largest sine of the angle of the normal of an approximated fillet to the exact one; for `fillet_full_round`, also how near tangent to both sides an end face must be to be a [rounded end](#rounded-ends) |
| `extension` | 1 | length of the blend past each end of an open edge, in radius (fillet) or largest distance (chamfer) |
| `setbacks` | `()` | the setbacks of fillets at vertex blends (`fillet` only) |
| `section` | circular | the section of the fillets: `BlendSection.circular()`, `conic(rho)`, `g2()` |

The options of the intersection of the offset faces (`intersect` in C++) are not in Python, nor
is `stop`: in C++, `FilletOptions::stop`, a `StopRequested` (empty by default), is asked between
two edges blended and between the stages of `fillet`, `chamfer`, `chamfer_angle` and
`fillet_chordal`; when it returns true the operation fails with `BuildErrc::Cancelled`, the model
as it was. The `*_geometry` functions do not ask it. See
[the cooperative stop](12_cpp.md#stopping-a-long-operation).

```{literalinclude} ../examples/fillets.py
:start-after: "# [options]"
:end-before: "# [/options]"
:dedent: 4
```

With `extension` 0 the blend stops at the vertices: `a` and `b` are `t1` and `t2`. When a contact
does not reach the face at an end, `fillet` and `chamfer` try again with the blend continued 2, 4
and 8 times further. Looser tolerances give a lighter surface: the fillet of the crossed
cylinders, 5.4e-8 from the rolling ball with the default tolerances (258 poles along it), is
1e-5 from it with 1e-3 (66 poles; its normal, within 1e-3 of the exact one, takes more poles
than its position).
An `angular_tol` of 1e-6 is not reached on that fillet: it is refused, with a message that names
the tolerance missed, here `angular_tol`.

## Errors

An operation that cannot be done raises `brep.BRepError` and leaves the model as it was. Its
`code` is a `BuildErrc`; its message says why.

| `BuildErrc` | Cases |
|---|---|
| `non_generic_configuration` | a radius beyond a radius of curvature of a face on the side of the ball; a chamfer whose contact on a face would fold past the centre of curvature of the edge; a contact off its face (a blend wider than the face); faces tangent along the edge; a chain blended in part; blends wider than a face at an end of their edge; a mitre or a corner that cannot be built; a setback too short, too long, or at a vertex with no vertex blend; a radius law not positive at an end of the continued blend; a result that is not a valid solid |
| `invalid_id` | an edge not of the solid, given twice, used by one face only or twice by one face (a seam), or degenerate; the reference face of a chamfer not a face of the edge |
| `invalid_bounds` | a radius or a distance not beyond `tol`; tolerances not positive; a negative extension; a point of a law off its edge, on an edge not filleted, or two radii at one point; a setback on a chamfer |
| `invalid_options` | a list of reference faces of a chamfer not as long as its list of edges |
| `empty_input` | no edge given |
| `cancelled` | the operation was asked to stop (C++ only, `FilletOptions::stop`; see [Options](#options)) |

Two fillets on the vertical edges at x = 0 of a box 3 × 2 × 1, at a radius of 1.1:

```{literalinclude} ../examples/fillets.py
:start-after: "# [error]"
:end-before: "# [/error]"
:dedent: 4
```

Each fillet alone can be built. Together, each is wider than half the face x = 0 between them:
their contacts on that face cross (in red below). The message names where this is found: at the
ends of the fillets, on the top and bottom faces. At a radius of 0.99 the two fillets are built.

```{image} ../images/fi_refusal.png
:alt: Seen from above, a box in transparency and the two fillets of radius 1.1 on its vertical edges at x = 0; their contacts on the face x = 0 overlap
```

A steep linear law, continued with its slope past a vertex, can fall to zero within the
`extension`: it is refused (*not positive at an end of the blend*). The same law with `extension`
0 is accepted.

### The reason of a refusal

The code says little to the user: most refusals of a blend are `non_generic_configuration`. The
message says more, in English, for a developer. An interface reads two more attributes of
`BRepError` (of `BuildError` in C++) to tell the user what to change, in the user's own words:

- `reason`, a `RefusalReason`: what the refusal comes from;
- `limit`, the limit of the size asked when it is known, NaN otherwise. For a radius beyond a
  radius of curvature, it is the radius at which the offset of the face folds: the radius of a
  cylinder, the smaller of the two faces when both fold. For a chamfer whose contact on a face
  would fold past the centre of curvature of the edge, it is the distance at which it folds. The
  limit is exclusive: a size must stay strictly below it.

A post of radius 0.5 rounded at its top: a fillet of 0.6 would fold the offset of its side.

```{literalinclude} ../examples/fillets.py
:start-after: "# [reason]"
:end-before: "# [/reason]"
:dedent: 4
```

The limit costs nothing more: it is read on the offsets the fillet searched anyway. At the limit
itself the ball no longer has a centre line (the offset of the side shrinks to the axis): that
radius is refused too, as `too_large` (or `curvature`, when the limit read falls a rounding error
over the radius of curvature). 0.4995 is built.

The limit is a bound, not a promise: a smaller radius can still be refused for another reason.
It is exact on a primitive (the radius of a cylinder, of a sphere); on another surface it is as
precise as the search for its most curved point (within 1e-3 of b²/a on a half ellipse). That
curvature is the one of the whole surface of the face, continued past the edge: a very small
limit tells of a very curved place of that surface, not always under the contact. A `too_large`
from a contact off its face would need the width of the face along the contact, and gives NaN.

A chamfer of 0.6 on the same circle would put its contact on the top disc past the axis of the
post: the contact folds where the distance reaches the radius of curvature of the edge in the
face, and the chamfer is refused as `too_large`, its `limit` that distance (0.5, exact on a plane;
a bound on another face). With two distances, the limit is that of the face named in the
refusal; with `chamfer_angle`, it is on the first distance, the only one given, even when the
fold is on the other face; with a law, it is on its largest value. 0.49 is built.

| `RefusalReason` | What to change |
|---|---|
| `too_large` | the radius or the distance: a contact runs off its face, the blend is wider than a face next to the edge |
| `curvature` | the radius: it exceeds a radius of curvature of a face on the side of the ball; `limit` gives the bound |
| `tangent_faces` | the edge: its faces are tangent along it, or nearly |
| `partial_chain` | the edges: blend the whole chain of tangent edges; a full round on sets of faces: add the faces named to their sets |
| `mixed_convexity` | the edges: one is convex in places and concave in others, or a mitre or a corner mixes convex and concave edges |
| `overflow` | the radius: the blend rolls over a sharp edge next to it, or cuts through a pocket it cannot fill |
| `vertex` | the blends at a vertex or at an end of their edges do not meet or end as handled (setbacks, corners) |
| `seam` | a contact crosses a seam that cannot be crossed |
| `radius_law` | the law of a variable fillet: no envelope, a kink, not positive at an end |
| `approximation` | the tolerances: a curve or a surface of the blend is not reached within them |
| `face_not_of_edge` | the reference face of a chamfer is not a face of its edge |
| `invalid_result` | the result is not a valid solid |
| `unsupported` | the options: a combination not handled (a law of rho with a varying radius, a constant chord with a G2 section) |
| `geometry` | another failure of the geometry of the blend (a centre line, a section, an edge to split) |
| `unspecified` | not a refusal of a blend, or no reason given |

The reasons come with `fillet`, `chamfer` and the operations built on them (`chamfer_angle`,
`fillet_chordal`, the `*_geometry` functions). Every other failure has the reason `unspecified`:
`empty_input`, `invalid_bounds`, a stop. `fillet_faces` keeps the reasons of the fillets of edges
it is built on, but its own refusals stay `unspecified`, as every refusal of `fillet_full_round`,
which has no radius to change, but a set given in part (`partial_chain`). `BRepError.reason` is `None` and `limit` NaN for an error without
a code ([Invariants and errors](../concepts/invariants_and_errors.md#errors)).

## Limits

- The sections of the fillets: an arc of circle, a conic, a constant chord, a G2 quartic. A
  conic section is refused on a radius law that kinks; a full round fillet has the arc of
  circle only.
- A fillet between two faces: when the sides face each other over two strips, the smaller one
  that passes the check is filleted, without a refusal. A chamfer ending on another chamfer, a
  strip that is not next to the common edges and strips on both sides of a common edge are
  refused.
- Full round fillets leave three ranks of shapes refused, each with a message that names the
  case:
  - to come: the same face on both sides with sets of faces; an end face tangent to one side
    only, an end in several faces, some tangent to a side, that are not one rounded end;
  - refused by nature: a middle face ending in a point, where the radius tends to zero;
  - refused for now, worked round by splitting the face first: a middle face with a hole, or
    meeting a side along several edges; a guide that kinks.

  A middle face that goes round a loop, the rim of a disc or the end of a tube, is filleted,
  whether the seams of its sides are aligned or not; when they are not, the side whose seam moves
  must be a band, and `full_round_geometry` refuses them.
  A rounded end, its end face tangent to both sides within `angular_tol`, is closed by a quarter
  of a sphere.
  Each side and the middle may be a set of faces joined tangentially, along an open chain or
  round a loop; a set given in part is refused, naming the faces to add, not completed by
  `fillet_full_round`: `full_round_sets` completes it, a rounded end in one face or in several
left out of the sets.
- A chain of tangent edges is not completed automatically.
- Vertex blends are tangent (G1) to what surrounds them, not curvature continuous: their curvature
  jumps in a narrow band along their sides.
- A mitre joins two blends at a vertex of three edges only; one operation does not mix fillets
  and chamfers.
- A fillet that rolls over a sharp edge next to it (an overflow) is refused. A fillet that passes
  under a small face swallows it (see [above](#pockets-swallowed-by-a-fillet)), but not under a
  chamfer, across the seam of a face, or between the two ends of one edge.
- An edge that meets the face at its end at a grazing angle (19° in the case measured) can need
  the blend continued further than a B-spline face allows: it is refused.
- The limit of a chamfer that would fold past the centre of curvature of its edge is exact on a
  plane, a bound on another face; the fold is looked for along the edge, not on the blend
  continued past its vertices.

The architecture page lists every limit with its status against CATIA, SolidWorks and
OpenCascade: [Fillets: known limits](../architecture/fillets.md#known-limits).

## See also

- [Fillets: architecture](../architecture/fillets.md): the algorithms, the decisions and their
  reasons, the known limits.
- [N-sided filling](09_n_sided_filling.md): the surface of the vertex blends.
- [Invariants and errors](../concepts/invariants_and_errors.md): `check`, `BRepError` and
  `BuildErrc`.
- [Tolerances](../concepts/tolerances.md): `tol`, `approx_tol` and the tolerances of the edges.
- [Python reference](../reference/python.md) and [C++ reference](../reference/cpp.md).
