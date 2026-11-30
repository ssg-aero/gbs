# Offsets and thick solids

This chapter moves faces and solids to a distance from themselves. `offset_face` gives the face
at a distance along the normal of its surface. `offset_solid` grows or shrinks a solid along its
outward normal, with sharp joints. `make_thick` hollows a solid out to a wall thickness, opened by
the faces it removes. `unify_faces` merges adjacent faces that lie on one surface, the clean-up
that the booleans run at their end.

```{image} ../images/of_thick.png
:alt: A box hollowed out to 0.1 and open at its top; a cup hollowed out to 0.1, a quarter cut away to show its wall
```

Every line of code below comes from the script
[`offsets.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/offsets.py),
which the tests run.

## Offsetting a face

`offset_face(model, face, distance)` adds a new face to the model and leaves the face given as it
was. The new face lies on the offset surface $P = S + d\,n$, with $n = S_u \times S_v / \|S_u
\times S_v\|$ the unit normal of the surface. A positive distance goes along $S_u \times S_v$.
The orientation of the face in a shell plays no part: a face used `Reversed` in its solid is still
offset along the normal of its surface (see [Orientation](../concepts/orientation.md)).

```{literalinclude} ../examples/offsets.py
:start-after: "# [face]"
:end-before: "# [/face]"
:dedent: 4
```

The offset surface keeps the parameters $(u, v)$ of the surface: $P(u, v) = S(u, v) + d\,n(u, v)$.
The pcurves of the face are therefore reused as they are, and its edges are rebuilt on the offset
surface. A primitive gives an exact primitive of the same kind (the normal of a cylinder, a sphere
or a torus points away from its axis or its centre):

| Surface | Offset |
|---|---|
| plane | the plane moved by d |
| cylinder, sphere | the same axis, the radius r + d |
| cone | a cone of another radius, its v shifted by −d sin α (its pcurves shifted alike) |
| torus | the same major radius, the minor radius r + d |
| `gbs.OffsetSurface` | the offset of its basis at the sum of the distances |
| any other surface | a `gbs.OffsetSurface` of it |

A pole stays a pole when its offset is a point: the poles of a sphere. The apex of a cone is not:
its offset is a circle of radius d cos α, and the degenerate edge of the apex becomes a closed
edge.

```{literalinclude} ../examples/offsets.py
:start-after: "# [apex]"
:end-before: "# [/apex]"
:dedent: 4
```

A B-spline face is offset on a `gbs.OffsetSurface`. Its derivatives are exact at any order, so
that the intersections that follow (booleans, the sharp edges of `offset_solid` below) can tell a
tangency along a curve from a crossing. The offset of a face that is already on an offset surface
is taken on the same basis, not stacked.

```{literalinclude} ../examples/offsets.py
:pyobject: wavy_surface
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [bspline]"
:end-before: "# [/bspline]"
:dedent: 4
```

```{image} ../images/of_bspline.png
:alt: A B-spline face in grey, its offsets at +0.4 in blue and at -0.4 in orange
```

### Folds

An offset toward the centre of curvature folds where the distance reaches the radius of
curvature. With $k_1$ and $k_2$ the principal curvatures, counted positive where the surface bends
toward its normal, the offset is regular while $1 - d\,k > 0$ for both. `gbs.offset_margin(surface,
d)` returns the smallest $1 - d\,k$ over the surface and where it is reached. `offset_face`
measures it on the box of the pcurves of the face and refuses the offset where it is not above
1e-9.

The paraboloid below, $z = (x^2 + y^2)/2$, has a radius of curvature of 1 at the origin, on the
side of its normal:

```{literalinclude} ../examples/offsets.py
:pyobject: paraboloid_surface
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [fold]"
:end-before: "# [/fold]"
:dedent: 4
```

At 0.9 the margin is 0.1, at the origin; at 1.0 and beyond, `offset_face` raises `BRepError` with
the code `invalid_bounds`, and the model is left as it was. Away from the normal (−5 here) the
offset never folds. A primitive is checked the same way on the box of the face: a sphere of
radius 1 offset by −1 (a point) is refused, by −0.5 accepted; a cone face reaching its apex is
refused on the side where the offset would cross the apex.

## Offsetting a solid

`offset_solid(model, solid, distance)` moves every face of the solid, its voids included, to the
distance along the outward normal of the solid: a positive distance grows the solid, a negative
one shrinks it. The result is a new solid with the topology of the given one, on new entities.

The box of this chapter is a rectangle extruded:

```{literalinclude} ../examples/offsets.py
:pyobject: box
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [solid]"
:end-before: "# [/solid]"
:dedent: 4
```

```{image} ../images/of_box.png
:alt: The box offset by 0.25 in transparency, one color per face; the edges of the box given in red
```

The joints are sharp. Each face lies on its offset surface, and each edge where two faces meet at
an angle is the intersection of their two offset surfaces, the faces being continued past their
old boundary as far as the joint needs. There is no rounded face along the edges and no sphere at
the corners: the box grown by 0.25 is the box 2.5 × 2.0 × 1.5, its volume exactly 7.5. Here,
`volume` is the sum of `signed_volume` over the shells of the solid.

An edge along which the two faces are tangent (a plane and a cylinder of a rounded slab, a seam)
is not intersected: the two offsets meet along one curve, the pcurve of the edge on the offset
surface, continued past its ends when the edge gets longer.

```{literalinclude} ../examples/offsets.py
:pyobject: stadium_slab
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [slab]"
:end-before: "# [/slab]"
:dedent: 4
```

```{image} ../images/of_slab.png
:alt: A slab on a stadium offset by 0.2: its planes and half cylinders, tangent along vertical edges; the edges of the slab in red
```

The offset slab keeps its 6 faces (4 planes, 2 half cylinders of radius 1.2) and its 12 edges; its
volume, $(2 \times 1.2 \times 3 + \pi\,1.2^2) \times 1.2$, is found within 1e-7 of it.

An offset that cannot be built raises `BRepError` and leaves the model as it was. Shrunk by 0.6,
the box of height 1 would have to turn its faces inside out:

```{literalinclude} ../examples/offsets.py
:start-after: "# [refused]"
:end-before: "# [/refused]"
:dedent: 4
```

## Thick solids

`make_thick(model, solid, removed, thickness)` hollows the solid out to a wall of the given
thickness and opens it where the faces `removed` were. It is a boolean: the solid minus its offset
by −thickness, the removed faces offset by 0. Those faces lie on the faces of the solid, and the
boolean of coincident faces opens the shell there (see [Booleans and
sections](06_booleans_sections.md)).

```{literalinclude} ../examples/offsets.py
:pyobject: top_face
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [thick]"
:end-before: "# [/thick]"
:dedent: 4
```

The open box has 11 faces: 5 outer walls, 5 inner walls and the rim around the opening. Its volume
is $2 \times 1.5 \times 1 - 1.8 \times 1.3 \times 0.9 = 0.894$. Without a removed face, the result
is a closed hollow solid: a solid whose shell has one void, of volume $3 - 1.8 \times 1.3 \times
0.8$. A negative thickness adds the wall outside: the offset by |thickness| minus the solid.

A cup is a cylinder opened at its top:

```{literalinclude} ../examples/offsets.py
:pyobject: cylinder
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [cup]"
:end-before: "# [/cup]"
:dedent: 4
```

The figure at the top of this chapter shows both; the cup is cut by a boolean to show its wall.
Its volume, $\pi\,(1^2 \times 2 - 0.9^2 \times 1.9)$, is found within 1e-6 of it.

## Unifying faces

A boolean splits faces along the curves where its operands meet, and some pieces end up side by
side on the same surface: the sides of two stacked boxes, two halves of a cylinder. The booleans
merge them back by default (`unify=True`, see [Booleans and sections](06_booleans_sections.md)).
`unify_faces(model, faces)` does the same on any set of faces. The set must hold every face that
uses their edges: a whole shell or solid. It returns the faces after the merges and a
`UnifyReport`; the shells that hold the faces are updated in place.

```{literalinclude} ../examples/offsets.py
:start-after: "# [unify]"
:end-before: "# [/unify]"
:dedent: 4
```

The four sides of the two boxes become four faces, one per side: four merges. The vertical edges
had been split at the height 4, where the boxes touched; each pair is joined into one edge again:
four joins. The union is the box 2 × 3 × 8 with its 6 faces.

`UnifyReport` counts what was done:

| Field | Meaning |
|---|---|
| `faces_merged` | pairs of faces merged into one (those of `surfaces_joined` included) |
| `edges_joined` | pairs of edge pieces joined into one edge |
| `faces_planed` | faces on a plane in B-spline form put on the `Plane` primitive |
| `poles_reframed` | faces of a sphere holding a pole put on the sphere turned away from it |
| `surfaces_joined` | pairs of faces put on the join of their two B-spline surfaces |
| `history` | `[new face, first piece, second piece]` in order; the second piece is invalid for a face only put on another surface |

Two faces are merged when they are adjacent and of one domain:

- on the same surface object;
- on two primitives of the same kind whose parameters map onto each other by an affine map
  (coplanar planes, coaxial cylinders), checked on samples of the boundary at the tolerance;
- one on a plane in B-spline form, put on the `Plane` primitive when a neighbour is coplanar;
- on two distinct B-spline surfaces that join with C1 continuity at least along the side of their
  common edge: both are put on the joined surface.

The outward normals must agree, and the merged face must have a single outer loop. A face across
the seam of a periodic primitive gets a window of the parameter centred on it, and no seam.

```{literalinclude} ../examples/offsets.py
:pyobject: patches_at_a_kink
```

```{literalinclude} ../examples/offsets.py
:start-after: "# [join]"
:end-before: "# [/join]"
:dedent: 4
```

The two pieces of the split B-spline surface are one face again, on their join. The two patches
that meet at a kink stay two faces: merged, they would make a face with a sharp edge inside it.

`unify_faces` does not merge either:

- a pair whose common edge is also used by a third face;
- a face that would go past the period of its surface (a face that goes exactly round keeps its
  seam);
- two faces a few tolerances apart: tolerances are not raised to merge them;
- two distinct B-spline surfaces of the same shape other than planes (two stacked NURBS
  cylinders);
- a face whose pcurves are not B-splines, when it would have to be put on a plane or on a joined
  surface.

## Options

| Function | Option | Default | Meaning |
|---|---|---|---|
| `offset_face` | `tol` | 1e-6 | tolerance of the new edges and vertices (at least that of the old ones) |
| `offset_solid`, `make_thick` | `OffsetOptions.tol` | 1e-6 | tolerance of the result; an edge whose two offsets part by less than it is tangent |
| `offset_solid`, `make_thick` | `OffsetOptions.max_extension` | 100 | longest continuation of a face past a sharp edge, in multiples of the distance |
| `unify_faces` | `tol` | 1e-6 | tolerance of the affine maps and of the joins |

`brep.OffsetOptions(tol=1e-7)` sets the tolerance. The intersection options of the C++
`OffsetOptions` (`intersect`) are not exposed in Python.

## Errors

Each function raises `brep.BRepError`; its `code` is a `BuildErrc`. On every error the model is
left as it was. The `shapes` of a failed thickening are the faces of the solid whose offsets
intersect or make an invalid solid.

| Code | Raised by | When |
|---|---|---|
| `invalid_id` | all | a dead face or solid; a removed face that is not a face of the solid |
| `invalid_bounds` | `offset_face` | the offset folds on the face (beyond a radius of curvature) |
| `invalid_bounds` | `offset_solid`, `make_thick` | a tolerance not positive, a distance not finite or within the tolerance |
| `pcurve_approximation` | `offset_face` | a pcurve that cannot be shifted (on a cone, whose v is shifted) |
| `edge_off_surface` | `offset_solid`, `make_thick` | a face of the solid whose wires go beyond the box of its surface, named, refused before anything is done ([Booleans](06_booleans_sections.md#errors)) |
| `non_generic_configuration` | `offset_solid`, `make_thick` | the offset folds; the apex of a cone (the offset folds there, or the apex, whose offset is not a point, is named); a face vanishes (an edge turned back or reduced to a point); two faces sharing no vertex intersect; the offsets do not meet at one point at a vertex; a face would cover the pole of its sphere; an edge partly tangent; a joint too sharp for `max_extension`; the result is not valid for `check` |
| `non_generic_configuration` | `make_thick` | the thick solid is not one solid; a removed face tangent to a wall |

`offset_face` and `offset_solid` report the same fold with different codes: `invalid_bounds` for
a face, `non_generic_configuration` for a solid.

## Limits

- **Sharp joints only.** There is no rounded offset (joints in arcs) and no offset of an open shell
  (a thickened surface): below the target.
- **The apex of a cone is refused** by `offset_solid` and `make_thick`, inward and outward, the
  model as it was. The message says that the offset folds or that the offset of the apex is not a
  point: which check comes first depends on the last bit of the angle of the cone. CATIA continues
  the face to the apex of the offset cone; this is below the target.
- **Refused rather than repaired**: an edge partly tangent, a removed face tangent to a wall, more
  than three sharp faces at a vertex that do not agree to `tol` / 10, a face whose offset would
  cover the pole of its sphere (a sphere cut through its poles, offset outward), a wall too thick
  for the solid (the box of height 1 hollowed out to 0.6 without a removed face: its inner offset
  vanishes), a thick solid that would not be one solid. Self-intersections are never repaired.
- **Self-intersections are searched between faces that share no vertex.** A face that meets
  itself (two turns of a helix that touch) or two neighbours that meet far from their common edge
  are not seen.
- **Continued faces**: a B-spline is not continued across its seam or past a pole; surfaces other
  than primitives and B-splines (a surface of revolution, a moved surface) are not continued.
- **Offset surfaces near a pole**: the derivatives of a `gbs.OffsetSurface` within 1e-4 of the
  bounds around a pole are extrapolated, exact to about 1e-7, not exactly. On a basis without
  second derivatives, an `OffsetSurface` has first derivatives only, by differences.
- **Folds are found by sampling** (33 values per direction, 4 more per knot span, then a pattern
  search around the 4 lowest samples): a fold narrower than a sample step, away from those
  samples, may be missed.
- **Unification**: a face that goes round its surface keeps its seam, a sphere holding both
  poles keeps its degenerate edges, the apex of a cone stays (OpenCascade often does the same; below
  the target, which is a face without seam); a cap of a sphere larger than a hemisphere keeps its
  pole; faces a few tolerances apart are not merged (OpenCascade's `ShapeUpgrade_UnifySameDomain`
  merges them by raising the tolerances: refused here, so as not to degrade them); rational
  B-spline surfaces are not joined; a join that is G1 but not C1 (different speeds along the side)
  stays two faces.

Where OpenCascade fails: its offset of a cylinder converted to NURBS, and of a lune and a
half ball made by `BRepPrimAPI_MakeSphere`, gives no valid solid; gbs offsets them, and
OpenCascade reads the results back as valid, at their exact volume (the integrated one for the
lune).

## See also

- [Sweeps and offsets](../architecture/sweeps_and_offsets.md): how the offsets are built, step by
  step.
- [Booleans and sections](06_booleans_sections.md): the boolean behind `make_thick`, the `unify`
  option.
- [Tolerances](../concepts/tolerances.md), [Orientation](../concepts/orientation.md),
  [Invariants and errors](../concepts/invariants_and_errors.md).
- [Limits](../limits.md), [Python reference](../reference/python.md).
- Design notes:
  [`brep4_pr03_offset_surfaces.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr03_offset_surfaces.md),
  [`brep4_pr04_offset_solid.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr04_offset_solid.md),
  [`brep4_pr01_unify.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr01_unify.md),
  [`brep4_pr01ter_join_bsplines.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr01ter_join_bsplines.md).
