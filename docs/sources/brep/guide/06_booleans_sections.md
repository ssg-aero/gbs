# Booleans, sections and splits

This chapter combines solids (`fuse`, `cut`, `common`), locates points against faces and solids
(`classify`), intersects shapes with surfaces or with each other (`section`), and splits faces
along curves (`split`, `split_face`).

```{image} ../images/bo_operations.png
:alt: A box and a cylinder lying across its top: their union, the box minus the cylinder, their common part
```

Every line of code below comes from the script
[`booleans.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/booleans.py),
which the tests run.

## The operands

A box is a rectangle extruded, a cylinder a disk extruded (chapter [Sweeps](05_sweeps.md)):

```{literalinclude} ../examples/booleans.py
:pyobject: box
```

```{literalinclude} ../examples/booleans.py
:pyobject: cylinder
```

The cylinder lies across the box, its axis on the top face:

```{literalinclude} ../examples/booleans.py
:start-after: "# [constants]"
:end-before: "# [/constants]"
```

```{literalinclude} ../examples/booleans.py
:start-after: "# [operands]"
:end-before: "# [/operands]"
:dedent: 4
```

```{image} ../images/bo_operands.png
:alt: The box in blue and the cylinder in orange, in transparency
```

## Fuse, cut, common

`fuse(m, a, b)` is the union of the solids, `cut(m, a, b)` is a minus b, `common(m, a, b)` their
intersection. Each operand is a solid or a compound of solids. The operands are not modified: the
operation works on copies, and the result is made of new faces, edges and vertices of the same
model.

`faces` counts the faces of a shape; `volume` adds the signed volumes of the outer shells and the
cavities of its solids:

```{literalinclude} ../examples/booleans.py
:pyobject: faces
```

```{literalinclude} ../examples/booleans.py
:pyobject: volume
```

```{literalinclude} ../examples/booleans.py
:start-after: "# [operations]"
:end-before: "# [/operations]"
:dedent: 4
```

The union has 10 faces: the four sides of the box, its bottom, the two strips of its top on each
side of the cylinder, the outer half of the cylinder and its two end disks. The groove has 8, the
common part 4: a flat top, the lower half of the cylinder, two half disks. The volumes are exact
within 1e-7 here.

### The result

A boolean returns a `BooleanResult`:
- `shape`: the solid, or a compound when the result has several solids; an empty compound when
  it has none;
- `solids`: the solids of the result;
- `faces`: each face of the result with the operand it comes from, `FaceOrigin.A` or
  `FaceOrigin.B`.

`boolean(m, op, a, b)` does the same as the three functions, with `op` a `BooleanOp`: `Fuse`,
`Cut` or `Common`.

```{literalinclude} ../examples/booleans.py
:start-after: "# [origin]"
:end-before: "# [/origin]"
:dedent: 4
```

Seven faces of the union come from the box, three from the cylinder.

## Coincident faces and unification

Faces of the two operands that lie on the same surface, within the confusion radius (10 times
`tol`, the radius within which vertices are merged), are imprinted on each other; their common
part is kept once, or dropped, according to the side of the solids. Two boxes stacked one on the
other fuse into one solid:

```{literalinclude} ../examples/booleans.py
:start-after: "# [unify]"
:end-before: "# [/unify]"
:dedent: 4
```

With `unify=True`, the default, adjacent faces of the result that lie on one surface are merged
into one face: the stacked boxes give a box of 6 faces. With `unify=False`, each side keeps its
two pieces: 10 faces. Unification also merges the pieces of a face split along a seam, and
coaxial faces of the two operands. `brep.unify_faces` does the same on faces given afterwards; a
merged face takes the origin of its first piece in `BooleanResult.faces`.

```{image} ../images/bo_unify.png
:alt: Two stacked boxes fused: on the left one box of 6 faces, on the right each side in two pieces
```

The common part of the two boxes is empty: they only touch. `solids` is empty and `shape` is an
empty compound.

## Contacts

Solids that touch at a point or along a line are accepted. A sphere resting on the box touches
the centre of its top face; a cylinder lying on it touches it along a line. The sphere is a half
disk turned around a vertical axis:

```{literalinclude} ../examples/booleans.py
:pyobject: ball
```

```{literalinclude} ../examples/booleans.py
:start-after: "# [contacts]"
:end-before: "# [/contacts]"
:dedent: 4
```

Each union gives two solids, in a compound. They share no edge: where more than two faces meet at
an edge, the faces are paired around it, and every pair but the first gets its own copy of the
edge, so that each shell stays manifold. A point of contact splits nothing. A line of tangency is
a section edge like the others; it may end inside the face it touches without splitting it.

```{image} ../images/bo_contacts.png
:alt: A sphere resting on a box, a cylinder lying on it: two solids in each union
```

## Classifying points

`classify` gives the position of a point against a solid, or of parameters (u, v) against a
face, as a `Location`: `In`, `Out` or `On` (within `tol` of the boundary).
`interior_point(m, face)` gives the parameters of a point inside a face, away from its boundary;
`classify_face(m, face, solid)` gives the position of a whole face against a solid, by its
interior points (`None` for a face without inside).

```{literalinclude} ../examples/booleans.py
:start-after: "# [classify]"
:end-before: "# [/classify]"
:dedent: 4
```

The figure classifies the points of a grid against the groove: inside in green, on the boundary
in orange, outside in grey. The grid includes the planes of the faces of the box, whose points
are `On`.

```{image} ../images/bo_classify.png
:alt: Points of a grid around the grooved box: inside in green, on its faces in orange, outside in small grey dots
```

A point is located by casting rays from it and counting the faces they cross. A ray whose
intersection is not complete (the limit `max_pairs` of the intersections reached) is never
counted; when no ray is left, `classify` raises `BRepError` (`non_generic_configuration`).

## Sections

`section` gives the curves where a shape meets a surface, or where two shapes meet, as edges
chained into wires. A surface is used on its parameter box: its bounds by default, or `box`.

```{literalinclude} ../examples/booleans.py
:start-after: "# [section]"
:end-before: "# [/section]"
:dedent: 4
```

The plane x = 1 cuts the union along one closed wire of 6 edges: the bottom, the two sides, the
two pieces of the top on each side of the cylinder, the arc of the cylinder. The box and the
cylinder meet along one closed wire of 6 edges.

A `SectionResult` holds:

| Field | Content |
|---|---|
| `edges` | the section edges, each a `SectionEdge`: `edge`, the faces `face_a` and `face_b` it lies on, its pcurves `pcurve_a` and `pcurve_b` on them, `tangent` for a line of tangency; `face_b` is invalid for a section by a surface |
| `wires` | the edges chained by their vertices; a component that branches stays as free edges |
| `compound` | the wires and the free edges |
| `boundary_edges` | edges of the shapes along which the section runs (a plane through an edge of a box) |
| `edges_on_faces` | (edge of one shape, face of the other it lies on) |
| `points` | isolated points of contact |
| `coincident` | pairs of faces lying on each other (the second invalid for a surface) |
| `singular`, `complete` | an intersection that the marching could not follow, or that was not finished |

A section does not change the shapes, but its edges, wires and compound are added to the model.

Sections by successive planes give the contours of a part. The union drilled through vertically,
cut by ten planes x = const:

```{literalinclude} ../examples/booleans.py
:start-after: "# [slices]"
:end-before: "# [/slices]"
:dedent: 4
```

```{image} ../images/bo_sections.png
:alt: The drilled part in transparency and ten plane sections in red; the planes through the hole give two contours
```

## Splitting faces

`split` splits the faces of a shape along its section by a surface or by another shape. The tool
is not changed. A solid split by a surface stays one solid: its faces are split, but closing the
two halves needs new faces, which is the job of a boolean.

```{literalinclude} ../examples/booleans.py
:start-after: "# [split]"
:end-before: "# [/split]"
:dedent: 4
```

A `SplitResult` gives `faces`, each split face with its pieces, `dangling`, the section edges that
split nothing, and `section`, the `SectionResult` used.

```{image} ../images/bo_split.png
:alt: Two boxes, each face piece in its color: on the left the four sides split by a tilted plane, on the right the top and the ends split by the cylinder
```

`split_face` splits one face by edges given with their pcurve on it, as (edge, pcurve) pairs; the
pcurve is a curve of (u, v) on the parameter range of the edge. The top face of a box lies on the
plane z = 1.5, whose parameters are x and y; a straight edge across it has a straight pcurve:

```{literalinclude} ../examples/booleans.py
:start-after: "# [split_face]"
:end-before: "# [/split_face]"
:dedent: 4
```

The edges of the boundary where a cut ends are split too, in every face that uses them: the shell
stays closed. The pieces share the surface of the face and take its place in its shells. A
`SplitFaceResult` gives `faces` and `dangling`.

## Options

| Function | Options in Python |
|---|---|
| `fuse`, `cut`, `common`, `boolean` | `tol=1e-6`, the tolerance of the operation; `unify=True`; `partial_coincidences=True` |
| `classify`, `classify_face`, `interior_point` | `tol=1e-6` |
| `section`, `split` | `tol=1e-6`; with a surface, `box`: its parameter box (its bounds by default) |
| `split_face` | `tol=1e-6` |

A boolean first looks for faces of the two operands that lie on each other over a part of their
overlap (`split_partial_coincidences`; see the limits below), patch by patch on B-spline faces: on faces of many
patches, that search takes most of the time. For operands that cross in general position (a blade
cut out of a block it goes through), `partial_coincidences=False` skips it: the cut of a blade of
B-spline faces out of a sector of a row of blades, ten faces of many patches, takes 0.49 s instead
of 13.4 s, the same solid (on a box and a cylinder, nothing changes, 5 ms either way). Operands
whose faces lie on each other over a part of their overlap are then refused (`BRepError`,
`BuildErrc.non_generic_configuration`, the model as it was) in the cases measured; but faces whose
gap stays within about ten times `tol` may be taken as wholly coincident, as with the default (see
the limits below). Keep the default unless the operands are known to cross in general position.
Faces wholly on each other are handled either way.

In C++, `BooleanOptions::intersect` and `SectionOptions::intersect` also set the options of the
intersections (`max_pairs`, `angular_tol`), and `BooleanOptions::stop` and `SectionOptions::stop`
stop a long boolean, section or split on request (`cancelled`, the model as it was; see
[Stopping a long operation](12_cpp.md#stopping-a-long-operation)); they are not exposed in Python.

## Errors

A boolean raises `brep.BRepError` and leaves the model as it was: everything the operation added is
erased.

| `BuildErrc` | Cause |
|---|---|
| `invalid_id` | a dead shape; an operand without solid |
| `edge_off_surface` | an operand with a face whose wires go beyond the box of its surface, named: the intersections are not searched beyond the box |
| `non_generic_configuration` | an intersection that is singular (a tangency along a curve that ends where the surfaces cross) or not complete; coincident faces that cannot be imprinted; an edge lying on a face that cannot be given a pcurve on it; a section edge that splits no face and is not a tangency; a face without inside; faces that cannot be paired around an edge |
| `shell_not_closed`, `shell_not_orientable`, `zero_volume` | a shell of the result that is open, not orientable, or encloses no volume |
| `hole_outside_outer` | a cavity of the result outside every solid |

```{literalinclude} ../examples/booleans.py
:start-after: "# [error]"
:end-before: "# [/error]"
:dedent: 4
```

A face beyond the box of its surface does not come from the builders, which grow the box of a
plane, a cylinder or a cone to the wires and refuse the other surfaces
([Building shapes](02_building_shapes.md#the-box-of-the-surface)); it comes from a model edited by
hand, or from an old exact file whose face `read_brep` cannot grow. Such an operand is refused
before anything is done, rather than cut wrong:

```{literalinclude} ../examples/booleans.py
:start-after: "# [off_box]"
:end-before: "# [/off_box]"
:dedent: 4
```

The message gives the advice that applies: to read the model again with `read_brep` (which grows a
plane, a cylinder or a cone) or to build the shape again. `section`, `split`, `offset_solid` and
`make_thick` refuse it the same way, under their own names.

`section` and `split` do not roll back. `section` fails with `invalid_id` for a dead shape,
`null_surface` for a missing surface, and `edge_off_surface` as above. `split_face` fails with `invalid_id` for a dead face or a cut
without pcurve, `disconnected` when the cuts and the boundary do not form closed loops, and
`hole_outside_outer` when a loop is outside every outer loop.

## Limits

| Limit | Status |
|---|---|
| A tangency along a curve that ends where the surfaces cross (a branch point at the end of a tangent edge) is refused | below the target |
| Coincidence on a part of two faces: handled when the common region is made of Bézier patches of a B-spline face; refused when the knot lines of two B-splines cross in it, or when a patch crosses the other surface along the border by a tangency | below the target; OCCT does not see the partial contact at all |
| The confusion radius is fixed at 10 `tol`; there is no option for it | below the target; OCCT has an option (fuzzy value) |
| Faces exactly at the confusion radius from each other: the tests at the radius can contradict each other by rounding, and the operation is refused | below the target |
| Two cylinders whose axes are more than the confusion radius apart and nearly tangent along a generatrix are refused | below the target |
| Two solids whose faces are less than the confusion radius apart touch: stacked boxes 1 to 10 `tol` apart fuse into one solid | by design |
| Two faces whose gap grows from 0 to about ten times `tol` across them (a B-spline face parting slowly from a plane) may be taken as wholly coincident: the sliver between them, up to that thickness, is lost or kept, the face given that far off the true boundary; measured up to 8 `tol` with the default, up to 16 `tol` with `partial_coincidences=False` | below the target |
| A solid split by a surface stays one solid | OCCT does the same (`BOPAlgo_Splitter`) |
| A tangency is not followed on a surface without second derivatives (`OffsetSurface`): the operation is refused | below the target |
| Unification does not merge two faces a few tolerances apart | by design: OCCT merges them by raising the tolerances |
| An operand with a face whose wires go beyond the box of its surface is refused (`edge_off_surface`), not repaired; `check` does not report such a face | below the target |

The full list is on the page [Limits](../limits.md).

## See also

- [Booleans](../architecture/booleans.md): the algorithm (classification, section, split, the five
  steps of a boolean) and its decisions.
- [Tolerances](../concepts/tolerances.md): `tol` and the confusion radius.
- [Orientation](../concepts/orientation.md): the sense of the faces of a result.
- [Invariants and errors](../concepts/invariants_and_errors.md): `BuildErrc`, rollback.
- [Python reference](../reference/python.md): `fuse`, `cut`, `common`, `boolean`, `classify`,
  `section`, `split`, `split_face`, `unify_faces`.
