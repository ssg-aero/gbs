# How data exchange works

This page describes the STEP reader, the STEP writer, the IGES export and the exact files of a
model of the BREP kernel: their steps, their decisions and the reasons for them. The user's side is in the chapter
[Data exchange](../guide/11_data_exchange.md).

The code lives in `gbs-io/`, header-only:

| Header | Role |
|---|---|
| `step/p21.h` | the syntax of STEP files (ISO 10303-21, "Part 21"): lexer, parser, views on the instances |
| `step/units.h` | the units and the uncertainty of a representation context |
| `step/geometry.h` | the STEP curves and surfaces: definitions in their own parametrization, then gbs geometry |
| `step/reader.h` | the topology, the products and assemblies; `read_step`, `read_step_file` |
| `step/p21_writer.h` | the writing of Part 21 instances |
| `step/geometry_writer.h` | gbs curves and surfaces to STEP entities |
| `step/writer.h` | the topology, the parts and assemblies; `write_step`, `write_step_file` |
| `to_nurbs.h` | the approximation of any curve or surface by a B-spline, shared by STEP and IGES |
| `knot_cleanup.h` | the removal of short knot spans, shared by STEP and IGES |
| `iges.h`, `iges_brep.h` | the IGES writer, through libIGES |
| `brep_json.h` | the exact files of a model: `write_brep`, `read_brep` and their variants |

The STEP reader and writer, and the exact files, depend on nothing but gbs (RapidJSON, header-only, for the files). The IGES export depends on libIGES. The
conversion to NURBS, the knot cleanup and the files of curves and surfaces alone are described
with the geometry: [Export](../../geometry/algorithms/export.md).

## The STEP reader

### Two layers

The reader is made of two layers that do not know each other's work
(design note `step_pr01_p21.md` § 3).

1. **The syntax** (`p21.h`). A lexer cuts the text into tokens without copying it; a parser fills
   contiguous arrays (values, list items, decoded strings, instances, types); a last step indexes
   the instances by `#id` and by type. References are integers, resolved on demand: forward
   references are normal in Part 21. The instances are read through light views (`InstanceView`,
   `ValueView`, `ListView`), valid as long as the parsed file lives. A file of 9 MB and 200 000
   instances is parsed in 30 ms (same note, § 3.2).
2. **The interpretation** (`units.h`, `geometry.h`, `reader.h`). It reads the entities it knows
   through the views, and nothing else.

Errors take two forms. A syntax error returns a `P21Error` with its line and column: a file that
is not well formed has no useful partial reading, and `read_step` fails with `invalid_file`. A
content error (a value of another kind than expected, a dangling reference, an index out of
range) raises `P21AccessError` from the views; the interpretation catches it per entity and
reports it, which gives the partial import below.

The syntax layer is strict on the format and lenient on text. Strings are decoded to UTF-8
(`\X2\`, `\X4\`, `\S\`, `\X\`); a malformed escape stays as text, a byte that is not UTF-8 is read
as ISO 8859-1. Reals are read the same on every platform, whatever the locale: `from_chars`, or
`strtod_l` in the "C" locale with the libc++ of conda-forge, where `from_chars` on floating-point
numbers is not available (same note, § 3.5). Nesting is bounded to 256 levels, and the parser
uses an explicit stack, so that no file overflows the call stack.

### The algorithm

`read_step(m, text, options)`:

1. **Parse** the text. A syntax error fails with `invalid_file`, its line and column in the
   message.
2. **Check the unit and the options.** The target unit is `target_unit_mm`, or the unit of the
   model. A model that is not empty only reads files into its own unit (`invalid_options`); invalid
   face options fail (`invalid_options`). The sizes of the arenas of the model and its unit are
   recorded, for the rollback.
3. **Read the assemblies.** The products used by a `NEXT_ASSEMBLY_USAGE_OCCURRENCE` and not
   themselves components are the roots. Each is read with its components, recursively, the
   placements composed on the way.
4. **Read the representations not reached** by an assembly: parts on their own, files without
   assembly. A representation targeted by a `MAPPED_ITEM` or by a relationship with a
   transformation is read only as an instance.
5. **Read the roots outside any representation** (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`,
   `SHELL_BASED_SURFACE_MODEL` that no representation cites), in the first context of the file.
6. **Erase the shapes read but used only through moved copies**: the model keeps the instances.
7. **Return** the shape read, or a compound of the shapes read; no shape at all fails with
   `invalid_file`. The report gets the counts, the largest edge tolerance and the `check` of the
   result.

If step 3, 4 or 5 stops (strict mode, or invalid content outside any face), the arenas are rolled
back to their recorded sizes and the unit is restored: the model is left unchanged.

Each solid, shell and face goes through these steps
(design notes `step_pr06_topology.md` § 3, `step_pr07_seam.md` § 3.2, `step_pr08_occt_compare.md` § 3):

1. **Loops.** Each `EDGE_LOOP` gives its co-edges in the order and sense of its `ORIENTED_EDGE`
   entities; a bound of orientation `.F.` reverses the loop. A `VERTEX_LOOP` makes no wire; its
   vertex counts to bound the surface.
2. **Edges.** The parameters of the two vertices are found by inverting the STEP definition of
   the curve, in closed form for lines, conics and elementary surfaces, numerically for B-splines.
   No numerical projection is needed for an analytic curve. A closed edge (one vertex) covers a
   whole turn of a conic. When `same_sense` is `.F.`, or a trimmed curve runs backwards, the curve
   is reversed, so that its parameter grows from the first vertex to the second. The tolerance
   of the edge is raised to contain its vertices, up to `max_tolerance`. Vertices and edges are
   cached by `#id`: neighbouring faces share their edges as in the file, and a failed edge is
   tried once.
3. **Surface.** Points sampled on the loops (16 per edge) give the parameter box of the face
   (`parameter_box`): their extent plus a margin of 10 %, clamped to the natural domain (latitudes
   of a sphere, apex of a cone, the regular part of an offset). In an angular direction, a face
   that goes round its axis gets a whole turn, aligned on the seam edge of the file when there is
   one; any other face gets its angular extent, which avoids the seam (for instance
   [-20°, 30°]). A B-spline or a trimmed surface keeps its own domain. The definition then
   becomes a gbs surface on that box: a primitive, or an exact NURBS.
4. **Seam.** A face that goes round its axis without a seam edge gets one (below).
5. **Face.** `make_wire_ordered` builds the wires in the order of the file, an edge used twice
   (a seam) accepted. `make_face_use` builds the face, projects the pcurves and inserts the
   degenerate edges at the poles. If an edge strays from the surface beyond the accuracy of its
   pcurve, the face is built again with an accuracy ten times larger, up to `max_tolerance`. A
   face with no edge loop (none, or vertex loops only) covers its whole surface.
6. **Shell and solid.** The shell gathers the face uses; `make_solid` checks the volume and turns
   the shell outwards if needed. If a face of the shell failed, the solid is not made and the
   shell is returned in its place.

### Units

`read_units` reads the representation context: the SI units with any prefix, the units by
conversion (`'INCH'`, `'DEGREE'`), their simple and complex forms, and the uncertainty
(`distance_accuracy_value` first). The geometry reader applies the factors as it reads
(design note `step_pr04_geometry.md` § 3.3):

| Quantity | Conversion |
|---|---|
| coordinates, radii, the norm of a `VECTOR`, an offset distance | × the length factor |
| the semi-angle of a cone, the angular parameters of trims | × the angle factor, to radians |
| the parameters of a trimmed surface | by their nature: angle, length or none |
| the parameter of a line, B-spline knots | none |
| 2D entities (pcurves) | none: they live in the parameter space of their surface |

A context without unit is read as millimetres and radians. The unit of the model is set, and kept
in `Model::unitScale` (design note `step_pr06_topology.md` § 3.6).

### Analytic primitives and the parametrization of STEP

A STEP definition first stays in its own parametrization (`CurveDef`, `SurfaceDef`): infinite
lines, conics parametrized by the angle, lengths already converted. It evaluates points and
inverts a point to its parameters. Only when the range of an edge or the box of a face is known
does it become gbs geometry (design note `step_pr04_geometry.md` § 3.1).

| STEP | gbs |
|---|---|
| `LINE`, `CIRCLE`, `ELLIPSE` | `LineCurve`, `EllipseCurve`, over the range of the edge, in the parameters of the file |
| `PLANE`, `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`, `DEGENERATE_TOROIDAL_SURFACE` | `Plane`, `CylindricalSurface`, `ConicalSurface`, `SphericalSurface`, `ToroidalSurface`, over the box of the face |
| B-spline curves and surfaces (`BEZIER_*`, `UNIFORM_*`, `QUASI_UNIFORM_*` too, rational ones as complex instances) | `BSCurve`, `BSCurveRational`, `BSSurface`, `BSSurfaceRational`; unclamped knots are clamped by knot insertion, exactly |
| `SURFACE_OF_REVOLUTION`, `SURFACE_OF_LINEAR_EXTRUSION` | their exact NURBS |
| `COMPOSITE_CURVE` | its segments joined into one NURBS |
| `OFFSET_SURFACE` | on an elementary basis, the exact primitive of its regular part; on any other basis read, a `gbs.OffsetSurface` |

The first design converted every surface to an exact rational NURBS. It was revised before the
writer: a face that rests on a cylinder must be known as a cylinder to be written as one, and the
primitives of gbs have the parametrization of STEP, so that pcurves written from them are valid
as they are (design note `step_p1_primitives.md` § 3.4; `step_writer.md` § 12.1).

### Pcurves recomputed, never read

The pcurves of the file are never used: every pcurve is recomputed by projecting the 3D curve of
the edge on the surface of the face. The first design converted the elementary surfaces to NURBS,
whose parameters are not those of STEP, and many files hold no pcurves at all
(design note `step_reader.md` § 4). Since the primitives keep the parametrization of STEP, the
pcurves of a file would now be valid; using them "becomes possible, but is not done"
(design note `step_p1_primitives.md` § 3.4). The side of a seam is deduced from the neighbouring
co-edges, not from the pcurves of the file (design note `step_reader.md` § 13).

### Seams inserted

Many writers write a face that goes round its axis without a seam edge: a band of cylinder between
two circles, a spherical cap, a cone bounded by its base, a torus fillet or elbow. The surface of
gbs has a seam; the file has none. The reader inserts it
(design note `step_pr07_seam.md` § 3.2 and § 7):

1. Find the loops that wind about the axis (a cumulated angle of ±2π), in u or in v.
2. Choose the angle of the seam: the angle of a vertex of a winding loop if possible, to avoid a
   cut, otherwise one of 64 regular candidates; in all cases outside the angular extent of the
   holes.
3. On each winding loop, find the point at that angle: a vertex, or the point where an edge
   reaches it. That edge is cut there (`split_edge`). The cache of edges then maps the edge of
   the file to its pieces, so that a face read later receives both.
4. End the seam on the second loop (a band), or at the pole on the side of the face (a cap). Edges
   that pass through a pole are cut there first. A sphere whose loops are all holes gets a seam
   from pole to pole.
5. Build the seam edge as the exact iso line of the surface, and the wire as loop A, the seam,
   loop B, the seam reversed.

If the face still fails, the seam and the poles created are erased; the cuts stay, since the
other faces that share these edges already use them. A face whose loops wind in both directions
of a torus, more than two winding loops, and a single winding loop on a surface without pole (a
cylinder bounded by one circle) are not handled: the face fails.

### Sense of the faces

The geometry fixes the region of a face: the builder turns its outer loop counter-clockwise in
(u, v). `same_sense` fixes its normal: the face use returned is the one `same_sense` gives. The
two are compared, and their disagreements are counted (`sense_mismatches`), not repaired.

The first rule took the sense from the loops of the file. The comparison with OpenCascade found
that it writes, for the partial revolution of a circle, the loop of the toroidal face against the
rule of STEP; the face and its neighbouring disk then used their common circle in the same sense,
and the shell could not be oriented. OpenCascade's own reader repairs it with ShapeFix. With the
new rule, the shared edges are used in opposite senses as soon as the normals of the file are
consistent, whatever its loops (design note `step_pr08_occt_compare.md` § 3.4).

### Partial import and rollback

| Situation | Default | `strict` |
|---|---|---|
| an entity gbs does not read | reported in `unsupported`, the face that needs it in `failed` | fails with `unsupported_entity` |
| a face that cannot be built | left out and reported; its shell stays open; the solid is not made and the shell is returned in its place | fails with the code of the builder |
| a syntax error, a missing file, no shape | fails with `invalid_file` | the same |
| a model of another unit | fails with `invalid_options` | the same |

The reading is partial by default because a file in which one face out of a thousand fails is
still useful, and the report says exactly what is missing (design note `step_reader.md`
question 8). On any failure of the whole reading, the entities created are erased and the unit is
restored (`detail::arena_size` and `detail::rollback`, shared with the builders); the model is
left as it was (design note `step_pr06_topology.md` § 3.5 and § 7), the part keys of the
assemblies read given back (`Model::releasePartKeys`). The same rollback follows a stop asked by
the caller (`StepReadOptions::stop`, while the text is parsed, between two faces built, two instances placed
and along the final check: `cancelled`; design note `brep_cooperative_stop.md`); out of memory, the reading
fails the same way instead of letting the exception go on.

### What is refused, kept apart

`StepReadOptions::keep_refused` keeps the geometry of the entities refused in
`StepReadReport::refused`, a compound that is not part of `root`, and says what is kept of each in
`StepReadReport::failed_details` and `unsupported_details` (one `StepIssueDetail` per issue, so that
`StepIssue` keeps its three members). Design note `step_keep_refused.md`:

1. While the shape is read, each refusal is only noted: the entity, its issue, its context, the
   root item it belongs to. Nothing is kept yet, so that the identifiers of the shape read are the same
   with and without the option.
2. Once the root is made, the loops of each refused face are read again: the edges already read
   are taken as they are, the others read now. A free wire is made for each chain of edges that share
   their vertices. No vertex is merged and no tolerance raised on an entity of the shape read: an edge
   that needs a larger tolerance gets vertices of its own. The surface goes to the report, on the box
   of the edges found: the model has no free surface, and a face over that box would claim a region
   that is not known.
3. Each instance of the item keeps the copier that placed it; the entities kept are placed by the same
   copier, on the edges of that instance.
4. The shells of the voids of a refused solid are kept apart unless `root` holds them or their faces
   (a malformed file: the void is the outer shell, or takes its faces).
5. The entities made by the reading that neither `root` nor `refused` holds are erased. Without the
   option, or in strict mode where it has no effect, the edges read for a refused face and used by no
   other one stay in the model, outside of `root`, as before the option.

### Assemblies flattened, and their provenance

The model has no placements in its topology. An assembly is therefore flattened
(design notes `step_reader.md` question 7, `step_pr09_assemblies.md` § 3):

1. The shapes of a representation are read once, as **instances**: a shape and its placement.
   A `MAPPED_ITEM` gives the instances of the mapped representation, moved by the target composed
   with the inverse of the origin.
2. The placement of an occurrence comes from its `ITEM_DEFINED_TRANSFORMATION`, which brings
   `item_1` onto `item_2`: $F(\text{item}_2) \cdot F(\text{item}_1)^{-1}$, inverted when the child
   is `rep_2` and not `rep_1`.
3. The shape of a product is its own instances and those of its components, each placed by the
   placement accumulated so far. A product with components becomes a compound named after it,
   whose external identifier is the `#id` of its `PRODUCT_DEFINITION`. A part with a single shape
   returns that shape.
4. The first instance that is not moved is the shape read; every other one is a `copy_shape` of
   it. Copies share their pcurves with the original, since a rigid move does not change a
   parametrization.

Each part, sub-assembly and root records its **provenance**: `InstanceOf { part, place }`, an
attribute of the model next to the names and external identifiers. The key `part` is given by the
model (`Model::newPart`), one per `PRODUCT_DEFINITION` and per reading: the `#id` of the file would
let two readings in one model share keys by chance. The geometry stays copied: exploration,
`check`, volumes, bounding boxes and the IGES export are unchanged. The writer uses the provenance
to write each part once (design note `step_p2_instances.md` § 3). Instances placed by `MAPPED_ITEM`
carry no provenance. Assemblies deeper than 64 levels are refused, as a guard against cycles.

## The STEP writer

### The algorithm

`write_step(m, shapes, options)`:

1. **Check** that every shape is alive (`invalid_id`) and that the schema is AP214 or AP242
   (`invalid_file`). Fill the header: schema, author, organization, time stamp.
2. **Write the contexts**: the unit of the model, radians and steradians, the uncertainty (given,
   or a placeholder), the 2D context of the pcurves, the application and product contexts.
3. **Write each shape**: a solid, a shell or a face becomes a part, a compound an assembly; a wire,
   an edge or a vertex is skipped and listed. With `flatten`, every solid, shell and face goes
   into a single part.
4. **A part**: its surfaces first, since pcurves refer to them; then the vertices, the edges with
   their curve and pcurves, the loops, the faces, the shells and the solid; then the product
   (`PRODUCT`, `PRODUCT_DEFINITION_FORMATION`, `PRODUCT_DEFINITION`, `PRODUCT_DEFINITION_SHAPE`,
   `SHAPE_DEFINITION_REPRESENTATION`).
5. **An assembly**: each member as a part or a sub-assembly, then one occurrence per member.
6. **Finish**: the product category, the report, and the uncertainty computed, written over its
   placeholder.

Nothing is written on an error, and the model, passed as `const`, is never changed
(design note `step_wpr03_topology.md` § 3.4).

### Part 21

`P21Writer` numbers the instances in the order they are added, leaves first, so that the file has
no forward reference (design note `step_wpr01_p21_writer.md` § 3). Values are formatted when they
are created, and an invalid one (a real that is not finite, a reference `#0`) throws at once. The
parts of a complex instance are sorted in ASCII order, as Part 21 requires. Reals are written in
the shortest form that reads back exactly, always with a decimal point, whatever the locale.
Strings are written in pure ASCII, the other characters as `\X2\` or `\X4\`. Lines are cut near
80 columns, outside strings, for older readers.

### Geometry: exact, or approximated and counted

The writer keeps the parametrization of gbs everywhere: the pcurves of the model, in the
parameters of the surface of their face, are then valid in the file as they are
(design note `step_wpr02_geometry.md` § 3.1).

| gbs | STEP | |
|---|---|---|
| `LineCurve`, `EllipseCurve` | `LINE`, `CIRCLE` or `ELLIPSE` | exact |
| `Plane`, `CylindricalSurface`, `SphericalSurface` | `PLANE`, `CYLINDRICAL_SURFACE`, `SPHERICAL_SURFACE` | exact |
| `ConicalSurface` | `CONICAL_SURFACE`; a negative semi-angle as the same cone of positive angle, its axis turned over, its pcurves written in $(-u, -v)$ | exact |
| `ToroidalSurface` | `TOROIDAL_SURFACE`; when the minor radius exceeds the major one, `DEGENERATE_TOROIDAL_SURFACE`, `select_outer` given by the v range of the face | exact, unless the range covers both parts |
| B-spline curve | `B_SPLINE_CURVE_WITH_KNOTS`, a complex instance with `RATIONAL_B_SPLINE_CURVE` when rational (Cartesian poles and weights), restricted to $[u_1, u_2]$ by knot insertion | exact |
| B-spline surface | `B_SPLINE_SURFACE_WITH_KNOTS`, complex when rational, the grid of poles transposed to the order of STEP | exact |
| curve on a surface whose pcurve is an iso segment parametrized like the curve, on a primitive or a B-spline | the iso line: a line or circle of the primitive, an iso B-spline | exact |
| `OffsetSurface` | `OFFSET_SURFACE` of its basis, when the basis is written exactly, is C1 by its knots and is not the inner part of a torus | exact |
| 2D B-spline of degree 1 with two poles | 2D `LINE` | exact |
| anything else | a cubic B-spline interpolated at the curve's or surface's own parameters | approximated within `approx_tol`, counted |

Why each "anything else":

- **No other entity is written**: surfaces of revolution and of extrusion, trimmed curves and
  surfaces, polylines and composite curves are never written. The design approximates any
  geometry that is neither a primitive nor a B-spline, as the IGES export did; the alternative it
  rejected was to refuse the shape (design note `step_writer.md` § 0 and § 3.1). Preserving the
  parameters keeps the pcurves valid.
- **An offset whose basis is not C1 by its knots** (an inner knot repeated as many times as the
  degree: the NURBS of a circle, a sphere, a revolution) is approximated: such a basis is G1 but
  not C1, and OpenCascade refuses its `OFFSET_SURFACE` ("Offset with no C1 Surface"), losing the
  face. The writer aims to be read by CATIA, NX, Creo, SolidWorks and OpenCascade
  (design note `step_pr11_offset_surfaces.md` § 4).
- **The offset of the inner part of a self-intersecting torus** (the lemon) is approximated: gbs
  does not read it back (same note, § 4).
- **A self-intersecting torus whose face covers both its parts** is approximated: that is not one
  STEP surface (design note `step_wpr02_geometry.md` § 7, comment 2).
- **A curve on a surface that is not an exact iso line** is approximated: the 3D curve of such an
  edge exists only through its surface.

The approximation (`to_nurbs.h`) starts from 9 points and halves the spans where the deviation,
measured at the middle, the quarters and the top of the parabola through them, exceeds the
tolerance; for a surface, a row and a column of the grid. It stops at 16 384 spans for a curve and
512 per direction for a surface; an approximation still above the tolerance is counted in
`over_tolerance` (design note `step_wpr02_geometry.md` § 7, comment 1).

### Topology

| gbs | STEP |
|---|---|
| vertex | `VERTEX_POINT` |
| edge | `EDGE_CURVE(v1, v2, curve, .T.)`, the curve restricted to the edge; with its pcurves, a `SURFACE_CURVE`, or a `SEAM_CURVE` when a face uses it twice, the pcurve of the `Forward` use first; `master_representation` `.CURVE_3D.` |
| degenerate edge | left out: STEP has none, readers insert them back at the poles |
| co-edge | `ORIENTED_EDGE` |
| wire | `EDGE_LOOP` in the order of the co-edges; `FACE_OUTER_BOUND` for the first wire, `FACE_BOUND` for the holes |
| face and its use | `ADVANCED_FACE(bounds, surface, same_sense)`, `same_sense` true for a `Forward` use, bounds oriented as `same_sense`; a face used in both senses is written once, then as an `ORIENTED_FACE` |
| shell | `CLOSED_SHELL` when closed, `OPEN_SHELL` otherwise |
| solid | `MANIFOLD_SOLID_BREP`; with cavities, `BREP_WITH_VOIDS`, each cavity written turned outwards and used through `ORIENTED_CLOSED_SHELL(.F.)` |

The curve of an edge is restricted to its range because a reader finds the range of an edge by
projecting its vertices, which is ambiguous on a closed curve (design note `step_writer.md` § 3.2).
In the model, the outer loop of a face turns counter-clockwise in (u, v), around the normal of the
surface; STEP wants it counter-clockwise seen from the normal of the face. The loops are written
as they are, and a bound orientation `.F.` reverses them for a reversed use: that is how
OpenCascade writes them, and the reader of gbs reads it both ways (design note `step_writer.md`
§ 4.1). The 3D curve is the master of an edge with pcurves: declaring the first pcurve master made
OpenCascade rebuild the edge from that pcurve, fitted to the curve, instead of the exact curve
(design note `step_wpr03_topology.md` § 7, comment 2).

### Parts, assemblies, shared parts

A solid gives an `ADVANCED_BREP_SHAPE_REPRESENTATION`, a shell or a face a
`MANIFOLD_SURFACE_SHAPE_REPRESENTATION`; a part holding both gets a `SHAPE_REPRESENTATION` related
to one of each. A compound becomes an assembly: a `SHAPE_REPRESENTATION` of frames, and per member
a `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, an `ITEM_DEFINED_TRANSFORMATION` and a
`CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` with a `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`
whose `rep_1` is the child, as OpenCascade writes it (design note `step_wpr03_topology.md` § 3.3).

The members that are instances of a same part, with the same key and the same signature (numbers
of faces, edges and vertices), are written once. A moved instance is brought back to the
coordinates of its part by the inverse of its placement, on a working copy of the model: the model
itself stays `const`. The placement of an occurrence is $P_\text{parent}^{-1} \circ
P_\text{member}$, $P$ being the placements of provenance, the identity without one. A member
without provenance is a part of its own.

### Uncertainty

An uncertainty given is written as it is. Otherwise the writer computes it at the end, and writes
it over its placeholder (`P21Writer::replace`):

$$
\max\left(\varepsilon_\text{brep},\ \operatorname{median}(\text{tolerances}) + 2\,\delta_\text{knots},\ \delta_\text{approx}\right)
$$

with $\varepsilon_\text{brep}$ = `brep_default_tolerance` (1e-6), the median taken over the
vertices and edges written, $\delta_\text{knots}$ the largest deviation of the knot cleanup and
$\delta_\text{approx}$ that of the approximations. The first writer wrote 1e-6 whatever the model:
a box read with an uncertainty of 1e-3, all its edges at 1e-3, was written back with 1e-6, a
precision its geometry does not have. The median, unlike a maximum, is not moved by one raised
edge (design note `step_wpr03_topology.md` § 7, comment 1). The term $2\,\delta_\text{knots}$
covers an edge and its face, each cleaned on its own side (design note `export_knot_cleanup.md`
§ 4).

### Knot cleanup

A B-spline may carry very short knot spans: a knot one ulp from another after a cut, knots 1e-13
apart. For gbs the curve is valid. A CAD system that merges knots closer than its own tolerance
sees a multiplicity above degree + 1 and drops the entity: SolidWorks dropped a face so, without a
message (issue 213). `clean_knots` (`knot_cleanup.h`) removes them at export
(design note `export_knot_cleanup.md` § 3):

1. **Candidates**: a span whose points at its ends and quarters lie within `knot_tol` of one
   another (for a surface, those of each row of poles). A span short in parameter but long in
   space is not touched.
2. **Removal**: one knot is moved onto the other, the poles unchanged; an end of the domain never
   moves. At an end, the extra poles are dropped (exact); inside, the multiplicity reached is
   brought back by knot removal (algorithm A5.8 of *The NURBS Book*).
3. **Check**: the result is compared with the original over the window where it moved, both
   refined to the union of their knots; the largest distance between their poles bounds the
   deviation (convex hull; for a rational, a bound on the homogeneous poles). Beyond `knot_tol`,
   the removal is undone and the span kept (`kept_spans`).
4. A surface is cleaned along u then v, the tolerance shared. A pcurve is cleaned in the
   parameters of its surface scaled by $\sqrt{2}$ times the largest speeds $|S_u|$ and $|S_v|$
   sampled along it: an estimate. A knot vector that is not clamped is left as it is.

The cleanup is on by default, because a deviation below the declared uncertainty cannot be seen by
the reader, and the file becomes safe whatever its merging setting (same note, § 4). The knots
written are grouped by exact equality: two knots an ulp apart stay two knots, instead of being
merged into an invalid multiplicity by the writer itself (same note, § 5).

## The IGES export

`add_brep(writer, model, shape, name, options)` (design note `brep_pr09_iges.md`):

1. **Check the pcurves**: every co-edge of a face must have one (`missing_pcurve`), before
   anything is written.
2. **For each face**, write its surface as a 128 entity: the exact NURBS of a primitive
   (`ElementarySurface::to_nurbs`), a B-spline as it is, anything else interpolated within
   `approx_tol`; the knots cleaned.
3. **For each wire**, write a 142 entity on that surface: two 102 composite curves, one of the
   pcurves and one of the 3D curves, with a 126 NURBS curve per co-edge, in the order and the sense
   of the wire (a `Reversed` co-edge reversed). On a primitive other than a plane, the parameters of
   its NURBS are not those of the primitive: the pcurves are carried to them
   (`nurbs_parameters`) and interpolated within `approx_tol`, counted as approximated curves.
4. **Write the face** as a 144 entity: the 128, the 142 of the outer wire, those of the holes.
   Its label is the name of the face, or `name` followed by its rank; a name longer than 8
   characters is also written as a 406 entity of form 15.
5. **Write the free edges** of the shape as 126 curves.
6. **Raise the minimum resolution** of the file to the largest tolerance of the shape plus twice
   the deviation of the knot cleanup, and to the deviation of the approximations.

| Entity | Use |
|---|---|
| 144 (trimmed parametric surface) | one per face: the 128, the 142 of its outer wire, those of its holes |
| 128 (rational B-spline surface) | the surface of a face |
| 142 (curve on a parametric surface) | one per wire: the two 102 below |
| 102 (composite curve) | two per wire: the pcurves, the 3D curves |
| 126 (rational B-spline curve) | one per co-edge in each 102; free edges; a degenerate edge as a 126 of degree 1 reduced to its vertex |
| 406, form 15 (name property) | a name longer than the 8 columns of a label |

The decisions:

- **No BREP entities** (186 and the entities under it): they exist in the core of libIGES but are
  not exposed by its `DLL_IGES` API. Usual readers rebuild the topology by sewing; the round trip
  through OpenCascade checks it. The sense of the face uses is not written: a 144 has none, and
  the reader sews again (design note `brep_pr09_iges.md` § 3.1).
- **No 120 entity** (surface of revolution) in `add_brep`: the conventions of its parameters
  differ between readers, and approximating its generatrix would change its parametrization and
  invalidate the pcurves (same note, § 3.2).
- **Rational poles converted**: gbs stores homogeneous poles $(w x, w y, w z, w)$; libIGES expects
  Cartesian points and weights. Passing the homogeneous poles deformed a rational cylinder read
  back by OpenCascade (15 % of its area); with the conversion, its volume is exact to 4e-9 (same
  note, § 3.2).
- **Units**: the coordinates are converted from the unit of the model to that of the file (its
  units flag, millimetres by default), then multiplied by `scale`; parameters and pcurves never
  are (same note, § 7, comment 1).

## Exact files of a model

`gbs-io/brep_json.h` saves a `Model` and reads it back as it was, for an application that keeps
identifiers of entities in its own document (design note
[`io_brep_json.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/io_brep_json.md), in French). STEP
cannot: its writer writes roots only and renumbers, its reader orders the shapes, splits edges
at seams and recomputes the pcurves. STEP is for exchange, this format for the document of a gbs
application.

### JSON rather than a binary format

The note measured three models (Release, the best of five runs): the JSON is 0.6 to 0.9 times
the size of the STEP file, and is written and read at 0.35 to 0.55 GB/s, a part of 50,000 faces
in less than a hundred milliseconds each way; reading it costs 100 to 400 times less than reading
the STEP file of the same part. A binary format would be 2.5 times smaller, but the JSON
compressed by the application is smaller still. JSON gives a text that one reads and compares, that
Python's `json` opens (standard JSON: no NaN or infinity, UTF-8 checked), a version and explicit
keys, and a parser without recursion; a binary format would be a second format to specify and to
check against hostile input.

### The format, version 1

An object with these members, all required, no other:

| Member | Value |
|---|---|
| `format` | `"gbs-brep"` |
| `version` | 1 |
| `real` | `"double"` or `"float"`, the `T` of the model; a model is read in its own type only |
| `unit_scale` | millimetres per unit of the model, finite and > 0 |
| `next_part` | the key `newPart()` gives next, from 1 to 2⁶³ |
| `geometry` | the curves and surfaces, each once; a geometry cites only geometries before it |
| `vertices`, `edges`, `wires`, `faces`, `shells`, `solids`, `compounds` | one array per table, at the index of each entity: its object, or `null` for a dead one |

An identifier is the index of an entity in its table, alive or dead, or `null` for an invalid
one; an orientation is `"F"` or `"R"`. A live entity carries its `name`, `external_id` and
`instance` (a part key and a placement) only when it has them. A geometry is an object
`{"type", "dim", …}`: B-spline and NURBS curves and surfaces (rational poles written homogeneous,
as gbs holds them), `line`, `ellipse`, the five elementary surfaces, trimmed, composite, reversed,
reparametrized, extended and offset curves, curves on surfaces, moved curves and surfaces,
surfaces of revolution, offset surfaces and the seamless view of a closed face. Reals are written
in the shortest decimal form that reads back to the same bits. Any change of the format takes a
new version; a newer reader reads every older version.

### Exactness

- **Identifiers.** The tables keep their sizes and their holes: a dead entity is read back dead,
  so every identifier is that of the model written, without renumbering. The identifiers stored
  in the entities are written as they are, also towards a dead entity (`erase` does not
  cascade); one beyond its table is refused at writing (`InvalidId`). `write_brep_compact` writes
  the model as `compact()` makes it, and returns its `IdRemap`.
- **Sharing.** A geometry is identified by the address of its object: an object held by several
  entities, or cited by another geometry, is written once and read back as one `shared_ptr`. Two
  equal objects that are distinct stay distinct.
- **Classes.** The exact dynamic type is recognized, not a base: a class derived from a B-spline
  is not written as a B-spline. Where a constructor would not give back what it is given, the
  data are written as gbs holds them: homogeneous poles, the four vectors of the frame of a
  primitive (that of a moved primitive is not exactly orthonormal), the box of a primitive set
  after its construction, the direction of a 3D offset curve (taken as it is by the constructor
  `CurveOffset3D(…, gbs::unit_direction)`: normalizing a unit vector again changes it by an ulp
  for a third of the directions). The old `Line` and `Circle`, whose constructors normalize, a
  class of an application and the internal classes of computation are refused
  (`UnsupportedEntity`).
- **Reals.** Bit for bit for every finite double, subnormals and −0 included; a number that is
  not finite is refused at writing, with the entity that holds it.
- **Determinism.** The same model gives the same text, byte for byte: entities in the order of
  the tables, geometries in the order the entities meet them, never by address. Writing is a
  function of the `const` model alone: several threads can write one model at once.

### Reading a hostile file

Nothing is believed before it is checked:

- the parser is iterative (a million nested brackets is a syntax error, not a stack overflow),
  checks UTF-8 and refuses a NUL byte;
- the schema is strict: each object has its members only, each once, the required ones present,
  each of its JSON type; an unknown member is an error, so a typing error does not lose a name in
  silence;
- an identifier is `null` or below the size of its table (the sizes are read before the
  entities); a geometry cites only a geometry before it, never itself: no cycle, no recursion at
  reading; a reference is of the right kind ("a 3D curve expected, geometry 36 is a 3D surface");
- geometry is nested 256 levels deep at most (`brep_json_max_depth`): what goes through a
  geometry recurses once per level (the writer, `equal`, evaluation, destruction), and a chain of
  2,000 reversed curves, a file of 93 kB, overflowed the stack of a thread when written again;
- a B-spline has degree 24 at most (`brep_json_max_degree`, the bound of version 1 of the
  format); its knots are finite and in order, in the right number, checked before the
  constructor. The bound was set when gbs evaluated a degree above 24 by a recursion whose cost
  doubled with each degree, hours per point at degree 40; the evaluation is now O(p²) at every
  degree (0.7 µs a point at degree 40, see [Evaluation and knots](../../geometry/algorithms/evaluation_and_knots.md)),
  and the messages of the refusal still give the old reason. Raising the bound is a decision of
  its own (design note `bspline_high_degree_eval.md` § 10, point 4);
- each piece of a composite curve has increasing bounds (`CurveComposite` looks its piece up in
  increasing parameters); `CurveComposite::value` also keeps the index of its piece inside its
  list for a parameter rounded under its start;
- the reals of a `float` model are checked in the range of `float` before conversion; a name is
  non-empty UTF-8 (checked here too: `read_brep_value` may get a document parsed without that
  check); a part key lies between 1 and `next_part − 1`;
- the other invariants are checked by the constructors of gbs, whose refusal becomes an
  `InvalidFile` at that geometry.

The bounds hold at writing too: a model that the reader would refuse is not written. The version
is checked before anything else, since a newer file may hold what this reader does not know
(`UnsupportedVersion`). The model read is one that the API of `Model` could have built, not a
valid solid: the reading does not run `check`, as `Model::add` does not. The tests run 3,000
randomly damaged texts (read, or refused by a `BuildError`, never an exception), every prefix of a
text, 22 corrupt values each at its place, and run under AddressSanitizer and
UndefinedBehaviorSanitizer by hand (not in the continuous integration).

### Equality

`gbs::brep::equal(a, b)` and `first_difference(a, b)` (`gbs-brep/equal.h`) compare two models
without going through the writer: the tables (sizes, live entries, every field, every real bit for
bit), the attributes, the next part key, the unit, the geometry (the same exact class, its
defining data bit for bit, and its values and derivatives at sample parameters), and the sharing
(the pairs of objects met form a bijection). A model and its copy are equal; a model read back
is equal to the model written. A mutation of the reader that forgets the bounds of a curve makes
two tests fail: the equality sees what the writer and the reader would lose together.

### Not covered

Writing a part of a model (copy the shapes into a new model with `copy_shape`), saving by
increments, compression, `long double`, and the classes refused above. The writer and the reader
of exact files do not take the cooperative stop of the long operations yet (`StopRequested`,
design note `brep_cooperative_stop.md`); the points where it will be asked are in place (each
entity, each geometry).

## Entities

### Read

| Family | Entities |
|---|---|
| points, frames | `CARTESIAN_POINT`, `DIRECTION`, `VECTOR`, `AXIS1_PLACEMENT`, `AXIS2_PLACEMENT_2D`, `AXIS2_PLACEMENT_3D` (made orthonormal) |
| curves | `LINE`, `CIRCLE`, `ELLIPSE`; `B_SPLINE_CURVE_WITH_KNOTS`, `BEZIER_CURVE`, `UNIFORM_CURVE`, `QUASI_UNIFORM_CURVE`, `RATIONAL_B_SPLINE_CURVE`; `POLYLINE`; `TRIMMED_CURVE`; `COMPOSITE_CURVE`, `COMPOSITE_CURVE_SEGMENT`; `SURFACE_CURVE`, `SEAM_CURVE`, `INTERSECTION_CURVE` (their 3D curve only) |
| surfaces | `PLANE`, `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`, `DEGENERATE_TOROIDAL_SURFACE`; `B_SPLINE_SURFACE_WITH_KNOTS`, `BEZIER_SURFACE`, `UNIFORM_SURFACE`, `QUASI_UNIFORM_SURFACE`, `RATIONAL_B_SPLINE_SURFACE`; `SURFACE_OF_REVOLUTION`, `SURFACE_OF_LINEAR_EXTRUSION`; `RECTANGULAR_TRIMMED_SURFACE`; `OFFSET_SURFACE` |
| topology | `VERTEX_POINT`, `EDGE_CURVE`, `ORIENTED_EDGE`, `EDGE_LOOP`, `VERTEX_LOOP`, `FACE_BOUND`, `FACE_OUTER_BOUND`, `ADVANCED_FACE`, `FACE_SURFACE`, `ORIENTED_FACE`, `CLOSED_SHELL`, `OPEN_SHELL`, `ORIENTED_CLOSED_SHELL`, `ORIENTED_OPEN_SHELL`, `MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, `SHELL_BASED_SURFACE_MODEL` |
| representations, products | `ADVANCED_BREP_SHAPE_REPRESENTATION`, `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, `SHAPE_REPRESENTATION`, `SHAPE_REPRESENTATION_RELATIONSHIP`, `SHAPE_DEFINITION_REPRESENTATION`, `PRODUCT_DEFINITION_SHAPE`, `PRODUCT_DEFINITION`, `PRODUCT_DEFINITION_FORMATION`, `PRODUCT` |
| assemblies | `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`, `ITEM_DEFINED_TRANSFORMATION`, `MAPPED_ITEM`, `REPRESENTATION_MAP` |
| units, uncertainty | `GEOMETRIC_REPRESENTATION_CONTEXT`, `GLOBAL_UNIT_ASSIGNED_CONTEXT`, `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`, `SI_UNIT`, `CONVERSION_BASED_UNIT`, `MEASURE_WITH_UNIT` and its length and angle forms, `UNCERTAINTY_MEASURE_WITH_UNIT` |

The schema of the file is not checked: AP203 (`CONFIG_CONTROL_DESIGN`), AP214
(`AUTOMOTIVE_DESIGN`) and the BREP part of AP242 are read alike; the rest of AP242 is ignored
(design note `step_pr06_topology.md` § 3.7).

### Written

| Family | Entities |
|---|---|
| header | `FILE_DESCRIPTION`, `FILE_NAME` (UTC time stamp, author, organization, `'gbs'` as preprocessor and originating system), `FILE_SCHEMA` AP214 or AP242 |
| contexts | `APPLICATION_CONTEXT`, `APPLICATION_PROTOCOL_DEFINITION`, `PRODUCT_CONTEXT`, `PRODUCT_DEFINITION_CONTEXT`, `PRODUCT_RELATED_PRODUCT_CATEGORY`; a complex `GEOMETRIC_REPRESENTATION_CONTEXT` with its units and uncertainty; `PARAMETRIC_REPRESENTATION_CONTEXT` for the pcurves |
| units | `SI_UNIT` for 1, 10, 1000 and 0.001 mm per unit; `CONVERSION_BASED_UNIT` `'INCH'`, `'FOOT'` or `'MODEL UNIT'` otherwise; radian, steradian; `UNCERTAINTY_MEASURE_WITH_UNIT` |
| geometry | `CARTESIAN_POINT`, `DIRECTION`, `VECTOR`, `AXIS2_PLACEMENT_3D`; `LINE` (3D and 2D), `CIRCLE`, `ELLIPSE`; `B_SPLINE_CURVE_WITH_KNOTS` and its rational complex instance; `B_SPLINE_SURFACE_WITH_KNOTS` and its rational complex instance; `PLANE`, `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`, `DEGENERATE_TOROIDAL_SURFACE`; `OFFSET_SURFACE`; `PCURVE`, `DEFINITIONAL_REPRESENTATION`, `SURFACE_CURVE`, `SEAM_CURVE` |
| topology | `VERTEX_POINT`, `EDGE_CURVE`, `ORIENTED_EDGE`, `EDGE_LOOP`, `FACE_OUTER_BOUND`, `FACE_BOUND`, `ADVANCED_FACE`, `ORIENTED_FACE`, `CLOSED_SHELL`, `OPEN_SHELL`, `MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, `ORIENTED_CLOSED_SHELL`, `SHELL_BASED_SURFACE_MODEL` |
| parts, assemblies | `ADVANCED_BREP_SHAPE_REPRESENTATION`, `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, `SHAPE_REPRESENTATION`, `SHAPE_REPRESENTATION_RELATIONSHIP`, `PRODUCT`, `PRODUCT_DEFINITION_FORMATION`, `PRODUCT_DEFINITION`, `PRODUCT_DEFINITION_SHAPE`, `SHAPE_DEFINITION_REPRESENTATION`, `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, `ITEM_DEFINED_TRANSFORMATION`, `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`, `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` |

### Not supported

| Entity or feature | Reading | Writing |
|---|---|---|
| `HYPERBOLA`, `PARABOLA`, `OFFSET_CURVE_3D` | unsupported: the face fails | never produced |
| `PCURVE` as the curve of an edge, `BOUNDED_PCURVE`, a `TRIMMED_CURVE` of a trimmed curve | unsupported | — |
| `SURFACE_REPLICA`, `CURVE_BOUNDED_SURFACE` | unsupported | — |
| `OFFSET_SURFACE` of the inner part of a degenerate torus, of a null radius | unsupported, or an error of the face | approximated |
| `FACETED_BREP`, `POLY_LOOP` | reported, not read | — |
| `SURFACE_OF_REVOLUTION`, `SURFACE_OF_LINEAR_EXTRUSION`, `TRIMMED_CURVE`, `RECTANGULAR_TRIMMED_SURFACE`, `POLYLINE`, `COMPOSITE_CURVE` | read | not written: approximated |
| colors (`STYLED_ITEM`), layers, PMI, validation properties, AP242 tessellated shapes | ignored | not written |
| AP203 | read | refused (`invalid_file`) |
| wires, edges and vertices alone | — | skipped, listed in `skipped` |
| `VERTEX_LOOP`, degenerate edges | read (a degenerate edge is inserted) | not written |

## Known limits

| Limit | Status | Source |
|---|---|---|
| A face whose loops wind in both directions of a torus, without seam edge, fails | below the target | design note `step_pr07_seam.md` § 7, comment 4 |
| More than two winding loops; a single winding loop on a surface without pole | below the target | design note `step_pr07_seam.md` § 3.2 |
| The entities of the table above are not read: the faces on them fail | below the target | design notes `step_reader.md` § 13, `step_pr11_offset_surfaces.md` § 8 |
| Colors, layers, PMI, tessellated shapes neither read nor written | below the target | design notes `step_reader.md` § 1.2, `step_writer.md` § 1.2 |
| The pcurves of the file are recomputed, never read | below the target (a cost) | design note `step_p1_primitives.md` § 3.4 |
| `RECTANGULAR_TRIMMED_SURFACE`: its senses choose the arc, they do not turn the parametrization over | below the target; OpenCascade does the same | design note `step_pr04_geometry.md` § 7, comment 2 |
| The offset of a trimmed surface keeps the parametrization of its basis | below the target; OpenCascade does the same | design note `step_pr11_offset_surfaces.md` § 2 |
| A vertex or an edge beyond `max_tolerance` (1e-2) from its curve or surface fails: the offset solids of OpenCascade's `PerformBySimple` (tolerances of 0.2 to 0.7) are not readable | below the target | design note `step_pr11_offset_surfaces.md` § 6 |
| Assemblies are flattened: the geometry is copied for each instance | below the target | design notes `step_reader.md` question 7, `step_p2_instances.md` § 3.1 |
| Instances placed by `MAPPED_ITEM` carry no provenance, and are written back as separate parts | below the target | design notes `step_p2_instances.md` § 3.4, `step_writer.md` § 13 |
| Part keys are per reading: two readings of a file give two parts | by design | design note `step_p2_instances.md` § 3.2 |
| AP203 is not written | below the target | design note `step_writer.md` question 7 |
| An offset whose basis is not C1 by its knots is approximated at writing | below the target; OpenCascade refuses such an `OFFSET_SURFACE` | design note `step_pr11_offset_surfaces.md` § 4 |
| A self-intersecting torus whose face covers both parts is approximated | below the target | design note `step_wpr02_geometry.md` § 7, comment 2 |
| Surfaces of revolution and extrusion, curves on surfaces off their iso lines are approximated at writing, in STEP and IGES; the pcurves on non-planar primitives are approximated in IGES | below the target | design notes `step_wpr02_geometry.md` § 3.1, `brep_pr09_iges.md` § 7, comment 3 |
| Free wires, edges and vertices are not written to STEP | below the target | design note `step_writer.md` question 8 |
| IGES: no BREP entities, the sense of the faces is not written, labels of 8 characters; the reader gives the geometry only (curves, surfaces, trimmed surfaces as NURBS), not faces or solids (no 186) | below the target | design notes `brep_pr09_iges.md` § 3.1 and § 4, `iges_reader.md` § 2 |
| Knot cleanup: an unclamped knot vector is left as it is; the deviation of a pcurve is an estimate; a pcurve along which the surface does not move in one direction is left as it is | below the target | design note `export_knot_cleanup.md` § 3, points 5 and 6 |
| STEP and IGES files are written in place, not through a temporary file | below the target | design note `base_utilities.md` § 7 |
| Exact files: read by gbs only, the whole model at once, no compression; a B-spline above degree 24 or geometry deeper than 256 levels is refused | by design | design note `io_brep_json.md` § 11, § 13 |
| Exact files written before the elementary surfaces were unbounded (#263): `read_brep` grows the box of a plane, a cylinder or a cone whose face runs beyond it (`Reader::grow_boxes`, the rule of `make_face`), the only case where the model read is not `brep::equal` to the one written. A face beyond a closed direction, a sphere, a B-spline, or a cone past its apex, is read as written; the booleans refuse it | by design | design note `brep_silent_wrong_results.md` § 2.2 |

## Comparison with OpenCascade

The reader and the writer are compared with those of OpenCascade in the job `occt` of the
continuous integration (Linux, `gbs-occt/tests`). This is a comparison, not a reference: the
target is the quality of CATIA and SolidWorks.

- **Reading** (design note `step_pr08_occt_compare.md`): 20 shapes are built by OpenCascade
  (primitives, booleans, fillets, revolutions, extrusions, a loft, a tilted torus, a sphere
  drilled through its poles, a partial torus), written by `STEPControl_Writer` (AP214), then read
  by gbs and by `STEPControl_Reader`. gbs must read everything (no failure, nothing unsupported,
  `check` valid); the numbers of faces, non-degenerate edges, vertices and solids must match, and
  the volumes agree to 2e-3 (5e-3 for the fillets and the loft). The comparison found four defects
  of gbs, all corrected: a whole sphere written as one `VERTEX_LOOP`, a seam elsewhere than at 0, a
  pcurve 1e-13 outside its rectangle, a loop written against `same_sense`. Two files written by
  OpenCascade are kept in `tests/in/step` to test these corrections without OpenCascade.
- **Double round trip** (design note `step_wpr04_occt_python.md` § 2): the same 20 shapes go
  OpenCascade → STEP → gbs → STEP → OpenCascade. The shape read by OpenCascade must be valid for
  `BRepCheck_Analyzer`, with the same counts and volume, and gbs approximates nothing. An assembly
  with a part instanced three times and a sub-assembly is written by gbs with two solids, and read
  back by OpenCascade with the same four solids, volume and bounding box. `STEPControl_Reader`
  applies its ShapeFix by default, so the validity is measured after it; the identical counts and
  volumes show that it had nothing to rebuild.
- **IGES** (design note `brep_pr09_iges.md` § 5): a box and a rational cylinder written by gbs are
  read by `IGESControl_Reader`, sewn by `BRepBuilderAPI_Sewing`; the faces are valid, the shell
  closed, the volume exact to 1e-6 (4e-9 measured on the cylinder).
- **Where the two differ**: OpenCascade writes, for the partial revolution of a circle, a loop
  against `same_sense`, and repairs it when reading with ShapeFix; gbs reads it valid without
  repair, by its rule on the sense of faces. OpenCascade's `BRepGProp` gives an area 7 % short on a
  nearly folded offset surface of an extrusion, where gbs and the polyhedral area of OpenCascade's
  own points agree (design note `step_pr11_offset_surfaces.md` § 6).

## Design notes

- [step_reader.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_reader.md),
  [step_writer.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_writer.md):
  the design of the reader and the writer.
- Reader: [step_pr01_p21.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr01_p21.md),
  [step_pr04_geometry.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr04_geometry.md),
  [step_pr05_ordered_wire.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr05_ordered_wire.md),
  [step_pr06_topology.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr06_topology.md),
  [step_pr07_seam.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr07_seam.md),
  [step_pr08_occt_compare.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr08_occt_compare.md),
  [step_pr09_assemblies.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr09_assemblies.md),
  [step_pr10_python.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr10_python.md),
  [step_pr11_offset_surfaces.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_pr11_offset_surfaces.md).
- Primitives and instances: [step_p1_primitives.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_p1_primitives.md),
  [step_p2_instances.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_p2_instances.md).
- Writer: [step_wpr01_p21_writer.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_wpr01_p21_writer.md),
  [step_wpr02_geometry.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_wpr02_geometry.md),
  [step_wpr03_topology.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_wpr03_topology.md),
  [step_wpr04_occt_python.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/step_wpr04_occt_python.md).
- IGES and knots: [brep_pr09_iges.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr09_iges.md),
  [export_knot_cleanup.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/export_knot_cleanup.md).
- Exact files: [io_brep_json.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/io_brep_json.md).

## See also

- [Data exchange](../guide/11_data_exchange.md), the chapter of the guide.
- [Pcurves](../concepts/pcurves.md), [Tolerances](../concepts/tolerances.md),
  [Orientation](../concepts/orientation.md).
- [Builders and sewing](builders_and_sewing.md): `make_wire_ordered`, `make_face_use`.
- [Known limits](../limits.md).
