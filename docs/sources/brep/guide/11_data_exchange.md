# Data exchange

This chapter moves shapes in and out of gbs. STEP files are read into a model and written from
it, shapes are exported to IGES, polygon meshes go through OBJ files, and a whole model is saved
to an exact file of gbs and read back as it was.

| Format | Read | Written | Functions |
|---|---|---|---|
| STEP (AP203, AP214, the BREP part of AP242) | yes | AP214 or AP242 | `brep.read_step`, `brep.read_step_text`, `brep.write_step`, `brep.write_step_text` |
| IGES | no | faces as trimmed surfaces | `gbs.IgesWriter`, its method `add_brep` |
| OBJ of a polygon mesh | yes | yes | `brep.read_obj`, `brep.read_obj_text`, `brep.write_obj`, `brep.write_obj_text` |
| STL and OBJ of the mesh of a shape | no | yes | `brep.write_stl`, `brep.write_obj`: see [Meshing](10_meshing.md) |
| Exact file of a model (JSON, gbs only) | yes | yes | `brep.write_brep`, `brep.write_brep_text`, `brep.write_brep_compact_text`, `brep.read_brep`, `brep.read_brep_text` |

```{image} ../images/dx_assembly.png
:alt: The three solids of a STEP assembly: the two instances of the part BOX in blue, the cylinder in orange
```

Every line of code below comes from the script
[`exchange.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/exchange.py),
which the tests run. It reads the STEP files of the test suite, in the folder
[`tests/in/step`](https://github.com/ssg-aero/gbs/tree/master/tests/in/step) of the repository.
Two helpers recur:

```{literalinclude} ../examples/exchange.py
:pyobject: volume
```

```{literalinclude} ../examples/exchange.py
:pyobject: seam_edges
```

## Reading a STEP file

`read_step` reads the BREP shapes of a STEP file into a model. It returns the root shape and a
report. One shape is returned as it is; several are returned in a compound.

```{literalinclude} ../examples/exchange.py
:start-after: "# [read]"
:end-before: "# [/read]"
:dedent: 4
```

The path may be a string or a `pathlib.Path`. `read_step_text` does the same from the content of
a file, with the same options.

The solids (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`), the shells of surface models
(`SHELL_BASED_SURFACE_MODEL`) and their faces are read from every shape representation of the
file. The topology of the file is taken as it is, without sewing: vertices, edges, faces and
shells are shared by their `#id`, as in the file.

Names and identifiers come along. The name of the product goes to the root shape, the non-empty
name of a face, an edge, a shell or a solid goes to that entity. The `#id` of each topological
entity read is its external identifier:

```{literalinclude} ../examples/exchange.py
:start-after: "# [names]"
:end-before: "# [/names]"
:dedent: 4
```

### The read report

| Field | Meaning |
|---|---|
| `schemas` | the schemas of the `FILE_SCHEMA` of the file |
| `length_unit`, `angle_unit` | the units of the file, as named there (`MILLI METRE`, `INCH`, `RADIAN`, `DEGREE`...) |
| `length_factor` | the factor applied to the lengths of the file: 25.4 for a file in inches read in millimetres |
| `file_tolerance` | the uncertainty of the file, in the unit of the model; `None` if the file has none |
| `solids`, `shells`, `faces`, `edges`, `vertices` | the counts of the shape returned, degenerate edges included |
| `unsupported` | the entities skipped, a list of `StepIssue` |
| `failed` | the faces and solids not built, a list of `StepIssue` |
| `max_tolerance` | the largest edge tolerance of the result |
| `raised_tolerances` | the number of edges whose tolerance had to exceed the uncertainty of the file |
| `sense_mismatches` | the number of faces whose loops run against the `same_sense` of their `ADVANCED_FACE` |
| `check` | the result of `check` on the shape returned ([Checking and editing](04_checking_and_editing.md)) |
| `unsupported_details`, `failed_details` | one `StepIssueDetail` per entry of `unsupported` and `failed`, at the same index |
| `refused` | with `keep_refused`, the compound of what is kept of the entities refused; `None` otherwise |

A `StepIssue` has the `id` of the entity, its STEP `type` and a `message` that gives the cause. The
rest is in a `StepIssueDetail`, at the same index in `failed_details` (for `failed`) and
`unsupported_details` (for `unsupported`): the `code` of the cause, a `BuildErrc`; `deviation`, the
distance that caused the refusal, NaN when it is not measured; `kept`, what the model holds of the
entity: for a solid, the shell returned in its place; for the faces and edges, see
[Keeping what is refused](#keeping-what-is-refused).

The vertices and edges take the uncertainty of the file as tolerance, `brep_default_tolerance`
(1e-6) at least: 1e-6 for the box above, whose file says 1e-7. An edge is raised to contain its
vertices; when that goes beyond the uncertainty of the file, it is counted in
`raised_tolerances`. A high count, or a `max_tolerance` far above `file_tolerance`, marks a file
whose geometry is less accurate than it claims.

`sense_mismatches` counts, it does not repair. The geometry fixes the region of a face, and
`same_sense` fixes its normal. Some writers, OpenCascade among them, write loops against
`same_sense`: the file `occt_partial_torus.stp`, written by OpenCascade, gives one mismatch and a
valid solid.

### Units

The lengths are converted to the unit of the model. A new model is in millimetres. On an empty
model, `target_unit_mm` sets the unit instead: the length of the unit of the model, in
millimetres.

```{literalinclude} ../examples/exchange.py
:start-after: "# [units]"
:end-before: "# [/units]"
:dedent: 4
```

```{image} ../images/dx_plate_inch.png
:alt: A plate of 4 by 2 inches with a hole, read from a STEP file in inches
```

The plate of `plate_inch.stp` is 4 by 2 inches. Read in millimetres, it measures 101.6 by 50.8;
read in inches, 4 by 2. `unit_scale` gives the unit of a model in millimetres. A file is read into
a non-empty model only in the unit of that model: a `target_unit_mm` that differs from it fails
with `invalid_file`. Angles are converted to radians; `cone.stp` gives its semi-angle in degrees,
and its report says `DEGREE`.

### Geometry: analytic surfaces, recomputed pcurves, inserted seams

Lines, circles, ellipses, planes, cylinders, cones, spheres and tori stay analytic: they become the
primitives of gbs (`LineCurve`, `EllipseCurve`, `Plane`, `CylindricalSurface`, `ConicalSurface`,
`SphericalSurface`, `ToroidalSurface`), with the parametrization of STEP. B-spline curves and
surfaces, surfaces of revolution and of linear extrusion become exact NURBS. An `OFFSET_SURFACE`
is read on any of these bases: on its regular part, the offset of a plane, cylinder, cone, sphere
or torus is a primitive again; the others become a `gbs.OffsetSurface`.

The pcurves of the file are never used: each pcurve is recomputed by projection of the edge on
the surface of its face ([Pcurves](../concepts/pcurves.md)). The surface of each face is bounded
by its edges, with a margin.

STEP has no degenerate edge. A sphere bounded by its seam alone (`sphere.stp`) has one edge in the
file; the model read has three, the seam and a degenerate edge at each pole.

Many writers do not write a seam edge: a band of cylinder bounded by two circles, a spherical cap
bounded by one circle, a torus elbow bounded by its two end circles. The reader inserts the seam,
and cuts the edges of the file where the seam meets them:

```{literalinclude} ../examples/exchange.py
:start-after: "# [elbow]"
:end-before: "# [/elbow]"
:dedent: 4
```

```{image} ../images/dx_torus_elbow.png
:alt: A quarter of a torus closed by two disks; the seam inserted by the reader in red along the outer equator
```

The file `torus_elbow.stp` has no `SEAM_CURVE`: its toroidal face is bounded by two circles. The
toroidal face read has a seam (in red), an iso line of the torus, used twice by its wire.

### Partial import and strict mode

By default, the reading is partial. A face that cannot be built is left out and reported; its shell
stays open, and the solid is not made: the shell is returned in its place.

```{literalinclude} ../examples/exchange.py
:start-after: "# [partial]"
:end-before: "# [/partial]"
:dedent: 4
```

```{image} ../images/dx_partial.png
:alt: The open shell of five faces returned for a box whose top face lies on an unsupported surface
```

The top face of `box_unsupported_face.stp` lies on a `SURFACE_REPLICA`, which gbs does not read.
The report names the surface (`unsupported`), then the face and the solid (`failed`). The five
other faces are read, and `check` finds the open shell valid.

With `strict=True`, the first entity or face that cannot be read fails the whole reading, and the
model is left as it was:

```{literalinclude} ../examples/exchange.py
:start-after: "# [strict]"
:end-before: "# [/strict]"
:dedent: 4
```

### Keeping what is refused

A face left out leaves a hole, and the shape read does not show what was there. With
`keep_refused=True`, the geometry of the faces and edges refused is kept as well, beside the shape
read: `report.refused` is a compound of it, to display apart or to repair.
Here the top face of a box lies on a plane 0.5 above its edges:

```{literalinclude} ../examples/exchange.py
:start-after: "# [refused]"
:end-before: "# [/refused]"
:dedent: 4
```

```{image} ../images/dx_refused.png
:alt: The open shell read, in grey; apart from it, the four edges of the refused face in red and its plane, translucent, above them
```

The option is off by default, and changes nothing in the shape read: `root`, its identifiers and the
report are the same with and without it, nothing kept is in `root`, and `report.check` covers
`root` only. `refused` is `None` when nothing was kept.

| Refused | Kept, in `kept` of its details |
|---|---|
| a face | its edges as free wires in the order of the file, one for each chain of edges that meet (a wire is open where an edge is missing), and the vertices of its vertex loops. Its surface, if it can be read and these edges give it a box, is in `surfaces`, bounded by that box (an offset surface may fold there). A surface without bounds whose edges are all refused, such as a band of cylinder, gives no surface |
| an edge more than `max_tolerance` from its vertices, or against the sense of its curve | a free edge, with the tolerance it needs |
| an edge whose curve cannot be read | nothing: the report only |
| a solid | the shell returned in its place, which is `root` or a part of it, with or without the option; with it, the shells of its voids too, with their faces, in `refused`, unless `root` holds them or their faces (a malformed file) |

No face is made of a refused one: its surface is not a shape of the model. The only faces in
`refused` are those of the shells of voids, built as any other. `deviation` gives the distance of its
edges to its surface when that is the cause (`edge_off_surface`, `pcurve_approximation`), where the
edges have parameters on the surface: an edge beyond its bounds leaves it NaN. The wires use the
edges of the neighbouring faces, as the file does, so that a face made on them closes the shell:

```{literalinclude} ../examples/exchange.py
:start-after: "# [repair]"
:end-before: "# [/repair]"
:dedent: 4
```

Since the wires share the edges and vertices of `root`, erasing everything `refused` holds would
damage `root`. To drop what is kept, erase only what `root` does not hold:

```{literalinclude} ../examples/exchange.py
:start-after: "# [drop]"
:end-before: "# [/drop]"
:dedent: 4
```

A part placed several times in an assembly has the entities kept at each of its places. Names and
external identifiers follow: a wire has those of its face. In strict mode the option has no effect:
the model is the same with and without it.

### Options of the faces

Two options steer the faces:

- `max_tolerance` (1e-2, in the unit of the model): the largest distance accepted between a vertex
  and its curve, or an edge and its surface. When an edge strays from its surface beyond the
  accuracy of its pcurve, the face is built again with an accuracy ten times larger, up to
  `max_tolerance`. Beyond it, the edge or the face fails.
- `face_options`: the `MakeFaceOptions` of the faces ([Building shapes](02_building_shapes.md)).
  Its `tol` is raised to the uncertainty of the file; its `pcurve_tol` is the first accuracy
  tried. Invalid options fail with `invalid_options` before anything is read.

The field `max_tolerance` of the report is another quantity: the largest edge tolerance of the
result.

### Assemblies

An assembly is flattened. Each product with components becomes a compound named after it; each
occurrence of a part becomes a copy of its shape, moved to its place. The geometry is copied for
every instance; the model records which shapes are instances of the same part.

```{literalinclude} ../examples/exchange.py
:start-after: "# [assembly]"
:end-before: "# [/assembly]"
:dedent: 4
```

The file `assembly.stp` holds ASM { BOX at (10, 0, 0), BOX turned a quarter about z at
(0, 20, 0), SUB at (0, 0, 10) { CYL at (5, 5, 0) } }. The figure at the top of this page shows its
three solids, one color per part.

`brep.instance(m, shape)` returns the provenance of a shape, an `InstanceOf`, or `None`. Its
`part` is a key given by the model, one per `PRODUCT_DEFINITION` and per reading: reading the same
file twice gives two sets of keys. Its `place` is the rigid `Placement` of the instance, from the
coordinates of the part to those of the model. Parts, sub-assemblies and the root have one: the
root's is the identity, the cylinder's is the placement of SUB composed with its own, (5, 5, 10).
The external identifier of a compound is the `#id` of its `PRODUCT_DEFINITION`.

`copy_shape` keeps the provenance of the instances it copies, their placement composed with the
copy's; `brep.new_part` and `brep.set_instance` record a provenance by hand. The writer uses it to
write each part once (see below).

Instances placed by `MAPPED_ITEM` (the file `mapped_items.stp`) are read and placed, but carry no
provenance.

### Errors

A reading fails as a whole, and leaves the model unchanged, in these cases:

| `BuildErrc` | Cause |
|---|---|
| `invalid_file` | a file that cannot be opened; a syntax error (the message gives its line and column); no BREP shape in the file; invalid content outside any face (units, representations) |
| `invalid_tolerance` | a `target_unit_mm` that is not positive |
| `invalid_options` | invalid `face_options`; a model not empty whose unit differs from the target |
| `unsupported_entity` | in strict mode, an entity gbs does not read |
| the code of the builder | in strict mode, a face that cannot be built (`edge_off_surface`, `pcurve_approximation`...) |
| `cancelled` | in C++, the `stop` of `StepReadOptions` returned true (asked while the text is parsed, between two faces built, two instances placed and along the final check; see [Stopping a long operation](12_cpp.md#stopping-a-long-operation)) |

A reading that fails gives back the part keys of the assemblies it had read, in strict mode too:
the next reading gets the same keys as if the failed one had not happened.

## Writing a STEP file

`write_step` writes a shape, or any iterable of shapes, to a STEP file and returns a report.
`write_step_text` returns the text and the report. Here, the loft written by OpenCascade
(`occt_loft.stp`) is read, written by gbs and read back:

```{literalinclude} ../examples/exchange.py
:start-after: "# [write]"
:end-before: "# [/write]"
:dedent: 4
```

```{image} ../images/dx_round_trip.png
:alt: Left, the loft read from the file of OpenCascade; right, the same loft read back from the file written by gbs
```

On the left, the loft read from the file of OpenCascade; on the right, the loft read back from
the file gbs wrote. Both have 7 faces, 15 edges and 10 vertices, and the same volume to the last
digit printed. Nothing was approximated: the faces of the loft lie on planes and B-spline
surfaces, its edges on lines, circles and B-spline curves, all written exactly.

Solids, shells and faces become parts: a product with its shape representation. Compounds become
assemblies. Wires, edges and vertices have no BREP equivalent in STEP: they are left out and
listed in `skipped`.

```{literalinclude} ../examples/exchange.py
:start-after: "# [text]"
:end-before: "# [/text]"
:dedent: 4
```

### Options

| Option | Default | Effect |
|---|---|---|
| `schema` | `"AP214"` | `"AP214"` (`AUTOMOTIVE_DESIGN`) or `"AP242"`; anything else, AP203 included, fails with `invalid_file` |
| `approx_tol` | 1e-5 | the deviation allowed to the geometry that is approximated (next section) |
| `pcurves` | `True` | write the pcurves of the edges (`SURFACE_CURVE`, `SEAM_CURVE`); `False` gives a smaller file |
| `flatten` | `False` | one part holding every shape, instead of assemblies |
| `uncertainty` | `None` | the distance uncertainty written; by default, computed (see below) |
| `knot_tol` | `None` | the knot cleanup (see below); 0 turns it off |
| `product_name` | `""` | the name of a part or assembly whose shape has no name; without one, `part<n>` or `assembly<n>` |
| `author`, `organization` | `""` | written in the `FILE_NAME` of the header |

The file is in the unit of the model: a model in inches is written with a `CONVERSION_BASED_UNIT`
`'INCH'`, its coordinates as they are. Names go along: the name of a shape to its product, the
name of a face, an edge, a shell or a solid to its entity. External identifiers are not reused
as `#id`.

### What is written exactly, and what is approximated

The writer keeps the parametrization of gbs everywhere, so that the pcurves of the model stay valid
in the file.

| Geometry of the model | Written as |
|---|---|
| `LineCurve`, `EllipseCurve` | `LINE`, `CIRCLE` (equal radii) or `ELLIPSE` |
| `Plane`, `CylindricalSurface`, `ConicalSurface`, `SphericalSurface`, `ToroidalSurface` | `PLANE`, `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`; a torus whose minor radius exceeds the major one as `DEGENERATE_TOROIDAL_SURFACE`, when its face lies on one part of it |
| B-spline curve, rational or not | `B_SPLINE_CURVE_WITH_KNOTS`, restricted to the range of the edge (exact) |
| B-spline surface, rational or not | `B_SPLINE_SURFACE_WITH_KNOTS` |
| curve on a surface along an iso line of a primitive or of a B-spline (the sides of a face on a whole surface) | that iso line, exactly |
| `OffsetSurface` of a surface written exactly and C1 by its knots | `OFFSET_SURFACE` of it |
| pcurve: B-spline segment of degree 1 | a 2D `LINE`; other B-spline pcurves exactly |
| anything else | a cubic B-spline through points of the curve or surface, at its own parameters, within `approx_tol`; counted |

What falls in the last row:

- a `gbs.SurfaceOfRevolution`, and any other surface class that is neither a primitive nor a
  B-spline;
- the offset of a surface whose B-spline has an inner knot repeated as many times as its degree,
  such as the NURBS of a circle, a sphere or a revolution. Such a surface is G1 but not C1, and
  OpenCascade refuses its offset (design note `step_pr11_offset_surfaces.md` § 4);
- the offset of the inner part of a self-intersecting torus (the lemon), which gbs does not read
  back (same note);
- a self-intersecting torus whose face covers both its outer and its inner part: that is not one
  STEP surface (design note `step_wpr02_geometry.md` § 7);
- a curve on a surface that is not an iso line of a primitive or a B-spline: the sides of a face
  on a surface of revolution or on an offset surface, for instance.

The approximation halves the spans where the deviation, measured at the middle and quarters of each
span, exceeds `approx_tol`, up to 16384 spans for a curve and 512 per direction for a surface.
Beyond these limits it is counted in `over_tolerance`.

```{literalinclude} ../examples/exchange.py
:pyobject: vase
```

```{literalinclude} ../examples/exchange.py
:start-after: "# [approximated]"
:end-before: "# [/approximated]"
:dedent: 4
```

```{image} ../images/dx_vase.png
:alt: A face on a surface of revolution, a vase, which the STEP writer approximates
```

The face of the vase is written as a B-spline surface, and its three edges (two circles and the
seam) as B-spline curves. The file reads back on a `BSSurface3d`. Its uncertainty is raised to the
deviation of the approximations.

### Assemblies and shared parts

A compound becomes an assembly, its members the components. The instances of a same part (same
`instance(...).part`, and the same numbers of faces, edges and vertices) are written once, in the
coordinates of the part, and each occurrence carries its placement:

```{literalinclude} ../examples/exchange.py
:start-after: "# [assembly-write]"
:end-before: "# [/assembly-write]"
:dedent: 4
```

The assembly ASM and the sub-assembly SUB are two assemblies; BOX and CYL are the two parts; the
four occurrences are the two BOX, SUB, and CYL in SUB. Read back, the two BOX share a part key
again. With `flatten=True`, the three solids go into one part, placed in the coordinates of the
model.

A member without provenance is a part of its own. The two boxes of `mapped_items.stp` are written
as two parts.

A shape given to `write_step` itself, at the first level, has no occurrence to place it: it is
written where it is, a part of its own, even if it is an instance. The two BOX of `assembly.stp`
given as `[shapes[0], shapes[1]]` are written as two parts, each at its place; their part is not
shared in the file. To share it, give them in a compound, which becomes an assembly. A
sub-assembly given at the first level (SUB) is written with its members placed in the
coordinates of the model.

### Uncertainty and knot cleanup

The uncertainty written is the one given. By default it is computed when everything else is
written: the median tolerance of the vertices and edges written, plus twice the largest deviation
of the knot cleanup, raised to the largest deviation of the approximations, and
`brep_default_tolerance` (1e-6) at least. For a model read from STEP, the median is the
uncertainty of its file. `report.uncertainty` gives the value written.

Some CAD systems merge the knots of a B-spline that are closer than their own tolerance; they then
see a multiplicity above degree + 1 and drop the entity. The writer therefore removes the knot
spans whose image is shorter than `knot_tol`, from the 3D curves, the surfaces and the pcurves
(measured on their surface), each B-spline staying within `knot_tol` of the original at the same
parameters. A span is removed by moving one of its knots onto the other, the poles unchanged; a
removal that would deviate more than `knot_tol` is undone. The default is half the uncertainty
given, and `brep_default_tolerance` without one; a `knot_tol` above half the uncertainty given is
brought down to it. `knot_tol=0` writes the B-splines as they are.

```{literalinclude} ../examples/exchange.py
:pyobject: close_knots
```

```{literalinclude} ../examples/exchange.py
:start-after: "# [knots]"
:end-before: "# [/knots]"
:dedent: 4
```

The two knots 1e-13 apart become one knot of multiplicity 2, in the surface and in the two edges
along v that carry its knots; the deviation is a few rounding errors (4.4e-14 here).

### The write report

| Field | Meaning |
|---|---|
| `entities` | the number of instances written |
| `parts`, `assemblies`, `occurrences` | the products and the occurrences of components written |
| `solids`, `shells`, `faces`, `edges`, `vertices` | the topology written: a part shared by several instances counts once, degenerate edges are left out |
| `approximated_curves`, `approximated_surfaces` | the curves (pcurves included) and surfaces approximated |
| `over_tolerance` | the approximations whose deviation stayed above `approx_tol` |
| `max_deviation` | the largest deviation of an approximation |
| `uncertainty` | the distance uncertainty written |
| `knot_cleanup` | a `KnotCleanupStats`: `cleaned_curves`, `cleaned_pcurves`, `cleaned_surfaces`, `removed_spans`, `kept_spans` (short spans kept, their removal deviating beyond `knot_tol`), `max_deviation` |
| `skipped` | the shapes left out: wires, edges, vertices |

### Errors

The writing is all or nothing: on an error, nothing is written, and the model is never changed.

| Error | Cause |
|---|---|
| `BRepError`, `invalid_id` | a dead or invalid shape |
| `BRepError`, `null_surface` | a face without surface |
| `BRepError`, `invalid_file` | a schema other than AP214 and AP242; invalid geometry; a file that cannot be written |
| `TypeError` | `shapes` neither a shape identifier nor an iterable of them |

## Exporting to IGES

`gbs.IgesWriter` writes IGES files. Its method `add_brep` adds the faces of a shape; `write`
writes the file.

```{literalinclude} ../examples/exchange.py
:start-after: "# [iges]"
:end-before: "# [/iges]"
:dedent: 4
```

Each face becomes a trimmed surface (entity 144) on a NURBS surface (128); each wire, a curve on
the surface (142) made of two composite curves (102), one of the pcurves and one of the 3D curves,
with a NURBS curve (126) per co-edge. Shells, solids and compounds are written as their faces; the
IGES entities of a BREP (186 and the entities under it) are not written, so readers sew the faces
again. Edges of the shape that bound no face are written as 126 curves (`free_edges`).

The primitives are written by their exact NURBS. On a cylinder, a cone, a sphere or a torus, the
parameters of that NURBS are not those of the primitive: the pcurves are carried to them and
interpolated within `approx_tol`, and counted in `approximated_curves`. On the cylinder above,
these are the four pcurves of its lateral face (two circles, the seam twice); its surfaces and 3D
curves are exact. A plane keeps its
parameters, and a box is written without any approximation.

| `add_brep` argument | Default | Effect |
|---|---|---|
| `name` | `""` | the label of a face without name: `name` followed by its rank; a name longer than the 8 columns of a label is also written whole (entity 406, form 15) |
| `approx_tol` | 1e-5 | the deviation allowed to the geometry approximated |
| `scale` | 1 | a factor on the coordinates, after the conversion to millimetres; never on the parameters |
| `knot_tol` | 1e-6 | the knot cleanup, as for STEP; 0 turns it off |

The coordinates are converted from the unit of the model to millimetres, the unit of the file
written from Python. The report, an `IgesExportReport`, has `faces`, `wires`, `free_edges`,
`approximated_curves`, `approximated_surfaces`, `over_tolerance`, `max_deviation` and
`knot_cleanup`, with the meanings of the STEP report. A co-edge without pcurve fails with
`missing_pcurve` before anything is written. The IGES reader, `gbs.read_iges`, gives the geometry
of a file, curves, surfaces, trimmed surfaces (144) and points as exact NURBS, not a model of the
kernel: it reads no topology (186 and the other BREP entities), and a trimmed surface comes back
as its surface with its boundary curves, not as a face (see the
[files of the geometry guide](../../geometry/guide/14_files.md)).

libIGES refuses a boundary that passes through its first vertex, as those of a natural face of a
surface of revolution (seam, circle, seam reversed, circle): such a wire starts in the middle of
a co-edge, which costs a pcurve (five on the cylinder above), and
`IgesExportReport.lost_segments` counts the segments libIGES still refuses, none here.
`add_brep` on a dead shape raises `invalid_id`. `IgesWriter.model()` gives the `gbs.IgesModel`
of the file (`units`, a `gbs.IgesUnit`, and `min_resolution`).

## OBJ files of polygon meshes

A `PolygonMesh` is a mesh as modellers export it: vertices, faces of three sides or more, polylines
(OBJ `l`) and points (OBJ `p`), by the index of their vertices from 0. It is apart from the
triangle mesh of a shape, whose OBJ file is written by `write_obj` too
([Meshing](10_meshing.md)).

```{literalinclude} ../examples/exchange.py
:start-after: "# [obj]"
:end-before: "# [/obj]"
:dedent: 4
```

The coordinates are written in the shortest form that reads back exactly, and the file is written
whole or not at all. The attributes of a `PolygonMesh` are copies: assign a new list to change
one (`mesh.faces = faces`), since appending to the list returned changes a copy only.

The reader keeps `v`, `f`, `l` and `p`. Every other statement (`vt`, `vn`, `g`, `o`, `s`,
`usemtl`, `mtllib`, free-form curves and surfaces) is skipped and counted by keyword:

```{literalinclude} ../examples/exchange.py
:start-after: "# [obj-skipped]"
:end-before: "# [/obj-skipped]"
:dedent: 4
```

A fault raises `brep.ObjError`, a `ValueError` whose `line` and `reason` say where and why: a face
of fewer than 3 vertices, a line of fewer than 2, a reference outside the vertices, a malformed or
non-finite coordinate. `write_obj` raises `ValueError` on what the reader would refuse, before
writing anything; a file that cannot be read or written raises `OSError`. `read_obj_text` and
`write_obj_text` work on text.

## Exact files of a model

STEP is a format of **exchange**: the writer writes the roots only, numbers the entities its own
way and approximates what AP214 does not hold; the reader orders the shapes, splits edges at
seams and computes the pcurves again. A model read from STEP is a copy of the shapes, not the
model that was written. `brep.write_brep` and `brep.read_brep` save the model itself, for an
application that keeps identifiers of entities in its own document: the same entities at the
same identifiers, the dead ones too, the same geometry bit for bit, the same sharing. The file
is JSON in a format of gbs, specified and versioned (design note
[`io_brep_json.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/io_brep_json.md), in French); no other software reads it. Use STEP to exchange shapes,
this format to save the work of a gbs application.

The box of the first section, filleted along one edge, then erased: its solid is dead, the
rounded box alive. The model is written and read back:

```{literalinclude} ../examples/exchange.py
:start-after: "# [brep_write]"
:end-before: "# [/brep_write]"
:dedent: 4
```

`brep.equal(a, b)` tells whether two models are the same: the same tables with the same live
and dead entries, every field, every number bit for bit (0 and −0 differ), the names, external
ids, instances and their placements, the next part key, the unit, the same class of each
geometry with the same data, and the same sharing of geometry (an object held by two entities is
held by two entities on the other side too). `brep.first_difference(a, b)` says where the first
difference is, `None` when there is none. Nothing is renumbered: an identifier kept by the
application designates the same entity once the file is read. `write_brep` writes the file whole
or not at all: when the writing is refused, the file in place is left as it was.

The text is standard JSON: no NaN or infinity, UTF-8, an object whose members are the format, its
version, the type of the reals, the unit, the next part key, the geometry once, and one array per
table of the model, `null` at a dead entry. The same model always gives the same text, byte for
byte; `pretty=True` indents it.

```{literalinclude} ../examples/exchange.py
:start-after: "# [brep_text]"
:end-before: "# [/brep_text]"
:dedent: 4
```

`brep.write_brep_compact_text` writes the model as `compact()` would make it, without changing
it, and returns the `IdRemap` with the text, to translate in the same pass the identifiers held
outside the model:

```{literalinclude} ../examples/exchange.py
:start-after: "# [brep_compact]"
:end-before: "# [/brep_compact]"
:dedent: 4
```

A `Model` is pickled through this text, and `copy.deepcopy` gives an equal model:

```{literalinclude} ../examples/exchange.py
:start-after: "# [brep_equal]"
:end-before: "# [/brep_equal]"
:dedent: 4
```

A file is read whole or refused, with a `BRepError` whose message says where: the line and
column of a syntax error, a JSON pointer otherwise (`part.brep: /edges/0/v/0: a vertex index
below 28 or null expected`). A file of a newer version of the format is refused before anything
else is looked at, with `unsupported_version`; a file cut short, corrupt, or with a member the
format does not know, with `invalid_file`. Nothing in a file can make the reader crash or hang:
the bounds below hold at reading as at writing.

```{literalinclude} ../examples/exchange.py
:start-after: "# [brep_refused]"
:end-before: "# [/brep_refused]"
:dedent: 4
```

A file written before the elementary surfaces were unbounded (pull request #263, November 2026)
can hold faces on a plane, a cylinder or a cone whose wires run beyond the box of the surface:
`make_face` did not grow it then. `read_brep` grows it as `make_face` does now, a tenth of the
extent of the wires wider on each side, on a copy of the surface for each such face. It is the
only case where the model read is not `brep.equal` to the one written; a file written since is
read as it was written. A slab 2 × 1 × 1 whose planes the file bounds to [0, 1]²:

```{literalinclude} ../examples/exchange.py
:start-after: "# [brep_old_file]"
:end-before: "# [/brep_old_file]"
:dedent: 4
```

Without that, the cut would have left the hole out. A face beyond the box of another surface (a
closed direction of a cylinder, a sphere, a B-spline, a cone past its apex) is read as written:
the booleans refuse it ([Booleans](06_booleans_sections.md#errors)).

At writing, `unsupported_entity` names the entity whose geometry the format cannot give back
exactly: an old `gbs.Line*` or `gbs.Circle*` (their constructors normalize what they are given),
a class of the application, a B-spline of degree above 24, geometry nested deeper than 256
levels, a number that is not finite, a name that is not UTF-8. What the operations of gbs put in
a model is held: B-splines and NURBS, lines, ellipses and the elementary surfaces, curves on
surfaces, offset surfaces, the seamless view of a closed face that a fillet across its seam
leaves in its contacts (the root of the blade in
[Fillets and chamfers](08_fillets_and_chamfers.md#a-blade-on-its-hub)). `invalid_id` names an identifier beyond its
table.

Not covered: a part of a model only (copy the shapes into a new model with `copy_shape` first),
saving by increments, compression (compress the file, or the document of the application that
holds it), `float` models from Python, and the contents of a dead entity, which no function of
the model can see. In C++, `gbs::io::write_brep_value` and `read_brep_value` place the model in
a JSON document of the application
([C++ reference](../reference/cpp_exchange.md#brep-json-h)).

The format, its bounds and the reading of a hostile file are in
[the architecture](../architecture/data_exchange.md#exact-files-of-a-model).

## Limits

| Limit | Status |
|---|---|
| A face whose loops wind in both directions of a torus, without seam edge, fails | below the target |
| More than two loops winding about an axis, or one winding loop on a surface without pole (a cylinder bounded by one circle), fail | below the target |
| `HYPERBOLA`, `PARABOLA`, `OFFSET_CURVE_3D`, `PCURVE` as the curve of an edge, `SURFACE_REPLICA`, `CURVE_BOUNDED_SURFACE`, `FACETED_BREP` are not read: the faces on them fail | below the target |
| The `OFFSET_SURFACE` of the inner part of a degenerate torus is not read | below the target |
| Colors, layers, PMI, validation properties and the tessellated shapes of AP242 are neither read nor written | below the target |
| The pcurves of the file are never used: they are recomputed | below the target (a cost, not an error) |
| `RECTANGULAR_TRIMMED_SURFACE`: its senses choose the arc of a periodic direction, they do not turn the parametrization over; the normal is that of the basis | below the target; OpenCascade does the same |
| A vertex more than `max_tolerance` from its curve, an edge more than `max_tolerance` from its surface, fail | below the target |
| Assemblies are flattened: the geometry is copied for each instance | below the target |
| Instances placed by `MAPPED_ITEM` have no provenance, and are written back as separate parts | below the target |
| Instances given to `write_step` at the first level, not in a compound, are written as separate parts, each at its place: their part is not shared in the file (give them in a compound to share it) | below the target |
| AP203 is not written | below the target |
| Surfaces of revolution, of extrusion, offsets of surfaces that are not C1, curves on surfaces off their iso lines are approximated when written | below the target |
| Free wires, edges and vertices are not written to STEP | below the target |
| IGES: no BREP entities, the sense of the faces is not written; the reader gives the geometry only, not faces or solids (no 186) | below the target |
| STEP, IGES, STL and the OBJ of a shape's mesh are written in place, not through a temporary file | below the target |
| The exact files of a model are read by gbs only, in one piece; no partial or incremental saving, no compression | by design |
| A model written before the elementary surfaces were unbounded (pull request #263, November 2026) is read with the boxes of its planes, cylinders and cones grown to their wires: it is not `brep.equal` to the model written. A face beyond the box of another surface is read as it is, and refused by the booleans: build the shape again | by design |

The [Known limits](../limits.md) page gathers the limits of every chapter.

## See also

- [How data exchange works](../architecture/data_exchange.md): the reader and the writer step by
  step, the entities read and written.
- [Tolerances](../concepts/tolerances.md), [Pcurves](../concepts/pcurves.md),
  [Orientation](../concepts/orientation.md).
- [Meshing](10_meshing.md): the STL and OBJ files of the mesh of a shape.
- [Python reference](../reference/python.md).
