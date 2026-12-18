# Files

How curves and surfaces leave gbs and come back: as JSON text, through pickle, to an IGES file
for other CAD programs, and from text files of points.

Every line of code below comes from the script
[`files.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/files.py),
which the tests run.

| Format | Written | Read | Holds |
|---|---|---|---|
| JSON | Python (`repr`), C++ | C++; in Python by the few lines below | B-spline curves and surfaces, and some of the other curves |
| pickle | Python | Python | most classes |
| IGES | Python, C++ | Python, C++ | written: B-spline curves and surfaces, surfaces of revolution; read: curves, surfaces, trimmed surfaces and points, as NURBS |
| text file of points | — | Python, C++ | points, fitted by a curve |
| STEP | with the BREP kernel | with the BREP kernel | solids, their faces and edges |
| OBJ | with the BREP kernel | with the BREP kernel | polygon meshes, the meshes of shapes |
| STL | with the BREP kernel | with the BREP kernel | triangle meshes in named zones (ASCII), the meshes of shapes |

There is no function that writes or reads a STEP file of curves and surfaces alone: STEP goes
through the BREP kernel, as do the mesh files
([Data exchange](../../brep/guide/11_data_exchange.md)).

## JSON

```{literalinclude} ../examples/files.py
:start-after: "# [json]"
:end-before: "# [/json]"
:dedent: 4
```

`repr` of a curve or a surface is its description as JSON text. Each description is an object
with an integer `type`, the dimension `dim`, and the fields of that type:

| `type` | Class | Fields |
|---|---|---|
| 125 | `BSCurve` | `degree`, `knots`, `mults`, `poles` |
| 126 | `BSCurveRational` | the same and `weights`; the poles are those of `polesProjected()`, without their weights |
| 127 | `BSSurface` | `degreeU`, `degreeV`, `knotsU`, `multsU`, `knotsV`, `multsV`, `poles` |
| 128 | `BSSurfaceRational` | the same and `weights` |
| 25 | `BSCfunction` | `curve`, a description of type 125 and dimension 1 |
| 110 | `Line` | `p1`, `p2` |
| 120 | `SurfaceOfRevolution` | `axis2`, `theta1`, `theta2`, `curve` |
| 142 | `CurveOnSurface` | `curve2d`, `surface` |
| 138 | `CurveOffset2d` | `curve`, `function` |

The numbers are those of the entities of the IGES standard that come closest;
`gbs.entity_type` is the enumeration of them. The knots are written as distinct values with their
multiplicities, and the poles of a surface in the order of `poles()`.

The classes that are not in the table, the primitives among them, have no JSON description:
their `repr` is the default one of Python.

### Reading it back

Python has no function that reads a description. For the B-splines one is not needed: the names
of the fields are those of the arguments of the constructors.

```{literalinclude} ../examples/files.py
:start-after: "# [from_json]"
:end-before: "# [/from_json]"
```

The round trip is exact: the numbers are written with all their digits, and the curve read back
has the same poles, knots and weights to the last bit.

This reads the B-splines, rational or not. The descriptions that hold another description
(`BSCfunction`, `CurveOnSurface`, `SurfaceOfRevolution`) need each inner one to be read first.

In C++, `gbs-io/tojson.h` writes (`make_json`) and `gbs-io/fromjson.h` reads (`make_curve`,
`make_surface`), with `parse_file` and `write_js_doc` of `gbs-io/json.h` for the files. The
reader takes fewer types than the writer writes: B-spline curves and surfaces, curves on a
surface, surfaces of revolution.

### Files

gbs prescribes no layout for a file holding several descriptions. Store them as you see fit, in a
list or under names, with the `json` module of Python.

## Pickle

```{literalinclude} ../examples/files.py
:start-after: "# [pickle]"
:end-before: "# [/pickle]"
:dedent: 4
```

The B-spline curves and surfaces, the functions, lines, circles, surfaces of revolution and most
of the curves built on another can be pickled, and with it copied by `copy.deepcopy` and sent to
the processes of `multiprocessing`. `CurveTrimmed`, `OffsetSurface` and the analytic primitives
(`LineCurve`, `EllipseCurve`, `Plane` and the others) cannot: pickling them raises a `TypeError`.

Pickle is for passing objects between Python processes of the same version of gbs, not for
keeping them: use JSON for that.

## IGES

```{literalinclude} ../examples/files.py
:start-after: "# [iges]"
:end-before: "# [/iges]"
:dedent: 4
```

`IgesWriter` collects curves and surfaces, each with an optional name, and writes an IGES file:

| Given | Written as |
|---|---|
| `BSCurve2d`, `BSCurve3d`, `BSCurveRational2d`, `BSCurveRational3d` | rational B-spline curve (entity 126); a curve of the plane is put in z = 0 |
| `BSSurface3d`, `BSSurfaceRational3d` | rational B-spline surface (entity 128) |
| `SurfaceOfRevolution` | surface of revolution (entity 120) with its axis and its meridian |

Everything else must be made a B-spline first: the exact NURBS of a primitive (`to_nurbs()`), an
approximation of an offset or of a curve on a surface ([Approximation](06_approximation.md)).

- `gbs.read_iges(path)` and `gbs.read_iges_text(text)` read an IGES file: curves, surfaces and
  points come back as NURBS, lengths in millimetres by default, and a trimmed surface as its
  surface with its boundary curves, not as a face of the BREP kernel. The entities that are not
  read are listed in the `report` of the result; an unreadable file raises `gbs.IgesReadError`.
- The meridian of a `SurfaceOfRevolution` is written exactly only if it is a polynomial
  `BSCurve2d`; any other, a rational arc included, is approximated with fixed settings. For an
  exact file, build the surface with `build_revolution` and write the NURBS.
- `writer.add_brep(...)` writes the faces of a solid as trimmed surfaces: see the BREP guide.

## Points from a text file

```{literalinclude} ../examples/files.py
:start-after: "# [points]"
:end-before: "# [/points]"
:dedent: 4
```

`bscurve2d_approx_from_points(file, degree, mode, n_skip_line, split_char)` and
`bscurve3d_approx_from_points` read one point per line and fit a curve of the given degree to
them, within the default tolerances of the approximation
([Approximation](06_approximation.md)). `n_skip_line` skips header lines, and `split_char` is the
single character between the coordinates, a space by default.

The format is strict: the same separator throughout, as many columns as the dimension. A file
that does not fit raises a `RuntimeError` that does not say on which line.

To read the points only, or to choose the tolerances, read the file with NumPy
(`numpy.loadtxt`) and call `gbs.approx`.

## Knots too close for other programs

A B-spline of gbs may have two knots a rounding error apart. gbs handles them, but a program that
merges the knots closer than its own tolerance then sees a knot of too high a multiplicity, and
rejects the curve. The exporters of the BREP kernel, to STEP and to IGES, remove such knot spans
on the way out, within a tolerance; [How the export works](../algorithms/export.md) describes it.

`IgesWriter.add_geometry` does not: it writes the knots as they are. The cleaning is a C++
function, `gbs::nurbs_export::clean_knots` (`gbs-io/knot_cleanup.h`).

## In C++ only

| Function | What it does |
|---|---|
| `gbs::parse_file`, `gbs::write_js_doc` | JSON files read with every number exact and written atomically |
| `gbs::make_curve`, `gbs::make_surface` | curves and surfaces from their JSON description |
| `gbs::read_text`, `gbs::write_text_atomic` | text files read in one block; written to a temporary file then renamed |
| `gbs::nurbs_export::to_nurbs` | any curve or surface as a B-spline within a tolerance, its parameter kept |
| `gbs::nurbs_export::clean_knots` | the removal of knot spans shorter than a tolerance |
| `gbs::io::read_obj`, `gbs::io::write_obj` | OBJ files of polygon meshes (in Python under `gbs.brep`) |

## Limits

- JSON is not symmetric: more types are written than read, in C++ as in the Python recipe above.
  An offset curve of space is written with the type number of the offset of the plane.
- A curve or a surface of a type without a description gives `null` in C++, without an error.
- The C++ reader checks some of its input with assertions only: a description with a field
  missing is not reported in a release build.
- The IGES reader gives curves and surfaces, not faces or solids; no STEP for geometry alone.
- The reader of points is strict and its errors are terse.
