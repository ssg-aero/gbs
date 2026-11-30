# Tolerances

The geometry of a BREP never fits exactly: the end of a curve misses its vertex by a little, a
pcurve on its surface misses the edge curve by a little. gbs, like OpenCascade, absorbs these gaps
in tolerances carried by the vertices, edges and faces, instead of moving the geometry (design note
`brep_core.md` § 4). This page lists the tolerances, their defaults, the rule that links them, how
the operations raise them, and how they relate to units.

The code comes from the script
[`concepts.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/concepts.py),
which the tests run. The constants are in
[`gbs/gbsconstants.h`](https://github.com/ssg-aero/gbs/blob/master/gbs/gbsconstants.h).

## Three tolerances

| Entity | `tol` is the radius of | Must contain |
|---|---|---|
| `Vertex` | a ball around `pnt` | the ends of the curves of its edges |
| `Edge` | a tube around its curve | the images $S(p(t))$ of its pcurves on the surfaces of its faces |
| `Face` | a band around its surface | the true boundary of the face |

The default is `brep_default_tolerance`, 1e-6. The builders take a `tol` argument with this
default, and so do `MakeFaceOptions`:

```{literalinclude} ../examples/concepts.py
:start-after: "# [defaults]"
:end-before: "# [/defaults]"
:dedent: 4
```

gbs imposes no length unit: 1e-6 is a length in the unit of the model, 1e-6 mm in a model in
millimetres. OpenCascade uses `Precision::Confusion()`, 1e-7, in millimetres; the default 1e-6
of gbs comes from its former topology module (`brep_core.md` § 4.2).

## The order of the tolerances

For every incidence, the tolerance of the vertex is at least that of the edge, which is at least
that of the face:

$$\text{vertex.tol} \ge \text{edge.tol} \ge \text{face.tol}.$$

This is the rule of `BRepCheck` in OpenCascade. The builders keep it: when they raise the
tolerance of an edge, they raise those of its vertices. `check` reports a violation as
`tolerance_order_violated`, on the edge (`brep_core.md` § 4.1). The part of the first chapter,
drilled and filleted, keeps it on all its edges and faces.

## Tolerances only grow

The operations never lower a tolerance; they raise it to what they measure:

- `make_face` puts the deviation of each projected pcurve into the tolerance of its edge (see
  [Curves on faces](pcurves.md));
- `sew` absorbs the gap between the edges it merges: the edge kept takes the largest of the two
  tolerances, of the distance between the curves, and of the deviation of its pcurve on the face of
  the edge it absorbed; the merged vertices grow with it (`brep_pr07_sew.md` § 3.3, § 3.4);
- the sections and booleans give the edges of their intersection curves the deviation of these
  curves, and an edge imprinted on a face at a distance d from it carries the tolerance d
  (`brep2b_pr15_confusion_radius.md` § 4);
- `read_step` raises the tolerances to the uncertainty of the file and to the gaps it finds (see
  below).

Two squares of the plane z = 0, 3e-5 apart, sewn with a tolerance of 1e-4:

```{literalinclude} ../examples/concepts.py
:pyobject: square
```

```{literalinclude} ../examples/concepts.py
:start-after: "# [sew]"
:end-before: "# [/sew]"
:dedent: 4
```

The right side of the first square absorbed the left side of the second. Nothing moved: the edge
kept and its vertices now have a tolerance of 3e-5, the width of the gap, and the shell is valid.

## The tolerance of an operation and the confusion radius

An operation takes one tolerance, `tol` (1e-6 by default): `fuse(m, a, b, tol=...)`,
`section(m, a, b, tol=...)`, `sew(m, faces, tol=...)` and the others. The operations that
intersect shapes (sections, splits, booleans) compare positions at a confusion radius

$$R = \texttt{brep\_confusion\_factor} \times \text{tol} = 10\,\text{tol}.$$

Points closer than R are the same vertex: the ends of interpolated intersection curves are a few
tolerances apart. Faces or edges that lie within R of each other coincide
(`brep2b_pr15_confusion_radius.md` § 4).

```{literalinclude} ../examples/concepts.py
:start-after: "# [confusion]"
:end-before: "# [/confusion]"
:dedent: 4
```

A box on top of another, `dz` above it. At 9e-6 the bottom of the upper box and the top of the
lower one are the same face: the fusion is one solid, and the edges that join them carry the gap,
9e-6. At 1.1e-5, beyond 10 tol, they are two faces, and the boxes two solids. With `tol=1e-5`,
the radius is 1e-4: a gap of 5e-5 is absorbed.

## The tolerance of the pcurves

`brep_pcurve_approx_tol`, 1e-5, is the default of `MakeFaceOptions.pcurve_tol`: the deviation
accepted when a pcurve is projected and interpolated rather than extracted exactly. It is a
parameter of the face builders, not an attribute of an entity: the deviation reached goes into
the tolerance of the edge (`brep_core.md` § 4.2).

`knot_eps`, 100 times the machine epsilon, is the distance under which two knots or two parameters
are equal. `check` decides whether a pcurve covers the range of its edge as the pcurve evaluates
it: within `knot_eps` times the magnitude of its bounds (see
[the tolerances of the geometry](../../geometry/concepts/tolerances.md)).

## Units

`Model.unit_scale` is the length of one model unit in millimetres: 1 by default, 25.4 for a model
in inches. It is declarative: it records what the coordinates mean, and changing it scales
nothing, neither the geometry nor the tolerances (see [The data model](data_model.md)). The
tolerances are lengths in model units: the same default 1e-6 is 1e-6 mm in a model in millimetres
and 2.54e-5 mm in a model in inches. `Model.append` refuses two models of different units.

## Tolerances read from STEP

`read_step` converts the lengths of the file to the unit of the model (millimetres for a new
model, or `target_unit_mm`). The uncertainty declared by the file, converted, becomes the base
tolerance of the vertices, edges and faces it builds, when it is above 1e-6:

```{literalinclude} ../examples/concepts.py
:start-after: "# [step]"
:end-before: "# [/step]"
:dedent: 4
```

The plate of `plate_inch.stp` is in inches with an uncertainty of 1e-7 inch: read into a model in
millimetres, every vertex, edge and face has the tolerance 2.54e-6 mm.

Beyond the base tolerance, the reader raises the tolerance of an edge whose vertices lie off its
curve, to 1.001 times the distance (`raised_tolerances` counts these edges), and refuses an edge
whose vertex is farther than `max_tolerance` (1e-2 by default, an argument of `read_step`). A face
refused for the accuracy of its pcurves (`edge_off_surface`, `pcurve_approximation`) is tried
again with `pcurve_tol` ten times larger, while it stays within `max_tolerance`. The report gives
`file_tolerance`, `max_tolerance` (the largest edge tolerance of the result) and
`raised_tolerances` (`gbs-io/step/reader.h`). See [Data exchange](../guide/11_data_exchange.md).

## Limits

| Limit | Status | Source |
|---|---|---|
| The confusion radius is fixed at 10 times the tolerance of the operation; there is no option to set it apart (OpenCascade has its "fuzzy value") | below the target, below OpenCascade | `brep2b_pr15_confusion_radius.md` § 4 |
| The default tolerance has no unit: 1e-6 whatever `unit_scale` is | by design | `brep_core.md` § 4.2, question 11 |
| Tolerances only grow; no function of the kernel lowers them | by design | `brep_core.md` § 4.1 |

## See also

- [Curves on faces](pcurves.md): the pcurve deviation in the edge tolerance.
- [Invariants and errors](invariants_and_errors.md): `tolerance_order_violated`.
- [Builders and sewing](../architecture/builders_and_sewing.md), [Booleans](../architecture/booleans.md).
- [Data exchange](../guide/11_data_exchange.md): units and tolerances of STEP files.
- Design notes: [brep_core.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_core.md) § 4,
  [brep2b_pr15_confusion_radius.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2b_pr15_confusion_radius.md).
