# Curves on faces (pcurves)

Every co-edge of the wire of a face carries a pcurve: the curve of its edge drawn in the parameter
space (u, v) of the surface of the face. The pcurves are what the face builders, the check, the
classification of points, the booleans and the mesher read to know where a face ends. This page
describes how they are parametrized, how they are made, and the special edges of closed surfaces:
seams and degenerate edges.

The code comes from the script
[`concepts.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/concepts.py),
which the tests run.

## One pcurve per use

The pcurve belongs to the pair (edge, face), so it is stored on the co-edge (`CoEdge.pcurve`, a
`gbs.Curve2d`):

- two faces that share an edge each have their own co-edge, with their own pcurve;
- the seam of a closed surface is used twice by the same wire, with two different pcurves;
- a free wire has no pcurves (`None`); every co-edge of a face wire must have one (`check` reports
  `co_edge_without_pcurve` otherwise).

OpenCascade stores the pcurves on the edge, in a list indexed by surface, with a special type for
the two pcurves of a seam; gbs needs no special case (design note `brep_core.md` § 2.4).

## Same parameter

A pcurve is parametrized like its edge: same bounds `[u1, u2]`, same direction from `v1` to `v2`,
whatever the sense of the co-edge. A `Reversed` co-edge reads its pcurve from `u2` down to `u1`.
For every parameter t of the edge, the point of the surface at the pcurve, $S(p(t))$, is the point
of the edge curve $C(t)$, within the tolerance of the edge:

$$\| S(p(t)) - C(t) \| \le \text{edge.tol}, \qquad t \in [u_1, u_2].$$

This is the *same parameter* property of OpenCascade. `Edge.same_parameter` stays true: the
builders measure the deviation of the pcurves they make and put it into the tolerance of the edge
(`brep_core.md` § 3.4, `brep_pr05_face_wire.md` § 3.4). `check` samples 9 parameters per co-edge
(`n_samples`) and reports `same_parameter_violated`; it reports `pcurve_range_mismatch` when the
bounds of a pcurve do not cover those of its edge. For a degenerate edge, $S(p(t))$ is compared to
the point of its vertex.

## Natural faces: seams and degenerate edges

`make_face(m, surface)` builds the face that covers the whole parameter rectangle
$[u_1, u_2] \times [v_1, v_2]$ of a surface (`natural_bounds` is true). Its outer wire runs
counter-clockwise round the rectangle: the side v = v1 with u growing, the side u = u2 with v
growing, then the sides v = v2 and u = u1 back. Each side has a pcurve of degree 1, and its edge
has for curve the pcurve on the surface (a `CurveOnSurface3d`): the edge and its pcurve agree
exactly (`brep_pr04_face_natural.md` § 3.2).

When the surface closes on itself, the sides are not all ordinary edges:

- **seam**: when the surface is closed in u (a cylinder, a sphere, a cone, a torus), the sides
  u = u1 and u = u2 are the same curve in space. They are one edge, used twice by the wire: the
  co-edge `Forward` has the pcurve u = u2, the co-edge `Reversed` the pcurve u = u1;
- **degenerate edge**: when a side collapses to a point (a pole of a sphere, the apex of a cone),
  it is a degenerate edge: `degenerate` is true, `curve` is `None` and `v1 == v2`. Its pcurve is
  kept: in (u, v) the side is a segment, and it bounds the face there. A degenerate side is never
  a seam.

Corners closer than the tolerance become one vertex. The surfaces:

```{literalinclude} ../examples/concepts.py
:pyobject: natural_surfaces
```

```{literalinclude} ../examples/concepts.py
:start-after: "# [natural]"
:end-before: "# [/natural]"
:dedent: 4
```

| Surface | Vertices | Edges | Seams | Degenerate edges |
|---|---|---|---|---|
| plane | 4 | 4 | 0 | 0 |
| cylinder | 2 | 3 | 1 | 0 |
| sphere | 2 | 3 | 1 | 2 (the poles) |
| cone with its apex | 2 | 3 | 1 | 1 (the apex) |
| torus | 1 | 2 | 2 | 0 |

```{image} ../images/cn_natural_faces.png
:alt: The natural faces of a cylinder, a sphere and a cone; their seams in orange, the poles of the sphere and the apex of the cone in red
```

```{image} ../images/cn_natural_pcurves.png
:alt: The outer wires of the three faces in the (u, v) plane: rectangles run counter-clockwise, the seam sides in orange, the degenerate sides dashed in red
```

The wire of the cylinder:

```{literalinclude} ../examples/concepts.py
:start-after: "# [seam]"
:end-before: "# [/seam]"
:dedent: 4
```

Edge 1, the seam, comes twice: forward up the side u = 2π, reversed down the side u = 0. In a
shell, its two uses have opposite senses: a cylindrical face alone is a manifold, orientable shell.
The degenerate edges are left out when the uses of the edges of a shell are counted
(`brep_pr02_explore.md` § 3.3): a sphere alone, with its seam and its two poles, is a closed shell.

The design note `brep_core.md` § 3.4 gives the opposite pairing (`Forward` with u = u1); the code
follows `brep_pr04_face_natural.md` § 3.3, as above.

## Which directions close: `surface_closure`

`brep.surface_closure(surface, tol, n_samples=9)` tells which directions of a surface close and
which sides collapse. It samples the four sides of the parameter rectangle: u is closed when
S(u1, v) and S(u2, v) are within `tol` at every sample, a side is degenerate when all its samples
are within `tol` of each other (`brep_pr04_face_natural.md` § 3.1).

```{literalinclude} ../examples/concepts.py
:start-after: "# [closure]"
:end-before: "# [/closure]"
:dedent: 4
```

The test is numerical: it needs no method of the surface classes and applies to any surface
(B-splines, surfaces of revolution, offsets). The flags `degenerate_u1` and `degenerate_u2` give the
sides u = u1 and u = u2. `make_face(m, surface, wire)` runs it at the larger of `tol` and
`pcurve_tol` (`brep_pr05_face_wire.md` § 8).

## Exact and approximated pcurves

A pcurve is exact, with no deviation, when:

- the curve of the edge is a `CurveOnSurface3d` on the same surface object as the face (the test is
  on the identity of the object, not on the geometry): the natural faces, the faces built by
  `make_face_from_pcurves`, the intersection curves of sections and booleans
  (`brep_pr05_face_wire.md` § 3.1);
- the face lies on a `gbs.Plane` and the edge curve is a B-spline (`brep2b_pr08_exact_plane_pcurves.md`):
  the straight edges of planar faces, for instance.

Otherwise the face builder projects points of the edge onto the surface and interpolates them at
the parameters of the edge, so that the pcurve is parametrized like the edge. The interpolation
starts with `n_samples_min` points (9) and doubles them until the deviation is below `pcurve_tol`,
up to `n_samples_max` (1025); beyond, the face is refused with `BuildErrc.pcurve_approximation`. A
point of the edge farther than `pcurve_tol` from the surface gives `BuildErrc.edge_off_surface`
(`brep_pr05_face_wire.md` § 3.2, § 3.4). These are fields of `brep.MakeFaceOptions`, with
`pcurve_degree` (3) and `tol` (1e-6); the default `pcurve_tol`, 1e-5, is the constant
`brep_pcurve_approx_tol` of `gbs/gbsconstants.h`.

The deviation reached becomes the tolerance of the edge, and the tolerances of its vertices grow
with it. The patch below is bounded by two arcs of ellipses, sections of a cylinder by oblique
planes, and two segments:

```{literalinclude} ../examples/concepts.py
:pyobject: oblique_patch
```

```{literalinclude} ../examples/concepts.py
:start-after: "# [projected]"
:end-before: "# [/projected]"
:dedent: 4
```

With the default `pcurve_tol`, the pcurves of the arcs deviate by 2.79e-6 from the ellipses, and
their edges take that tolerance; the segments keep 1e-6. Asking for 1e-6 makes the builder sample
more points, and every edge keeps the default tolerance.

A circle is not a B-spline: the pcurve of a circle on a plane is approximated too. In the face
with holes of [Orientation](orientation.md), the round hole has a tolerance of 1.57e-6, the
straight edges 1e-6.

## Seams of faces built from wires

On a closed surface, a point of the seam has two values of u. The face builder picks, for the
points of an edge on the seam, the value that keeps the pcurves of the wire continuous. An edge or
a wire that goes across the seam is refused (`BuildErrc.crosses_seam`): the pcurves are not unrolled beyond the bounds of
the surface, and the edge must be split at the seam first, by `split_edge`
(`brep_pr05_face_wire.md` § 3.3).

```{literalinclude} ../examples/concepts.py
:start-after: "# [crosses_seam]"
:end-before: "# [/crosses_seam]"
:dedent: 4
```

When a face of a STEP file goes round a closed surface without a seam edge (a band of a cylinder
bounded by two circles), the reader inserts the seam and splits the edges it meets (design note
`step_pr07_seam.md`).

## Limits

| Limit | Status | Source |
|---|---|---|
| An edge or a wire across the seam of a closed surface is refused: the caller splits it | below the target | `brep_pr05_face_wire.md` § 3.3, § 4 |
| The pcurve of an analytic curve (a circle, an ellipse) on a plane or a cylinder is an interpolation, not an exact 2D curve | below the target | this page; `pcurve.h` (`plane_pcurve` handles B-splines only) |
| A `CurveOnSurface` wrapped in another curve (`CurveTrimmed`, `CurveReversed`), or on an equal but distinct surface object, is projected instead of extracted | by design (correct, approximated) | `brep_pr05_face_wire.md` § 3.1 |
| The deviation of a projected pcurve is measured at the midpoints, quarters and parabola tops of the interpolation intervals: the tolerance of the edge is about 0.02 % below the deviation found by dense sampling (2.7888e-6 for 2.7893e-6 on the patch above) | known, accepted | `brep_pr05_face_wire.md` § 9 |
| The 9 parameters of `check` fall on the interpolation points of a projected pcurve, where it is exact: `check` does not measure its deviation | below the target | this page (`concepts.py`, `verify`) |
| `surface_closure` samples 9 points per side: a closure between the samples is missed | by design | `brep_pr04_face_natural.md` § 3.1 |

## See also

- [The data model](data_model.md), [Orientation](orientation.md), [Tolerances](tolerances.md).
- [Building shapes](../guide/02_building_shapes.md): `make_face` and its options.
- [Builders and sewing](../architecture/builders_and_sewing.md).
- Design notes: [brep_pr04_face_natural.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr04_face_natural.md),
  [brep_pr05_face_wire.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr05_face_wire.md),
  [brep2b_pr08_exact_plane_pcurves.md](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2b_pr08_exact_plane_pcurves.md).
