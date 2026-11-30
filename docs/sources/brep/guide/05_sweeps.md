# Sweeps

A sweep moves a profile through space and keeps the surfaces it traces. gbs has three:
`make_prism` moves the profile along a straight vector, `make_revolution` turns it around an
axis, `make_pipe` carries it along a path. All three take an edge, a wire or a face, and give a
face, a shell or a solid.

```{image} ../images/sw_elbow.png
:alt: A disk swept along an elbow: two cylinders and a torus, the path in red
```

Every line of code below comes from the script
[`sweeps.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/sweeps.py),
which the tests run.

## What a sweep gives

| Profile | Result |
|---|---|
| an edge | a face (a shell along a path of several edges) |
| a wire | a shell |
| a face | a solid, closed by the profile and its copy at the end of the sweep |

Each edge of the profile gives one face: the natural face of the surface it sweeps, bounded by
the iso-lines of that surface. The two ends of a face profile are copies of the profile. The faces
are then sewn into a shell (`sew`, chapter [Building shapes](02_building_shapes.md)). A failed
sweep raises `brep.BRepError` and leaves the model as it was.

Every sweep returns a `SweepResult`:
- `shape`: the face, shell or solid;
- `approximated`: how many curves, and surfaces of a pipe, were approximated by B-splines;
- `deviation`: the largest deviation of these approximations.

## Extruding a face

The plate of chapter [Getting started](01_getting_started.md), here drilled from the start: the
face is bounded by a rectangle and holds a circle as a hole.

```{literalinclude} ../examples/sweeps.py
:pyobject: plate_with_hole
```

`make_face` takes the outer wire, then the list of the holes. `make_prism` extrudes the face along
a vector: the vector gives the direction and the length.

```{literalinclude} ../examples/sweeps.py
:start-after: "# [prism]"
:end-before: "# [/prism]"
:dedent: 4
```

`surface_kinds` counts the faces of a shape by the type of their surface:

```{literalinclude} ../examples/sweeps.py
:pyobject: surface_kinds
```

The four sides are planes, the wall of the hole is an exact cylinder, the two ends are planar
copies of the profile. Nothing was approximated. `volume` adds the signed volumes of the outer
shell and of the cavities of a solid; here it is the area of the plate times its thickness.

```{literalinclude} ../examples/sweeps.py
:pyobject: volume
```

```{image} ../images/sw_prism.png
:alt: The drilled plate, extruded: six planar faces and a cylinder
```

An edge gives a face, a wire a shell:

```{literalinclude} ../examples/sweeps.py
:start-after: "# [kinds]"
:end-before: "# [/kinds]"
:dedent: 4
```

## Exact surfaces

A sweep keeps the surfaces analytic when the geometry allows it. Only the curves that are neither
primitives nor B-splines are approximated.

| Edge of the profile | `make_prism` along d | `make_revolution` around an axis |
|---|---|---|
| segment | `Plane` if normal to d, else an exact B-spline | in a half plane of the axis: `CylindricalSurface` if parallel to it, `ConicalSurface` if oblique, `Plane` if normal to it (a disc, a ring, a sector); on the axis: no face; otherwise an exact rational B-spline |
| circle | `CylindricalSurface` if d is along its axis, else an exact rational B-spline | in a plane of the axis: `SphericalSurface` if centred on it, `ToroidalSurface` if not; otherwise an exact rational B-spline |
| B-spline, other primitive | the exact NURBS extrusion | the exact NURBS revolution |
| any other curve | a cubic B-spline interpolated within `approx_tol` | the same |

The same plate extruded along a leaning vector keeps two planar sides (the sides along y, normal
to the vector); the two other sides and the wall of the hole become exact B-spline surfaces:

```{literalinclude} ../examples/sweeps.py
:start-after: "# [oblique]"
:end-before: "# [/oblique]"
:dedent: 4
```

A segment normal to the axis of a revolution sweeps a planar face: a disc when the segment
touches the axis, a ring otherwise, bounded by the circles its ends describe; a sector or a part
of a ring, bounded by two radii too, for a partial turn. A plane has no seam: a boolean or a fillet
meets the face whole, as it meets the end of a cylinder. These planar faces come first among the
faces of the result.

A curve that is neither a primitive nor a B-spline is interpolated by a cubic B-spline on the
parameter of its edge, the number of points doubled from 64 up to 4096 intervals until the
deviation is under `approx_tol` (1e-5). It is counted in `approximated`, and the faces are sewn
within the deviation reached. Beyond 4096 intervals, the sweep fails with
`BuildErrc.pcurve_approximation`.

## Turning a profile around an axis

The profile lies in the half plane x ≥ 0 of the plane y = 0. Its edges are chosen to give every
kind of surface: a segment normal to the axis, a segment parallel to it, a quarter circle off the
axis, an oblique segment, a quarter circle centred on the axis, and a last segment on the axis.

```{literalinclude} ../examples/sweeps.py
:start-after: "# [axes]"
:end-before: "# [/axes]"
```

```{literalinclude} ../examples/sweeps.py
:pyobject: arc
```

```{literalinclude} ../examples/sweeps.py
:pyobject: knob_profile
```

`make_revolution` takes the profile, the origin and the direction of the axis, and the angle,
2π by default.

```{literalinclude} ../examples/sweeps.py
:start-after: "# [revolution]"
:end-before: "# [/revolution]"
:dedent: 4
```

Five edges give five faces: a plane (the disk at the bottom), a cylinder, a torus, a
cone and a sphere. The segment on the axis sweeps nothing. A complete turn has no end faces: the
profile meets itself. The volume is that of a cylinder, a quarter of torus, a truncated cone and a
half sphere: 25.2815960332..., which `volume` gives within 1e-9 of it.

```{image} ../images/sw_revolution.png
:alt: The profile and the axis in red, then the solid of revolution: a cylinder, a torus, a cone and a sphere
```

The disk at the bottom being a plane, the circle between it and the cylinder takes a fillet or a
chamfer as the circle of an extruded cylinder does ([Fillets and chamfers](08_fillets_and_chamfers.md)):

```{literalinclude} ../examples/sweeps.py
:start-after: "# [disk_fillet]"
:end-before: "# [/disk_fillet]"
:dedent: 4
```

### A partial turn

An angle in (0, 2π) leaves two end faces, copies of the profile at the start and turned by the
angle at the end; the disk at the bottom becomes a sector, the third plane:

```{literalinclude} ../examples/sweeps.py
:start-after: "# [partial]"
:end-before: "# [/partial]"
:dedent: 4
```

```{image} ../images/sw_partial.png
:alt: The same profile turned by three quarters of a turn: the two planar end faces are seen
```

### A face with a hole: a cavity

A face with a hole, turned completely, sweeps two closed shells. The largest is the outer shell
of the solid; the other is a cavity. Here a square with a round hole sweeps a thick ring with a
torus inside it:

```{literalinclude} ../examples/sweeps.py
:pyobject: square_with_hole
```

```{literalinclude} ../examples/sweeps.py
:start-after: "# [cavity]"
:end-before: "# [/cavity]"
:dedent: 4
```

The volume is the area of the section times the length of the circle its centre describes
(Pappus): 2π · 2 · (4 − π/4). Turned by half a turn, the same face gives a solid without cavity:
the hole opens on the two end faces.

```{image} ../images/sw_cavity.png
:alt: The ring in transparency, its cavity, a torus, in orange
```

## Sweeping along a path

`make_pipe` carries the profile along a path, an edge or a wire, by a moving frame. The profile is
taken as it is: the frame at the start of the path is the reference, and the rigid motion that
brings that frame to a point of the path brings the profile with it. The profile need not lie in
the plane normal to the path, nor touch it.

### An elbow

The path is a segment, a quarter of circle and a segment, tangent at their junctions; the profile
is a disk normal to the first segment at its start.

```{literalinclude} ../examples/sweeps.py
:pyobject: disk
```

```{literalinclude} ../examples/sweeps.py
:pyobject: elbow
```

```{literalinclude} ../examples/sweeps.py
:start-after: "# [elbow]"
:end-before: "# [/elbow]"
:dedent: 4
```

The exact surfaces are recognized on the motion of the frame, not on the type of the path: along
a segment, where the frame translates, the faces are those of `make_prism` (here cylinders);
along an arc of circle, where the frame turns around the axis of the circle, those of
`make_revolution` (here a torus). The arc is recognized on its points, whatever the type of its
curve. The volume is π r² times the length of the path (Pappus), within 1e-6 of it here.

```{image} ../images/sw_elbow.png
:alt: The elbow pipe in transparency, its path in red
```

### A helix and the frame

Along a helix, no surface is exact: each side of the profile gives a B-spline surface, the
profile placed by the frame at stations of the path and skinned, the stations doubled until the
surface is within `approx_tol` of the exact sweep. The path is a B-spline through points of a
helix; the profile, a square normal to the path at its start.

```{literalinclude} ../examples/sweeps.py
:pyobject: helix
```

```{literalinclude} ../examples/sweeps.py
:pyobject: square
```

`PipeOptions` sets the moving frame (`PipeFrame`):
- `RotationMinimizing`, the default: the frame turns as little as possible around the path;
- `Frenet`: the x axis of the frame is the principal normal of the path;
- `FixedBinormal`: the y axis is the projection of the direction `binormal` on the plane normal
  to the path.

```{literalinclude} ../examples/sweeps.py
:start-after: "# [helix]"
:end-before: "# [/helix]"
:dedent: 4
```

With the rotation-minimizing frame (left), the square turns about the path as it climbs: at the
end, no two of its corners are at the same height. With the binormal fixed along z (right), its
sides stay level. Both solids have the volume of the square times the length of the path.

```{image} ../images/sw_helix.png
:alt: A square swept along a helix: on the left the rotation-minimizing frame turns it, on the right the fixed binormal keeps it level
```

### A closed path

Along a closed path, the profile comes back onto itself and the pipe has no end faces. The path
here is a stadium: two half circles joined by two segments.

```{literalinclude} ../examples/sweeps.py
:pyobject: stadium
```

```{literalinclude} ../examples/sweeps.py
:start-after: "# [closed]"
:end-before: "# [/closed]"
:dedent: 4
```

```{image} ../images/sw_closed.png
:alt: A disk swept around a stadium: two tori and two cylinders, no end faces, the path in red
```

## Options

| Function | Options in Python |
|---|---|
| `make_prism(model, profile, direction, tol=1e-6)` | `tol`: tolerance of the faces and of the sewing |
| `make_revolution(model, profile, origin, direction, angle=2π, tol=1e-6)` | `angle` in (0, 2π]; `tol` |
| `make_pipe(model, profile, path, options=PipeOptions())` | `PipeOptions(tol=1e-6, approx_tol=1e-5, frame=PipeFrame.RotationMinimizing, binormal=(0, 0, 0))` |

`tol` of a pipe also bounds its corners (see below). `approx_tol` of a pipe is the largest
deviation of its B-spline surfaces from the exact sweep; the rotation-minimizing frame is computed
to `approx_tol / ρ`, where ρ is the largest distance of the profile from the start of the path.

`make_prism` and `make_revolution` have an `approx_tol` in C++ (`SweepOptions::approx_tol`, 1e-5
by default), for the curves that are neither primitives nor B-splines. It is not exposed in
Python: these sweeps always use 1e-5 there. `SweepOptions::stop` and `PipeOptions::stop` stop a
long sweep on request in C++ (`Cancelled`, the model as it was; see
[Stopping a long operation](12_cpp.md#stopping-a-long-operation)); not in Python either.

## Errors

Each failure raises `brep.BRepError`; its `code` is a `BuildErrc`, and the model is left as it
was.

| `BuildErrc` | Cause |
|---|---|
| `invalid_bounds` | `make_prism`: a null direction; `make_revolution`: an angle out of (0, 2π], a null axis; `make_pipe`: `tol` or `approx_tol` not positive, `FixedBinormal` with a null `binormal` |
| `invalid_id` | a dead profile or path, a profile that is not an edge, a wire or a face, a path that is not an edge or a wire |
| `empty_input` | the profile sweeps no surface (every edge on the axis of a revolution); `make_pipe`: an empty path |
| `non_generic_configuration` | `make_pipe`: a corner in the path, the profile beyond the radius of curvature of the path, a sweep that crosses itself, a frame undefined on the path, a closed path along which the profile does not come back onto itself |
| `pcurve_approximation` | an accuracy that cannot be reached: a curve that 4096 intervals do not approximate within `approx_tol`, a pipe surface beyond 4096 stations, a rotation-minimizing frame beyond 65 536 stations |

The path of a pipe must be G1. Two segments meeting at a right angle are refused:

```{literalinclude} ../examples/sweeps.py
:start-after: "# [errors]"
:end-before: "# [/errors]"
:dedent: 4
```

A corner is accepted only when its angle times ρ stays within the tolerance of the junction, the
larger of `tol` and of the tolerance of its vertex: that is the gap it would leave between two
faces. The other refusals of a pipe:
- **Fold**: the profile reaches beyond the radius of curvature of the path; the swept surface
  would fold on itself. A disk of radius 2.5 along an arc of radius 2 is refused.
- **Self-intersection**: the sweep crosses itself away from the folds, for example the turns of a
  helix that overlap.
- **Frame**: Frenet where the curvature of the path vanishes (along a segment) or where its
  binormal reverses; a fixed binormal along the tangent.

## Limits

| Limit | Status |
|---|---|
| `approx_tol` of `make_prism` and `make_revolution` not exposed in Python | binding to add |
| Pipe: the path must be G1; no mitred corners, no variable section, no second rail, no twist law | below the target; OCCT (`BRepOffsetAPI_MakePipeShell`) handles corners |
| Pipe: the self-intersection test works on polylines of the profile; an overlap smaller than their error (about 2 % of ρ for a circle) can escape | below the target |
| Pipe: a fold is refused as soon as the profile reaches the radius of curvature; a horn torus (R = r) is refused | by design |
| Pipe along a closed path that is not planar: the frame turns along the arcs to close, and the surfaces are approximated instead of exact | below the target |

The full list is on the page [Limits](../limits.md).

## See also

- [Sweeps and offsets](../architecture/sweeps_and_offsets.md): how the sweeps are built (surfaces,
  sewing, moving frame, refusals).
- [Tolerances](../concepts/tolerances.md): `tol` of the faces and of the sewing.
- [Invariants and errors](../concepts/invariants_and_errors.md): `BuildErrc`, rollback.
- [Booleans, sections and splits](06_booleans_sections.md): what to do next with a swept solid.
- [Python reference](../reference/python.md): `make_prism`, `make_revolution`, `make_pipe`,
  `PipeOptions`, `PipeFrame`, `SweepResult`.
- Design notes:
  [`brep2_pr08_sweep_offset.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep2_pr08_sweep_offset.md),
  [`brep4_pr02_pipe.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep4_pr02_pipe.md).
