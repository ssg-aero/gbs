# N-sided filling

`gbs.fill_n_sided` fills a hole bounded by n curves with one surface, tangent along each curve to
a given plane: the tangent plane of the surface next to that side. The fillet operations use it
for the corners where fillets of different radii meet (the vertex blends of
[Fillets and chamfers](08_fillets_and_chamfers.md)); it also works on its own, on curves and
directions of any origin. It belongs to the core of gbs (`gbs/nsided.h`), not to the BREP kernel:
it takes curves and returns a surface, with no model. The other ways to build a surface from
curves are in [Building surfaces](../../geometry/guide/07_building_surfaces.md).

```{image} ../images/ns_holes.png
:alt: Left, a hexagonal hole in a paraboloid filled by an orange surface; right, a pentagonal hole in a saddle filled the same way
```

Every line of code below comes from the script
[`nsided.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/nsided.py),
which the tests run.

## Ribbons

Each side of the hole is a `Ribbon(curve, cross, t0=0, t1=1)`:

- `curve`, a 3D curve P(t) on [t0, t1], the side of the hole;
- `cross`, a 3D curve X(t) of the same parameter: the cross direction, tangent to the surface next
  to the side and pointing into the hole.

The direction of X sets the tangent plane along the side. Its length counts by its variation along
the side: the derivative of the surface next to the side, across it, gives the best surface, and a
constant factor on a side changes nothing. The ribbons follow one another round the hole, the end
of each at the start of the next, counter-clockwise seen from the side their normals
P′ × X point to.

## The octant of a sphere

The octant x, y, z > 0 of the unit sphere is bounded by three quarter great circles. Along each,
the tangent plane of the sphere holds a constant direction into the octant, along an axis:

```{literalinclude} ../examples/nsided.py
:pyobject: octant_ribbons
```

```{literalinclude} ../examples/nsided.py
:start-after: "# [octant]"
:end-before: "# [/octant]"
:dedent: 4
```

`fill_n_sided` returns an `NSidedSurface`:

| Field | Meaning |
|---|---|
| `surface` | a bicubic `BSSurface3d` on $[-1, 1]^2$ |
| `polygon` | the regular polygon of its domain, inscribed in the unit circle; side i is the image of ribbon i |
| `deviation` | the largest distance of the surface to the curves, measured along the sides |
| `angle` | the largest sine of the angle of its normal to the ribbons' normals along the sides |
| `spans` | the number of spans of the B-spline in each direction |

The surface is meant to be trimmed by `polygon`: outside it, the B-spline has no meaning. The
script measures the gap of a surface to a target on a grid of the domain:

```{literalinclude} ../examples/nsided.py
:pyobject: largest_gap
```

The surface meets the sides within 1e-5 in position and angle (`approx_tol` and `angular_tol`).
Inside, it is the surface of least bending energy under those conditions, and that surface is
not the sphere: it lies up to 4.1 % of the radius inside it, here with 32 × 32 spans.

## A guide sphere

When the hole is known to be near a sphere, a `GuideSphere(centre, radius, weight)` pulls the
surface toward it inside the hole, fading to nothing at the sides, where the ribbons alone hold
the tangent planes:

```{literalinclude} ../examples/nsided.py
:start-after: "# [guide]"
:end-before: "# [/guide]"
:dedent: 4
```

With the guide the surface is within 4.6e-4 of the sphere, about ninety times closer:

```{image} ../images/ns_octant.png
:alt: The octant filled twice, coloured by the signed distance to the sphere; without guide, up to 0.041 inside it at its middle; with the guide sphere, uniform
```

A `GuideSphere` is read only: `options.sphere` gives back a copy, so a field set on it would
change nothing. Assign a new one, or `None` to remove it.

## Holes in a paraboloid and a saddle

A surface of the second degree whose sides are the images of the polygon by an affine map is
found again by `fill_n_sided` (such a surface has the least bending energy). The script cuts
holes in the graphs z = f(x, y) of two quadratic functions, the paraboloid
$z = (x^2 + y^2)/2$ and the saddle $z = (x^2 - y^2)/2$, above a regular polygon of the plane.
Above each side, the graph is a parabola, exactly a Bézier curve of degree 2; the derivative of
the graph across the side, into the hole, is linear along it:

```{literalinclude} ../examples/nsided.py
:pyobject: graph_ribbons
```

```{literalinclude} ../examples/nsided.py
:start-after: "# [holes]"
:end-before: "# [/holes]"
:dedent: 4
```

Both holes are filled with 8 × 8 spans, the paraboloid found again within 7e-6, the saddle within
1.1e-5. The figure at the top of the page shows them, the surface round each hole in grey.

## The domain

The domain is the regular polygon of n sides inscribed in the unit circle, inside the square
$[-1, 1]^2$ of the B-spline. Side i, from the vertex $V_i$ to $V_{i+1}$, counter-clockwise, is
the image of [t0, t1] of ribbon i, linearly: the surface at the point of the side at the fraction
s of its length is the curve of ribbon i at $t_0 + s\,(t_1 - t_0)$.

```{image} ../images/ns_domain.png
:alt: The square [-1, 1]² cut into 8 x 8 spans, the regular hexagon of the domain inscribed in the unit circle, its sides numbered by their ribbons
```

## How the surface is computed

1. **Cross derivatives.** Along each side, the derivative of the surface across the side in the
   domain is made of P′ and X, with coefficients linear along the side and fixed at the corners,
   where the derivatives along both sides must be the tangents of the two curves meeting there.
2. **Least squares.** A bicubic B-spline of N × N uniform spans minimizes its bending energy,
   $\int |S_{uu}|^2 + 2|S_{uv}|^2 + |S_{vv}|^2$ over the polygon, with its points on the curves and
   its normals along the ribbons' (weight `side_weight`), and its cross derivatives near those of
   step 1 (weight `cross_weight`, none at the corners).
3. **Refinement.** N is doubled from 4 until the sides are within `approx_tol` and `angular_tol`
   and the shape inside moves less than `shape_tol` from one doubling to the next, up to
   `max_spans`.

The weights are relative to the size of the hole: the same hole at another scale gives the same
surface to scale. The design note `brep6_pr02_nsided.md` § 4 gives the reasons, and the methods
tried and dropped (a Kato surface on the ribbons sagged by a third of the depth of a pentagonal
hole in a paraboloid).

## Options

`NSidedOptions()` takes no argument; its fields are set one by one.

| Field | Default | Meaning |
|---|---|---|
| `approx_tol` | 1e-5 | largest distance of the surface to the curves along the sides |
| `angular_tol` | 1e-5 | largest sine of the angle of its normal to the ribbons' along the sides |
| `max_spans` | 64 | largest number of spans in each direction (8 at least) |
| `side_weight` | 1e5 | weight of the positions and normals along the sides (positive) |
| `cross_weight` | 1e3 | weight of the cross derivatives along the sides, none at the corners (0: none) |
| `shape_tol` | 0 | largest move of the shape inside from one doubling to the next (0: 2e-3 of the size of the hole, 10 `approx_tol` at least) |
| `side_samples` | 0 | samples on each side for the checks (0: 64 per span, 256 at least) |
| `sphere` | `None` | a `GuideSphere` |

Fewer spans allowed may not reach the tolerances. A fit takes about 70 MB at 64 spans and 300 MB
at 128 (`gbs/nsided.h`).

## Use by the vertex blends

At a vertex blend, `fillet` builds one ribbon per side of the hole between the fillets
(design note `brep6_pr03_vertex_blends.md` § 4.5):

- at the end of a fillet, its section, with the derivative of the fillet along its edge, toward
  the vertex, as cross direction;
- along a joining curve on a face, the curve, with a cross direction in the tangent plane of the
  face, normal to the curve, toward the hole.

It allows up to 128 spans, and adds a guide sphere when the sides of the hole nearly lie on one
sphere: the sphere nearest the sides, its weight 1e4 fading to nothing as the sides depart from it
(5 % of its radius, or a sine of 0.2 between the normals). So a vertex blend tends to the sphere
of the corner as the radii of its fillets become equal. The B-spline is then trimmed by the
polygon of its domain into a face of the solid.

## Errors

`fill_n_sided` is not an operation on a model: it raises Python exceptions, not `brep.BRepError`.

| Exception | Cases |
|---|---|
| `ValueError` | fewer than three ribbons; options out of range (tolerances or `side_weight` not positive, fewer than 8 spans allowed); a ribbon without curve, cross direction or interval; a curve whose derivative vanishes; a cross direction null or along its curve; sides that do not follow one another, or whose gap at a corner is above twice `approx_tol`; ribbons whose normals disagree at a corner beyond `angular_tol`; a corner where the hole is not convex, or a cross direction that does not point into it |
| `RuntimeError` | tolerances that `max_spans` cannot reach; the message gives the three criteria at the last doubling |

```{literalinclude} ../examples/nsided.py
:start-after: "# [errors]"
:end-before: "# [/errors]"
:dedent: 4
```

The first call gives its ribbons out of turn; the second allows 8 spans, where the octant needs
32. `brep.BRepError` derives from `RuntimeError`: an `except RuntimeError` clause round a fillet
catches the refusals of the fillet too.

## Limits

- The surface has the least bending energy, not a given shape: on the octant of a sphere it lies
  4 % of the radius inside the sphere without a guide sphere.
- The surface is tangent (G1) to the ribbons along the sides, not curvature continuous: its
  curvature jumps along them. So do the vertex blends built on it, where CATIA has curvature
  continuity as an option (`brep_palier6_vertex_blends.md` § 0).
- The domain is a regular polygon whatever the lengths of the sides: the surface converges slowly
  near corners whose angles differ much from those of the polygon (64 spans for the octant in the
  measures of the design note, 32 here).
- The weight of the sides limits the precision to a few 1e-6 on a surface known exactly, such as
  a plane.
- A hole that is not convex at a corner is refused.

Sources: design note `brep6_pr02_nsided.md` § 8 and `brep6_pr03_vertex_blends.md` § 4.6.

## See also

- [Fillets and chamfers](08_fillets_and_chamfers.md): the vertex blends.
- [Fillets: architecture](../architecture/fillets.md#the-n-sided-surface): the decisions and the
  known limits.
- [Python reference](../reference/python.md) and [C++ reference](../reference/cpp.md).
