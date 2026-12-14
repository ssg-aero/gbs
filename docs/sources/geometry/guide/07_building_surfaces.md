# Building surfaces

A surface is seldom given by its poles. This chapter builds surfaces from curves: through a row of
sections (a loft), and through a network of crossing curves (a Gordon surface).

```{image} ../images/lo_blade.png
:alt: A twisted, tapered blade as a smooth surface through four profile sections drawn in red
```

Every line of code below comes from the script
[`lofting.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/lofting.py),
which the tests run.

Other ways of building a surface are in other chapters: through a grid of points
([Interpolation](05_interpolation.md)), near scattered points
([Approximation](06_approximation.md)), by turning or pushing a curve
([Conics and primitives](04_conics_and_primitives.md)), and over a hole bounded by n curves
([N-sided filling](../../brep/guide/09_n_sided_filling.md), in the guide of the BREP kernel since
the fillets use it).

## Lofting through sections

```{literalinclude} ../examples/lofting.py
:pyobject: section
```

```{literalinclude} ../examples/lofting.py
:start-after: "# [loft]"
:end-before: "# [/loft]"
:dedent: 4
```

`gbs.loft(sections)` returns the B-spline surface that holds every section, in their order. u
runs along the sections and v across them, from 0 at the first to 1 at the last. The surface has
one row of poles per section.

- The sections need not have the same degree, knots or number of poles: they are first brought to
  a common degree and common knots, without changing their shape. They may also have different
  bounds; the surface runs from 0 to 1 along u.
- The degree across the sections is 3 by default (the second argument), and never more than the
  number of sections less one: two sections give a ruled surface.
- The sections must run the same way, and their starting points should be aligned: nothing is
  detected nor corrected, and sections that run opposite ways give a twisted surface.

### The parameters of the sections

Each section is a curve of constant v. By default gbs computes these values from the distances
between the sections (the chord lengths between their poles, averaged): the five sections above,
closer together at the bottom, are at v = 0, 0.137, 0.333, 0.670 and 1. They can also be imposed:

```{literalinclude} ../examples/lofting.py
:start-after: "# [imposed]"
:end-before: "# [/imposed]"
:dedent: 4
```

```{image} ../images/lo_loft.png
:alt: Twice the same five sections and the surface through them; on the left the lines of constant v are evenly spaced in height, on the right they are denser at the bottom where the sections are closer
```

Both surfaces hold the five sections. They differ between them, and in how the parameter v runs:
with the computed values (left) v follows the distance, with even values (right) the surface runs
faster where the sections are far apart. Impose the values when they mean something, a spanwise
position for instance, or when two lofts must share them.

### Sections that are not B-splines

```{literalinclude} ../examples/lofting.py
:start-after: "# [converted]"
:end-before: "# [/converted]"
:dedent: 4
```

`loft` takes any curves. Those that are not polynomial B-splines (rational curves, offsets,
curves on a surface...) are first converted to one, of degree 5; the result is always a polynomial
`BSSurface3d`. The surface then holds the conversions, not the sections. Here it stays within
3e-6 of the first arc.

The conversion samples the section, then fits the samples
([Approximation](06_approximation.md)):

- the third argument, 0.01 by default, sets the sampling: an angle between consecutive samples,
  not a distance. A smaller value gives more samples;
- the fit is always to 1e-3 at most and 1e-4 on average, in the unit of the model. These two
  tolerances cannot be given;
- the converted section is parametrized by the length along its samples, not by the parameter of
  the section: the surface above runs along u from 0 to 3.1415, the length of the arc of radius 1.

On a large model the parameters are large too: the same two arcs with radii of 1000 give
sections parametrized from 0 to 3141, and a surface within 1.2e-4 of the first arc.

`gbs.loftbs` is the same for polynomial B-spline curves only, with no conversion; it refuses the
others. In C++, `gbs::loft` keeps rational sections rational and returns a rational surface.

### A blade

Closed sections make a closed surface. Here a profile is scaled, twisted and stacked at four
heights by moving its poles, which moves the curve the same way:

```{literalinclude} ../examples/lofting.py
:start-after: "# [blade]"
:end-before: "# [/blade]"
:dedent: 4
```

The four sections have the same knots, being copies of one curve: the loft adds nothing along u.
The surface closes on itself along the trailing edge, where its two sides u = u1 and u = u2 are
the same curve.

### Contours in pieces, along a stacking line

`loft_pieces` skins contours cut in pieces, each piece on its own at the same parameters v: pieces
that share their end poles give surfaces that share those boundaries bit for bit, the faces of a
closed shell. With few sections the surfaces do not follow the stacking line between them; with
two they are straight. Given a spine, read at the same parameters v as the sections, each column
of poles is taken as its foot on the spine plus its position relative to it: at every section it
leaves with the spine's derivative plus that of the relative positions, as the loft without spine
interpolates them. A section moved along the spine gets the spine's own derivative. The degree
across rises to `q` (3 by default) even through two sections, up to 2 n - 1 for n sections:

```{literalinclude} ../examples/lofting.py
:start-after: "# [spine]"
:end-before: "# [/spine]"
:dedent: 4
```

The two sections are the same oval, the second moved along the spine. Halfway up, the guided
surfaces are the oval moved to the spine's point (the cubic across reproduces the parabola of the
spine); the straight ones miss it by the spine's bulge, 0.3. Along a spine that is not a
polynomial the guided surfaces are close, not exact: the same contour moved along a quarter circle
of radius 2 is missed by 0.030 halfway with two sections, against 0.59 without the spine.
Parameters outside the spine's, two consecutive sections at the same point of the spine, and two
consecutive sections of a piece that are the same curve (the surface would shrink to a curve) are
refused; a single point common to every section is accepted.

The tangents relative to the feet are the default, `tangent=LoftSpineTangent.relative`. The other
choice, `tangent=LoftSpineTangent.along_spine`, is the method of The NURBS Book (10.3): every column
leaves each section along the spine's tangent, scaled by its own spacing over the spine's. It suits
sections that the spine orients. Sections that twist or change shape lose each column's own way
across at every section, and the surfaces swing between them:

```{literalinclude} ../examples/lofting.py
:start-after: "# [relative]"
:end-before: "# [/relative]"
:dedent: 4
```

Measured by the largest curvature along v times the span (kappa L), the five sections turning by
1.2 rad give 1.10 without the spine, 1.10 relative to the feet and 13.4 along the spine's tangent.
Blades of 4 to 9 sections twisting by 0.5 to 1.5 rad and shrinking by 40 % along curved spines
give 1.1 to 4 without the spine, the same within 1 % relative to the feet (at the same degree, on
these cases; elsewhere, at q 3, up to 39 % above without waves), and 3.9 to 23 along the spine's
tangent. Through two sections, where the loft without spine is straight, relative to the feet was
the smoother of the two guided lofts on these blades, not on every case.

Keep the default for sections that twist, scale or change shape along the spine (blades, ducts
whose section turns); take `along_spine` for sections that the spine orients, which should leave
along its tangent. A section moved along the spine without turning gives the same surfaces either
way. Both share the same refusals and the same boundaries between pieces, bit for bit; for
rational pieces, the default takes the weights' own variation from the same interpolation across
the sections.

## A Gordon surface through a network

A loft holds curves in one direction only. When curves are known in both, a Gordon surface holds
them all.

```{literalinclude} ../examples/lofting.py
:start-after: "# [network]"
:end-before: "# [/network]"
:dedent: 4
```

```{literalinclude} ../examples/lofting.py
:start-after: "# [gordon]"
:end-before: "# [/gordon]"
:dedent: 4
```

```{image} ../images/lo_gordon.png
:alt: A surface through a network of four red curves one way and four blue curves the other way, which bulge between their sixteen crossing points
```

`gbs.gordonbs(u_curves, v_curves, tol)` takes the curves that run along u, in the order of
increasing v, then the curves that run along v, in the order of increasing u. Each curve along u
is a curve of constant v of the surface, and each curve along v a curve of constant u.

### What the network must satisfy

- Every curve of one family crosses every curve of the other, within `tol` (1e-6 by default).
- **The crossings must be at the same parameters on all the curves of a family**: the curve along
  y number i must cross every curve along x at the same parameter of those curves, here `u[i]`.
  This is what interpolating each family with the same list of parameters ensures above. Curves
  interpolated with `CHORD_LENGTH`, each with its own parameters, cross at different parameters
  and are refused.

gbs raises a `ValueError` otherwise, with the distance found. It does not reparametrize the
curves to make them agree; do it before, with `CurveReparametrized` and an approximation, or build
the curves with common parameters.

The curves must be polynomial `BSCurve`; rational ones are not accepted.

### How it is made

A Gordon surface is a sum of three surfaces: the loft through the curves of the first family,
plus the loft through those of the second, less the surface through the crossing points alone.

```{literalinclude} ../examples/lofting.py
:start-after: "# [parts]"
:end-before: "# [/parts]"
:dedent: 4
```

```{image} ../images/lo_gordon_parts.png
:alt: Three surfaces side by side: the loft through the red curves, smooth the other way; the loft through the blue curves, bulging like them; the smooth surface through the sixteen crossing points
```

The first surface misses the bulges of the blue curves, the second has them but misses the red
curves between the crossings, the third knows the crossings only. Their sum less the third holds
both families, and the script checks that it is the surface `gordonbs` returns.

## In C++ only

| Function | What it does |
|---|---|
| `gbs::loft(curves, spine, ...)` | a loft guided by a spine curve: at each section, the position and the tangent of the spine set the surface across |
| `gbs::loft_approx(curves, spine, ...)` | a loft that approaches many sections in the least-squares sense, with fewer rows of poles than sections |
| `gbs::loft` on rational curves | a rational loft, with no conversion |
| `gbs::MovingFrame` | frames along a path, for sweeping a profile |

The chapter on the C++ API shows them.

## Limits

- No surface swept along a path, no Coons patch and no ruled surface between two curves by name
  (a loft of two sections is one). The BREP kernel sweeps a profile along a path into faces
  ([Sweeps](../../brep/guide/05_sweeps.md)).
- A loft imposes no tangent across its first and last sections, and no continuity with a
  neighbouring surface; `loft_pieces` with a spine takes the spine's tangent at every section.
- Rational sections are interpolated in homogeneous space: between the sections, the surface
  depends on the scale of each section's weights. A contour moved along a quarter circle of
  radius 2 through two sections, its weights all 2.5 at the second (the same curve), is missed by
  0.073 relative to the feet and 0.39 along the spine's tangent, instead of 0.030.
- Interpolated in homogeneous space, the poles of the surface may get weights that are zero or
  negative (The NURBS Book, § 10.3), even when the sections have comparable weights, once the
  degree across the sections rises: none at q 2 on the cases measured, more and more from q 3 to
  q 5, with either tangent of `loft_pieces` along a spine. `loft_pieces` with a spine refuses such
  a surface, including a few whose denominator would stay positive (the test reads the weights of
  the poles); `loft` and `loft_pieces` without spine return it as it is, and it may then pass
  through a weight of zero. Lower `q`, or bring the weights of the sections closer.
- Sections that are far from similar, or far from evenly placed for their number, make the
  surface swing between them, as any interpolation does: add sections where the shape changes
  fast.
- In Python the loft of rational sections is polynomial, by approximation.
- The loft guided by a spine has a test that draws its result without checking it, marked to be
  fixed in the sources: take it as experimental.
