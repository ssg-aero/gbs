# Export

Two C++ tools of `gbs-io/` prepare curves and surfaces for other programs. They are geometry, with
no dependence on the BREP kernel, and the exporters of that kernel to STEP and to IGES call them
([Data exchange](../../brep/architecture/data_exchange.md)). Neither is bound in Python on its
own.

## Any curve or surface as a NURBS

`gbs::nurbs_export::to_nurbs` (`gbs-io/to_nurbs.h`) returns a B-spline for any curve or surface,
within a tolerance, **with the same parameter**: the point of the result at t is near the point
of the original at t. That is what keeps valid the curves drawn in the parameters of a surface
when the surface is replaced.

- A B-spline is copied exactly, cut to the range asked for a curve.
- Any other curve is interpolated at its own parameters by a cubic B-spline. The deviation of
  each span is measured at its middle and at its quarters; a span that exceeds the tolerance is
  halved, and the interpolation done again.
- A surface is treated the same on a grid: a row or a column that exceeds the tolerance is
  halved.

The refinement has limits, 16 384 spans for a curve and 512 in each direction for a surface.
Beyond them the export goes on, and reports: `ApproxStats` counts the approximations made, those
that did not reach the tolerance, and the largest deviation.

This is another function than the method `to_nurbs()` of the analytic primitives
([Conics and primitives](../guide/04_conics_and_primitives.md)), which returns their exact
rational form with another parameter.

It differs from the approximation of [Approximation](../guide/06_approximation.md) in what it
keeps: the parameter, at the price of more poles. The approximation minimizes the distance and
lets the knots go where they serve.

## Removing knot spans that are too short

Design note:
[`export_knot_cleanup.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/export_knot_cleanup.md).

**The problem.** A knot span much shorter than what a CAD program resolves, such as a knot one
rounding error away from another, is valid for gbs. A reader that merges the knots closer than
its own tolerance then finds a multiplicity above the degree plus one, and drops the curve or the
surface. Each reader has its own tolerance.

**The answer.** `clean_knots` (`gbs-io/knot_cleanup.h`) removes the spans whose image, the piece
of curve they carry, is shorter than a given length:

1. A span [a, b] is removed by moving one of its two knots onto the other; a knot at an end of
   the domain never moves. The poles are kept.
2. The basis functions whose support holds the moved knot change: the curve moves on the
   degree + 1 spans on each side, by little since the span was short. The parameters keep their
   meaning.
3. At an end of the domain, the poles whose basis functions vanished are dropped; this is exact.
   Inside, the multiplicity reached is brought back to that of the two knots by knot removal
   (*The NURBS Book*, algorithm A5.8).
4. The result is compared with the original where it moved: both are refined to the union of
   their knots, and the largest distance between their poles bounds the distance between the two
   curves at equal parameters. A removal that exceeds the tolerance is undone, and the span kept.

For a surface, the spans are cleaned along u then along v, all the rows of poles together. For a
curve drawn in the parameters of a surface, the lengths are measured on the surface.

A knot vector that is not clamped is left as it is. The bounds are kept.

gbs itself avoids making such spans: a cut asked within `knot_eps` of a knot is made at the knot
([Evaluation and knots](evaluation_and_knots.md)).

**Cost.** The note measures 2.1 ms for a curve with 499 short spans, 22 ms for a surface of 50
rows with 199 short spans, and 5 ms for a surface of 200 × 200 poles with none. It does not name
the machine.

## Numbers written exactly

The writers of gbs print a floating-point number in the shortest decimal form that reads back to
the same number, with a decimal point whatever the locale of the program
(`gbs-io/real_format.h`). The JSON reader parses numbers in full precision. A file written and
read back gives the same numbers bit for bit; the tests check it.

Files are written to a temporary file in the same folder, then renamed over the target
(`write_text_atomic`): a reader never sees a file half written. This is atomic, not durable: the
data are not forced to the disk.

## Known limits

- `to_nurbs` produces many poles on curves that turn sharply, since it never moves a knot to
  where it would serve best.
- The cleaning works on clamped knot vectors only.
- Neither function is offered to Python on its own; the cleaning runs inside the STEP and IGES
  exports of solids, where it is on by default, and not inside `IgesWriter.add_geometry`.
