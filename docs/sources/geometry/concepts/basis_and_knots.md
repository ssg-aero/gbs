# Basis functions and knots

A B-spline curve of degree p is a sum of its poles $P_i$, each weighted by a basis function:

$$C(u) = \sum_{i=0}^{n-1} N_{i,p}(u)\, P_i$$

The basis functions $N_{i,p}$ are piecewise polynomials of degree p. They are set by the degree and
by a list of increasing numbers, the knots, and by nothing else: not by the poles, not by the
dimension of the space.

Every line of code below comes from the script
[`concepts.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/geometry/examples/concepts.py),
which the tests run.

## The basis functions

`gbs.basis_function(u, i, p, d, knots)` gives the derivative of order d of $N_{i,p}$ at u (its
value when d = 0):

```{literalinclude} ../examples/concepts.py
:pyobject: basis
```

The eleven knots 0, 0, 0, 0, 1, 2, 3, 4, 4, 4, 4 give seven cubic functions:

```{image} ../images/co_basis.png
:alt: Seven bell-shaped curves over the interval 0 to 4, each spanning at most four intervals between knots; the first is 1 at u = 0 and the last is 1 at u = 4
```

- There are as many basis functions as poles: the number of knots, less the degree, less one.
- Each is positive or zero, and they sum to 1 at every parameter: a point of the curve is a
  weighted mean of the poles.
- Each is zero outside p + 1 consecutive intervals between knots, so that at most p + 1 of them are
  not zero at a parameter: moving a pole changes the curve on those intervals only. At u = 1.5 the
  seven functions are 0, 1/32, 15/32, 23/48, 1/48, 0, 0.
- The first knot and the last are repeated p + 1 times here. The first function is then 1 at the
  first knot and the last is 1 at the last knot: the curve starts at its first pole and ends at its
  last one. Such knots are said clamped. gbs does not demand them; the curves built in this guide have them.

## Flat knots, knots and multiplicities

The knots above are written flat: each as many times as it counts. The same knots can be written
as distinct values with their multiplicities. The constructors of the curves and surfaces take
both forms; the curves keep the flat one, and give either: `knotsFlats()`, or `knots()` and
`mults()`.

```{literalinclude} ../examples/concepts.py
:start-after: "# [knots]"
:end-before: "# [/knots]"
:dedent: 4
```

`gbs.unflat_knots` gives the same as a list of pairs (knot, multiplicity).

## Multiplicity and continuity

At a knot of multiplicity m, a curve of degree p has p - m continuous derivatives: a cubic curve is
C2 at a simple knot, C1 at a double knot, and only continuous at a triple knot, where it passes
through a pole.

With the knot 2 doubled there are eight functions, and the two that peak next to u = 2 have a
sharper top:

```{image} ../images/co_basis_double.png
:alt: Eight basis functions over the interval 0 to 4; the two on each side of the double knot at u = 2 have a narrower peak there
```

```{literalinclude} ../examples/concepts.py
:start-after: "# [continuity]"
:end-before: "# [/continuity]"
:dedent: 4
```

At the simple knot u = 1 the jumps of the curve, of its first and of its second derivative are
zero, and the third derivative jumps. At the double knot u = 2 the second derivative jumps.

```{image} ../images/co_double_knot.png
:alt: A cubic curve under its zigzag control polygon, with its points at the knots 0, 1, 2, 3 and 4; the point at the double knot 2 is drawn larger
```

At a knot, `value(u, d)` gives the derivative on the right, where the two sides differ; at the last
knot, the derivative on the left. A derivative of an order above the degree is exactly zero.

## Inserting a knot

A knot can be added to a curve without changing its shape: the curve gets one more pole, and its
poles move.

```{literalinclude} ../examples/concepts.py
:start-after: "# [insert]"
:end-before: "# [/insert]"
:dedent: 4
```

The two curves give the same points at every parameter. Inserting knots is how a curve is refined
before it is reshaped, cut in two, or given the knots of another curve. A knot is never inserted
beyond the multiplicity p.

## Finding the interval of a parameter

Evaluating a curve starts by finding the interval of knots that holds u, the *span*. In C++,
`gbs::find_span(n, p, u, knots)` returns its index. Two conventions differ from *The NURBS Book*
(algorithm A2.1) and from other libraries:

- `n` is the number of poles, not the index of the last pole;
- the intervals are half-open, $k_s \le u < k_{s+1}$, and the result is always between p and
  n - 1: at the last knot it is the last interval, and at a multiple inner knot the interval on
  the right.

`find_span` raises nothing outside the knots: below the first it returns the first interval,
above the last the last one. The functions that evaluate from raw arrays of knots and poles
(`gbs.eval` in Python) therefore extend the first or the last polynomial piece, and check
neither the sizes of the arrays nor the order of the knots. The classes of curves and surfaces
check both: their constructors refuse knots and poles that do not agree, and `value` refuses a
parameter outside the bounds ([Errors and execution](errors_and_execution.md)).

Two knots, or a parameter and a knot, closer than `knot_eps` are taken as equal
([Tolerances](tolerances.md)).

## Degree

Every degree is evaluated by the same algorithm, in O(p²) operations for a point of a curve of
degree p. Its working arrays are on the stack up to the degree 24
(`gbs::bspline_stack_max_degree`), on the heap above: no memory is allocated up to that degree.
A curve of degree 40, whose poles at the Greville abscissae make x its parameter:

```{literalinclude} ../examples/concepts.py
:start-after: "# [high_degree]"
:end-before: "# [/high_degree]"
:dedent: 4
```

`gbs.basis_function`, one basis function by the recurrence that defines it (each function of
degree p calls two of degree p − 1), is kept as a reference: its cost doubles with each degree.
