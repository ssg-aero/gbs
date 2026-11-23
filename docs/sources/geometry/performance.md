# Performance

How fast gbs is, measured, with the machine and the build each number comes from. Two sets of
measures are given and kept apart:

- **measured for this documentation**, on 23 November 2026, by running the benchmarks of the
  folder `bench/` of the repository in a release build on one machine, without parallel
  execution;
- **reported by the repository**, in June 2026, on a Linux machine of 64 threads: the only
  numbers there are for the parallel execution.

The raw outputs of the first set are in
[`docs/sources/geometry/bench`](https://github.com/ssg-aero/gbs/tree/master/docs/sources/geometry/bench);
the script `performance.py` reads them, checks the numbers quoted here against them, and draws
the figures.

## The machine and the build

| | |
|---|---|
| Machine | Apple M5 Max, 18 cores, 128 GB, macOS 27.2 |
| Compiler | clang 21.1.8 (conda-forge), `-O3 -DNDEBUG`, C++23 |
| Standard library | libc++, which has no parallel execution policies: every measure below is on one thread |
| Compared with | OpenCascade 8.0.1 (conda-forge), same compiler and flags |
| Method | best of several passes, as each benchmark does; times of whole calls |

Numbers differ from one machine to another, and the ratios too. Take them as orders of
magnitude.

## Evaluating

One point of a cubic curve of 60 poles takes 7 ns. The time grows with the square of the degree,
not with the number of poles:

```{image} images/pf_evaluation.png
:alt: The time of one point of a curve against its degree, in a logarithmic scale: the recursive evaluation rises steeply from 30 to 2500 ns, the current one from 5 to 34 ns
```

| Degree | Recursive evaluation, before | Current evaluation |
|---|---|---|
| 2 | 30.6 ns | 4.8 ns |
| 3 | 60.5 ns | 7.2 ns |
| 5 | 485 ns | 16.7 ns |
| 7 | 2482 ns | 34.4 ns |

The recursive evaluation is what gbs used before version 0.5.0; the benchmark keeps a copy of it
to compare. [Evaluation and knots](algorithms/evaluation_and_knots.md) describes the current one.

The derivatives with respect to the arc length, on the same curve: 30 ns for the unit tangent
(`d_dm`) and 36 ns for the curvature vector (`d_dm2`), at a million points. On a bicubic surface
of 30 × 30 poles: 48 ns and 76 ns along u.

## Against OpenCascade

OpenCascade is a point of comparison, not the target of gbs. The benchmark `bench_compare_occt`
runs the same operation on the same data in both libraries.

```{image} images/pf_occt.png
:alt: Bars of the time of OpenCascade divided by the time of gbs for eleven operations: above 1 for the evaluations (1.2 to 3.6), the approximation (1.8) and the knot insertion (5.3); below 1 for the interpolations (0.85 and 0.72) and the degree elevation (0.35)
```

| Operation | gbs | OpenCascade | OpenCascade / gbs |
|---|---|---|---|
| A point of a curve, a million calls | 8.6 ms | 30.9 ms | 3.6 |
| A million points of a curve, in bulk | 12.1 ms | 30.9 ms | 2.6 |
| A million first derivatives of a curve | 21.8 ms | 35.2 ms | 1.6 |
| A million second derivatives of a curve | 28.0 ms | 34.5 ms | 1.2 |
| A million points of a surface | 24.6 ms | 62.1 ms | 2.5 |
| A million partial derivatives of a surface | 38.3 ms | 118.4 ms | 3.1 |
| Interpolation, degree 3, 800 points | 0.057 ms | 0.049 ms | **0.85** |
| Interpolation under constraints, 800 points | 0.059 ms | 0.042 ms | **0.72** |
| Approximation, degree 3, 100 points | 0.007 ms | 0.069 ms | 9.4 |
| Approximation, degree 3, 800 points | 0.251 ms | 0.451 ms | 1.8 |
| Knot insertion, 20 000 times, the copy included | 3.1 ms | 16.2 ms | 5.3 |
| Degree elevation, 5 000 times, the copy included | 105.4 ms | 36.9 ms | **0.35** |

What these numbers say:

- **Evaluation is faster in gbs**, by 1.2 to 3.6 times on one thread. The bulk evaluation is no
  faster than a loop of calls here: its gain is the parallel execution, which this machine does
  not have.
- **Interpolation is slower than OpenCascade on this machine**, by 15 to 30 %. The repository
  reports the opposite on Linux (below); on both, the two libraries are within a third of each
  other.
- **Approximation is faster**, but the two functions do not do the same thing: gbs fits a given
  number of poles, OpenCascade fits to a tolerance.
- **Degree elevation is 2.9 times slower.** gbs cuts the curve into Bézier pieces, raises each
  and removes the knots, in three separate passes
  ([Evaluation and knots](algorithms/evaluation_and_knots.md)). This is below the target.

## Building

On the same machine, from `bench_interp` and `bench_approx`:

| Operation | Time |
|---|---|
| Curve through 50 points, degree 3 | 0.006 ms |
| Curve through 800 points, degree 3 | 0.111 ms |
| Curve through 200 points, degree 9 | 0.037 ms |
| Surface through a grid of 32 × 32 points, bicubic | 0.084 ms |
| Curve fitted to 800 points, 200 poles, degree 3 | 0.44 ms |
| Surface fitted to a grid of 32 × 32 points, 256 poles | 0.029 ms |

The times grow in proportion to the number of points: doubling the points doubles the time, from
50 to 800 points. That is the effect of the banded solvers
([Interpolation and approximation](algorithms/interpolation_and_approximation.md)).

## Closest points

From `bench_extrema`, time per query:

| Query | Whole geometry | From a start |
|---|---|---|
| A point and a circle | 3.7 µs | 1.7 µs |
| A point and a B-spline curve | 2.7 µs | |
| A point and a sphere | 35.8 µs | 2.7 µs |
| A point and a torus | 24.3 µs | |
| A circle and a segment | 6.4 µs | |
| Two B-spline curves | 19.0 µs | |
| A sphere and a segment | 114.5 µs | 3.1 µs |

In this run the distance returned was within 2e-15 of the exact one on every query that has an
exact answer. [Closest points](guide/10_closest_points.md) compares these times with those of the
optimizer they replaced.

## Intersections

No benchmark of the repository measures the intersections. The times of one call from Python,
measured for [Intersections](guide/11_intersections.md) on the same machine: 0.06 ms for a plane
tangent to a cylinder, 1.3 ms for two B-spline surfaces of 12 poles, 3 to 6 ms for the pairs of
primitives with pcurves to fit or branch points to pass.

## Parallel execution: reported, not measured here

These numbers are those of the repository, not of this documentation: `bench/PARALLEL_AUDIT.md`
and `bench/COMPARE_AUDIT.md`, dated 19 June 2026, on a Linux machine with 64 threads, with gcc 15
or clang 22, libstdc++ and TBB, against OpenCascade 8.0.0.

| Operation | In sequence | In parallel | Gain |
|---|---|---|---|
| A million points of a curve | 44.5 ms | 4.6 ms | 9.6 |
| 100 000 points of a surface | 7.65 ms | 0.76 ms | 10.1 |
| A million points of an offset surface | 364 ms | 17.4 ms | 20.9 |
| The same on 8 threads | 361 ms | 49.0 ms | 7.4 |
| 10 000 points of a curve, as the library does it | 0.370 ms | 0.114 ms | 3.3 |
| 1000 curves interpolated through 80 points each | | | 28 |

- Below 1000 points the parallel machinery costs more than it gains, 9 to 15 µs to start: that is
  the threshold `parallel_min_size`
  ([Errors and execution](concepts/errors_and_execution.md)).
- With the parallel bulk evaluation, the same reports have gbs 12 to 30 times faster than a loop
  of OpenCascade calls on that machine; and the interpolation 1.1 times faster than OpenCascade,
  where it is slower on the machine above.
- The elliptic smoothing of a grid ([Meshing](guide/13_meshing.md)) is reported 5 times faster
  at 10 000 points and 16 times at a million, on 64 cores.

They were not measured again for this documentation: on the day of the measures, the Linux
machine at hand was running other computations.

## In Python

The repository compares `pygbs` with SciPy (`bench/COMPARE_AUDIT.md`, June 2026, same Linux
machine). Not measured again here.

| Operation | pygbs | SciPy |
|---|---|---|
| A point of a curve, 1000 calls one by one | 0.54 ms | 2.46 ms |
| A million points of a curve, in one call | 92 ms | 56 ms |
| 1000 points of a curve, in one call | 0.14 ms | 0.06 ms |
| Interpolation, degree 3, 50 points | 0.018 ms | 0.103 ms |
| Interpolation, degree 3, 800 points | 0.226 ms | 0.235 ms |

**SciPy evaluates many points 1.6 to 2.3 times faster than pygbs.** pygbs is faster call by call
and on small interpolations. The two raw files of the repository disagree on which is faster for
an approximation of 800 points; neither is claimed here.

## Where gbs is slow

- Degree elevation, 2.9 times slower than OpenCascade.
- Bulk evaluation from Python, about twice slower than SciPy.
- Interpolation, 15 to 30 % slower than OpenCascade on the machine above.
- Everything on macOS is on one thread.
- The constrained Delaunay triangulation of a million points in random order takes 42 s, a
  hundred times the time of a hundred thousand ([How the meshing works](algorithms/meshing.md)).
- The approximation to a tolerance fits again from scratch at each knot it inserts
  ([Interpolation and approximation](algorithms/interpolation_and_approximation.md)).
- A degree above 24 falls back on an evaluation whose cost doubles with each degree.

## Measuring again

```bash
cmake -S bench -B bench/build -G Ninja -DCMAKE_BUILD_TYPE=Release -DGBS_BUILD_COMPARE_BENCH=ON
cmake --build bench/build
./bench/build/bench_compare_occt
```

`bench/` is a CMake project of its own; `GBS_BUILD_COMPARE_BENCH` needs OpenCascade. The
benchmarks are `bench_eval_compare`, `bench_arc_length_derivatives`, `bench_interp`,
`bench_approx`, `bench_loft`, `bench_extrema`, `bench_compare_occt` and, where the standard
library has parallel policies, `bench_parallel`.
