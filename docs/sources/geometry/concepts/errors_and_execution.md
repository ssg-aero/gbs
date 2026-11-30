# Errors and execution

## Errors

gbs reports an error by throwing a C++ exception of the standard library. In Python they arrive
as the built-in exceptions:

| C++ | Python | Raised when |
|---|---|---|
| `std::invalid_argument` | `ValueError` | a curve or a surface cannot be built from what is given; an argument is out of its range |
| `std::domain_error` | `ValueError` | a curve or a surface is evaluated outside its bounds (`gbs::OutOfBoundsEval`); a normal does not exist |
| `std::out_of_range` | `IndexError` | an index of pole does not exist |
| `std::length_error` | `ValueError` | two lists that must have the same size do not |
| `std::runtime_error` | `RuntimeError` | a case is not implemented, such as a derivative of an order a class does not provide |

The constructor of a B-spline checks that the knots increase, that there are as many of them as
poles, plus the degree, plus one, and that there are at least degree + 1 poles:

```{literalinclude} ../examples/concepts.py
:start-after: "# [refused]"
:end-before: "# [/refused]"
:dedent: 4
```

The three are refused. Clamped knots are not demanded.

What is not checked:

- the functions that evaluate from raw arrays (`gbs.eval`, `gbs.basis_function`, and in C++ the
  functions of `basisfunctions.ixx`) check neither the sizes of the arrays nor the bounds;
- the methods that edit a curve in place are not protected against a use from two threads.

The BREP kernel reports its errors differently, by values (`std::expected` in C++, `BRepError` in
Python): [Invariants and errors](../../brep/concepts/invariants_and_errors.md).

## Parallel execution

Evaluating a curve at a million parameters, or building a thousand curves, are loops whose turns
do not depend on one another. gbs runs them in parallel with the execution policies of the C++
standard library (`std::execution::par`), and with nothing else: no thread of its own, no OpenMP,
no lock.

- **Bulk evaluation** (`values` and the like): in parallel from `parallel_min_size` = 1000 points,
  in sequence below. The threshold is there because starting the parallel machinery costs 9 to
  15 microseconds, more than a short loop.
- **Batches of constructions** (`build_batch` in C++): in parallel from `parallel_batch_min_size`
  = 8 constructions.

The result is the same bit for bit whatever the number of threads: each turn writes its own
result, and nothing is summed across turns. The tests compare the parallel and the sequential
results by exact equality.

An exception thrown inside a parallel loop of the standard library ends the program. The batches
catch the exceptions of their turns and throw the first one again, in the order of the indices;
the bulk evaluations do not, and must be given parameters within the bounds.

The two thresholds are plain global variables, which can be set but not while computations run in
other threads.

```{note}
The parallel policies depend on the standard library. They exist with libstdc++ (Linux, with TBB)
and with the library of MSVC. The libc++ of Apple does not provide them: on macOS everything runs
in sequence, with the same results.
```

The evaluations themselves hold no shared state: several threads may evaluate the same curve or
surface at the same time.

In Python, the functions of `gbs.intersect` release the interpreter lock while they compute.
