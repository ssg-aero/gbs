# Using the C++ API

The kernel is a set of C++23 headers: the Python module `gbs.brep` binds them. This chapter
shows how to use them from a C++ project: the CMake target, the headers, the model and its typed
identifiers, the results of the functions and their errors. It then gives in C++ the examples of
the chapters on getting started, booleans and sections, fillets and chamfers, meshes, and STEP
files.

Every example of this chapter comes from the files of
[`docs/sources/brep/examples/cpp`](https://github.com/ssg-aero/gbs/tree/master/docs/sources/brep/examples/cpp),
which the test target `tests_doc_examples` compiles and runs. Each example is a
[doctest](https://github.com/doctest/doctest) test case: a `CHECK` states a result, and the test
fails if it does not hold.

## Requirements

- A C++23 compiler. The continuous integration builds with clang 19 or later, MSVC 2022 and
  AppleClang 17 or later.
- CMake 3.28 or later.
- The headers of Eigen and Boost, and TBB on Linux and macOS: the target of gbs links them.

The conda-forge package `gbs` holds the headers (see [Getting started](01_getting_started.md)).
Built from its sources (see the README), gbs installs its headers and its CMake package under
the prefix given to CMake:

```bash
conda install -c conda-forge gbs
# or, from the sources
cmake -B build -S . -G Ninja -DCMAKE_INSTALL_PREFIX=<prefix>
cmake --build build
cmake --install build
```

As in Python, the fillets and chamfers come with version 0.8.0 (see the
[versions](../index.md)).

## A CMake project

The CMake package is named `GBS`; its target `GBS::gbs` carries the include folders and the
dependencies. The library is header-only: there is nothing to link but the dependencies.

```cmake
cmake_minimum_required(VERSION 3.28)
project(my_app LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(GBS REQUIRED)   # GBSConfig.cmake, installed with gbs

add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE GBS::gbs)
```

CMake finds the package under the prefix where gbs is installed, for instance the conda
environment:

```bash
cmake -B build -S . -G Ninja -DCMAKE_PREFIX_PATH=$CONDA_PREFIX
cmake --build build
```

The headers are installed under `include/gbs/`, in one folder per part of the library, among
which `gbs/` (curves, surfaces, intersections), `gbs-brep/` (the kernel), `gbs-io/` (files) and
`gbs-mesh/` (triangulation). `GBS::gbs` adds `include/gbs` to the include path, so that the headers are named
as in the repository.

## Headers and namespaces

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [includes]"
:end-before: "// [/includes]"
```

| Header | Namespace | Contents |
|---|---|---|
| `<gbs-brep/brep>` | `gbs::brep` | the whole kernel: the model, the builders, `check`, sewing, booleans, sections, splits, sweeps, offsets, fillets and chamfers, meshes |
| `<gbs-brep/model.h>`, `<gbs-brep/boolean.h>`... | `gbs::brep` | one part of the kernel each; `<gbs-brep/brep>` includes them all |
| `<gbs-io/step/reader.h>`, `<gbs-io/step/writer.h>` | `gbs::step` | STEP files, read and written |
| `<gbs-io/mesh_writer.h>` | `gbs::io` | STL and OBJ files of a mesh; `stl_zones` |
| `<gbs-io/stl.h>` | `gbs::io` | STL files of a triangle mesh in zones, read and written (no BREP) |
| `<gbs-io/iges_brep.h>` | `gbs` | IGES files, written (with the library libIGES) |

The curves and surfaces (`Plane`, `EllipseCurve`, the B-splines...) and the points
(`point<T, 3>`, a `std::array`) are in the namespace `gbs`. The examples of this page use both
namespaces:

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [aliases]"
:end-before: "// [/aliases]"
:dedent: 4
```

## The model and its identifiers

`gbs::brep::Model<T>` holds the entities of the shapes, one table per kind: vertices, edges,
wires, faces, shells, solids, compounds. `T` is the floating-point type (`double` in the
examples; the Python module and the STEP files use `double` only). An entity is named by a typed
identifier: `VertexId`, `EdgeId`, `WireId`, `FaceId`, `ShellId`, `SolidId`, `CompoundId`. An
identifier is an index into the table of its kind. It owns nothing and is valid as long as its
entity is not erased and the model not compacted.

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [model]"
:end-before: "// [/model]"
:dedent: 4
```

`m.vertex(v)`, `m.edge(e)`, `m.face(f)`... give a reference to the entity, constant when the
model is: in C++ the entities are read and written in place, where Python returns copies. A
reference, a pointer, an iterator or a `span` taken on an entity does not survive an addition to
the model: `m.add` may reallocate the table of that kind of entity. Copy what you need before
adding, or take the entity again by its identifier after. The
entities are plain structures: `Vertex` (`pnt`, `tol`), `Edge` (`curve`, `u1`, `u2`, `v1`, `v2`,
`tol`, `degenerate`, `same_parameter`), `Wire` (`coedges`, `closed`), `Face` (`surface`, `wires`,
`tol`, `natural_bounds`), `Shell` (`faces`, `closed`), `Solid` (`outer`, `voids`), `Compound`
(`shapes`). The [data model](../concepts/data_model.md)
describes them.

`ShapeId` is a `std::variant` of the seven identifiers: the functions that accept any shape
(`explore`, `check`, `mesh`, the booleans...) take a `ShapeId`, and any identifier converts to
it. The kinds do not mix otherwise:

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [ids]"
:end-before: "// [/ids]"
:dedent: 4
```

The functions are templates on `T`, which they deduce from the `Model<T>&` only (design note
`brep_pr03_builders_wire.md` § 3.3). Their other arguments are not deduced: a function that takes
a `std::shared_ptr<Curve<T, 3>>` accepts a pointer to any curve derived from it, a point accepts
a braced list `{0., 0., 0.}`, a bound accepts any number convertible to `T`.

`explore<Sub>(m, shape)` lists the sub-entities of one kind of a shape, without duplicates: it is
the C++ form of `explore_edges`, `explore_faces`... (see [Exploring a shape](03_exploring.md)).

## Results and errors

### Results: `std::expected`

A function that can fail on valid input returns a `BuildResult<V>`, that is
`std::expected<V, BuildError>`. A `BuildError` holds a `code` (`BuildErrc`), a `message`, and the
`shapes` involved when there are some; for a refusal of a fillet or a chamfer, also a `reason`
(`RefusalReason`) and a `limit` (NaN when unknown), as
[in Python](08_fillets_and_chamfers.md#the-reason-of-a-refusal). `to_string(code)` gives the name
of a code, `to_string(reason)` that of a reason.

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [result]"
:end-before: "// [/result]"
:dedent: 4
```

The builders, the booleans, the fillets and chamfers, and the STEP reader leave the model as it
was when they fail: they check everything before writing, or erase what they added (design note
`brep_pr03_builders_wire.md` § 3.2; the comments of `boolean`, `fillet` and `read_step`). The
examples check it by counting the entities before and after.

The monadic operations of `std::expected` chain the builders. The first error stops the chain
and is its result:

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [and_then]"
:end-before: "// [/and_then]"
:dedent: 4
```

The [invariants and errors](../concepts/invariants_and_errors.md) page lists the codes of
`BuildErrc`.

### Exceptions: `BuildFailure`

`unwrap(result)` gives the value of a result, or throws a `BuildFailure` that carries the
`BuildError`. `BuildFailure` derives from `gbs::BRepError`, which derives from
`std::runtime_error`; its `what()` reads `brep: <code>: <message>`.

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [unwrap]"
:end-before: "// [/unwrap]"
:dedent: 4
```

Exceptions are kept for errors of the program (design note `brep_pr03_builders_wire.md` § 3.1).
These functions throw `BuildFailure` (design note `brep_pr10_python.md` § 8, point 4):

| Function | Code | When |
|---|---|---|
| `unwrap` | the code of the error | the result is an error |
| `Model::vertex`, `edge`, `wire`, `face`, `shell`, `solid`, `compound` | `InvalidId` | the identifier is invalid or its entity erased |
| `copy_shape` | `InvalidId` | the shape is invalid or erased |
| `coedge_uv` | `MissingPCurve` | the co-edge has no pcurve |
| `classify` (a point against a face or a solid) | `NonGeneric` | the intersection of every ray cast from the point was capped |
| `add_brep` (IGES export) | `MissingPCurve` | a co-edge of a face has no pcurve |

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [dead_id]"
:end-before: "// [/dead_id]"
:dedent: 4
```

`classify` returns a `Location` (`In`, `Out`, `On`) rather than a `BuildResult`:

```{literalinclude} ../examples/cpp/model_and_errors.cpp
:language: cpp
:start-after: "// [classify]"
:end-before: "// [/classify]"
:dedent: 4
```

The booleans, the fillets and chamfers, and the STEP reader and writer catch the exceptions
thrown inside them and return them as their error. A boolean keeps the code and the shapes of a
`BuildFailure` and prefixes its message with `boolean:`; another `BRepError` becomes `NonGeneric`
(`gbs-brep/boolean.h`, function `boolean`). Out of memory, a boolean, a section or a sweep
erases what it added and lets the `std::bad_alloc` go on, the model as it was; the blends, the
mesh and the STEP reader return a failure instead, the model as it was too.

## Getting started, in C++

This section gives the example of [Getting started](01_getting_started.md) in C++: a plate,
drilled, its four corners rounded, then checked, measured, meshed, written to STEP and STL, and
read back. That chapter explains each step; the figures are its own.

```{image} ../images/gs_part.png
:alt: A rectangular plate with a hole through it and four rounded corners
```

The plate is a rectangle extruded. `make_vertex`, `make_edge`, `make_wire`, `make_face` and
`make_prism` each return a `BuildResult`, here unwrapped: the input is known to be valid.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [plate]"
:end-before: "// [/plate]"
:dedent: 4
```

`make_prism` returns a `SweepResult` whose `shape` is the solid, a `ShapeId`.
`explore<SolidId>` takes the `SolidId` out of it.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [model]"
:end-before: "// [/model]"
:dedent: 4
```

The cylinder is a disk extruded; its boundary is one closed edge on a circle, starting and ending
at the same vertex.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [cylinder]"
:end-before: "// [/cylinder]"
:dedent: 4
```

`cut` returns a `BuildResult<BooleanResult<T>>`. `solids` lists the solids of the result, `shape`
is that solid or a compound of them, `faces` pairs each face of the result with the operand it
comes from.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [cut]"
:end-before: "// [/cut]"
:dedent: 4
```

```{image} ../images/gs_drilled.png
:alt: The drilled plate; its four vertical corner edges in red
```

The four vertical edges at the corners are found by the points of their vertices:

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [corner_edges]"
:end-before: "// [/corner_edges]"
:dedent: 4
```

`fillet` returns a new solid and leaves the one given as it was. The volume of the part is
within 1e-8 of the exact one, $(12 - 0.36\pi - 0.64(1 - \pi/4)) \times 0.5$.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [fillet]"
:end-before: "// [/fillet]"
:dedent: 4
```

A radius of 1.6 is refused: the fillets of two neighbouring corners would overlap. Where Python
raises `BRepError`, C++ returns the error. Its message is *fillet: a blend wider than a face at an
end of its edge*.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [error]"
:end-before: "// [/error]"
:dedent: 4
```

`open_sides` and `volume` are free functions of `gbs::brep` taking the `Mesh`, where Python has
methods. The volume of the mesh is within 1e-4 of the exact one.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [mesh]"
:end-before: "// [/mesh]"
:dedent: 4
```

The files are written by `gbs::step::write_step_file` and `gbs::io::write_stl_file`, both
returning a `BuildResult`. `write_step_file` returns the report of what it wrote.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [export]"
:end-before: "// [/export]"
:dedent: 4
```

`read_step_file` returns a `StepReadResult`: the `root` shape read and the `report`. The part read
back has the same 11 faces and the same volume, within 1e-8.

```{literalinclude} ../examples/cpp/getting_started.cpp
:language: cpp
:start-after: "// [read]"
:end-before: "// [/read]"
:dedent: 4
```

## Booleans and sections

The examples of this section and the next use a box and a cylinder, built as in the previous
section:

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [box]"
:end-before: "// [/box]"
:dedent: 4
```

A peg of radius 0.5 stands in a block of 2 × 2 × 1, from z = 0.5 to z = 2. `fuse`, `cut` and
`common` call `boolean(m, op, a, b, options)` with `BooleanOp::Fuse`, `Cut` or `Common`. The
fused solid has 8 faces: the six faces of the block, the top one with a hole where the peg comes
out, then the side and the top of the peg. The volumes are within 1e-7 of the exact ones.

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [boolean]"
:end-before: "// [/boolean]"
:dedent: 4
```

`BooleanOptions` has three fields: `tol`, the tolerance of the operation; `intersect`, the options
of the intersections of the surfaces; `unify` (true by default), which merges the neighbouring
faces of the result that lie on one surface. A boolean returns `InvalidId` for an operand that is
dead or holds no solid, and `NonGeneric` for a configuration it does not handle (see
[Booleans and sections](06_booleans_sections.md)).

`section` cuts a shape by another shape, or by a surface on its box of parameters. Its result
lists the new edges (`edges`, with their pcurves on both faces), chained into `wires`, and
gathered in a `compound`. `complete` is false when an intersection was capped.

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [section]"
:end-before: "// [/section]"
:dedent: 4
```

The section above is one closed edge, a circle of radius 0.5 around the axis of the peg: the test
checks nine of its points.

## Fillets and chamfers

`fillet(m, solid, edges, radius, options)` rounds the edges and returns a new solid; the solid
given is left as it was. A vertical edge of the block is filleted at 0.3: the volume lost is
$(1 - \pi/4) r^2$ times the height, within 1e-8.

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [fillet]"
:end-before: "// [/fillet]"
:dedent: 4
```

`chamfer(m, solid, edges, d)` cuts the edges at the distance `d` on both faces;
`chamfer(m, solid, edges, f, d1, d2)` at `d1` on the face `f` and `d2` on the other face of each
edge; `chamfer(m, solid, edges, faces, d1, d2)` takes a span or a vector of faces, `d1` on
`faces[i]` for `edges[i]`. The example checks the corners of the second chamfer: at 0.1 from the
edge on the top face, at 0.3 on the side face; the third chamfers two edges without a common face,
the top edge on the top face and a bottom edge on the bottom face.

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [chamfer]"
:end-before: "// [/chamfer]"
:dedent: 4
```

The edges are given as a `std::vector<EdgeId>` or a `std::span<const EdgeId>`. `FilletOptions`
holds the tolerances (`tol`, `approx_tol`, `angular_tol`), the options of the intersections, the
length of the blend past the open ends of an edge (`extension`) and the setbacks of the vertex
blends. A radius that varies along the edges is given by a `RadiusLaw` in place of the radius (see
[Fillets and chamfers](08_fillets_and_chamfers.md)).

### A full round with rounded ends

`fillet_full_round(m, solid, faces1, middle, faces2, options)` replaces the face `middle` by the
fillet tangent to it and to the faces on both sides; no radius is given. The faces are given as
vectors or spans of `FaceId`, one face on each side and one in the middle here; each may be a set of
faces joined tangentially ([below](#a-full-round-on-sets-of-faces)). On a stadium rib, whose
ends are half cylinders tangent to its flanks, the fillet ends on its last ball at each end and
the face of the sphere of that ball closes it. The example is the scenario of the Python chapter,
moved by (1, 1, 0) to use the `box` above; `full_round_geometry` gives the last balls in
`EdgeBlend::caps`, one `BlendCap` per rounded end:

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [full_round]"
:end-before: "// [/full_round]"
:dedent: 4
```

`FilletOptions::stop` is asked at the stop points of the fillet built on the guide, not during the
march of the balls, which comes first: a stop asked during the march is seen at the next stop
point. The message names `fillet_full_round`:

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [full_round_stop]"
:end-before: "// [/full_round_stop]"
:dedent: 4
```

### A full round on sets of faces

Each side and the middle may be a set of faces joined tangentially: the flanks of a wall bent in L,
each a plane, a quarter cylinder and a plane, are given whole, as `std::vector<FaceId>`. The fillet
is a half cylinder on each leg and a quarter of a torus round the bend, the volume taken off the
closed form within 1e-8. A set given in part is refused, the message naming the faces to add to
each set and `BuildError::shapes` holding them
([Sets of faces](08_fillets_and_chamfers.md#sets-of-faces)):

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [full_round_sets]"
:end-before: "// [/full_round_sets]"
:dedent: 4
```

Round a loop, the call is the same. A wall whose edge is a stadium, each flank two planes and two
half cylinders: `full_round_sets` completes the sets from a plane of each flank and the top, and
returns them as a `std::array` of three `std::vector<FaceId>`, the faces given first. The fillet is
a half cylinder on each run and half a torus round each end, the volume taken off the closed form
within 1e-9. `full_round_geometry` takes the sets too and returns a
`std::vector<EdgeBlend<T>>`, one per piece:

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [full_round_loop]"
:end-before: "// [/full_round_loop]"
:dedent: 4
```

## Stopping a long operation

A boolean of many solids, the mesh of a large part or the reading of a large file take seconds.
An interface runs them in a worker thread and offers a Cancel button: the operation must stop
soon after the click, and leave the model as it was. Their options have a last field `stop`, a
`StopRequested` (a `std::function<bool()>`), empty by default. The operation calls it between
two steps of its work; when it returns true, the operation stops there and fails with
`BuildErrc::Cancelled` and the message `<operation>: stopped on request`, the model as it was.

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [stop]"
:end-before: "// [/stop]"
:dedent: 4
```

The stop was asked before the call here, so that the example is reproducible: `fuse` stops at
its first stop point. The message names `boolean`, which `fuse` calls.

"The model as it was", after a stop as after any failure, means the same live entities, equal to
what they were. The tables keep the entries the operation added and then erased, dead: compare
the counts, or the live entities, not the models. `brep::equal` to a copy taken before the call is
false until `compact()` is called on both; then it is true.

The callback is called often, from the thread of the operation: it must be cheap and safe while
another thread asks for the stop. Read a `std::stop_token`, as above, or an atomic flag. Once it
has returned true, it should keep doing so. An exception it throws counts as a request to stop,
and is lost:

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [stop_count]"
:end-before: "// [/stop_count]"
:dedent: 4
```

With a `std::jthread`, the token is that of the thread, and its destructor asks for the stop:

```{literalinclude} ../examples/cpp/operations.cpp
:language: cpp
:start-after: "// [stop_thread]"
:end-before: "// [/stop_thread]"
:dedent: 4
```

| Options | Operations | Asked between |
|---|---|---|
| `BooleanOptions::stop` | `boolean`, `fuse`, `cut`, `common` | two pairs of faces intersected, two faces split, two faces classified |
| `SectionOptions::stop` | `section`, `split` | two pairs of faces |
| `SweepOptions::stop` | `make_prism`, `make_revolution` | two edges of the profile, and before the sewing |
| `PipeOptions::stop` | `make_pipe` | two pieces of the path swept by each edge of the profile |
| `FilletOptions::stop` | `fillet`, `chamfer`, `chamfer_angle`, `fillet_chordal`; `fillet_faces` and `fillet_full_round` through the fillet they build ([a full round](#a-full-round-with-rounded-ends)) | two edges blended, the stages of the operation |
| `MeshOptions::stop` | `mesh` | two faces, two passes of the refinement of a face |
| `step::StepReadOptions::stop` | `read_step`, `read_step_file` | blocks of instances of the text parsed, two faces built, two instances placed, two faces of the final check |

The longest time between two stop points measured on the tests: 17 ms on a boolean of 62 solids,
27 ms on the mesh of its result, 17 ms on the reading of a STEP file of 7.7 MB, 258 ms on a
boolean of two close B-spline blades (design note `brep_cooperative_stop.md`). Not stopped yet:
`check`, the volume and area integrals, the writing of STEP and of exact files, the
`*_geometry` functions of the blends, the offsets and thick solids. `section`, which keeps what
it added when it fails otherwise, erases it when it is stopped. Python has the code
(`BuildErrc.cancelled`) but no `stop` option: a Python callback called from the thread of the
operation, without the GIL, needs care of its own.

## Meshes and STL files

`mesh(m, shape, options)` triangulates the faces of a shape. The fields of `MeshOptions`:

| Field | Default | Meaning |
|---|---|---|
| `deflection` | 0: 1e-3 of the diagonal of the shape | largest distance between the mesh and the surfaces |
| `angle` | 0.5 rad | largest turn of the tangent along a segment, of the normal across a triangle |
| `max_edge` | 0: none | longest segment along an edge, longest side of a triangle |
| `max_points` | 200 000 | most points of a face; a face that needs more is left as it is |
| `min_angle` | 20° | triangles with a smaller angle are refined (0: none) |

The example reads the cylinder of radius 5 and height 10 mm of the test files (see the next
section) and meshes it.

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [mesh]"
:end-before: "// [/mesh]"
:dedent: 4
```

A `Mesh` holds the `vertices`, the `triangles` (counter-clockwise seen from outside), the range of
triangles of each face (`faces`), the parameters (u, v) and the normal of the surface at each
corner (`uv`, `normals`), and the line of points of each edge (`edges`). `incomplete` lists the
faces left at `max_points`, `folded` the faces with a triangle turned against the surface. A
deflection or a `max_edge` that is negative or not finite gives `InvalidTolerance`; an angle out of
its range gives `InvalidOptions`. See [Meshing](10_meshing.md).

The writers are in `gbs::io`. `write_stl_file` and `write_obj_file` write files and return a
`BuildResult<void>` (`InvalidFile` when the file cannot be written); `write_stl` and `write_obj`
return the text.

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [stl]"
:end-before: "// [/stl]"
:dedent: 4
```

### STL files in zones

`<gbs-io/stl.h>` reads and writes the STL files of a `PolygonMesh` in zones, without the BREP;
`stl_zones` of `<gbs-io/mesh_writer.h>` makes those zones from the names of the faces (`setName`).
These functions throw instead of returning a `BuildResult`: `StlError` (its `line`, `offset` and
`reason()`) for a file that cannot be read, `std::invalid_argument` for a mesh or zones that cannot
be written, `std::filesystem::filesystem_error` for a file that cannot be read or written, as the
OBJ functions do. See [Data exchange](11_data_exchange.md#stl-files-in-zones).

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [stl-zones]"
:end-before: "// [/stl-zones]"
:dedent: 4
```

The options of the writer, `StlWriteOptions`: `binary` (true by default), `attribute_zones`, the
`name` of the solid, and `dropped` and `merged`, pointers set to the number of triangles left out
and of vertices written at the point of another one. The binary file is faithful only while
`merged` is 0:

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [stl-binary]"
:end-before: "// [/stl-binary]"
:dedent: 4
```

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [stl-error]"
:end-before: "// [/stl-error]"
:dedent: 4
```

## STEP files

The STEP functions are in `gbs::step` and take a `Model<double>`. `read_step_file(m, path)`
reads a file, `read_step(m, text)` the text of a file; `write_step_file(m, shapes, path)` writes a
file, `write_step(m, shapes)` returns the text with the report. In Python the names are the other
way round: `read_step` takes a path, `read_step_text` a text.

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [read]"
:end-before: "// [/read]"
:dedent: 4
```

`StepReadOptions` has the fields `target_unit_mm` (the unit of the model, the millimetre for a new
model), `strict`, `face` (the options of the faces built), `max_tolerance` and `edge_samples`. The
report gives the units of the file, the counts read, the entities not supported or not built, the
largest tolerance of the result, and the result of `check`.

`StepWriteOptions` has the fields `schema` (`"AP214"` by default, or `"AP242"`), `approx_tol`,
`pcurves`, `flatten`, `uncertainty`, `knot_tol`, `product_name`, `author` and `organization`. Here
the cylinder is written again in AP242 and read back from the text:

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [write]"
:end-before: "// [/write]"
:dedent: 4
```

The reading is partial by default: a face that cannot be built is left out and reported, and its
shell is returned in place of the solid. In strict mode the first failure fails the reading, and
the model is left as it was.

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [partial]"
:end-before: "// [/partial]"
:dedent: 4
```

A file that cannot be opened gives `InvalidFile`:

```{literalinclude} ../examples/cpp/mesh_and_files.cpp
:language: cpp
:start-after: "// [missing]"
:end-before: "// [/missing]"
:dedent: 4
```

See [Data exchange](11_data_exchange.md) for the entities read and written.

## Python and C++ names

The C++ functions have the names of the Python ones, in the namespace `gbs::brep`, with these
differences:

| Python (`gbs.brep`) | C++ |
|---|---|
| `brep.Model()` | `gbs::brep::Model<double>` |
| `explore_edges(m, s)`, `explore_faces`, `explore_solids`... | `explore<EdgeId>(m, s)`, `explore<FaceId>`, `explore<SolidId>`... |
| raises `BRepError` with `code`, `shapes`, `reason` and `limit` | returns a `BuildResult`; `unwrap` throws `BuildFailure` |
| `brep.RefusalReason.too_large` | `RefusalReason::TooLarge` |
| no `stop` in the options | `stop` in the options of the long operations |
| `BuildErrc.non_generic_configuration` | `BuildErrc::NonGeneric` |
| `m.edge(e)` returns a copy; `m.set_edge(e, edge)` writes | `m.edge(e)` returns a reference |
| `MeshOptions(deflection=0.005)` | `MeshOptions<double>{.deflection = 0.005}` |
| `mesh.volume()`, `mesh.open_sides()` | `volume(mesh)`, `open_sides(mesh)` |
| `write_stl(mesh, path)` returns `(dropped, merged)`, `write_obj(mesh, path)` | `gbs::io::write_stl_file(mesh, path)`, `write_obj_file` (no counts: for them, write the `PolygonMesh` of `stl_zones` with the options below) |
| `stl_zones(m, mesh, default="wall")` | `gbs::io::stl_zones(m, mesh, "wall")` |
| `write_stl(polygon_mesh, path, zones=..., binary=False)` returns `(dropped, merged)` | `gbs::io::write_stl_file(polygon_mesh, path, zones, {.binary = false, .dropped = &d, .merged = &n})` |
| `read_stl(path)`, `read_stl_bytes(data)`; a zone a `StlZone` or a tuple, a border a tuple | `gbs::io::read_stl_file(path)`, `read_stl(bytes)`; `StlZone`, `StlBorder` |
| `read_step(m, path)`, `read_step_text(m, text)` | `gbs::step::read_step_file(m, path)`, `read_step(m, text)` |
| `write_step(m, shapes, path)`, `write_step_text(m, shapes)` | `gbs::step::write_step_file(m, shapes, path)`, `write_step(m, shapes)` |
| `read_step` returns `(root, report)` | `read_step_file` returns a `StepReadResult` (`root`, `report`) |

C++ has functions and fields that Python does not bind: the inventory of the kernel lists them,
and the [C++ reference](../reference/cpp.md) documents them.

## Limits

| Limit | Source |
|---|---|
| The STEP reader and writer take a `Model<double>` only; the Python module binds `double` only. | `gbs-io/step/reader.h`, `writer.h` (signatures); design note `brep_pr10_python.md` § 3.1 |
| `find_package(GBS)` looks for libIGES, also for a project that writes no IGES file. | `cmake/GbsConfig.cmake.in` |
| Header-only: every translation unit that calls the kernel compiles the templates it uses. The examples of this page take 14 to 43 s each to compile in Release (clang, Apple M5 Max); the one with the booleans, the fillets and the sections takes the longest. | measured on the target `tests_doc_examples` |
| Not every function reports its failures by a `BuildResult`: the accessors of the model, `unwrap`, `copy_shape`, `coedge_uv` and `classify` throw. | design note `brep_pr10_python.md` § 8, point 4 |
| The cooperative stop is in C++ only, and not yet in `check`, the integrals, the writers, the offsets, the geometry of the blends and the march of the balls of a full round. | design note `brep_cooperative_stop.md` |

## See also

- [Getting started](01_getting_started.md): the same example in Python, with its figures.
- [Data model](../concepts/data_model.md): the entities and their relations.
- [Invariants and errors](../concepts/invariants_and_errors.md): the codes of `BuildErrc`, what
  `check` verifies.
- [Tolerances](../concepts/tolerances.md).
- [C++ reference](../reference/cpp.md).
- Design notes:
  [`brep_pr03_builders_wire.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr03_builders_wire.md)
  (results and errors, deduction of `T`),
  [`brep_pr10_python.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_pr10_python.md)
  (the Python bindings, `BuildFailure`),
  [`brep_cooperative_stop.md`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/design/brep_cooperative_stop.md)
  (the cooperative stop of the long operations).
