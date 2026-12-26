# Getting started

This chapter builds a small part from start to end: a plate, drilled through, its four corners
rounded. The part is then checked, measured, meshed, and written to STEP and STL files.

```{image} ../images/gs_part.png
:alt: A rectangular plate with a hole through it and four rounded corners
```

Every line of code below comes from the script
[`getting_started.py`](https://github.com/ssg-aero/gbs/blob/master/docs/sources/brep/examples/getting_started.py),
which the tests run.

## Installing

gbs is packaged on conda-forge. The package holds the C++ headers and the Python module `pygbs`,
with PyVista for the pictures:

```bash
conda install -c conda-forge gbs
```

From the next version, a lighter package, `gbs-base`, will hold the same without VTK, PyVista
and Jupyter: the BREP kernel, its meshes and files are all there, but not the pictures of
PyVista nor the plotting functions of VTK (see
[installing the geometry](../../geometry/guide/01_getting_started.md)). It is not on conda-forge
yet.

```python
import pygbs.gbs as gbs

brep = gbs.brep        # the BREP kernel
print(gbs.__version__)
```

The fillets used in this chapter come with version 0.8.0. With 0.7.1 or before, skip the
section on fillets, or install 0.8.0 or later.

## The model

Every shape lives in a model, `brep.Model()`. The functions of `gbs.brep` take the model first,
create entities in it, and return their identifiers: `VertexId`, `EdgeId`, `FaceId`, `SolidId` and
so on. An identifier is only meaningful with its model; `m.solid(s)` gives the solid it names.

## A plate

There is no `make_box` in gbs: a box is a rectangle extruded. The rectangle is built from its
four corners. Each pair of consecutive vertices gives a straight edge; `make_wire` chains the edges
into a closed wire, whatever their order; the wire bounds a face on the plane z = 0. Extruding the
face along z by `make_prism` gives a solid.

```{literalinclude} ../examples/getting_started.py
:pyobject: plate
```

A `gbs.Plane` is given by its frame (origin, normal, x direction) and the bounds of its two
parameters; the face only uses the region inside its wire. `make_prism` returns a `SweepResult`
whose `shape` is the solid.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [model]"
:end-before: "# [/model]"
:dedent: 4
```

`check` returns a report of every invariant the shape breaks; `ok()` is true when there is none.
`signed_volume` integrates over the outer shell of the solid: it is positive because the shell is
turned outwards.

```{image} ../images/gs_plate.png
:alt: The plate, one color per face
```

## Drilling a hole

The hole is cut by a cylinder. The cylinder is a disk extruded: its boundary is one closed edge
on an exact circle (`gbs.EllipseCurve` of equal radii), starting and ending at the same vertex.

```{literalinclude} ../examples/getting_started.py
:pyobject: cylinder
```

The cylinder is made longer than the plate is thick, so that it goes through both faces.

```{image} ../images/gs_tool.png
:alt: The plate in transparency and the cylinder through it
```

`cut` subtracts the second solid from the first. The operands are not modified: the result is
made of new faces, edges and vertices of the same model.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [cut]"
:end-before: "# [/cut]"
:dedent: 4
```

`result.solids` lists the solids of the result, here one; `result.shape` is that solid, or a
compound when there are several. The drilled plate has 7 faces: the four sides, the top and the
bottom with the hole through them, and the wall of the hole, a cylinder.

```{image} ../images/gs_drilled.png
:alt: The drilled plate; its four vertical corner edges in red
```

## Rounding the corners

The four vertical edges at the corners of the plate (in red above) are found by the positions of
their vertices. `explore_edges` lists every edge of a shape once; `m.edge(e)` gives the edge, with
its vertices `v1` and `v2`, and `m.vertex(v).pnt` the point of a vertex.

```{literalinclude} ../examples/getting_started.py
:pyobject: corner_edges
```

`fillet` rounds the edges to a radius. Like the booleans, it returns a new solid and leaves the
one given as it was.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [fillet]"
:end-before: "# [/fillet]"
:dedent: 4
```

Each corner is now a quarter cylinder of radius 0.4: the part has 11 faces. Its volume is that of
the plate, minus the hole, minus the four corners cut off, each (1 - π/4) r² times the thickness:
5.365840734..., which `signed_volume` gives within 2e-9 here. Its last argument, 128, refines
the integration (64 by default).

```{image} ../images/gs_part.png
:alt: The finished part, one color per face
```

An operation that cannot be done raises `brep.BRepError`, and leaves the model as it was. Above
a radius of 1.5, half the width of the plate, the fillets of two neighbouring corners would
overlap: the operation is refused (one corner alone takes a radius of 1.6).

```{literalinclude} ../examples/getting_started.py
:start-after: "# [error]"
:end-before: "# [/error]"
:dedent: 4
```

The message of the exception says why: *fillet: a blend wider than a face at an end of its
edge*.

## Meshing

`mesh` triangulates the faces of a shape. `deflection` bounds the distance between the triangles
and the surfaces. The triangles of neighbouring faces share their points along the edges, so that
the mesh of a solid is closed.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [mesh]"
:end-before: "# [/mesh]"
:dedent: 4
```

Here the mesh has about 520 triangles and no open side; its volume, 5.36605, differs from the
exact one by 4e-5 of it.

```{image} ../images/gs_mesh.png
:alt: The triangles of the mesh of the part
```

## Writing and reading files

`write_step` writes shapes to a STEP file (AP214 by default) and returns a report of what it
wrote; `write_stl` writes a mesh to a binary STL file.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [export]"
:end-before: "# [/export]"
:dedent: 4
```

`read_step` reads the shapes of a STEP file into a model and returns the root shape with a report.
The report gives the counts read, the units, and the result of `check` on what was read.

```{literalinclude} ../examples/getting_started.py
:start-after: "# [read]"
:end-before: "# [/read]"
:dedent: 4
```

The part read back has the same 11 faces, and the same volume to 1e-8 of it.

## The whole example

The script runs every step of this chapter and checks each result:

```bash
python docs/sources/brep/examples/getting_started.py
python docs/sources/brep/examples/getting_started.py --render   # also renders the figures
```
