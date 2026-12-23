# Native BREP kernel

gbs has its own boundary representation (BREP) kernel, in the folder `gbs-brep/` of the
repository. A solid is described by the faces that bound it: each face lies on a surface (a plane,
a cylinder, a NURBS surface...), is bounded by edges lying on curves, and the faces share their
edges and vertices. The kernel builds such shapes, checks them, combines them and turns them into
meshes and exchange files:

- shapes built from vertices, edges, wires and faces, sewn into shells and solids;
- extrusions, revolutions and sweeps along a path;
- booleans (fuse, cut, common), sections, splits, classification of points;
- offsets of faces and solids, hollowed solids;
- fillets and chamfers of constant or varying size, with their corners;
- triangle meshes of shapes, written to STL and OBJ;
- STEP files read and written, IGES files written.

The kernel is header-only C++23, templated on the floating-point type, and has Python bindings in
the sub-module `gbs.brep` of `pygbs`. This guide shows the Python API first. The C++ API has the
same functions, in the namespace `gbs::brep`; the few names that differ are listed in
[Using the C++ API](guide/12_cpp.md), with what C++ alone has, such as the cooperative stop of the
long operations.

The quality aimed at is that of the kernels of CATIA and SolidWorks. OpenCascade serves as a point
of comparison, not as the reference: where gbs does no better than OpenCascade, the documentation
says so and counts it below the target.

## Versions

This documentation describes gbs 0.8.1. The features came in this order:

| Version | BREP features |
|---|---|
| 0.6.0 (21 Oct 2026) | Data model, builders, checking, sewing; booleans, sections, splits, extrusions, revolutions, face offsets; meshes; STEP reading and writing; IGES export; the `gbs.brep` sub-module |
| 0.7.1 (9 Nov 2026) | Faces of one surface unified at the end of the booleans; OBJ files of polygon meshes |
| 0.8.0 (15 Dec 2026) | Sweeps along a path, offsets of solids and hollowed solids, fillets and chamfers (constant and varying, conic and G2 sections), their corners and vertex blends, fillets between faces, full rounds, blade roots; n-sided filling surfaces; exact JSON files of models; long operations stopped on request |
| 0.8.1 ([23 Dec 2026]) | STEP reading keeps apart the faces and edges it refuses (`keep_refused`), and reads the faces whose edges reach the seam a little off it; IGES reading of the geometry (curves, surfaces, trimmed surfaces), not of the topology; solids oriented without the exact volume |

## User guide

```{toctree}
:maxdepth: 2

guide/01_getting_started
guide/02_building_shapes
guide/03_exploring
guide/04_checking_and_editing
guide/05_sweeps
guide/06_booleans_sections
guide/07_offsets_and_thick
guide/08_fillets_and_chamfers
guide/09_n_sided_filling
guide/10_meshing
guide/11_data_exchange
guide/12_cpp
```

## Concepts

```{toctree}
:maxdepth: 1

concepts/data_model
concepts/orientation
concepts/pcurves
concepts/tolerances
concepts/invariants_and_errors
```

## How it works

```{toctree}
:maxdepth: 1

architecture/builders_and_sewing
architecture/booleans
architecture/sweeps_and_offsets
architecture/fillets
architecture/meshing
architecture/data_exchange
```

## Limits and reference

```{toctree}
:maxdepth: 1

limits
reference/cpp
reference/python
```

The examples of every chapter are scripts in `docs/sources/brep/examples`. They are run by the
Python tests, which check every result the chapters state, and they render the figures of the
guide:

```bash
python docs/sources/brep/examples/render_all.py
```
