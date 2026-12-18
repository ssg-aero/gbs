# Python reference

The API of the BREP kernel in Python, by theme, in the order of the guide. Names without a module
are in `pygbs.gbs.brep`, imported as `brep` in the examples (`brep = gbs.brep`); the others are in
`pygbs.gbs`. The text comes from the docstrings of the bindings.

Functions that build or change shapes raise `BRepError` when they fail, with a `BuildErrc` code
(see [Invariants and errors](../concepts/invariants_and_errors.md)). The C++ API has the same
functions ([C++ reference](cpp.md)); the few names that differ are listed in
[Using the C++ API](../guide/12_cpp.md).

## Model and entities

See [the chapter of the guide](../guide/02_building_shapes.md).

```{eval-rst}
.. autoclass:: pygbs.gbs.brep.Model
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.ShapeType
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Orientation
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.VertexId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.EdgeId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.WireId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.FaceId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.ShellId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.SolidId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.CompoundId
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Vertex
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Edge
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.CoEdge
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Wire
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Face
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.FaceUse
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Shell
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Solid
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Compound
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.IdRemap
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.shape_type

.. autoclass:: pygbs.gbs.brep.InstanceOf
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.new_part

.. autofunction:: pygbs.gbs.brep.set_instance

.. autofunction:: pygbs.gbs.brep.instance

.. autofunction:: pygbs.gbs.brep.equal

.. autofunction:: pygbs.gbs.brep.first_difference
```

## Errors

See [the chapter of the guide](../concepts/invariants_and_errors.md).

```{eval-rst}
.. autoexception:: pygbs.gbs.brep.BRepError

.. autoclass:: pygbs.gbs.brep.BuildErrc
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.RefusalReason
   :members:
   :undoc-members:
```

## Building shapes

See [the chapter of the guide](../guide/02_building_shapes.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.make_vertex

.. autofunction:: pygbs.gbs.brep.make_edge

.. autofunction:: pygbs.gbs.brep.make_degenerate_edge

.. autofunction:: pygbs.gbs.brep.make_wire

.. autofunction:: pygbs.gbs.brep.make_wire_ordered

.. autoclass:: pygbs.gbs.brep.MakeFaceOptions
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.make_face

.. autofunction:: pygbs.gbs.brep.make_face_from_pcurves

.. autofunction:: pygbs.gbs.brep.make_face_use

.. autofunction:: pygbs.gbs.brep.sew

.. autoclass:: pygbs.gbs.brep.SewReport
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.sewn_shell

.. autoclass:: pygbs.gbs.brep.SewnShell
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.make_solid

.. autofunction:: pygbs.gbs.brep.make_compound
```

## Exploring and measuring

See [the chapter of the guide](../guide/03_exploring.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.explore_vertices

.. autofunction:: pygbs.gbs.brep.explore_edges

.. autofunction:: pygbs.gbs.brep.explore_wires

.. autofunction:: pygbs.gbs.brep.explore_faces

.. autofunction:: pygbs.gbs.brep.explore_shells

.. autofunction:: pygbs.gbs.brep.explore_solids

.. autofunction:: pygbs.gbs.brep.explore_compounds

.. autoclass:: pygbs.gbs.brep.TopologyIndex
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.free_edges

.. autofunction:: pygbs.gbs.brep.is_closed

.. autofunction:: pygbs.gbs.brep.is_chained

.. autofunction:: pygbs.gbs.brep.is_manifold

.. autofunction:: pygbs.gbs.brep.is_orientable

.. autofunction:: pygbs.gbs.brep.bounding_box

.. autofunction:: pygbs.gbs.brep.exact_bounding_box

.. autofunction:: pygbs.gbs.brep.signed_volume

.. autofunction:: pygbs.gbs.brep.uv_signed_area

.. autofunction:: pygbs.gbs.brep.surface_closure

.. autoclass:: pygbs.gbs.brep.SurfaceClosure
   :members:
   :undoc-members:
```

## Checking, editing, placing

See [the chapter of the guide](../guide/04_checking_and_editing.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.check

.. autoclass:: pygbs.gbs.brep.CheckReport
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.CheckEntry
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Issue
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.split_edge

.. autofunction:: pygbs.gbs.brep.reverse

.. autoclass:: pygbs.gbs.brep.Placement
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.copy_shape
```

## Sweeps

See [the chapter of the guide](../guide/05_sweeps.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.make_prism

.. autofunction:: pygbs.gbs.brep.make_revolution

.. autoclass:: pygbs.gbs.brep.SweepResult
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.make_pipe

.. autoclass:: pygbs.gbs.brep.PipeOptions
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.PipeFrame
   :members:
   :undoc-members:
```

## Booleans, sections, splits, classification

See [the chapter of the guide](../guide/06_booleans_sections.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.boolean

.. autofunction:: pygbs.gbs.brep.fuse

.. autofunction:: pygbs.gbs.brep.cut

.. autofunction:: pygbs.gbs.brep.common

.. autoclass:: pygbs.gbs.brep.BooleanOp
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BooleanResult
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.FaceOrigin
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.unify_faces

.. autoclass:: pygbs.gbs.brep.UnifyReport
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.classify

.. autofunction:: pygbs.gbs.brep.classify_face

.. autofunction:: pygbs.gbs.brep.interior_point

.. autoclass:: pygbs.gbs.brep.Location
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.section

.. autoclass:: pygbs.gbs.brep.SectionResult
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.SectionEdge
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.split

.. autoclass:: pygbs.gbs.brep.SplitResult
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.split_face

.. autoclass:: pygbs.gbs.brep.SplitFaceResult
   :members:
   :undoc-members:
```

## Offsets and thick solids

See [the chapter of the guide](../guide/07_offsets_and_thick.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.offset_face

.. autofunction:: pygbs.gbs.brep.offset_solid

.. autofunction:: pygbs.gbs.brep.make_thick

.. autoclass:: pygbs.gbs.brep.OffsetOptions
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.OffsetSurface
   :members:
   :undoc-members:
```

## Fillets and chamfers

See [the chapter of the guide](../guide/08_fillets_and_chamfers.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.fillet

.. autofunction:: pygbs.gbs.brep.chamfer

.. autofunction:: pygbs.gbs.brep.chamfer_angle

.. autofunction:: pygbs.gbs.brep.fillet_chordal

.. autofunction:: pygbs.gbs.brep.fillet_faces

.. autofunction:: pygbs.gbs.brep.fillet_faces_chordal

.. autofunction:: pygbs.gbs.brep.fillet_full_round

.. autofunction:: pygbs.gbs.brep.fillet_geometry

.. autofunction:: pygbs.gbs.brep.chamfer_geometry

.. autofunction:: pygbs.gbs.brep.chamfer_angle_geometry

.. autofunction:: pygbs.gbs.brep.fillet_chordal_geometry

.. autofunction:: pygbs.gbs.brep.full_round_geometry

.. autofunction:: pygbs.gbs.brep.full_round_sets

.. autoclass:: pygbs.gbs.brep.FilletOptions
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendSection
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.SectionKind
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Setback
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendLaw
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendPoint
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendVariation
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.RadiusLaw
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.RadiusPoint
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.RadiusVariation
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.EdgeBlend
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendContact
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendPiece
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendLune
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendCrease
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendCap
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.BlendCapPiece
   :members:
   :undoc-members:
```

## N-sided filling

See [the chapter of the guide](../guide/09_n_sided_filling.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.fill_n_sided

.. autoclass:: pygbs.gbs.Ribbon
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.NSidedOptions
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.GuideSphere
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.NSidedSurface
   :members:
   :undoc-members:
```

## Meshing

See [the chapter of the guide](../guide/10_meshing.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.mesh

.. autoclass:: pygbs.gbs.brep.MeshOptions
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.Mesh
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.MeshFaceRange
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.write_stl

.. autofunction:: pygbs.gbs.brep.write_obj

.. autofunction:: pygbs.gbs.brep.write_obj_text

.. autofunction:: pygbs.gbs.brep.stl_zones

.. autoclass:: pygbs.gbs.brep.StlMesh
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.StlZone
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.write_stl_bytes
```

## Data exchange

See [the chapter of the guide](../guide/11_data_exchange.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.brep.read_step

.. autofunction:: pygbs.gbs.brep.read_step_text

.. autoclass:: pygbs.gbs.brep.StepReadReport
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.StepIssue
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.write_step

.. autofunction:: pygbs.gbs.brep.write_step_text

.. autoclass:: pygbs.gbs.brep.StepWriteReport
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.KnotCleanupStats
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesWriter
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesExportReport
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesModel
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesUnit
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.PolygonMesh
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.brep.read_obj

.. autofunction:: pygbs.gbs.brep.read_obj_text

.. autoexception:: pygbs.gbs.brep.ObjError

.. autofunction:: pygbs.gbs.brep.read_stl

.. autofunction:: pygbs.gbs.brep.read_stl_bytes

.. autoclass:: pygbs.gbs.brep.StlRead
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.brep.StlReport
   :members:
   :undoc-members:

.. autoexception:: pygbs.gbs.brep.StlError

.. autofunction:: pygbs.gbs.brep.write_brep

.. autofunction:: pygbs.gbs.brep.write_brep_text

.. autofunction:: pygbs.gbs.brep.write_brep_compact_text

.. autofunction:: pygbs.gbs.brep.read_brep

.. autofunction:: pygbs.gbs.brep.read_brep_text
```
