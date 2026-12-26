# Python reference

The API of the geometry in Python, by theme, in the order of the guide. Names without a module
are in `pygbs.gbs`, imported as `gbs` in the examples (`import pygbs.gbs as gbs`); the
intersections are in `pygbs.gbs.intersect`. The text comes from the docstrings of the bindings:
many of the older functions have a signature and no text, and the chapter of the guide named under
each title says what they do.

Classes and functions exist once per dimension, with the suffix `1d`, `2d` or `3d`, or as one
function overloaded on its arguments. Everything is in double precision. The C++ API has the same
functions ([C++ reference](cpp.md)); what exists in C++ only is listed at the end of each chapter
of the guide and in [Using the C++ API](../guide/16_cpp.md).

Some names double others ([Known limits](../limits.md)): `extention_to_point` and
`extention_to_curve` beside `extended_to_point` and `extended_to_curve`, `build_derivate` beside
`derivative_curve`, `loftbs` beside `loft`. `join` on two curves checks that they meet only when
given a tolerance (`tol`); `join_curves` always does.

## Points and vectors

See [the chapter of the guide](../guide/01_getting_started.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.add

.. autofunction:: pygbs.gbs.sub

.. autofunction:: pygbs.gbs.mult

.. autofunction:: pygbs.gbs.neg

.. autofunction:: pygbs.gbs.norm

.. autofunction:: pygbs.gbs.dist

.. autofunction:: pygbs.gbs.dot

.. autofunction:: pygbs.gbs.cross

.. autofunction:: pygbs.gbs.angle

.. autofunction:: pygbs.gbs.adim
```

## Basis functions and knots

See [the page on concepts](../concepts/basis_and_knots.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.basis_function

.. autofunction:: pygbs.gbs.eval

.. autofunction:: pygbs.gbs.blossom

.. autofunction:: pygbs.gbs.flat_knots

.. autofunction:: pygbs.gbs.unflat_knots

.. autofunction:: pygbs.gbs.knots_and_mults

.. autofunction:: pygbs.gbs.build_simple_mult_flat_knots

.. autofunction:: pygbs.gbs.curve_parametrization

.. autoclass:: pygbs.gbs.KnotsCalcMode
   :members:
   :undoc-members:
```

## Curves

See [the chapter of the guide](../guide/02_curves.md).

```{eval-rst}
.. autoclass:: pygbs.gbs.Geom1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Geom2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Geom3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Curve1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Curve2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Curve3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveBase1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveBase2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveBase3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveBaseRational1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveBaseRational2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveBaseRational3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurve1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurve2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurve3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveRational1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveRational2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCurveRational3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSCfunction
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.to_bscurve_3d

.. autofunction:: pygbs.gbs.make_shared

.. autoclass:: pygbs.gbs.entity_type
   :members:
   :undoc-members:
```

## Curves defined from another

See [the chapter of the guide](../guide/02_curves.md).

```{eval-rst}
.. autoclass:: pygbs.gbs.CurveTrimmed1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveTrimmed2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveTrimmed3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveReversed1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveReversed2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveReversed3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveExtended1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveExtended2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveExtended3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveReparametrized1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveReparametrized2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveReparametrized3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOnSurface1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOnSurface2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOnSurface3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset_bs_base1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset_bs_base2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset_bs_base3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset_func_base1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset_func_base2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset_func_base3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset2d_bs
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset2d_func
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveOffset3d_bs
   :members:
   :undoc-members:
```

## Surfaces

See [the chapter of the guide](../guide/03_surfaces.md).

```{eval-rst}
.. autoclass:: pygbs.gbs.Surface1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Surface2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Surface3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceBase1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceBase2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceBase3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceBaseRational1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceBaseRational2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceBaseRational3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurface1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurface2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurface3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceRational1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceRational2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSurfaceRational3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.BSSfunction
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.SurfaceOfRevolution
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.SurfaceBound
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.SurfaceSide
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.to_bssurface_3d

.. autofunction:: pygbs.gbs.build_extrusion

.. autofunction:: pygbs.gbs.build_revolution
```

## Lines, conics and elementary surfaces

See [the chapter of the guide](../guide/04_conics_and_primitives.md).

```{eval-rst}
.. autoclass:: pygbs.gbs.Line1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Line2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Line3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Circle2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Circle3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.ElementaryCurve
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.LineCurve
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.EllipseCurve
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.ElementarySurface
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.Plane
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CylindricalSurface
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.ConicalSurface
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.SphericalSurface
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.ToroidalSurface
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.build_segment1d

.. autofunction:: pygbs.gbs.build_segment2d

.. autofunction:: pygbs.gbs.build_segment3d

.. autofunction:: pygbs.gbs.build_circle1d

.. autofunction:: pygbs.gbs.build_circle2d

.. autofunction:: pygbs.gbs.build_circle3d

.. autofunction:: pygbs.gbs.build_ellipse1d

.. autofunction:: pygbs.gbs.build_ellipse2d

.. autofunction:: pygbs.gbs.build_ellipse3d

.. autofunction:: pygbs.gbs.build_circle_arc

.. autofunction:: pygbs.gbs.build_ellipse_arc

.. autofunction:: pygbs.gbs.ellipse_arc_angle

.. autofunction:: pygbs.gbs.ellipse_arc_parameter

.. autofunction:: pygbs.gbs.build_cylinder

.. autofunction:: pygbs.gbs.build_cone

.. autofunction:: pygbs.gbs.build_sphere

.. autofunction:: pygbs.gbs.build_torus
```

## Interpolation

See [the chapter of the guide](../guide/05_interpolation.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.interpolate

.. autofunction:: pygbs.gbs.interpolate_c1

.. autofunction:: pygbs.gbs.interpolate_c2

.. autofunction:: pygbs.gbs.interpolate_cn

.. autoclass:: pygbs.gbs.constrPoint1d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.constrPoint2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.constrPoint3d
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.build_poles

.. autofunction:: pygbs.gbs.build_3pt_tg_vec
```

## Approximation

See [the chapter of the guide](../guide/06_approximation.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.approx

.. autofunction:: pygbs.gbs.approx_bound_fixed

.. autofunction:: pygbs.gbs.bscurve1d_approx_from_points

.. autofunction:: pygbs.gbs.bscurve2d_approx_from_points

.. autofunction:: pygbs.gbs.bscurve3d_approx_from_points
```

## Lofting and Gordon surfaces

See [the chapter of the guide](../guide/07_building_surfaces.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.loft

.. autofunction:: pygbs.gbs.loftbs

.. autofunction:: pygbs.gbs.loft_pieces

.. autoclass:: pygbs.gbs.LoftSpineTangent
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.gordonbs
```

## Editing, joining, extending, offsetting

See [the chapter of the guide](../guide/08_editing_and_joining.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.join

.. autofunction:: pygbs.gbs.join_curves

.. autofunction:: pygbs.gbs.join_surfaces

.. autoclass:: pygbs.gbs.CurveJoin2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.CurveJoin3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.SurfaceJoin3d
   :members:
   :undoc-members:

.. autofunction:: pygbs.gbs.c3_connect

.. autofunction:: pygbs.gbs.extended

.. autofunction:: pygbs.gbs.extended_to_curve

.. autofunction:: pygbs.gbs.extended_to_point

.. autofunction:: pygbs.gbs.extention_to_curve

.. autofunction:: pygbs.gbs.extention_to_point

.. autofunction:: pygbs.gbs.extrapolated_v

.. autofunction:: pygbs.gbs.extrapolated_v_by_lengths

.. autofunction:: pygbs.gbs.slowest_across_v

.. autofunction:: pygbs.gbs.split_u

.. autofunction:: pygbs.gbs.split_v

.. autofunction:: pygbs.gbs.add_dimension

.. autofunction:: pygbs.gbs.build_derivate

.. autofunction:: pygbs.gbs.build_integrate

.. autofunction:: pygbs.gbs.derivative_curve

.. autofunction:: pygbs.gbs.move_to_point

.. autofunction:: pygbs.gbs.moved_to_point

.. autofunction:: pygbs.gbs.move_to_constraints

.. autofunction:: pygbs.gbs.moved_to_constraints

.. autofunction:: pygbs.gbs.move_to_constraints_delta

.. autofunction:: pygbs.gbs.moved_to_constraints_delta

.. autofunction:: pygbs.gbs.convert_constraints_to_delta

.. autofunction:: pygbs.gbs.find_span_range

.. autofunction:: pygbs.gbs.offset_polyline

.. autofunction:: pygbs.gbs.offset_surface

.. autofunction:: pygbs.gbs.offset_margin
```

## Analysis

See [the chapter of the guide](../guide/09_analysis.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.length

.. autofunction:: pygbs.gbs.length_fast

.. autofunction:: pygbs.gbs.length_adaptive_15

.. autofunction:: pygbs.gbs.length_adaptive_31

.. autofunction:: pygbs.gbs.abs_curv

.. autofunction:: pygbs.gbs.abs_curv_adaptive

.. autofunction:: pygbs.gbs.discretize_curve

.. autofunction:: pygbs.gbs.discretize_curve_unif

.. autofunction:: pygbs.gbs.discretize_surface_unif

.. autofunction:: pygbs.gbs.discretize_surface_with_normals

.. autofunction:: pygbs.gbs.make_points

.. autofunction:: pygbs.gbs.deviation_based_params

.. autofunction:: pygbs.gbs.uniform_distrib_params

.. autofunction:: pygbs.gbs.arc_length_distrib_params

.. autofunction:: pygbs.gbs.normal_direction

.. autofunction:: pygbs.gbs.tangential_direction

.. autofunction:: pygbs.gbs.compute_rolling_ball
```

## Closest points

See [the chapter of the guide](../guide/10_closest_points.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.extrema_curve_point

.. autofunction:: pygbs.gbs.extrema_curve_curve

.. autofunction:: pygbs.gbs.extrema_surf_pnt

.. autofunction:: pygbs.gbs.extrema_surf_curve

.. autofunction:: pygbs.gbs.project_points

.. autofunction:: pygbs.gbs.solve_coordinate

.. autofunction:: pygbs.gbs.max_coordinate

.. autofunction:: pygbs.gbs.min_coordinate
```

## Intersections

See [the chapter of the guide](../guide/11_intersections.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.intersect.curves

.. autofunction:: pygbs.gbs.intersect.curve_surface

.. autofunction:: pygbs.gbs.intersect.surfaces

.. autoclass:: pygbs.gbs.intersect.CurveCurveResult2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveCurveResult3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveCurveHit2d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveCurveHit3d
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveOverlap
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveSurfaceResult
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveSurfaceHit
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.CurveSurfacePortion
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.SurfaceSurfaceResult
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.SurfaceSurfaceHit
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.intersect.IntersectionCurve
   :members:
   :undoc-members:
```

## Transformations

See [the chapter of the guide](../guide/12_transformations.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.translate

.. autofunction:: pygbs.gbs.translated

.. autofunction:: pygbs.gbs.rotate

.. autofunction:: pygbs.gbs.rotated

.. autofunction:: pygbs.gbs.scale

.. autofunction:: pygbs.gbs.scaled
```

## Structured meshes

See [the chapter of the guide](../guide/13_meshing.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.tfi_mesh

.. autofunction:: pygbs.gbs.msh_curves_lattice

.. autofunction:: pygbs.gbs.msh_curves_set

.. autofunction:: pygbs.gbs.lattice_intersections

.. autofunction:: pygbs.gbs.elliptic_structured_smoothing

.. autofunction:: pygbs.gbs.make_structuredgrid
```

## Reading IGES files

See [the chapter of the guide](../guide/14_files.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.read_iges

.. autofunction:: pygbs.gbs.read_iges_text

.. autoclass:: pygbs.gbs.IgesReadResult
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesReadReport
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesGlobal
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesSource
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesIssue
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesCurve
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesSurface
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesPoint
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesTrimmedSurface
   :members:
   :undoc-members:

.. autoclass:: pygbs.gbs.IgesBoundary
   :members:
   :undoc-members:

.. autoexception:: pygbs.gbs.IgesReadError
```

## Plotting with VTK

See [the chapter of the guide](../guide/15_plotting.md).

```{eval-rst}
.. autofunction:: pygbs.gbs.plot_curves

.. autofunction:: pygbs.gbs.plot_curves_2d

.. autofunction:: pygbs.gbs.plot_surfaces

.. autofunction:: pygbs.gbs.make_actor

.. autofunction:: pygbs.gbs.make_curve3d_actor

.. autofunction:: pygbs.gbs.make_surf3d_actor
```

## Plotting modules

The modules of `pygbs.render`, written in Python, see [the chapter of the guide](../guide/15_plotting.md).
Each needs its plotting library: `pygbs.render.pyvista` needs PyVista, `pygbs.render.plotly` needs
Plotly, and `pygbs.render.vtk` the rendering module of gbs, which the package `gbs` installs and,
from the next version, `gbs-base` (not on conda-forge yet) does not. `pygbs.vistaplot`, `pygbs.plotlyplot` and `pygbs.vtkplot` are the same modules
under their former names. `pygbs.render.vtk` also gives the functions of the section above.
`pygbs.render` itself loads no engine: its `surface_grid` discretizes a surface with gbs alone.

```{eval-rst}
.. automodule:: pygbs.render
   :members:
   :undoc-members:

.. automodule:: pygbs.render.pyvista
   :members:
   :undoc-members:

.. automodule:: pygbs.render.plotly
   :members:
   :undoc-members:

.. automodule:: pygbs.render.vtk
   :members:
   :undoc-members:
```

## Documented with the BREP kernel

These names of `pygbs.gbs` are in the
[Python reference of the BREP kernel](../../brep/reference/python.md), with the operations that use
them: `OffsetSurface`, `fill_n_sided`, `Ribbon`, `NSidedOptions`, `GuideSphere`, `NSidedSurface`, `IgesWriter`, `IgesExportReport`, `IgesModel`, `IgesUnit`. So is everything in `pygbs.gbs.brep`.
