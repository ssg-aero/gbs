"""The names of the Python reference of the geometry, by theme, in the order of the guide. Names
without a module are in `pygbs.gbs`; `intersect.` names are in `pygbs.gbs.intersect`."""


def dims(*stems, d=(1, 2, 3)):
    """The names `stem1d`, `stem2d`, `stem3d` of each stem."""
    return [f"{s}{i}d" for s in stems for i in d]


THEMES = [
    ("Points and vectors", "guide/01_getting_started",
     ["add", "sub", "mult", "neg", "norm", "dist", "dot", "cross", "angle", "adim"]),
    ("Basis functions and knots", "concepts/basis_and_knots",
     ["basis_function", "eval", "blossom", "flat_knots", "unflat_knots", "knots_and_mults",
      "build_simple_mult_flat_knots", "curve_parametrization", "KnotsCalcMode"]),
    ("Curves", "guide/02_curves",
     dims("Geom", "Curve", "BSCurveBase", "BSCurveBaseRational", "BSCurve", "BSCurveRational")
     + ["BSCfunction", "to_bscurve_3d", "make_shared", "entity_type"]),
    ("Curves defined from another", "guide/02_curves",
     dims("CurveTrimmed", "CurveReversed", "CurveExtended", "CurveReparametrized", "CurveOnSurface",
          "CurveOffset_bs_base", "CurveOffset_func_base")
     + ["CurveOffset2d_bs", "CurveOffset2d_func", "CurveOffset3d_bs"]),
    ("Surfaces", "guide/03_surfaces",
     dims("Surface", "BSSurfaceBase", "BSSurfaceBaseRational", "BSSurface", "BSSurfaceRational")
     + ["BSSfunction", "SurfaceOfRevolution", "SurfaceBound", "SurfaceSide", "to_bssurface_3d",
        "build_extrusion", "build_revolution"]),
    ("Lines, conics and elementary surfaces", "guide/04_conics_and_primitives",
     dims("Line") + ["Circle2d", "Circle3d", "ElementaryCurve", "LineCurve", "EllipseCurve", "ElementarySurface", "Plane",
                     "CylindricalSurface", "ConicalSurface", "SphericalSurface", "ToroidalSurface"]
     + dims("build_segment", "build_circle", "build_ellipse")
     + ["build_circle_arc", "build_ellipse_arc", "ellipse_arc_angle", "ellipse_arc_parameter", "build_cylinder",
        "build_cone", "build_sphere", "build_torus"]),
    ("Interpolation", "guide/05_interpolation",
     ["interpolate", "interpolate_c1", "interpolate_c2", "interpolate_cn"] + dims("constrPoint")
     + ["build_poles", "build_3pt_tg_vec"]),
    ("Approximation", "guide/06_approximation",
     ["approx", "approx_bound_fixed", "bscurve1d_approx_from_points", "bscurve2d_approx_from_points",
      "bscurve3d_approx_from_points"]),
    ("Lofting and Gordon surfaces", "guide/07_building_surfaces", ["loft", "loftbs", "loft_pieces", "LoftSpineTangent", "gordonbs"]),
    ("Editing, joining, extending, offsetting", "guide/08_editing_and_joining",
     ["join", "join_curves", "join_surfaces", "CurveJoin2d", "CurveJoin3d", "SurfaceJoin3d", "c3_connect", "extended",
      "extended_to_curve", "extended_to_point", "extention_to_curve", "extention_to_point", "extrapolated_v",
      "extrapolated_v_by_lengths", "slowest_across_v", "split_u", "split_v", "add_dimension", "build_derivate",
      "build_integrate", "derivative_curve", "move_to_point", "moved_to_point", "move_to_constraints",
      "moved_to_constraints", "move_to_constraints_delta", "moved_to_constraints_delta",
      "convert_constraints_to_delta", "find_span_range", "offset_polyline", "offset_surface",
      "offset_margin"]),
    ("Analysis", "guide/09_analysis",
     ["length", "length_fast", "length_adaptive_15", "length_adaptive_31", "abs_curv", "abs_curv_adaptive",
      "discretize_curve", "discretize_curve_unif", "discretize_surface_unif", "discretize_surface_with_normals",
      "make_points", "deviation_based_params", "uniform_distrib_params", "arc_length_distrib_params",
      "normal_direction", "tangential_direction", "compute_rolling_ball"]),
    ("Closest points", "guide/10_closest_points",
     ["extrema_curve_point", "extrema_curve_curve", "extrema_surf_pnt", "extrema_surf_curve", "project_points",
      "solve_coordinate", "max_coordinate", "min_coordinate"]),
    ("Intersections", "guide/11_intersections",
     ["intersect.curves", "intersect.curve_surface", "intersect.surfaces", "intersect.CurveCurveResult2d",
      "intersect.CurveCurveResult3d", "intersect.CurveCurveHit2d", "intersect.CurveCurveHit3d",
      "intersect.CurveOverlap", "intersect.CurveSurfaceResult", "intersect.CurveSurfaceHit",
      "intersect.CurveSurfacePortion", "intersect.SurfaceSurfaceResult", "intersect.SurfaceSurfaceHit",
      "intersect.IntersectionCurve"]),
    ("Transformations", "guide/12_transformations",
     ["translate", "translated", "rotate", "rotated", "scale", "scaled"]),
    ("Structured meshes", "guide/13_meshing",
     ["tfi_mesh", "msh_curves_lattice", "msh_curves_set", "lattice_intersections", "elliptic_structured_smoothing",
      "make_structuredgrid"]),
    ("Reading IGES files", "guide/14_files",
     ["read_iges", "read_iges_text", "IgesReadResult", "IgesReadReport", "IgesGlobal", "IgesSource", "IgesIssue",
      "IgesCurve", "IgesSurface", "IgesPoint", "IgesTrimmedSurface", "IgesBoundary", "IgesReadError"]),
    ("Plotting with VTK", "guide/15_plotting",
     ["plot_curves", "plot_curves_2d", "plot_surfaces", "make_actor", "make_curve3d_actor", "make_surf3d_actor"]),
]

# names of pygbs.gbs documented in the reference of the BREP kernel, with what uses them
IN_BREP = ["OffsetSurface", "fill_n_sided", "Ribbon", "NSidedOptions", "GuideSphere", "NSidedSurface", "IgesWriter",
           "IgesExportReport", "IgesModel", "IgesUnit"]

# the plotting modules written in Python, under their names in pygbs.render: autodoc keeps the members
# whose module is the one documented, and pygbs.vistaplot, pygbs.plotlyplot and pygbs.vtkplot are these
# modules under their former names (their members would be left out)
MODULES = [("pygbs.render", "common"), ("pygbs.render.pyvista", "PyVista"), ("pygbs.render.plotly", "Plotly"), ("pygbs.render.vtk", "VTK")]
