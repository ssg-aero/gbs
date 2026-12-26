"""Plotting with pyvista: curves, surfaces and meshes of gbs. Needs pyvista, so VTK, and the
rendering module of gbs for the surfaces: the package ``gbs`` (not ``gbs-base``). Former name:
``pygbs.vistaplot``."""
import pygbs.gbs as gbs

try:
    import pyvista as pv
    from pyvista.plotting import colors
except ImportError as _error:
    raise ImportError(
        "pygbs.render.pyvista needs pyvista (and VTK): install the package gbs (and not gbs-base), "
        "or plot with pygbs.render.plotly", name="pyvista") from _error
import numpy as np

def lines_from_points(points):
    """Given an array of points, make a line set"""
    poly = pv.PolyData()
    poly.points = points
    cells = np.full((len(points)-1, 3), 2, dtype=np.int_)
    cells[:, 1] = np.arange(0, len(points)-1, dtype=np.int_)
    cells[:, 2] = np.arange(1, len(points), dtype=np.int_)
    poly.lines = cells
    return poly

def vtk_col_name_to_hex(vtk_col_name: str) -> str:
    """Convert vtk colors names to hexadecimal string

    Args:
        vtk_col_name (str): [description]

    Returns:
        str: [description]
    """
    col = colors.GetColor3ub('Peacock')
    return '#%02x%02x%02x' % (col[0], col[1], col[2])

def add_bscurve_control_polygon(crv, plotter, point_size=10, color="chartreuse"):
    poles = crv.poles()
    if len(poles[0]) == 2:
        for p in poles:
            p.append(0.)

    plotter.add_mesh(
        pv.PolyData(poles),
        color=color,
        point_size=point_size,
        render_points_as_spheres=True,
    )
    plotter.add_mesh(lines_from_points(np.array(poles)), color='k')

def add_points(points, plotter, point_size=10, color="chartreuse", render_points_as_spheres=False):

    plotter.add_mesh(
        pv.PolyData(points),
        color=color,
        point_size=point_size,
        render_points_as_spheres=render_points_as_spheres,
    )

def mesh_curves(crv_lst: list, npt_min=30, deviation=0.01, npt_max=5000) -> list:
    """build a list of KochanekSpline mesh to be displayed by pyvista

    Args:
        crv_lst (list): [description]
        npt_min (int, optional): [description]. Defaults to 30.
        deviation (float, optional): [description]. Defaults to 0.01.
        npt_max (int, optional): [description]. Defaults to 5000.

    Returns:
        list: [description]
    """
    msh_lst = []
    for crv in crv_lst:
        # if isinstance(crv, gbs.Curve2d):
        #     if isinstance(crv, gbs.BSCurve2d):
        #         crv = gbs.to_bscurve_3d(crv)
        #     else:
        #         crv = gbs.approx(crv, deviation=deviation,
        #                            tol=1e-6, p=5, bp=npt_min)
        #         crv = gbs.to_bscurve_3d(crv)
        # crv_pt = gbs.discretize_curve(crv, npt_min, deviation, npt_max)
        u = gbs.deviation_based_params(crv)
        crv_pt = []
        for u_ in u:
            pt = crv(u_)
            if len(pt) == 2: pt.append(0.)
            crv_pt.append(pt)
        msh_lst.append(pv.KochanekSpline(
            np.array(crv_pt), n_points=len(crv_pt)))
    return msh_lst


def add_curves_to_plotter(crv_lst: list, plotter: pv.Plotter, col_lst: list = [], def_col="Tomato",line_width:float=None, render_lines_as_tubes=False, per=0, axis = [[0,0,0],[0,0,1]]) -> None:
    """Add curves to plotter

    Args:
        crv_lst (list): [description]
        plotter (pv.Plotter): [description]
        col_lst (list, optional): [description]. Defaults to [].
        def_col (str, optional): [description]. Defaults to "Tomato".
    """
    col_dft = []
    for i in range(len(col_lst), len(crv_lst)):
        col_dft.append(def_col)

    for msh, color in zip(mesh_curves(crv_lst), col_lst+col_dft):
        plotter.add_mesh(msh, color=color,line_width=line_width,render_lines_as_tubes=render_lines_as_tubes)
        for i in range(1, per):
            msh_per = msh.copy(deep=False)  # avoid mesh duplication
            msh_per.rotate_vector(vector=axis[1], angle=(360.*i)/per, point=axis[0], inplace=True)
            plotter.add_mesh(msh_per, color=color,
                             smooth_shading=True, culling=False)


def plot_curves(crv_lst: list, col_lst: list = [], def_col="Tomato", jupyter_backend=None, per=0) -> pv.Plotter:
    """Create a pyVista plotter and add curves

    Args:
        crv_lst (list): Curves to plot.
        col_lst (list, optional): List of collors, if missing, filled with default. Defaults to [].
        def_col (str, optional): Default curve colors. Defaults to "Tomato".
        jupyter_backend (str, optional): Jupyter notebook plotting backend to use, one of those
            of PyVista (``'static'``, ``'trame'``, ``'client'``, ``'server'``, ``'html'``,
            ``'none'``). Defaults to None, PyVista's choice (the former default, ``'pythreejs'``,
            is no longer a PyVista backend: a notebook raised ValueError).
    Returns:
        pv.Plotter: [description]
    """    
    plotter = pv.Plotter()
    # plotter.add_axes_at_origin()
    add_curves_to_plotter(crv_lst, plotter, col_lst, def_col, per=per)
    # plotter.add_axes()
    plotter.show(jupyter_backend=jupyter_backend)
    return plotter


def _vtk():
    """pygbs.render.vtk, imported at the first use: the surfaces are discretized by a VTK actor of
    the rendering module (the curves and the meshes need it not)."""
    from pygbs.render import vtk
    return vtk


def mesh_surfaces(srf_lst: list, nu=30, nv=30) -> list:
    msh_lst = []
    for srf in srf_lst:
        if isinstance(srf, gbs.BSSurface2d):
            srf = gbs.to_bssurface_3d(srf)
        srf_actor = _vtk().make_surf3d_actor(srf, nu=nu, nv=nv)
        mapper = srf_actor.GetMapper()
        poly = mapper.GetInput()
        msh = pv.PolyData(poly)
        msh_lst.append(msh)
    return msh_lst


def add_surfaces_to_plotter(srf_lst: list, plotter: pv.Plotter, col_lst: list = [], def_col='#33a1c9', per=0, axis=[[0,0,0],[0,0,1]], use_transparency=False,opacity=1.0, nu=30, nv=30) -> None:

    for i in range(len(col_lst), len(srf_lst)):
        col_lst.append(def_col)

    for msh, color in zip(mesh_surfaces(srf_lst, nu=nu, nv=nv), col_lst):
        plotter.add_mesh(msh, color=color, smooth_shading=True, culling=False, use_transparency=use_transparency, opacity=opacity)
        for i in range(1, per):
            msh_per = msh.copy(deep=False)  # avoid mesh duplication
            msh_per.rotate_vector(vector=axis[1], angle=(360.*i)/per, point=axis[0], inplace=True)
            plotter.add_mesh(msh_per, color=color,
                             smooth_shading=True, culling=False)


def plot_surfaces(srf_lst: list, col_lst: list = [], def_col='#33a1c9', jupyter_backend=None, per=0, use_transparency=False,opacity=1.0) -> pv.Plotter:
    plotter = pv.Plotter()
    # plotter.add_axes_at_origin()
    add_surfaces_to_plotter(srf_lst, plotter, col_lst, def_col, per, use_transparency, opacity)
    # plotter.add_axes()
    # plotter.show_axes()
    plotter.show(jupyter_backend=jupyter_backend, interactive_update=True)
    return plotter


def mesh_to_polydata(mesh) -> pv.PolyData:
    """PyVista polydata of a mesh of the BREP (gbs.brep.mesh): three points per triangle, with
    the normals of the surfaces at the corners as its active normals, so that the edges between
    faces stay sharp. Draw it with smooth_shading=False and interpolation="phong": with
    smooth_shading=True, PyVista computes its own normals, the normal of each triangle at its
    corners (no two triangles share a point), and the picture is faceted."""
    t = mesh.triangles
    points = mesh.vertices[t.reshape(-1)]
    cells = np.hstack([np.full((len(t), 1), 3), np.arange(3 * len(t)).reshape(-1, 3)]).ravel()
    poly = pv.PolyData(points, cells)
    poly.point_data.active_normals = mesh.normals
    return poly


def plot_mesh(mesh, color='#33a1c9', show_edges=False, jupyter_backend=None) -> pv.Plotter:
    """Plots a mesh of the BREP (gbs.brep.mesh), shaded by the normals of its surfaces
    (`jupyter_backend`: as in `plot_curves`)."""
    plotter = pv.Plotter()
    plotter.add_mesh(mesh_to_polydata(mesh), color=color, show_edges=show_edges, smooth_shading=False, interpolation="phong")
    plotter.show(jupyter_backend=jupyter_backend)
    return plotter
