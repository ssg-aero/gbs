"""Plotting with plotly: curves of the plane and their curvature, and in space curves, surfaces and
meshes of the BREP. Needs the package ``plotly``, never VTK nor pyvista: it works with the package
``gbs-base``. Former name: ``pygbs.plotlyplot``.

The functions of space come in pairs, named as their equivalents of ``pygbs.render.pyvista``:
``add_..._to_fig`` adds to a figure of yours, ``plot_...`` makes a figure and returns it, without
showing it (``figure.show()`` in a notebook, ``figure.write_html(path)`` for a page). Their axes
have the same scale (``aspectmode="data"``), so that a part does not look distorted.
"""
from pygbs.gbs import Curve2d, BSCurve2d, BSCurveRational2d, discretize_curve, norm, deviation_based_params

try:
    import plotly.graph_objects as go
except ImportError as _error:
    raise ImportError(
        "pygbs.render.plotly needs plotly: install the package plotly "
        "(conda install plotly, or pip install plotly)", name="plotly") from _error
from typing import Union, Sequence, Dict
from math import log, log10


def pts2d_to_xy(pts, proj_func=None):
    x = []
    y = []
    if proj_func is None:
        for pt in pts:
            x.append(pt[0])
            y.append(pt[1])
    else:
        pt = proj_func(pt)
        for pt in pts:
            x.append(pt[0])
            y.append(pt[1])
    return x, y


def xy_from_pt2d(pts):
    x = []
    y = []
    for pt in pts:
        x.append(pt[0])
        y.append(pt[1])
    return x, y


def xy_from_crv_eval(u, curve: Curve2d, use_log10=False, d=0):
    x = []
    y = []
    for u_ in u:
        pt = curve(u_, d)
        if use_log10:
            x.append(u_)
            cu = norm(pt)
            if cu > 0.:
                y.append(log10(cu))
        else:
            x.append(pt[0])
            y.append(pt[1])
    return x, y


def plot_curve_curvature(crv, width=800, height=600):
    u = deviation_based_params(crv)
    y = []
    for u_ in u:
        pt = crv(u_, 2)
        cu = norm(pt)
        if cu > 0.:
            y.append(log10(cu))

    fig = go.Figure()

    fig.add_trace(
        go.Scatter(
            x=u,
            y=y,
            mode='markers+lines',
        )
    )
    fig.update_layout(
        width=width,
        height=height,
        title={
            'text': "Curvature",
            'y': 0.9,
            'x': 0.5,
            'xanchor': 'center',
            'yanchor': 'top',
        },
    )

    fig.update_yaxes(type="log")

    return fig


def add_bs_curve_to_fig(curve: Curve2d, fig: go.Figure, name="", ctrl_pts_on=True, crv_pts_on=False, proj_func=None, dash=None):

    if isinstance(curve, BSCurve2d):
        poles = curve.poles()
        weights = [1.] * len(poles)
    elif isinstance(curve, BSCurveRational2d):
        poles = curve.polesProjected()
        weights = curve.weights()
    else:
       ctrl_pts_on = False 

    pts = discretize_curve(curve)

    x_pts, y_pts = pts2d_to_xy(pts, proj_func)

    if crv_pts_on:
        mode = 'lines+markers'
    else:
        mode = 'lines'

    fig.add_trace(
        go.Scatter(
            x = x_pts,
            y = y_pts,
            mode = mode,
            name = name,
            line = dict(dash=dash)
        )
    )

    if ctrl_pts_on:
        
        x_poles, y_poles = pts2d_to_xy(poles)

        size = [10 * w for w in weights]
        color = [5] * len(poles)

        fig.add_trace(
            go.Scatter(
                x = x_poles,
                y = y_poles,
                mode = 'lines+markers',
                line = dict(
                    color='grey',
                    dash='dash',
                ),
                marker = dict(
                    size=size,
                    color=color,
                ),
                name = f"{name}_poles",
            )
        )


def plot_bs_curve_2d(
    curves: Union[Curve2d, Sequence[Curve2d], Dict[str, Curve2d]],
    width=800,
    height=600,
    ctrl_pts_on=True,
    crv_pts_on=False,
    showlegend=False,
    proj_func=None,
):
    """Plot 2D curve with plotly.

    Parameters:
    -----------
    curves (Curve2d | sequence[Curve2d] | dict[str, Curve2d]):
        GBS curve(s) to plot. If a dictionary is given, keys are used as curve names.
    width (int, optional):
        Width of the figure (default: 800).
    height (int, optional):
        Height of the figure (default: 600).
    ctrl_pts_on (bool, optional):
        If `True` (default), control points are shown.
    crv_pts_on (bool, optional):
        Should curve points be shown? Default: `False`.
    showlegend (bool, optional):
        Should legend be shown? Default: `False`.
    proj_func (callable, optional):
        Projection function. Default: `None`.
    
    Returns:
    --------
    `plotly.graph_objects.Figure` object
    """
    fig = go.Figure()

    options = dict(ctrl_pts_on=ctrl_pts_on, crv_pts_on=crv_pts_on, proj_func=proj_func)

    def add_curve(curve: Curve2d, name="") -> None:
        add_bs_curve_to_fig(curve, fig, name, **options)

    if isinstance(curves, dict):
        for name, curve in curves.items():
            add_curve(curve, name)

    elif isinstance(curves, Sequence):
        for curve in curves:
            add_curve(curve)

    else:
        add_curve(curves)

    fig.update_yaxes(
        scaleanchor="x",
        scaleratio=1.0,
    )
    fig.update_layout(
        width=width,
        height=height,
        showlegend=showlegend,
    )
    return fig


# ---------------------------------------------------------------- space (3D)
import numbers as _numbers

import numpy as _np
import pygbs.gbs as _gbs
from pygbs.render import surface_grid as _surface_grid

_CURVE_COLOR = "tomato"
_SURFACE_COLOR = "#33a1c9"


def _as_list(objects):
    # one object or several (a list, a tuple): always a list
    return list(objects) if isinstance(objects, (list, tuple)) else [objects]


def _styles(n, col_lst, def_col, names, what):
    col_lst = list(col_lst or [])
    names = list(names or [])
    if len(col_lst) > n or len(names) > n:
        raise ValueError(f"{what}: more colors ({len(col_lst)}) or names ({len(names)}) than objects ({n})")
    return col_lst + [def_col] * (n - len(col_lst)), names + [None] * (n - len(names))


def _in_space(points):
    p = _np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] not in (2, 3):
        raise ValueError(f"points of the plane or of space expected, not an array of shape {p.shape}")
    return p if p.shape[1] == 3 else _np.column_stack([p, _np.zeros(len(p))])


def _equal_axes(fig):
    # the same scale on the three axes, unless the figure already says otherwise
    if fig.layout.scene.aspectmode is None:
        fig.update_layout(scene_aspectmode="data")


def _figure_3d(width, height, showlegend):
    fig = go.Figure()
    fig.update_layout(width=width, height=height, showlegend=showlegend, scene_aspectmode="data")
    return fig


def _check_opacity(opacity, what):
    if not isinstance(opacity, _numbers.Real) or not 0.0 <= opacity <= 1.0:
        raise ValueError(f"{what}: opacity must be a number in [0, 1], not {opacity!r}")


def curve_points(crv):
    """The points where a curve of the plane or of space is drawn: at the parameters of
    ``deviation_based_params`` (denser where it turns), as ``pygbs.render.pyvista``, in space
    (``z = 0`` for a curve of the plane). An array of shape ``(n, 3)``."""
    if not isinstance(crv, (_gbs.Curve2d, _gbs.Curve3d)):
        raise TypeError(f"a curve of gbs of dimension 2 or 3 is expected (Curve2d, Curve3d), not {type(crv).__name__}")
    u = deviation_based_params(crv)
    return _in_space([crv(u_) for u_ in u])


def add_curves_to_fig(crv_lst, fig: go.Figure, col_lst=None, def_col=_CURVE_COLOR, line_width=4.0,
                      names=None, opacity=1.0) -> go.Figure:
    """Adds curves of the plane or of space (any curve of gbs) to a figure, as ``Scatter3d`` lines.

    Args:
        crv_lst: a curve, or a list of curves.
        fig: the figure to add to.
        col_lst: a color per curve, the first ones; ``def_col`` for the others.
        line_width: the width of the lines, in pixels.
        names: a name per curve, shown in the legend; a curve without a name has no entry.
        opacity: from 0 (invisible) to 1 (opaque).
    Returns:
        the figure.
    """
    crv_lst = _as_list(crv_lst)
    _check_opacity(opacity, "add_curves_to_fig")
    colors, names = _styles(len(crv_lst), col_lst, def_col, names, "add_curves_to_fig")
    for crv, color, name in zip(crv_lst, colors, names):
        p = curve_points(crv)
        fig.add_trace(go.Scatter3d(x=p[:, 0], y=p[:, 1], z=p[:, 2], mode="lines",
                                   line=dict(color=color, width=line_width), opacity=opacity,
                                   name=name, showlegend=name is not None))
    _equal_axes(fig)
    return fig


def plot_curves(crv_lst, col_lst=None, def_col=_CURVE_COLOR, line_width=4.0, names=None, opacity=1.0,
                width=800, height=600, showlegend=None) -> go.Figure:
    """A figure of curves of the plane or of space (see ``add_curves_to_fig``), the axes at the same
    scale; returned, not shown. ``showlegend``: by default, when a curve has a name."""
    fig = _figure_3d(width, height, bool(names) if showlegend is None else showlegend)
    return add_curves_to_fig(crv_lst, fig, col_lst, def_col, line_width, names, opacity)


def add_bscurve_control_polygon(crv, fig: go.Figure, color="grey", point_size=6, name=None) -> go.Figure:
    """Adds the control polygon of a B-spline of the plane or of space and its poles (projected,
    for a rational one) to a figure. Returns the figure."""
    if isinstance(crv, (_gbs.BSCurve2d, _gbs.BSCurve3d)):
        poles = crv.poles()
    elif isinstance(crv, (_gbs.BSCurveRational2d, _gbs.BSCurveRational3d)):
        poles = crv.polesProjected()
    else:
        raise TypeError(f"a B-spline curve of gbs of dimension 2 or 3 is expected, not {type(crv).__name__}")
    p = _in_space(poles)
    fig.add_trace(go.Scatter3d(x=p[:, 0], y=p[:, 1], z=p[:, 2], mode="lines+markers",
                               line=dict(color=color, dash="dash"), marker=dict(color=color, size=point_size),
                               name=name, showlegend=name is not None))
    _equal_axes(fig)
    return fig


def add_points(points, fig: go.Figure, color="black", point_size=4, name=None) -> go.Figure:
    """Adds points of the plane or of space (a sequence of coordinates) to a figure. Returns the
    figure."""
    p = _in_space(points)
    fig.add_trace(go.Scatter3d(x=p[:, 0], y=p[:, 1], z=p[:, 2], mode="markers",
                               marker=dict(color=color, size=point_size), name=name, showlegend=name is not None))
    _equal_axes(fig)
    return fig


def add_surfaces_to_fig(srf_lst, fig: go.Figure, col_lst=None, def_col=_SURFACE_COLOR, nu=30, nv=30,
                        opacity=1.0, names=None) -> go.Figure:
    """Adds surfaces (any surface of gbs, B-spline or not, of space or of the plane) to a figure,
    as ``Surface`` traces of one color each, on the grid of ``pygbs.render.surface_grid``: nu x nv
    points over the bounds of the domain.

    Args:
        srf_lst: a surface, or a list of surfaces.
        fig: the figure to add to.
        col_lst: a color per surface, the first ones; ``def_col`` for the others.
        nu, nv: the number of points of the grid along u and v (2 at least).
        opacity: from 0 (invisible) to 1 (opaque).
        names: a name per surface, shown in the legend; a surface without a name has no entry.
    Returns:
        the figure.

    plotly computes the shading from the grid: it cannot take the normals of gbs.
    """
    srf_lst = _as_list(srf_lst)
    _check_opacity(opacity, "add_surfaces_to_fig")
    colors, names = _styles(len(srf_lst), col_lst, def_col, names, "add_surfaces_to_fig")
    for srf, color, name in zip(srf_lst, colors, names):
        points, _, _ = _surface_grid(srf, nu, nv)
        grid = points.reshape(nv, nu, 3)
        fig.add_trace(go.Surface(x=grid[:, :, 0], y=grid[:, :, 1], z=grid[:, :, 2],
                                 surfacecolor=_np.zeros((nv, nu)), colorscale=[[0.0, color], [1.0, color]],
                                 cmin=0.0, cmax=1.0, showscale=False, opacity=opacity,
                                 name=name, showlegend=name is not None))
    _equal_axes(fig)
    return fig


def plot_surfaces(srf_lst, col_lst=None, def_col=_SURFACE_COLOR, nu=30, nv=30, opacity=1.0, names=None,
                  width=800, height=600, showlegend=None) -> go.Figure:
    """A figure of surfaces (see ``add_surfaces_to_fig``), the axes at the same scale; returned, not
    shown. ``showlegend``: by default, when a surface has a name."""
    fig = _figure_3d(width, height, bool(names) if showlegend is None else showlegend)
    return add_surfaces_to_fig(srf_lst, fig, col_lst, def_col, nu, nv, opacity, names)


def mesh_arrays(mesh, split_faces=True):
    """The points and the triangles of a mesh of the BREP (``gbs.brep.mesh``) as plotly draws it:
    ``(points, triangles)``, arrays of shapes ``(n, 3)`` and ``(t, 3)``.

    plotly takes no normals: it computes them at each point from the triangles around it. With
    ``split_faces`` (the default), each face of the BREP gets its own points, so that the edges
    between faces stay sharp, as with the normals of gbs; the triangles are those of
    ``mesh.triangles``, in their order, their points ``mesh.vertices`` of the same coordinates.
    Without, the points are ``mesh.vertices`` and the triangles ``mesh.triangles``, and the edges
    between faces are smoothed."""
    if not isinstance(mesh, _gbs.brep.Mesh):
        raise TypeError(f"a mesh of the BREP (gbs.brep.mesh) is expected, not {type(mesh).__name__}")
    vertices = _np.asarray(mesh.vertices, dtype=float)
    triangles = _np.asarray(mesh.triangles, dtype=_np.int64)
    if not split_faces:
        return vertices, triangles
    points, faces = [], []
    offset = 0
    for face in mesh.faces:
        tri = triangles[face.first:face.first + face.count]
        used, local = _np.unique(tri, return_inverse=True)
        points.append(vertices[used])
        faces.append(local.reshape(-1, 3) + offset)
        offset += len(used)
    if not points:
        return _np.zeros((0, 3)), _np.zeros((0, 3), dtype=_np.int64)
    return _np.concatenate(points), _np.concatenate(faces)


def add_mesh_to_fig(mesh, fig: go.Figure, color=_SURFACE_COLOR, opacity=1.0, name=None, split_faces=True) -> go.Figure:
    """Adds a mesh of the BREP (``gbs.brep.mesh``) to a figure, as a ``Mesh3d`` (see ``mesh_arrays``
    for ``split_faces``). Returns the figure."""
    _check_opacity(opacity, "add_mesh_to_fig")
    points, triangles = mesh_arrays(mesh, split_faces)
    fig.add_trace(go.Mesh3d(x=points[:, 0], y=points[:, 1], z=points[:, 2],
                            i=triangles[:, 0], j=triangles[:, 1], k=triangles[:, 2],
                            color=color, opacity=opacity, flatshading=False,
                            name=name, showlegend=name is not None))
    _equal_axes(fig)
    return fig


def plot_mesh(mesh, color=_SURFACE_COLOR, opacity=1.0, name=None, split_faces=True,
              width=800, height=600, showlegend=None) -> go.Figure:
    """A figure of a mesh of the BREP, or of a list of meshes (see ``add_mesh_to_fig``; ``color``
    and ``name`` then for each, or a list of them), the axes at the same scale; returned, not
    shown."""
    meshes = _as_list(mesh)
    colors = color if isinstance(color, (list, tuple)) else [color] * len(meshes)
    names = name if isinstance(name, (list, tuple)) else [name] * len(meshes)
    if len(colors) != len(meshes) or len(names) != len(meshes):
        raise ValueError(f"plot_mesh: {len(meshes)} meshes, {len(colors)} colors and {len(names)} names")
    fig = _figure_3d(width, height, any(n is not None for n in names) if showlegend is None else showlegend)
    for m, c, n in zip(meshes, colors, names):
        add_mesh_to_fig(m, fig, c, opacity, n, split_faces)
    return fig
