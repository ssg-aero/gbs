"""Plotting with gbs: one module per plotting engine, each importing only its own.

* ``pygbs.render.plotly``: curves of the plane and of space, surfaces and meshes of the BREP,
  with plotly (needs the package ``plotly``, not VTK);
* ``pygbs.render.pyvista``: curves, surfaces and meshes with pyvista (needs pyvista, so VTK: the
  package ``gbs``);
* ``pygbs.render.vtk``: VTK actors and windows, the rendering functions of gbs (``plot_curves``,
  ``make_actor``... also given by ``pygbs.gbs``) and helpers (needs the package ``gbs``).

``import pygbs.render`` loads no engine and gives no plotting function: ``plot_curves`` exists for
each engine, with different signatures. Choose the engine by importing its module.
``surface_grid`` discretizes a surface with gbs alone, for any engine.

The package ``gbs-base`` has gbs without VTK: there, ``pygbs.render.vtk`` and
``pygbs.render.pyvista`` raise an ``ImportError`` that says what to install, and
``pygbs.render.plotly`` works once plotly is installed. The former modules ``pygbs.vtkplot``,
``pygbs.vistaplot`` and ``pygbs.plotlyplot`` are these modules under their former names.
"""

import importlib.util as _util

#: The rendering functions of the compiled module ``pygbs._render`` (VTK), given by
#: ``pygbs.render.vtk`` and, as before, by ``pygbs.gbs``.
VTK_NAMES = (
    "plot_curves",
    "plot_curves_2d",
    "plot_surfaces",
    "make_actor",
    "make_curve3d_actor",
    "make_surf3d_actor",
    "make_structuredgrid",
)

_NO_RENDER = (
    "the rendering module of gbs (pygbs._render, VTK) is not installed: the package gbs-base has "
    "gbs without VTK. Install the package gbs (and not gbs-base) for the VTK and pyvista plots, or "
    "plot with pygbs.render.plotly."
)

_BROKEN_RENDER = (
    "the rendering module of gbs (pygbs._render) is installed but cannot be loaded: the installation "
    "of gbs or of VTK is broken (reinstall the package gbs). Original error: {error}"
)


def _load_vtk():
    """The compiled module ``pygbs._render``, VTK loaded; else the ``ImportError`` that says why:
    the rendering module absent (gbs-base), or present but not loadable (a broken installation)."""
    try:
        spec = _util.find_spec("pygbs._render")
    except ModuleNotFoundError:  # a finder that refuses it (an environment that hides it)
        spec = None
    if spec is None:
        raise ImportError(_NO_RENDER, name="pygbs._render")
    try:
        import vtkmodules.vtkRenderingCore  # noqa: F401  (the Python side of VTK)
        import pygbs._render as render
    except ImportError as error:
        raise ImportError(_BROKEN_RENDER.format(error=error), name="pygbs._render") from error
    return render


def surface_grid(srf, nu=30, nv=30, normals=True):
    """Points, unit normals and triangles of a surface on a grid of ``nu`` x ``nv`` evenly spaced
    parameters over its bounds, with gbs alone: no plotting engine.

    The points come u first: point ``i + nu * j`` is at the i-th value of u and the j-th of v, the
    bounds of the domain included. Each cell of the grid gives two triangles,
    ``(k, k + 1, k + 1 + nu)`` and ``(k + 1 + nu, k + nu, k)``, as the VTK actor of the rendering
    module. The normals are those of gbs (``discretize_surface_with_normals``). A surface of the
    plane (``Surface2d``) gets ``z = 0`` and the normal ``(0, 0, 1)``.

    Returns ``(points, normals, triangles)``: arrays of shapes ``(nu * nv, 3)``, ``(nu * nv, 3)``
    (float64) and ``(2 * (nu - 1) * (nv - 1), 3)`` (int64). With ``normals=False``, the normals
    are not computed (None): a surface without a normal at a point of the grid is then drawn. Raises ``TypeError`` for what is not a
    surface of gbs of dimension 2 or 3, ``ValueError`` for ``nu`` or ``nv`` below 2.
    """
    import numbers

    import numpy as np
    import pygbs.gbs as gbs

    for name, n in (("nu", nu), ("nv", nv)):
        if not isinstance(n, numbers.Integral) or isinstance(n, bool):
            raise TypeError(f"surface_grid: {name} must be an integer, not {type(n).__name__}")
        if n < 2:
            raise ValueError(f"surface_grid: {name} must be at least 2 (the two bounds), not {n}")
    nu, nv = int(nu), int(nv)
    if isinstance(srf, gbs.Surface3d) and normals:
        points, normals = gbs.discretize_surface_with_normals(srf, nu, nv)
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        normals = np.asarray(normals, dtype=float).reshape(-1, 3)
    elif isinstance(srf, gbs.Surface3d):
        points = np.asarray(gbs.discretize_surface_unif(srf, nu, nv), dtype=float).reshape(-1, 3)
        normals = None
    elif isinstance(srf, gbs.Surface2d):
        flat = np.asarray(gbs.discretize_surface_unif(srf, nu, nv), dtype=float).reshape(-1, 2)
        points = np.column_stack([flat, np.zeros(len(flat))])
        normals = np.tile([0.0, 0.0, 1.0], (len(flat), 1)) if normals else None
    else:
        raise TypeError("surface_grid: a surface of gbs of dimension 2 or 3 is expected "
                        f"(Surface2d, Surface3d), not {type(srf).__name__}")
    k = (np.arange(nu - 1)[None, :] + nu * np.arange(nv - 1)[:, None]).ravel()
    first = np.column_stack([k, k + 1, k + 1 + nu])
    second = np.column_stack([k + 1 + nu, k + nu, k])
    triangles = np.stack([first, second], axis=1).reshape(-1, 3).astype(np.int64)
    return points, normals, triangles
