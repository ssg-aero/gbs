"""The plots of space of pygbs.render.plotly and the grid of pygbs.render.surface_grid: the points
drawn are those gbs evaluates, the bounds of the domains included, a mesh of the BREP is drawn with
its own points and triangles, wrong inputs raise, and nothing loads VTK nor pyvista."""
import math

import numpy as np
import pytest

import pygbs.gbs as gbs
from pygbs.render import surface_grid

go = pytest.importorskip("plotly.graph_objects")
from pygbs.render import plotly as pp  # noqa: E402  (needs plotly)

brep = gbs.brep


def block(length=4.0, width=3.0, height=1.0, radius=0.4):
    """A block [0, length] x [0, width] x [0, height], its four vertical edges filleted: a solid of
    planes, cylinders and their seams, and its mesh."""
    m = brep.Model()
    corners = [[0.0, 0.0, 0.0], [length, 0.0, 0.0], [length, width, 0.0], [0.0, width, 0.0]]
    v = [brep.make_vertex(m, p) for p in corners]
    wire = brep.make_wire(m, [brep.make_edge(m, v[i], v[(i + 1) % 4]) for i in range(4)])
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-1.0, length + 1.0, -1.0, width + 1.0])
    solid = brep.explore_solids(m, brep.make_prism(m, brep.make_face(m, plane, wire), [0.0, 0.0, height]).shape)[0]
    vertical = []
    for e in brep.explore_edges(m, solid):
        a, b = m.vertex(m.edge(e).v1).pnt, m.vertex(m.edge(e).v2).pnt
        if a[0] == b[0] and a[1] == b[1]:
            vertical.append(e)
    part = brep.fillet(m, solid, vertical, radius)
    return m, part, brep.mesh(m, part, brep.MeshOptions(deflection=0.01))


def bspline_surface():
    poles = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.6], [2.0, 0.0, 0.0], [3.0, 0.0, 0.4],
             [0.0, 1.0, 0.5], [1.0, 1.0, 1.4], [2.0, 1.0, 0.5], [3.0, 1.0, 0.9],
             [0.0, 2.0, 0.0], [1.0, 2.0, 0.6], [2.0, 2.0, 0.0], [3.0, 2.0, 0.4]]
    return gbs.BSSurface3d(poles, [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 3, 2)


SURFACES = {
    "bspline": bspline_surface,
    "sphere": lambda: gbs.build_sphere(1.0),
    "cylinder": lambda: gbs.CylindricalSurface(1.0),
}


# ---------------------------------------------------------------- the grid
@pytest.mark.parametrize("name", sorted(SURFACES))
def test_surface_grid_points_are_gbs_evaluations(name):
    srf = SURFACES[name]()
    nu, nv = 7, 5
    points, normals, triangles = surface_grid(srf, nu, nv)
    assert points.shape == (nu * nv, 3) and normals.shape == (nu * nv, 3) and points.dtype == np.float64
    u0, u1, v0, v1 = srf.bounds()
    us, vs = np.linspace(u0, u1, nu), np.linspace(v0, v1, nv)
    expected = np.array([srf(u, v) for v in vs for u in us])           # u first
    assert np.allclose(points, expected, rtol=0.0, atol=1e-12)
    # the bounds of the domain are on the grid: its four corners
    for index, (u, v) in {0: (u0, v0), nu - 1: (u1, v0), nu * (nv - 1): (u0, v1), nu * nv - 1: (u1, v1)}.items():
        assert np.allclose(points[index], srf(u, v), rtol=0.0, atol=1e-12)
    assert np.allclose(np.linalg.norm(normals, axis=1), 1.0)
    # the normals of gbs: along the cross product of the derivatives where it does not vanish
    for index, (u, v) in enumerate((u, v) for v in vs for u in us):
        n = np.cross(srf(u, v, 1, 0), srf(u, v, 0, 1))
        if np.linalg.norm(n) > 1e-9:
            assert np.allclose(normals[index], n / np.linalg.norm(n), atol=1e-9), (index, normals[index], n)


def test_surface_grid_triangles():
    _, _, triangles = surface_grid(bspline_surface(), 4, 3)
    assert triangles.shape == (2 * 3 * 2, 3) and triangles.dtype == np.int64
    # two per cell, the cells u first, as the VTK actor of the rendering module
    assert triangles[:4].tolist() == [[0, 1, 5], [5, 4, 0], [1, 2, 6], [6, 5, 1]]
    assert triangles.min() == 0 and triangles.max() == 11


def test_surface_grid_of_the_plane():
    srf = gbs.BSSurface2d([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.2]], [0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0], 1, 1)
    points, normals, triangles = surface_grid(srf, 3, 2)
    assert np.array_equal(points[:, 2], np.zeros(6))
    assert np.allclose(points[:, :2], [srf(u, v) for v in (0.0, 1.0) for u in (0.0, 0.5, 1.0)])
    assert np.array_equal(normals, np.tile([0.0, 0.0, 1.0], (6, 1)))
    assert len(triangles) == 4


@pytest.mark.parametrize("args, error", [
    ((gbs.build_circle_arc(1.0, 0.0, 1.0),), TypeError),
    (("a surface",), TypeError),
    ((None, 3, 3), TypeError),
    ((bspline_surface(), 1, 3), ValueError),
    ((bspline_surface(), 3, 0), ValueError),
    ((bspline_surface(), 3.0, 3), TypeError),
    ((bspline_surface(), True, 3), TypeError),
])
def test_surface_grid_wrong_inputs(args, error):
    with pytest.raises(error):
        surface_grid(*args)


# ---------------------------------------------------------------- curves
def curves():
    return [gbs.build_circle_arc(1.0, 0.0, 2.0),
            gbs.EllipseCurve(1.0, 0.5, [[0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]),
            gbs.interpolate_cn([[0.0, 0.0, 0.9], [1.0, 1.0, 1.5], [2.0, 0.5, 1.1], [3.0, 2.0, 1.3]], 3,
                               gbs.KnotsCalcMode.CHORD_LENGTH),
            gbs.BSCurve2d([[0.0, 0.0], [1.0, 2.0], [3.0, 0.5]], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)]


def test_curves_points_are_gbs_evaluations():
    crvs = curves()
    fig = pp.plot_curves(crvs)
    assert len(fig.data) == len(crvs) and all(t.type == "scatter3d" for t in fig.data)
    for crv, trace in zip(crvs, fig.data):
        u = gbs.deviation_based_params(crv)
        expected = np.array([list(crv(x)) + [0.0] * (3 - len(crv(x))) for x in u])
        drawn = np.column_stack([trace.x, trace.y, trace.z])
        assert np.array_equal(drawn, expected)
        u0, u1 = crv.bounds()
        assert np.allclose(drawn[0][:len(crv(u0))], crv(u0)) and np.allclose(drawn[-1][:len(crv(u1))], crv(u1))
    assert np.array_equal(np.asarray(fig.data[3].z), np.zeros(len(fig.data[3].z)))   # of the plane: z = 0


def test_curves_styles_and_figure():
    crvs = curves()[:3]
    fig = pp.plot_curves(crvs, col_lst=["red"], def_col="#123456", line_width=6, names=["arc", "ellipse"],
                         opacity=0.7, width=500, height=400)
    assert [t.line.color for t in fig.data] == ["red", "#123456", "#123456"]
    assert [t.name for t in fig.data] == ["arc", "ellipse", None]
    assert [t.showlegend for t in fig.data] == [True, True, False]
    assert all(t.opacity == 0.7 and t.line.width == 6 for t in fig.data)
    assert fig.layout.scene.aspectmode == "data" and fig.layout.showlegend is True
    assert (fig.layout.width, fig.layout.height) == (500, 400)
    # added to a figure of one's own: the same figure, its own choice of axes kept
    mine = go.Figure(layout=dict(scene_aspectmode="cube"))
    assert pp.add_curves_to_fig(crvs[0], mine) is mine and len(mine.data) == 1
    assert mine.layout.scene.aspectmode == "cube"
    assert pp.add_curves_to_fig(crvs[0], go.Figure()).layout.scene.aspectmode == "data"


def test_control_polygon_and_points():
    crv = curves()[2]
    fig = pp.add_bscurve_control_polygon(crv, go.Figure())
    assert np.array_equal(np.column_stack([fig.data[0].x, fig.data[0].y, fig.data[0].z]), np.asarray(crv.poles()))
    pp.add_points([[0.0, 0.0], [1.0, 1.0]], fig, name="points")
    assert list(fig.data[1].z) == [0.0, 0.0] and fig.data[1].mode == "markers"


@pytest.mark.parametrize("call, error", [
    (lambda: pp.plot_curves([bspline_surface()]), TypeError),
    (lambda: pp.plot_curves(["a curve"]), TypeError),
    (lambda: pp.plot_curves(curves()[:1], col_lst=["red", "blue"]), ValueError),
    (lambda: pp.plot_curves(curves()[:1], names=["a", "b"]), ValueError),
    (lambda: pp.plot_curves(curves()[:1], opacity=1.5), ValueError),
    (lambda: pp.add_bscurve_control_polygon(gbs.EllipseCurve(1.0, 1.0, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]),
                                            go.Figure()), TypeError),
    (lambda: pp.add_points([[0.0, 0.0, 0.0, 0.0]], go.Figure()), ValueError),
])
def test_curves_wrong_inputs(call, error):
    with pytest.raises(error):
        call()


# ---------------------------------------------------------------- surfaces
def test_surfaces_are_the_grid():
    srfs = [SURFACES[n]() for n in sorted(SURFACES)]
    fig = pp.plot_surfaces(srfs, col_lst=["#ff0000"], nu=9, nv=6, opacity=0.5, names=["first"])
    assert len(fig.data) == 3 and all(t.type == "surface" for t in fig.data)
    for srf, trace in zip(srfs, fig.data):
        points, _, _ = surface_grid(srf, 9, 6)
        x, y, z = (np.asarray(a) for a in (trace.x, trace.y, trace.z))
        assert x.shape == (6, 9)
        assert np.array_equal(np.stack([x, y, z], axis=-1).reshape(-1, 3), points)
        assert trace.opacity == 0.5 and trace.showscale is False
    assert fig.data[0].colorscale[0][1] == "#ff0000" and fig.data[1].colorscale[0][1] == "#33a1c9"
    assert [t.name for t in fig.data] == ["first", None, None]
    assert fig.layout.scene.aspectmode == "data"


def test_surface_alone_and_of_the_plane():
    srf2 = gbs.BSSurface2d([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.2]], [0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0], 1, 1)
    fig = pp.add_surfaces_to_fig(srf2, go.Figure(), nu=3, nv=2)
    assert np.array_equal(np.asarray(fig.data[0].z), np.zeros((2, 3)))


@pytest.mark.parametrize("call, error", [
    (lambda: pp.plot_surfaces([gbs.build_circle_arc(1.0, 0.0, 1.0)]), TypeError),
    (lambda: pp.plot_surfaces([bspline_surface()], nu=1), ValueError),
    (lambda: pp.plot_surfaces([bspline_surface()], opacity=-0.1), ValueError),
])
def test_surfaces_wrong_inputs(call, error):
    with pytest.raises(error):
        call()


# ---------------------------------------------------------------- meshes of the BREP
def test_mesh_as_is():
    _, _, mesh = block()
    points, triangles = pp.mesh_arrays(mesh, split_faces=False)
    assert np.array_equal(points, mesh.vertices) and np.array_equal(triangles, mesh.triangles)
    fig = pp.plot_mesh(mesh, split_faces=False)
    t = fig.data[0]
    assert t.type == "mesh3d"
    assert np.array_equal(np.column_stack([t.x, t.y, t.z]), mesh.vertices)
    assert np.array_equal(np.column_stack([t.i, t.j, t.k]), mesh.triangles)


def test_mesh_split_by_face():
    _, _, mesh = block()
    points, triangles = pp.mesh_arrays(mesh)
    # the same triangles, in their order, at the same coordinates
    assert len(triangles) == len(mesh.triangles)
    assert np.array_equal(points[triangles], mesh.vertices[mesh.triangles])
    # each face its own points: no point shared between two faces
    owner = np.full(len(points), -1)
    for index, face in enumerate(mesh.faces):
        used = np.unique(triangles[face.first:face.first + face.count])
        assert (owner[used] == -1).all()
        owner[used] = index
    assert (owner >= 0).all() and len(points) > len(mesh.vertices)
    t = pp.plot_mesh(mesh, color="orange", opacity=0.8, name="block").data[0]
    assert np.array_equal(np.column_stack([t.x, t.y, t.z]), points)
    assert np.array_equal(np.column_stack([t.i, t.j, t.k]), triangles)
    assert (t.color, t.opacity, t.name, t.showlegend) == ("orange", 0.8, "block", True)


def test_several_objects_in_one_figure():
    m, part, mesh = block()
    fig = pp.plot_mesh([mesh, mesh], color=["orange", "grey"], name=["a", "b"])
    assert [t.color for t in fig.data] == ["orange", "grey"]
    pp.add_curves_to_fig(curves()[:2], fig)
    pp.add_surfaces_to_fig(bspline_surface(), fig, nu=4, nv=4)
    assert [t.type for t in fig.data] == ["mesh3d", "mesh3d", "scatter3d", "scatter3d", "surface"]
    assert fig.layout.scene.aspectmode == "data"
    # the axes at the same scale: the block is 4 x 3 x 1, as drawn
    x, y, z = (np.asarray(getattr(fig.data[0], a)) for a in "xyz")
    assert math.isclose(x.max() - x.min(), 4.0) and math.isclose(y.max() - y.min(), 3.0)
    assert math.isclose(z.max() - z.min(), 1.0)


@pytest.mark.parametrize("call, error", [
    (lambda: pp.plot_mesh("a mesh"), TypeError),
    (lambda: pp.mesh_arrays(bspline_surface()), TypeError),
    (lambda: pp.plot_mesh([block()[2]], color=["a", "b"]), ValueError),
    (lambda: pp.add_mesh_to_fig(block()[2], go.Figure(), opacity=2), ValueError),
])
def test_mesh_wrong_inputs(call, error):
    with pytest.raises(error):
        call()


# ---------------------------------------------------------------- without VTK
def test_no_vtk_loaded():
    # in a process of its own (conftest.py loads pyvista), VTK and pyvista refused: the plots of
    # space are made, and neither is imported
    import importlib.util
    import pathlib

    spec = importlib.util.spec_from_file_location("_no_render", pathlib.Path(__file__).with_name("test_no_render.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    run = module.run

    import inspect
    import textwrap

    run(inspect.getsource(block) + textwrap.dedent("""
        import pygbs.gbs as gbs
        from pygbs.render import plotly as pp
        brep = gbs.brep
        fig = pp.plot_surfaces([gbs.build_sphere(1.0), gbs.CylindricalSurface(1.0)])
        pp.add_curves_to_fig([gbs.build_circle_arc(1.0, 0.0, 2.0)], fig)
        pp.add_mesh_to_fig(block()[2], fig)
        assert len(fig.data) == 4
        loaded = [n for n in sys.modules if n.startswith(("vtkmodules", "pyvista", "pygbs._render"))]
        assert not loaded, loaded
        """), blocked=("vtkmodules", "pyvista", "pygbs._render"))
