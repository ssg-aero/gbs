"""Shared helpers of the GBS examples: primitive solids of the native BREP, the cases of the
booleans, their meshes and their PyVista rendering.

The primitives are built with the BREP API itself (planar faces, prisms, revolutions), placed by
rigid placements; each face of a result gets its own color, so that the splits of the faces are
seen, and the edges of the BREP are drawn as lines: the sharp ones, not the seams where a periodic
surface closes on itself (they part no two surfaces) nor the degenerate edges of the poles.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
import pygbs.gbs as gbs

brep = gbs.brep
F, R = brep.Orientation.Forward, brep.Orientation.Reversed


# ---------------------------------------------------------------------------- primitives
def _axes(origin, z):
    """A direct frame at `origin` whose z axis is along `z`: (origin, x, y, z) as lists, x taken
    normal to z and to the first of the x and y axes that is not almost along z."""
    z = np.asarray(z, float)
    z = z / np.linalg.norm(z)
    a = np.array([1.0, 0.0, 0.0]) if abs(z[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    x = np.cross(a, z)
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    return list(map(float, origin)), list(x), list(y), list(z)


def _frame(origin, z):
    """A placement putting the z axis along `z`, at `origin`."""
    return brep.Placement.frame(*_axes(origin, z))


def _ax2(origin, z):
    """The same frame as [origin, z, x], the form of the elementary curves and surfaces."""
    o, x, _, z = _axes(origin, z)
    return [o, z, x]


def _placed(m, shape, origin, axis):
    return brep.copy_shape(m, shape, _frame(origin, axis))


def planar_face(m, points):
    """The planar face bounded by the polygon `points` (counter-clockwise around its normal)."""
    p = [np.asarray(q, float) for q in points]
    n = np.cross(p[1] - p[0], p[2] - p[0])
    n /= np.linalg.norm(n)
    x = (p[1] - p[0]) / np.linalg.norm(p[1] - p[0])
    size = 2.0 * max(np.linalg.norm(q - p[0]) for q in p)
    plane = gbs.Plane([list(p[0]), list(n), list(x)], [-size, size, -size, size])
    v = [brep.make_vertex(m, list(q)) for q in p]
    edges = [brep.make_edge(m, v[i], v[(i + 1) % len(v)]) for i in range(len(v))]
    return brep.make_face(m, plane, brep.make_wire_ordered(m, [(e, F) for e in edges]))


def circle(radius, ax, t1=0.0, t2=2 * math.pi, exact=True):
    """The arc of circle of `radius` in the frame `ax` = [center, normal, x direction], from the
    angle t1 to t2: exact (`EllipseCurve`, swept into exact cylinders, cones, spheres, tori) or
    its NURBS (swept into NURBS surfaces)."""
    if exact:
        return gbs.EllipseCurve(radius, radius, ax, t1, t2)
    return gbs.build_circle_arc(radius, t1, t2, ax)


def disk_face(m, radius, center=(0.0, 0.0, 0.0), normal=(0.0, 0.0, 1.0), exact=True):
    """The planar disk of `radius` at `center`, normal to `normal`."""
    ax = _ax2(center, normal)
    c = circle(radius, ax, exact=exact)
    v = brep.make_vertex(m, list(np.asarray(c.value(0.0))))
    e = brep.make_edge(m, c, 0.0, 2 * math.pi, v, v)
    plane = gbs.Plane(ax, [-2 * radius, 2 * radius, -2 * radius, 2 * radius])
    return brep.make_face(m, plane, brep.make_wire_ordered(m, [(e, F)]))


def solid_of(m, sweep):
    return brep.explore_solids(m, sweep.shape)[0]


def box(m, origin=(0.0, 0.0, 0.0), size=(1.0, 1.0, 1.0)):
    """The box [origin, origin + size]."""
    ox, oy, oz = origin
    dx, dy, dz = size
    f = planar_face(m, [[ox, oy, oz], [ox + dx, oy, oz], [ox + dx, oy + dy, oz], [ox, oy + dy, oz]])
    return solid_of(m, brep.make_prism(m, f, [0.0, 0.0, dz]))


def cylinder(m, radius, height, base=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0), exact=True):
    """The cylinder of `radius` and `height` from `base` along `axis`."""
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    f = disk_face(m, radius, base, axis, exact)
    return solid_of(m, brep.make_prism(m, f, list(axis * height)))


def _revolved(m, profile_xz, origin, axis):
    """The solid of revolution of the polygon `profile_xz` (in the (x, z) half plane) around z,
    then placed at `origin` with z along `axis`."""
    pts = [[x, 0.0, z] for x, z in profile_xz]
    f = planar_face(m, pts)
    s = solid_of(m, brep.make_revolution(m, f, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))
    return brep.explore_solids(m, _placed(m, s, origin, axis))[0]


def cone(m, radius, height, base=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0)):
    """The cone of base `radius`, apex at `height` along `axis`."""
    return _revolved(m, [(0.0, 0.0), (radius, 0.0), (0.0, height)], base, axis)


def sphere(m, radius, center=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0), exact=True):
    """The sphere of `radius` at `center`, its poles along `axis` (`exact`: a spherical surface,
    else its NURBS)."""
    # a half disk in the (x, z) plane: the diameter on the axis, the half circle
    ax = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]  # angle 0 at +z, pi / 2 at +x, pi at -z
    arc = circle(radius, ax, 0.0, math.pi, exact)
    top, bottom = brep.make_vertex(m, [0.0, 0.0, radius]), brep.make_vertex(m, [0.0, 0.0, -radius])
    e_arc = brep.make_edge(m, arc, 0.0, math.pi, top, bottom)
    e_axis = brep.make_edge(m, bottom, top)
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]], [-2 * radius, 2 * radius, -2 * radius, 2 * radius])
    f = brep.make_face(m, plane, brep.make_wire_ordered(m, [(e_arc, F), (e_axis, F)]))
    s = solid_of(m, brep.make_revolution(m, f, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))
    return brep.explore_solids(m, _placed(m, s, center, axis))[0]


def torus(m, major, minor, center=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0), exact=True):
    """The torus of radii `major` and `minor` at `center` around `axis`."""
    f = disk_face(m, minor, (major, 0.0, 0.0), (0.0, 1.0, 0.0), exact)
    s = solid_of(m, brep.make_revolution(m, f, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))
    return brep.explore_solids(m, _placed(m, s, center, axis))[0]


# ---------------------------------------------------------------------------- boolean cases
@dataclass
class Case:
    """Two operands built in a model, and what is known of the results."""

    name: str
    title: str
    build: Callable  # (model) -> (a, b)
    note: str = ""


def _box_cylinder(m):
    return box(m, (0, 0, 0), (2, 3, 4)), cylinder(m, 0.8, 6, (1, 1.5, -1))


def _box_sphere(m):
    return box(m, (0, 0, 0), (2, 3, 4)), sphere(m, 1.5, (2, 3, 4), (1, 1, 1))


def _crossed_cylinders(m):
    return cylinder(m, 1.0, 6, (0, 0, -3)), cylinder(m, 0.6, 6, (-3, 0, 0), (1, 0, 0))


def _steinmetz(m):
    return cylinder(m, 1.0, 6, (0, 0, -3)), cylinder(m, 1.0, 6, (-3, 0, 0), (1, 0, 0))


def _boxes(m):
    return box(m, (0, 0, 0), (2, 3, 4)), box(m, (1, 1, 1), (2, 3, 4))


def _coplanar_boxes(m):
    return box(m, (0, 0, 0), (2, 3, 4)), box(m, (1, 1, 0), (2, 3, 4))


def _stacked_boxes(m):
    return box(m, (0, 0, 0), (2, 3, 4)), box(m, (1, 0, 4), (2, 3, 4))


def _coaxial_cylinders(m):
    return cylinder(m, 1.0, 2.0), cylinder(m, 1.0, 2.0, (0, 0, 1))


def _sphere_touching(m):
    return box(m, (0, 0, 0), (2, 3, 4)), sphere(m, 1.5, (1, 1.5, 5.5), (1, 1, 1))


def _cylinder_lying(m):
    return box(m, (0, 0, 0), (2, 3, 4)), cylinder(m, 1.0, 5, (1, -1, 5), (0, 1, 0))


def _cone_through_apex(m):
    return box(m, (-2, -2, 1), (4, 4, 4)), cone(m, 1.5, 2.0)


def _torus_box(m):
    return box(m, (-1, -5, -2), (2, 10, 4)), torus(m, 3.0, 1.0)


def _nurbs_sphere_touching(m):
    return box(m, (0, 0, 0), (2, 3, 4)), sphere(m, 1.5, (1, 1.5, 5.5), (1, 1, 1), exact=False)


def _sphere_cylinder(m):
    return cylinder(m, 1.0, 4, (0, 0, -2)), sphere(m, 1.2, (1.0, 0, 0), (0, 1, 0))


CASES = [
    Case("boxes", "Two boxes", _boxes),
    Case("box_cylinder", "Box and cylinder", _box_cylinder),
    Case("box_sphere", "Box and sphere at its corner", _box_sphere),
    Case("crossed_cylinders", "Crossed cylinders", _crossed_cylinders),
    Case("steinmetz", "Equal crossed cylinders (branch points)", _steinmetz),
    Case("coplanar_boxes", "Coplanar boxes", _coplanar_boxes, "coincident faces"),
    Case("stacked_boxes", "Stacked boxes", _stacked_boxes, "coincident faces"),
    Case("coaxial_cylinders", "Coaxial cylinders", _coaxial_cylinders, "coincident cylinders"),
    Case("sphere_touching", "Sphere touching a box", _sphere_touching, "contact at a point"),
    Case("cylinder_lying", "Cylinder lying on a box", _cylinder_lying, "contact along a line"),
    Case("cone_apex", "Cone cut through its apex", _cone_through_apex, "apex on a face"),
    Case("torus_box", "Torus and box", _torus_box),
    Case("sphere_cylinder", "Sphere centred on a cylinder", _sphere_cylinder, "poles on the section"),
    Case("nurbs_sphere_touching", "NURBS sphere touching a box", _nurbs_sphere_touching,
         "contact at a point on a B-spline surface"),
]

OPERATIONS = {"fuse": brep.fuse, "cut": brep.cut, "common": brep.common}


# ---------------------------------------------------------------------------- sweeps
@dataclass
class SweepCase:
    """A profile swept along a path (`make_pipe`): `build(m)` returns (the swept shape, the path)."""

    name: str
    title: str
    build: Callable
    note: str = ""


def _path(m, edges):
    return brep.make_wire_ordered(m, [(e, F) for e in edges])


def _elbow(m):
    """A disk along a segment, a quarter of circle and a segment: two cylinders and a torus."""
    e1 = brep.make_edge(m, [0.0, 0.0, 0.0], [0.0, 0.0, 3.0])
    arc = gbs.EllipseCurve(2.0, 2.0, [[2.0, 0.0, 3.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]], 0.0, math.pi / 2)
    e2 = brep.make_edge(m, arc)
    e3 = brep.make_edge(m, list(arc.value(math.pi / 2)), [6.0, 0.0, 5.0])
    path = _path(m, [e1, e2, e3])
    return solid_of(m, brep.make_pipe(m, disk_face(m, 0.5), path)), path


def _helix(m, turns=2.0, radius=2.0, pitch=1.5, n=96):
    """A helix along z from (radius, 0, 0), as an interpolating B-spline."""
    pts = []
    for i in range(n + 1):
        t = 2 * math.pi * turns * i / n
        pts.append([radius * math.cos(t), radius * math.sin(t), pitch * t / (2 * math.pi)])
    return brep.make_edge(m, gbs.interpolate_cn(pts, 3, gbs.KnotsCalcMode.CHORD_LENGTH))


def _square_on_helix(m, frame):
    """A square 0.4 x 0.4 normal to the helix at its start, carried by `frame`."""
    path = _helix(m)
    t = np.array([0.0, 2.0, 1.5 / (2 * math.pi)])  # tangent at the start
    t /= np.linalg.norm(t)
    x = np.array([1.0, 0.0, 0.0])
    y = np.cross(t, x)
    c = np.array([2.0, 0.0, 0.0])
    sq = planar_face(m, [c - 0.2 * x - 0.2 * y, c + 0.2 * x - 0.2 * y, c + 0.2 * x + 0.2 * y, c - 0.2 * x + 0.2 * y])
    o = brep.PipeOptions(frame=frame, binormal=[0.0, 0.0, 1.0])
    return solid_of(m, brep.make_pipe(m, sq, path, o)), path


def _stadium(m):
    """A disk around a stadium (two half circles joined by segments): closed, no caps."""
    right = gbs.EllipseCurve(3.0, 3.0, [[4.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]], 0.0, math.pi)
    left = gbs.EllipseCurve(3.0, 3.0, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]], 0.0, math.pi)
    v = [brep.make_vertex(m, p) for p in ([4.0, -3.0, 0.0], [4.0, 3.0, 0.0], [0.0, 3.0, 0.0], [0.0, -3.0, 0.0])]
    edges = [brep.make_edge(m, right, 0.0, math.pi, v[0], v[1]), brep.make_edge(m, v[1], v[2]),
             brep.make_edge(m, left, 0.0, math.pi, v[2], v[3]), brep.make_edge(m, v[3], v[0])]
    path = _path(m, edges)
    return solid_of(m, brep.make_pipe(m, disk_face(m, 0.5, (4.0, -3.0, 0.0), (1.0, 0.0, 0.0)), path)), path


SWEEPS = [
    SweepCase("pipe_elbow", "Disk along an elbow", _elbow, "exact cylinders and torus"),
    SweepCase("pipe_helix", "Square along a helix, rotation-minimizing frame",
              lambda m: _square_on_helix(m, brep.PipeFrame.RotationMinimizing), "B-spline faces within approx_tol"),
    SweepCase("pipe_helix_binormal", "Square along a helix, binormal along z",
              lambda m: _square_on_helix(m, brep.PipeFrame.FixedBinormal), "the square stays level"),
    SweepCase("pipe_stadium", "Disk around a closed path", _stadium, "no caps"),
]


# ---------------------------------------------------------------------------- offset solids, thick solids
@dataclass
class ThickCase:
    """A solid offset (`offset_solid`) or hollowed out (`make_thick`): `build(m)` returns (the
    result, the solid it comes from, the exact volume of the result or None)."""

    name: str
    title: str
    build: Callable
    note: str = ""


def _top_face(m, solid):
    """The face of `solid` highest along z (all its points at the top)."""
    faces = brep.explore_faces(m, solid)
    return max(faces, key=lambda f: brep.mesh(m, f).vertices[:, 2].min())


def _stadium_slab(m, L=3.0, R=1.0, H=0.8):
    """A slab of height H on a stadium: planes and half cylinders tangent along vertical edges."""
    v = [brep.make_vertex(m, p) for p in ([0.0, -R, 0.0], [L, -R, 0.0], [L, R, 0.0], [0.0, R, 0.0])]
    right = gbs.EllipseCurve(R, R, [[L, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], -math.pi / 2, math.pi / 2)
    left = gbs.EllipseCurve(R, R, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], math.pi / 2, 3 * math.pi / 2)
    edges = [brep.make_edge(m, v[0], v[1]), brep.make_edge(m, right, -math.pi / 2, math.pi / 2, v[1], v[2]),
             brep.make_edge(m, v[2], v[3]), brep.make_edge(m, left, math.pi / 2, 3 * math.pi / 2, v[3], v[0])]
    f = brep.make_face(m, gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-10.0, 10.0, -10.0, 10.0]), brep.make_wire(m, edges))
    return solid_of(m, brep.make_prism(m, f, [0.0, 0.0, H]))


def _offset_box(m):
    s = box(m, size=(2.0, 1.5, 1.0))
    return brep.offset_solid(m, s, 0.25), s, 2.5 * 2.0 * 1.5


def _offset_slab(m):
    s = _stadium_slab(m)
    d = 0.2
    return brep.offset_solid(m, s, d), s, (2 * (1.0 + d) * 3.0 + math.pi * (1.0 + d) ** 2) * (0.8 + 2 * d)


def _offset_helix(m):
    s, _ = _square_on_helix(m, brep.PipeFrame.RotationMinimizing)
    return brep.offset_solid(m, s, 0.05), s, None


def _thick_box(m):
    s = box(m, size=(2.0, 1.5, 1.0))
    return brep.make_thick(m, s, [_top_face(m, s)], 0.1), s, 3.0 - 1.8 * 1.3 * 0.9


def _thick_cup(m):
    s = cylinder(m, 1.0, 2.0)
    return brep.make_thick(m, s, [_top_face(m, s)], 0.1), s, math.pi * (2.0 - 0.81 * 1.9)


THICK = [
    ThickCase("offset_box", "Box offset by 0.25", _offset_box, "planes moved, edges and corners where they meet"),
    ThickCase("offset_slab", "Rounded slab offset by 0.2", _offset_slab, "tangent edges between planes and half cylinders"),
    ThickCase("offset_helix", "Square swept along a helix, offset by 0.05", _offset_helix,
              "sharp edges between offset B-spline surfaces, by marching"),
    ThickCase("thick_box", "Box hollowed out to 0.1, open at its top", _thick_box, "make_thick"),
    ThickCase("thick_cup", "Cup: a cylinder hollowed out to 0.1, open at its top", _thick_cup, "make_thick"),
]


# ---------------------------------------------------------------------------- fillets and chamfers: geometry
@dataclass
class BlendCase:
    """Blends along edges of a solid, their geometry only (`fillet_geometry`, `chamfer_geometry`):
    `build(m)` returns the solid and its blends (`EdgeBlend`), continued past the vertices of
    their edges for the cut by the faces at their ends."""

    name: str
    title: str
    build: Callable
    note: str = ""


def edge_near(m, shape, point):
    """The edge of `shape` passing nearest `point` (17 points along each)."""
    p = np.asarray(point, float)
    best, gap = None, math.inf
    for e in brep.explore_edges(m, shape):
        ed = m.edge(e)
        if ed.degenerate or ed.curve is None:
            continue
        for k in range(17):
            d = np.linalg.norm(np.asarray(ed.curve.value(ed.u1 + (ed.u2 - ed.u1) * k / 16)) - p)
            if d < gap:
                best, gap = e, d
    return best


def face_where(m, shape, keep):
    """The face of `shape` whose vertices all satisfy `keep` (a predicate on their points)."""
    return next(f for f in brep.explore_faces(m, shape) if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))


def _l_block(m):
    """An L-shaped prism: convex edges outside, a concave one in the inner corner."""
    f = planar_face(m, [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 2.0, 0.0]])
    s = solid_of(m, brep.make_prism(m, f, [0.0, 0.0, 1.0]))
    return s, [brep.fillet_geometry(m, s, edge_near(m, s, (2.0, 0.5, 1.0)), 0.3),
               brep.fillet_geometry(m, s, edge_near(m, s, (1.0, 1.0, 0.5)), 0.25),
               brep.chamfer_geometry(m, s, edge_near(m, s, (0.5, 2.0, 1.0)), face_where(m, s, lambda p: abs(p[2] - 1.0) < 1e-9), 0.2, 0.3)]


def _cylinder_blends(m):
    """The top edge of a cylinder filleted (a torus), its bottom edge chamfered (a cone)."""
    s = cylinder(m, 1.0, 1.5)
    a = (math.cos(1.0), math.sin(1.0))
    return s, [brep.fillet_geometry(m, s, edge_near(m, s, (a[0], a[1], 1.5)), 0.25),
               brep.chamfer_geometry(m, s, edge_near(m, s, (a[0], a[1], 0.0)), face_where(m, s, lambda p: abs(p[2]) < 1e-9), 0.2, 0.15)]


def _crossed_blend(m):
    """A cylinder standing on a lying one: the saddle where they meet, concave."""
    lying = cylinder(m, 1.0, 4.0, (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0))
    s = brep.explore_solids(m, brep.fuse(m, lying, cylinder(m, 0.4, 1.5)).shape)[0]
    a = 0.4 * math.cos(1.0), 0.4 * math.sin(1.0)
    return s, [brep.fillet_geometry(m, s, edge_near(m, s, (a[0], a[1], math.sqrt(1.0 - a[1] ** 2))), 0.15)]


def _bump_blends(m):
    """The prism of a B-spline bump: its top edge filleted, its bottom edge chamfered."""
    bump = gbs.interpolate_cn([[0.0, 0.0, 0.0], [0.5, -0.3, 0.0], [1.0, 0.2, 0.0], [1.5, -0.1, 0.0], [2.0, 0.0, 0.0]], 3,
                              gbs.KnotsCalcMode.CHORD_LENGTH)
    a, b = bump.bounds()
    v = [brep.make_vertex(m, p) for p in ([0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0])]
    edges = [brep.make_edge(m, bump, a, b, v[0], v[1]), brep.make_edge(m, v[1], v[2]), brep.make_edge(m, v[2], v[3]),
             brep.make_edge(m, v[3], v[0])]
    f = brep.make_face(m, gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-10.0, 10.0, -10.0, 10.0]), brep.make_wire(m, edges))
    s = solid_of(m, brep.make_prism(m, f, [0.0, 0.0, 0.8]))
    mid = np.asarray(bump.value((a + b) / 2))
    return s, [brep.fillet_geometry(m, s, edge_near(m, s, mid + [0.0, 0.0, 0.8]), 0.1),
               brep.chamfer_geometry(m, s, edge_near(m, s, mid), face_where(m, s, lambda p: abs(p[2]) < 1e-9), 0.08, 0.05)]


BLENDS = [
    BlendCase("blend_l_block", "Fillets and a chamfer on an L-shaped block", _l_block,
              "two planes: a cylinder around the centre line (convex, then concave), a plane"),
    BlendCase("blend_cylinder", "Fillet and chamfer of the edges of a cylinder", _cylinder_blends,
              "a plane and a cylinder: a torus around a circular centre line, a cone"),
    BlendCase("blend_crossed", "Fillet where two cylinders cross", _crossed_blend,
              "a marched centre line, arcs of circle skinned into a rational B-spline"),
    BlendCase("blend_bump", "Fillet and chamfer along a B-spline face", _bump_blends,
              "a plane and a B-spline face: approximated within approx_tol"),
]


# ---------------------------------------------------------------------------- fillets and chamfers: solids
@dataclass
class FilletCase:
    """Edges of a solid filleted or chamfered (`fillet`, `chamfer`): `build(m)` returns (the
    result, the solid it comes from, the exact volume of the result or None)."""

    name: str
    title: str
    build: Callable
    note: str = ""
    camera: list | None = None  # PyVista camera position; isometric when None


def _corner(r):
    """The area of the corner a fillet of radius r takes off a right angle, and its centroid from the corner along each side."""
    a = (1.0 - math.pi / 4.0) * r * r
    return a, (r ** 3 / 2.0 - (math.pi * r * r / 4.0) * (r - 4.0 * r / (3.0 * math.pi))) / a


def _fillet_l_block(m):
    f = planar_face(m, [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 2.0, 0.0]])
    s = solid_of(m, brep.make_prism(m, f, [0.0, 0.0, 1.0]))
    a3, a25 = _corner(0.3)[0], _corner(0.25)[0]
    r = brep.fillet(m, s, [edge_near(m, s, p) for p in ((2.0, 0.5, 1.0), (0.5, 2.0, 1.0))], 0.3)
    return brep.fillet(m, r, [edge_near(m, r, (1.0, 1.0, 0.5))], 0.25), s, 3.0 - 2.0 * a3 + a25


def _fillet_cylinder(m):
    s = cylinder(m, 1.0, 1.5)
    a = (math.cos(1.0), math.sin(1.0))
    r = brep.fillet(m, s, [edge_near(m, s, (a[0], a[1], 1.5))], 0.25)
    c = brep.chamfer(m, r, [edge_near(m, r, (a[0], a[1], 0.0))], 0.2)
    ar, x = _corner(0.25)
    return c, s, math.pi * 1.5 - 2.0 * math.pi * (1.0 - x) * ar - 2.0 * math.pi * (1.0 - 0.2 / 3.0) * 0.02


def _fillet_boss(m):
    plate = box(m, (-2.0, -2.0, -1.0), (4.0, 4.0, 1.0))
    s = brep.explore_solids(m, brep.fuse(m, plate, cylinder(m, 0.5, 1.0)).shape)[0]
    a = 0.5 * math.cos(1.0), 0.5 * math.sin(1.0)
    ar, x = _corner(0.15)
    v = 16.0 + math.pi * 0.25 + 2.0 * math.pi * (0.5 + x) * ar - 2.0 * math.pi * (0.5 - x) * ar
    return brep.fillet(m, s, [edge_near(m, s, (a[0], a[1], 0.0)), edge_near(m, s, (a[0], a[1], 1.0))], 0.15), s, v


def _fillet_slab(m):
    L, R, H, r = 3.0, 1.0, 0.8, 0.2
    s = _stadium_slab(m, L, R, H)
    rim = [edge_near(m, s, p) for p in ((1.5, -R, H), (L + R, 0.0, H), (1.5, R, H), (-R, 0.0, H))]
    ar, x = _corner(r)
    return brep.fillet(m, s, rim, r), s, (2.0 * R * L + math.pi * R * R) * H - ar * (2.0 * L + 2.0 * math.pi * (R - x))


def _fillet_crossed(m):
    lying = cylinder(m, 1.0, 4.0, (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0))
    s = brep.explore_solids(m, brep.fuse(m, lying, cylinder(m, 0.4, 1.5)).shape)[0]
    a = 0.4 * math.cos(1.0), 0.4 * math.sin(1.0)
    return brep.fillet(m, s, [edge_near(m, s, (a[0], a[1], math.sqrt(1.0 - a[1] ** 2)))], 0.15), s, None


def _fillet_tee(m):
    lying = cylinder(m, 1.0, 4.0, (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0))
    s = brep.explore_solids(m, brep.fuse(m, lying, cylinder(m, 1.0, 2.0)).shape)[0]
    # the half ellipse x = z where the cylinders meet (its edges, cut at the seam of the standing one)
    half = []
    for e in brep.explore_edges(m, s):
        ed = m.edge(e)
        if ed.degenerate or ed.curve is None:
            continue
        p = ed.curve.value((ed.u1 + ed.u2) / 2)
        if abs(math.hypot(p[0], p[1]) - 1.0) < 1e-6 and abs(math.hypot(p[1], p[2]) - 1.0) < 1e-6 and p[0] > 0.0:
            half.append(e)
    return brep.fillet(m, s, half, 0.15), s, None


def _fillet_box_corner(m):
    r = 0.25
    s = box(m)
    edges = [edge_near(m, s, p) for p in ((0.5, 1.0, 1.0), (1.0, 0.5, 1.0), (1.0, 1.0, 0.5))]
    a, _ = _corner(r)
    return brep.fillet(m, s, edges, r), s, 1.0 - 3.0 * a * (1.0 - r) - r ** 3 * (1.0 - math.pi / 6.0)


def _fillet_rounded_box(m):
    a, b, c, r = 2.0, 1.5, 1.0, 0.2
    s = box(m, size=(a, b, c))
    A, B, C = a - 2 * r, b - 2 * r, c - 2 * r
    v = A * B * C + 2 * r * (A * B + B * C + A * C) + math.pi * r * r * (A + B + C) + 4.0 / 3.0 * math.pi * r ** 3
    return brep.fillet(m, s, brep.explore_edges(m, s), r), s, v


# ---------------------------------------------------------------------------- a blade on its hub
def naca_thickness(x):
    """Half the thickness of the NACA 4-digit law at x, scaled to a 10 % foil."""
    return 5 * 0.1 * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x ** 3 - 0.1015 * x ** 4)


def blade_foil():
    """The closed foil of `tests_foils` (type2_blade): a camber line of chord about 1 thickened
    by the NACA law on both sides (each side a degree 5 B-spline), its leading and trailing edges
    rounded by C3 connections (`c3_connect`), joined into one B-spline starting at the trailing
    edge (its joins knots of multiplicity the degree: C2 there)."""
    b1, t1, t2 = math.pi / 24, 0.3, 0.3
    camber = gbs.BSCurve2d([[0.0, 0.0], [t1 * math.cos(b1), t1 * math.sin(b1)], [1.0 - t2 * math.cos(b1), t2 * math.sin(b1)], [1.0, 0.0]],
                           [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 2)
    chord = gbs.length(camber, 0.0, 1.0)
    u = list(np.linspace(0.0, 1.0, 100))

    def side(sign, n_poles):
        pts = []
        for x in u:
            t = np.asarray(camber.value(x, 1))
            n = np.array([-t[1], t[0]]) / np.linalg.norm(t)
            l = gbs.length(camber, 0.0, x) / chord if x > 0 else 0.0
            pts.append(list(np.asarray(camber.value(x)) + sign * naca_thickness(0.01 * (1 - l) + 0.95 * l) * n))
        return gbs.approx(pts, 5, n_poles, u, True)

    s1, s2 = side(1.0, 10), side(-1.0, 12)
    s1.reverse()
    le, te = gbs.c3_connect(s1, s2), gbs.c3_connect(s2, s1)
    return gbs.join(gbs.join(gbs.join(s1, le), s2), te)


def blade(m, zs=(0.85, 1.2, 1.5, 1.8), twists=(-0.15, 0.0, 0.15, 0.3)):
    """The solid blade: the foil stacked at the heights zs, turned by `twists` about (0.5, 0),
    skinned (`loft`) and closed by two planes, sewn."""
    f = blade_foil()

    def section(z, twist):
        c, s = math.cos(twist), math.sin(twist)
        return gbs.BSCurve3d([[0.5 + c * (p[0] - 0.5) - s * p[1], s * (p[0] - 0.5) + c * p[1], z] for p in f.poles()], f.knotsFlats(), f.degree())

    secs = [section(z, t) for z, t in zip(zs, twists)]
    faces = [brep.make_face(m, gbs.loft(secs, 3))]
    for c, z in ((secs[0], zs[0]), (secs[-1], zs[-1])):
        a, b = c.bounds()
        v = brep.make_vertex(m, list(c.value(a)))
        e = brep.make_edge(m, c, a, b, v, v)
        plane = gbs.Plane([[0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-5.0, 5.0, -5.0, 5.0])
        faces.append(brep.make_face(m, plane, brep.make_wire(m, [e])))
    return brep.make_solid(m, brep.sew(m, faces).shells[0])


def blade_on_hub(m):
    """The blade fused to its hub (a cylinder of radius 1 along x, below the root of the blade
    cut by it), and the edge of the root: closed, round the blade on the hub."""
    hub = cylinder(m, 1.0, 2.0, (-0.5, 0.0, 0.0), (1.0, 0.0, 0.0))
    s = brep.explore_solids(m, brep.fuse(m, hub, blade(m)).shape)[0]
    root = []
    for e in brep.explore_edges(m, s):
        ed = m.edge(e)
        if ed.degenerate or ed.curve is None:
            continue
        p = np.asarray(ed.curve.value((ed.u1 + ed.u2) / 2))
        if abs(math.hypot(p[1], p[2]) - 1.0) < 1e-5 and abs(p[1]) < 0.5 and p[2] > 0.0 and -0.3 < p[0] < 1.3:
            root.append(e)
    return s, root


def _fillet_blade_root(m):
    s, root = blade_on_hub(m)
    return brep.fillet(m, s, root, 0.03), s, None


def _variable_box(m):
    s = box(m, size=(2.0, 1.0, 1.0))
    peak, hollow = edge_near(m, s, (1.0, 0.0, 1.0)), edge_near(m, s, (1.0, 1.0, 1.0))
    law = brep.RadiusLaw([brep.RadiusPoint(peak, 0.0, 0.1), brep.RadiusPoint(peak, 0.4, 0.3), brep.RadiusPoint(peak, 1.0, 0.15),
                          brep.RadiusPoint(hollow, 0.0, 0.3), brep.RadiusPoint(hollow, 0.5, 0.1), brep.RadiusPoint(hollow, 1.0, 0.25)],
                         brep.RadiusVariation.Linear)
    return brep.fillet(m, s, [peak, hollow], law), s, None


def _variable_oblong(m):
    L, R, H = 3.0, 1.0, 0.8
    s = _stadium_slab(m, L, R, H)
    rim = [edge_near(m, s, p) for p in ((1.5, -R, H), (L + R, 0.0, H), (1.5, R, H), (-R, 0.0, H))]
    law = brep.RadiusLaw([brep.RadiusPoint(rim[0], 0.5, 0.08), brep.RadiusPoint(rim[2], 0.5, 0.3)])
    return brep.fillet(m, s, rim, law), s, None


def _variable_blade_root(m):
    s, root = blade_on_hub(m)
    law = brep.RadiusLaw([brep.RadiusPoint(root[0], 0.0, 0.02), brep.RadiusPoint(root[0], 0.5, 0.04)])
    return brep.fillet(m, s, root, law), s, None


# ---------------------------------------------------------------------------- blends meeting at a vertex (stage 6)
def _gauss(f, a, b, n=32):
    """Gauss-Legendre on [a, b], 20 points on each of n panels."""
    x, w = np.polynomial.legendre.leggauss(20)
    total = 0.0
    for k in range(n):
        a1, b1 = a + (b - a) * k / n, a + (b - a) * (k + 1) / n
        c, h = (a1 + b1) / 2.0, (b1 - a1) / 2.0
        total += h * sum(wi * f(c + h * xi) for xi, wi in zip(x, w))
    return total


def _both(r1, r2):
    """The volume two fillets of radii r1 and r2 both take off at a corner where their edges meet at
    right angles: at the distance q from their common face, the rectangle of their depths (q = u²)."""
    def depth(r, q):
        return r - math.sqrt(max(0.0, r * r - (r - q) ** 2))
    return _gauss(lambda u: depth(r1, u * u) * depth(r2, u * u) * 2.0 * u, 0.0, math.sqrt(min(r1, r2)))


def _mitre_box(m):
    r1, r2 = 0.15, 0.3
    s = box(m, size=(2.0, 1.0, 1.5))
    ex, ez = edge_near(m, s, (1.0, 0.0, 1.5)), edge_near(m, s, (2.0, 0.0, 0.75))
    law = brep.RadiusLaw([brep.RadiusPoint(ex, 0.0, r1), brep.RadiusPoint(ex, 1.0, r1), brep.RadiusPoint(ez, 0.0, r2), brep.RadiusPoint(ez, 1.0, r2)],
                         brep.RadiusVariation.Linear)
    q1, q2 = (1.0 - math.pi / 4.0) * r1 * r1, (1.0 - math.pi / 4.0) * r2 * r2
    return brep.fillet(m, s, [ex, ez], law), s, 3.0 - 2.0 * q1 - 1.5 * q2 + _both(r1, r2)


def _mitre_pocket(m):
    r = 0.2
    block = box(m, size=(2.0, 2.0, 2.0))
    s = brep.cut(m, block, box(m, (1.0, 1.0, 1.0))).solids[0]
    edges = [edge_near(m, s, p) for p in ((1.5, 1.0, 1.0), (1.0, 1.5, 1.0))]
    return brep.fillet(m, s, edges, r), s, 7.0 + 2.0 * (1.0 - math.pi / 4.0) * r * r - _both(r, r)


def _chamfer_corner(m):
    d = 0.2
    s = box(m)
    edges = [edge_near(m, s, p) for p in ((0.5, 1.0, 1.0), (1.0, 0.5, 1.0), (1.0, 1.0, 0.5))]
    return brep.chamfer(m, s, edges, d), s, 1.0 - 1.5 * d * d + 0.75 * d ** 3


def pyramid(m, h=1.5):
    """The pyramid on the square [-1, 1]² at z = 0, its top at (0, 0, h): five planar faces sewn."""
    b = [(-1.0, -1.0, 0.0), (1.0, -1.0, 0.0), (1.0, 1.0, 0.0), (-1.0, 1.0, 0.0)]
    top = (0.0, 0.0, h)
    faces = [planar_face(m, [b[3], b[2], b[1], b[0]])] + [planar_face(m, [b[i], b[(i + 1) % 4], top]) for i in range(4)]
    sewn = brep.sew(m, faces, 1e-9, 16)
    return brep.make_solid(m, sewn.shells[0], [])


def _pyramid_rounded(m):
    h, r = 1.5, 0.1
    s = pyramid(m, h)
    # Steiner: the pyramid shrunk about the centre of its inscribed sphere (radius rho), grown by r
    l = math.sqrt(h * h + 1.0)
    rho = h / (1.0 + l)
    k = (rho - r) / rho
    edges = 4.0 * 2.0 * math.acos(-1.0 / l) + 4.0 * math.sqrt(2.0 + h * h) * math.acos(1.0 / (h * h + 1.0))
    v = k ** 3 * 4.0 * h / 3.0 + r * k * k * (4.0 + 4.0 * l) + r * r * k * edges / 2.0 + 4.0 / 3.0 * math.pi * r ** 3
    return brep.fillet(m, s, brep.explore_edges(m, s), r), s, v


def _pyramid_side(m):
    h = 1.5
    s = pyramid(m, h)
    return brep.fillet(m, s, [edge_near(m, s, (0.5, 0.5, h / 2.0))], 0.08), s, None


def _vertex_near(m, shape, point):
    """The vertex of `shape` nearest `point`."""
    p = np.asarray(point, float)
    return min(brep.explore_vertices(m, shape), key=lambda v: np.linalg.norm(np.asarray(m.vertex(v).pnt) - p))


def _corner_edges(m, s, c=1.0):
    return [edge_near(m, s, p) for p in ((c / 2.0, c, c), (c, c / 2.0, c), (c, c, c / 2.0))]


def _vertex_blend_box(m):
    s = box(m)
    edges = _corner_edges(m, s)
    law = brep.RadiusLaw([brep.RadiusPoint(e, 0.5, r) for e, r in zip(edges, (0.15, 0.25, 0.35))])
    return brep.fillet(m, s, edges, law), s, None


def _vertex_blend_suitcase(m):
    s = box(m)
    edges = _corner_edges(m, s)
    v = _vertex_near(m, s, (1.0, 1.0, 1.0))
    o = brep.FilletOptions()
    o.setbacks = [brep.Setback(v, e, 0.4) for e in edges]
    return brep.fillet(m, s, edges, 0.15, o), s, None


def _vertex_blend_pyramid(m):
    h = 1.5
    s = pyramid(m, h)
    sides = [edge_near(m, s, (x, y, h / 2.0)) for x, y in ((0.5, 0.5), (-0.5, 0.5), (-0.5, -0.5), (0.5, -0.5))]
    law = brep.RadiusLaw([brep.RadiusPoint(e, 0.5, r) for e, r in zip(sides, (0.05, 0.08, 0.11, 0.14))])
    return brep.fillet(m, s, sides, law), s, None


def _vertex_blend_mixed(m):
    f = planar_face(m, [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 2.0, 0.0]])
    s = solid_of(m, brep.make_prism(m, f, [0.0, 0.0, 1.0]))
    edges = [edge_near(m, s, p) for p in ((1.0, 1.0, 0.5), (1.5, 1.0, 1.0), (1.0, 1.5, 1.0))]
    law = brep.RadiusLaw([brep.RadiusPoint(e, 0.5, r) for e, r in zip(edges, (0.2, 0.1, 0.1))])
    return brep.fillet(m, s, edges, law), s, None


def _vertex_blend_dropping(m):
    s = box(m)
    edges = _corner_edges(m, s)
    points = []
    for e in edges:
        at_corner = np.linalg.norm(np.asarray(m.vertex(m.edge(e).v1).pnt) - 1.0) < 1e-9
        points += [brep.RadiusPoint(e, 0.0, 0.08 if at_corner else 0.25), brep.RadiusPoint(e, 1.0, 0.25 if at_corner else 0.08)]
    return brep.fillet(m, s, edges, brep.RadiusLaw(points, brep.RadiusVariation.Linear)), s, None


# ---------------------------------------------------------------------------- variable chamfers (stage 7)
def _face_through(m, s, point, normal):
    """The planar face of `s` through `point` whose normal is along `normal` (either way)."""
    p, n = np.asarray(point, float), np.asarray(normal, float)
    for f in brep.explore_faces(m, s):
        srf = m.face(f).surface
        if not isinstance(srf, gbs.Plane):
            continue
        uv = srf.parameters(list(p))
        if np.linalg.norm(np.asarray(srf.value(*uv)) - p) < 1e-9 and abs(np.dot(np.asarray(gbs.normal_direction(srf, *uv)), n)) > 1 - 1e-9:
            return f
    raise ValueError("no such face")


def _chamfer_variable_box(m):
    s = box(m, size=(3.0, 1.0, 1.0))
    e = edge_near(m, s, (1.5, 1.0, 1.0))
    top = _face_through(m, s, (1.5, 0.5, 1.0), (0.0, 0.0, 1.0))
    d1 = brep.BlendLaw([brep.BlendPoint(e, 0.0, 0.1), brep.BlendPoint(e, 0.5, 0.4), brep.BlendPoint(e, 1.0, 0.18)], brep.BlendVariation.Linear)
    return brep.chamfer(m, s, [e], top, d1, brep.BlendLaw.constant(e, 0.2)), s, 3.0 - 1.5 * 0.2 / 2.0 * ((0.1 + 0.4) / 2.0 + (0.4 + 0.18) / 2.0)


def _chamfer_angle_prism(m):
    c, s3 = math.cos(2.0 * math.pi / 3.0), math.sin(2.0 * math.pi / 3.0)
    f = planar_face(m, [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 2.0 * s3, 0.0], [2.0 * c, 2.0 * s3, 0.0]])
    s = solid_of(m, brep.make_prism(m, f, [0.0, 0.0, 2.0]))
    e = edge_near(m, s, (0.0, 0.0, 1.0))
    side = _face_through(m, s, (1.0, 0.0, 1.0), (0.0, 1.0, 0.0))
    d1, a = 0.5, math.radians(40.0)
    d2 = d1 * math.sin(a) / math.sin(2.0 * math.pi / 3.0 + a)
    return brep.chamfer_angle(m, s, [e], side, d1, a), s, 2.0 * s3 * (6.0 - 2.0 * c) / 2.0 * 2.0 - 2.0 * d1 * d2 * s3 / 2.0


def _chamfer_variable_slab(m):
    L, R, H = 3.0, 1.0, 0.8
    s = _stadium_slab(m, L, R, H)
    rim = [edge_near(m, s, p) for p in ((1.5, -R, H), (L + R, 0.0, H), (1.5, R, H), (-R, 0.0, H))]
    law = brep.BlendLaw([brep.BlendPoint(rim[0], 0.5, 0.1), brep.BlendPoint(rim[2], 0.5, 0.3)])
    return brep.chamfer(m, s, rim, law), s, None


# ---------------------------------------------------------------------------- sections of fillets (stage 7)
def _conic_area(r, rho, n=4000):
    """The area between the conic of rho (a fillet of radius r at a right-angled edge) and the edge."""
    w = rho / (1.0 - rho)
    t = np.linspace(0.0, 1.0, n + 1)
    a, c = (1 - t) ** 2, t * t
    d = a + 2 * w * t * (1 - t) + c
    x, y = r * a / d, r * c / d
    return 0.5 * abs(np.sum(x[:-1] * np.diff(y) - y[:-1] * np.diff(x)))


def _conic_box(m):
    s = box(m, size=(2.0, 1.0, 1.0))
    o3, o7 = brep.FilletOptions(), brep.FilletOptions()
    o3.section, o7.section = brep.BlendSection.conic(0.3), brep.BlendSection.conic(0.7)
    a = brep.fillet(m, s, [edge_near(m, s, (0.0, 0.5, 1.0))], 0.3, o3)
    b = brep.fillet(m, a, [edge_near(m, a, (2.0, 0.5, 1.0))], 0.3, o7)
    return b, s, 2.0 - _conic_area(0.3, 0.3) - _conic_area(0.3, 0.7)


def _conic_corner(m):
    s = box(m)
    o = brep.FilletOptions()
    o.section = brep.BlendSection.conic(0.6)
    return brep.fillet(m, s, _corner_edges(m, s), 0.2, o), s, None


# the area of the G2 section of rule C (stage 7, § 4.4) at right angles, over r^2 (the arc: 1 - pi / 4)
G2_AREA = 0.23208374949396718


def _g2_box(m):
    s = box(m, size=(2.0, 1.0, 1.0))
    o = brep.FilletOptions()
    o.section = brep.BlendSection.g2()
    a = brep.fillet(m, s, [edge_near(m, s, (0.0, 0.5, 1.0))], 0.3)
    b = brep.fillet(m, a, [edge_near(m, a, (2.0, 0.5, 1.0))], 0.3, o)
    return b, s, 2.0 - 0.09 * (1.0 - np.pi / 4.0) - 0.09 * G2_AREA


def _g2_corner(m):
    s = box(m)
    o = brep.FilletOptions()
    o.section = brep.BlendSection.g2()
    return brep.fillet(m, s, _corner_edges(m, s), 0.2, o), s, None


def _face_blend_chamfer(m):
    # a box edge chamfered at 0.1, then the fillet between the top and the side over the chamfer:
    # that of the edge before the chamfer
    s = box(m, size=(2.0, 1.0, 1.0))
    c = brep.chamfer(m, s, [edge_near(m, s, (1.0, 1.0, 1.0))], 0.1)
    top = face_where(m, c, lambda p: abs(p[2] - 1.0) < 1e-12)
    side = face_where(m, c, lambda p: abs(p[1] - 1.0) < 1e-12)
    return brep.fillet_faces(m, c, [top], [side], 0.3), c, 2.0 - 2.0 * (1.0 - np.pi / 4.0) * 0.09


def _face_blend_boss(m):
    # a boss on a plate chamfered at its foot: the fillet between the plate and the boss over
    # the chamfer adds matter round the boss (a torus)
    plate = box(m, (-1.5, -1.5, -0.5), (3.0, 3.0, 0.5))
    s = brep.explore_solids(m, brep.fuse(m, plate, cylinder(m, 0.5, 0.8)).shape)[0]
    c = brep.chamfer(m, s, [edge_near(m, s, (0.5, 0.0, 0.0))], 0.06)
    top = next(f for f in brep.explore_faces(m, c) if isinstance(m.face(f).surface, gbs.Plane) and abs(brep.mesh(m, f).vertices[:, 2]).max() < 1e-12)
    wall = next(f for f in brep.explore_faces(m, c) if type(m.face(f).surface).__name__ == "CylindricalSurface")
    return brep.fillet_faces(m, c, [top], [wall], 0.15), c, None


def _face_blend_tapered(m):
    # a U channel whose wall and floor meet along their corner from x = 1 to 2, a face tapering to
    # a point on it from x = 0 (0.12 wide there): the face is under the continuation of the corner
    # (it touches both, its edges with them end on the tip), swallowed; the corner and the virtual
    # edge fused, one cylinder, as the fillet of the corner of the U without the face
    yz = [(-1.0, -0.6), (1.0, -0.6), (1.0, 1.0), (0.6, 1.0), (0.6, 0.0), (-0.6, 0.0), (-0.6, 1.0), (-1.0, 1.0)]
    u = solid_of(m, brep.make_prism(m, planar_face(m, [[0.0, y, z] for y, z in yz]), [2.0, 0.0, 0.0]))
    a, b, c, d = [0.0, -0.65, -0.05], [0.0, -0.65, 0.17], [0.0, -0.43, -0.05], [0.22 / 0.12, -0.65, -0.05]
    tet = brep.make_solid(m, brep.sew(m, [planar_face(m, q) for q in ((a, c, b), (a, b, d), (a, d, c), (b, c, d))], 1e-9, 16).shells[0], [])
    s = brep.explore_solids(m, brep.fuse(m, u, tet).shape)[0]
    wall = face_where(m, s, lambda p: abs(p[1] + 0.6) < 1e-12 and p[2] > -1e-12)
    floor = face_where(m, s, lambda p: abs(p[2]) < 1e-12 and abs(p[1]) < 0.6 + 1e-12)
    return brep.fillet_faces(m, s, [wall], [floor], 0.3), s, 4.0 + 2.0 * (1.0 - np.pi / 4.0) * 0.09


def _rib(m, w, h, a, length):
    """A rib of width w at its top and of draft a on a plate 4 x 1, along x: the solid, a flank, the top, the other flank."""
    d = h * math.tan(a)
    yz = [(-2.0, 0.0), (2.0, 0.0), (2.0, 1.0), (w / 2.0 + d, 1.0), (w / 2.0, 1.0 + h), (-w / 2.0, 1.0 + h), (-w / 2.0 - d, 1.0), (-2.0, 1.0)]
    s = solid_of(m, brep.make_prism(m, planar_face(m, [[0.0, y, z] for y, z in yz]), [length, 0.0, 0.0]))
    top = face_where(m, s, lambda p: abs(p[2] - 1.0 - h) < 1e-12)
    f1 = face_where(m, s, lambda p: -1.0 < p[1] < 0.0 and p[2] > 1.0 - 1e-12)
    f2 = face_where(m, s, lambda p: 0.0 < p[1] < 1.0 and p[2] > 1.0 - 1e-12)
    return s, f1, top, f2


def _full_round_rib(m):
    # a rib with a draft of 8 degrees: its top replaced by the cylinder tangent to it and to both
    # flanks, of radius (w / 2) cos a / (1 - sin a); each corner between the top, a flank and the
    # arc is r^2 (tan b - b) in area, b = pi / 4 - a / 2
    w, a, length = 0.5, math.radians(8.0), 3.0
    s, f1, top, f2 = _rib(m, w, 0.9, a, length)
    r, b = (w / 2.0) * math.cos(a) / (1.0 - math.sin(a)), math.pi / 4.0 - a / 2.0
    volume = brep.signed_volume(m, m.solid(s).outer, 64) - length * 2.0 * r * r * (math.tan(b) - b)
    return brep.fillet_full_round(m, s, [f1], [top], [f2]), s, volume


def _full_round_stadium(m):
    # a stadium rib (2 between the centres of its half cylinders, 0.5 wide, 1 high) on a plate: its
    # top replaced by the full round, each rounded end closed by a quarter of the sphere of the last
    # ball; the volume taken off 2 r^2 (1 - pi / 4) L + pi r^3 / 3
    L, r = 2.0, 0.25
    plate = box(m, (-1.0, -1.0, -0.5), (4.0, 2.0, 0.5))
    s = brep.explore_solids(m, brep.fuse(m, plate, _stadium_slab(m, L, r, 1.0)).shape)[0]
    top = face_where(m, s, lambda p: abs(p[2] - 1.0) < 1e-12)
    f1 = face_where(m, s, lambda p: abs(p[1] + r) < 1e-12)
    f2 = face_where(m, s, lambda p: abs(p[1] - r) < 1e-12)
    volume = 4.0 + (2.0 * r * L + math.pi * r * r) - (2.0 * r * r * (1.0 - math.pi / 4.0) * L + math.pi * r ** 3 / 3.0)
    return brep.fillet_full_round(m, s, [f1], [top], [f2]), s, volume


def _full_round_ends_in_faces(m):
    # a rib whose ends are in several faces, kept as they are: a prow of two planes (0.4 long), each
    # cutting the cylinder, and a half cylinder in two faces, closed by one quarter of a sphere
    L, r, h, p = 2.0, 0.25, 1.0, 0.4
    z, x = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]
    line = lambda a, b: brep.make_edge(m, (*a, 0.0), (*b, 0.0))
    arc = lambda a1, a2: brep.make_edge(m, gbs.EllipseCurve(r, r, [[L, 0.0, 0.0], z, x], a1, a2))
    edges = [line((0.0, -r), (L, -r)), arc(-math.pi / 2, 0.3), arc(0.3, math.pi / 2), line((L, r), (0.0, r)), line((0.0, r), (-p, 0.0)), line((-p, 0.0), (0.0, -r))]
    plane = gbs.Plane([[0.0, 0.0, 0.0], z, x], [-10.0, 10.0, -10.0, 10.0])
    s = solid_of(m, brep.make_prism(m, brep.make_face(m, plane, brep.make_wire(m, edges)), [0.0, 0.0, h]))
    f1 = face_where(m, s, lambda q: abs(q[1] + r) < 1e-12)
    top = face_where(m, s, lambda q: abs(q[2] - h) < 1e-12)
    f2 = face_where(m, s, lambda q: abs(q[1] - r) < 1e-12)
    volume = (L * (2 * r * (h - r) + math.pi * r * r / 2) + math.pi * r * r / 2 * (h - r) + math.pi * r ** 3 / 3
              + p * ((h - r) * r + math.pi * r * r / 2 - 2 * r * r / 3))
    return brep.fillet_full_round(m, s, [f1], [top], [f2]), s, volume


def blunt_blade(m):
    """A blade with a blunt trailing edge: two cubic B-spline sides from a sharp leading edge,
    the face of the trailing edge ruled between their ends (0.08 thick at the root, 0.044 at the
    tip), swept back and twisted, closed by the planes of the root and of the tip. Returns the
    solid, the suction side, the face of the trailing edge and the pressure side."""
    z, e = (0.0, 0.5, 1.0, 1.5), (0.04, 0.035, 0.03, 0.022)
    xte, twist = (1.0, 1.04, 1.1, 1.18), (0.0, 0.06, 0.12, 0.2)
    up = ((0.0, 0.0), (0.05, 0.08), (0.4, 0.16), (0.8, 0.1))
    down = ((0.0, 0.0), (0.05, -0.05), (0.4, -0.04), (0.8, -0.03))

    def pole(p, j):
        c, s = math.cos(twist[j]), math.sin(twist[j])
        return [c * p[0] - s * p[1], s * p[0] + c * p[1], z[j]]

    pu = [[pole(q, j) for q in up] + [pole((xte[j], e[j]), j)] for j in range(4)]
    pd = [[pole(q, j) for q in down] + [pole((xte[j], -e[j]), j)] for j in range(4)]
    pt = [[row_d[-1], row_u[-1]] for row_d, row_u in zip(pd, pu)]
    ku, kv, k1 = [0.0] * 4 + [0.5] + [1.0] * 4, [0.0] * 4 + [1.0] * 4, [0.0, 0.0, 1.0, 1.0]
    flat = lambda rows: [q for row in rows for q in row]
    su, sd = gbs.BSSurface3d(flat(pu), ku, kv, 3, 3), gbs.BSSurface3d(flat(pd), ku, kv, 3, 3)
    st = gbs.BSSurface3d(flat(pt), k1, kv, 1, 3)
    faces = [brep.make_face(m, srf) for srf in (su, sd, st)]
    for j in (0, 3):
        cu, cd = gbs.BSCurve3d(pu[j], ku, 3), gbs.BSCurve3d(pd[j], ku, 3)
        v0, vu, vd = (brep.make_vertex(m, q) for q in (pu[j][0], pu[j][-1], pd[j][-1]))
        edges = [brep.make_edge(m, cd, 0.0, 1.0, v0, vd), brep.make_edge(m, vd, vu), brep.make_edge(m, cu, 0.0, 1.0, v0, vu)]
        plane = gbs.Plane([[0.0, 0.0, z[j]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-5.0, 5.0, -5.0, 5.0])
        faces.append(brep.make_face(m, plane, brep.make_wire(m, edges)))
    s = brep.make_solid(m, brep.sew(m, faces).shells[0], [])
    # (each face of the blade by its surface: the same point at the middle of its parameters)
    side = lambda srf: next(f for f in brep.explore_faces(m, s)
                            if isinstance(m.face(f).surface, gbs.BSSurface3d) and math.dist(m.face(f).surface.value(0.5, 0.5), srf.value(0.5, 0.5)) < 1e-12)
    return s, side(su), side(st), side(sd)


def _full_round_blade(m):
    # the blunt trailing edge of a blade between its B-spline sides: replaced by the fillet tangent
    # to it and to both sides, its radius following the thickness (0.044 at the root, 0.024 at the tip)
    s, suction, trailing, pressure = blunt_blade(m)
    return brep.fillet_full_round(m, s, [suction], [trailing], [pressure]), s, None


def _full_round_disc(m):
    # the rim of a disc (R = 1, thickness 0.3) round a loop between its two faces: the half of a
    # torus of radii 0.85 and 0.15; the volume of the disc less the two corners revolved (Pappus)
    R, t = 1.0, 0.3
    r = t / 2.0
    s = cylinder(m, R, t)
    rim = next(f for f in brep.explore_faces(m, s) if type(m.face(f).surface).__name__ == "CylindricalSurface")
    bottom = face_where(m, s, lambda p: abs(p[2]) < 1e-12)
    top = face_where(m, s, lambda p: abs(p[2] - t) < 1e-12)
    a = (1.0 - math.pi / 4.0) * r * r
    volume = math.pi * R * R * t - 2.0 * math.pi * 2.0 * a * (R - r + r / (6.0 * (1.0 - math.pi / 4.0)))
    return brep.fillet_full_round(m, s, [bottom], [rim], [top]), s, volume


def _full_round_l_wall(m):
    # a wall bent in L (0.5 thick, 1 high, legs of 2, the bend of axis radius 1), its far end a half
    # cylinder: each flank a plane, a cylinder and a plane, given as a set of faces; a half
    # cylinder, a part of a torus and a half cylinder, a quarter of a sphere at the rounded end
    L, rho, W, H = 2.0, 1.0, 0.5, 1.0
    r = W / 2.0
    z, x = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]

    def arc(c, rad, a1, a2, normal=z):
        return brep.make_edge(m, gbs.EllipseCurve(rad, rad, [list(c), list(normal), x], a1, a2))

    inner = [(-L, 0.0, 0.0), (0.0, 0.0, 0.0), (rho, rho, 0.0), (rho, rho + L, 0.0)]
    outer = [(-L, -W, 0.0), (0.0, -W, 0.0), (rho + W, rho, 0.0), (rho + W, rho + L, 0.0)]
    edges = [brep.make_edge(m, inner[0], inner[1]), arc((0.0, rho, 0.0), rho, -math.pi / 2, 0.0), brep.make_edge(m, inner[2], inner[3]),
             arc((rho + r, rho + L, 0.0), r, 0.0, math.pi), brep.make_edge(m, outer[3], outer[2]),
             arc((0.0, rho, 0.0), rho + W, 0.0, math.pi / 2, [0.0, 0.0, -1.0]), brep.make_edge(m, outer[1], outer[0]),
             brep.make_edge(m, outer[0], inner[0])]
    plane = gbs.Plane([[0.0, 0.0, 0.0], z, x], [-20.0, 20.0, -20.0, 20.0])
    s = solid_of(m, brep.make_prism(m, brep.make_face(m, plane, brep.make_wire(m, edges)), [0.0, 0.0, H]))

    def pts(f):
        return [m.vertex(v).pnt for v in brep.explore_vertices(m, f)]

    def flank(cloud):
        return [f for f in brep.explore_faces(m, s)
                if all(any(math.hypot(p[0] - q[0], p[1] - q[1]) < 1e-9 for q in cloud) for p in pts(f))
                and len({round(p[2], 9) for p in pts(f)}) == 2]

    top = [f for f in brep.explore_faces(m, s) if all(abs(p[2] - H) < 1e-12 for p in pts(f))]
    area = 2.0 * L * W + math.pi / 4.0 * ((rho + W) ** 2 - rho ** 2) + math.pi * W * W / 8.0
    taken = r * r * (2.0 - math.pi / 2.0) * (2.0 * L + (rho + W / 2.0) * math.pi / 2.0) + math.pi * r ** 3 / 6.0
    return brep.fillet_full_round(m, s, flank(inner), top, flank(outer)), s, area * H - taken


def _full_round_stadium_wall(m):
    # a wall whose edge is a stadium (segment of 2, inner half width 0.6, 0.3 thick, 1 high): its
    # inner and outer flanks each two planes and two half cylinders, given as sets of faces, its
    # top a ring; the full round all round the loop: two half cylinders and two halves of tori
    L, rho, W, H = 2.0, 0.6, 0.3, 1.0
    r = W / 2.0
    z, x = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]

    def stadium(half):
        def arc(c, a1, a2):
            return brep.make_edge(m, gbs.EllipseCurve(half, half, [list(c), z, x], a1, a2))
        return [brep.make_edge(m, (0.0, -half, 0.0), (L, -half, 0.0)), arc((L, 0.0, 0.0), -math.pi / 2, math.pi / 2),
                brep.make_edge(m, (L, half, 0.0), (0.0, half, 0.0)), arc((0.0, 0.0, 0.0), math.pi / 2, 3 * math.pi / 2)]

    plane = gbs.Plane([[0.0, 0.0, 0.0], z, x], [-20.0, 20.0, -20.0, 20.0])
    face = brep.make_face(m, plane, brep.make_wire(m, stadium(rho + W)), [brep.make_wire(m, stadium(rho))])
    s = solid_of(m, brep.make_prism(m, face, [0.0, 0.0, H]))

    def pts(f):
        return [m.vertex(v).pnt for v in brep.explore_vertices(m, f)]

    def off_axis(p):
        return math.hypot(p[0] - min(max(p[0], 0.0), L), p[1])

    sides = [f for f in brep.explore_faces(m, s) if len({round(p[2], 9) for p in pts(f)}) == 2]
    inner = [f for f in sides if all(abs(off_axis(p) - rho) < 1e-9 for p in pts(f))]
    outer = [f for f in sides if f not in inner]
    top = [f for f in brep.explore_faces(m, s) if all(abs(p[2] - H) < 1e-12 for p in pts(f))]
    area = (2.0 * (rho + W) * L + math.pi * (rho + W) ** 2) - (2.0 * rho * L + math.pi * rho ** 2)
    taken = r * r * (2.0 - math.pi / 2.0) * (2.0 * L + 2.0 * math.pi * (rho + W / 2.0))
    return brep.fillet_full_round(m, s, inner, top, outer), s, area * H - taken


def _chordal_prism(m):
    # a prism on a pentagon of angles 90, 135, 135, 90, 90 degrees: the same chord at each vertical edge, the radius following the angle
    pts = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.6, 0.6, 0.0], [2.6, 1.6, 0.0], [0.0, 1.6, 0.0]]
    f = planar_face(m, pts)
    s = solid_of(m, brep.make_prism(m, f, [0.0, 0.0, 1.0]))
    edges = [edge_near(m, s, (p[0], p[1], 0.5)) for p in pts]
    return brep.fillet_chordal(m, s, edges, 0.3), s, None


FILLETS = [
    FilletCase("fillet_l_block", "L-shaped block: two convex edges, then the concave one", _fillet_l_block,
               "cylinders; the faces at their ends cut by quarter circles (convex) or grown by them (concave)"),
    FilletCase("fillet_cylinder", "Cylinder: its top rim filleted, then its foot chamfered", _fillet_cylinder,
               "closed edges: a torus, a cone, each face across a seam"),
    FilletCase("fillet_boss", "Boss on a plate: its foot and its rim", _fillet_boss, "a concave torus adding material, a convex one"),
    FilletCase("fillet_slab", "Rim of a stadium slab: a chain of four tangent edges", _fillet_slab,
               "cylinders and tori joined along arcs across them; the contacts on the top face a loop"),
    FilletCase("fillet_crossed", "Fillet where two cylinders cross", _fillet_crossed, "a closed saddle edge: a rational B-spline round its loop"),
    FilletCase("fillet_tee", "Tee of two cylinders of the same radius", _fillet_tee,
               "the faces tangent at both ends: the fillet vanishes there, ending in points"),
    FilletCase("fillet_box_corner", "Corner of a box: its three edges", _fillet_box_corner,
               "three quarter cylinders meeting on the eighth of a sphere"),
    FilletCase("fillet_rounded_box", "Rounded box: its twelve edges", _fillet_rounded_box, "twelve cylinders and eight spheres at the corners"),
    FilletCase("fillet_blade_root", "Blade fused to its hub, filleted at its root", _fillet_blade_root,
               "the skinned blade closes across a seam without being periodic; a B-spline fillet round it, r = 0.03",
               camera=[(-0.55, -0.75, 1.35), (0.05, 0.02, 1.0), (0.0, 0.0, 1.0)]),
    FilletCase("fillet_variable_box", "Box: radius laws along two edges, linear", _variable_box,
               "a peak (0.1, 0.3, 0.15): a crease where the envelopes meet; a hollow (0.3, 0.1, 0.25): the lune of the ball"),
    FilletCase("fillet_variable_oblong", "Stadium slab: a smooth radius law round its rim", _variable_oblong,
               "from 0.08 to 0.3 along the chain; lunes where the radius varies at the ends of the half circles"),
    FilletCase("fillet_variable_blade_root", "Blade root: a radius law round it", _variable_blade_root,
               "from 0.02 at the trailing edge to 0.04 halfway round, smooth",
               camera=[(-0.55, -0.75, 1.35), (0.05, 0.02, 1.0), (0.0, 0.0, 1.0)]),
    FilletCase("fillet_mitre_box", "Box: two edges of a corner filleted, 0.15 and 0.3", _mitre_box,
               "a mitre: the fillets meet along a curve, the third edge left sharp; the wider one cut by the face beyond it",
               camera=[(4.2, -3.0, 3.6), (1.6, 0.3, 1.1), (0.0, 0.0, 1.0)]),
    FilletCase("fillet_mitre_pocket", "Pocket: two of the three edges at its inner corner", _mitre_pocket,
               "the same mitre, concave: the fillets add material"),
    FilletCase("chamfer_corner", "Corner of a box: its three edges chamfered", _chamfer_corner,
               "three planes meeting at a point, no facet added"),
    FilletCase("fillet_pyramid", "Pyramid: its eight edges", _pyramid_rounded,
               "spheres at the corners, of four arcs at the top where the four centre lines meet"),
    FilletCase("fillet_pyramid_side", "Pyramid: one side edge", _pyramid_side,
               "at the top, a vertex of four edges: the fillet cut by the two faces across, split on the edge between them"),
    FilletCase("chamfer_variable_box", "Box: a chamfer of distance d1 linear (0.1, 0.4, 0.18) on the top, 0.2 on the side", _chamfer_variable_box,
               "two ruled pieces (hyperbolic paraboloids), a crease where the slope of the law jumps"),
    FilletCase("chamfer_angle_prism", "Prism at 120 degrees: a chamfer of 0.5 and 40 degrees", _chamfer_angle_prism,
               "distance and angle: the other distance found where the line at the angle meets the other face (0.94, not d1 tan 40 = 0.42)"),
    FilletCase("chamfer_variable_slab", "Stadium slab: a chamfer smooth round its rim", _chamfer_variable_slab,
               "the same distance on both faces, from 0.1 to 0.3 along the chain of lines and half circles"),
    FilletCase("fillet_conic_box", "Box: two edges filleted at r = 0.3, conic sections rho = 0.3 and 0.7", _conic_box,
               "the same contacts as the fillet of radius 0.3: a hollower section (left, an ellipse), a fuller one (right, a hyperbola); exact extrusions"),
    FilletCase("fillet_conic_corner", "Corner of a box: three conic fillets (rho = 0.6)", _conic_corner,
               "no sphere for conic sections: a vertex blend"),
    FilletCase("fillet_chordal_prism", "Prism on a pentagon: its vertical edges at a chord of 0.3", _chordal_prism,
               "the same width at every edge, the radius following the angle of the faces (cylinders, c / (2 sin(a / 2)))"),
    FilletCase("fillet_g2_box", "Box: two edges filleted at r = 0.3, circular (left) and G2 (right)", _g2_box,
               "the G2 section: a quartic of continuous curvature with the faces, wider (contacts at 1.305 r), the same sag; an exact extrusion"),
    FilletCase("fillet_g2_corner", "Corner of a box: three G2 fillets (r = 0.2)", _g2_corner,
               "no sphere for G2 sections: a vertex blend, G1 on its sides"),
    FilletCase("fillet_faces_chamfer", "Box: the top and the side filleted over a chamfer (r = 0.3)", _face_blend_chamfer,
               "a fillet between two faces without a common edge: the chamfer swallowed, the fillet of the edge before it"),
    FilletCase("fillet_faces_tapered", "U channel: the wall and the floor filleted over a face tapering to a point on their corner (r = 0.3)",
               _face_blend_tapered,
               "a partial strip: the face touches both sides and ends on a vertex of their corner, swallowed; one cylinder, as the "
               "fillet of the corner without the face (refused at r = 0.2: the face spills over the arc)"),
    FilletCase("fillet_faces_boss", "Boss chamfered at its foot: the plate and the boss filleted over the chamfer (r = 0.15)", _face_blend_boss,
               "a concave fillet between two faces, round the boss: the chamfer filled in, a torus"),
    FilletCase("full_round_rib", "Rib with a draft of 8 degrees: its top replaced by a full round fillet", _full_round_rib,
               "no radius given: the ball touches the top and both flanks; a cylinder of radius (w / 2) cos a / (1 - sin a), the top gone"),
    FilletCase("full_round_stadium", "Stadium rib on a plate: its top replaced by a full round fillet, its ends rounded", _full_round_stadium,
               "each end face tangent to both flanks: the fillet ends on the section of its last ball, a quarter of its sphere closes it"),
    FilletCase("full_round_ends_in_faces", "Rib with a prow and a rounded end in two faces: its top replaced by a full round fillet", _full_round_ends_in_faces,
               "ends in several faces, kept as they are: each plane of the prow cuts the cylinder, the circle of the last ball is cut between "
               "the two faces of the rounded end, one quarter of a sphere closes it",
               camera=[(-4.0, -5.0, 4.0), (0.8, 0.0, 0.5), (0.0, 0.0, 1.0)]),
    FilletCase("full_round_blade", "Blade with a blunt trailing edge: a full round fillet between its sides", _full_round_blade,
               "the face of the trailing edge replaced by the fillet tangent to it and to both B-spline sides, its radius following the thickness",
               camera=[(2.6, -1.5, 1.9), (0.9, 0.05, 0.75), (0.0, 0.0, 1.0)]),
    FilletCase("full_round_disc", "Disc: its rim replaced by a full round fillet round a loop", _full_round_disc,
               "the middle face goes round: no end face; the half of a torus, exact"),
    FilletCase("full_round_l_wall", "Wall bent in L: a full round fillet along flanks of three faces each", _full_round_l_wall,
               "each flank a plane, a cylinder and a plane, given as a set of faces: a half cylinder, a part of a torus and a half "
               "cylinder, exact; the rounded end closed by a quarter of a sphere"),
    FilletCase("full_round_stadium_wall", "Wall whose edge is a stadium: a full round fillet all round its top", _full_round_stadium_wall,
               "round a loop, each flank two planes and two half cylinders given as a set of faces: two half cylinders and two halves "
               "of tori, exact, joined G1; no end, the last piece joined to the first"),
    FilletCase("vertex_blend_box", "Corner of a box: three radii, 0.15, 0.25 and 0.35", _vertex_blend_box,
               "no sphere: a vertex blend, one B-spline face tangent to the fillets and the faces round it"),
    FilletCase("vertex_blend_suitcase", "Corner of a box: setbacks of 0.4 along its three edges", _vertex_blend_suitcase,
               "a suitcase corner: the fillets end on sections, joining curves on the faces, a vertex blend of six sides"),
    FilletCase("vertex_blend_pyramid", "Pyramid: its four side edges at four radii", _vertex_blend_pyramid,
               "at the top, a vertex blend of four fillets; at the base, free ends"),
    FilletCase("vertex_blend_mixed", "L-shaped block: the inner corner, concave and convex", _vertex_blend_mixed,
               "the concave vertical fillet and the two convex top ones meet in a vertex blend"),
    FilletCase("vertex_blend_dropping", "Corner of a box: radii dropping toward it", _vertex_blend_dropping,
               "from 0.25 to 0.08 at the corner, linear: a vertex blend between the narrowing fillets"),
]


# ---------------------------------------------------------------------------- offset surfaces
@dataclass
class OffsetCase:
    """Faces and their offsets (`offset_face`, `gbs.OffsetSurface`): `build(m)` returns the faces
    with their colors, the curves to draw in red (gbs curves on [a, b]) and a summary."""

    name: str
    title: str
    build: Callable
    note: str = ""


def paraboloid_surface(a=1.0):
    """z = (x² + y²) / 2 on [-a, a]², exact as a biquadratic Bézier patch: curvature 1 at the
    origin, toward the normal (0, 0, 1) there."""
    x, c = [-a, 0.0, a], [a * a / 2, -a * a / 2, a * a / 2]
    poles = [[x[i], x[j], c[i] + c[j]] for j in range(3) for i in range(3)]
    k = [-a, -a, -a, a, a, a]
    return gbs.BSSurface3d(poles, k, k, 2, 2)


def wavy_surface(scale=1.0, shift=(0.0, 0.0, 0.0)):
    """A bicubic B-spline with interior knots, 5 x 5."""
    poles = []
    for j in range(6):
        for i in range(6):
            z = 0.3 * math.sin(1.3 * i) * math.cos(0.9 * j) + 0.05 * i * j
            poles.append([scale * i + shift[0], scale * j + shift[1], z + shift[2]])
    k = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]
    return gbs.BSSurface3d(poles, k, k, 3, 3)


def _wavy_offsets(m):
    f = brep.make_face(m, wavy_surface())
    faces = [(f, "#bbbbbb")] + [(brep.offset_face(m, f, d), c) for d, c in ((0.4, "#1f77b4"), (-0.4, "#ff7f0e"))]
    return faces, [], "the face (grey) and its offsets at +0.4 (blue) and -0.4 (orange)"


def _paraboloid_fold(m):
    f = brep.make_face(m, paraboloid_surface())
    faces = [(f, "#bbbbbb")] + [(brep.offset_face(m, f, d), c) for d, c in ((0.5, "#1f77b4"), (0.9, "#2ca02c"))]
    margin, _ = gbs.offset_margin(m.face(f).surface, 0.9)
    try:
        brep.offset_face(m, f, 1.0)
        refused = "**1.0 accepted**"
    except brep.BRepError:
        refused = "1.0 refused"
    return faces, [], f"offsets 0.5 and 0.9 (margin {margin:.2g} at the origin), {refused}"


def _tangent_plane(m):
    cyl = gbs.CylindricalSurface(1.0, box=[0.0, 2 * math.pi, 0.0, 2.0]).to_nurbs()
    off = gbs.OffsetSurface(cyl, 0.5)
    plane = gbs.Plane([[1.5, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [-1.0, 1.0, -0.5, 2.5])
    r = gbs.intersect.surfaces(off, plane)
    faces = [(brep.make_face(m, off), "#1f77b4"), (brep.make_face(m, plane), "#bbbbbb")]
    curves = [(c.curve, c.a, c.b) for c in r.curves]
    kinds = ", ".join("tangent line" if c.tangent else "crossing curve" for c in r.curves) or "none"
    return faces, curves, f"a NURBS cylinder r 1 offset by 0.5 and a plane tangent to it: {kinds}"


OFFSETS = [
    OffsetCase("offset_wavy", "Offsets of a B-spline face", _wavy_offsets, "exact derivatives of any order"),
    OffsetCase("offset_paraboloid", "Near the fold of a paraboloid", _paraboloid_fold,
               "the offset toward the centre of curvature folds at d = 1, refused"),
    OffsetCase("offset_tangent_plane", "Plane tangent to an offset cylinder", _tangent_plane,
               "the intersection, in red, is a tangent line: second derivatives of the offset"),
]


@dataclass
class Result:
    """The operands and the results of a case: shapes, or the error raised."""

    model: object
    a: object
    b: object
    shapes: dict = field(default_factory=dict)  # operation -> ShapeId
    errors: dict = field(default_factory=dict)  # operation -> message


def run(case: Case) -> Result:
    """Builds the operands of `case` and computes the three booleans."""
    m = brep.Model()
    a, b = case.build(m)
    r = Result(m, a, b)
    for op, f in OPERATIONS.items():
        try:
            r.shapes[op] = f(m, a, b).shape
        except brep.BRepError as e:
            r.errors[op] = str(e)
    return r


# ---------------------------------------------------------------------------- rendering
PALETTE = [
    "#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#76b7b2", "#edc948",
    "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac", "#86bcb6", "#d37295",
]


def seam_edges(m, shape):
    """The edges of `shape` that are no sharp edge: where a periodic surface (cylinder, cone,
    sphere, torus) closes on itself. Either the boundary of one face runs the edge twice (once in
    each sense: the seam of the face), or the edge parts two faces on the same surface (a region
    across the seam split into two faces there, left so by the booleans with `unify=False`)."""
    seams = set()
    surfaces = {}  # edge -> the surfaces of the faces using it
    for f in brep.explore_faces(m, shape):
        srf = m.face(f).surface_id  # (the identity of the surface object, shared by its faces)
        seen = set()
        for w in m.face(f).wires:
            for ce in m.wire(w).coedges:
                (seams if ce.edge.index in seen else seen).add(ce.edge.index)
                surfaces.setdefault(ce.edge.index, []).append(srf)
    for e, srfs in surfaces.items():
        if len(srfs) == 2 and srfs[0] == srfs[1]:
            seams.add(e)
    return seams


def edge_lines(m, shape, samples=48, seams=False):
    """The edges of the BREP of `shape` as a PyVista polyline set: the sharp edges, without the
    seams of the periodic surfaces (unless `seams`) and the degenerate edges of their poles."""
    import pyvista as pv

    hidden = set() if seams else seam_edges(m, shape)
    points, lines = [], []
    for e in brep.explore_edges(m, shape):
        ed = m.edge(e)
        if ed.degenerate or ed.curve is None or e.index in hidden:
            continue
        start = len(points)
        for k in range(samples + 1):
            points.append(np.asarray(ed.curve.value(ed.u1 + (ed.u2 - ed.u1) * k / samples)))
        lines.append([samples + 1, *range(start, start + samples + 1)])
    if not points:
        return None
    return pv.PolyData(np.array(points), lines=np.hstack(lines))


def face_polydata(m, shape, options=None):
    """The mesh of `shape` as PyVista polydata, with a `face` cell array (index of the face of the
    model of each triangle) and the normals of the surfaces at the corners as its active normals.
    Draw it with `**SHADE` (`smooth_shading=False`, `interpolation="phong"`: the flat shading of
    PyVista's default theme leaves the active normals unused)."""
    import pyvista as pv

    mesh = brep.mesh(m, shape, options or brep.MeshOptions())
    t = mesh.triangles
    if len(t) == 0:  # (an empty result: nothing in common)
        return None, mesh
    poly = pv.PolyData(mesh.vertices[t.reshape(-1)], np.hstack([np.full((len(t), 1), 3), np.arange(3 * len(t)).reshape(-1, 3)]).ravel())
    poly.point_data.active_normals = mesh.normals
    face = np.empty(len(t), dtype=int)
    for k, fr in enumerate(mesh.faces):
        face[fr.first:fr.first + fr.count] = k
    poly.cell_data["face"] = face
    return poly, mesh


# shaded by the exact normals of the mesh: smooth_shading=True would make PyVista compute its own
# normals, and since no two triangles share a point, each corner would get the normal of its
# triangle, a faceted picture; Phong interpolation, the flat shading of PyVista's default theme
# leaving the normals unused
SHADE = dict(smooth_shading=False, interpolation="phong")


def add_shape(plotter, m, shape, opacity=1.0, color=None, edges=True, options=None, seams=False):
    """Adds `shape` to `plotter`: one color per face (or `color`), its edges as lines (the seams of
    the periodic surfaces too when `seams`)."""
    poly, mesh = face_polydata(m, shape, options)
    if poly is not None:
        if color is None:
            colors = np.array([PALETTE[i % len(PALETTE)] for i in poly.cell_data["face"]])
            rgb = np.array([[int(c[1:3], 16), int(c[3:5], 16), int(c[5:7], 16)] for c in colors], dtype=np.uint8)
            poly.cell_data["rgb"] = rgb
            plotter.add_mesh(poly, scalars="rgb", rgb=True, opacity=opacity, **SHADE)
        else:
            plotter.add_mesh(poly, color=color, opacity=opacity, **SHADE)
    if edges:
        lines = edge_lines(m, shape, seams=seams)
        if lines is not None:
            plotter.add_mesh(lines, color="#222222", line_width=2)
    return mesh


def depth_peeling(plotter):
    """Draws the translucent faces of every view of `plotter` by depth peeling: a transparency
    independent of the order of the triangles. Without it, VTK blends the translucent faces in the
    order of their triangles, which shows blotches."""
    for renderer in plotter.renderers:
        if renderer.enable_depth_peeling(number_of_peels=16, occlusion_ratio=0.0):
            plotter.render_window.AlphaBitPlanesOn()


def screenshot(plotter, path):
    """Writes the picture of `plotter` to `path`, its translucent faces drawn by depth peeling."""
    depth_peeling(plotter)
    plotter.screenshot(str(path))


def plot_case(result: Result, case: Case, off_screen=False, window_size=(1600, 450)):
    """The operands and the three results of a case side by side; returns the plotter and the
    meshes of the results (operation -> mesh)."""
    import pyvista as pv

    p = pv.Plotter(shape=(1, 4), off_screen=off_screen, window_size=window_size, border=False)
    p.subplot(0, 0)
    add_shape(p, result.model, result.a, opacity=0.6, color="#4e79a7")
    add_shape(p, result.model, result.b, opacity=0.6, color="#f28e2b")
    p.add_text(case.title, font_size=9)
    meshes = {}
    for k, op in enumerate(OPERATIONS, start=1):
        p.subplot(0, k)
        if op in result.shapes:
            mesh = meshes[op] = add_shape(p, result.model, result.shapes[op])
            n_faces = len(brep.explore_faces(result.model, result.shapes[op]))
            closed = "closed" if mesh.open_sides() == 0 else f"{mesh.open_sides()} open sides"
            p.add_text(f"{op}: {n_faces} faces, volume {mesh.volume():.4g}, {closed}", font_size=8)
        else:
            p.add_text(f"{op}: {result.errors.get(op, '')}"[:80], font_size=8, color="red")
    p.link_views()
    p.view_isometric()
    depth_peeling(p)        # the translucent operands
    return p, meshes
