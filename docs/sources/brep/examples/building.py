"""Building shapes with the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/02_building_shapes.md`.

    python building.py            # runs the examples and checks their results
    python building.py --render   # also renders the figures of the chapter

Vertices, edges and wires; faces on the whole of a surface, faces bounded by wires or by loops of
2D curves; faces sewn into shells, shells closed into solids; the five elementary solids made by
extruding and revolving planar faces.
"""
from __future__ import annotations

import argparse
import math
import pathlib
from collections import Counter

import numpy as np

# [setup]
import pygbs.gbs as gbs

brep = gbs.brep
F, R = brep.Orientation.Forward, brep.Orientation.Reversed
PI = math.pi
# a frame [origin, normal, x direction]: the plane z = 0 and its axes
Z_UP = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
# the plane y = 0, its first parameter along x, its second along z
XZ = [[0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]]
# [/setup]


# ------------------------------------------------------------------- helpers shown in the chapter
def circle_edge(m, radius, z, vertex):
    """The closed edge on the circle of axis z, at height z, starting and
    ending at `vertex`."""
    frame = [[0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * PI)
    return brep.make_edge(m, circle, 0.0, 2.0 * PI, vertex, vertex)


def polygon_wire(m, points):
    """The closed wire of the polygon `points`: one straight edge per side."""
    vertices = [brep.make_vertex(m, p) for p in points]
    n = len(points)
    edges = [brep.make_edge(m, vertices[i], vertices[(i + 1) % n])
             for i in range(n)]
    return brep.make_wire(m, edges)


def circle_wire(m, radius, frame):
    """The closed wire of one edge on the circle of `radius` in `frame`
    [centre, normal, x direction]."""
    circle = gbs.EllipseCurve(radius, radius, frame)
    return brep.make_wire(m, [brep.make_edge(m, circle)])


def polygon_on_cylinder(m, radius, z1, z2, a1=0.5, a2=2.0):
    """The closed wire of the patch of the cylinder of axis z between the angles a1 and a2 and the
    heights z1 and z2: two arcs and two straight edges."""
    def arc(z, start, end):
        frame = [[0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
        return gbs.EllipseCurve(radius, radius, frame, min(start, end), max(start, end))
    p = lambda a, z: [radius * math.cos(a), radius * math.sin(a), z]
    v = [brep.make_vertex(m, q) for q in (p(a1, z1), p(a2, z1), p(a2, z2), p(a1, z2))]
    edges = [brep.make_edge(m, arc(z1, a1, a2), a1, a2, v[0], v[1]), brep.make_edge(m, v[1], v[2]),
             brep.make_edge(m, arc(z2, a1, a2), a1, a2, v[3], v[2]), brep.make_edge(m, v[3], v[0])]
    return brep.make_wire(m, edges)


def topology(m, face):
    """(vertices, edges, seams, degenerate edges) of a face: a seam is an
    edge that the boundary of the face runs twice."""
    uses = Counter(ce.edge for w in m.face(face).wires
                   for ce in m.wire(w).coedges)
    edges = brep.explore_edges(m, face)
    seams = sum(1 for e in edges if uses[e] == 2)
    degenerate = sum(1 for e in edges if m.edge(e).degenerate)
    return len(brep.explore_vertices(m, face)), len(edges), seams, degenerate


def surfaces():
    """A surface of each elementary kind, with the bounds of its
    parameters (u, v): u turns around the axis z on the surfaces of
    revolution."""
    apex = -math.sqrt(3.0)  # the cone of half angle 30 deg, radius 1 at z = 0
    turn = 2 * PI
    return {
        "plane": gbs.Plane(Z_UP, [0.0, 2.0, 0.0, 1.5]),
        "cylinder": gbs.CylindricalSurface(1.0, Z_UP, [0.0, turn, 0.0, 2.0]),
        "cone": gbs.ConicalSurface(1.0, PI / 6, Z_UP, [0.0, turn, apex, 0.0]),
        "sphere": gbs.SphericalSurface(1.0, Z_UP),  # v in [-pi/2, pi/2]
        "torus": gbs.ToroidalSurface(1.5, 0.5, Z_UP),
    }


def cube_faces(m, origin, size):
    """The six faces of a cube, each a natural face of a plane: every face
    has its own four edges and four vertices."""
    faces = []
    for k in range(3):
        normal, x = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        normal[k], x[(k + 1) % 3] = 1.0, 1.0
        for side in (0.0, size):
            o = list(origin)
            o[k] += side
            plane = gbs.Plane([o, normal, x], [0.0, size, 0.0, size])
            faces.append(brep.make_face(m, plane))
    return faces


# ----------------------------------------------------------------- the five elementary solids
def solid_of(m, sweep):
    """The solid made by a sweep of a face."""
    return brep.explore_solids(m, sweep.shape)[0]


def polygon_face(m, frame, points):
    """The planar face of the polygon `points`, lying in the plane `frame`."""
    size = 2.0 * max(abs(c) for p in points for c in p) + 1.0
    plane = gbs.Plane(frame, [-size, size, -size, size])
    return brep.make_face(m, plane, polygon_wire(m, points))


def disk_face(m, radius, frame):
    """The planar disk of `radius` in `frame` [centre, normal, x]."""
    r = 2.0 * radius
    plane = gbs.Plane(frame, [-r, r, -r, r])
    return brep.make_face(m, plane, circle_wire(m, radius, frame))


def box(m, dx, dy, dz):
    """The box [0, dx] x [0, dy] x [0, dz]: a rectangle extruded along z."""
    corners = [[0.0, 0.0, 0.0], [dx, 0.0, 0.0], [dx, dy, 0.0], [0.0, dy, 0.0]]
    return solid_of(m, brep.make_prism(m, polygon_face(m, Z_UP, corners),
                                       [0.0, 0.0, dz]))


def cylinder(m, radius, height):
    """The cylinder of axis z on the plane z = 0: a disk extruded."""
    return solid_of(m, brep.make_prism(m, disk_face(m, radius, Z_UP),
                                       [0.0, 0.0, height]))


def cone(m, radius, height):
    """The cone of axis z, its base on z = 0: a right triangle of the
    plane y = 0 revolved around z."""
    triangle = [[0.0, 0.0, 0.0], [radius, 0.0, 0.0], [0.0, 0.0, height]]
    return solid_of(m, brep.make_revolution(m, polygon_face(m, XZ, triangle),
                                            [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))


def sphere(m, radius):
    """The sphere centred at the origin: a half disk of the plane y = 0,
    its diameter on the axis z, revolved around z."""
    # the half circle from the north pole (angle 0) to the south one (pi)
    frame = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    arc = gbs.EllipseCurve(radius, radius, frame, 0.0, PI)
    north = brep.make_vertex(m, [0.0, 0.0, radius])
    south = brep.make_vertex(m, [0.0, 0.0, -radius])
    wire = brep.make_wire(m, [brep.make_edge(m, arc, 0.0, PI, north, south),
                              brep.make_edge(m, south, north)])
    r = 2.0 * radius
    half_disk = brep.make_face(m, gbs.Plane(XZ, [-r, r, -r, r]), wire)
    return solid_of(m, brep.make_revolution(m, half_disk, [0.0, 0.0, 0.0],
                                            [0.0, 0.0, 1.0]))


def torus(m, major, minor):
    """The torus of axis z: a disk of the plane y = 0, centred at
    (major, 0, 0), revolved around z."""
    frame = [[major, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]
    return solid_of(m, brep.make_revolution(m, disk_face(m, minor, frame),
                                            [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))


# ---------------------------------------------------------------------------- the chapter
def vertices_and_edges():
    # [vertices]
    m = brep.Model()
    a = brep.make_vertex(m, [0.0, 0.0, 0.0])            # tolerance 1e-6
    b = brep.make_vertex(m, [2.0, 0.0, 0.0], tol=1e-4)
    print(m.vertex(b))       # Vertex(pnt=[2.0, 0.0, 0.0], tol=0.0001)
    # [/vertices]

    # [edges]
    # a straight edge between two points: two new vertices
    e1 = brep.make_edge(m, [0.0, 1.0, 0.0], [2.0, 1.0, 0.0])
    # a straight edge between two existing vertices
    e2 = brep.make_edge(m, a, b)
    # the whole range of a bounded curve: a half circle
    arc = gbs.EllipseCurve(1.0, 1.0, Z_UP, 0.0, PI)
    e3 = brep.make_edge(m, arc)
    # a part of a curve, ending on given vertices: its first quarter
    p = brep.make_vertex(m, [1.0, 0.0, 0.0])
    q = brep.make_vertex(m, [0.0, 1.0, 0.0])
    e4 = brep.make_edge(m, arc, 0.0, PI / 2, p, q)
    # a closed curve: one vertex at both ends
    e5 = brep.make_edge(m, gbs.EllipseCurve(1.0, 1.0, Z_UP))
    print(m.edge(e5).v1 == m.edge(e5).v2)    # True
    # [/edges]

    # [unbounded]
    line = gbs.Line3d([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])  # point, direction
    try:
        brep.make_edge(m, line)
    except brep.BRepError as error:
        print(error.code)                    # BuildErrc.unbounded_curve
    e6 = brep.make_edge(m, line, 0.0, 2.0)   # the bounds given
    # [/unbounded]

    # [degenerate]
    d = brep.make_degenerate_edge(m, a)
    print(m.edge(d).degenerate, m.edge(d).curve)   # True None
    # [/degenerate]
    return dict(m=m, a=a, b=b, p=p, q=q, e1=e1, e2=e2, e3=e3, e4=e4, e5=e5, e6=e6, d=d)


def wires():
    # [wire]
    m = brep.Model()
    p = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    bottom = brep.make_edge(m, p[0], p[1])
    right = brep.make_edge(m, p[1], p[2])
    top = brep.make_edge(m, p[3], p[2])      # drawn from left to right
    left = brep.make_edge(m, p[3], p[0])
    w = brep.make_wire(m, [bottom, top, left, right])   # in any order
    wire = m.wire(w)
    print(wire.closed)                                  # True
    print([(c.edge.index, c.orient.name) for c in wire.coedges])
    # [(0, 'Forward'), (1, 'Forward'), (2, 'Reversed'), (3, 'Forward')]
    print(m.count(brep.ShapeType.Vertex))   # 4: the 8 ends merged
    # [/wire]

    # [ordered]
    # the side of a cylinder: two circles and the seam between them
    radius, h = 1.0, 2.0
    vb = brep.make_vertex(m, [radius, 0.0, 0.0])
    vt = brep.make_vertex(m, [radius, 0.0, h])
    lower = circle_edge(m, radius, 0.0, vb)
    upper = circle_edge(m, radius, h, vt)
    seam = brep.make_edge(m, vb, vt)
    side = brep.make_wire_ordered(
        m, [(lower, F), (seam, F), (upper, R), (seam, R)])
    print(len(m.wire(side).coedges))         # 4, the seam used twice
    # [/ordered]

    # [ordered_error]
    try:
        brep.make_wire_ordered(m, [(seam, F), (seam, F)])
    except brep.BRepError as error:
        print(error.code)                    # BuildErrc.duplicate_edge
    # [/ordered_error]
    return dict(m=m, w=w, bottom=bottom, right=right, top=top, left=left, side=side, lower=lower,
                upper=upper, seam=seam, radius=radius, h=h)


def natural_faces():
    # [natural]
    m = brep.Model()
    faces = {name: brep.make_face(m, s) for name, s in surfaces().items()}
    cyl = faces["cylinder"]
    print(m.face(cyl).natural_bounds)         # True
    print(topology(m, cyl))                   # (2, 3, 1, 0)
    print(topology(m, faces["sphere"]))       # (2, 3, 1, 2)
    # [/natural]
    return dict(m=m, faces=faces)


def trimmed_faces():
    # [holes]
    m = brep.Model()
    plane = gbs.Plane(Z_UP, [-1.0, 5.0, -1.0, 4.0])
    outer = polygon_wire(m, [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0],
                             [4.0, 3.0, 0.0], [0.0, 3.0, 0.0]])
    disk = circle_wire(m, 0.6, [[1.2, 1.5, 0.0], [0.0, 0.0, 1.0],
                                [1.0, 0.0, 0.0]])
    triangle = polygon_wire(m, [[2.4, 0.8, 0.0], [3.4, 0.8, 0.0],
                                [2.9, 2.2, 0.0]])
    plate = brep.make_face(m, plane, outer, [disk, triangle])
    print([brep.uv_signed_area(m, w) > 0 for w in m.face(plate).wires])
    # [True, False, False]: outer counter-clockwise, holes clockwise
    print(brep.check(m, plate).ok())          # True
    # [/holes]

    # [pcurves]
    surface = gbs.CylindricalSurface(1.0, Z_UP, [0.0, 2 * PI, 0.0, 3.0])
    uv = [[0.5, 0.5], [3.5, 0.5], [3.5, 2.5], [0.5, 2.5]]    # (u, v)
    rectangle = [gbs.build_segment2d(uv[i], uv[(i + 1) % 4])
                 for i in range(4)]
    hole = [gbs.build_circle2d(0.6, [2.0, 1.5])]
    window = brep.make_face_from_pcurves(m, surface, rectangle, [hole])
    print(len(m.face(window).wires), brep.check(m, window).ok())  # 2 True
    # [/pcurves]

    # [face_use]
    # a rectangle given clockwise around the normal z of the plane
    clockwise = polygon_wire(m, [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                                 [2.0, 1.0, 0.0], [2.0, 0.0, 0.0]])
    use = brep.make_face_use(m, plane, clockwise)
    print(use.orient)                        # Orientation.Reversed
    # [/face_use]

    # [options]
    plain = gbs.BSSurface3d(  # the plane z = 0 as a bilinear patch
        [[-2.0, -2.0, 0.0], [2.0, -2.0, 0.0], [-2.0, 2.0, 0.0], [2.0, 2.0, 0.0]],
        [-2.0, -2.0, 2.0, 2.0], [-2.0, -2.0, 2.0, 2.0], 1, 1)
    loose = circle_wire(m, 1.0, Z_UP)
    brep.make_face(m, plain, loose)          # pcurve within 1e-5
    print(m.edge(m.wire(loose).coedges[0].edge).tol)    # 2.62...e-06
    tight = circle_wire(m, 1.0, Z_UP)
    options = brep.MakeFaceOptions(pcurve_tol=1e-7)
    brep.make_face(m, plain, tight, options=options)
    print(m.edge(m.wire(tight).coedges[0].edge).tol)    # 1e-06
    # [/options]

    # [face_error]
    far = polygon_wire(m, [[4.5, 3.5, 0.0], [4.8, 3.5, 0.0], [4.8, 3.8, 0.0]])
    rim = polygon_wire(m, [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0],
                           [4.0, 3.0, 0.0], [0.0, 3.0, 0.0]])
    faces = m.count(brep.ShapeType.Face)
    try:
        brep.make_face(m, plane, rim, [far])
    except brep.BRepError as error:
        print(error.code, list(error.shapes) == [far])  # ...hole_outside_outer True
    print(m.count(brep.ShapeType.Face) == faces)  # True: nothing was made
    # [/face_error]

    # the wires of a failed build carry no pcurve: they can be used again
    rim_free = all(ce.pcurve is None for ce in m.wire(rim).coedges)

    # [beyond]
    unit = gbs.Plane(Z_UP)                  # its box [0, 1] x [0, 1]: a working rectangle
    big = brep.make_face(m, unit, polygon_wire(m, [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0],
                                                   [4.0, 3.0, 0.0], [0.0, 3.0, 0.0]]))
    print(m.face(big).surface is unit)       # False: a copy, its box grown to the wire
    print(m.face(big).surface.bounds())      # [-0.4, 4.4, -0.3, 3.3]: and a tenth on each side
    print(unit.bounds())                     # [0.0, 1.0, 0.0, 1.0]: the plane given is unchanged
    small = brep.make_face(m, unit, circle_wire(m, 0.2, [[0.5, 0.5, 0.0], [0.0, 0.0, 1.0],
                                                         [1.0, 0.0, 0.0]]))
    print(m.face(small).surface is unit)     # True: within the box, the plane is shared
    patch = gbs.BSSurface3d(  # the square [0, 1]^2 of z = 0 as a bilinear patch
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        [0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0], 1, 1)
    try:
        brep.make_face(m, patch, circle_wire(m, 0.2, [[1.0, 0.5, 0.0], [0.0, 0.0, 1.0],
                                                      [1.0, 0.0, 0.0]]))
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.edge_off_surface: "edge beyond the bounds of the surface"
    # [/beyond]
    return dict(m=m, plane=plane, outer=outer, disk=disk, triangle=triangle, plate=plate, surface=surface,
                window=window, clockwise=clockwise, use=use, loose=loose, tight=tight, rim_free=rim_free,
                far=far, unit=unit, big=big, small=small, patch=patch)


def sewing():
    # [sew]
    m = brep.Model()
    faces = cube_faces(m, [0.0, 0.0, 0.0], 3.0)
    print(m.count(brep.ShapeType.Edge))       # 24: four per face
    report = brep.sew(m, faces)
    print(len(report.merged), len(report.shells), report.free_edges)
    # 12 1 []
    print(m.count(brep.ShapeType.Edge))       # 12
    outer = report.shells[0]
    print(brep.is_closed(m, outer), report.orientable)   # True True
    print(round(brep.signed_volume(m, outer), 9))     # -27.0: inwards
    # [/sew]

    volume_after_sew = brep.signed_volume(m, outer)

    # [solid]
    inner = brep.sew(m, cube_faces(m, [1.0, 1.0, 1.0], 1.0)).shells[0]
    hollow = brep.make_solid(m, outer, [inner])     # a cube with a cavity
    print(round(brep.signed_volume(m, outer), 9))   # 27.0: turned
    print(round(brep.signed_volume(m, inner), 9))   # -1.0
    print(brep.check(m, hollow).ok())               # True
    # [/solid]

    # [gap]
    # two squares 4e-4 apart along their common side
    a = brep.make_face(m, gbs.Plane(Z_UP, [0.0, 1.0, 0.0, 1.0]))
    b = brep.make_face(m, gbs.Plane(Z_UP, [1.0004, 2.0, 0.0, 1.0]))
    print(len(brep.sew(m, [a, b]).merged))            # 0 at tol=1e-6
    sewn = brep.sew(m, [a, b], tol=1e-3)
    survivor = sewn.merged[0][0]
    print(len(sewn.merged), m.edge(survivor).tol)     # 1 0.0004...
    # [/gap]

    # [sewn_shell]
    # a capsule: a cylinder and two half spheres, as natural faces
    r, h = 1.0, 2.0
    top = [[0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    capsule = brep.sewn_shell(m, [
        gbs.CylindricalSurface(r, Z_UP, [0.0, 2 * PI, 0.0, h]),
        gbs.SphericalSurface(r, top, [0.0, 2 * PI, 0.0, PI / 2]),
        gbs.SphericalSurface(r, Z_UP, [0.0, 2 * PI, -PI / 2, 0.0])])
    print(len(capsule.faces), len(capsule.report.merged))   # 3 2
    pill = brep.make_solid(m, capsule.shell)
    print(brep.signed_volume(m, capsule.shell))   # pi r^2 h + 4/3 pi r^3
    # [/sewn_shell]

    # [sewn_error]
    apart = brep.Model()
    try:
        brep.sewn_shell(apart, [gbs.Plane(Z_UP, [0.0, 1.0, 0.0, 1.0]),
                                gbs.Plane(Z_UP, [2.0, 3.0, 0.0, 1.0])])
    except brep.BRepError as error:
        print(error.code, apart.empty())     # BuildErrc.disconnected True
    # [/sewn_error]

    # [compound]
    both = brep.make_compound(m, [hollow, pill])
    print(len(brep.explore_solids(m, both)))     # 2
    # [/compound]

    # [solid_error]
    lid = brep.sew(m, cube_faces(m, [5.0, 0.0, 0.0], 1.0)[:5]).shells[0]
    try:
        brep.make_solid(m, lid)              # five faces: an open box
    except brep.BRepError as error:
        print(error.code)                    # BuildErrc.shell_not_closed
    # [/solid_error]
    return dict(m=m, faces=faces, report=report, outer=outer, volume_after_sew=volume_after_sew, inner=inner, hollow=hollow, sewn=sewn,
                survivor=survivor, capsule=capsule, pill=pill, both=both, r=r, h=h, a=a, b=b)


def elementary():
    # [elementary]
    m = brep.Model()
    solids = {"box": box(m, 2.0, 1.5, 1.0), "cylinder": cylinder(m, 0.75, 2.0),
              "cone": cone(m, 1.0, 2.0), "sphere": sphere(m, 1.0),
              "torus": torus(m, 1.5, 0.4)}
    for name, s in solids.items():
        volume = brep.signed_volume(m, m.solid(s).outer)
        print(name, len(brep.explore_faces(m, s)), round(volume, 6))
    # box 6 3.0
    # cylinder 3 3.534292
    # cone 2 2.094395
    # sphere 1 4.18879
    # torus 1 4.73741
    # [/elementary]
    return dict(m=m, solids=solids)


def verify():
    """Runs the chapter and checks every result it states."""
    T = brep.ShapeType
    BE = brep.BuildErrc

    def raises(code, f, *args, **kwargs):
        try:
            f(*args, **kwargs)
        except brep.BRepError as error:
            assert error.code == code, (error.code, code)
            return error
        raise AssertionError(f"no error, {code} expected")

    # vertices and edges
    r = vertices_and_edges()
    m = r["m"]
    assert m.vertex(r["a"]).tol == 1e-6 and m.vertex(r["b"]).tol == 1e-4
    assert repr(m.vertex(r["b"])) == "Vertex(pnt=[2.0, 0.0, 0.0], tol=0.0001)"
    e1 = m.edge(r["e1"])
    assert e1.v1 != e1.v2 and m.vertex(e1.v1).pnt == [0.0, 1.0, 0.0]
    assert (m.edge(r["e2"]).v1, m.edge(r["e2"]).v2) == (r["a"], r["b"])
    e3 = m.edge(r["e3"])
    assert (e3.u1, e3.u2) == (0.0, PI) and e3.v1 != e3.v2
    e4 = m.edge(r["e4"])
    assert (e4.v1, e4.v2) == (r["p"], r["q"]) and (e4.u1, e4.u2) == (0.0, PI / 2)
    assert m.edge(r["e5"]).v1 == m.edge(r["e5"]).v2
    assert (m.edge(r["e6"]).u1, m.edge(r["e6"]).u2) == (0.0, 2.0)
    assert m.edge(r["d"]).degenerate and m.edge(r["d"]).curve is None
    assert m.edge(r["d"]).v1 == m.edge(r["d"]).v2 == r["a"]
    raises(BE.unbounded_curve, brep.make_edge, m, gbs.Line3d([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]))
    raises(BE.degenerate_edge, brep.make_edge, m, [0.0, 0.0, 0.0], [0.0, 0.0, 1e-7])
    raises(BE.invalid_tolerance, brep.make_vertex, m, [0.0, 0.0, 0.0], tol=0.0)
    # an end of the curve away from the vertex given
    raises(BE.vertex_off_curve, brep.make_edge, m, gbs.EllipseCurve(1.0, 1.0, Z_UP, 0.0, PI), 0.0, PI, r["q"], r["p"])
    raises(BE.invalid_bounds, brep.make_edge, m, gbs.EllipseCurve(1.0, 1.0, Z_UP, 0.0, PI), 0.0, 4.0)
    gone = brep.make_vertex(m, [9.0, 9.0, 9.0])
    m.erase(gone)
    raises(BE.invalid_id, brep.make_edge, m, gone, r["a"])
    # the default options of the faces
    o = brep.MakeFaceOptions()
    assert (o.tol, o.pcurve_tol, o.pcurve_degree, o.n_samples_min, o.n_samples_max, o.sense) == (1e-6, 1e-5, 3, 9, 1025, F)
    # a degenerate edge in a wire
    raises(BE.degenerate_edge_in_wire, brep.make_wire, m, [r["d"]])

    # wires
    r = wires()
    m = r["m"]
    wire = m.wire(r["w"])
    assert wire.closed and brep.is_closed(m, r["w"])
    assert [(c.edge, c.orient) for c in wire.coedges] == [(r["bottom"], F), (r["right"], F), (r["top"], R), (r["left"], F)]
    assert all(c.pcurve is None for c in wire.coedges)
    side = m.wire(r["side"])
    assert len(side.coedges) == 4 and side.closed
    raises(BE.duplicate_edge, brep.make_wire_ordered, m, [(r["seam"], F), (r["seam"], F)])
    # make_wire: edges that do not chain, three edges at a vertex
    m2 = brep.Model()
    x = brep.make_edge(m2, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    y = brep.make_edge(m2, [5.0, 0.0, 0.0], [6.0, 0.0, 0.0])
    raises(BE.disconnected, brep.make_wire, m2, [x, y])
    star = [brep.make_edge(m2, [0.0, 0.0, 0.0], p) for p in ([1.0, 1.0, 0.0], [0.0, 1.0, 1.0], [1.0, 0.0, 1.0])]
    counts = m2.count(T.Vertex)
    raises(BE.branching, brep.make_wire, m2, star)
    assert m2.count(T.Vertex) == counts  # the model is unchanged
    raises(BE.empty_input, brep.make_wire, m2, [])
    # an open chain is a valid open wire
    w_open = brep.make_wire(m2, [x])
    assert not m2.wire(w_open).closed and brep.is_chained(m2, w_open)
    # the face of the cylinder side: a Forward use
    cyl = gbs.CylindricalSurface(r["radius"], Z_UP, [0.0, 2 * PI, 0.0, r["h"]])
    use = brep.make_face_use(m, cyl, r["side"])
    assert use.orient == F and brep.check(m, use.face).ok()

    # natural faces: the table of the chapter
    r = natural_faces()
    m = r["m"]
    table = {"plane": (4, 4, 0, 0), "cylinder": (2, 3, 1, 0), "cone": (2, 3, 1, 1), "sphere": (2, 3, 1, 2), "torus": (1, 2, 2, 0)}
    closed_shell = {"plane": False, "cylinder": False, "cone": False, "sphere": True, "torus": True}
    for name, f in r["faces"].items():
        assert topology(m, f) == table[name], (name, topology(m, f))
        assert m.face(f).natural_bounds and brep.check(m, f).ok()
        assert len(m.face(f).wires) == 1 and len(m.wire(m.face(f).wires[0]).coedges) == 4
        sh = brep.sew(m, [f]).shells[0]
        assert brep.is_closed(m, sh) == closed_shell[name], name
    # the cone: the degenerate edge is its apex
    cone_face = r["faces"]["cone"]
    apex = [e for e in brep.explore_edges(m, cone_face) if m.edge(e).degenerate][0]
    assert max(abs(c) for c in m.vertex(m.edge(apex).v1).pnt[:2]) < 1e-12
    assert abs(m.vertex(m.edge(apex).v1).pnt[2] + math.sqrt(3.0)) < 1e-12
    # no surface
    raises(BE.null_surface, brep.make_face, m, None)

    # trimmed faces
    r = trimmed_faces()
    m = r["m"]
    plate = m.face(r["plate"])
    assert [brep.uv_signed_area(m, w) > 0 for w in plate.wires] == [True, False, False]
    assert not plate.natural_bounds and list(plate.wires) == [r["outer"], r["disk"], r["triangle"]]
    assert brep.check(m, r["plate"]).ok()
    # straight edges on a gbs.Plane: exact pcurves; the circle: projected
    for w in (r["outer"], r["triangle"]):
        assert all(m.edge(ce.edge).tol == 1e-6 for ce in m.wire(w).coedges)
    assert m.edge(m.wire(r["disk"]).coedges[0].edge).tol > 1e-6
    # the area of the plate in (u, v) = (x, y): 12 - pi 0.36 - 0.7 (the circle: within 3 % with 16 points)
    assert abs(brep.uv_signed_area(m, r["outer"]) - 12.0) < 1e-9
    assert abs(brep.uv_signed_area(m, r["triangle"]) + 0.7) < 1e-9
    assert abs(brep.uv_signed_area(m, r["disk"], 2048) + PI * 0.36) < 1e-4
    window = m.face(r["window"])
    assert len(window.wires) == 2 and brep.check(m, r["window"]).ok()
    for w in window.wires:
        for ce in m.wire(w).coedges:
            assert type(m.edge(ce.edge).curve).__name__ == "CurveOnSurface3d"
            assert m.edge(ce.edge).tol == 1e-6  # exact pcurves: no deviation
    assert r["use"].orient == R and brep.check(m, r["use"].face).ok()
    # make_face turned the clockwise wire: order and senses reversed
    assert brep.uv_signed_area(m, r["clockwise"]) > 0
    assert all(ce.orient == R for ce in m.wire(r["clockwise"]).coedges)
    loose = m.edge(m.wire(r["loose"]).coedges[0].edge).tol
    assert 2.6e-6 < loose < 2.7e-6, loose
    assert m.edge(m.wire(r["tight"]).coedges[0].edge).tol == 1e-6
    assert r["rim_free"]
    # the open directions of the elementary surfaces are not bounded: a plane, a cylinder and a
    # cone along v grow a copy of their box to the wire, a tenth of its extent on each side
    unit, big, small = r["unit"], m.face(r["big"]), m.face(r["small"])
    assert big.surface is not unit and small.surface is unit and unit.bounds() == [0.0, 1.0, 0.0, 1.0]
    assert np.allclose(big.surface.bounds(), [-0.4, 4.4, -0.3, 3.3], atol=1e-12)
    assert brep.check(m, r["big"]).ok() and abs(brep.uv_signed_area(m, big.wires[0]) - 12.0) < 1e-9
    message = lambda call, *args: str(raises(BE.edge_off_surface, call, *args))
    text = "edge beyond the bounds of the surface"
    assert text in message(brep.make_face, m, r["patch"], circle_wire(m, 0.2, [[1.0, 0.5, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]))
    cyl = gbs.CylindricalSurface(1.0, Z_UP)               # v in [0, 1]
    ring = brep.make_face(m, cyl, polygon_on_cylinder(m, 1.0, 0.5, 1.5))
    assert m.face(ring).surface is not cyl and brep.check(m, ring).ok()
    assert m.face(ring).surface.bounds()[3] > 1.5 and cyl.bounds() == [0.0, 2 * PI, 0.0, 1.0]
    half = gbs.CylindricalSurface(1.0, Z_UP, [0.0, PI, 0.0, 1.0])   # an angle bounded: closed direction
    assert text in message(brep.make_face, m, half, polygon_on_cylinder(m, 1.0, 0.2, 0.8, 4.0, 5.0))
    cone = gbs.ConicalSurface(1.0, math.radians(30.0), Z_UP)        # its apex at v = -1.73
    z = -2.5                                                        # beyond the apex
    rr = abs(1.0 + z * math.tan(math.radians(30.0)))
    assert text in message(brep.make_face, m, cone, circle_wire(m, rr, [[0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]))
    # options out of their range
    w = circle_wire(m, 0.5, Z_UP)
    raises(BE.invalid_options, brep.make_face, m, r["plane"], w, options=brep.MakeFaceOptions(pcurve_degree=0))
    raises(BE.invalid_tolerance, brep.make_face, m, r["plane"], w, options=brep.MakeFaceOptions(pcurve_tol=0.0))
    # an open wire; a wire bounding a face already
    open_wire = brep.make_wire(m, [brep.make_edge(m, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0])])
    raises(BE.wire_not_closed, brep.make_face, m, r["plane"], open_wire)
    raises(BE.wire_in_use, brep.make_face, m, r["plane"], r["outer"])
    # an edge off the surface; an edge across the seam of a cylinder
    cyl = gbs.CylindricalSurface(1.0, Z_UP, [0.0, 2 * PI, 0.0, 2.0])
    raises(BE.edge_off_surface, brep.make_face, m, cyl, circle_wire(m, 2.0, Z_UP))
    arc = gbs.EllipseCurve(1.0, 1.0, Z_UP, -PI / 4, PI / 4)
    across = brep.make_wire(m, [brep.make_edge(m, arc), brep.make_edge(m, list(arc.value(PI / 4)), list(arc.value(-PI / 4)))])
    raises(BE.crosses_seam, brep.make_face, m, cyl, across)

    # sewing and solids
    r = sewing()
    m = r["m"]
    rep = r["report"]
    assert r["volume_after_sew"] < 0
    assert len(rep.merged) == 12 and len(rep.shells) == 1 and rep.free_edges == [] and rep.orientable
    assert brep.is_closed(m, r["outer"]) and brep.is_manifold(m, r["outer"])
    assert len(brep.explore_edges(m, r["outer"])) == 12 and len(brep.explore_vertices(m, r["outer"])) == 8
    assert all(s < a for s, a in rep.merged)  # the survivor is the smaller id
    assert math.isclose(brep.signed_volume(m, r["outer"]), 27.0, rel_tol=1e-12)
    assert math.isclose(brep.signed_volume(m, r["inner"]), -1.0, rel_tol=1e-12)
    assert brep.check(m, r["hollow"]).ok() and list(m.solid(r["hollow"]).voids) == [r["inner"]]
    assert len(r["sewn"].merged) == 1
    assert 4e-4 <= m.edge(r["survivor"]).tol < 4.1e-4
    for v in (m.edge(r["survivor"]).v1, m.edge(r["survivor"]).v2):
        assert m.vertex(v).tol >= m.edge(r["survivor"]).tol
    cap = r["capsule"]
    assert len(cap.faces) == 3 and len(cap.report.merged) == 2 and cap.report.free_edges == []
    exact = PI * r["r"] ** 2 * r["h"] + 4.0 / 3.0 * PI * r["r"] ** 3
    assert math.isclose(brep.signed_volume(m, cap.shell), exact, rel_tol=1e-12)
    assert brep.check(m, r["pill"]).ok()
    assert [len(f(m, r["pill"])) for f in (brep.explore_faces, brep.explore_edges, brep.explore_vertices)] == [3, 7, 4]
    assert len(brep.explore_solids(m, r["both"])) == 2
    # make_solid: an open shell, a shell turned inwards is turned outwards
    m3 = brep.Model()
    inward = brep.sew(m3, cube_faces(m3, [0.0, 0.0, 0.0], 1.0)).shells[0]
    if brep.signed_volume(m3, inward) > 0:  # sew orients the faces relatively only
        sh = m3.shell(inward)
        sh.faces = [brep.FaceUse(fu.face, brep.reverse(fu.orient)) for fu in sh.faces]
        m3.set_shell(inward, sh)
    assert brep.signed_volume(m3, inward) < 0
    brep.make_solid(m3, inward)
    assert math.isclose(brep.signed_volume(m3, inward), 1.0, rel_tol=1e-12)
    raises(BE.empty_input, brep.sew, m3, [])
    # a shell with a face turned against its neighbours is refused by make_solid
    m4 = brep.Model()
    shell = brep.sew(m4, cube_faces(m4, [0.0, 0.0, 0.0], 1.0)).shells[0]
    sh = m4.shell(shell)
    sh.faces = [brep.FaceUse(sh.faces[0].face, brep.reverse(sh.faces[0].orient))] + list(sh.faces[1:])
    m4.set_shell(shell, sh)
    assert not brep.is_orientable(m4, shell)
    raises(BE.shell_not_orientable, brep.make_solid, m4, shell)
    # make_solid does not check that a cavity is inside: check does
    m5 = brep.Model()
    big = brep.sew(m5, cube_faces(m5, [0.0, 0.0, 0.0], 3.0)).shells[0]
    away = brep.sew(m5, cube_faces(m5, [10.0, 10.0, 10.0], 1.0)).shells[0]
    s5 = brep.make_solid(m5, big, [away])
    assert brep.check(m5, s5).has(brep.Issue.void_outside_outer, away)
    # make_compound: nested, empty, members kept as given
    c1 = brep.make_compound(m5, [])
    c2 = brep.make_compound(m5, [s5, s5, c1])
    assert list(m5.compound(c2).shapes) == [s5, s5, c1] and len(brep.explore_solids(m5, c2)) == 1
    dead = brep.make_compound(m5, [s5])
    m5.erase(dead)
    raises(BE.invalid_id, brep.make_compound, m5, [dead])
    lid_m = brep.Model()
    lid = brep.sew(lid_m, cube_faces(lid_m, [5.0, 0.0, 0.0], 1.0)[:5]).shells[0]
    raises(BE.shell_not_closed, brep.make_solid, lid_m, lid)
    assert lid_m.count(T.Solid) == 0
    apart = brep.Model()
    raises(BE.disconnected, brep.sewn_shell, apart, [gbs.Plane(Z_UP, [0.0, 1.0, 0.0, 1.0]), gbs.Plane(Z_UP, [2.0, 3.0, 0.0, 1.0])])
    assert apart.empty()

    # the elementary solids
    r = elementary()
    m = r["m"]
    exact = {"box": 3.0, "cylinder": PI * 0.75 ** 2 * 2.0, "cone": PI / 3.0 * 2.0, "sphere": 4.0 / 3.0 * PI,
             "torus": 2.0 * PI ** 2 * 1.5 * 0.4 ** 2}
    faces = {"box": 6, "cylinder": 3, "cone": 2, "sphere": 1, "torus": 1}
    for name, s in r["solids"].items():
        assert brep.check(m, s).ok(), name
        assert len(brep.explore_faces(m, s)) == faces[name], name
        volume = brep.signed_volume(m, m.solid(s).outer)
        assert math.isclose(volume, exact[name], rel_tol=1e-7), (name, volume)
    kinds = {name: sorted({type(m.face(f).surface).__name__ for f in brep.explore_faces(m, s)}) for name, s in r["solids"].items()}
    assert kinds == {"box": ["Plane"], "cylinder": ["CylindricalSurface", "Plane"], "cone": ["BSSurfaceRational3d", "ConicalSurface"],
                     "sphere": ["SphericalSurface"], "torus": ["ToroidalSurface"]}, kinds


# ---------------------------------------------------------------------------- figures
SEAM_COLOR = "#d62728"
POLE_COLOR = "#f5c400"
FACE_COLOR = "#a6bddb"


def _seams(m, face):
    uses = Counter(ce.edge for w in m.face(face).wires for ce in m.wire(w).coedges)
    return [e for e in brep.explore_edges(m, face) if uses[e] == 2]


def _grid(shape):
    """An off-screen plotter of several views."""
    import pyvista as pv

    import _render as rd

    p = pv.Plotter(off_screen=True, window_size=rd.SIZE, shape=shape, border=False)
    p.set_background("white")
    return p


def _view(p, direction, zoom=1.0, up=(0.0, 0.0, 1.0)):
    """The camera looking at the scene from `direction`."""
    p.view_vector(direction, viewup=up)
    p.reset_camera()
    p.camera.zoom(zoom)


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    fine = brep.MeshOptions(deflection=0.003)

    # natural faces: the seams in red, the degenerate edges (poles, apex) as yellow points
    r = natural_faces()
    m = r["m"]
    p = _grid((2, 3))
    for k, (name, f) in enumerate(r["faces"].items()):
        p.subplot(k // 3, k % 3)
        rd.add_shape(p, m, f, color=FACE_COLOR, options=fine)
        for e in _seams(m, f):
            p.add_mesh(rd.edge_lines(m, e, seams=True), color=SEAM_COLOR, line_width=8, render_lines_as_tubes=True)
        for e in brep.explore_edges(m, f):
            if m.edge(e).degenerate:
                p.add_mesh(pv.Sphere(radius=0.11, center=m.vertex(m.edge(e).v1).pnt), color=POLE_COLOR, lighting=False)
        v, n, s, d = topology(m, f)
        p.add_text(f"{name}\nvertices {v}, edges {n}\nseams {s}, degenerate {d}", font_size=11, color="black")
        _view(p, (1.0, -0.35, 0.55), zoom=0.95)
    p.subplot(1, 2)
    p.add_text("black: edges\nred: seam, an edge used twice\nyellow: degenerate edge", position="upper_left",
               font_size=11, color="black")
    rd.save(p, out / "bd_natural.png")

    # trimmed faces: a plate with two holes, a window on a cylinder from 2D loops
    r = trimmed_faces()
    m = r["m"]
    p = _grid((1, 2))
    p.subplot(0, 0)
    rd.add_shape(p, m, r["plate"], color=rd.PALETTE[0], options=fine)
    p.add_text("make_face: a plane, an outer wire, two holes", font_size=10, color="black")
    p.view_xy()
    p.reset_camera()
    p.camera.zoom(1.05)
    p.subplot(0, 1)
    rd.add_shape(p, m, r["window"], color=rd.PALETTE[1], options=fine)
    p.add_text("make_face_from_pcurves: a cylinder, 2D loops", font_size=10, color="black")
    _view(p, (-0.45, 1.0, 0.35), zoom=1.0)
    rd.save(p, out / "bd_trimmed.png")

    # sewing: six faces apart, then the solid (outer transparent, its cavity inside)
    r = sewing()
    m = r["m"]
    p = _grid((1, 2))
    p.subplot(0, 0)
    centre = np.array([1.5, 1.5, 1.5])
    for k, f in enumerate(r["faces"]):
        poly, _ = rd.face_polydata(m, f)
        lines = rd.edge_lines(m, f)
        shift = np.asarray(poly.center) - centre
        shift = 0.35 * shift / np.linalg.norm(shift)
        p.add_mesh(poly.translate(shift), color=rd.PALETTE[k % len(rd.PALETTE)], **rd.SHADE, **rd.LIGHTING)
        p.add_mesh(lines.translate(shift), color="#222222", line_width=2)
    p.add_text("six faces: 24 edges, 24 vertices", font_size=10, color="black")
    rd.frame(p, zoom=1.0)
    p.subplot(0, 1)
    rd.add_shape(p, m, r["outer"], opacity=0.3, color=rd.PALETTE[0])
    rd.add_shape(p, m, r["inner"], color=rd.PALETTE[1])
    p.add_text("sewn: 12 edges, 8 vertices; a cavity", font_size=10, color="black")
    rd.frame(p, zoom=1.0)
    rd.save(p, out / "bd_sewing.png")

    # the five elementary solids in one scene
    r = elementary()
    m = r["m"]
    p = rd.plotter()
    places = {"box": (-1.0, 0.0), "cylinder": (3.25, 0.75), "cone": (6.5, 0.75), "sphere": (0.0, -3.5),
              "torus": (5.0, -3.5)}
    for name, s in r["solids"].items():
        x, y = places[name]
        shift = (x, y, 0.0)
        poly, _ = rd.face_polydata(m, s, fine)
        rgb = np.array([[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in rd.PALETTE], dtype=np.uint8)
        poly.cell_data["rgb"] = rgb[poly.cell_data["face"] % len(rd.PALETTE)]
        p.add_mesh(poly.translate(shift), scalars="rgb", rgb=True, **rd.SHADE, **rd.LIGHTING)
        lines = rd.edge_lines(m, s)
        if lines is not None:  # (the sphere and the torus have only seams and poles)
            p.add_mesh(lines.translate(shift), color="#222222", line_width=2)
    _view(p, (0.25, -1.0, 0.55), zoom=1.45)
    rd.save(p, out / "bd_elementary.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
