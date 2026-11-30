"""Sweeps of the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/05_sweeps.md`.

    python sweeps.py            # runs the examples and checks their results
    python sweeps.py --render   # also renders the figures of the chapter

A drilled plate is extruded (`make_prism`); a planar profile is turned around an axis, completely
then by three quarters of a turn (`make_revolution`); a square with a hole is turned into a ring
with a cavity; disks and squares are swept along an elbow, a helix and a closed path
(`make_pipe`).
"""
from __future__ import annotations

import argparse
import collections
import math
import pathlib

import pygbs.gbs as gbs

brep = gbs.brep

# [axes]
# the plane y = 0, its parameters (u, v) along x and z: [origin, normal, x]
XZ = [[0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]]
Z_AXIS = ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])  # origin, direction
# [/axes]


def plate_with_hole(m, length, width, radius):
    """The rectangle [0, length] x [0, width] of the plane z = 0, with a
    hole of `radius` at its centre."""
    corners = [[0.0, 0.0, 0.0], [length, 0.0, 0.0],
               [length, width, 0.0], [0.0, width, 0.0]]
    v = [brep.make_vertex(m, p) for p in corners]
    outer = brep.make_wire(m, [brep.make_edge(m, v[i], v[(i + 1) % 4])
                               for i in range(4)])
    frame = [[length / 2, width / 2, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    vc = brep.make_vertex(m, list(circle.value(0.0)))
    hole = brep.make_wire(
        m, [brep.make_edge(m, circle, 0.0, 2.0 * math.pi, vc, vc)])
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-1.0, length + 1.0, -1.0, width + 1.0])
    return brep.make_face(m, plane, outer, [hole])


def arc(m, center, radius, t1, t2, v1, v2):
    """The arc of circle of the plane y = 0 from the angle t1 to t2 (0
    along x, pi / 2 along z), between the vertices v1 and v2."""
    frame = [center, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, t1, t2)
    return brep.make_edge(m, circle, t1, t2, v1, v2)


def knob_profile(m):
    """A profile of the half plane x >= 0 of the plane y = 0, its last
    side on the z axis."""
    points = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.0, 1.0],
              [1.5, 0.0, 1.5], [1.0, 0.0, 2.5], [0.0, 0.0, 3.5]]
    v = [brep.make_vertex(m, p) for p in points]
    edges = [
        brep.make_edge(m, v[0], v[1]),         # normal to the axis
        brep.make_edge(m, v[1], v[2]),         # parallel to the axis
        arc(m, [1.5, 0.0, 1.0], 0.5, 0.0, math.pi / 2, v[2], v[3]),
        brep.make_edge(m, v[3], v[4]),         # oblique
        arc(m, [0.0, 0.0, 2.5], 1.0, 0.0, math.pi / 2, v[4], v[5]),
        brep.make_edge(m, v[5], v[0]),         # on the axis
    ]
    return brep.make_face(m, gbs.Plane(XZ, [-5.0, 5.0, -5.0, 5.0]),
                          brep.make_wire(m, edges))


def square_with_hole(m):
    """The square [1, 3] x [-1, 1] of the plane y = 0 (in x and z), with
    a hole of radius 0.5 at its centre."""
    corners = [[1.0, 0.0, -1.0], [3.0, 0.0, -1.0],
               [3.0, 0.0, 1.0], [1.0, 0.0, 1.0]]
    v = [brep.make_vertex(m, p) for p in corners]
    outer = brep.make_wire(m, [brep.make_edge(m, v[i], v[(i + 1) % 4])
                               for i in range(4)])
    vc = brep.make_vertex(m, [2.5, 0.0, 0.0])
    hole = brep.make_wire(
        m, [arc(m, [2.0, 0.0, 0.0], 0.5, 0.0, 2.0 * math.pi, vc, vc)])
    return brep.make_face(m, gbs.Plane(XZ, [-5.0, 5.0, -5.0, 5.0]),
                          outer, [hole])


def surface_kinds(m, shape):
    """How many faces of `shape` lie on each kind of surface."""
    return collections.Counter(type(m.face(f).surface).__name__
                               for f in brep.explore_faces(m, shape))


def disk(m, center, normal, x, radius):
    """The disk of `radius` at `center`, normal to `normal`; `x` is a
    direction of its plane."""
    frame = [center, normal, x]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    edge = brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)
    r = 2.0 * radius
    return brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]),
                          brep.make_wire(m, [edge]))


def elbow(m):
    """A segment up z, a quarter of circle of radius 2, a segment
    along x: a G1 wire."""
    up = brep.make_edge(m, [0.0, 0.0, 0.0], [0.0, 0.0, 3.0])
    frame = [[2.0, 0.0, 3.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]
    bend = brep.make_edge(
        m, gbs.EllipseCurve(2.0, 2.0, frame, 0.0, math.pi / 2))
    along = brep.make_edge(m, [2.0, 0.0, 5.0], [6.0, 0.0, 5.0])
    return brep.make_wire(m, [up, bend, along])


def helix(m, turns, radius, pitch, n=96):
    """A helix around z from (radius, 0, 0): a B-spline through n + 1 of
    its points."""
    points = []
    for i in range(n + 1):
        a = 2.0 * math.pi * turns * i / n
        points.append([radius * math.cos(a), radius * math.sin(a),
                       pitch * a / (2.0 * math.pi)])
    curve = gbs.interpolate_cn(points, 3, gbs.KnotsCalcMode.CHORD_LENGTH)
    return brep.make_edge(m, curve)


def square(m, center, x, y, half):
    """The square of side 2 half at `center`, its sides along the unit
    vectors x and y."""
    c = [[center[k] + sx * half * x[k] + sy * half * y[k] for k in range(3)]
         for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    v = [brep.make_vertex(m, p) for p in c]
    wire = brep.make_wire(m, [brep.make_edge(m, v[i], v[(i + 1) % 4])
                              for i in range(4)])
    normal = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2],
              x[0] * y[1] - x[1] * y[0]]
    return brep.make_face(m, gbs.Plane([center, normal, x],
                                       [-2.0, 2.0, -2.0, 2.0]), wire)


def stadium(m):
    """Two half circles of radius 3 joined by two segments of length 4,
    in the plane z = 0: a closed G1 wire."""
    v = [brep.make_vertex(m, p) for p in ([4.0, -3.0, 0.0], [4.0, 3.0, 0.0],
                                          [0.0, 3.0, 0.0], [0.0, -3.0, 0.0])]
    right = gbs.EllipseCurve(3.0, 3.0, [[4.0, 0.0, 0.0], [0.0, 0.0, 1.0],
                                        [0.0, -1.0, 0.0]], 0.0, math.pi)
    left = gbs.EllipseCurve(3.0, 3.0, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0],
                                       [0.0, 1.0, 0.0]], 0.0, math.pi)
    return brep.make_wire(m, [
        brep.make_edge(m, right, 0.0, math.pi, v[0], v[1]),
        brep.make_edge(m, v[1], v[2]),
        brep.make_edge(m, left, 0.0, math.pi, v[2], v[3]),
        brep.make_edge(m, v[3], v[0])])


def volume(m, solid, n=128):
    """Volume of a solid: its outer shell and its cavities (negative)."""
    s = m.solid(solid)
    shells = [s.outer, *s.voids]
    return sum(brep.signed_volume(m, shell, n) for shell in shells)


HELIX = dict(turns=2.0, radius=2.0, pitch=1.5)


def tutorial():
    """The steps of the chapter, in order; returns what the figures and the
    checks need."""
    # [prism]
    m = brep.Model()
    plate = plate_with_hole(m, 4.0, 3.0, 0.6)
    sweep = brep.make_prism(m, plate, [0.0, 0.0, 0.5])
    part = brep.explore_solids(m, sweep.shape)[0]
    print(surface_kinds(m, part))   # Plane: 6, CylindricalSurface: 1
    print(sweep.approximated, sweep.deviation)       # 0 0.0
    print(volume(m, part))          # 5.434513..., (12 - 0.36 pi) 0.5
    # [/prism]

    # [kinds]
    e = brep.make_edge(m, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    print(brep.make_prism(m, e, [0.0, 0.0, 1.0]).shape)      # FaceId(...)
    f = brep.make_edge(m, [1.0, 0.0, 0.0], [1.0, 1.0, 0.0])
    w = brep.make_wire(m, [e, f])
    print(brep.make_prism(m, w, [0.0, 0.0, 1.0]).shape)      # ShellId(...)
    # [/kinds]

    # [oblique]
    leaning = brep.make_prism(m, plate, [0.3, 0.0, 0.5])
    print(surface_kinds(m, leaning.shape))
    # Plane: 4, BSSurface3d: 2, BSSurfaceRational3d: 1
    # [/oblique]

    # [revolution]
    profile = knob_profile(m)
    knob = brep.make_revolution(m, profile, *Z_AXIS)  # angle 2 pi
    solid = brep.explore_solids(m, knob.shape)[0]
    print(surface_kinds(m, solid))
    # Plane, CylindricalSurface, ToroidalSurface, ConicalSurface,
    # SphericalSurface: 1 each
    print(volume(m, solid))                            # 25.281596...
    # [/revolution]

    # [disk_fillet]
    # the circle between the disk at the bottom and the cylinder
    rim = next(e for e in brep.explore_edges(m, solid)
               if m.edge(e).v1 == m.edge(e).v2
               and m.vertex(m.edge(e).v1).pnt[2] == 0.0)
    footed = brep.fillet(m, solid, [rim], 0.2)
    print(brep.check(m, footed).ok())                  # True
    # [/disk_fillet]

    # [partial]
    turned = brep.make_revolution(m, profile, *Z_AXIS, 1.5 * math.pi)
    three_quarters = brep.explore_solids(m, turned.shape)[0]
    print(surface_kinds(m, three_quarters)["Plane"])   # 3: the base, the ends
    print(volume(m, three_quarters) / volume(m, solid))   # 0.75
    # [/partial]

    # [cavity]
    section = square_with_hole(m)
    ring = brep.make_revolution(m, section, *Z_AXIS)
    hollow = brep.explore_solids(m, ring.shape)[0]
    print(len(m.solid(hollow).voids))                  # 1: a torus inside
    print(volume(m, hollow))       # 40.395878..., 2 pi 2 (4 - pi / 4)
    # [/cavity]

    # [elbow]
    bend = elbow(m)
    pipe = brep.make_pipe(m, disk(m, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0],
                                  [1.0, 0.0, 0.0], 0.5), bend)
    bent = brep.explore_solids(m, pipe.shape)[0]
    print(surface_kinds(m, bent))
    # CylindricalSurface: 2, Plane: 2, ToroidalSurface: 1
    print(pipe.approximated)                           # 0
    print(volume(m, bent))         # 7.965188..., pi 0.5^2 (3 + pi + 4)
    # [/elbow]

    # [helix]
    coil = helix(m, **HELIX)
    start = [2.0, 0.0, 0.0]
    t = [0.0, 2.0, 1.5 / (2.0 * math.pi)]       # tangent at the start
    n = math.hypot(*t)
    x, y = [1.0, 0.0, 0.0], [0.0, t[2] / n, -t[1] / n]
    spiral = {}
    for frame in (brep.PipeFrame.RotationMinimizing,
                  brep.PipeFrame.FixedBinormal):
        options = brep.PipeOptions(frame=frame, binormal=[0.0, 0.0, 1.0])
        spiral[frame] = brep.make_pipe(m, square(m, start, x, y, 0.2),
                                       coil, options)
        print(spiral[frame].approximated)          # 4: the four sides
        print(spiral[frame].deviation < options.approx_tol)    # True
    # [/helix]

    # [closed]
    loop = stadium(m)
    tube = brep.make_pipe(m, disk(m, [4.0, -3.0, 0.0], [1.0, 0.0, 0.0],
                                  [0.0, 1.0, 0.0], 0.5), loop)
    closed_tube = brep.explore_solids(m, tube.shape)[0]
    print(surface_kinds(m, closed_tube))
    # ToroidalSurface: 2, CylindricalSurface: 2 (no caps)
    # [/closed]

    # [errors]
    corner = brep.make_wire(m, [
        brep.make_edge(m, [0.0, 0.0, 0.0], [0.0, 0.0, 2.0]),
        brep.make_edge(m, [0.0, 0.0, 2.0], [2.0, 0.0, 2.0])])
    try:
        brep.make_pipe(m, disk(m, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0],
                               [1.0, 0.0, 0.0], 0.5), corner)
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration
    # [/errors]

    return dict(m=m, plate=plate, part=part, sweep=sweep, leaning=leaning, profile=profile, solid=solid, footed=footed,
                three_quarters=three_quarters, section=section, hollow=hollow, pipe=pipe, bent=bent,
                bend=bend, coil=coil, spiral=spiral, loop=loop, ring=closed_tube, corner=corner)


def counts(m):
    T = brep.ShapeType
    return [m.count(t) for t in (T.Vertex, T.Edge, T.Face, T.Wire, T.Shell, T.Solid)]


def refused(m, call, code):
    """`call` raises BRepError with `code` and leaves the model as it was."""
    before = counts(m)
    try:
        call()
    except brep.BRepError as error:
        assert error.code == code, (error.code, code)
        assert counts(m) == before
        return
    raise AssertionError("not refused")


def verify():
    """Runs the chapter and checks every result it states."""
    r = tutorial()
    m = r["m"]
    E = brep.BuildErrc
    # prism of the drilled plate
    part = r["part"]
    assert brep.check(m, part).ok()
    assert surface_kinds(m, part) == {"Plane": 6, "CylindricalSurface": 1}
    assert r["sweep"].approximated == 0 and r["sweep"].deviation == 0.0
    assert math.isclose(volume(m, part), (12.0 - 0.36 * math.pi) * 0.5, rel_tol=1e-8)
    # an edge gives a face, a wire a shell, a face a solid
    e = brep.make_edge(m, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    assert isinstance(brep.make_prism(m, e, [0.0, 0.0, 1.0]).shape, brep.FaceId)
    w = brep.make_wire(m, [e, brep.make_edge(m, [1.0, 0.0, 0.0], [1.0, 1.0, 0.0])])
    shell = brep.make_prism(m, w, [0.0, 0.0, 1.0]).shape
    assert isinstance(shell, brep.ShellId) and len(brep.explore_faces(m, shell)) == 2
    assert isinstance(r["sweep"].shape, brep.SolidId)
    # oblique prism: planes only for the segments normal to the direction
    leaning = r["leaning"]
    assert surface_kinds(m, leaning.shape) == {"Plane": 4, "BSSurface3d": 2, "BSSurfaceRational3d": 1}
    assert brep.check(m, leaning.shape).ok() and leaning.approximated == 0
    assert math.isclose(volume(m, brep.explore_solids(m, leaning.shape)[0]), (12.0 - 0.36 * math.pi) * 0.5, rel_tol=1e-8)
    # revolution of the knob: one face per edge off the axis, exact surfaces
    solid = r["solid"]
    assert brep.check(m, solid).ok()
    assert surface_kinds(m, solid) == {"Plane": 1, "CylindricalSurface": 1, "ToroidalSurface": 1,
                                       "ConicalSurface": 1, "SphericalSurface": 1}
    torus = math.pi * (0.5 * 1.5**2 + 3.0 * math.pi * 0.25 / 4.0 + (0.125 - 0.125 / 3.0))
    exact = 4.0 * math.pi + torus + math.pi * (1.5**2 + 1.5 + 1.0) / 3.0 + 2.0 / 3.0 * math.pi
    assert math.isclose(volume(m, solid), exact, rel_tol=1e-9)
    # the circle at the foot of the knob filleted (a contact crossing the seam of a B-spline disk was
    # refused): the spandrel of 0.2 turned round the axis at its centroid (Pappus)
    footed, rr = r["footed"], 0.2
    centroid = 2.0 - rr * (10.0 - 3.0 * math.pi) / (12.0 - 3.0 * math.pi)
    assert brep.check(m, footed).ok() and len(brep.explore_faces(m, footed)) == 6
    assert math.isclose(volume(m, footed), exact - 2.0 * math.pi * centroid * (1.0 - math.pi / 4.0) * rr * rr,
                        rel_tol=1e-8)
    tq = r["three_quarters"]
    assert brep.check(m, tq).ok() and surface_kinds(m, tq)["Plane"] == 3  # a sector, two ends
    assert len(brep.explore_faces(m, tq)) == 7
    assert math.isclose(volume(m, tq), 0.75 * exact, rel_tol=1e-9)
    # a face with a hole turned completely: a cavity; by half a turn: none
    hollow = r["hollow"]
    assert brep.check(m, hollow).ok() and len(m.solid(hollow).voids) == 1
    assert surface_kinds(m, hollow) == {"Plane": 2, "CylindricalSurface": 2, "ToroidalSurface": 1}  # two annuli
    assert math.isclose(volume(m, hollow), 2.0 * math.pi * 2.0 * (4.0 - math.pi / 4.0), rel_tol=1e-9)
    half = brep.explore_solids(m, brep.make_revolution(m, r["section"], *Z_AXIS, math.pi).shape)[0]
    assert len(m.solid(half).voids) == 0 and brep.check(m, half).ok()
    # pipes
    bent = r["bent"]
    assert brep.check(m, bent).ok() and r["pipe"].approximated == 0 and r["pipe"].deviation == 0.0
    assert surface_kinds(m, bent) == {"CylindricalSurface": 2, "Plane": 2, "ToroidalSurface": 1}
    assert math.isclose(volume(m, bent), math.pi * 0.25 * (7.0 + math.pi), rel_tol=1e-6)
    length = HELIX["turns"] * math.hypot(2.0 * math.pi * HELIX["radius"], HELIX["pitch"])
    for sweep in r["spiral"].values():
        s = brep.explore_solids(m, sweep.shape)[0]
        assert brep.check(m, s).ok() and sweep.approximated == 4 and 0.0 < sweep.deviation < 1e-5
        assert surface_kinds(m, s) == {"BSSurface3d": 4, "Plane": 2}
        assert math.isclose(volume(m, s), 0.16 * length, rel_tol=1e-5)
    # the end face of the square: level along the fixed binormal z (two pairs of corners at one
    # height), turned about the path by the rotation-minimizing frame
    def end_heights(sweep):
        s = brep.explore_solids(m, sweep.shape)[0]
        for f in brep.explore_faces(m, s):
            pts = [m.vertex(v).pnt for v in brep.explore_vertices(m, f)]
            if type(m.face(f).surface).__name__ == "Plane" and min(p[2] for p in pts) > 1.0:
                return sorted(p[2] for p in pts)
    z = end_heights(r["spiral"][brep.PipeFrame.FixedBinormal])
    assert abs(z[1] - z[0]) < 1e-6 and abs(z[3] - z[2]) < 1e-6
    z = end_heights(r["spiral"][brep.PipeFrame.RotationMinimizing])
    assert min(b - a for a, b in zip(z, z[1:])) > 0.02
    ring = r["ring"]
    assert brep.check(m, ring).ok() and len(brep.explore_faces(m, ring)) == 4
    assert surface_kinds(m, ring) == {"ToroidalSurface": 2, "CylindricalSurface": 2}
    assert math.isclose(volume(m, ring), math.pi * 0.25 * (8.0 + 6.0 * math.pi), rel_tol=1e-9)
    # an edge along a wire of several edges gives a shell, along one edge a face
    profile_edge = brep.make_edge(m, [0.3, 0.0, 0.0], [0.5, 0.0, 0.0])
    assert isinstance(brep.make_pipe(m, profile_edge, elbow(m)).shape, brep.ShellId)
    up = brep.make_edge(m, [0.0, 0.0, 0.0], [0.0, 0.0, 3.0])
    assert isinstance(brep.make_pipe(m, profile_edge, up).shape, brep.FaceId)
    # refusals, the model left as it was
    d = disk(m, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.5)
    refused(m, lambda: brep.make_pipe(m, d, r["corner"]), E.non_generic_configuration)
    refused(m, lambda: brep.make_pipe(m, d, up, brep.PipeOptions(frame=brep.PipeFrame.Frenet)), E.non_generic_configuration)
    refused(m, lambda: brep.make_pipe(m, d, up, brep.PipeOptions(frame=brep.PipeFrame.FixedBinormal)), E.invalid_bounds)
    refused(m, lambda: brep.make_pipe(m, d, up, brep.PipeOptions(approx_tol=0.0)), E.invalid_bounds)
    frame = [[2.0, 0.0, 3.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]
    bend = brep.make_edge(m, gbs.EllipseCurve(2.0, 2.0, frame, 0.0, math.pi / 2))  # radius of curvature 2
    big = disk(m, [0.0, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.5)
    refused(m, lambda: brep.make_pipe(m, big, bend), E.non_generic_configuration)
    refused(m, lambda: brep.make_prism(m, r["plate"], [0.0, 0.0, 0.0]), E.invalid_bounds)
    for angle in (0.0, 7.0):
        refused(m, lambda: brep.make_revolution(m, r["profile"], *Z_AXIS, angle), E.invalid_bounds)
    refused(m, lambda: brep.make_revolution(m, r["profile"], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]), E.invalid_bounds)
    on_axis = brep.make_edge(m, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    refused(m, lambda: brep.make_revolution(m, on_axis, *Z_AXIS), E.empty_input)
    # approx_tol of make_prism and make_revolution is not in the Python signatures
    for fn in (brep.make_prism, brep.make_revolution):
        assert "approx_tol" not in fn.__doc__
    assert "approx_tol" in brep.PipeOptions.__init__.__doc__


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = tutorial()
    m = r["m"]
    red = "#d62728"
    fine = brep.MeshOptions(deflection=0.002)

    def two_views():
        p = pv.Plotter(off_screen=True, window_size=rd.SIZE, shape=(1, 2), border=False)
        p.set_background("white")
        return p

    p = rd.plotter()
    rd.add_shape(p, m, r["part"], options=fine)
    rd.frame(p)
    rd.save(p, out / "sw_prism.png")

    # the profile and the axis, then the solid of revolution
    axis = pv.Line([0.0, 0.0, -0.5], [0.0, 0.0, 4.0])
    p = two_views()
    p.subplot(0, 0)
    rd.add_shape(p, m, r["profile"], color="#a6cee3")
    p.add_mesh(axis, color=red, line_width=4)
    p.view_xz()
    p.reset_camera()
    p.camera.zoom(1.1)
    p.subplot(0, 1)
    rd.add_shape(p, m, r["solid"], options=fine)
    p.add_mesh(axis, color=red, line_width=4)
    rd.frame(p, zoom=1.4)
    rd.save(p, out / "sw_revolution.png")

    # three quarters of a turn, seen from the missing quarter
    p = rd.plotter()
    rd.add_shape(p, m, r["three_quarters"], options=fine)
    p.camera_position = [(9.0, -9.0, 8.0), (0.0, 0.0, 1.5), (0.0, 0.0, 1.0)]
    p.reset_camera()
    p.camera.zoom(1.2)
    rd.save(p, out / "sw_partial.png")

    # the ring in transparency, its cavity in orange
    p = rd.plotter()
    rd.add_shape(p, m, m.solid(r["hollow"]).outer, opacity=0.3, color="#4e79a7", options=fine)
    rd.add_shape(p, m, m.solid(r["hollow"]).voids[0], color="#f28e2b", options=fine)
    rd.frame(p)
    rd.save(p, out / "sw_cavity.png")

    def with_path(p, shape, path, opacity=0.55):
        rd.add_shape(p, m, shape, opacity=opacity, options=fine)
        p.add_mesh(rd.edge_lines(m, path), color=red, line_width=5)

    p = rd.plotter()
    with_path(p, r["bent"], r["bend"])
    p.view_xz()
    p.camera.Elevation(25)
    p.camera.Azimuth(-30)
    p.reset_camera()
    p.camera.zoom(1.2)
    rd.save(p, out / "sw_elbow.png")

    p = two_views()
    for k, sweep in enumerate(r["spiral"].values()):
        p.subplot(0, k)
        with_path(p, sweep.shape, r["coil"], opacity=0.8)
        rd.frame(p, zoom=1.1)
    rd.save(p, out / "sw_helix.png")

    p = rd.plotter()
    with_path(p, r["ring"], r["loop"])
    rd.frame(p)
    rd.save(p, out / "sw_closed.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
