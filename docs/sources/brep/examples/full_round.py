"""Full round fillets, in the native BREP of gbs: the examples of the section "Full round
fillets" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python full_round.py            # runs the examples and checks their results
    python full_round.py --render   # also renders the figures of the section

A rib on a plate, straight or drafted, a groove, a rib that narrows and a blade with a blunt
trailing edge: the face in the middle is replaced by the fillet tangent to it and to the faces on
both sides, and the result is compared with closed forms.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import numpy as np
import pygbs.gbs as gbs

from face_blends import face_where
from fillets import faces, prism, surfaces, volume
from partial_strips import channel, floor, planar_face, prism_x

brep = gbs.brep


def rib(m, w, h, draft=0.0, length=3.0):
    """A rib along x on a plate 4 wide and 1 thick: its top `w` wide at the height `h` above the
    plate, its flanks leaning by `draft` (radians; the foot wider than the top when positive).
    Returns the solid, a flank, the top and the other flank."""
    d = h * math.tan(draft)
    profile = [(-2.0, 0.0), (2.0, 0.0), (2.0, 1.0), (w / 2 + d, 1.0), (w / 2, 1.0 + h),
               (-w / 2, 1.0 + h), (-w / 2 - d, 1.0), (-2.0, 1.0)]
    s = prism_x(m, profile, 0.0, length)
    flank = lambda sign: face_where(m, s, lambda p: sign * p[1] > 0.0 and p[2] > 1.0 - 1e-12
                                    and abs(p[1]) < 1.0)
    return s, flank(-1.0), face_where(m, s, lambda p: abs(p[2] - 1.0 - h) < 1e-12), flank(1.0)


def tower(m, points, height):
    """A prism standing on the polygon `points` of z = 0. Returns the solid, the side on y < 0,
    the top and the side on y > 0 (the sides that run along x)."""
    s = prism(m, points, height)
    side = lambda sign: face_where(m, s, lambda p: sign * p[1] > -1e-12)
    return s, side(-1.0), face_where(m, s, lambda p: abs(p[2] - height) < 1e-12), side(1.0)


def rounded_rib(m, w, h, length):
    """A rib standing alone whose end at x = `length` is a half cylinder tangent to its flanks."""
    v = [brep.make_vertex(m, p) for p in ([0.0, -w / 2, 0.0], [length, -w / 2, 0.0],
                                           [length, w / 2, 0.0], [0.0, w / 2, 0.0])]
    z, q = [0.0, 0.0, 1.0], math.pi / 2
    arc = gbs.EllipseCurve(w / 2, w / 2, [[length, 0.0, 0.0], z, [1.0, 0.0, 0.0]], -q, q)
    edges = [brep.make_edge(m, v[0], v[1]), brep.make_edge(m, arc, -q, q, v[1], v[2]),
             brep.make_edge(m, v[2], v[3]), brep.make_edge(m, v[3], v[0])]
    plane = gbs.Plane([[0.0, 0.0, 0.0], z, [1.0, 0.0, 0.0]], [-10.0, 10.0, -10.0, 10.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    s = brep.explore_solids(m, brep.make_prism(m, face, [0.0, 0.0, h]).shape)[0]
    side = lambda sign: face_where(m, s, lambda p: abs(p[1] - sign * w / 2) < 1e-12)
    top = next(f for f in brep.explore_faces(m, s)
               if all(abs(m.vertex(x).pnt[2] - h) < 1e-12 for x in brep.explore_vertices(m, f)))
    return s, side(-1.0), top, side(1.0)


# the blade: sections at four heights, each a sharp leading edge at the origin, a suction and a
# pressure side to a blunt trailing edge 2 e thick at x = xte, turned by `twist` about z
BLADE_Z, BLADE_E = (0.0, 0.5, 1.0, 1.5), (0.04, 0.035, 0.03, 0.022)
BLADE_XTE, BLADE_TWIST = (1.0, 1.04, 1.1, 1.18), (0.0, 0.06, 0.12, 0.2)
BLADE_UP = ((0.0, 0.0), (0.05, 0.08), (0.4, 0.16), (0.8, 0.1))
BLADE_DOWN = ((0.0, 0.0), (0.05, -0.05), (0.4, -0.04), (0.8, -0.03))


def _blade_rows():
    """The poles of the sections of the blade: the pressure and the suction sides, each from the
    leading edge to the trailing edge."""
    def pole(p, j):
        c, s = math.cos(BLADE_TWIST[j]), math.sin(BLADE_TWIST[j])
        return [c * p[0] - s * p[1], s * p[0] + c * p[1], BLADE_Z[j]]

    down = [[pole(q, j) for q in BLADE_DOWN] + [pole((BLADE_XTE[j], -BLADE_E[j]), j)] for j in range(4)]
    up = [[pole(q, j) for q in BLADE_UP] + [pole((BLADE_XTE[j], BLADE_E[j]), j)] for j in range(4)]
    return down, up


def _blade_solid(m, sides, rows, ku):
    """The blade closed: its `sides`, the face of the trailing edge ruled between the ends of the
    `rows`, the planes of the root and of the tip (bounded by the curve of the row and a line)."""
    kv, k1 = [0.0] * 4 + [1.0] * 4, [0.0, 0.0, 1.0, 1.0]
    trailing = gbs.BSSurface3d([q for row in rows for q in (row[0], row[-1])], k1, kv, 1, 3)
    shells = [brep.make_face(m, srf) for srf in (*sides, trailing)]
    for j in (0, 3):
        plane = gbs.Plane([[0.0, 0.0, BLADE_Z[j]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [-5.0, 5.0, -5.0, 5.0])
        ends = [brep.make_vertex(m, rows[j][0]), brep.make_vertex(m, rows[j][-1])]
        if len(sides) == 1:
            edges = [brep.make_edge(m, gbs.BSCurve3d(rows[j], ku, 3), 0.0, 1.0, ends[0], ends[1])]
        else:       # two curves from the leading edge, the middle of the row
            n = len(rows[j]) // 2
            lead = brep.make_vertex(m, rows[j][n])
            edges = [brep.make_edge(m, gbs.BSCurve3d(rows[j][n::-1], ku, 3), 0.0, 1.0, lead, ends[0]),
                     brep.make_edge(m, gbs.BSCurve3d(rows[j][n:], ku, 3), 0.0, 1.0, lead, ends[1])]
        edges.insert(1, brep.make_edge(m, ends[0], ends[1]))
        shells.append(brep.make_face(m, plane, brep.make_wire(m, edges)))
    s = brep.make_solid(m, brep.sew(m, shells).shells[0], [])

    def face_of(srf):
        mid = srf.value(0.3, 0.5)
        return next(f for f in brep.explore_faces(m, s) if isinstance(m.face(f).surface, gbs.BSSurface3d)
                    and math.dist(m.face(f).surface.value(0.3, 0.5), mid) < 1e-12)

    return s, [face_of(srf) for srf in sides], face_of(trailing)


def blunt_blade(m):
    """A blade with a blunt trailing edge, 0.08 thick at the root and 0.044 at the tip, swept back
    and twisted: its suction and pressure sides two cubic B-spline faces. Returns the solid, the
    suction side, the face of the trailing edge and the pressure side."""
    down, up = _blade_rows()
    ku, kv = [0.0] * 4 + [0.5] + [1.0] * 4, [0.0] * 4 + [1.0] * 4
    sides = [gbs.BSSurface3d([q for row in rows for q in row], ku, kv, 3, 3) for rows in (up, down)]
    rows = [d[::-1] + u[1:] for d, u in zip(down, up)]
    s, (suction, pressure), trailing = _blade_solid(m, sides, rows, ku)
    return s, suction, trailing, pressure


def blunt_blade_one_face(m):
    """The same blade with both sides in one B-spline face, from the trailing edge of the
    pressure side round the sharp leading edge to that of the suction side (as a loft of open
    sections). Returns the solid, the face of the sides and the face of the trailing edge."""
    down, up = _blade_rows()
    rows = [d[::-1] + u[1:] for d, u in zip(down, up)]
    ku = [0.0] * 4 + [0.25] + [0.5] * 3 + [0.75] + [1.0] * 4
    side = gbs.BSSurface3d([q for row in rows for q in row], ku, [0.0] * 4 + [1.0] * 4, 3, 3)
    s, (sides,), trailing = _blade_solid(m, [side], rows, ku)
    return s, sides, trailing


def kind(m, f):
    """The type name of the surface of the face f."""
    return type(m.face(f).surface).__name__


def circle_wire(m, radius, z=0.0, turn=0.0):
    """The wire of one closed edge on the circle of axis z, at the height z, its seam at the angle
    `turn` from x (radians)."""
    frame = [[0.0, 0.0, z], [0.0, 0.0, 1.0], [math.cos(turn), math.sin(turn), 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    return brep.make_wire(m, [brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)])


def revolved(m, points, angle=2.0 * math.pi):
    """The polygon `points` (x, z) of the plane y = 0 revolved about z by `angle`."""
    xz = [[0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]]
    vertices = [brep.make_vertex(m, [x, 0.0, z]) for x, z in points]
    n = len(vertices)
    wire = brep.make_wire(m, [brep.make_edge(m, vertices[i], vertices[(i + 1) % n]) for i in range(n)])
    face = brep.make_face(m, gbs.Plane(xz), wire)
    return brep.explore_solids(m, brep.make_revolution(m, face, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], angle).shape)[0]


def disc(m, radius, thickness):
    """A disc of axis z on z = 0. Returns the solid, its bottom, its rim and its top."""
    face = brep.make_face(m, gbs.Plane(), circle_wire(m, radius))
    s = brep.explore_solids(m, brep.make_prism(m, face, [0.0, 0.0, thickness]).shape)[0]
    rim = next(f for f in brep.explore_faces(m, s) if kind(m, f) == "CylindricalSurface")
    flat = lambda z: face_where(m, s, lambda p: abs(p[2] - z) < 1e-12)
    return s, flat(0.0), rim, flat(thickness)


def tube(m, outer, inner, height, turn=0.0):
    """A tube of axis z on z = 0, the seam of its inner wall turned by `turn` from that of its
    outer wall (radians). Returns the solid, its outer wall, its end at z = `height` (a ring of two
    wires) and its inner wall."""
    ring = brep.make_face(m, gbs.Plane(), circle_wire(m, outer), [circle_wire(m, inner, turn=turn)])
    s = brep.explore_solids(m, brep.make_prism(m, ring, [0.0, 0.0, height]).shape)[0]
    wall = lambda r: next(f for f in brep.explore_faces(m, s) if kind(m, f) == "CylindricalSurface"
                          and abs(m.face(f).surface.radius() - r) < 1e-12)
    return s, wall(outer), face_where(m, s, lambda p: abs(p[2] - height) < 1e-12), wall(inner)


def radial_hole(m, s, radius, depth, z):
    """`s` with a blind hole of axis y, of radius `radius`, drilled from y = -1.2 to y = -1.2 +
    `depth` at the height z: the hole of a pin in the wall of a tube."""
    frame = [[0.0, -1.2, z], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    wire = brep.make_wire(m, [brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)])
    r = 2.0 * radius
    drill = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]), wire)
    pin = brep.explore_solids(m, brep.make_prism(m, drill, [0.0, depth, 0.0]).shape)[0]
    return brep.explore_solids(m, brep.cut(m, s, pin).shape)[0]


def cylinder_face(m, s, radius):
    """The face of `s` on the cylinder of axis z of radius `radius`."""
    return next(f for f in brep.explore_faces(m, s) if kind(m, f) == "CylindricalSurface"
                and abs(m.face(f).surface.radius() - radius) < 1e-12)


def grooved_shaft(m):
    """A shaft of radius 1 and length 2.4 along z, a groove 0.4 wide and 0.3 deep round it.
    Returns the solid, the lower wall of the groove, its floor and its upper wall."""
    s = revolved(m, [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.7, 1.0), (0.7, 1.4), (1.0, 1.4), (1.0, 2.4),
                     (0.0, 2.4)])
    floor_ = next(f for f in brep.explore_faces(m, s) if kind(m, f) == "CylindricalSurface"
                  and abs(m.face(f).surface.radius() - 0.7) < 1e-12)
    wall = lambda z: next(f for f in brep.explore_faces(m, s) if kind(m, f) != "CylindricalSurface"
                          and all(abs(m.vertex(v).pnt[2] - z) < 1e-12 for v in brep.explore_vertices(m, f)))
    return s, wall(1.0), floor_, wall(1.4)


def curved_rib(m, angle):
    """A rib 0.4 wide and 1 high on an arc of radius 2 about z, over `angle`. Returns the solid, its
    inner flank, its top and its outer flank."""
    s = revolved(m, [(1.8, 0.0), (2.2, 0.0), (2.2, 1.0), (1.8, 1.0)], angle)
    flank = lambda r: next(f for f in brep.explore_faces(m, s) if kind(m, f) == "CylindricalSurface"
                           and abs(m.face(f).surface.radius() - r) < 1e-12)
    return s, flank(1.8), face_where(m, s, lambda p: abs(p[2] - 1.0) < 1e-12), flank(2.2)


def kinked_rib(m, degrees):
    """A rib 0.4 wide and 1 high whose flanks are each one face along a polyline (a B-spline of
    degree 1) turning by `degrees` at x = 1. Returns the solid, a flank, the top and the other."""
    k = math.tan(math.radians(degrees))
    corners = [[0.0, -0.2, 0.0], [2.0, -0.2 + k, 0.0], [2.0, 0.2 + k, 0.0], [0.0, 0.2, 0.0]]
    v = [brep.make_vertex(m, p) for p in corners]

    def polyline(y, a, b):
        points = [[0.0, y, 0.0], [1.0, y, 0.0], [2.0, y + k, 0.0]]
        if a == v[2]:
            points = points[::-1]
        return brep.make_edge(m, gbs.BSCurve3d(points, [0.0, 0.0, 1.0, 2.0, 2.0], 1), 0.0, 2.0, a, b)

    wire = brep.make_wire(m, [polyline(-0.2, v[0], v[1]), brep.make_edge(m, v[1], v[2]),
                              polyline(0.2, v[2], v[3]), brep.make_edge(m, v[3], v[0])])
    s = brep.explore_solids(m, brep.make_prism(m, brep.make_face(m, gbs.Plane(), wire), [0.0, 0.0, 1.0]).shape)[0]
    flank = lambda sign: next(f for f in brep.explore_faces(m, s) if kind(m, f) == "BSSurface3d"
                              and sign * m.vertex(brep.explore_vertices(m, f)[0]).pnt[1] > 0.0)
    return s, flank(-1.0), face_where(m, s, lambda p: abs(p[2] - 1.0) < 1e-12), flank(1.0)


def spandrel(r):
    """The area between a quarter circle of radius r and the corner of its square, and the distance
    from that corner to its centroid along each side."""
    return (1.0 - math.pi / 4.0) * r * r, r * (10.0 - 3.0 * math.pi) / (12.0 - 3.0 * math.pi)


def radius_at(g, t):
    """The radius of a full round at the parameter t of its guide: from its centre to a contact."""
    return math.dist(g.spine.value(t), g.contacts[0].curve.value(t))


def refusal(call, *args):
    """The code and the message of the refusal of `call(*args)`."""
    try:
        call(*args)
    except brep.BRepError as error:
        return error.code, str(error)
    raise AssertionError("not refused")


def chapter():
    m = brep.Model()

    # [rib]
    s, flank1, top, flank2 = rib(m, 0.4, 1.0)      # a rib 0.4 wide, 1 high, 3 long
    f = brep.fillet_full_round(m, s, [flank1], [top], [flank2])
    print(faces(m, s), faces(m, f), surfaces(m, f).count("CylindricalSurface"))
    # 10 10 1: the top replaced by a cylinder
    g = brep.full_round_geometry(m, s, flank1, top, flank2)
    print(g.exact, round(radius_at(g, 0.5 * (g.t1 + g.t2)), 12))
    # True 0.2: half the width
    # [/rib]

    # [draft]
    radii = []
    for degrees in (-10.0, 10.0):
        d, a1, t, a2 = rib(m, 0.4, 1.0, math.radians(degrees))
        g = brep.full_round_geometry(m, d, a1, t, a2)
        radii.append(round(radius_at(g, 0.5 * (g.t1 + g.t2)), 6))
    print(radii)
    # [0.167820, 0.238351]: 0.2 cos a / (1 - sin a)
    drafted = brep.fillet_full_round(m, d, [a1], [t], [a2])
    # [/draft]

    # [groove]
    u = channel(m)          # a U channel: its floor 1.2 wide between two walls
    left = face_where(m, u, lambda p: abs(p[1] + 0.6) < 1e-12 and p[2] > -1e-12)
    right = face_where(m, u, lambda p: abs(p[1] - 0.6) < 1e-12 and p[2] > -1e-12)
    filled = brep.fillet_full_round(m, u, [left], [floor(m, u)], [right])
    print(volume(m, filled) > volume(m, u))         # True: matter added
    # [/groove]

    # [narrowing]
    points = [(0.0, -0.3), (2.0, -0.1), (2.0, 0.1), (0.0, 0.3)]     # 0.6 wide, then 0.2
    n, side1, t, side2 = tower(m, points, 1.0)
    n_faces = (side1, t, side2)
    cone = brep.fillet_full_round(m, n, [side1], [t], [side2])
    print(surfaces(m, cone).count("ConicalSurface"))                 # 1
    g = brep.full_round_geometry(m, n, side1, t, side2)
    apex = [3.0, 0.0, 1.0]                  # where the flanks and the top meet
    for x in (0.0, 1.0, 2.0):
        t0 = g.t1 + (g.t2 - g.t1) * x / 2.0
        print(round(radius_at(g, t0) / math.dist(g.spine.value(t0), apex), 6))
    # 0.099015 each time: the radius in proportion to the distance to the apex
    # [/narrowing]

    # [oblique]
    o, side1, t, side2 = tower(m, [(0.0, -0.25), (2.0, -0.25), (2.0 + 0.5 * math.tan(math.radians(60.0)), 0.25), (0.0, 0.25)], 1.0)
    o_faces = (side1, t, side2)
    cut = brep.fillet_full_round(m, o, [side1], [t], [side2])
    # [/oblique]

    # [blade]
    blade, suction, trailing, pressure = blunt_blade(m)
    rounded = brep.fillet_full_round(m, blade, [suction], [trailing], [pressure])
    g = brep.full_round_geometry(m, blade, suction, trailing, pressure)
    print([round(radius_at(g, g.t1 + (g.t2 - g.t1) * k / 4), 4) for k in range(5)])
    # the radius follows the thickness, from the root to the tip
    # [/blade]

    # [one_face]
    one, sides, back = blunt_blade_one_face(m)       # both sides in one face
    same = brep.fillet_full_round(m, one, [sides], [back], [sides])
    print(faces(m, one), faces(m, same))             # 4 4
    print(abs(volume(m, same) - volume(m, rounded)) < 1e-8)       # True
    # [/one_face]

    # [disc]
    dc, under, rim, over = disc(m, 1.0, 0.3)         # radius 1, 0.3 thick
    rounded_disc = brep.fillet_full_round(m, dc, [under], [rim], [over])
    print(surfaces(m, rounded_disc))
    # ['Plane', 'Plane', 'ToroidalSurface']: half a torus, radii 0.85 and 0.15
    other_order = brep.fillet_full_round(m, dc, [over], [rim], [under])
    print(surfaces(m, other_order) == surfaces(m, rounded_disc))       # True
    # [/disc]

    # [tube]
    tb, outer, end, inner = tube(m, 1.0, 0.7, 1.0)  # the end a ring of two wires
    tube_end = brep.fillet_full_round(m, tb, [outer], [end], [inner])
    print(surfaces(m, tube_end).count("ToroidalSurface"))             # 1
    # [/tube]

    # [seams]
    # the seam of the inner wall a quarter of a turn from that of the outer wall
    turned, t_outer, t_end, t_inner = tube(m, 1.0, 0.7, 1.0, turn=math.pi / 2)
    turned_end = brep.fillet_full_round(m, turned, [t_outer], [t_end], [t_inner])
    print(surfaces(m, turned_end).count("ToroidalSurface"))           # 1
    # [/seams]

    # [not_band]
    pinned = radial_hole(m, turned, 0.08, 0.3, 0.5)   # a hole in the outer wall
    p_outer, p_inner = cylinder_face(m, pinned, 1.0), cylinder_face(m, pinned, 0.7)
    p_end = face_where(m, pinned, lambda p: abs(p[2] - 1.0) < 1e-12)
    try:
        brep.fillet_full_round(m, pinned, [p_inner], [p_end], [p_outer])
    except brep.BRepError as error:
        print(error)   # ... a side whose seam would move is not a band ...:
        #                give this side first (the seam of the other is then
        #                the one moved), or align the seams of the sides
    pinned_end = brep.fillet_full_round(m, pinned, [p_outer], [p_end], [p_inner])
    # [/not_band]

    # [shaft]
    sh, low_wall, groove_floor, high_wall = grooved_shaft(m)
    shaft = brep.fillet_full_round(m, sh, [low_wall], [groove_floor], [high_wall])
    print(volume(m, shaft) > volume(m, sh))         # True: concave, matter added
    # [/shaft]

    # [curved_rib]
    cr, inside, cr_top, outside = curved_rib(m, math.radians(120.0))
    g = brep.full_round_geometry(m, cr, inside, cr_top, outside)
    print(g.exact, type(g.surface).__name__)        # True ToroidalSurface
    curved = brep.fillet_full_round(m, cr, [inside], [cr_top], [outside])
    # [/curved_rib]

    # [kinked]
    kr, k1, kt, k2 = kinked_rib(m, 10.0)            # the flanks turn by 10 degrees at x = 1
    try:
        brep.fillet_full_round(m, kr, [k1], [kt], [k2])
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration: "... the guide kinks ..."
    # [/kinked]

    # [refused]
    low, a1, t, a2 = rib(m, 0.8, 0.3)       # lower than the radius, 0.4
    conic = brep.FilletOptions()
    conic.section = brep.BlendSection.conic(0.5)
    for call in (lambda: brep.fillet_full_round(m, low, [a1], [t], [a2]),
                 lambda: brep.fillet_full_round(m, s, [flank1], [top], [flank2], conic)):
        try:
            call()
        except brep.BRepError as error:
            print(error.code)
    # BuildErrc.non_generic_configuration, BuildErrc.invalid_bounds
    # [/refused]

    return dict(m=m, s=s, sides=(flank1, top, flank2), f=f, drafted=drafted, d=d, u=u, filled=filled,
                n=n, n_faces=n_faces, cone=cone, o=o, o_faces=o_faces, cut=cut, blade=blade, blade_faces=(suction, trailing, pressure),
                rounded=rounded, one=one, same=same, low=(low, a1, t, a2),
                disc=dc, disc_faces=(under, rim, over), rounded_disc=rounded_disc, other_order=other_order,
                tube=tb, tube_faces=(outer, end, inner), tube_end=tube_end, turned=turned, turned_faces=(t_outer, t_end, t_inner),
                turned_end=turned_end, pinned=pinned, pinned_faces=(p_outer, p_end, p_inner), pinned_end=pinned_end, shaft0=sh,
                shaft_faces=(low_wall, groove_floor, high_wall), shaft=shaft, cr=cr, cr_faces=(inside, cr_top, outside),
                curved=curved, kinked=(kr, k1, kt, k2))


def corner(r, a=0.0):
    """The area between a full round of radius r and the corner of a top and a flank drafted by a."""
    b = math.pi / 4 - a / 2
    return r * r * (math.tan(b) - b)


def verify():
    r = chapter()
    m = r["m"]
    tight = brep.FilletOptions(tol=1e-7)
    count = lambda: [m.count(t) for t in brep.ShapeType.__members__.values()]
    # the straight rib: the cylinder of radius w / 2, the faces of the solid given, the volume
    for w in (0.4, 0.8):
        s, a1, t, a2 = rib(m, w, 1.0)
        f = brep.fillet_full_round(m, s, [a1], [t], [a2], tight)
        assert brep.check(m, f).ok() and faces(m, f) == faces(m, s) == 10
        assert surfaces(m, f).count("CylindricalSurface") == 1
        assert abs(volume(m, f) - (volume(m, s) - 3.0 * 2.0 * corner(w / 2))) < 1e-9
        g = brep.full_round_geometry(m, s, a1, t, a2)
        assert g.exact and abs(radius_at(g, 0.5 * (g.t1 + g.t2)) - w / 2) < 1e-12
    # the default tolerance (1e-6): the volume within 1e-8
    s = r["s"]
    assert abs(volume(m, r["f"]) - (volume(m, s) - 6.0 * corner(0.2))) < 1e-8
    # the draft: r = (w / 2) cos a / (1 - sin a), on an arc of pi - 2 a
    for degrees in (5.0, 15.0, -10.0):
        a = math.radians(degrees)
        s, a1, t, a2 = rib(m, 0.4, 1.0, a)
        radius = 0.2 * math.cos(a) / (1.0 - math.sin(a))
        g = brep.full_round_geometry(m, s, a1, t, a2)
        tm = 0.5 * (g.t1 + g.t2)
        c, p1, p2 = (np.array(x) for x in (g.spine.value(tm), g.contacts[0].curve.value(tm), g.contacts[1].curve.value(tm)))
        assert abs(np.linalg.norm(p1 - c) - radius) < 1e-12 and abs(np.linalg.norm(p2 - c) - radius) < 1e-12
        arc = math.acos(np.dot(p1 - c, p2 - c) / radius ** 2)
        # (the angle between the contacts seen from the centre: the arc, or 2 pi less the arc
        # when it passes the half turn, for a negative draft)
        assert abs(arc - min(math.pi - 2 * a, math.pi + 2 * a)) < 1e-9
        f = brep.fillet_full_round(m, s, [a1], [t], [a2], tight)
        assert brep.check(m, f).ok() and surfaces(m, f).count("CylindricalSurface") == 1
        assert abs(volume(m, f) - (volume(m, s) - 3.0 * 2.0 * corner(radius, a))) < 1e-9
    assert brep.check(m, r["drafted"]).ok()
    # the groove: concave, the two corners added
    u = r["u"]
    assert brep.check(m, r["filled"]).ok() and surfaces(m, r["filled"]).count("CylindricalSurface") == 1
    assert abs(volume(m, r["filled"]) - (volume(m, u) + 2.0 * 2.0 * corner(0.6))) < 1e-8
    # the rib that narrows: an exact cone, the radius in proportion to the distance to its apex
    # (x = 3, where the flanks meet)
    n = r["n"]
    assert brep.check(m, r["cone"]).ok() and surfaces(m, r["cone"]).count("ConicalSurface") == 1
    assert faces(m, r["cone"]) == faces(m, n) == 6
    g = brep.full_round_geometry(m, n, *r["n_faces"])
    ratios = [radius_at(g, g.t1 + (g.t2 - g.t1) * k / 8) / math.dist(g.spine.value(g.t1 + (g.t2 - g.t1) * k / 8), [3.0, 0.0, 1.0])
              for k in range(9)]
    assert g.exact and g.variable and max(ratios) - min(ratios) < 1e-12
    # the oblique end: the same result whichever side is given first
    o = r["o"]
    expected = volume(m, o) - 2.0 * corner(0.25) * (2.0 + 0.25 * math.tan(math.radians(60.0)))
    assert brep.check(m, r["cut"]).ok() and abs(volume(m, r["cut"]) - expected) < 1e-8
    a1, t, a2 = r["o_faces"]
    assert abs(volume(m, brep.fillet_full_round(m, o, [a2], [t], [a1])) - volume(m, r["cut"])) < 1e-10
    # the blade: a valid solid, the faces of the blade given, the radius between half the
    # thickness at the tip and at the root, the contacts tangent
    blade = r["blade"]
    assert brep.check(m, r["rounded"]).ok() and faces(m, r["rounded"]) == faces(m, blade) == 5
    g = brep.full_round_geometry(m, blade, *r["blade_faces"])
    radii = [radius_at(g, g.t1 + (g.t2 - g.t1) * k / 16) for k in range(17)]
    assert not g.exact and 0.02 < min(radii) < max(radii) < 0.06
    assert all(a > b for a, b in zip(radii, radii[1:])) or all(a < b for a, b in zip(radii, radii[1:]))
    assert volume(m, r["rounded"]) < volume(m, blade)
    # the blade of one face: the same blade, the same fillet, its faces kept
    assert abs(volume(m, r["one"]) - volume(m, blade)) < 1e-12
    assert brep.check(m, r["same"]).ok() and faces(m, r["same"]) == faces(m, r["one"]) == 4
    assert abs(volume(m, r["same"]) - volume(m, r["rounded"])) < 1e-8
    # loops. Volumes by Pappus: each corner a spandrel of area a, its centroid c from its corner
    # the rim of a disc, R = 1, t = 0.3: half a torus of radii 0.85 and 0.15, exact, both orders
    a, c = spandrel(0.15)
    expected = math.pi * 0.3 - 2.0 * math.pi * 2.0 * a * (1.0 - c)
    for f in (r["rounded_disc"], r["other_order"]):
        assert brep.check(m, f).ok() and faces(m, f) == 3
        assert sorted(surfaces(m, f)) == ["Plane", "Plane", "ToroidalSurface"]
        assert abs(volume(m, f) - expected) < 1e-9
    assert abs(volume(m, r["rounded_disc"]) - volume(m, r["other_order"])) < 1e-12
    for args in (r["disc_faces"], r["disc_faces"][::-1]):
        g = brep.full_round_geometry(m, r["disc"], *args)
        torus = g.surface
        assert g.exact and type(torus).__name__ == "ToroidalSurface"
        assert abs(radius_at(g, g.t1) - 0.15) < 1e-12 and abs(math.hypot(*g.spine.value(g.t1)[:2]) - 0.85) < 1e-12
    # the end of a tube, 1 and 0.7: the ring of two wires, the torus exact
    a, c = spandrel(0.15)
    expected = math.pi * (1.0 - 0.49) - 2.0 * math.pi * a * ((1.0 - c) + (0.7 + c))
    f = r["tube_end"]
    assert brep.check(m, f).ok() and faces(m, f) == faces(m, r["tube"]) == 4
    assert surfaces(m, f).count("ToroidalSurface") == 1 and abs(volume(m, f) - expected) < 1e-9
    o, e, i = r["tube_faces"]
    # the other order: the same solid, within the tolerance of the volume (4.5e-10 apart)
    assert abs(volume(m, brep.fillet_full_round(m, r["tube"], [i], [e], [o])) - volume(m, f)) < 1e-9
    # seams a quarter of a turn apart: the same solid as with aligned seams, in both orders; the
    # geometry alone still refuses them
    o, e, i = r["turned_faces"]
    for f in (r["turned_end"], brep.fillet_full_round(m, r["turned"], [i], [e], [o])):
        assert brep.check(m, f).ok() and faces(m, f) == 4
        assert sorted(surfaces(m, f)) == sorted(surfaces(m, r["tube_end"]))
        assert abs(volume(m, f) - expected) < 1e-9
    for turn in (0.3, 1.0, math.pi, 5.5):
        s, o2, e2, i2 = tube(m, 1.0, 0.7, 1.0, turn=turn)
        assert abs(volume(m, brep.fillet_full_round(m, s, [o2], [e2], [i2])) - expected) < 1e-9
    code, message = refusal(brep.full_round_geometry, m, r["turned"], o, e, i)
    assert code == brep.BuildErrc.non_generic_configuration and "align the seams of the sides" in message
    # the outer wall with a hole is not a band: refused second, built first (the inner seam moved);
    # the hole takes off the volume of a rod of 0.1 less the bulge of the wall into it
    o, e, i = r["pinned_faces"]
    code, message = refusal(brep.fillet_full_round, m, r["pinned"], [i], [e], [o])
    assert code == brep.BuildErrc.non_generic_configuration
    assert "is not a band" in message and "give this side first" in message
    try:
        brep.fillet_full_round(m, r["pinned"], [i], [e], [o])
    except brep.BRepError as error:
        assert list(error.shapes) == [o] and error.reason == brep.RefusalReason.unspecified
    hole = volume(m, r["turned"]) - volume(m, r["pinned"])
    assert abs(hole - (math.pi * 0.08 ** 2 * 0.1 - math.pi * 0.08 ** 4 / 8.0)) < 2e-7
    f = r["pinned_end"]
    assert brep.check(m, f).ok() and surfaces(m, f).count("ToroidalSurface") == 1
    assert abs(volume(m, f) - (expected - hole)) < 1e-9
    # aligned seams: no seam moves, the side with a hole is taken in either order
    aligned = radial_hole(m, r["tube"], 0.08, 0.3, 0.5)
    a_o, a_i = cylinder_face(m, aligned, 1.0), cylinder_face(m, aligned, 0.7)
    a_e = face_where(m, aligned, lambda p: abs(p[2] - 1.0) < 1e-12)
    for sides in ((a_o, a_i), (a_i, a_o)):
        f = brep.fillet_full_round(m, aligned, [sides[0]], [a_e], [sides[1]])
        assert brep.check(m, f).ok() and abs(volume(m, f) - (expected - hole)) < 1e-9
    # the groove of a shaft: concave, matter added on the floor of radius 0.7, both orders
    a, c = spandrel(0.2)
    expected = volume(m, r["shaft0"]) + 2.0 * math.pi * 2.0 * a * (0.7 + c)
    w1, fl, w2 = r["shaft_faces"]
    for f in (r["shaft"], brep.fillet_full_round(m, r["shaft0"], [w2], [fl], [w1])):
        assert brep.check(m, f).ok() and surfaces(m, f).count("ToroidalSurface") == 1
        assert abs(volume(m, f) - expected) < 1e-9
    # the curved rib over 120 degrees: the torus exact, now (an approximated skin before)
    a, c = spandrel(0.2)
    expected = volume(m, r["cr"]) - math.radians(120.0) * a * ((2.2 - c) + (1.8 + c))
    f = r["curved"]
    assert brep.check(m, f).ok() and faces(m, f) == faces(m, r["cr"]) == 6
    assert surfaces(m, f).count("ToroidalSurface") == 1 and abs(volume(m, f) - expected) < 1e-9
    # the kinked guide: refused, the kink named, the model left as it was (2, 10 and 30 degrees)
    for degrees in (2.0, 10.0, 30.0):
        kr, k1, kt, k2 = kinked_rib(m, degrees)
        before = count()
        code, message = refusal(brep.fillet_full_round, m, kr, [k1], [kt], [k2])
        assert code == brep.BuildErrc.non_generic_configuration and "the guide kinks" in message, message
        assert f"turns by {degrees:.6f} degrees" in message and count() == before
    # refusals, the model left as it was
    before = count()
    low, a1, t, a2 = r["low"]
    for call in (brep.fillet_full_round, None):
        code, message = (refusal(brep.fillet_full_round, m, low, [a1], [t], [a2]) if call
                         else refusal(brep.full_round_geometry, m, low, a1, t, a2))
        assert code == brep.BuildErrc.non_generic_configuration and "runs off" in message
    s, (a1, t, a2) = r["s"], r["sides"]
    bottom = face_where(m, s, lambda p: abs(p[2]) < 1e-12)
    conic, g2 = brep.FilletOptions(), brep.FilletOptions()
    conic.section, g2.section = brep.BlendSection.conic(0.5), brep.BlendSection.g2()
    for args, code, text in (
            (([a1], [t], [bottom]), brep.BuildErrc.invalid_id, "no edge with a side"),
            (([], [t], [a2]), brep.BuildErrc.invalid_id, "no face on a side or in the middle"),
            (([a1], [t], [t]), brep.BuildErrc.invalid_id, "both as a side and as the middle"),
            (([a1, bottom], [t], [a2]), brep.BuildErrc.non_generic_configuration, "several faces"),
            (([a1], [t], [a2], conic), brep.BuildErrc.invalid_bounds, "a conic or G2 section"),
            (([a1], [t], [a2], g2), brep.BuildErrc.invalid_bounds, "a conic or G2 section")):
        got, message = refusal(brep.fillet_full_round, m, s, *args)
        assert got == code and text in message, message
    assert count() == before
    # the rounded end of a rib (the end face tangent to the flanks): refused, the case named
    e, a1, t, a2 = rounded_rib(m, 0.5, 1.0, 2.0)
    before = count()
    code, message = refusal(brep.fillet_full_round, m, e, [a1], [t], [a2])
    assert code == brep.BuildErrc.non_generic_configuration and "the rounded end of a rib" in message
    assert count() == before
    # a top narrowing to a point: refused, fillet_faces named
    p, a1, t, a2 = tower(m, [(0.0, -0.3), (2.0, 0.0), (0.0, 0.3)], 1.0)
    code, message = refusal(brep.fillet_full_round, m, p, [a1], [t], [a2])
    assert code == brep.BuildErrc.non_generic_configuration and "narrowing to a point" in message


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    fine = brep.MeshOptions(deflection=2e-4)

    def pair(name, before, after, shift, camera, zoom):
        p = rd.plotter()
        for k, x in enumerate((before, after)):
            move = brep.Placement.frame([k * a for a in shift], [1, 0, 0], [0, 1, 0], [0, 0, 1])
            rd.add_shape(p, m, brep.copy_shape(m, x, move) if k else x, options=fine)
        p.camera_position = camera
        p.reset_camera()
        p.camera.zoom(zoom)
        rd.save(p, out / name)

    def figure(fig, name):
        from concepts import save_plot

        save_plot(fig, out / name)

    front = [(-7.0, -8.0, 6.5), (1.5, -2.3, 1.2), (0.0, 0.0, 1.0)]
    pair("fr_rib.png", r["s"], r["f"], (0.0, -4.6, 0.0), front, 1.45)
    pair("fr_groove.png", r["u"], r["filled"], (0.0, -2.6, 0.0), [(-5.0, -5.5, 4.5), (1.0, -1.3, 0.4), (0.0, 0.0, 1.0)], 1.4)
    pair("fr_narrowing.png", r["n"], r["cone"], (0.0, -1.2, 0.0), [(-3.2, -3.6, 2.6), (1.0, -0.6, 0.5), (0.0, 0.0, 1.0)], 1.15)
    pair("fr_oblique.png", r["o"], r["cut"], (0.0, 1.2, 0.0), [(6.2, -3.4, 2.6), (1.4, 0.6, 0.5), (0.0, 0.0, 1.0)], 1.2)
    # from behind the trailing edge and below the root, where its section shows
    pair("fr_blade.png", r["blade"], r["rounded"], (0.29, 0.52, 0.0), [(1.9, -0.5, -0.9), (1.15, 0.26, 0.3), (0.0, 0.0, 1.0)], 1.2)
    # loops: the middle face goes all the way round
    pair("fr_disc.png", r["disc"], r["rounded_disc"], (2.6, 0.0, 0.0), [(1.3, -4.5, 2.6), (1.3, 0.0, 0.15), (0.0, 0.0, 1.0)], 1.3)
    pair("fr_tube.png", r["tube"], r["tube_end"], (2.6, 0.0, 0.0), [(1.3, -4.5, 3.6), (1.3, 0.0, 0.5), (0.0, 0.0, 1.0)], 1.3)
    # the tube whose inner seam is turned by a quarter of a turn, its seams in red (seen from above
    # its end, where both show), then its end rounded, then the tube with a hole in its outer wall
    p = rd.plotter()
    for k, x in enumerate((r["turned"], r["turned_end"], r["pinned_end"])):
        move = brep.Placement.frame([2.6 * k, 0.0, 0.0], [1, 0, 0], [0, 1, 0], [0, 0, 1])
        shown = brep.copy_shape(m, x, move) if k else x
        rd.add_shape(p, m, shown, options=fine)
        for e in rd.seam_edges(m, shown):
            p.add_mesh(rd.edge_lines(m, brep.EdgeId(e), seams=True), color="#d62728", line_width=8,
                       render_lines_as_tubes=True)
    p.camera_position = [(4.6, -5.5, 5.0), (2.6, 0.0, 0.5), (0.0, 0.0, 1.0)]
    p.reset_camera()
    p.camera.zoom(1.35)
    rd.save(p, out / "fr_seams.png")
    pair("fr_shaft.png", r["shaft0"], r["shaft"], (2.6, 0.0, 0.0), [(1.3, -5.5, 2.4), (1.3, 0.0, 1.2), (0.0, 0.0, 1.0)], 1.3)
    pair("fr_curved_rib.png", r["cr"], r["curved"], (3.8, 0.0, 0.0), [(2.4, -6.0, 6.0), (2.4, 1.1, 0.5), (0.0, 0.0, 1.0)], 1.25)

    # the rib in section, for three drafts: the ball that touches the top and both flanks
    fig, axes = plt.subplots(1, 3, figsize=(12, 5), sharey=True)
    for ax, degrees in zip(axes, (-10.0, 0.0, 10.0)):
        a, w, h = math.radians(degrees), 0.4, 1.0
        d = h * math.tan(a)
        radius = (w / 2) * math.cos(a) / (1.0 - math.sin(a))
        ax.plot([-0.75, -w / 2 - d, -w / 2, w / 2, w / 2 + d, 0.75], [0.0, 0.0, h, h, 0.0, 0.0], color="#222222", lw=2.5)
        ax.add_patch(plt.Circle((0.0, h - radius), radius, fill=False, ls="--", color="#888888", lw=1))
        t = np.linspace(a, math.pi - a, 201)
        ax.plot(radius * np.cos(t), h - radius + radius * np.sin(t), color=rd.PALETTE[1], lw=4)
        contacts = [(radius * math.cos(a), h - radius + radius * math.sin(a)),
                    (-radius * math.cos(a), h - radius + radius * math.sin(a)), (0.0, h)]
        ax.plot(*zip(*contacts), "o", color=rd.PALETTE[0], ms=9)
        ax.plot([0.0], [h - radius], "+", color="#222222", ms=12)
        ax.set_title(f"draft {degrees:+.0f}°: r = {radius:.4f}, arc of {180.0 - 2.0 * degrees:.0f}°", fontsize=13)
        ax.set_xlim(-0.5, 0.5)
        ax.set_ylim(0.3, 1.1)
        ax.set_aspect("equal")
        ax.set_xlabel("y", fontsize=13)
    axes[0].set_ylabel("height above the plate", fontsize=13)
    fig.suptitle("A rib 0.4 wide at its top, in section: the full round (orange), its contacts and its centre", fontsize=14)
    fig.tight_layout()
    figure(fig, "fr_section.png")

    # the radius along the trailing edge of the blade, against half the width of its face
    blade, (suction, trailing, pressure) = r["blade"], r["blade_faces"]
    g = brep.full_round_geometry(m, blade, suction, trailing, pressure)
    k = np.linspace(0.0, 1.0, 65)
    t = g.t1 + (g.t2 - g.t1) * k
    z = [g.spine.value(x)[2] for x in t]
    back = m.face(trailing).surface         # ruled between the two sides: u across, v along
    v = np.linspace(0.0, 1.0, 65)
    fig, ax = plt.subplots(figsize=(12, 8))
    ax.plot(z, [radius_at(g, x) for x in t], color=rd.PALETTE[1], lw=3, label="radius of the full round")
    ax.plot([back.value(0.5, x)[2] for x in v], [0.5 * math.dist(back.value(0.0, x), back.value(1.0, x)) for x in v],
            "--", color=rd.PALETTE[0], lw=2, label="half the width of the face of the trailing edge")
    ax.set_xlabel("height along the blade", fontsize=13)
    ax.set_ylabel("length", fontsize=13)
    ax.set_ylim(0.0, 0.05)
    ax.grid(color="#dddddd")
    ax.legend(fontsize=12)
    ax.set_title("Blunt trailing edge of a blade: no radius given, it follows the thickness", fontsize=14)
    fig.tight_layout()
    figure(fig, "fr_blade_radius.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
