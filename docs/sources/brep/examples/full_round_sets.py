"""Full round fillets on sets of faces, in the native BREP of gbs: the examples of the section
"Sets of faces" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python full_round_sets.py            # runs the examples and checks their results
    python full_round_sets.py --render   # also renders the figures of the section

A wall bent in L, its flanks each a plane, a cylinder and a plane; the same wall with a rounded
end; a blade cut at mid span on its three faces; a rib whose top is three faces (flat, a hump, a
ramp), or two faces cut obliquely. Each side and the middle are given as sets of faces joined
tangentially, the results compared with closed forms, and each refusal followed to a built solid.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

from fillets import prism, surfaces, volume
from full_round import BLADE_Z, _blade_rows, blunt_blade, exact_volume
from partial_strips import prism_x

brep = gbs.brep
Z_AXIS, X_AXIS = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]

# the L wall: 0.5 thick, 1 high, two legs of 2, the bend round the z axis between the radii 1 and 1.5
L, W, RHO, H = 2.0, 0.5, 1.0, 1.0


def faces_where(m, shape, keep):
    """The faces of `shape` whose vertices all pass `keep`."""
    return [f for f in brep.explore_faces(m, shape)
            if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f))]


def on_flank(p, radius):
    """True if p is on the flank of the L wall at the distance `radius` from its bend: the leg
    y = -radius (x <= 0), the arc round the z axis, the leg x = radius (y >= 0)."""
    return ((abs(p[1] + radius) < 1e-9 and p[0] <= 1e-9) or (abs(p[0] - radius) < 1e-9 and p[1] >= -1e-9)
            or abs(math.hypot(p[0], p[1]) - radius) < 1e-9)


def l_wall(m, rounded_end=False, split_end=False):
    """The wall bent in L: its plan extruded along z by H. Its legs run along x (x from -L to 0)
    and along y (y from 0 to L), the bend between them a quarter of a ring round the z axis. The
    end y = L is flat, or a half cylinder tangent to both flanks (`rounded_end`), in two faces
    (`split_end`). Returns the solid, the inner flank (3 faces), the top (1 face) and the outer
    flank (3 faces)."""
    def arc(c, r, a1, a2):
        return brep.make_edge(m, gbs.EllipseCurve(r, r, [c, Z_AXIS, X_AXIS], a1, a2))

    outer, mid = RHO + W, RHO + W / 2
    if split_end:
        end = [arc([mid, L, 0.0], W / 2, 0.0, 1.0), arc([mid, L, 0.0], W / 2, 1.0, math.pi)]
    elif rounded_end:
        end = [arc([mid, L, 0.0], W / 2, 0.0, math.pi)]
    else:
        end = [brep.make_edge(m, [outer, L, 0.0], [RHO, L, 0.0])]
    edges = ([brep.make_edge(m, [-L, -outer, 0.0], [0.0, -outer, 0.0]), arc([0.0, 0.0, 0.0], outer, -math.pi / 2, 0.0),
              brep.make_edge(m, [outer, 0.0, 0.0], [outer, L, 0.0])] + end
             + [brep.make_edge(m, [RHO, L, 0.0], [RHO, 0.0, 0.0]), arc([0.0, 0.0, 0.0], RHO, -math.pi / 2, 0.0),
                brep.make_edge(m, [0.0, -RHO, 0.0], [-L, -RHO, 0.0]), brep.make_edge(m, [-L, -RHO, 0.0], [-L, -outer, 0.0])])
    plane = gbs.Plane([[0.0, 0.0, 0.0], Z_AXIS, X_AXIS], [-10.0, 10.0, -10.0, 10.0])
    plan = brep.make_face(m, plane, brep.make_wire(m, edges))
    s = brep.explore_solids(m, brep.make_prism(m, plan, [0.0, 0.0, H]).shape)[0]
    inner = faces_where(m, s, lambda p: on_flank(p, RHO))
    outer_flank = faces_where(m, s, lambda p: on_flank(p, outer))
    inner = [f for f in inner if f not in outer_flank]      # (the rounded end touches both)
    return s, inner, faces_where(m, s, lambda p: abs(p[2] - H) < 1e-9), outer_flank


def l_wall_volume():
    """The volume of the L wall: two legs and a quarter of a ring."""
    return (2.0 * L * W + math.pi / 4.0 * ((RHO + W) ** 2 - RHO ** 2)) * H


def corner_area(r):
    """The area a full round of radius r takes off the top of a rib 2 r wide: two corners."""
    return 2.0 * (1.0 - math.pi / 4.0) * r * r


def blade_in_patches(m, at=0.5):
    """The blade of the section "Full round fillets" with its suction side, its pressure side and
    the face of its trailing edge each cut in two faces at the parameter `at` of the span: the same
    geometry, in six B-spline patches, as read from a file. Returns the solid, the suction side
    (2 faces), the trailing edge (2 faces) and the pressure side (2 faces)."""
    down, up = _blade_rows()
    ku, kv = [0.0] * 4 + [0.5] + [1.0] * 4, [0.0] * 4 + [1.0] * 4
    rows = [d[::-1] + u[1:] for d, u in zip(down, up)]

    def halves(poles, k, degree):
        """The B-spline surface of `poles` cut in two along its span, at v = `at`."""
        low, high = (gbs.BSSurface3d(poles, k, kv, degree, 3) for _ in range(2))
        low.trimV(0.0, at)
        high.trimV(at, 1.0)
        return [low, high]

    suction, pressure = (halves([q for row in r for q in row], ku, 3) for r in (up, down))
    trailing = halves([q for row in rows for q in (row[0], row[-1])], [0.0, 0.0, 1.0, 1.0], 1)
    shells = [brep.make_face(m, srf) for srf in suction + pressure + trailing]
    for j in (0, 3):        # the root and the tip, planes bounded by the row and a line
        plane = gbs.Plane([[0.0, 0.0, BLADE_Z[j]], Z_AXIS, X_AXIS], [-5.0, 5.0, -5.0, 5.0])
        ends = [brep.make_vertex(m, rows[j][0]), brep.make_vertex(m, rows[j][-1])]
        n = len(rows[j]) // 2
        lead = brep.make_vertex(m, rows[j][n])
        edges = [brep.make_edge(m, gbs.BSCurve3d(rows[j][n::-1], ku, 3), 0.0, 1.0, lead, ends[0]),
                 brep.make_edge(m, ends[0], ends[1]),
                 brep.make_edge(m, gbs.BSCurve3d(rows[j][n:], ku, 3), 0.0, 1.0, lead, ends[1])]
        shells.append(brep.make_face(m, plane, brep.make_wire(m, edges)))
    s = brep.make_solid(m, brep.sew(m, shells).shells[0], [])

    def face_of(srf):
        u1, u2, v1, v2 = srf.bounds()
        mid = srf.value(0.5 * (u1 + u2), 0.5 * (v1 + v2))
        return next(f for f in brep.explore_faces(m, s) if isinstance(m.face(f).surface, gbs.BSSurface3d)
                    and list(m.face(f).surface.bounds()) == [u1, u2, v1, v2]
                    and math.dist(m.face(f).surface.value(0.5 * (u1 + u2), 0.5 * (v1 + v2)), mid) < 1e-12)

    return s, [face_of(x) for x in suction], [face_of(x) for x in trailing], [face_of(x) for x in pressure]


# the rib with a hump: 0.5 wide, its top flat at the height 1.5 up to x = 1, then an arc of radius
# 1 going down over 30 degrees, then a ramp down to its end x = 3
HUMP_R, HUMP_TURN, HUMP_TOP, HUMP_END = 1.0, math.pi / 6, 1.5, 3.0


def hump_rib(m):
    """The rib with a hump on its top: its profile in the plane y = -W/2 extruded along y. Returns
    the solid, a flank, the top (3 faces) and the other flank."""
    xa = 1.0 + HUMP_R * math.sin(HUMP_TURN)
    za = HUMP_TOP - HUMP_R + HUMP_R * math.cos(HUMP_TURN)
    zl = za - (HUMP_END - xa) * math.tan(HUMP_TURN)
    y = -W / 2
    hump = gbs.EllipseCurve(HUMP_R, HUMP_R, [[1.0, y, HUMP_TOP - HUMP_R], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 0.0, HUMP_TURN)
    edges = [brep.make_edge(m, [0.0, y, 0.0], [HUMP_END, y, 0.0]), brep.make_edge(m, [HUMP_END, y, 0.0], [HUMP_END, y, zl]),
             brep.make_edge(m, [HUMP_END, y, zl], [xa, y, za]), brep.make_edge(m, hump),
             brep.make_edge(m, [1.0, y, HUMP_TOP], [0.0, y, HUMP_TOP]), brep.make_edge(m, [0.0, y, HUMP_TOP], [0.0, y, 0.0])]
    plane = gbs.Plane([[0.0, y, 0.0], [0.0, -1.0, 0.0], X_AXIS], [-10.0, 10.0, -10.0, 10.0])
    s = brep.explore_solids(m, brep.make_prism(m, brep.make_face(m, plane, brep.make_wire(m, edges)), [0.0, W, 0.0]).shape)[0]
    flank = lambda sign: faces_where(m, s, lambda p: abs(p[1] - sign * W / 2) < 1e-12)
    ends = faces_where(m, s, lambda p: abs(p[0]) < 1e-12) + faces_where(m, s, lambda p: abs(p[0] - HUMP_END) < 1e-12)
    bottom = faces_where(m, s, lambda p: abs(p[2]) < 1e-12)
    top = [f for f in brep.explore_faces(m, s) if f not in flank(-1.0) + flank(1.0) + ends + bottom]
    return s, flank(-1.0), top, flank(1.0)


def hump_volumes():
    """The volume of the rib with a hump, and the volume a full round takes off its top: the
    section of the full round, 2 r^2 (1 - pi/4), swept along the line of its centroid, at the depth
    d = r (5/3 - pi/2) / (2 - pi/2) under the top (the flat, the arc of radius 1 - d, the ramp
    from the normal at the end of the arc to x = 3)."""
    R, th, r = HUMP_R, HUMP_TURN, W / 2
    xa, za = 1.0 + R * math.sin(th), HUMP_TOP - R + R * math.cos(th)
    zl = za - (HUMP_END - xa) * math.tan(th)
    given = (HUMP_TOP + (HUMP_TOP - R) * R * math.sin(th) + R * math.sin(th) * R * math.cos(th) / 2
             + R * R * th / 2 + (HUMP_END - xa) * (za + zl) / 2) * W
    d = r * (5.0 / 3.0 - math.pi / 2) / (2.0 - math.pi / 2)
    x0 = xa - d * math.sin(th)
    return given, corner_area(r) * (1.0 + th * (R - d) + (HUMP_END - x0) / math.cos(th))


def oblique_top(m):
    """A rib 0.5 wide, 1 high and 3 long whose top is cut in two faces of one plane by the line
    from (1.2, -0.25) to (1.8, 0.25). Returns the solid, a flank, the top (2 faces) and the other
    flank."""
    s = prism(m, [(0.0, -0.25), (3.0, -0.25), (3.0, 0.25), (0.0, 0.25)], 1.0)
    top = faces_where(m, s, lambda p: abs(p[2] - 1.0) < 1e-12)[0]
    plane = m.face(top).surface
    o, du, dv = (plane.value(*uv) for uv in ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)))
    uv = lambda p: [sum((p[i] - o[i]) * (d[i] - o[i]) for i in range(3)) for d in (du, dv)]
    a, b = [1.2, -0.25, 1.0], [1.8, 0.25, 1.0]
    cut = brep.make_edge(m, a, b)
    e = m.edge(cut)
    brep.split_face(m, top, [(cut, gbs.BSCurve2d([uv(a), uv(b)], [e.u1, e.u1, e.u2, e.u2], 1))])
    return (s, *rib_faces(m, s, 1.0))


def rib_faces(m, s, height):
    """The flanks y = -+0.25 of a straight rib along x and its top faces at `height`."""
    flank = lambda sign: faces_where(m, s, lambda p: abs(p[1] - sign * 0.25) < 1e-12)
    return flank(-1.0), faces_where(m, s, lambda p: abs(p[2] - height) < 1e-12), flank(1.0)


def roof_rib(m):
    """A rib 0.5 wide along x whose top is a roof of two planes meeting at a ridge. Returns the
    solid, a flank, the roof (2 faces) and the other flank."""
    s = prism_x(m, [(-0.25, 0.0), (0.25, 0.0), (0.25, 1.0), (0.0, 1.1), (-0.25, 1.0)], 0.0, 3.0)
    flank = lambda sign: faces_where(m, s, lambda p: abs(p[1] - sign * 0.25) < 1e-12)
    return s, flank(-1.0), faces_where(m, s, lambda p: p[2] > 1.0 - 1e-12), flank(1.0)


def refusal(call, *args):
    """The code and the message of the BRepError raised by `call(*args)`."""
    try:
        call(*args)
    except brep.BRepError as error:
        return error.code, str(error), error.shapes
    raise AssertionError("not refused")


def chapter():
    m = brep.Model()

    # [l_wall]
    s, inner, top, outer = l_wall(m)      # 0.5 thick, 1 high, legs of 2
    print(len(inner), len(top), len(outer))
    # 3 1 3: each flank a plane, a cylinder and a plane
    f = brep.fillet_full_round(m, s, inner, top, outer)
    print(len(brep.explore_faces(m, s)), len(brep.explore_faces(m, f)))
    # 10 12: the top replaced by three faces
    print(sorted(set(surfaces(m, f)) - {"Plane"}))
    # ['CylindricalSurface', 'ToroidalSurface']: a half cylinder on each leg, a half torus round the bend
    # [/l_wall]

    # [order]
    swapped = brep.fillet_full_round(m, s, outer, top, inner)
    reordered = brep.fillet_full_round(m, s, inner[::-1], top, outer[::-1])
    print(abs(volume(m, swapped) - volume(m, f)) < 1e-9, abs(volume(m, reordered) - volume(m, f)) < 1e-9)
    # True True
    # [/order]

    # [incomplete]
    try:
        brep.fillet_full_round(m, s, inner[:1], top, outer[:1])     # a plane on each side
    except brep.BRepError as error:
        print(error)    # ... the sides or the middle go on tangentially past the faces given
        #                 (...): add to faces1 FaceId(6) and FaceId(7); and to faces2 FaceId(2) and FaceId(3)
        print(error.shapes)
        # (FaceId(6), FaceId(7), FaceId(2), FaceId(3)): the faces to add, all sets together
    # [/incomplete]

    # [rounded_end]
    rs, r_inner, r_top, r_outer = l_wall(m, rounded_end=True)    # the end y = 2 a half cylinder
    rounded = brep.fillet_full_round(m, rs, r_inner, r_top, r_outer)
    print(len(brep.explore_faces(m, rounded)), surfaces(m, rounded).count("SphericalSurface"))
    # 13 1: a quarter of a sphere closes the end of the chain
    # [/rounded_end]

    # [blade]
    blade, suction, trailing, pressure = blade_in_patches(m)   # each 2 faces, cut at mid span
    patched = brep.fillet_full_round(m, blade, suction, trailing, pressure)
    whole, w_suction, w_trailing, w_pressure = blunt_blade(m)   # the same blade, uncut
    uncut = brep.fillet_full_round(m, whole, [w_suction], [w_trailing], [w_pressure])
    print(len(brep.explore_faces(m, blade)), len(brep.explore_faces(m, patched)))
    # 8 11: five faces of fillet
    print(abs(volume(m, patched) - volume(m, uncut)) < 2e-8)
    # True: the same solid within the approximation of the skins
    # [/blade]

    # [hump]
    hs, h1, h_top, h2 = hump_rib(m)          # the top: flat, a hump, a ramp
    humped = brep.fillet_full_round(m, hs, h1, h_top, h2)
    print(len(h_top), sorted(set(surfaces(m, humped)) - {"Plane"}))
    # 3 ['CylindricalSurface', 'ToroidalSurface']
    # [/hump]

    # [oblique_top]
    os_, o1, o_top, o2 = oblique_top(m)      # the top cut in two faces of one plane
    one_cylinder = brep.fillet_full_round(m, os_, o1, o_top, o2)
    print(len(o_top), surfaces(m, one_cylinder).count("CylindricalSurface"))
    # 2 1: the fillets of both pieces on one cylinder, merged
    # [/oblique_top]

    # [ridge]
    roof, ro1, ro_top, ro2 = roof_rib(m)     # the top two planes meeting at a ridge
    try:
        brep.fillet_full_round(m, roof, ro1, ro_top, ro2)
    except brep.BRepError as error:
        print(error)    # ... faces of the middle that are not joined tangentially (a ridge: no
        #                 ball is tangent there); fillet the edges of the middle faces with the
        #                 sides instead, at a radius under half the width
    edges = [e for e in brep.explore_edges(m, roof)
             if all(m.vertex(v).pnt[2] > 1.0 - 1e-12 and abs(m.vertex(v).pnt[1]) > 0.2
                    for v in brep.explore_vertices(m, e))]       # the roof with the flanks
    ridged = brep.fillet(m, roof, edges, 0.2)
    print(brep.check(m, ridged).ok())
    # True
    # [/ridge]

    return dict(m=m, s=s, sets=(inner, top, outer), f=f, swapped=swapped, reordered=reordered, rs=rs,
                r_sets=(r_inner, r_top, r_outer), rounded=rounded, blade=blade, blade_sets=(suction, trailing, pressure),
                patched=patched, whole=whole, uncut=uncut, hs=hs, h_sets=(h1, h_top, h2), humped=humped, os=os_,
                o_sets=(o1, o_top, o2), one_cylinder=one_cylinder, roof=roof, roof_sets=(ro1, ro_top, ro2), edges=edges,
                ridged=ridged)


def verify():
    """Checks every result the section states."""
    r = chapter()
    m = r["m"]
    count = lambda: [m.count(t) for t in brep.ShapeType.__members__.values()]
    faces = lambda x: len(brep.explore_faces(m, x))

    # the L wall: 12 faces, a half cylinder, a quarter of a torus and a half cylinder, exact, joined
    # tangentially; the volume taken off 2 r^2 (1 - pi/4) along the middle line of the wall, r = W/2
    s, (inner, top, outer), f = r["s"], r["sets"], r["f"]
    assert (len(inner), len(top), len(outer)) == (3, 1, 3)
    assert [type(m.face(x).surface).__name__ for x in inner].count("CylindricalSurface") == 1
    assert brep.check(m, f).ok() and faces(s) == 10 and faces(f) == 12
    kinds = surfaces(m, f)
    assert kinds.count("CylindricalSurface") == 4 and kinds.count("ToroidalSurface") == 1   # 2 of the flanks
    middle = 2.0 * L + (RHO + W / 2) * math.pi / 2
    taken = corner_area(W / 2) * middle
    assert abs(taken - 0.159972133404) < 1e-12
    assert abs(l_wall_volume() - exact_volume(m, f) - taken) < 5e-9
    tight = brep.FilletOptions()
    tight.tol = 1e-7
    assert abs(l_wall_volume() - exact_volume(m, brep.fillet_full_round(m, s, inner, top, outer, tight)) - taken) < 2e-10
    torus = next(m.face(x).surface for x in brep.explore_faces(m, f)
                 if type(m.face(x).surface).__name__ == "ToroidalSurface")
    assert abs(torus.minor_radius() - W / 2) < 1e-12 and abs(torus.major_radius() - (RHO + W / 2)) < 1e-12
    # the order of the faces in a set and the order of the sides do not matter
    for x in (r["swapped"], r["reordered"]):
        assert faces(x) == 12 and abs(exact_volume(m, x) - exact_volume(m, f)) < 1e-9
    # a set given in part: the message names the faces to add to each set; added, built
    before = count()
    code, message, shapes = refusal(brep.fillet_full_round, m, s, inner[:1], top, outer)
    assert code == brep.BuildErrc.non_generic_configuration, message
    assert "go on tangentially past the faces given" in message and "add to faces1 " in message, message
    assert "faces2" not in message and set(shapes) == set(inner[1:]), message
    code, message, shapes = refusal(brep.fillet_full_round, m, s, inner[:1], top, outer[:1])
    to1, to2 = message.split("add to faces1 ")[1].split("; and to faces2 ")
    assert set(shapes) == set(inner[1:] + outer[1:]), message
    named = lambda text: [x for x in shapes if repr(x) in text]
    assert set(named(to1)) == set(inner[1:]) and set(named(to2)) == set(outer[1:]), message
    # the advice followed: the faces named added to their sets, the same solid
    added = brep.fillet_full_round(m, s, inner[:1] + named(to1), top, outer[:1] + named(to2))
    assert faces(added) == 12 and abs(volume(m, added) - volume(m, f)) < 1e-12
    before = count()
    code, message, shapes = refusal(brep.fillet_full_round, m, s, inner, top, outer[1:2])
    assert "to faces2" in message and set(shapes) == {outer[0], outer[2]}, message
    assert count() == before
    # a face not joined tangentially to the others of its set: invalid_id, naming it
    bottom = faces_where(m, s, lambda p: abs(p[2]) < 1e-12)
    code, message, shapes = refusal(brep.fillet_full_round, m, s, inner + bottom, top, outer)
    assert code == brep.BuildErrc.invalid_id and "not joined tangentially" in message and shapes == tuple(bottom), message
    assert count() == before

    # the rounded end: 13 faces, a quarter of a sphere; pi r^3 / 6 more taken off
    rs, rounded = r["rs"], r["rounded"]
    assert brep.check(m, rounded).ok() and faces(rs) == 10 and faces(rounded) == 13
    assert surfaces(m, rounded).count("SphericalSurface") == 1
    r0 = W / 2
    given = l_wall_volume() + math.pi * r0 * r0 / 2 * H      # the end a half disc past y = L
    taken_end = taken + math.pi * r0 ** 3 / 6
    assert abs(taken_end - 0.168153364273) < 1e-12
    assert abs(given - exact_volume(m, rounded) - taken_end) < 5e-9
    assert abs(given - exact_volume(m, brep.fillet_full_round(m, rs, *r["r_sets"], tight)) - taken_end) < 2e-10

    # the end face given in a set: refused, naming it, saying to leave it out; built without it
    r_inner, r_top, r_outer = r["r_sets"]
    end = [x for x in brep.explore_faces(m, rs) if x not in r_inner + r_top + r_outer
           and type(m.face(x).surface).__name__ == "CylindricalSurface"]
    code, message, shapes = refusal(brep.fillet_full_round, m, rs, r_inner + end, r_top, r_outer)
    assert len(end) == 1 and "leave it out of faces1" in message and shapes == tuple(end), message
    # a rounded end in two faces: unify_faces first, as for one face
    m3 = brep.Model()
    sp, *sets = l_wall(m3, split_end=True)
    code, message, _ = refusal(brep.fillet_full_round, m3, sp, *sets)
    assert "a rounded end of several faces" in message and "unify_faces" in message, message
    brep.unify_faces(m3, m3.shell(m3.solid(sp).outer).faces)
    sets = [faces_where(m3, sp, lambda p: on_flank(p, RHO + W)), faces_where(m3, sp, lambda p: abs(p[2] - H) < 1e-9)]
    sets.insert(0, [x for x in faces_where(m3, sp, lambda p: on_flank(p, RHO)) if x not in sets[0]])
    assert [len(x) for x in sets] == [3, 3, 1]
    assert len(brep.explore_faces(m3, brep.fillet_full_round(m3, sp, sets[0], sets[2], sets[1]))) == 13

    # the blade in patches: 11 faces, the volume of the uncut blade filleted within 2e-8 (9.4e-9 measured)
    blade, patched, uncut = r["blade"], r["patched"], r["uncut"]
    assert brep.check(m, blade).ok() and brep.check(m, patched).ok()
    assert faces(blade) == 8 and faces(patched) == 11
    assert surfaces(m, patched).count("BSSurface3d") + surfaces(m, patched).count("BSSurfaceRational3d") >= 5
    assert abs(volume(m, patched) - volume(m, uncut)) < 2e-8

    # the hump: 8 faces, a half cylinder, a part of a torus, a half cylinder, exact; the volume of
    # the closed form
    hs, humped = r["hs"], r["humped"]
    assert len(r["h_sets"][1]) == 3 and faces(hs) == 8 and faces(humped) == 8 and brep.check(m, humped).ok()
    kinds = surfaces(m, humped)
    assert kinds.count("CylindricalSurface") == 2 and kinds.count("ToroidalSurface") == 1
    hump_given, hump_taken = hump_volumes()
    assert abs(hump_taken - 0.087414065828) < 1e-12
    assert abs(hump_given - exact_volume(m, humped) - hump_taken) < 5e-9
    # one patch of the top given: the patches to add to the middle
    h1, h_top, h2 = r["h_sets"]
    code, message, shapes = refusal(brep.fillet_full_round, m, hs, h1, h_top[:1], h2)
    assert "add to middle" in message and set(shapes) == set(h_top[1:]), message

    # the top cut obliquely: one cylinder, the same solid as unify_faces then one face each
    os_, one_cylinder = r["os"], r["one_cylinder"]
    assert faces(os_) == 7 and faces(one_cylinder) == 6 and brep.check(m, one_cylinder).ok()
    assert surfaces(m, one_cylinder).count("CylindricalSurface") == 1
    m2 = brep.Model()
    u, *_ = oblique_top(m2)
    brep.unify_faces(m2, m2.shell(m2.solid(u).outer).faces)
    u1, u_top, u2 = rib_faces(m2, u, 1.0)
    assert len(u_top) == 1
    unified = brep.fillet_full_round(m2, u, u1, u_top, u2)
    assert abs(volume(m2, unified) - volume(m, one_cylinder)) < 1e-12
    assert abs(exact_volume(m, one_cylinder) - (1.5 - corner_area(0.25) * 3.0)) < 5e-9

    # the ridge: refused, the advice followed
    roof, (ro1, ro_top, ro2) = r["roof"], r["roof_sets"]
    before = count()
    code, message, shapes = refusal(brep.fillet_full_round, m, roof, ro1, ro_top, ro2)
    assert code == brep.BuildErrc.non_generic_configuration and "a ridge" in message, message
    assert "fillet the edges of the middle faces with the sides instead" in message and count() == before
    assert len(r["edges"]) == 2 and brep.check(m, r["ridged"]).ok()

    # refused, saying what to do: the same set on both sides (a message of its own); full_round_geometry
    # takes one face each (its message says to give the sets to fillet_full_round, the faces named)
    code, message, _ = refusal(brep.fillet_full_round, m, s, inner, top, inner)
    assert code == brep.BuildErrc.non_generic_configuration and "the same faces given as both sides" in message
    code, message, shapes = refusal(brep.full_round_geometry, m, s, inner[0], top[0], outer[0])
    assert message.startswith("brep: non-generic configuration: full_round_geometry:") and "add to faces1" not in message
    assert "give the sets of faces to fillet_full_round" in message and set(shapes) == set(inner[1:] + outer[1:]), message
    assert count() == before


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    fine = brep.MeshOptions(deflection=2e-4)

    def pair(name, before, after, shift, camera, zoom, highlight=()):
        """`before` and, moved by `shift`, `after`: the sets of faces `highlight` of `before` in one
        colour each, its other faces in grey; `after` one colour per face."""
        p = rd.plotter()
        for k, x in enumerate((before, after)):
            move = brep.Placement.frame([k * a for a in shift], [1, 0, 0], [0, 1, 0], [0, 0, 1])
            if k == 0 and highlight:
                for f in brep.explore_faces(m, x):
                    color = next((rd.PALETTE[i] for i, group in enumerate(highlight) if f in group), "#d9d9d9")
                    rd.add_shape(p, m, f, color=color, options=fine)
            else:
                rd.add_shape(p, m, brep.copy_shape(m, x, move) if k else x, options=fine)
        p.camera_position = camera
        p.reset_camera()
        p.camera.zoom(zoom)
        rd.save(p, out / name)

    # the sets coloured on the solid given: the inner flank, the top and the outer flank
    pair("fr_l_wall.png", r["s"], r["f"], (3.2, -3.2, 0.0), [(-6.0, -9.0, 8.0), (1.2, -1.0, 0.5), (0.0, 0.0, 1.0)], 1.35,
         r["sets"])
    # from beyond the rounded end
    pair("fr_l_wall_rounded.png", r["rs"], r["rounded"], (-3.2, 3.2, 0.0), [(9.0, 7.0, 7.0), (1.2, -1.0, 0.5), (0.0, 0.0, 1.0)],
         1.35, r["r_sets"])
    pair("fr_blade_patches.png", r["blade"], r["patched"], (0.29, 0.52, 0.0), [(1.9, -0.5, -0.9), (1.15, 0.26, 0.3), (0.0, 0.0, 1.0)],
         1.2, r["blade_sets"])
    # from the side, where the profile of the top shows
    pair("fr_hump.png", r["hs"], r["humped"], (3.8, 0.0, 0.0), [(2.0, -9.0, 4.0), (3.4, 0.0, 0.8), (0.0, 0.0, 1.0)], 1.3,
         r["h_sets"])
    pair("fr_oblique_top.png", r["os"], r["one_cylinder"], (0.0, -1.6, 0.0), [(-6.0, -6.5, 5.0), (1.5, -0.8, 0.5), (0.0, 0.0, 1.0)],
         1.2, r["o_sets"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
