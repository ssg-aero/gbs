"""Offsets and thick solids with the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/07_offsets_and_thick.md`.

    python offsets.py            # runs the examples and checks their results
    python offsets.py --render   # also renders the figures of the chapter

Faces are offset (primitives, the apex of a cone, a B-spline face, a fold), solids are offset with
sharp joints (a box, a rounded slab), hollowed out (an open box, a cup, a closed box), and adjacent
faces of one surface are unified (stacked boxes, two pieces of a B-spline surface, a kink).
"""
from __future__ import annotations

import argparse
import collections
import math
import pathlib

import numpy as np
import pygbs.gbs as gbs

brep = gbs.brep
T = brep.ShapeType


# ---------------------------------------------------------------- shapes
def box(m, a, b, c):
    """The box [0, a] x [0, b] x [0, c]: a rectangle of the plane z = 0,
    extruded along z."""
    corners = [[0.0, 0.0, 0.0], [a, 0.0, 0.0], [a, b, 0.0], [0.0, b, 0.0]]
    v = [brep.make_vertex(m, p) for p in corners]
    edges = [brep.make_edge(m, v[i], v[(i + 1) % 4]) for i in range(4)]
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-1.0, a + 1.0, -1.0, b + 1.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    return brep.explore_solids(m, brep.make_prism(m, face, [0, 0, c]).shape)[0]


def cylinder(m, radius, height):
    """The cylinder of axis z standing on the origin: a disk extruded."""
    frame = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    circle = gbs.EllipseCurve(radius, radius, frame, 0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.0)))
    edge = brep.make_edge(m, circle, 0.0, 2.0 * math.pi, v, v)
    r = 2.0 * radius
    disk = brep.make_face(m, gbs.Plane(frame, [-r, r, -r, r]),
                          brep.make_wire(m, [edge]))
    sweep = brep.make_prism(m, disk, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def cone(m, radius, height):
    """The cone of axis z, base `radius` on z = 0, apex at `height`: a
    right triangle of the plane y = 0 turned around z."""
    pts = [[0.0, 0.0, 0.0], [radius, 0.0, 0.0], [0.0, 0.0, height]]
    v = [brep.make_vertex(m, p) for p in pts]
    edges = [brep.make_edge(m, v[i], v[(i + 1) % 3]) for i in range(3)]
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]],
                      [-1.0, radius + 1.0, -1.0, height + 1.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_revolution(m, face, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    return brep.explore_solids(m, sweep.shape)[0]


def stadium_slab(m, length, radius, height):
    """A slab on a stadium: two planes and two half cylinders, tangent
    along their vertical edges."""
    L, R = length, radius
    v = [brep.make_vertex(m, p) for p in
         ([0.0, -R, 0.0], [L, -R, 0.0], [L, R, 0.0], [0.0, R, 0.0])]
    z = [0.0, 0.0, 1.0]
    right = gbs.EllipseCurve(R, R, [[L, 0.0, 0.0], z, [1.0, 0.0, 0.0]],
                             -math.pi / 2, math.pi / 2)
    left = gbs.EllipseCurve(R, R, [[0.0, 0.0, 0.0], z, [1.0, 0.0, 0.0]],
                            math.pi / 2, 3 * math.pi / 2)
    edges = [brep.make_edge(m, v[0], v[1]),
             brep.make_edge(m, right, -math.pi / 2, math.pi / 2, v[1], v[2]),
             brep.make_edge(m, v[2], v[3]),
             brep.make_edge(m, left, math.pi / 2, 3 * math.pi / 2, v[3], v[0])]
    plane = gbs.Plane([[0.0, 0.0, 0.0], z, [1.0, 0.0, 0.0]],
                      [-10.0, 10.0, -10.0, 10.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_prism(m, face, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def top_face(m, solid):
    """The face of `solid` whose lowest point is the highest."""
    def lowest(f):
        return brep.bounding_box(m, f)[0][2]
    return max(brep.explore_faces(m, solid), key=lowest)


def wavy_surface():
    """A bicubic B-spline surface: 6 x 6 poles over [0, 5]², parameters
    in [0, 3]²."""
    poles = []
    for j in range(6):
        for i in range(6):
            z = 0.3 * math.sin(1.3 * i) * math.cos(0.9 * j) + 0.05 * i * j
            poles.append([float(i), float(j), z])
    k = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]
    return gbs.BSSurface3d(poles, k, k, 3, 3)


def paraboloid_surface():
    """z = (x² + y²) / 2 over [-1, 1]², a biquadratic Bézier patch: its
    radius of curvature is 1 at the origin, on the side of its normal."""
    x, c = [-1.0, 0.0, 1.0], [0.5, -0.5, 0.5]
    poles = [[x[i], x[j], c[i] + c[j]] for j in range(3) for i in range(3)]
    k = [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]
    return gbs.BSSurface3d(poles, k, k, 2, 2)


def patches_at_a_kink():
    """Two bicubic patches sharing a side, x = 3, where their slopes along
    x differ: they meet with a kink (C0)."""
    k = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
    a = [[float(i), float(j), 0.2 * math.cos(j) * i / 3]
         for j in range(4) for i in range(4)]
    b = [[3.0 + i, float(j), 0.2 * math.cos(j) + 0.5 * i]
         for j in range(4) for i in range(4)]
    return gbs.BSSurface3d(a, k, k, 3, 3), gbs.BSSurface3d(b, k, k, 3, 3)


def kinds(m, shape):
    """The number of faces of `shape` on each kind of surface."""
    return dict(collections.Counter(type(m.face(f).surface).__name__
                                    for f in brep.explore_faces(m, shape)))


def volume(m, solid):
    """The volume of a solid: its outer shell and its voids."""
    s = m.solid(solid)
    shells = [s.outer, *s.voids]
    return sum(brep.signed_volume(m, sh, 128) for sh in shells)


def counts(m):
    return [m.count(t) for t in (T.Vertex, T.Edge, T.Face, T.Shell, T.Solid)]


def tutorial():
    """The steps of the chapter, in order; returns what the figures and the
    checks need."""
    r = {}
    # [face]
    m = brep.Model()
    side = gbs.CylindricalSurface(1.0, box=[0.0, 2 * math.pi, 0.0, 2.0])
    f = brep.make_face(m, side)               # the natural face of the surface
    g = brep.offset_face(m, f, 0.25)          # a new face; f is kept
    s = m.face(g).surface
    print(type(s).__name__, s.radius())       # CylindricalSurface 1.25
    # [/face]
    r.update(face_model=m, cyl_face=f, cyl_offset=g)

    # [apex]
    apex = gbs.ConicalSurface(0.0, 0.4, box=[0.0, 2 * math.pi, 0.0, 2.0])
    c = brep.make_face(m, apex)
    print([m.edge(e).degenerate for e in brep.explore_edges(m, c)])
    # [True, False, False]: the apex, the seam, the base circle
    h = brep.offset_face(m, c, 0.1)
    print([m.edge(e).degenerate for e in brep.explore_edges(m, h)])
    # [False, False, False]: the apex is now a circle
    # [/apex]
    r.update(cone_face=c, cone_offset=h)

    # [bspline]
    w = brep.make_face(m, wavy_surface())
    up = brep.offset_face(m, w, 0.4)
    down = brep.offset_face(m, w, -0.4)
    o = m.face(up).surface
    print(type(o).__name__, o.distance())     # OffsetSurface 0.4
    # the offset of an offset: on the same basis, at the sum of the distances
    o2 = m.face(brep.offset_face(m, up, 0.3)).surface
    print(o2.distance())                      # 0.7
    # [/bspline]
    r.update(wavy=w, wavy_up=up, wavy_down=down)

    # [fold]
    p = brep.make_face(m, paraboloid_surface())
    margin, uv = gbs.offset_margin(m.face(p).surface, 0.9)
    print(round(margin, 12), uv)              # 0.1 [0.0, 0.0]
    try:
        brep.offset_face(m, p, 1.0)
    except brep.BRepError as error:
        print(error.code)                     # BuildErrc.invalid_bounds
    # [/fold]
    r.update(paraboloid=p, margin=margin)

    # [solid]
    m = brep.Model()
    b = box(m, 2.0, 1.5, 1.0)
    big = brep.offset_solid(m, b, 0.25)       # a new solid; b is kept
    print(brep.check(m, big).ok(), kinds(m, big))  # True {'Plane': 6}
    print(volume(m, big))                     # 7.5 = 2.5 x 2.0 x 1.5
    # [/solid]
    r.update(model=m, box=b, big=big)

    # [slab]
    slab = stadium_slab(m, 3.0, 1.0, 0.8)
    grown = brep.offset_solid(m, slab, 0.2)
    print(kinds(m, grown))   # {'Plane': 4, 'CylindricalSurface': 2}
    # [/slab]
    r.update(slab=slab, grown=grown)

    # [refused]
    try:
        brep.offset_solid(m, b, -0.6)         # 1.0 - 2 x 0.6 < 0
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration
        print(error)            # ...: offset_solid: a face vanishes (...)
    # [/refused]

    # [thick]
    top = top_face(m, b)
    shell = brep.make_thick(m, b, [top], 0.1)   # open at the top
    print(len(brep.explore_faces(m, shell)))    # 11
    print(volume(m, shell))                     # 0.894
    closed = brep.make_thick(m, b, [], 0.1)     # no face removed
    print(len(m.solid(closed).voids))           # 1
    # [/thick]
    r.update(top=top, thick_box=shell, closed=closed)

    # [cup]
    cyl = cylinder(m, 1.0, 2.0)
    cup = brep.make_thick(m, cyl, [top_face(m, cyl)], 0.1)
    print(kinds(m, cup))     # {'CylindricalSurface': 2, 'Plane': 3}
    # [/cup]
    r.update(cylinder=cyl, cup=cup)

    # [unify]
    mu = brep.Model()
    a = box(mu, 2.0, 3.0, 4.0)
    above = brep.Placement()
    above.t = [0.0, 0.0, 4.0]
    b2 = brep.copy_shape(mu, a, above)        # the same box, on top of a
    raw = brep.fuse(mu, a, b2, unify=False)
    print(len(brep.explore_faces(mu, raw.shape)))        # 10
    sh = brep.explore_shells(mu, raw.shape)[0]
    faces, report = brep.unify_faces(mu, mu.shell(sh).faces)
    print(len(faces), report.faces_merged, report.edges_joined)  # 6 4 4
    print(len(brep.explore_faces(mu, raw.shape)))        # 6: shell updated
    # [/unify]
    r.update(unify_model=mu, stacked=raw.shape, report=report)

    # [join]
    mj = brep.Model()
    left, right = gbs.split_u(wavy_surface(), 1.5)  # two B-spline surfaces
    pieces = [brep.make_face(mj, left), brep.make_face(mj, right)]
    sewn = brep.sew(mj, pieces)
    faces, report = brep.unify_faces(mj, mj.shell(sewn.shells[0]).faces)
    print(len(faces), report.surfaces_joined)            # 1 1
    a, b3 = patches_at_a_kink()
    sewn = brep.sew(mj, [brep.make_face(mj, a), brep.make_face(mj, b3)])
    faces, report = brep.unify_faces(mj, mj.shell(sewn.shells[0]).faces)
    print(len(faces), report.faces_merged)               # 2 0
    # [/join]
    r.update(join_model=mj, joined_report=report)
    return r


def verify():
    """Runs the chapter and checks every result it states."""
    r = tutorial()

    # offset_face: exact primitives, the same parametrization
    m = r["face_model"]
    f, g = r["cyl_face"], r["cyl_offset"]
    s, so = m.face(f).surface, m.face(g).surface
    assert type(so).__name__ == "CylindricalSurface"
    assert math.isclose(so.radius(), 1.25, rel_tol=1e-15)
    assert brep.check(m, g).ok()
    for u, v in ((0.3, 0.2), (2.0, 1.7), (5.9, 1.0)):
        n = np.cross(s.value(u, v, 1, 0), s.value(u, v, 0, 1))
        n /= np.linalg.norm(n)
        q = np.asarray(s.value(u, v)) + 0.25 * n
        assert np.linalg.norm(np.asarray(so.value(u, v)) - q) < 1e-12
    # a sphere offset by -1 (a point) is refused, the model as it was
    sp = brep.make_face(m, gbs.SphericalSurface(1.0))
    before = counts(m)
    try:
        brep.offset_face(m, sp, -1.0)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_bounds
    assert counts(m) == before
    assert m.face(brep.offset_face(m, sp, -0.5)).surface.radius() == 0.5
    assert m.face(brep.offset_face(m, sp, 0.5)).surface.radius() == 1.5
    # the torus: its minor radius; the plane: moved along its normal
    tor = brep.make_face(m, gbs.ToroidalSurface(3.0, 1.0))
    ot = m.face(brep.offset_face(m, tor, 0.25)).surface
    assert type(ot).__name__ == "ToroidalSurface" and ot.minor_radius() == 1.25 and ot.major_radius() == 3.0
    pl = brep.make_face(m, gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], [0.0, 1.0, 0.0, 1.0]))
    op = m.face(brep.offset_face(m, pl, 0.25)).surface
    assert type(op).__name__ == "Plane" and np.allclose(op.value(0.5, 0.5), [0.5, 0.5, 0.25])

    # the apex of a cone becomes a closed edge, a circle of radius d cos a
    c, h = r["cone_face"], r["cone_offset"]
    cone_edges = brep.explore_edges(m, c)
    assert [m.edge(e).degenerate for e in cone_edges] == [True, False, False]
    uses = collections.Counter(ce.edge.index for w in m.face(c).wires for ce in m.wire(w).coedges)
    assert uses[cone_edges[1].index] == 2                            # the seam, twice in the wire
    assert m.edge(cone_edges[2]).v1 == m.edge(cone_edges[2]).v2      # the base circle, closed
    assert [m.edge(e).degenerate for e in brep.explore_edges(m, h)] == [False, False, False]
    assert brep.check(m, h).ok()
    assert type(m.face(h).surface).__name__ == "ConicalSurface"
    apex_edges = [e for e in brep.explore_edges(m, h) if m.edge(e).v1 == m.edge(e).v2]
    circles = [e for e in apex_edges if abs(m.edge(e).curve.value(m.edge(e).u1)[2]) < 0.2]
    assert len(circles) == 1
    ed = m.edge(circles[0])
    pts = [np.asarray(ed.curve.value(ed.u1 + (ed.u2 - ed.u1) * k / 8)) for k in range(9)]
    radius = 0.1 * math.cos(0.4)
    assert all(abs(math.hypot(p[0], p[1]) - radius) < 1e-9 for p in pts)
    # on the other side, the offset would cross the apex: refused
    try:
        brep.offset_face(m, c, -0.1)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_bounds

    # B-spline face: an OffsetSurface along S_u x S_v, the same parameters
    w, up = r["wavy"], r["wavy_up"]
    S, O = m.face(w).surface, m.face(up).surface
    assert type(O).__name__ == "OffsetSurface" and O.distance() == 0.4
    for u, v in ((0.5, 0.5), (1.3, 2.1), (2.8, 2.6)):
        n = np.cross(S.value(u, v, 1, 0), S.value(u, v, 0, 1))
        n /= np.linalg.norm(n)
        assert np.linalg.norm(np.asarray(O.value(u, v)) - (np.asarray(S.value(u, v)) + 0.4 * n)) < 1e-12
    o2 = m.face(brep.offset_face(m, up, 0.3)).surface
    assert math.isclose(o2.distance(), 0.7, rel_tol=1e-15)
    assert type(o2.basis()).__name__ == "BSSurface3d"
    assert brep.check(m, r["wavy_down"]).ok()

    # the paraboloid: margin 1 - d k at the origin; 1.0 folds
    assert math.isclose(r["margin"], 0.1, abs_tol=1e-12)
    before = counts(m)
    for d in (1.0, 1.2):
        try:
            brep.offset_face(m, r["paraboloid"], d)
            assert False
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.invalid_bounds
    assert counts(m) == before
    brep.offset_face(m, r["paraboloid"], 0.9)
    brep.offset_face(m, r["paraboloid"], -5.0)   # away from the normal: no fold

    # offset_solid: sharp joints
    m = r["model"]
    b, big = r["box"], r["big"]
    assert brep.check(m, big).ok() and kinds(m, big) == {"Plane": 6}
    assert math.isclose(volume(m, big), 2.5 * 2.0 * 1.5, rel_tol=1e-12)
    small = brep.offset_solid(m, b, -0.2)
    assert math.isclose(volume(m, small), 1.6 * 1.1 * 0.6, rel_tol=1e-12)
    grown = r["grown"]
    assert brep.check(m, grown).ok()
    assert kinds(m, grown) == {"Plane": 4, "CylindricalSurface": 2} == kinds(m, r["slab"])
    radii = [m.face(f).surface.radius() for f in brep.explore_faces(m, grown)
             if type(m.face(f).surface).__name__ == "CylindricalSurface"]
    assert np.allclose(radii, [1.2, 1.2], rtol=1e-12)
    exact = (2 * 1.2 * 3.0 + math.pi * 1.2 ** 2) * (0.8 + 2 * 0.2)
    assert math.isclose(volume(m, grown), exact, rel_tol=1e-7)
    assert len(brep.explore_edges(m, grown)) == len(brep.explore_edges(m, r["slab"])) == 12
    # refusals, the model as it was
    before = counts(m)
    for d in (-0.5, -0.6):
        try:
            brep.offset_solid(m, b, d)
            assert False
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.non_generic_configuration
            assert "a face vanishes" in str(error)
    assert counts(m) == before
    # the apex of a cone, on both sides: refused, the model as it was. Which check refuses it
    # depends on the last bit of the semi-angle of the revolved cone (the apex exactly at the end of
    # the box of its face, or 4e-16 past it): the fold of the offset, or the apex whose offset is
    # not a point (both true of the inward offset; the second of the outward one)
    k = cone(m, 1.0, 2.0)
    before = counts(m)
    for d in (0.1, -0.1):
        try:
            brep.offset_solid(m, k, d)
            assert False
        except brep.BRepError as error:
            assert error.code == brep.BuildErrc.non_generic_configuration, (d, str(error))
            assert "the offset folds" in str(error) or "a pole whose offset is not a point (the apex of a cone)" in str(error), str(error)
    assert counts(m) == before
    try:
        brep.offset_solid(m, b, 1e-7)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_bounds
    o = brep.OffsetOptions()
    assert o.tol == 1e-6 and o.max_extension == 100.0
    brep.offset_solid(m, b, 0.25, brep.OffsetOptions(tol=1e-7))

    # make_thick
    shell, closed = r["thick_box"], r["closed"]
    assert brep.check(m, shell).ok() and len(brep.explore_faces(m, shell)) == 11
    # 5 outer walls, 5 inner walls (the inner bottom at z = 0.1), the rim at z = 1
    flat = [f for f in brep.explore_faces(m, shell)
            if abs(brep.bounding_box(m, f)[0][2] - brep.bounding_box(m, f)[1][2]) < 1e-5]
    heights = sorted(round(brep.bounding_box(m, f)[0][2] + 1e-6, 3) for f in flat)
    assert heights == [0.0, 0.1, 1.0]   # the bottom, the inner bottom, the rim
    assert math.isclose(volume(m, shell), 2.0 * 1.5 * 1.0 - 1.8 * 1.3 * 0.9, rel_tol=1e-12)
    assert brep.check(m, closed).ok() and len(m.solid(closed).voids) == 1
    assert math.isclose(volume(m, closed), 3.0 - 1.8 * 1.3 * 0.8, rel_tol=1e-12)
    outward = brep.make_thick(m, b, [r["top"]], -0.1)
    assert math.isclose(volume(m, outward), 2.2 * 1.7 * 1.1 - 3.0, rel_tol=1e-12)
    before = counts(m)
    try:
        brep.make_thick(m, b, [], 0.6)    # the inner box vanishes
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.non_generic_configuration
    assert counts(m) == before
    try:
        brep.make_thick(m, b, [brep.explore_faces(m, r["slab"])[0]], 0.1)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_id
    cup = r["cup"]
    assert brep.check(m, cup).ok()
    assert kinds(m, cup) == {"Plane": 3, "CylindricalSurface": 2}
    assert math.isclose(volume(m, cup), math.pi * (2.0 - 0.81 * 1.9), rel_tol=1e-6)

    # unify
    mu = r["unify_model"]
    assert len(brep.explore_faces(mu, r["stacked"])) == 6 and brep.check(mu, r["stacked"]).ok()
    rep = r["report"]
    assert (rep.faces_merged, rep.edges_joined, rep.faces_planed, rep.poles_reframed, rep.surfaces_joined) == (4, 4, 0, 0, 0)
    assert len(rep.history) == 4
    assert len(brep.explore_faces(mu, brep.fuse(mu, *_two_boxes(mu)).shape)) == 6
    # two pieces of one B-spline surface: one face on their join; a kink: two faces
    mj = brep.Model()
    left, right = gbs.split_u(wavy_surface(), 1.5)
    sewn = brep.sew(mj, [brep.make_face(mj, left), brep.make_face(mj, right)])
    faces, report = brep.unify_faces(mj, mj.shell(sewn.shells[0]).faces)
    assert len(faces) == 1 and report.surfaces_joined == 1 and report.faces_merged == 1
    assert brep.check(mj, sewn.shells[0]).ok()
    assert r["joined_report"].faces_merged == 0 and r["joined_report"].surfaces_joined == 0


def _two_boxes(m):
    a = box(m, 2.0, 3.0, 4.0)
    p = brep.Placement()
    p.t = [0.0, 0.0, 4.0]
    return a, brep.copy_shape(m, a, p)


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = tutorial()
    m = r["model"]

    def offset_figure(source, result, name, zoom):
        p = rd.plotter()
        rd.add_shape(p, m, source, color="#bbbbbb", edges=False)
        rd.add_shape(p, m, result, opacity=0.45)
        lines = rd.edge_lines(m, source)
        p.add_mesh(lines, color="#d62728", line_width=5,
                   render_lines_as_tubes=True)
        rd.frame(p, zoom=zoom)
        rd.save(p, out / name)

    offset_figure(r["box"], r["big"], "of_box.png", 1.0)
    offset_figure(r["slab"], r["grown"], "of_slab.png", 1.3)

    # the open box, and the cup with a quarter cut away to show its wall
    cut_quarter = box(m, 2.0, 2.0, 4.0)
    p = brep.Placement()
    p.t = [0.0, -2.0, -1.0]
    tool = brep.explore_solids(m, brep.copy_shape(m, cut_quarter, p))[0]
    cutaway = brep.cut(m, r["cup"], tool).shape
    p = brep.Placement()
    p.t = [3.2, 0.75, 0.0]
    cup = brep.copy_shape(m, cutaway, p)
    pl = rd.plotter()
    rd.add_shape(pl, m, r["thick_box"])
    rd.add_shape(pl, m, cup)
    pl.view_isometric()
    pl.camera.elevation = 15
    pl.reset_camera()
    pl.camera.zoom(1.25)
    rd.save(pl, out / "of_thick.png")

    # a B-spline face (grey) and its offsets at +0.4 (blue) and -0.4 (orange)
    fm = r["face_model"]
    pl = rd.plotter()
    rd.add_shape(pl, fm, r["wavy"], color="#bbbbbb")
    rd.add_shape(pl, fm, r["wavy_up"], color="#4e79a7", opacity=0.85)
    rd.add_shape(pl, fm, r["wavy_down"], color="#f28e2b", opacity=0.85)
    rd.frame(pl, zoom=1.3)
    rd.save(pl, out / "of_bspline.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
