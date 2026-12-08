"""Fillets and chamfers of the native BREP of gbs: the examples of the chapter
`docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python fillets.py            # runs the examples and checks their results
    python fillets.py --render   # also renders the figures of the chapter

Edges of prisms filleted at a radius and chamfered; the geometry of a blend inspected without
changing the model; radius laws along edges and chains of tangent edges; corners where blends
meet (sphere, mitre, vertex blend, setbacks); the root of a blade on its hub; the refusals.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import pygbs.gbs as gbs

brep = gbs.brep

# the blade on its hub is the one of the gallery of examples
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "examples"))
import gbs_examples  # noqa: E402
from getting_started import cylinder  # noqa: E402


def prism(m, points, height):
    """The polygon `points` of the plane z = 0 (counter-clockwise),
    extruded along z by `height`."""
    vertices = [brep.make_vertex(m, [x, y, 0.0]) for x, y in points]
    n = len(vertices)
    edges = [brep.make_edge(m, vertices[i], vertices[(i + 1) % n])
             for i in range(n)]
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-10.0, 10.0, -10.0, 10.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_prism(m, face, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def box(m, a, b, c):
    """The box [0, a] x [0, b] x [0, c]."""
    return prism(m, [(0.0, 0.0), (a, 0.0), (a, b), (0.0, b)], c)


def l_block(m):
    """An L-shaped prism: convex edges outside, a concave one inside."""
    points = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0),
              (0.0, 2.0)]
    return prism(m, points, 1.0)


def edge_near(m, shape, point):
    """The edge of `shape` passing nearest `point` (17 points along each)."""
    best, gap = None, math.inf
    for e in brep.explore_edges(m, shape):
        edge = m.edge(e)
        if edge.degenerate:
            continue
        for k in range(17):
            t = edge.u1 + (edge.u2 - edge.u1) * k / 16
            d = math.dist(edge.curve.value(t), point)
            if d < gap:
                best, gap = e, d
    return best


def vertex_near(m, shape, point):
    """The vertex of `shape` nearest `point`."""
    return min(brep.explore_vertices(m, shape),
               key=lambda v: math.dist(m.vertex(v).pnt, point))


def face_at(m, shape, z):
    """The face of `shape` whose vertices are all at the height z."""
    return next(f for f in brep.explore_faces(m, shape)
                if all(abs(m.vertex(v).pnt[2] - z) < 1e-9
                       for v in brep.explore_vertices(m, f)))


def stadium_slab(m, length, radius, height):
    """A slab on a stadium: two segments joined by half circles, tangent
    at their vertices, extruded along z."""
    L, R = length, radius
    v = [brep.make_vertex(m, p) for p in ([0.0, -R, 0.0], [L, -R, 0.0],
                                           [L, R, 0.0], [0.0, R, 0.0])]
    z, h = [0.0, 0.0, 1.0], math.pi / 2
    # half circles: the angles from the x axis, on [-h, h] and [h, 3 h]
    right = gbs.EllipseCurve(R, R, [[L, 0.0, 0.0], z, [1.0, 0.0, 0.0]],
                             -h, h)
    left = gbs.EllipseCurve(R, R, [[0.0, 0.0, 0.0], z, [1.0, 0.0, 0.0]],
                            h, 3 * h)
    edges = [brep.make_edge(m, v[0], v[1]),
             brep.make_edge(m, right, -h, h, v[1], v[2]),
             brep.make_edge(m, v[2], v[3]),
             brep.make_edge(m, left, h, 3 * h, v[3], v[0])]
    plane = gbs.Plane([[0.0, 0.0, 0.0], z, [1.0, 0.0, 0.0]],
                      [-10.0, 10.0, -10.0, 10.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_prism(m, face, [0.0, 0.0, height])
    return brep.explore_solids(m, sweep.shape)[0]


def faces(m, shape):
    return len(brep.explore_faces(m, shape))


def volume(m, solid):
    return brep.signed_volume(m, m.solid(solid).outer, 128)


def surfaces(m, shape):
    """The type names of the surfaces of the faces of `shape`."""
    return [type(m.face(f).surface).__name__
            for f in brep.explore_faces(m, shape)]


def corner(r):
    """The area a fillet of radius r takes off a right angle."""
    return (1.0 - math.pi / 4.0) * r * r


def chapter():
    """The examples of the chapter, in order; returns what the figures and
    the checks need."""
    # [l_block]
    m = brep.Model()
    block = l_block(m)
    outside = [edge_near(m, block, p)
               for p in ((2.0, 0.5, 1.0), (0.5, 2.0, 1.0))]
    rounded = brep.fillet(m, block, outside, 0.3)     # two convex edges
    inner = edge_near(m, rounded, (1.0, 1.0, 0.5))    # the concave edge
    part = brep.fillet(m, rounded, [inner], 0.25)
    print(brep.check(m, part).ok(), faces(m, part))   # True 11
    print(volume(m, part))                            # 2.97478428...
    # [/l_block]

    # [rounded_box]
    brick = box(m, 2.0, 1.5, 1.0)
    every = brep.explore_edges(m, brick)               # its twelve edges
    soap = brep.fillet(m, brick, every, 0.2)
    print(faces(m, soap), surfaces(m, soap).count("SphericalSurface"))
    # 26 8
    # [/rounded_box]

    # [chamfers]
    plain = box(m, 2.0, 1.5, 1.0)
    edge = edge_near(m, plain, (2.0, 0.75, 1.0))       # along y, on top
    top = face_at(m, plain, 1.0)
    # 0.2 on the top face, 0.3 on the other face of the edge
    bevel = brep.chamfer(m, plain, [edge], top, 0.2, 0.3)
    print(round(volume(m, bevel), 9))                  # 2.955
    cube = box(m, 1.0, 1.0, 1.0)
    edges = [edge_near(m, cube, p) for p in ((0.5, 1.0, 1.0),
                                             (1.0, 0.5, 1.0),
                                             (1.0, 1.0, 0.5))]
    cut = brep.chamfer(m, cube, edges, 0.2)            # 0.2 on both faces
    print(faces(m, cut), round(volume(m, cut), 9))     # 9 0.946
    # [/chamfers]

    # [face_per_edge]
    near = edge_near(m, plain, (0.0, 0.75, 0.0))       # along y, at the bottom
    bottom = face_at(m, plain, 0.0)
    # 0.2 on faces[i] for edges[i]: the top for one, the bottom for the other
    both = brep.chamfer(m, plain, [edge, near], [top, bottom], 0.2, 0.3)
    print(round(volume(m, both), 9))                   # 2.91
    # [/face_per_edge]

    # [geometry]
    g = brep.fillet_geometry(m, block, outside[0], 0.3)
    print(type(g.surface).__name__, g.exact, g.convex)
    # CylindricalSurface True True
    c = g.spine.value(g.t1)          # the centre of the ball at vertex v1
    print([round(math.dist(ct.curve.value(g.t1), c), 12)
           for ct in g.contacts])
    # [0.3, 0.3]: the contacts, on the two faces, at r from the centre
    print([round(t, 12) for t in (g.t1, g.t2, g.a, g.b)])
    # [0.5, -0.5, -0.8, 0.8]
    concave = edge_near(m, block, (1.0, 1.0, 0.5))
    h = brep.fillet_geometry(m, block, concave, 0.25)
    print(type(h.surface).__name__, h.convex)
    # CylindricalSurface False
    face = face_at(m, block, 1.0)
    ch = brep.chamfer_geometry(m, block, edge_near(m, block, (0.5, 2, 1)),
                               face, 0.2, 0.3)
    print(type(ch.surface).__name__, ch.contacts[0].face == face)
    # Plane True
    # [/geometry]

    # [crossed]
    lying = gbs_examples.cylinder(m, 1.0, 4.0, (-2.0, 0.0, 0.0), (1, 0, 0))
    standing = gbs_examples.cylinder(m, 0.4, 1.5)
    tee = brep.fuse(m, lying, standing).solids[0]
    a = 0.4 * math.cos(1.0), 0.4 * math.sin(1.0)
    saddle = edge_near(m, tee, (a[0], a[1], math.sqrt(1.0 - a[1] ** 2)))
    x = brep.fillet_geometry(m, tee, saddle, 0.15)
    print(type(x.surface).__name__, x.exact, x.closed)
    # BSSurfaceRational3d False True
    print(x.deviation < 1e-5)                          # True: approx_tol
    # [/crossed]

    # [law]
    longer = box(m, 2.0, 1.0, 1.0)
    peak = edge_near(m, longer, (1.0, 0.0, 1.0))
    hollow = edge_near(m, longer, (1.0, 1.0, 1.0))
    P = brep.RadiusPoint             # (edge, fraction of its length, radius)
    law = brep.RadiusLaw([P(peak, 0.0, 0.1), P(peak, 0.4, 0.3),
                          P(peak, 1.0, 0.15),
                          P(hollow, 0.0, 0.3), P(hollow, 0.5, 0.1),
                          P(hollow, 1.0, 0.25)],
                         brep.RadiusVariation.Linear)
    for e in (peak, hollow):
        g = brep.fillet_geometry(m, longer, e, law)
        print(len(g.pieces), len(g.creases), len(g.lunes))
    # 2 1 0: a crease where the radius peaks
    # 2 0 1: a lune of the ball where it is hollow
    varied = brep.fillet(m, longer, [peak, hollow], law)
    print(faces(m, varied))                            # 11
    # [/law]

    # [linear]
    g = brep.fillet_geometry(m, longer, peak,
                             brep.RadiusLaw.linear(peak, 0.1, 0.3))
    print(type(g.surface).__name__, g.exact, g.variable)
    # BSSurfaceRational3d False True
    # [/linear]

    # [chain]
    slab = stadium_slab(m, 3.0, 1.0, 0.8)
    rim = [edge_near(m, slab, p) for p in ((1.5, -1.0, 0.8),
                                           (4.0, 0.0, 0.8),
                                           (1.5, 1.0, 0.8),
                                           (-1.0, 0.0, 0.8))]
    edged = brep.fillet(m, slab, rim, 0.2)             # the whole chain
    print(faces(m, edged))                             # 10
    # [/chain]

    # [chain_law]
    smooth = brep.RadiusLaw([P(rim[0], 0.5, 0.08), P(rim[2], 0.5, 0.3)])
    swelling = brep.fillet(m, slab, rim, smooth)       # Smooth by default
    print(faces(m, swelling), surfaces(m, swelling).count("SphericalSurface"))
    # 12 2
    # [/chain_law]

    # [corner]
    sphere = brep.fillet(m, cube, edges, 0.25)
    print(faces(m, sphere), surfaces(m, sphere).count("SphericalSurface"))
    # 10 1
    # [/corner]

    # [mitre]
    tall = box(m, 2.0, 1.0, 1.5)
    along = edge_near(m, tall, (1.0, 0.0, 1.5))        # on top, along x
    upright = edge_near(m, tall, (2.0, 0.0, 0.75))
    two = brep.RadiusLaw([P(along, 0.0, 0.15), P(along, 1.0, 0.15),
                          P(upright, 0.0, 0.3), P(upright, 1.0, 0.3)])
    mitre = brep.fillet(m, tall, [along, upright], two)  # third edge sharp
    print(faces(m, mitre), volume(m, mitre))           # 8 2.96222722...
    # [/mitre]

    # [vertex_blend]
    radii = brep.RadiusLaw([P(e, 0.5, r)
                            for e, r in zip(edges, (0.15, 0.25, 0.35))])
    blended = brep.fillet(m, cube, edges, radii)
    print(faces(m, blended), surfaces(m, blended).count("BSSurface3d"))
    # 10 1: three fillets and one B-spline face at the corner
    # [/vertex_blend]

    # [setbacks]
    v = vertex_near(m, cube, (1.0, 1.0, 1.0))
    options = brep.FilletOptions()
    options.setbacks = [brep.Setback(v, e, 0.4) for e in edges]
    suitcase = brep.fillet(m, cube, edges, 0.15, options)
    print(faces(m, suitcase))                          # 10
    # [/setbacks]

    # [blade]
    hub, root = gbs_examples.blade_on_hub(m)   # root: the edges round it
    footed = brep.fillet(m, hub, root, 0.03)
    print(brep.check(m, footed).ok(), faces(m, footed))   # True 6
    # [/blade]

    # [options]
    tight = brep.FilletOptions(extension=0.0)
    ch = brep.chamfer_geometry(m, plain, edge, top, 0.2, 0.3, tight)
    print((ch.a, ch.b) == (ch.t1, ch.t2))              # True: not continued
    coarse = brep.FilletOptions(approx_tol=1e-3, angular_tol=1e-3)
    y = brep.fillet_geometry(m, tee, saddle, 0.15, coarse)
    print(f"{x.deviation:.2g} {y.deviation:.3g}")      # 5.4e-08 1.02e-05
    print(x.surface.nPolesV(), y.surface.nPolesV())    # 258 66 (along)
    # [/options]

    # [error]
    wide = box(m, 3.0, 2.0, 1.0)
    sides = [edge_near(m, wide, (0.0, 0.0, 0.5)),
             edge_near(m, wide, (0.0, 2.0, 0.5))]
    try:
        brep.fillet(m, wide, sides, 1.1)  # more than half the face x = 0
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration
        print(error)            # ... a blend wider than a face at an end ...
    # [/error]

    # [reason]
    post = cylinder(m, [0.0, 0.0, 0.0], 0.5, 2.0)      # a post of radius 0.5
    crown = edge_near(m, post, (0.0, 0.5, 2.0))        # the circle of its top
    try:
        brep.fillet(m, post, [crown], 0.6)
    except brep.BRepError as error:
        print(error.reason)          # RefusalReason.curvature
        print(f"{error.limit:.9f}")  # 0.500000000: the radius of the post
    domed = brep.fillet(m, post, [crown], 0.49)        # below the limit
    try:
        brep.fillet(m, wide, sides, 1.1)
    except brep.BRepError as error:
        print(error.reason, error.limit)   # RefusalReason.too_large nan
    try:
        brep.chamfer(m, post, [crown], 0.6)            # past the axis of the post
    except brep.BRepError as error:
        print(error.reason)          # RefusalReason.too_large
        print(f"{error.limit:.9f}")  # 0.500000000: the radius of the top disc
    bevelled = brep.chamfer(m, post, [crown], 0.49)
    # [/reason]

    return dict(m=m, block=block, rounded=rounded, part=part, outside=outside, inner=inner, cube=cube, soap=soap,
                plain=plain, edge=edge, top_face=top, bevel=bevel, cut=cut, tee=tee, saddle=saddle,
                x=x, y=y, longer=longer, peak=peak, hollow=hollow, law=law, varied=varied, slab=slab, rim=rim,
                edged=edged, swelling=swelling, sphere=sphere, edges=edges, tall=tall, mitre=mitre, blended=blended,
                vertex=v, suitcase=suitcase, hub=hub, root=root, footed=footed, wide=wide, sides=sides, ch=ch,
                near=near, bottom=bottom, both=both, post=post, crown=crown, domed=domed,
                bevelled=bevelled)


def _both(r1, r2):
    """The volume two fillets of radii r1 and r2 both take off at a corner where their edges meet at
    right angles (the reference of the gallery, `gbs_examples._both`)."""
    return gbs_examples._both(r1, r2)


def verify():
    """Runs the chapter and checks every result it states."""
    import numpy as np

    r = chapter()
    m = r["m"]
    T = brep.ShapeType

    def counts():
        return [m.count(t) for t in (T.Vertex, T.Edge, T.Face, T.Shell, T.Solid)]

    def refused(code, f, *args, **kwargs):
        before = counts()
        try:
            f(*args, **kwargs)
        except brep.BRepError as error:
            assert error.code == code, (error.code, str(error))
            assert counts() == before  # the model left as it was
            return str(error)
        raise AssertionError("not refused")

    # L-shaped block: the volume of the prism, minus two corners, plus the inner one
    assert brep.check(m, r["part"]).ok() and faces(m, r["part"]) == 11
    assert math.isclose(volume(m, r["part"]), 3.0 - 2.0 * corner(0.3) + corner(0.25), rel_tol=1e-9)
    assert math.isclose(volume(m, r["block"]), 3.0, rel_tol=1e-12)  # the solid given, unchanged

    # rounded box: core, slabs, quarter cylinders, eight eighths of a ball
    a, b, c, rr = 2.0, 1.5, 1.0, 0.2
    A, B, C = a - 2 * rr, b - 2 * rr, c - 2 * rr
    exact = A * B * C + 2 * rr * (A * B + B * C + A * C) + math.pi * rr * rr * (A + B + C) + 4.0 / 3.0 * math.pi * rr ** 3
    assert faces(m, r["soap"]) == 26 and surfaces(m, r["soap"]).count("SphericalSurface") == 8
    assert brep.check(m, r["soap"]).ok()
    assert math.isclose(volume(m, r["soap"]), exact, rel_tol=1e-8)

    # chamfers: d1 d2 / 2 along 1.5, then three prisms of d^2 / 2 less their overlaps at the corner
    assert math.isclose(volume(m, r["bevel"]), 3.0 - 0.2 * 0.3 / 2 * 1.5, rel_tol=1e-12)
    assert brep.check(m, r["bevel"]).ok() and math.isclose(volume(m, r["bevel"]), 2.955, rel_tol=1e-12)
    # one face of d1 per edge: two prisms of d1 d2 / 2 along 1.5, on edges without a common face
    both = r["both"]
    assert brep.check(m, both).ok() and faces(m, both) == 8
    assert math.isclose(volume(m, both), 3.0 - 2.0 * 0.2 * 0.3 / 2 * 1.5, rel_tol=1e-12)
    assert math.isclose(volume(m, both), 2.91, rel_tol=1e-12)
    points = {tuple(round(c, 12) for c in m.vertex(v).pnt) for v in brep.explore_vertices(m, both)}
    assert {(1.8, 0.0, 1.0), (2.0, 0.0, 0.7), (0.2, 0.0, 0.0), (0.0, 0.0, 0.3)} <= points
    try:
        brep.chamfer(m, r["plain"], [r["edge"], r["near"]], [r["bottom"], r["top_face"]], 0.2, 0.3)
        raise AssertionError("not refused")
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_id and error.reason == brep.RefusalReason.face_not_of_edge
        assert list(error.shapes) == [r["edge"], r["bottom"]] and math.isnan(error.limit)
    refused(brep.BuildErrc.invalid_options, brep.chamfer, m, r["plain"], [r["edge"], r["near"]], [r["top_face"]], 0.2, 0.3)
    # three chamfers at a corner: three prisms d^2 / 2 less their overlaps (inclusion-exclusion), a point
    d = 0.2
    assert brep.check(m, r["cut"]).ok() and faces(m, r["cut"]) == 9
    assert math.isclose(volume(m, r["cut"]), 1.0 - 1.5 * d * d + 0.75 * d ** 3, rel_tol=1e-12)
    assert math.isclose(volume(m, r["cut"]), 0.946, rel_tol=1e-12)
    corner_points = [v for v in brep.explore_vertices(m, r["cut"])
                     if math.dist(m.vertex(v).pnt, [1.0 - d / 2] * 3) < 1e-9]
    assert len(corner_points) == 1  # the three chamfers meet at (1 - d / 2)^3
    # the d1 on the top face: its contact at z = 1, 0.2 from the edge
    ch = brep.chamfer_geometry(m, r["plain"], r["edge"], r["top_face"], 0.2, 0.3)
    p = ch.spine.value(ch.t1)
    assert ch.contacts[0].face == r["top_face"]
    assert math.isclose(ch.contacts[0].curve.value(ch.t1)[2], 1.0, abs_tol=1e-12)
    assert [math.dist(ct.curve.value(ch.t1), p) for ct in ch.contacts] == pytest_approx([0.2, 0.3], 1e-9)

    # geometry of a fillet, the model not modified
    before = counts()
    g = brep.fillet_geometry(m, r["block"], r["outside"][0], 0.3)
    assert counts() == before
    assert type(g.surface).__name__ == "CylindricalSurface" and g.exact and g.convex and not g.variable
    centre = g.spine.value(g.t1)
    assert [math.dist(ct.curve.value(g.t1), centre) for ct in g.contacts] == pytest_approx([0.3, 0.3], 1e-9)
    assert [g.t1, g.t2, g.a, g.b] == pytest_approx([0.5, -0.5, -0.8, 0.8], 1e-12)
    assert math.isclose(centre[0], 2.0 - 0.3, abs_tol=1e-9) and math.isclose(centre[2], 1.0 - 0.3, abs_tol=1e-9)
    h = brep.fillet_geometry(m, r["block"], edge_near(m, r["block"], (1, 1, 0.5)), 0.25)
    assert type(h.surface).__name__ == "CylindricalSurface" and not h.convex
    face = face_at(m, r["block"], 1.0)
    ch = brep.chamfer_geometry(m, r["block"], edge_near(m, r["block"], (0.5, 2, 1)), face, 0.2, 0.3)
    assert type(ch.surface).__name__ == "Plane" and ch.contacts[0].face == face and ch.exact
    x = r["x"]
    assert type(x.surface).__name__ == "BSSurfaceRational3d" and not x.exact and x.closed and x.deviation < 1e-5
    assert all(ct.deviation < 1e-5 for ct in x.contacts)
    assert x.deviation < 1e-7 and 1e-6 < r["y"].deviation < 1e-4
    # a tangency of 1e-6: the normal of the fillet measured against those of the faces along both contacts
    t6 = brep.fillet_geometry(m, r["tee"], r["saddle"], 0.15, brep.FilletOptions(angular_tol=1e-6))
    for ct in t6.contacts:
        for i in range(201):
            t = t6.a + (t6.b - t6.a) * i / 200
            q, uv = ct.on_blend.value(t), ct.pcurve.value(t)
            nb, nf = gbs.normal_direction(t6.surface, q[0], q[1]), gbs.normal_direction(ct.support, uv[0], uv[1])
            assert math.hypot(nb[1] * nf[2] - nb[2] * nf[1], nb[2] * nf[0] - nb[0] * nf[2], nb[0] * nf[1] - nb[1] * nf[0]) < 1e-6
    assert (r["ch"].a, r["ch"].b) == (r["ch"].t1, r["ch"].t2)

    # radius laws
    gp = brep.fillet_geometry(m, r["longer"], r["peak"], r["law"])
    gh = brep.fillet_geometry(m, r["longer"], r["hollow"], r["law"])
    assert (len(gp.pieces), len(gp.creases), len(gp.lunes)) == (2, 1, 0) and gp.surface is None and gp.variable
    assert (len(gh.pieces), len(gh.creases), len(gh.lunes)) == (2, 0, 1)
    assert brep.check(m, r["varied"]).ok() and faces(m, r["varied"]) == 11
    g = brep.fillet_geometry(m, r["longer"], r["peak"], brep.RadiusLaw.linear(r["peak"], 0.1, 0.3))
    assert type(g.surface).__name__ == "BSSurfaceRational3d" and not g.exact and g.variable and not g.pieces
    # a law of one radius is the constant fillet
    g = brep.fillet_geometry(m, r["longer"], r["peak"], brep.RadiusLaw([brep.RadiusPoint(r["peak"], 0.5, 0.2)]))
    assert type(g.surface).__name__ == "CylindricalSurface" and g.exact and not g.variable
    assert brep.RadiusLaw([brep.RadiusPoint(r["peak"], 0.5, 0.2)]).variation == brep.RadiusVariation.Smooth

    # chains: the slab less the corner along the rim (Pappus on the half circles)
    L, R, H, rr = 3.0, 1.0, 0.8, 0.2
    ar = corner(rr)
    xbar = (rr ** 3 / 2.0 - (math.pi * rr * rr / 4.0) * (rr - 4.0 * rr / (3.0 * math.pi))) / ar
    assert brep.check(m, r["edged"]).ok() and faces(m, r["edged"]) == 10
    assert math.isclose(volume(m, r["edged"]), (2.0 * R * L + math.pi * R * R) * H - ar * (2.0 * L + 2.0 * math.pi * (R - xbar)), rel_tol=1e-6)
    assert brep.check(m, r["swelling"]).ok() and faces(m, r["swelling"]) == 12
    assert surfaces(m, r["swelling"]).count("SphericalSurface") == 2
    # between the volumes of the constant radii at the ends of the law
    lo = volume(m, brep.fillet(m, r["slab"], r["rim"], 0.3))
    hi = volume(m, brep.fillet(m, r["slab"], r["rim"], 0.08))
    assert lo < volume(m, r["swelling"]) < hi
    msg = refused(brep.BuildErrc.non_generic_configuration, brep.fillet, m, r["slab"], r["rim"][:2], 0.2)
    assert "a chain of tangent edges blended in part" in msg

    # corner: one sphere of the radius
    rr = 0.25
    assert brep.check(m, r["sphere"]).ok() and faces(m, r["sphere"]) == 10
    assert math.isclose(volume(m, r["sphere"]), 1.0 - 3.0 * corner(rr) * (1.0 - rr) - rr ** 3 * (1.0 - math.pi / 6.0), rel_tol=1e-9)
    # mitre: two prisms less the volume they both take off (the reference of the gallery)
    r1, r2 = 0.15, 0.3
    assert brep.check(m, r["mitre"]).ok() and faces(m, r["mitre"]) == 8
    assert math.isclose(volume(m, r["mitre"]), 3.0 - 2.0 * corner(r1) - 1.5 * corner(r2) + _both(r1, r2), rel_tol=1e-9)
    # vertex blends: one B-spline face, of 5 sides (three ends of fillets and two joining curves)
    blended, suitcase = r["blended"], r["suitcase"]
    for s, sides in ((blended, 5), (suitcase, 6)):
        assert brep.check(m, s).ok() and faces(m, s) == 10
        vb = [f for f in brep.explore_faces(m, s) if type(m.face(f).surface).__name__ == "BSSurface3d"]
        assert len(vb) == 1
        assert sum(len(m.wire(w).coedges) for w in m.face(vb[0]).wires) == sides
    # the setbacks soften the corner: more material taken off than by the sphere of 0.15
    small = brep.fillet(m, r["cube"], r["edges"], 0.15)
    assert volume(m, suitcase) < volume(m, small) < 1.0
    o = brep.FilletOptions()
    assert o.setbacks == ()  # a tuple, set by assigning a list
    assert (o.tol, o.approx_tol, o.angular_tol, o.extension) == (1e-6, 1e-5, 1e-5, 1.0)
    assert not hasattr(o, "intersect")  # (the options of the intersection: C++ only)
    # the blade root
    assert brep.check(m, r["footed"]).ok() and faces(m, r["footed"]) == 6
    assert volume(m, r["footed"]) > volume(m, r["hub"])  # a concave fillet adds material

    # the edges of the solid given are not edges of the result: picked again on it
    refused(brep.BuildErrc.invalid_id, brep.fillet, m, r["rounded"], [edge_near(m, r["block"], (1.0, 1.0, 0.5))], 0.25)
    # face types: the variable fillet in four pieces and a lune; the chain, cylinders and tori
    assert sorted(surfaces(m, r["varied"])) == sorted(["Plane"] * 6 + ["BSSurfaceRational3d"] * 4 + ["SphericalSurface"])
    assert sorted(surfaces(m, r["edged"])) == sorted(["Plane"] * 4 + ["CylindricalSurface"] * 4 + ["ToroidalSurface"] * 2)
    footed = surfaces(m, r["footed"])  # the blade and the fillet: B-splines
    assert footed.count("BSSurface3d") == 1 and footed.count("BSSurfaceRational3d") == 1
    assert len(r["root"]) == 1 and m.edge(r["root"][0]).v1 == m.edge(r["root"][0]).v2  # one closed edge
    # spheres of n arcs: the eight edges of a pyramid, four meeting at its top (Steiner's formula)
    h, rr = 1.5, 0.1
    pyr = gbs_examples.pyramid(m, h)
    s = brep.fillet(m, pyr, brep.explore_edges(m, pyr), rr)
    lp = math.sqrt(h * h + 1.0)
    rho = h / (1.0 + lp)
    k = (rho - rr) / rho
    ls = 4.0 * 2.0 * math.acos(-1.0 / lp) + 4.0 * math.sqrt(2.0 + h * h) * math.acos(1.0 / (h * h + 1.0))
    steiner = k ** 3 * 4.0 * h / 3.0 + rr * k * k * (4.0 + 4.0 * lp) + rr * rr * k * ls / 2.0 + 4.0 / 3.0 * math.pi * rr ** 3
    assert faces(m, s) == 18 and surfaces(m, s).count("SphericalSurface") == 5
    assert math.isclose(volume(m, s), steiner, rel_tol=1e-8)
    # a concave corner: the inner corner of a pocket, a sphere outside the solid
    rr = 0.2
    pocket = brep.cut(m, box(m, 2.0, 2.0, 2.0), prism_at(m, 1.0)).solids[0]
    inner = [edge_near(m, pocket, p) for p in ((1.5, 1.0, 1.0), (1.0, 1.5, 1.0), (1.0, 1.0, 1.5))]
    s = brep.fillet(m, pocket, inner, rr)
    assert surfaces(m, s).count("SphericalSurface") == 1
    assert math.isclose(volume(m, s), 7.0 + 3.0 * corner(rr) * (1.0 - rr) + rr ** 3 * (1.0 - math.pi / 6.0), rel_tol=1e-9)

    # lighter surfaces with looser tolerances
    assert (r["x"].surface.nPolesV(), r["y"].surface.nPolesV()) == (258, 66)
    # a mitre of two chamfers: 1 - d^2 + d^3 / 3; a mitre of a convex and a concave edge refused
    d = 0.2
    s = brep.chamfer(m, r["cube"], r["edges"][:2], d)
    assert brep.check(m, s).ok() and math.isclose(volume(m, s), 1.0 - d * d + d ** 3 / 3.0, rel_tol=1e-12)
    lb = l_block(m)
    msg = refused(brep.BuildErrc.non_generic_configuration, brep.fillet, m, lb,
                  [edge_near(m, lb, (1.0, 1.0, 0.5)), edge_near(m, lb, (1.5, 1.0, 1.0))], 0.1)

    # more vertex blends: four edges at the top of a pyramid, a concave and two convex edges
    pyr = gbs_examples.pyramid(m, 1.5)
    tops = [edge_near(m, pyr, (x_, y_, 0.75)) for x_, y_ in ((0.5, 0.5), (-0.5, 0.5), (-0.5, -0.5), (0.5, -0.5))]
    s = brep.fillet(m, pyr, tops, brep.RadiusLaw([brep.RadiusPoint(e, 0.5, rv) for e, rv in zip(tops, (0.05, 0.08, 0.11, 0.14))]))
    assert brep.check(m, s).ok() and surfaces(m, s).count("BSSurface3d") == 1
    lb = l_block(m)
    mixed = [edge_near(m, lb, p) for p in ((1.0, 1.0, 0.5), (1.5, 1.0, 1.0), (1.0, 1.5, 1.0))]
    s = brep.fillet(m, lb, mixed, brep.RadiusLaw([brep.RadiusPoint(e, 0.5, rv) for e, rv in zip(mixed, (0.2, 0.1, 0.1))]))
    assert brep.check(m, s).ok() and faces(m, s) == 12 and surfaces(m, s).count("BSSurface3d") == 1
    # a radius dropping toward the corner: a vertex blend too
    pts = []
    for e in r["edges"]:
        at_corner = math.dist(m.vertex(m.edge(e).v1).pnt, (1.0, 1.0, 1.0)) < 1e-9
        pts += [brep.RadiusPoint(e, 0.0, 0.08 if at_corner else 0.25), brep.RadiusPoint(e, 1.0, 0.25 if at_corner else 0.08)]
    s = brep.fillet(m, r["cube"], r["edges"], brep.RadiusLaw(pts, brep.RadiusVariation.Linear))
    assert brep.check(m, s).ok() and surfaces(m, s).count("BSSurface3d") == 1

    # refusals, the model left as it was
    nonG, bounds, ids = brep.BuildErrc.non_generic_configuration, brep.BuildErrc.invalid_bounds, brep.BuildErrc.invalid_id
    msg = refused(nonG, brep.fillet, m, r["wide"], r["sides"], 1.1)
    assert "a blend wider than a face at an end of its edge" in msg
    # the reason of a refusal and its limit: the radius of the post, which a fillet must stay below
    def reason(f, *args):
        try:
            f(*args)
        except brep.BRepError as error:
            return error.code, error.reason, error.limit
        raise AssertionError("not refused")
    code, why, limit = reason(brep.fillet, m, r["wide"], r["sides"], 1.1)
    assert why == brep.RefusalReason.too_large and math.isnan(limit)
    for radius in (0.51, 0.6, 1.0):
        code, why, limit = reason(brep.fillet, m, r["post"], [r["crown"]], radius)
        assert code == nonG and why == brep.RefusalReason.curvature and abs(limit - 0.5) < 1e-12, (radius, code, why, limit)
    # the limit itself (0.4999999999999998 here, read on the margins): refused, as too_large here;
    # a limit read one bit over the radius of curvature would give curvature
    code, why, limit = reason(brep.fillet, m, r["post"], [r["crown"]], limit)
    assert code == nonG and why in (brep.RefusalReason.too_large, brep.RefusalReason.curvature), (code, why, limit)
    assert brep.check(m, brep.fillet(m, r["post"], [r["crown"]], 0.4995)).ok()
    # the domed post: the spandrel of radius 0.49 turned round the axis (Pappus)
    rr = 0.49
    spandrel = (1.0 - math.pi / 4.0) * rr * rr
    centroid = 0.5 - rr * (10.0 - 3.0 * math.pi) / (12.0 - 3.0 * math.pi)
    assert brep.check(m, r["domed"]).ok()
    assert math.isclose(volume(m, r["domed"]), math.pi * 0.25 * 2.0 - 2.0 * math.pi * centroid * spandrel, rel_tol=1e-8)
    # a chamfer whose contact on the top disc folds past its centre: too_large, the limit the radius
    before = counts()
    for d in (0.5, 0.51, 0.6, 1.0):
        code, why, limit = reason(brep.chamfer, m, r["post"], [r["crown"]], d)
        assert code == nonG and why == brep.RefusalReason.too_large and abs(limit - 0.5) < 1e-9, (d, code, why, limit)
    assert counts() == before
    for d in (0.49, 0.999 * 0.5):
        s = r["bevelled"] if d == 0.49 else brep.chamfer(m, r["post"], [r["crown"]], d)
        assert brep.check(m, s).ok()
        # the triangle d x d of the rim turned round the axis (Pappus)
        assert math.isclose(volume(m, s), math.pi * 0.5 - math.pi * (0.5 - d / 3.0) * d * d, rel_tol=1e-8), d
    # the reason of a refusal that is not one of a blend
    code, why, limit = reason(brep.fillet, m, r["wide"], [], 0.1)
    assert code == brep.BuildErrc.empty_input and why == brep.RefusalReason.unspecified
    brep.fillet(m, r["wide"], r["sides"], 0.99)  # under half the face: accepted
    brep.fillet(m, r["wide"], r["sides"][:1], 1.1)  # one edge alone: nothing overlaps
    msg = refused(nonG, brep.fillet, m, r["wide"], r["sides"][:1], 2.5)
    assert "a contact runs off its face" in msg
    refused(bounds, brep.fillet, m, r["wide"], r["sides"], 0.0)
    refused(bounds, brep.fillet, m, r["wide"], r["sides"], 0.1, brep.FilletOptions(extension=-1.0))
    refused(bounds, brep.fillet, m, r["wide"], r["sides"], 0.1, brep.FilletOptions(approx_tol=0.0))
    refused(brep.BuildErrc.empty_input, brep.fillet, m, r["wide"], [], 0.1)
    refused(ids, brep.fillet, m, r["wide"], [r["sides"][0]] * 2, 0.1)
    refused(ids, brep.fillet, m, r["wide"], [r["edge"]], 0.1)  # an edge of another solid
    cube, edges, v = r["cube"], r["edges"], r["vertex"]
    o = brep.FilletOptions()
    o.setbacks = [brep.Setback(v, e, 0.1) for e in edges]
    msg = refused(nonG, brep.fillet, m, cube, edges, 0.15, o)
    assert "a setback shorter than where the contacts of the fillets cross" in msg
    o.setbacks = [brep.Setback(v, e, 1.5) for e in edges]
    refused(nonG, brep.fillet, m, cube, edges, 0.15, o)
    o.setbacks = [brep.Setback(v, edges[0], 0.4)]
    refused(nonG, brep.fillet, m, cube, edges[:1], 0.15, o)
    refused(bounds, brep.chamfer, m, cube, edges, 0.15, o)
    # radius laws
    P = brep.RadiusPoint
    refused(bounds, brep.fillet, m, r["longer"], [r["peak"]], brep.RadiusLaw([P(r["hollow"], 0.5, 0.1)]))
    refused(bounds, brep.fillet, m, r["longer"], [r["peak"]], brep.RadiusLaw([P(r["peak"], 0.5, 0.1), P(r["peak"], 0.5, 0.2)]))
    refused(bounds, brep.fillet, m, r["longer"], [r["peak"]], brep.RadiusLaw([P(r["peak"], 1.5, 0.1)]))
    # a radius dropping steeply, continued with its slope past the vertex: not positive at an end
    msg = refused(nonG, brep.fillet_geometry, m, r["longer"], r["peak"], brep.RadiusLaw.linear(r["peak"], 0.05, 0.5))
    assert "not positive" in msg
    brep.fillet_geometry(m, r["longer"], r["peak"], brep.RadiusLaw.linear(r["peak"], 0.05, 0.5), brep.FilletOptions(extension=0.0))


def prism_at(m, c):
    """The box [c, 2c]^3 (the pocket cut in the box [0, 2c]^3)."""
    return brep.explore_solids(m, brep.copy_shape(m, box(m, c, c, c), brep.Placement.frame([c, c, c], [1, 0, 0], [0, 1, 0],
                                                                                            [0, 0, 1])))[0]


def pytest_approx(values, tol):
    """A list compared within `tol` (pytest.approx without pytest)."""
    class Approx:
        def __eq__(self, other):
            return len(other) == len(values) and all(abs(a - b) <= tol for a, b in zip(other, values))
    return Approx()


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    red = "#d62728"
    fine = brep.MeshOptions(deflection=2e-4)

    def curve_line(c, a, b, n=96):
        return pv.lines_from_points(np.array([c.value(a + (b - a) * i / n) for i in range(n + 1)]))

    def blend(p, g, color):
        """The surface of a blend, its contacts in red, its spine in black."""
        rd.add_shape(p, m, brep.make_face(m, g.surface), color=color, edges=False, options=fine)
        for ct in g.contacts:
            p.add_mesh(curve_line(ct.curve, g.a, g.b), color=red, line_width=6)
        p.add_mesh(curve_line(g.spine, g.a, g.b), color="#222222", line_width=3)

    def shape(name, s, camera=None, zoom=1.2):
        p = rd.plotter()
        rd.add_shape(p, m, s, options=fine)
        if camera:
            p.camera_position = camera
            p.camera.zoom(zoom)
        else:
            rd.frame(p, zoom)
        rd.save(p, out / name)

    shape("fi_l_block.png", r["part"])
    shape("fi_rounded_box.png", r["soap"])

    # the box with a chamfer of 0.2 and 0.3, the cube with three chamfers moved beside it
    p = rd.plotter()
    rd.add_shape(p, m, r["bevel"], options=fine)
    moved = brep.copy_shape(m, r["cut"], brep.Placement.frame([2.6, -1.6, 0.0], [1, 0, 0], [0, 1, 0], [0, 0, 1]))
    rd.add_shape(p, m, moved, options=fine)
    rd.frame(p)
    rd.save(p, out / "fi_chamfers.png")

    # the box with the top edge at x = 2 and the bottom edge at x = 0 chamfered, 0.2 on the top and
    # on the bottom, seen from the side of y = 0 where the sections show
    p = rd.plotter()
    rd.add_shape(p, m, r["both"], options=fine)
    p.camera_position = [(1.0, -5.0, 1.3), (1.0, 0.75, 0.5), (0.0, 0.0, 1.0)]
    p.reset_camera()
    p.camera.zoom(1.3)
    rd.save(p, out / "fi_chamfer_faces.png")

    # the geometry of three blends of the L-shaped block, continued past the vertices
    p = rd.plotter()
    rd.add_shape(p, m, r["block"], opacity=0.3, color="#bbbbbb")
    blocks = [brep.fillet_geometry(m, r["block"], r["outside"][0], 0.3),
              brep.fillet_geometry(m, r["block"], edge_near(m, r["block"], (1, 1, 0.5)), 0.25),
              brep.chamfer_geometry(m, r["block"], edge_near(m, r["block"], (0.5, 2, 1)), face_at(m, r["block"], 1.0), 0.2, 0.3)]
    for k, g in enumerate(blocks):
        blend(p, g, rd.PALETTE[k])
    rd.frame(p)
    rd.save(p, out / "fi_geometry.png")

    shape("fi_variable.png", r["varied"], [(4.2, -2.6, 4.2), (1.0, 0.5, 0.45), (0.0, 0.0, 1.0)], 1.1)
    shape("fi_chain.png", r["swelling"])
    shape("fi_mitre.png", r["mitre"], [(4.2, -3.0, 3.6), (1.6, 0.3, 1.1), (0.0, 0.0, 1.0)], 1.0)
    shape("fi_vertex_blend.png", r["blended"])
    shape("fi_suitcase.png", r["suitcase"])
    shape("fi_blade_root.png", r["footed"], [(-0.55, -0.75, 1.35), (0.05, 0.02, 1.0), (0.0, 0.0, 1.0)], 1.0)

    # a refusal: the contacts of the two fillets, each alone possible, cross on the face x = 0
    p = rd.plotter()
    rd.add_shape(p, m, r["wide"], opacity=0.35, color="#bbbbbb")
    alone = brep.FilletOptions(extension=0.0)
    for k, e in enumerate(r["sides"]):
        blend(p, brep.fillet_geometry(m, r["wide"], e, 1.1, alone), rd.PALETTE[k])
    p.camera_position = [(-2.6, 1.0, 6.0), (1.2, 1.0, 0.5), (0.0, 1.0, 0.0)]
    p.camera.zoom(1.1)
    rd.save(p, out / "fi_refusal.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
