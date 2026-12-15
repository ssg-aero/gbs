"""Python bindings of stage 2 of the BREP kernel (gbs.brep): classification, section, split,
booleans, sweeps, offset."""
import math
import os

import pytest

import pygbs.gbs as gbs

brep = gbs.brep
STEP_DIR = os.path.join(os.path.dirname(__file__), "..", "..", "tests", "in", "step")


def read(m, name):
    root, report = brep.read_step(m, os.path.join(STEP_DIR, name))
    assert report.check.ok()
    return root


def translation(t):
    p = brep.Placement()
    p.t = t
    return p


def volume(m, shape):
    v = 0.
    for s in brep.explore_solids(m, shape):
        sol = m.solid(s)
        v += brep.signed_volume(m, sol.outer, 128)
        for c in sol.voids:
            v += brep.signed_volume(m, c, 128)
    return v


def test_classify_and_section():
    m = brep.Model()
    box = read(m, "box.stp")  # 2 x 3 x 4
    solid = brep.explore_solids(m, box)[0]
    assert brep.classify(m, solid, [1., 1.5, 2.]) == brep.Location.In
    assert brep.classify(m, solid, [0., 1.5, 2.]) == brep.Location.On
    assert brep.classify(m, solid, [5., 5., 5.]) == brep.Location.Out
    face = brep.explore_faces(m, box)[0]
    uv = brep.interior_point(m, face)
    assert brep.classify(m, face, uv) == brep.Location.In
    plane = gbs.Plane([[0., 0., 1.], [0., 0., 1.], [1., 0., 0.]], [-10., 10., -10., 10.])
    sec = brep.section(m, box, plane)
    assert sec.complete and len(sec.edges) == 4 and len(sec.wires) == 1
    assert m.wire(sec.wires[0]).closed


def test_split_and_booleans():
    m = brep.Model()
    a = read(m, "box.stp")
    b = brep.copy_shape(m, a, translation([1., 1., 1.]))
    assert math.isclose(volume(m, brep.fuse(m, a, b).shape), 24. + 24. - 6., rel_tol=2e-3)
    assert math.isclose(volume(m, brep.common(m, a, b).shape), 6., rel_tol=2e-3)
    r = brep.cut(m, a, b)
    assert len(r.solids) == 1
    assert math.isclose(volume(m, r.shape), 18., rel_tol=2e-3)
    assert brep.check(m, r.shape).ok()
    assert {o for _, o in r.faces} == {brep.FaceOrigin.A, brep.FaceOrigin.B}
    # a sphere touching the box at a point: two solids
    sph = read(m, "sphere.stp")
    touching = brep.copy_shape(m, sph, brep.Placement.frame([1., 1.5, 7.], [1., 0., 0.], [0., 0., -1.], [0., 1., 0.]))
    f = brep.fuse(m, a, touching)
    assert len(f.solids) == 2
    assert math.isclose(volume(m, f.shape), 24. + 36. * math.pi, rel_tol=2e-3)
    # a box resting on an edge on the top of the other: two solids touching along it
    c = math.sqrt(0.5)
    tilted = brep.copy_shape(m, a, brep.Placement.frame([0., 1.5, 4.], [1., 0., 0.], [0., c, c], [0., -c, c]))
    assert brep.section(m, a, tilted).edges_on_faces
    f = brep.fuse(m, a, tilted)
    assert len(f.solids) == 2
    assert math.isclose(volume(m, f.shape), 48., rel_tol=2e-3)
    assert brep.check(m, f.shape).ok()
    # stacked boxes: the sides of both unified into one face each (a box 2 x 3 x 8), or kept apart
    up = brep.copy_shape(m, a, translation([0., 0., 4.]))
    assert len(brep.explore_faces(m, brep.fuse(m, a, up).shape)) == 6
    raw = brep.fuse(m, a, up, unify=False)
    assert len(brep.explore_faces(m, raw.shape)) == 10
    # unified afterwards: the same box, its shell updated
    faces, rep = brep.unify_faces(m, m.shell(brep.explore_shells(m, raw.shape)[0]).faces)
    assert len(faces) == 6 and rep.faces_merged == 4 and len(rep.history) == 4
    assert len(brep.explore_faces(m, raw.shape)) == 6
    assert brep.check(m, raw.shape).ok()
    # pieces of one B-spline surface, each on a surface of its own: one face on their join
    mb = brep.Model()
    ku, kv = [0., 0., 0., 0., 1., 2., 3., 3., 3., 3.], [0., 0., 0., 0., 1., 2., 2., 2., 2.]
    wavy = gbs.BSSurface3d([[float(i), float(j), 0.3 * math.sin(1.1 * i) * math.cos(0.7 * j)] for j in range(5) for i in range(6)], ku, kv, 3, 3)
    left, right = gbs.split_u(wavy, 1.5)
    sewn = brep.sew(mb, [brep.make_face(mb, left), brep.make_face(mb, right)], tol=1e-6)
    faces, rep = brep.unify_faces(mb, mb.shell(sewn.shells[0]).faces)
    assert len(faces) == 1 and rep.surfaces_joined == 1 and rep.faces_merged == 1
    assert brep.check(mb, sewn.shells[0]).ok()
    # split by a plane: the four sides in two
    plane = gbs.Plane([[0., 0., 2.], [0.2, 0.1, 1.], [1., 0., 0.]], [-10., 10., -10., 10.])
    s = brep.split(m, a, plane)
    assert len(s.faces) == 4
    assert len(brep.explore_faces(m, a)) == 10


def test_sweeps_and_offset():
    m = brep.Model()
    plate = read(m, "plate_inch.stp")  # 4 x 2 in with a hole, in mm
    face = brep.explore_faces(m, plate)[0]
    prism = brep.make_prism(m, face, [0., 0., 10.])
    area = (8. - math.pi * 0.25) * 25.4 * 25.4
    assert math.isclose(volume(m, prism.shape), area * 10., rel_tol=2e-3)
    ring = brep.make_revolution(m, face, [0., -100., 0.], [1., 0., 0.], math.pi)
    assert brep.check(m, ring.shape).ok()
    cyl = read(m, "cylinder.stp")
    for f in brep.explore_faces(m, cyl):
        g = brep.offset_face(m, f, 1.)
        assert brep.check(m, g).ok()


def test_pipe():
    m = brep.Model()
    # a disk r 1 around the circle R 4: a torus 2 pi² R r²
    ax = [[4., 0., 0.], [0., 1., 0.], [1., 0., 0.]]
    e = brep.make_edge(m, gbs.EllipseCurve(1., 1., ax))
    disk = brep.make_face(m, gbs.Plane(ax, [-2., 2., -2., 2.]), brep.make_wire(m, [e]))
    path = brep.make_edge(m, gbs.EllipseCurve(4., 4., [[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]]))
    t = brep.make_pipe(m, disk, path)
    assert t.approximated == 0
    assert brep.check(m, t.shape).ok()
    assert math.isclose(volume(m, t.shape), 8. * math.pi**2, rel_tol=2e-3)
    o = brep.PipeOptions(frame=brep.PipeFrame.Frenet, approx_tol=1e-6)
    assert o.frame == brep.PipeFrame.Frenet and o.approx_tol == 1e-6
    assert brep.check(m, brep.make_pipe(m, disk, path, o).shape).ok()
    # Frenet along a segment: no frame
    seg = brep.make_edge(m, [4., 0., 0.], [4., 3., 0.])
    try:
        brep.make_pipe(m, disk, seg, o)
        assert False
    except brep.BRepError:
        pass


def test_offset_solid_and_thick():
    m = brep.Model()
    pts = [[0., 0., 0.], [2., 0., 0.], [2., 1.5, 0.], [0., 1.5, 0.]]
    edges = [brep.make_edge(m, pts[i], pts[(i + 1) % 4]) for i in range(4)]
    base = brep.make_face(m, gbs.Plane([[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]], [-5., 5., -5., 5.]), brep.make_wire(m, edges))
    box = brep.explore_solids(m, brep.make_prism(m, base, [0., 0., 1.]).shape)[0]
    big = brep.offset_solid(m, box, 0.25)
    assert brep.check(m, big).ok()
    assert math.isclose(brep.signed_volume(m, m.solid(big).outer, 64), 2.5 * 2. * 1.5, rel_tol=1e-9)
    top = [f for f in brep.explore_faces(m, box) if brep.mesh(m, f).vertices[:, 2].min() > 1. - 1e-12]
    assert len(top) == 1
    cup = brep.make_thick(m, box, top, 0.1, brep.OffsetOptions(tol=1e-7))
    assert brep.check(m, cup).ok()
    assert math.isclose(brep.mesh(m, cup).volume(), 3. - 1.8 * 1.3 * 0.9, rel_tol=1e-9)
    try:
        brep.offset_solid(m, box, -0.8)
        assert False
    except brep.BRepError:
        pass


def test_fillet_and_chamfer_geometry():
    m = brep.Model()
    pts = [[0., 0., 0.], [2., 0., 0.], [2., 1.5, 0.], [0., 1.5, 0.]]
    edges = [brep.make_edge(m, pts[i], pts[(i + 1) % 4]) for i in range(4)]
    base = brep.make_face(m, gbs.Plane([[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]], [-5., 5., -5., 5.]), brep.make_wire(m, edges))
    box = brep.explore_solids(m, brep.make_prism(m, base, [0., 0., 1.]).shape)[0]
    # the top edge along y at x = 2
    edge = next(e for e in brep.explore_edges(m, box)
                if all(abs(m.edge(e).curve.value(t)[0] - 2.) < 1e-12 and abs(m.edge(e).curve.value(t)[2] - 1.) < 1e-12
                       for t in (m.edge(e).u1, m.edge(e).u2)))
    r = 0.3
    f = brep.fillet_geometry(m, box, edge, r)
    assert f.convex and f.exact and isinstance(f.surface, gbs.CylindricalSurface)
    c = f.spine.value(f.t1)
    assert math.isclose(c[0], 2. - r, abs_tol=1e-9) and math.isclose(c[2], 1. - r, abs_tol=1e-9)
    for ct in f.contacts:
        assert math.dist(ct.curve.value(f.t1), c) == pytest.approx(r, abs=1e-9)
    # 0.2 on the top face, 0.3 on the side
    top = next(f for f in brep.explore_faces(m, box)
               if all(abs(m.vertex(v).pnt[2] - 1.) < 1e-12 for v in brep.explore_vertices(m, f)))
    ch = brep.chamfer_geometry(m, box, edge, top, 0.2, 0.3, brep.FilletOptions(extension=0.))
    assert isinstance(ch.surface, gbs.Plane) and ch.exact
    assert ch.contacts[0].face == top
    assert (ch.a, ch.b) == (ch.t1, ch.t2)
    p = ch.spine.value(ch.t1)
    assert [math.dist(ct.curve.value(ch.t1), p) for ct in ch.contacts] == pytest.approx([0.2, 0.3], abs=1e-9)
    assert ch.contacts[0].curve.value(ch.t1)[2] == pytest.approx(1., abs=1e-12)
    # no caps but for a full round with rounded ends (stage 8, PR 6, code review): a fillet at a
    # radius, at a radius law, a chamfer
    law = brep.RadiusLaw.linear(edge, r1=0.1, r2=0.3)
    assert not f.caps and not ch.caps and not brep.fillet_geometry(m, box, edge, law).caps
    assert brep.BlendCap.t.__doc__ and brep.EdgeBlend.caps.__doc__
    with pytest.raises(brep.BRepError):
        brep.fillet_geometry(m, box, edge, 1.2)  # wider than the side face
    with pytest.raises(brep.BRepError):
        brep.fillet_geometry(m, box, edge, 0.1, brep.FilletOptions(extension=-1.))


def test_fillet_and_chamfer():
    m = brep.Model()
    pts = [[0., 0., 0.], [2., 0., 0.], [2., 1.5, 0.], [0., 1.5, 0.]]
    edges = [brep.make_edge(m, pts[i], pts[(i + 1) % 4]) for i in range(4)]
    base = brep.make_face(m, gbs.Plane([[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]], [-5., 5., -5., 5.]), brep.make_wire(m, edges))
    box = brep.explore_solids(m, brep.make_prism(m, base, [0., 0., 1.]).shape)[0]

    def top_edge(x):
        return next(e for e in brep.explore_edges(m, box)
                    if all(abs(m.edge(e).curve.value(t)[0] - x) < 1e-12 and abs(m.edge(e).curve.value(t)[2] - 1.) < 1e-12
                           for t in (m.edge(e).u1, m.edge(e).u2)))

    def volume(s):
        return brep.signed_volume(m, m.solid(s).outer, 64)

    r = 0.3
    # the two top edges along y: each takes off the corner (1 - pi / 4) r^2 along 1.5
    f = brep.fillet(m, box, [top_edge(0.), top_edge(2.)], r)
    assert f != box and brep.check(m, f).ok()
    assert len(brep.explore_faces(m, f)) == 8
    assert volume(f) == pytest.approx(3. - 2. * (1. - math.pi / 4.) * r * r * 1.5, abs=1e-9)
    assert volume(box) == pytest.approx(3., abs=1e-12)  # unchanged
    c = brep.chamfer(m, box, [top_edge(2.)], 0.2)
    assert volume(c) == pytest.approx(3. - 0.02 * 1.5, abs=1e-9)
    top = next(f for f in brep.explore_faces(m, box)
               if all(abs(m.vertex(v).pnt[2] - 1.) < 1e-12 for v in brep.explore_vertices(m, f)))
    c2 = brep.chamfer(m, box, [top_edge(2.)], top, 0.2, 0.3)
    assert volume(c2) == pytest.approx(3. - 0.03 * 1.5, abs=1e-9)
    with pytest.raises(brep.BRepError) as wide:
        brep.fillet(m, box, [top_edge(2.)], 1.2)  # wider than the side face
    assert wide.value.code == brep.BuildErrc.non_generic_configuration
    assert wide.value.reason == brep.RefusalReason.too_large and math.isnan(wide.value.limit)
    # one face of d1 per edge: the top for the edge at x = 2, the side x = 0 for the edge at x = 0
    side = next(f for f in brep.explore_faces(m, box)
                if all(abs(m.vertex(v).pnt[0]) < 1e-12 for v in brep.explore_vertices(m, f)))
    c3 = brep.chamfer(m, box, [top_edge(2.), top_edge(0.)], [top, side], 0.2, 0.3)
    assert volume(c3) == pytest.approx(3. - 2. * 0.03 * 1.5, abs=1e-9)
    with pytest.raises(brep.BRepError) as not_of_edge:
        brep.chamfer(m, box, [top_edge(2.), top_edge(0.)], [side, top], 0.2, 0.3)
    assert not_of_edge.value.reason == brep.RefusalReason.face_not_of_edge
    # variable chamfers (stage 7): d1 linear from 0.1 to 0.4 on the top, d2 = 0.2 on the side: the
    # triangle d1 d2 / 2 taken off at each abscissa; the same distance on both faces; distance
    # and angle (d2 = d1 tan(angle) between planes at right angles)
    e = top_edge(2.)
    c3 = brep.chamfer(m, box, [e], top, brep.BlendLaw.linear(e, 0.1, 0.4), brep.BlendLaw.constant(e, 0.2))
    assert volume(c3) == pytest.approx(3. - 0.25 * 0.2 / 2. * 1.5, abs=1e-9)
    c4 = brep.chamfer(m, box, [e], brep.BlendLaw([brep.BlendPoint(e, 0.0, 0.1), brep.BlendPoint(e, 1.0, 0.3)], brep.BlendVariation.Linear))
    assert volume(c4) == pytest.approx(3. - 1.5 * (0.01 + 0.1 * 0.2 + 0.04 / 3.) / 2., abs=1e-9)
    c5 = brep.chamfer_angle(m, box, [e], top, 0.3, math.pi / 6.)
    assert volume(c5) == pytest.approx(3. - 1.5 * 0.3 * 0.3 * math.tan(math.pi / 6.) / 2., abs=1e-9)
    g = brep.chamfer_geometry(m, box, e, top, brep.BlendLaw([brep.BlendPoint(e, 0., 0.2), brep.BlendPoint(e, 0.5, 0.4), brep.BlendPoint(e, 1., 0.25)],
                                                            brep.RadiusVariation.Linear), brep.BlendLaw.constant(e, 0.2))
    assert len(g.pieces) == 2 and len(g.creases) == 1
    assert brep.RadiusLaw is brep.BlendLaw and brep.RadiusPoint(e, 0.5, 0.2).radius == 0.2
    # the keywords of stage 5 still taken
    assert brep.RadiusPoint(e, at=0.5, radius=0.2).value == 0.2
    assert [p.value for p in brep.RadiusLaw.linear(e, r1=0.1, r2=0.3).points] == [0.1, 0.3]
    assert [p.value for p in brep.BlendLaw.linear(e, v1=0.1, v2=0.3).points] == [0.1, 0.3]
    # conic sections (stage 7, PR 2): rho of the circle gives the circle; rho = 0.5 the parabola,
    # its area r^2 / 6 between it and the edge; a chord c at right angles: the radius c / sqrt(2)
    o = brep.FilletOptions()
    o.section = brep.BlendSection.conic(math.cos(math.pi / 4) / (1 + math.cos(math.pi / 4)))
    assert volume(brep.fillet(m, box, [e], 0.3, o)) == pytest.approx(volume(brep.fillet(m, box, [e], 0.3)), abs=1e-9)
    o.section = brep.BlendSection.conic(0.5)
    assert volume(brep.fillet(m, box, [e], 0.3, o)) == pytest.approx(3. - 1.5 * 0.09 / 6., abs=1e-9)
    assert not brep.fillet_geometry(m, box, e, 0.3, o).circular
    c6 = brep.fillet_chordal(m, box, [e], 0.4)
    # between two planes: the exact cylinder of radius c / (2 sin 45) (it was a rational B-spline on it)
    g6 = brep.fillet_chordal_geometry(m, box, e, 0.4)
    assert g6.exact and not g6.variable and type(g6.surface).__name__ == "CylindricalSurface"
    assert volume(c6) == pytest.approx(3. - 1.5 * (1. - math.pi / 4.) * 0.08, abs=1e-7)
    # the G2 section (stage 7, PR 3): the contacts at 1.305 r from the edge, the area of the
    # quartic 0.232084 r^2 (the arc: 1 - pi / 4 = 0.2146); not with a constant chord
    o.section = brep.BlendSection.g2()
    assert o.section.kind == brep.SectionKind.G2
    g2 = brep.fillet_geometry(m, box, e, 0.3, o)
    assert g2.exact and not g2.circular
    assert volume(brep.fillet(m, box, [e], 0.3, o)) == pytest.approx(3. - 1.5 * 0.09 * 0.23208374949396718, abs=1e-8)
    with pytest.raises(brep.BRepError, match="constant chord with a G2 section"):
        brep.fillet_chordal(m, box, [e], 0.4, o)


def test_fillet_faces():
    # stage 8, PR 1: the box 2 x 1.5 x 1, its top edge at x = 2 chamfered at 0.1; the fillet
    # between the top and the side over the chamfer is that of the edge before the chamfer
    m = brep.Model()
    pts = [[0., 0., 0.], [2., 0., 0.], [2., 1.5, 0.], [0., 1.5, 0.]]
    edges = [brep.make_edge(m, pts[i], pts[(i + 1) % 4]) for i in range(4)]
    base = brep.make_face(m, gbs.Plane([[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]], [-5., 5., -5., 5.]), brep.make_wire(m, edges))
    box = brep.explore_solids(m, brep.make_prism(m, base, [0., 0., 1.]).shape)[0]
    e = next(e for e in brep.explore_edges(m, box)
             if all(abs(m.edge(e).curve.value(t)[0] - 2.) < 1e-12 and abs(m.edge(e).curve.value(t)[2] - 1.) < 1e-12 for t in (m.edge(e).u1, m.edge(e).u2)))
    ch = brep.chamfer(m, box, [e], 0.1)

    def face(keep):
        return next(f for f in brep.explore_faces(m, ch) if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))

    top = face(lambda p: abs(p[2] - 1.) < 1e-12)
    side = face(lambda p: abs(p[0] - 2.) < 1e-12)
    r = 0.3
    f = brep.fillet_faces(m, ch, [top], [side], r)
    assert brep.check(m, f).ok()
    assert brep.signed_volume(m, m.solid(f).outer, 64) == pytest.approx(3. - 1.5 * (1. - math.pi / 4.) * r * r, abs=1e-9)
    with pytest.raises(brep.BRepError, match="spills over"):
        brep.fillet_faces(m, ch, [top], [side], 0.13)
    with pytest.raises(brep.BRepError, match="on both sides"):
        brep.fillet_faces(m, ch, [top], [top], 0.03)


def test_fillet_full_round():
    # stage 8, PR 3: a rib of width 0.4 and height 1 on a plate, along x over 3; its top replaced by
    # the half cylinder of radius 0.2 tangent to it and to both flanks (no radius given); with a
    # draft a, the radius is (w / 2) cos a / (1 - sin a)
    def rib(m, w, h, a):
        d = h * math.tan(a)
        yz = [(-2., 0.), (2., 0.), (2., 1.), (w / 2. + d, 1.), (w / 2., 1. + h), (-w / 2., 1. + h), (-w / 2. - d, 1.), (-2., 1.)]
        s = brep.explore_solids(m, brep.make_prism(m, _planar(m, [[0., y, z] for y, z in yz]), [3., 0., 0.]).shape)[0]

        def face(keep):
            return next(f for f in brep.explore_faces(m, s) if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))

        top = face(lambda p: abs(p[2] - 1. - h) < 1e-12)
        return s, face(lambda p: p[1] < 0. and p[2] > 1. - 1e-12 and p[1] > -1.), top, face(lambda p: p[1] > 0. and p[2] > 1. - 1e-12 and p[1] < 1.)

    def volume(s):
        return brep.signed_volume(m, m.solid(s).outer, 512)

    m = brep.Model()
    w = 0.4
    s, f1, top, f2 = rib(m, w, 1., 0.)
    r = brep.fillet_full_round(m, s, [f1], [top], [f2])
    assert brep.check(m, r).ok() and len(brep.explore_faces(m, r)) == len(brep.explore_faces(m, s))
    cyl = [f for f in brep.explore_faces(m, r) if type(m.face(f).surface).__name__ == "CylindricalSurface"]
    assert len(cyl) == 1
    assert volume(r) == pytest.approx(volume(s) - 3. * 2. * (1. - math.pi / 4.) * (w / 2.) ** 2, abs=1e-8)
    g = brep.full_round_geometry(m, s, f1, top, f2)
    assert g.exact
    tm = 0.5 * (g.t1 + g.t2)
    assert math.dist(g.spine.value(tm), g.contacts[0].curve.value(tm)) == pytest.approx(w / 2., abs=1e-12)
    a = math.radians(10.)
    s, f1, top, f2 = rib(m, w, 1., a)
    g = brep.full_round_geometry(m, s, f1, top, f2)
    tm = 0.5 * (g.t1 + g.t2)
    assert math.dist(g.spine.value(tm), g.contacts[1].curve.value(tm)) == pytest.approx(
        (w / 2.) * math.cos(a) / (1. - math.sin(a)), abs=1e-12)
    assert brep.check(m, brep.fillet_full_round(m, s, [f1], [top], [f2])).ok()
    # refusals: the bottom face of the plate is not next to the top; a rib lower than the radius
    bottom = next(f for f in brep.explore_faces(m, s) if all(abs(m.vertex(v).pnt[2]) < 1e-12 for v in brep.explore_vertices(m, f)))
    with pytest.raises(brep.BRepError, match="no edge with a side"):
        brep.fillet_full_round(m, s, [f1], [top], [bottom])
    with pytest.raises(brep.BRepError, match="no edge with a side"):
        brep.full_round_geometry(m, s, f1, top, bottom)
    s, f1, top, f2 = rib(m, 0.8, 0.3, 0.)
    with pytest.raises(brep.BRepError, match="runs off"):
        brep.fillet_full_round(m, s, [f1], [top], [f2])
    with pytest.raises(brep.BRepError, match="runs off"):
        brep.full_round_geometry(m, s, f1, top, f2)
    assert "No radius is given" in brep.fillet_full_round.__doc__


def test_fillet_full_round_face_sets():
    # stage 8, PR 7: a wall bent in L (0.5 thick, 1 high, legs of 2, the bend of axis radius 1),
    # its flanks each a plane, a cylinder and a plane: the sets of faces given, a half cylinder, a
    # part of a torus and a half cylinder, exact; the volume taken off 2 r^2 (1 - pi/4) along the
    # middle line of the wall, r = 0.25
    L, rho, W, H = 2.0, 1.0, 0.5, 1.0
    Z, X = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]

    def arc(m, c, rad, a1, a2, normal=Z):
        return brep.make_edge(m, gbs.EllipseCurve(rad, rad, [list(c), list(normal), X], a1, a2))

    m = brep.Model()
    inner = [(-L, 0.0, 0.0), (0.0, 0.0, 0.0), (rho, rho, 0.0), (rho, rho + L, 0.0)]
    outer = [(-L, -W, 0.0), (0.0, -W, 0.0), (rho + W, rho, 0.0), (rho + W, rho + L, 0.0)]
    edges = [brep.make_edge(m, inner[0], inner[1]), arc(m, (0.0, rho, 0.0), rho, -math.pi / 2, 0.0), brep.make_edge(m, inner[2], inner[3]),
             brep.make_edge(m, inner[3], outer[3]), brep.make_edge(m, outer[3], outer[2]),
             arc(m, (0.0, rho, 0.0), rho + W, 0.0, math.pi / 2, [0.0, 0.0, -1.0]), brep.make_edge(m, outer[1], outer[0]), brep.make_edge(m, outer[0], inner[0])]
    plane = gbs.Plane([[0.0, 0.0, 0.0], Z, X], [-20.0, 20.0, -20.0, 20.0])
    s = brep.explore_solids(m, brep.make_prism(m, brep.make_face(m, plane, brep.make_wire(m, edges)), [0.0, 0.0, H]).shape)[0]

    def pts(f):
        return [m.vertex(v).pnt for v in brep.explore_vertices(m, f)]

    def flank(cloud):
        return [f for f in brep.explore_faces(m, s)
                if all(any(math.hypot(p[0] - q[0], p[1] - q[1]) < 1e-9 for q in cloud) for p in pts(f))
                and len({round(p[2], 9) for p in pts(f)}) == 2]

    faces1, faces2 = flank(inner), flank(outer)
    top = [f for f in brep.explore_faces(m, s) if all(abs(p[2] - H) < 1e-12 for p in pts(f))]
    assert (len(faces1), len(top), len(faces2)) == (3, 1, 3)
    r = brep.fillet_full_round(m, s, faces1, top, faces2)
    assert brep.check(m, r).ok()
    assert len(brep.explore_faces(m, r)) == 12
    kinds = sorted(type(m.face(f).surface).__name__ for f in brep.explore_faces(m, r))
    assert kinds.count("ToroidalSurface") == 1
    given = (2.0 * L * W + math.pi / 4.0 * ((rho + W) ** 2 - rho ** 2)) * H
    assert given - brep.signed_volume(m, m.solid(r).outer, 512) == pytest.approx(0.159972133404, abs=1e-8)
    # a side given in part: the message names the faces to add to each set
    with pytest.raises(brep.BRepError, match="go on tangentially past the faces given") as err:
        brep.fillet_full_round(m, s, faces1[:1], top, faces2)
    assert "to faces1 FaceId(" in str(err.value)
    assert set(err.value.shapes) == set(faces1) - set(faces1[:1])
    assert err.value.reason == brep.RefusalReason.partial_chain   # (the faces of faces1 first in shapes, then middle, then faces2)
    # full_round_geometry takes one face each: it says to give the sets to fillet_full_round
    with pytest.raises(brep.BRepError, match="give the sets of faces to fillet_full_round") as err:
        brep.full_round_geometry(m, s, faces1[0], top[0], faces2[0])
    assert "add to faces1" not in str(err.value)
    assert "set of faces joined tangentially" in brep.fillet_full_round.__doc__


def test_fillet_full_round_chain_loops():
    # stage 8, PR 7b: the top of a wall whose edge is a stadium (segment L = 2, inner half width
    # rho = 0.6, w = 0.3 thick, 1 high): its inner flank and its outer flank 4 faces each (two
    # planes and two half cylinders), its top a ring; the full round all round: two cylinders and
    # two halves of tori, the volume taken off r^2 (2 - pi/2) along the middle line of the wall
    L, rho, w, H = 2.0, 0.6, 0.3, 1.0
    Z, X = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]

    def stadium(m, half):
        def arc(c, a1, a2):
            return brep.make_edge(m, gbs.EllipseCurve(half, half, [list(c), Z, X], a1, a2))
        return [brep.make_edge(m, (0.0, -half, 0.0), (L, -half, 0.0)), arc((L, 0.0, 0.0), -math.pi / 2, math.pi / 2),
                brep.make_edge(m, (L, half, 0.0), (0.0, half, 0.0)), arc((0.0, 0.0, 0.0), math.pi / 2, 3 * math.pi / 2)]

    def stadium_wall(m):
        plane = gbs.Plane([[0.0, 0.0, 0.0], Z, X], [-20.0, 20.0, -20.0, 20.0])
        face = brep.make_face(m, plane, brep.make_wire(m, stadium(m, rho + w)), [brep.make_wire(m, stadium(m, rho))])
        return brep.explore_solids(m, brep.make_prism(m, face, [0.0, 0.0, H]).shape)[0]

    def flanks_and_top(m, s):
        def pts(f):
            return [m.vertex(v).pnt for v in brep.explore_vertices(m, f)]

        def off_axis(p):
            return math.hypot(p[0] - min(max(p[0], 0.0), L), p[1])

        sides = [f for f in brep.explore_faces(m, s) if len({round(p[2], 9) for p in pts(f)}) == 2]
        inner = [f for f in sides if all(abs(off_axis(p) - rho) < 1e-9 for p in pts(f))]
        outer = [f for f in sides if f not in inner]
        top = [f for f in brep.explore_faces(m, s) if all(abs(p[2] - H) < 1e-12 for p in pts(f))]
        return inner, top, outer

    m = brep.Model()
    s = stadium_wall(m)
    inner, top, outer = flanks_and_top(m, s)
    assert (len(inner), len(top), len(outer)) == (4, 1, 4)
    r = brep.fillet_full_round(m, s, inner, top, outer)
    assert brep.check(m, r).ok()
    assert len(brep.explore_faces(m, r)) == 13
    kinds = [type(m.face(f).surface).__name__ for f in brep.explore_faces(m, r)]
    assert kinds.count("ToroidalSurface") == 2
    rr = w / 2
    removed = rr ** 2 * (2 - math.pi / 2) * (2 * L + 2 * math.pi * (rho + w / 2))
    given = H * ((2 * (rho + w) * L + math.pi * (rho + w) ** 2) - (2 * rho * L + math.pi * rho ** 2))
    assert given - brep.signed_volume(m, m.solid(r).outer, 512) == pytest.approx(removed, abs=1e-8)
    # the geometry of each piece, the model unchanged: four, in the order of the chain
    gs = brep.full_round_geometry(m, s, inner, top, outer)
    assert len(gs) == 4
    assert sorted(type(g.surface).__name__ for g in gs) == ["CylindricalSurface", "CylindricalSurface", "ToroidalSurface", "ToroidalSurface"]
    # the sets completed from a face of each flank: four faces each, the face given first
    f1, mid, f2 = brep.full_round_sets(m, s, [inner[0]], top, [outer[0]])
    assert (len(f1), len(mid), len(f2)) == (4, 1, 4)
    assert f1[0] == inner[0] and set(f1) == set(inner) and set(f2) == set(outer)
    assert brep.check(m, brep.fillet_full_round(m, s, f1, mid, f2)).ok()
    # a face for a set, as full_round_geometry takes: the same sets, always lists
    assert brep.full_round_sets(m, s, inner[0], top[0], outer[0]) == (f1, mid, f2)
    assert brep.full_round_sets(m, s, inner[0], top, [outer[0]]) == (f1, mid, f2)
    # a face of each flank only: refused as a set given in part, the faces to add named
    with pytest.raises(brep.BRepError, match="go on tangentially past the faces given") as err:
        brep.fillet_full_round(m, s, [inner[0]], top, [outer[0]])
    assert err.value.reason == brep.RefusalReason.partial_chain
    assert len(err.value.shapes) == 6
    assert "round a loop" in brep.fillet_full_round.__doc__
    assert "full_round_sets" in brep.full_round_geometry.__doc__
    # one face each to full_round_geometry: the same reason as with lists (it was unspecified)
    with pytest.raises(brep.BRepError, match="go on tangentially past the faces given") as err:
        brep.full_round_geometry(m, s, inner[0], top[0], outer[0])
    assert err.value.reason == brep.RefusalReason.partial_chain
    # full_round_sets checks the sets at once: a side with no edge with the middle, a face in two
    # sets, two faces of one flank; the model unchanged
    bottom = [f for f in brep.explore_faces(m, s) if all(abs(m.vertex(v).pnt[2]) < 1e-12 for v in brep.explore_vertices(m, f))]
    next_inner = [g for g in inner[1:] if set(brep.explore_edges(m, g)) & set(brep.explore_edges(m, inner[0]))]
    counts = [m.count(t) for t in (brep.ShapeType.Vertex, brep.ShapeType.Edge, brep.ShapeType.Face)]
    for sets, why in (((bottom, top, [outer[0]]), "no face of faces1 has an edge with the middle"),
                      ((top, top, [outer[0]]), "a face given in faces1 and in middle"),
                      (([inner[0]], top, next_inner[:1]), "they are on one side")):
        with pytest.raises(brep.BRepError, match=why) as err:
            brep.full_round_sets(m, s, *sets)
        assert err.value.code == brep.BuildErrc.invalid_id
    assert [m.count(t) for t in (brep.ShapeType.Vertex, brep.ShapeType.Edge, brep.ShapeType.Face)] == counts


def test_fillet_full_round_loop():
    # stage 8, PR 4: the rim of a disc (R = 1, thickness 0.3) round a loop: the half of a torus of
    # radii 0.85 and 0.15, exact; the volume by Pappus; full_round_geometry gives the torus
    m = brep.Model()
    edge = brep.make_edge(m, gbs.EllipseCurve(1., 1., [[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]]))
    disc = brep.make_face(m, gbs.Plane([[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]], [-2., 2., -2., 2.]), brep.make_wire(m, [edge]))
    s = brep.explore_solids(m, brep.make_prism(m, disc, [0., 0., 0.3]).shape)[0]
    rim = next(f for f in brep.explore_faces(m, s) if type(m.face(f).surface).__name__ == "CylindricalSurface")
    planes = [f for f in brep.explore_faces(m, s) if f != rim]
    bottom = next(f for f in planes if all(abs(m.vertex(v).pnt[2]) < 1e-12 for v in brep.explore_vertices(m, f)))
    top = next(f for f in planes if f != bottom)
    g = brep.full_round_geometry(m, s, bottom, rim, top)
    assert g.exact and type(g.surface).__name__ == "ToroidalSurface"
    r = brep.fillet_full_round(m, s, [bottom], [rim], [top])
    assert brep.check(m, r).ok() and len(brep.explore_faces(m, r)) == 3
    a = (1. - math.pi / 4.) * 0.15 ** 2
    expected = math.pi * 0.3 - 2. * math.pi * 2. * a * (0.85 + 0.15 / (6. * (1. - math.pi / 4.)))
    assert brep.signed_volume(m, m.solid(r).outer, 512) == pytest.approx(expected, abs=1e-8)


def _stadium_rib_scenario(keyway):
    """The scenario of stage 8, PR 6: a stadium rib (L = 2, w = 0.5, h = 1) on a plate 4 x 2 x 0.5, or a
    stadium keyway (0.4 deep) in a block 4 x 2 x 1: the model, the solid, the flanks and the top (or the bottom)."""
    m = brep.Model()
    L, w = 2.0, 0.5
    r = w / 2.0
    Z, X = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]

    def prism(edges, z, dz):
        plane = gbs.Plane([[0.0, 0.0, z], Z, X], [-10.0, 10.0, -10.0, 10.0])
        f = brep.make_face(m, plane, brep.make_wire(m, edges))
        return brep.explore_solids(m, brep.make_prism(m, f, [0.0, 0.0, dz]).shape)[0]

    line = lambda a, b: brep.make_edge(m, a, b)
    arc = lambda c, a1, a2: brep.make_edge(m, gbs.EllipseCurve(r, r, [c, Z, X], a1, a2))
    zb, zm = (1.0, 0.6) if keyway else (0.5, 1.5)
    block = prism([line([-1., -1., 0.], [3., -1., 0.]), line([3., -1., 0.], [3., 1., 0.]),
                   line([3., 1., 0.], [-1., 1., 0.]), line([-1., 1., 0.], [-1., -1., 0.])], 0.0, zb)
    z0 = zm if keyway else zb
    stadium = prism([line([0., -r, z0], [L, -r, z0]), arc([L, 0., z0], -math.pi / 2, math.pi / 2),
                     line([L, r, z0], [0., r, z0]), arc([0., 0., z0], math.pi / 2, 3 * math.pi / 2)], z0, 1.0)
    s = brep.explore_solids(m, (brep.cut if keyway else brep.fuse)(m, block, stadium).shape)[0]

    def face_where(keep):
        return next(f for f in brep.explore_faces(m, s) if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))

    top = face_where(lambda p: abs(p[2] - zm) < 1e-12)
    f1 = face_where(lambda p: abs(p[1] + r) < 1e-12)
    f2 = face_where(lambda p: abs(p[1] - r) < 1e-12)
    return m, s, f1, top, f2, r, L


def test_fillet_full_round_rounded_ends():
    # stage 8, PR 6: the scenario; the top of a stadium rib replaced by the full round, a quarter of a
    # sphere at each rounded end: 13 faces (3 cylinders: the fillet and both end faces cut, 2 spheres);
    # the volume 5.196349540849362 - (2 r^2 (1 - pi/4) L + pi r^3 / 3) = 5.126336619961277. (signed_volume
    # is 7e-9 off it here, the top of the plate made by the boolean; read by OCCT, the solid is within
    # 2e-9 of it, 1.2e-10 at tol = 1e-7: tests_brep2_occt, full_round_rounded_ends)
    m, s, f1, top, f2, r, L = _stadium_rib_scenario(False)
    rounded = brep.fillet_full_round(m, s, [f1], [top], [f2])
    assert brep.check(m, rounded).ok()
    kinds = [type(m.face(f).surface).__name__ for f in brep.explore_faces(m, rounded)]
    assert len(kinds) == 13 and kinds.count("SphericalSurface") == 2 and kinds.count("CylindricalSurface") == 3
    expected = 5.196349540849362 - (2 * r * r * (1 - math.pi / 4) * L + math.pi * r ** 3 / 3)
    assert expected == pytest.approx(5.126336619961277, abs=1e-15)
    # (5e-8: about 5 times the error of signed_volume here, for other platforms; 1e-9 checked through OCCT)
    assert brep.signed_volume(m, m.solid(rounded).outer, 512) == pytest.approx(expected, abs=5e-8)
    # the geometry alone: the two caps, the balls of radius r on the axes of the end faces
    g = brep.full_round_geometry(m, s, f1, top, f2)
    assert len(g.caps) == 2
    for c in g.caps:
        a, b = c.arc.bounds()
        assert math.dist(g.spine.value(c.t), c.arc.value(0.5 * (a + b))) == pytest.approx(r, abs=1e-12)
        assert c.sphere.radius() == pytest.approx(r, abs=1e-12)
    # the keyway: its bottom rounded, material added; 13 faces, 7.59147310454834 (signed_volume 1.4e-8 off,
    # the block given 1.06e-8 off: its top made by the boolean)
    m, s, f1, bottom, f2, r, L = _stadium_rib_scenario(True)
    rounded = brep.fillet_full_round(m, s, [f1], [bottom], [f2])
    assert brep.check(m, rounded).ok() and len(brep.explore_faces(m, rounded)) == 13
    assert brep.signed_volume(m, m.solid(rounded).outer, 512) == pytest.approx(7.59147310454834, abs=1e-7)


def test_fillet_full_round_ends_in_faces():
    # stage 8, PR 7c: a rib whose flat end is cut in its middle and whose other end is a half
    # cylinder in two quarters, built as they are, one sphere; the volume of the closed form; the
    # sets completed from one face of each side; a fillet whose contact ends on a vertex
    m = brep.Model()
    h, L, H, q = 0.4, 3.0, 1.0, math.pi / 2
    z, x = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]
    line = lambda a, b: brep.make_edge(m, (*a, 0.0), (*b, 0.0))
    arc = lambda a, b: brep.make_edge(m, gbs.EllipseCurve(h, h, [[L, 0.0, 0.0], z, x], a, b))
    loop = [line((0, -h), (1, -h)), line((1, -h), (L, -h)), arc(-q, 0.0), arc(0.0, q), line((L, h), (0, h)), line((0, h), (0, 0)), line((0, 0), (0, -h))]
    plane = gbs.Plane([[0.0, 0.0, 0.0], z, x], [-5.0, 5.0, -5.0, 5.0])
    s = brep.explore_solids(m, brep.make_prism(m, brep.make_face(m, plane, brep.make_wire(m, loop)), [0.0, 0.0, H]).shape)[0]
    on = lambda i, v: [f for f in brep.explore_faces(m, s) if all(abs(m.vertex(w).pnt[i] - v) < 1e-9 for w in brep.explore_vertices(m, f))]
    f1, top, f2 = on(1, -h), on(2, H), on(1, h)
    sets = brep.full_round_sets(m, s, f1[:1], top, f2)
    assert [set(g) for g in sets] == [set(f1), set(top), set(f2)]
    r = brep.fillet_full_round(m, s, *sets)
    kinds = [type(m.face(f).surface).__name__ for f in brep.explore_faces(m, r)]
    assert brep.check(m, r).ok() and len(kinds) == 10 and kinds.count("SphericalSurface") == 1
    exact = L * (2 * h * (H - h) + math.pi * h * h / 2) + math.pi * h * h / 2 * (H - h) + math.pi * h ** 3 / 3
    assert brep.signed_volume(m, m.solid(r).outer, 512) == pytest.approx(exact, abs=1e-8)
    caps = [c for g in brep.full_round_geometry(m, s, f1, top, f2) for c in g.caps]
    assert len(caps) == 1 and len(caps[0].pieces) == 2
    cap, (a, b) = caps[0], caps[0].pieces
    assert cap.face == a.face != b.face and a.arc.bounds()[1] == b.arc.bounds()[0] and max(a.deviation, b.deviation) <= cap.deviation


def test_fillet_full_round_rounded_end_refused():
    # stage 8, PR 6: an end tangent to one flank only (an arc of radius 0.4 from the first flank,
    # sharp on the second): refused, the advice (the edges of the top filleted) followed builds
    m = brep.Model()
    L, r, h = 2.0, 0.25, 1.0
    rho = 0.4
    yc = -r + rho
    a2 = math.asin((r - yc) / rho)
    x2 = L + rho * math.cos(a2)
    Z, X = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]
    edges = [brep.make_edge(m, [0., -r, 0.], [L, -r, 0.]), brep.make_edge(m, gbs.EllipseCurve(rho, rho, [[L, yc, 0.], Z, X], -math.pi / 2, a2)),
             brep.make_edge(m, [x2, r, 0.], [0., r, 0.]), brep.make_edge(m, [0., r, 0.], [0., -r, 0.])]
    f = brep.make_face(m, gbs.Plane([[0.0, 0.0, 0.0], Z, X], [-10.0, 10.0, -10.0, 10.0]), brep.make_wire(m, edges))
    s = brep.explore_solids(m, brep.make_prism(m, f, [0.0, 0.0, h]).shape)[0]

    def face_where(keep):
        return next(f for f in brep.explore_faces(m, s) if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))

    top = face_where(lambda p: abs(p[2] - h) < 1e-12)
    f1 = face_where(lambda p: abs(p[1] + r) < 1e-12)
    f2 = face_where(lambda p: abs(p[1] - r) < 1e-12)
    with pytest.raises(brep.BRepError, match="tangent to one side only"):
        brep.fillet_full_round(m, s, [f1], [top], [f2])
    assert brep.check(m, brep.fillet(m, s, brep.explore_edges(m, top), 0.1)).ok()


def _planar(m, pts):
    """The planar face bounded by the polygon pts (counter-clockwise about its normal)."""
    a, b, c = (pts[0], pts[1], pts[2])
    u = [b[i] - a[i] for i in range(3)]
    v = [c[i] - a[i] for i in range(3)]
    n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    ln, lu = math.sqrt(sum(x * x for x in n)), math.sqrt(sum(x * x for x in u))
    plane = gbs.Plane([list(a), [x / ln for x in n], [x / lu for x in u]], [-10., 10., -10., 10.])
    edges = [brep.make_edge(m, list(pts[i]), list(pts[(i + 1) % len(pts)])) for i in range(len(pts))]
    return brep.make_face(m, plane, brep.make_wire(m, edges))


def _u_channel(m):
    """The U of stage 8, PR 2: wall y = -0.6 and floor z = 0, along x over 2."""
    yz = [(-1., -0.6), (1., -0.6), (1., 1.), (0.6, 1.), (0.6, 0.), (-0.6, 0.), (-0.6, 1.), (-1., 1.)]
    return brep.explore_solids(m, brep.make_prism(m, _planar(m, [(0., y, z) for y, z in yz]), [2., 0., 0.]).shape)[0]


def _tapered_u(m):
    """The U with a face tapering from 0.12 wide at x = 0 to a point on the corner at x = 1."""
    a, b, c, d = (0., -0.65, -0.05), (0., -0.65, 0.17), (0., -0.43, -0.05), (0.22 / 0.12, -0.65, -0.05)
    faces = [_planar(m, q) for q in ((a, c, b), (a, b, d), (a, d, c), (b, c, d))]
    tet = brep.make_solid(m, brep.sew(m, faces, 1e-9, 16).shells[0], [])
    return brep.explore_solids(m, brep.fuse(m, _u_channel(m), tet).shape)[0]


def _u_faces(m, s):
    def face(keep):
        return next(f for f in brep.explore_faces(m, s) if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))
    wall = face(lambda p: abs(p[1] + 0.6) < 1e-12 and p[2] > -1e-12)
    floor = face(lambda p: abs(p[2]) < 1e-12 and abs(p[1]) < 0.6 + 1e-12)
    return wall, floor


def _corner(m, s):
    return next(e for e in brep.explore_edges(m, s)
                if all(abs(m.edge(e).curve.value(t)[1] + 0.6) < 1e-12 and abs(m.edge(e).curve.value(t)[2]) < 1e-12 for t in (m.edge(e).u1, m.edge(e).u2)))


def test_fillet_faces_partial_strip():
    # stage 8, PR 2: a U with a face tapering to a point on the corner of its wall and floor, which
    # meet along the rest of it; the face is under the continuation of the corner (it touches both,
    # its edges with them end on its tip, a vertex of the corner): swallowed, the fillet that of the
    # corner of the sharp U; at r = 0.2 it spills over the face (0.085 wide from the corner, the arc
    # 0.083 from it); fillet of the corner alone does not cross the face
    m = brep.Model()
    s = _tapered_u(m)
    assert brep.check(m, s).ok() and len(brep.explore_faces(m, s)) == 11
    wall, floor = _u_faces(m, s)
    sharp = _u_channel(m)
    for r in (0.3, 0.5):
        f = brep.fillet_faces(m, s, [wall], [floor], r)
        assert brep.check(m, f).ok()
        ref = brep.fillet(m, sharp, [_corner(m, sharp)], r)
        assert len(brep.explore_faces(m, f)) == len(brep.explore_faces(m, ref))
        assert brep.signed_volume(m, m.solid(f).outer, 512) == pytest.approx(brep.signed_volume(m, m.solid(ref).outer, 512), abs=1e-9)
    assert brep.signed_volume(m, m.solid(f).outer, 512) == pytest.approx(4.107300918992928, abs=1e-8)
    with pytest.raises(brep.BRepError, match="spills over"):
        brep.fillet_faces(m, s, [wall], [floor], 0.2)
    with pytest.raises(brep.BRepError, match="fillet_faces swallows them"):
        brep.fillet(m, s, [_corner(m, s)], 0.3)
    assert "under the common edge" in brep.fillet_faces.__doc__


def test_fillet_faces_law_by_position():
    # stage 8, PR 2: a radius from 0.2 to 0.4 along the virtual edge of the tapered U, its points
    # given by position: the solid of the same law on the corner of the sharp U
    m = brep.Model()
    s = _tapered_u(m)
    wall, floor = _u_faces(m, s)
    p = brep.BlendPoint.at_point([0., -0.55, 0.05], 0.4)
    assert p.where is not None and p.value == 0.4
    law = brep.RadiusLaw([p, brep.BlendPoint.at_point([2.1, -0.6, 0.], 0.5)], brep.BlendVariation.Linear)
    f = brep.fillet_faces(m, s, [wall], [floor], law)
    assert brep.check(m, f).ok()
    sharp = _u_channel(m)
    e = _corner(m, sharp)
    at0 = 0. if m.edge(e).curve.value(m.edge(e).u1)[0] < 1. else 1.
    ref = brep.fillet(m, sharp, [e], brep.RadiusLaw([brep.BlendPoint(e, at0, 0.4), brep.BlendPoint(e, 1. - at0, 0.5)], brep.BlendVariation.Linear))
    assert brep.signed_volume(m, m.solid(f).outer, 512) == pytest.approx(brep.signed_volume(m, m.solid(ref).outer, 512), abs=1e-9)
    with pytest.raises(brep.BRepError, match="away from the edges"):
        brep.fillet_faces(m, s, [wall], [floor], brep.RadiusLaw([brep.BlendPoint.at_point([1., 20., 20.], 0.4)]))
    # the geometry of the corner alone with a law of one value given by position: that of the value
    g = brep.fillet_geometry(m, sharp, e, brep.RadiusLaw([brep.BlendPoint.at_point([1., -0.55, 0.05], 0.3)]))
    g0 = brep.fillet_geometry(m, sharp, e, 0.3)
    for k in range(2):
        for w in (0.1, 0.5, 0.9):
            t = g.a + (g.b - g.a) * w
            p, q = g.contacts[k].curve.value(t), g0.contacts[k].curve.value(t)
            assert math.dist(p, q) < 1e-12


def test_fillet_setbacks_option():
    # a tuple, set by assigning a list: appending to it fails instead of changing a copy
    o = brep.FilletOptions()
    assert o.setbacks == ()
    o.setbacks = [brep.Setback(brep.VertexId(), brep.EdgeId(), 0.4)]
    assert len(o.setbacks) == 1 and o.setbacks[0].distance == 0.4
    with pytest.raises(AttributeError):
        o.setbacks.append(brep.Setback(brep.VertexId(), brep.EdgeId(), 0.5))
    assert len(o.setbacks) == 1


def test_variable_fillet():
    import sys

    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "docs", "sources", "examples"))
    import gbs_examples as ex

    # a box edge from 0.1 to 0.3 (linear), then with a point in between: a crease (peak) or a
    # lune (hollow) of the ball where the law kinks
    m = brep.Model()
    s = ex.box(m, size=(2.0, 1.0, 1.0))
    e = ex.edge_near(m, s, (1.0, 0.0, 1.0))
    g = brep.fillet_geometry(m, s, e, brep.RadiusLaw.linear(e, 0.1, 0.3))
    assert not g.exact and not g.pieces and g.surface is not None
    peak = brep.RadiusLaw([brep.RadiusPoint(e, 0.0, 0.1), brep.RadiusPoint(e, 0.5, 0.3), brep.RadiusPoint(e, 1.0, 0.1)], brep.RadiusVariation.Linear)
    g = brep.fillet_geometry(m, s, e, peak)
    assert len(g.pieces) == 2 and len(g.creases) == 1 and not g.lunes and g.surface is None
    hollow = brep.RadiusLaw([brep.RadiusPoint(e, 0.0, 0.3), brep.RadiusPoint(e, 0.5, 0.1), brep.RadiusPoint(e, 1.0, 0.3)], brep.RadiusVariation.Linear)
    g = brep.fillet_geometry(m, s, e, hollow)
    assert len(g.pieces) == 2 and len(g.lunes) == 1 and not g.creases
    r = brep.fillet(m, s, [e], hollow)
    assert brep.check(m, r).ok()
    assert len(brep.explore_faces(m, r)) == 9
    # a point on an edge not filleted
    with pytest.raises(brep.BRepError):
        brep.fillet(m, s, [e], brep.RadiusLaw([brep.RadiusPoint(ex.edge_near(m, s, (1.0, 1.0, 1.0)), 0.0, 0.1)]))


def test_fillet_faces_far_side():
    # the flanks of a rib in undercut (-10 degrees: wider at its top) meet, once continued, below
    # it, inside the plate: fillet_faces of them is refused (it swallowed the plate before), the
    # model as it was; with a draft of +10 degrees they meet above the top, which is swallowed
    def rib(m, a):
        w, h = 0.6, 1.
        d = h * math.tan(a)
        yz = [(-2., 0.), (2., 0.), (2., 1.), (w / 2. + d, 1.), (w / 2., 1. + h), (-w / 2., 1. + h), (-w / 2. - d, 1.), (-2., 1.)]
        s = brep.explore_solids(m, brep.make_prism(m, _planar(m, [[0., y, z] for y, z in yz]), [2., 0., 0.]).shape)[0]

        def flank(sign):
            return next(f for f in brep.explore_faces(m, s)
                        if all(sign * m.vertex(v).pnt[1] > 0. and abs(m.vertex(v).pnt[1]) < 1. and m.vertex(v).pnt[2] > 1. - 1e-12
                               for v in brep.explore_vertices(m, f)))

        return s, flank(-1.), flank(1.)

    m = brep.Model()
    s, f1, f2 = rib(m, math.radians(-10.))
    n = len(brep.explore_faces(m, s))
    with pytest.raises(brep.BRepError, match="on the far side"):
        brep.fillet_faces(m, s, [f1], [f2], 0.25)
    assert len(brep.explore_faces(m, s)) == n
    s, f1, f2 = rib(m, math.radians(10.))
    f = brep.fillet_faces(m, s, [f1], [f2], 0.4)
    assert brep.check(m, f).ok() and len(brep.explore_faces(m, f)) == len(brep.explore_faces(m, s))


def test_chamfer_past_the_axis():
    # the top circle of a post of radius 0.5 chamfered by 0.5 or more: the contact on the disc would
    # shrink to its centre and come back on the far side (built before, check ok, a wrong volume).
    # Refused, too_large, the limit 0.5 (exclusive: just below, built)
    m = brep.Model()
    frame = [[0., 0., 0.], [0., 0., 1.], [1., 0., 0.]]
    circle = gbs.EllipseCurve(0.5, 0.5, frame, 0., 2. * math.pi)
    v = brep.make_vertex(m, list(circle.value(0.)))
    disk = brep.make_face(m, gbs.Plane(frame, [-1., 1., -1., 1.]), brep.make_wire(m, [brep.make_edge(m, circle, 0., 2. * math.pi, v, v)]))
    post = brep.explore_solids(m, brep.make_prism(m, disk, [0., 0., 2.]).shape)[0]
    crown = next(e for e in brep.explore_edges(m, post)
                 if m.edge(e).v1 == m.edge(e).v2 and abs(m.vertex(m.edge(e).v1).pnt[2] - 2.) < 1e-12)
    for d in (0.5, 0.7, 1.):
        with pytest.raises(brep.BRepError) as past:
            brep.chamfer(m, post, [crown], d)
        assert past.value.reason == brep.RefusalReason.too_large
        assert past.value.limit == pytest.approx(0.5, rel=1e-6)
    d = 0.999 * past.value.limit
    c = brep.chamfer(m, post, [crown], d)
    assert brep.check(m, c).ok()
    expected = math.pi * 0.5 - 2. * math.pi * (0.5 - d / 3.) * d * d / 2.
    assert brep.signed_volume(m, m.solid(c).outer) == pytest.approx(expected, abs=1e-6)


def _bilinear(p00, p10, p01, p11):
    return gbs.BSSurface3d([p00, p10, p01, p11], [0., 0., 1., 1.], [0., 0., 1., 1.], 1, 1)


def _block_with_a_bent_top(m):
    # the block -2..1 x -2..2 down to z = -2 under the B-spline face z = -max(x, 0)^3 (a knot at 0)
    kx, k1 = [-2., -2., -2., -2., 0., 1., 1., 1., 1.], [0., 0., 1., 1.]
    gx, zx = [-2., -4. / 3., -1. / 3., 2. / 3., 1.], [0., 0., 0., 0., -1.]
    top = gbs.BSSurface3d([[x, y, z] for y in (-2., 2.) for x, z in zip(gx, zx)], kx, k1, 3, 1)
    sides = [gbs.BSSurface3d([[x, y, -2.] for x in gx] + [[x, y, z] for x, z in zip(gx, zx)], kx, k1, 3, 1) for y in (-2., 2.)]
    flat = [_bilinear([-2., -2., -2.], [1., -2., -2.], [-2., 2., -2.], [1., 2., -2.]),
            _bilinear([-2., -2., -2.], [-2., 2., -2.], [-2., -2., 0.], [-2., 2., 0.]),
            _bilinear([1., -2., -2.], [1., 2., -2.], [1., -2., -1.], [1., 2., -1.])]
    faces = [brep.make_face(m, s) for s in [top] + sides + flat]
    return brep.make_solid(m, brep.sew(m, faces, tol=1e-6).shells[0])


def test_booleans_partial_coincidences_option():
    m = brep.Model()
    a = read(m, "box.stp")
    b = brep.copy_shape(m, a, translation([1., 1., 1.]))
    # operands in general position: the same solid with or without the search
    with_search, without = brep.cut(m, a, b), brep.cut(m, a, b, partial_coincidences=False)
    assert len(brep.explore_faces(m, with_search.shape)) == len(brep.explore_faces(m, without.shape))
    assert volume(m, with_search.shape) == volume(m, without.shape)
    # the box 2 x 3 x 4 on the block: its bottom on the top over x <= 0, the top bending away
    # beyond; built by default, refused without the search
    block = _block_with_a_bent_top(m)
    box = brep.copy_shape(m, a, translation([-1.5, -1.5, 0.]))
    assert math.isclose(volume(m, brep.cut(m, block, box).shape), 24. - 1., rel_tol=2e-3)  # 3 x 4 x 2, less the bend
    for op in (brep.fuse, brep.common, brep.cut):
        with pytest.raises(brep.BRepError) as e:
            op(m, block, box, partial_coincidences=False)
        assert e.value.code == brep.BuildErrc.non_generic_configuration


def _cuboid(m, lo, hi):
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    quads = [_bilinear([x0, y0, z0], [x1, y0, z0], [x0, y1, z0], [x1, y1, z0]), _bilinear([x0, y0, z1], [x1, y0, z1], [x0, y1, z1], [x1, y1, z1]),
             _bilinear([x0, y0, z0], [x1, y0, z0], [x0, y0, z1], [x1, y0, z1]), _bilinear([x0, y1, z0], [x1, y1, z0], [x0, y1, z1], [x1, y1, z1]),
             _bilinear([x0, y0, z0], [x0, y1, z0], [x0, y0, z1], [x0, y1, z1]), _bilinear([x1, y0, z0], [x1, y1, z0], [x1, y0, z1], [x1, y1, z1])]
    return brep.make_solid(m, brep.sew(m, [brep.make_face(m, q) for q in quads], tol=1e-6).shells[0])


def test_booleans_step_out_of_a_surface_refused():
    # the block -1..1 x -1..1 down to z = -2 under z = -bend max(x, 0)^3, bend = -1e-4 (its top
    # rising by 1e-4 over x > 0), and the box -1..0.5 x -1..1 x 0..1 on it: the faces meeting at an
    # edge by more than two are ordered round it by a step off the edge that leaves the bounds of
    # the B-spline top; refused (it threw an evaluation out of bounds), the model unchanged
    bend = -1e-4
    kx, k1 = [-1., -1., -1., -1., 0., 1., 1., 1., 1.], [0., 0., 1., 1.]
    gx, zx = [-1., -2. / 3., 0., 2. / 3., 1.], [0., 0., 0., 0., -bend]
    for partial in (True, False):
        m = brep.Model()
        top = gbs.BSSurface3d([[x, y, z] for y in (-1., 1.) for x, z in zip(gx, zx)], kx, k1, 3, 1)
        sides = [gbs.BSSurface3d([[x, y, -2.] for x in gx] + [[x, y, z] for x, z in zip(gx, zx)], kx, k1, 3, 1) for y in (-1., 1.)]
        flat = [_bilinear([-1., -1., -2.], [1., -1., -2.], [-1., 1., -2.], [1., 1., -2.]),
                _bilinear([-1., -1., -2.], [-1., 1., -2.], [-1., -1., 0.], [-1., 1., 0.]),
                _bilinear([1., -1., -2.], [1., 1., -2.], [1., -1., -bend], [1., 1., -bend])]
        block = brep.make_solid(m, brep.sew(m, [brep.make_face(m, s) for s in [top] + sides + flat], tol=1e-6).shells[0])
        box = _cuboid(m, [-1., -1., 0.], [0.5, 1., 1.])
        faces = len(brep.explore_faces(m, block)) + len(brep.explore_faces(m, box))
        with pytest.raises(brep.BRepError) as e:
            brep.cut(m, block, box, partial_coincidences=partial)
        assert e.value.code == brep.BuildErrc.non_generic_configuration and "cannot be paired" in str(e.value)
        assert len(brep.explore_faces(m, block)) + len(brep.explore_faces(m, box)) == faces
