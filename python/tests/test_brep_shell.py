"""Blades as shells from Python: contours cut in pieces skinned one by one (loft_pieces), extended
together (extrapolated_v_by_lengths), sewn into one shell (brep.sewn_shell), meshed with their
edges (Mesh.edges)."""
import numpy as np
import pytest

import pygbs.gbs as gbs

brep = gbs.brep
ZS, V = [0.0, 0.6, 1.5, 2.0], [0.0, 0.3, 0.75, 1.0]


def contour_pieces(zs):
    # a cubic side from (0, 0) to (1 + 0.3 z, 0) and a straight edge back, closing it
    k = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]
    side = [gbs.BSCurve3d([[0.0, 0.0, z], [0.3, 0.2 + 0.1 * z, z], [0.6, 0.25, z], [0.9 + 0.2 * z, 0.1, z], [1.0 + 0.3 * z, 0.0, z]], k, 3)
            for z in zs]
    edge = [gbs.BSCurve3d([[1.0 + 0.3 * z, 0.0, z], [0.0, 0.0, z]], [0.0, 0.0, 1.0, 1.0], 1) for z in zs]
    return [side, edge]


def test_pieces_extended_sewn_meshed():
    pieces = contour_pieces(ZS)
    lofted = gbs.loft_pieces(pieces, V)
    assert len(lofted) == 2
    for i, v in enumerate(V):
        assert np.allclose(lofted[0].value(0.5, v), pieces[0][i].value(0.5), atol=1e-12)
    surfaces = gbs.extrapolated_v_by_lengths(lofted, [0.1, 0.1])
    v1, v2 = surfaces[0].bounds()[2:]
    assert v1 < 0.0 and v2 > 1.0
    for v in np.linspace(v1, v2, 11):
        assert np.allclose(surfaces[0].value(1.0, v), surfaces[1].value(0.0, v), atol=1e-14)

    m = brep.Model()
    sewn = brep.sewn_shell(m, surfaces)
    assert len(sewn.faces) == 2
    assert len(sewn.report.merged) == 2
    mesh = brep.mesh(m, sewn.shell)
    assert len(mesh.edges) == 6  # the two joins, the four ends
    for edge, vertices in mesh.edges:
        e = m.edge(edge)
        assert vertices.dtype == np.uint32 and len(vertices) >= 2
        assert np.allclose(mesh.vertices[vertices[0]], m.vertex(e.v1).pnt, atol=1e-9)
        assert np.allclose(mesh.vertices[vertices[-1]], m.vertex(e.v2).pnt, atol=1e-9)


def test_refusals():
    pieces = contour_pieces(ZS)
    with pytest.raises(ValueError):
        gbs.loft_pieces(pieces, [0.0, 0.75, 0.3, 1.0])
    with pytest.raises(ValueError):
        gbs.loft_pieces([pieces[0], pieces[1][:3]], V)
    lofted = gbs.loft_pieces(pieces, V)
    with pytest.raises(ValueError):
        gbs.extrapolated_v_by_lengths(lofted, [float("nan"), 0.1])
    # surfaces apart: no single shell, the model left empty
    far = gbs.loft_pieces([[gbs.BSCurve3d([[x + 5.0 for x in p] for p in c.poles()], c.knotsFlats(), c.degree()) for c in piece]
                           for piece in pieces], V)
    m = brep.Model()
    with pytest.raises(brep.BRepError, match="disconnected"):
        brep.sewn_shell(m, [lofted[0], far[1]])
    assert m.empty()


def test_pieces_along_a_spine():
    # the contour at z = 0 moved to z = 2 along a parabola of sagitta 0.2: the surfaces leave both
    # sections along the spine and pass through the contour moved to the spine's point between them,
    # where the loft without spine is straight, off by the sagitta
    spine = gbs.BSCurve3d([[0.0, 0.0, 0.0], [0.4, 0.0, 1.0], [0.0, 0.0, 2.0]], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)
    base = contour_pieces([0.0])

    def moved(c, t):
        return gbs.BSCurve3d([np.add(p, t).tolist() for p in c.poles()], c.knotsFlats(), c.degree())

    pieces = [[c[0], moved(c[0], np.subtract(spine.value(1.0), spine.value(0.0)))] for c in base]
    guided = gbs.loft_pieces(pieces, spine, [0.0, 1.0])
    straight = gbs.loft_pieces(pieces, [0.0, 1.0])
    assert guided[0].degreeV() == 3
    for s in guided:
        for v in (0.0, 1.0):
            for u in (0.0, 0.5, 1.0):
                d, t = np.array(s.value(u, v, 0, 1)), np.array(spine.value(v, 1))
                assert np.linalg.norm(np.cross(d, t)) < 1e-12 * np.linalg.norm(d) * np.linalg.norm(t)
    for k, c in enumerate(base):
        target = np.add(c[0].value(0.5), np.subtract(spine.value(0.5), spine.value(0.0)))
        assert np.linalg.norm(np.subtract(guided[k].value(0.5, 0.5), target)) < 1e-12
        assert abs(np.linalg.norm(np.subtract(straight[k].value(0.5, 0.5), target)) - 0.2) < 1e-12
    n, m = guided[0].nPolesU(), guided[1].nPolesU()
    assert all(guided[0].poles()[n - 1 + j * n] == guided[1].poles()[j * m] for j in range(guided[0].nPolesV()))
    # refused: a piece short of a curve, the same point of a closed spine at both sections
    with pytest.raises(ValueError):
        gbs.loft_pieces([pieces[0], pieces[1][:1]], spine, [0.0, 1.0])
    loop = gbs.BSCurve3d([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]], [0.0] * 4 + [1.0] * 4, 3)
    with pytest.raises(ValueError, match="same point of the spine"):
        gbs.loft_pieces(pieces, loop, [0.0, 1.0])
    with pytest.raises(ValueError, match="within the spine"):
        gbs.loft_pieces(pieces, spine, [0.0, 1.5])
    with pytest.raises(ValueError, match="increasing"):
        gbs.loft_pieces(pieces, spine, [1.0, 0.0])
    # the same curve at two consecutive sections: refused, the surface would shrink to a curve
    with pytest.raises(ValueError, match="the same curve"):
        gbs.loft_pieces([[c[0], c[0]] for c in base], spine, [0.0, 1.0])
    # a point common to every section (one column of poles that does not move) is accepted
    pinned = [[gbs.BSCurve3d([[0.0, 0.0, 0.0]] + c.poles()[1:], c.knotsFlats(), c.degree()) for c in pieces[0]],
              [gbs.BSCurve3d(c.poles()[:-1] + [[0.0, 0.0, 0.0]], c.knotsFlats(), c.degree()) for c in pieces[1]]]
    for s, piece in zip(gbs.loft_pieces(pinned, spine, [0.0, 1.0]), pinned):
        for i, v in enumerate((0.0, 1.0)):
            assert np.linalg.norm(np.subtract(s.value(0.5, v), piece[i].value(0.5))) < 1e-12


def twisted_blade(spine, n, twist, taper):
    # a thin profile of chord 1 in two pieces, turned by twist * t about its quarter chord,
    # scaled by 1 - taper * t and set on the spine at spine(t), t = j / (n - 1)
    k = [0.0] * 4 + [1.0] * 4
    sides = [[(-0.25, 0.0), (-0.25, 0.08), (0.15, 0.1), (0.75, 0.0)], [(0.75, 0.0), (0.35, -0.04), (-0.25, -0.04), (-0.25, 0.0)]]
    pieces = [[], []]
    for j in range(n):
        t = j / (n - 1)
        a, sc = twist * t, 1.0 - taper * t
        fx, fy, fz = spine.value(t)
        for side, piece in zip(sides, pieces):
            piece.append(gbs.BSCurve3d([[fx + sc * (np.cos(a) * x - np.sin(a) * y), fy + sc * (np.sin(a) * x + np.cos(a) * y), fz]
                                        for x, y in side], k, 3))
    return pieces


def kappa_l(surfaces, span):
    # the largest curvature along v times the span, on 11 x 201 points of each surface
    kmax = 0.0
    for s in surfaces:
        u1, u2, v1, v2 = s.bounds()
        for u in np.linspace(u1, u2, 11):
            for v in np.linspace(v1, v2, 201):
                d1, d2 = np.array(s.value(u, v, 0, 1)), np.array(s.value(u, v, 0, 2))
                kmax = max(kmax, np.linalg.norm(np.cross(d1, d2)) / np.linalg.norm(d1) ** 3)
    return kmax * span


def test_pieces_along_a_spine_relative():
    # six sections twisting by 1.5 rad and shrinking along an S-shaped spine: along the spine's
    # tangent the surfaces swing between the sections, relative to the feet (the default) they
    # are as smooth as without the spine
    spine = gbs.BSCurve3d([[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [-0.6, 0.3, 2.0], [0.4, 0.0, 3.0]], [0.0] * 4 + [1.0] * 4, 3)
    pieces = twisted_blade(spine, 6, 1.5, 0.4)
    v = list(np.linspace(0.0, 1.0, 6))
    relative = gbs.loft_pieces(pieces, spine, v)  # relative to the feet, the default
    plain = kappa_l(gbs.loft_pieces(pieces, v), 3.0)
    along = kappa_l(gbs.loft_pieces(pieces, spine, v, tangent=gbs.LoftSpineTangent.along_spine), 3.0)
    rel = kappa_l(relative, 3.0)
    assert rel <= 1.01 * plain and along > 2.0 * plain
    assert gbs.loft_pieces(pieces, spine, v, 3, 1e-7, gbs.LoftSpineTangent.relative)[0].poles() == relative[0].poles()
    for k, s in enumerate(relative):
        for i, t in enumerate(v):
            assert np.linalg.norm(np.subtract(s.value(0.5, t), pieces[k][i].value(0.5))) < 1e-12
    n, m = relative[0].nPolesU(), relative[1].nPolesU()
    assert all(relative[0].poles()[n - 1 + j * n] == relative[1].poles()[j * m] for j in range(relative[0].nPolesV()))
    # the same refusals
    with pytest.raises(ValueError, match="within the spine"):
        gbs.loft_pieces(pieces, spine, [0.0, 0.2, 0.4, 0.6, 0.8, 1.5], tangent=gbs.LoftSpineTangent.relative)
    with pytest.raises(ValueError, match="the same curve"):
        gbs.loft_pieces([[p[0], p[0]] for p in pieces], spine, [0.0, 1.0], tangent=gbs.LoftSpineTangent.relative)


def test_pieces_along_a_spine_weights():
    # rational sections weighted alternately 0.2 and 5: the surface would have poles of weight not
    # positive, refused; weights from 0.7 to 1.3 build on this case
    spine = gbs.BSCurve3d([[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [-0.6, 0.3, 2.0], [0.4, 0.0, 3.0]], [0.0] * 4 + [1.0] * 4, 3)
    pieces = twisted_blade(spine, 6, 1.5, 0.4)
    v = list(np.linspace(0.0, 1.0, 6))

    def weighted(factor):
        return [[gbs.BSCurveRational3d(c.poles(), c.knotsFlats(), [w * f for f in (1.0, 0.8, 1.3, 1.0)], 3)
                 for j, c in enumerate(piece) for w in [factor(j, v[j])]] for piece in pieces]

    for tangent in (gbs.LoftSpineTangent.relative, gbs.LoftSpineTangent.along_spine):
        with pytest.raises(ValueError, match="weight that is not positive; lower the degree across the sections"):
            gbs.loft_pieces(weighted(lambda j, t: 5.0 if j % 2 else 0.2), spine, v, tangent=tangent)
        built = gbs.loft_pieces(weighted(lambda j, t: 1.0 + 0.3 * np.sin(7.0 * t + j)), spine, v, tangent=tangent)
        assert min(p[3] for s in built for p in s.poles()) > 0.0
