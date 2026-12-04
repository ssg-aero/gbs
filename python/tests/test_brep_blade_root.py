"""The fillet of the root of a blade on its hub (docs/sources/design/brep_fillet_blade_root.md, PR 2):
the scenario of the design note, run as written."""
import math

import pytest

import pygbs.gbs as gbs

brep = gbs.brep
RH, RS, H = 0.1, 0.15, 0.06  # hub, outer radius, height of the sector
X0, Z1, Z2, W = 0.08, 0.02, 0.04, 0.0006  # the blade: its profile in the plane x = X0, a stadium


def sector(m):
    """A sector of an annulus about z, 60 degrees."""
    a = math.radians(30)
    Z, X = [0., 0., 1.], [1., 0., 0.]
    p = lambda r, t: [r * math.cos(t), r * math.sin(t), 0.]
    e = [brep.make_edge(m, gbs.EllipseCurve(RH, RH, [[0, 0, 0], Z, X], -a, a)), brep.make_edge(m, p(RH, a), p(RS, a)),
         brep.make_edge(m, gbs.EllipseCurve(RS, RS, [[0, 0, 0], Z, X], -a, a)), brep.make_edge(m, p(RS, -a), p(RH, -a))]
    f = brep.make_face(m, gbs.Plane([[0, 0, 0], Z, X], [-1, 1, -1, 1]), brep.make_wire(m, e))
    return brep.explore_solids(m, brep.make_prism(m, f, [0, 0, H]).shape)[0]


def profile_face(m):
    """The stadium in the plane x = X0: its sides along z, its ends half circles of radius W (G1, not G2)."""
    N, U = [1., 0., 0.], [0., 0., 1.]
    pt = lambda u, v: [X0, -v, u]
    on = lambda cu, t: pt(cu + W * math.cos(t), W * math.sin(t))
    arc = lambda cu, t1, t2: brep.make_edge(m, gbs.EllipseCurve(W, W, [pt(cu, 0), N, U], t1, t2))
    h = math.pi / 2
    e = [brep.make_edge(m, on(Z1, -h), on(Z2, -h)), arc(Z2, -h, h), brep.make_edge(m, on(Z2, h), on(Z1, h)), arc(Z1, h, 3 * h)]
    return brep.make_face(m, gbs.Plane([pt(0, 0), N, U], [-1, 1, -1, 1]), brep.make_wire(m, e))


def on_radius(m, f, r):
    return all(abs(math.hypot(*m.vertex(v).pnt[:2]) - r) < 1e-9 for v in brep.explore_vertices(m, f))


def on_blade(m, e):
    return all(abs(m.vertex(v).pnt[1]) <= W * (1 + 1e-9) for v in brep.explore_vertices(m, e))


def volume(m, s):
    return brep.signed_volume(m, m.solid(s).outer, 512)


def test_blade_root_scenario(tmp_path):
    m = brep.Model()
    fluid = sector(m)                                   # hub r = 0.1, shroud 0.15, 60 degrees
    blade = brep.explore_solids(m, brep.make_prism(m, profile_face(m), [0.1, 0, 0]).shape)[0]
    s = brep.explore_solids(m, brep.cut(m, fluid, blade).shape)[0]
    hub = next(f for f in brep.explore_faces(m, s) if on_radius(m, f, 0.1))
    root = [e for e in brep.explore_edges(m, hub) if on_blade(m, e)]   # the closed loop of the root
    m.set_name(hub, "hub")
    assert len(root) == 4
    r = brep.fillet(m, s, root, 0.002)                  # refused before (blends not joining at a vertex)
    assert brep.check(m, r).ok()
    mesh = brep.mesh(m, r)                              # closed; STEP written and read back
    assert mesh.open_sides() == 0
    path = str(tmp_path / "root.stp")
    brep.write_step(m, r, path)
    m2 = brep.Model()
    root2, report = brep.read_step(m2, path)
    assert report.check.ok()
    s2 = brep.explore_solids(m2, root2)[0]
    assert len(brep.explore_faces(m2, s2)) == len(brep.explore_faces(m, r)) == len(brep.explore_faces(m, s)) + 4
    u = m2.unit_scale / m.unit_scale  # (read back in millimetres)
    assert volume(m2, s2) * u ** 3 == pytest.approx(volume(m, r), rel=1e-6)
    # the hub keeps its name; volume taken off ~ (1 - pi/4) r^2 L, L the length of the root
    assert [f for f in brep.explore_faces(m, r) if m.name(f) == "hub"]
    L = 2 * (Z2 - Z1) + 2 * math.pi * W
    taken = volume(m, s) - volume(m, r)
    assert taken == pytest.approx((1 - math.pi / 4) * 0.002 ** 2 * L, rel=0.2)
