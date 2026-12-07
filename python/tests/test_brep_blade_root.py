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


def corner_area(R, w, r):
    """The area taken off by a ball of radius r rolling in a plane z = const between the side y = w
    of the blade and the hub circle of radius R (Green's theorem on the side and the two arcs)."""
    yc = w + r
    xc, x0 = math.sqrt((R + r) ** 2 - yc ** 2), math.sqrt(R * R - w * w)
    arc = lambda cx, cy, rr, a1, a2: (rr * rr * (a2 - a1) + rr * (cx * (math.sin(a2) - math.sin(a1)) - cy * (math.cos(a2) - math.cos(a1)))) / 2
    on_side, on_hub = -math.pi / 2, math.atan2(-yc, -xc)
    return abs((x0 * w - xc * w) / 2 + arc(xc, yc, r, on_side, on_hub - 2 * math.pi if on_hub > on_side else on_hub)
               + arc(0, 0, R, math.atan2(yc, xc), math.atan2(w, x0)))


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
    # the hub keeps its name; the volume taken off: the corner along the sides, and the ends by
    # Pappus (the corner (1 - pi/4) r^2 turned half round at its centroid, as on a flat hub).
    # Within 10 %: the volume itself is 8 % off on this sector at 2 mm (a known limit of
    # signed_volume, design note section 8.6)
    assert [f for f in brep.explore_faces(m, r) if m.name(f) == "hub"]
    rr = 0.002
    ends = 2 * math.pi * (W + rr * (10 - 3 * math.pi) / (12 - 3 * math.pi)) * (1 - math.pi / 4) * rr ** 2
    taken = volume(m, s) - volume(m, r)
    assert taken == pytest.approx(2 * corner_area(RH, W, rr) * (Z2 - Z1) + ends, rel=0.1)


def rectangle_face(m):
    """The blade of rectangular section, 2 W thick, in the plane x = X0: its edges along x sharp."""
    N, U = [1., 0., 0.], [0., 0., 1.]
    c = [[X0, W, Z1], [X0, W, Z2], [X0, -W, Z2], [X0, -W, Z1]]
    e = [brep.make_edge(m, c[i], c[(i + 1) % 4]) for i in range(4)]
    return brep.make_face(m, gbs.Plane([[X0, 0, 0], N, U], [-1, 1, -1, 1]), brep.make_wire(m, e))


def test_follow_the_advice_of_a_refused_corner():
    # the root of a blade of rectangular section filleted at 2 mm: refused at a corner, its sharp
    # edge leaning off the curved hub, "fillet that edge first". The refusal names the two edges
    # of the root meeting there, then that sharp edge: followed from the error alone, one corner
    # at a time, the root is built once its four sharp edges are rounded
    m = brep.Model()
    blade = brep.explore_solids(m, brep.make_prism(m, rectangle_face(m), [0.1, 0, 0]).shape)[0]
    s = brep.explore_solids(m, brep.cut(m, sector(m), blade).shape)[0]

    def root(s):
        hub = next(f for f in brep.explore_faces(m, s) if on_radius(m, f, RH))
        return [e for e in brep.explore_edges(m, hub) if on_blade(m, e)]

    rounded = 0
    while True:
        edges = root(s)
        try:
            footed = brep.fillet(m, s, edges, 0.002)
            break
        except brep.BRepError as e:
            # (refused as not approximated next to the edge, or for a sliver reversed: the fold given)
            assert e.reason in (brep.RefusalReason.approximation, brep.RefusalReason.geometry), str(e)
            assert "fillet that edge first" in str(e), str(e)
            assert len(e.shapes) == 3
            a, b, sharp = e.shapes
            assert a in edges and b in edges and sharp not in edges
            assert sharp in brep.explore_edges(m, s)
            # (the sharp edge at the common vertex of the two edges of the root)
            corner = set(brep.explore_vertices(m, a)) & set(brep.explore_vertices(m, b))
            assert corner & set(brep.explore_vertices(m, sharp))
            s = brep.fillet(m, s, [sharp], 0.0005)
            rounded += 1
            assert rounded <= 4
    assert rounded == 4
    assert brep.check(m, footed).ok() and brep.mesh(m, footed).open_sides() == 0
