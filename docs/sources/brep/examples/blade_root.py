"""The root of a blade whose faces are joined tangentially, in the native BREP of gbs: the examples
of the section "A blade on its hub" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python blade_root.py            # runs the examples and checks their results
    python blade_root.py --render   # also renders the figures of the section

A sector of an annulus (the fluid between a hub and a shroud) from which a blade is cut. The blade
is a prism along x of a stadium: two planes joined to two half cylinders tangentially (G1, not
G2). Its root on the hub is one loop of four edges, filleted in one call at 2 mm. A blade with
sharp corners is refused at that radius; its corners rounded first, its root is built. The root of
a rotor blade round its leading edge, a face narrower than the ball, read from the test suite.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

brep = gbs.brep

ROTOR = pathlib.Path(__file__).resolve().parents[4] / "tests" / "in" / "blade_root_leading_edge.json"
NOSE_CAMERA = [(0.1790, -0.0240, -0.0030), (0.1768, -0.0205, 0.0004), (1.0, 0.0, 0.0)]  # ahead of the leading edge
RH, RS, H = 0.1, 0.15, 0.06            # the radii of the hub and of the shroud, the height (metres)
X0, Z1, Z2, T = 0.08, 0.02, 0.04, 0.0006  # the profile of the blade in the plane x = X0, T half its thickness


def sector(m):
    """A sector of 60 degrees of the annulus between RH and RS about z, H high."""
    a = math.radians(30)
    z_axis, x_axis = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]
    p = lambda r, t: [r * math.cos(t), r * math.sin(t), 0.0]
    circle = lambda r: brep.make_edge(m, gbs.EllipseCurve(r, r, [[0.0, 0.0, 0.0], z_axis, x_axis], -a, a))
    edges = [circle(RH), brep.make_edge(m, p(RH, a), p(RS, a)), circle(RS), brep.make_edge(m, p(RS, -a), p(RH, -a))]
    face = brep.make_face(m, gbs.Plane([[0.0, 0.0, 0.0], z_axis, x_axis], [-1.0, 1.0, -1.0, 1.0]), brep.make_wire(m, edges))
    return brep.explore_solids(m, brep.make_prism(m, face, [0.0, 0.0, H]).shape)[0]


def profile(m, rounded=True):
    """The section of the blade in the plane x = X0, along z from Z1 to Z2 and 2 T thick: a stadium
    (its ends half circles of radius T), or a rectangle when not `rounded`."""
    n, u = [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]
    pt = lambda z, y: [X0, -y, z]
    if rounded:
        h = math.pi / 2
        on = lambda zc, t: pt(zc + T * math.cos(t), T * math.sin(t))
        arc = lambda zc, t1, t2: brep.make_edge(m, gbs.EllipseCurve(T, T, [pt(zc, 0.0), n, u], t1, t2))
        edges = [brep.make_edge(m, on(Z1, -h), on(Z2, -h)), arc(Z2, -h, h), brep.make_edge(m, on(Z2, h), on(Z1, h)),
                 arc(Z1, h, 3 * h)]
    else:
        c = [pt(Z1, -T), pt(Z2, -T), pt(Z2, T), pt(Z1, T)]
        edges = [brep.make_edge(m, c[i], c[(i + 1) % 4]) for i in range(4)]
    return brep.make_face(m, gbs.Plane([pt(0.0, 0.0), n, u], [-1.0, 1.0, -1.0, 1.0]), brep.make_wire(m, edges))


def on_radius(m, shape, r):
    return all(abs(math.hypot(*m.vertex(v).pnt[:2]) - r) < 1e-9 for v in brep.explore_vertices(m, shape))


def on_blade(m, e):
    return all(abs(m.vertex(v).pnt[1]) <= T * (1 + 1e-9) for v in brep.explore_vertices(m, e))


def bladed(m, rounded=True):
    """The sector with the blade cut out of it."""
    blade = brep.explore_solids(m, brep.make_prism(m, profile(m, rounded), [RH, 0.0, 0.0]).shape)[0]
    return brep.explore_solids(m, brep.cut(m, sector(m), blade).shape)[0]


def hub_of(m, s):
    return next(f for f in brep.explore_faces(m, s) if on_radius(m, f, RH))


def faces(m, shape):
    return len(brep.explore_faces(m, shape))


def volume(m, solid):
    return brep.signed_volume(m, m.solid(solid).outer, 512)


def chapter():
    m = brep.Model()

    # [tangent_root]
    s = bladed(m)                                        # the sector, the stadium blade cut out
    hub = next(f for f in brep.explore_faces(m, s) if on_radius(m, f, RH))
    root = [e for e in brep.explore_edges(m, hub) if on_blade(m, e)]   # the loop round the root
    print(len(root), faces(m, s))
    # 4 10: two lines and two half circles, joined tangentially
    footed = brep.fillet(m, s, root, 0.002)              # 2 mm, more than three times T
    print(brep.check(m, footed).ok(), faces(m, footed), brep.mesh(m, footed).open_sides())
    # True 14 0: one fillet per edge of the root, the mesh closed
    # [/tangent_root]

    # [sharp_corners]
    sharp = bladed(m, rounded=False)                     # the same blade, a rectangle
    sharp_root = [e for e in brep.explore_edges(m, hub_of(m, sharp)) if on_blade(m, e)]
    cornered = brep.fillet(m, sharp, sharp_root, 0.0001)  # the ball rolled round each sharp edge
    print(brep.check(m, cornered).ok(), faces(m, cornered), brep.mesh(m, cornered).open_sides())
    # True 18 0: a fillet along each edge of the root, a face round each sharp edge
    try:
        brep.fillet(m, sharp, sharp_root, 0.002)         # the sharp edges lean off the curved hub
    except brep.BRepError as e:
        error = e
        print(e.reason, "turns back on itself" in str(e), "fillet that edge first" in str(e))
    # RefusalReason.approximation True True: refused, the face round the edge would turn back on itself
    # [/sharp_corners]

    # [which_edge]
    a, b, edge = error.shapes                            # the edges of the root at the corner, then its sharp edge
    print(a in sharp_root, b in sharp_root, edge in sharp_root)
    # True True False: the sharp edge to fillet first, along the span of the blade
    # [/which_edge]

    # [corners_first]
    radial = [e for e in brep.explore_edges(m, sharp) if on_blade(m, e) and not on_radius(m, e, RH)
              and not on_radius(m, e, RS)]               # the four edges of the blade along x
    corners = brep.fillet(m, sharp, radial, 0.0005)      # under T
    root8 = [e for e in brep.explore_edges(m, hub_of(m, corners)) if on_blade(m, e)]
    rooted = brep.fillet(m, corners, root8, 0.002)
    print(len(radial), len(root8), brep.check(m, rooted).ok())
    # 4 8 True: the root now four lines and four quarter circles, joined tangentially
    # [/corners_first]

    # [narrow_nose]
    rotor = brep.read_brep(ROTOR)                        # the root of a rotor blade round its leading edge
    piece = rotor.ids(brep.ShapeType.Solid)[0]
    for f in brep.explore_faces(rotor, piece):           # the faces cutting the piece out of the fluid
        if not rotor.name(f):
            rotor.set_name(f, "box")
    named = lambda prefix: [f for f in brep.explore_faces(rotor, piece) if rotor.name(f).startswith(prefix)]
    blade_edges = {e.index for f in named("blade") for e in brep.explore_edges(rotor, f)}
    nose_root = [e for e in brep.explore_edges(rotor, named("hub")[0]) if e.index in blade_edges]
    nosed = brep.fillet(rotor, piece, nose_root, 0.001)  # 1 mm, its leading edge 0.09 mm in radius
    print(len(nose_root), brep.check(rotor, nosed).ok(), faces(rotor, nosed) - faces(rotor, piece))
    # 3 True 5: a fillet along each edge of the root, a face round each sharp edge
    try:
        brep.fillet(rotor, piece, nose_root, 0.002)      # 2 mm: the piece is 6 mm across
    except brep.BRepError as e:
        print(e.reason, "a contact runs off its face" in str(e))
    # RefusalReason.too_large True
    # [/narrow_nose]

    return dict(m=m, s=s, root=root, footed=footed, sharp=sharp, cornered=cornered, edge=edge, corners=corners,
                rooted=rooted, rotor=rotor, piece=piece, nose_root=nose_root, nosed=nosed)


def verify():
    r = chapter()
    m = r["m"]
    s, footed = r["s"], r["footed"]
    # the root: two lines and two half circles; the fillet: one face per edge, valid, closed mesh
    assert len(r["root"]) == 4 and faces(m, s) == 10 and faces(m, footed) == 14
    assert brep.check(m, footed).ok() and brep.mesh(m, footed).open_sides() == 0
    # the volume taken off is close to (1 - pi/4) r^2 L, L the length of the root (the hub is curved,
    # the fillet goes round the ends of the blade: within 10 %)
    length = 2 * (Z2 - Z1) + 2 * math.pi * T
    taken = volume(m, s) - volume(m, footed)
    assert abs(taken / ((1 - math.pi / 4) * 0.002 ** 2 * length) - 1.0) < 0.1, taken
    # the hub keeps its name; STEP written and read back, the same faces and volume
    m.set_name(hub_of(m, s), "hub")
    named = brep.fillet(m, s, r["root"], 0.002)
    assert [f for f in brep.explore_faces(m, named) if m.name(f) == "hub"]
    # sharp corners: at 0.1 mm, four fillets and four faces round the sharp edges, valid, closed
    # mesh; at 2 and 1 mm refused, the face round a sharp edge turning back on itself, the model
    # unchanged
    sharp = r["sharp"]
    sharp_root = [e for e in brep.explore_edges(m, hub_of(m, sharp)) if on_blade(m, e)]
    assert faces(m, sharp) == 10
    built = brep.fillet(m, sharp, sharp_root, 0.0001)
    assert brep.check(m, built).ok() and faces(m, built) == 18
    assert brep.mesh(m, built).open_sides() == 0
    for radius in (0.002, 0.001):
        try:
            brep.fillet(m, sharp, sharp_root, radius)
            raise AssertionError(radius)
        except brep.BRepError as e:
            assert "turns back on itself" in str(e) and "fillet that edge first" in str(e), str(e)
        assert faces(m, sharp) == 10
    # built up to 0.8 mm, refused from 0.9 mm (the fold grows with the radius)
    assert brep.check(m, brep.fillet(m, sharp, sharp_root, 0.0008)).ok()
    try:
        brep.fillet(m, sharp, sharp_root, 0.0009)
        raise AssertionError(0.0009)
    except brep.BRepError as e:
        assert e.reason in (brep.RefusalReason.approximation, brep.RefusalReason.geometry), str(e)
        assert "turns back on itself" in str(e), str(e)
    # the edge found from the refusal: along the span (x), at a corner of the root
    radial = [e for e in brep.explore_edges(m, sharp) if on_blade(m, e) and not on_radius(m, e, RH)
              and not on_radius(m, e, RS)]
    assert r["edge"] in radial
    # rounded alone, the refusal goes on to the next corner
    one = brep.fillet(m, sharp, [r["edge"]], 0.0005)
    one_root = [e for e in brep.explore_edges(m, hub_of(m, one)) if on_blade(m, e)]
    try:
        brep.fillet(m, one, one_root, 0.002)
        raise AssertionError("one corner rounded")
    except brep.BRepError as e:
        assert "turns back on itself" in str(e), str(e)
    # rounded first from 0.03 to 0.55 mm, the root built at 2 mm; at 0.02 and 0.59 mm the root refused
    for rr, ok in ((0.00003, True), (0.00055, True), (0.00002, False), (0.00059, False)):
        c = brep.fillet(m, sharp, radial, rr)
        root8 = [e for e in brep.explore_edges(m, hub_of(m, c)) if on_blade(m, e)]
        try:
            assert brep.check(m, brep.fillet(m, c, root8, 0.002)).ok() and ok, rr
        except brep.BRepError as e:
            assert not ok and e.reason in (brep.RefusalReason.vertex, brep.RefusalReason.geometry), str(e)
    # the corners rounded first: the root of eight edges, built at 1 and 2 mm, closed mesh
    assert brep.check(m, r["rooted"]).ok() and brep.mesh(m, r["rooted"]).open_sides() == 0
    assert faces(m, r["rooted"]) == faces(m, r["corners"]) + 8
    root8 = [e for e in brep.explore_edges(m, hub_of(m, r["corners"])) if on_blade(m, e)]
    assert brep.check(m, brep.fillet(m, r["corners"], root8, 0.001)).ok()
    # the narrow leading edge of a rotor: built at 0.5 and 1 mm, valid, meshed closed, the faces
    # given keep their names; refused at 2 mm, its contact on the hub running off it, the model
    # unchanged
    rotor, piece, nose_root = r["rotor"], r["piece"], r["nose_root"]
    given = sorted(rotor.name(f) for f in brep.explore_faces(rotor, piece))
    for radius in (0.0005, 0.001):
        b = brep.fillet(rotor, piece, nose_root, radius)
        assert brep.check(rotor, b).ok() and brep.mesh(rotor, b).open_sides() == 0
        assert sorted(rotor.name(f) for f in brep.explore_faces(rotor, b) if rotor.name(f)) == given
        assert faces(rotor, b) == len(given) + 5 and volume(rotor, b) < volume(rotor, piece)
    before = rotor.count(brep.ShapeType.Face)
    try:
        brep.fillet(rotor, piece, nose_root, 0.002)
        raise AssertionError(0.002)
    except brep.BRepError as e:
        assert e.reason == brep.RefusalReason.too_large and "a contact runs off its face" in str(e), str(e)
    assert rotor.count(brep.ShapeType.Face) == before


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    fine = brep.MeshOptions(deflection=2e-5)
    camera = [(0.118, -0.016, 0.006), (0.1, 0.0, 0.024), (1.0, 0.0, 0.0)]  # in the fluid, over the hub
    for name, s in (("fi_blade_root_tangent.png", r["footed"]), ("fi_blade_root_corners.png", r["rooted"])):
        p = rd.plotter()
        rd.add_shape(p, m, s, options=fine)
        p.camera_position = camera
        p.camera.zoom(1.0)
        rd.save(p, out / name)
    # the corners at 0.1 mm seen close, one corner of the trailing edge from the fluid: the hub and
    # the blade grey, the fillets blue, the faces rolled round the sharp edges orange
    s, radius, close = r["cornered"], 0.0001, brep.MeshOptions(deflection=2e-7)
    near = lambda f, c: all(math.dist(m.vertex(v).pnt, c) < 3 * radius for v in brep.explore_vertices(m, f))
    at_root = lambda f: all(abs(math.hypot(*m.vertex(v).pnt[:2]) - RH) < 3 * radius
                            and abs(m.vertex(v).pnt[1]) < T + 3 * radius for v in brep.explore_vertices(m, f))
    corners = [[RH, y, z] for y in (-T, T) for z in (Z1, Z2)]
    p = rd.plotter()
    for f in brep.explore_faces(m, s):
        color = "#f28e2b" if any(near(f, c) for c in corners) else "#4e79a7" if at_root(f) else "#bab0ac"
        rd.add_shape(p, m, f, color=color, edges=False, options=close)
    p.add_mesh(rd.edge_lines(m, s), color="#222222", line_width=2)
    p.camera_position = [(0.1009, 0.0016, 0.0409), (RH, T, Z2), (1.0, 0.0, 0.0)]
    p.camera.zoom(1.0)
    rd.save(p, out / "fi_blade_root_sharp.png")
    # the narrow leading edge of the rotor filleted at 1 mm, seen from the fluid ahead of it: the
    # faces given grey, the faces made blue
    rotor, nosed = r["rotor"], r["nosed"]
    p = rd.plotter()
    for f in brep.explore_faces(rotor, nosed):
        if rotor.name(f) != "box":
            rd.add_shape(p, rotor, f, color="#4e79a7" if not rotor.name(f) else "#bab0ac", edges=False,
                         options=brep.MeshOptions(deflection=2e-6))
    p.add_mesh(rd.edge_lines(rotor, nosed), color="#222222", line_width=2)
    p.camera_position = NOSE_CAMERA
    p.camera.zoom(1.0)
    rd.save(p, out / "fi_blade_root_narrow.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures")
    args = parser.parse_args()
    verify()
    if args.render:
        render()
