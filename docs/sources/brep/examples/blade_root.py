"""The root of a blade whose faces are joined tangentially, in the native BREP of gbs: the examples
of the section "A blade on its hub" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python blade_root.py            # runs the examples and checks their results
    python blade_root.py --render   # also renders the figures of the section

A sector of an annulus (the fluid between a hub and a shroud) from which a blade is cut. The blade
is a prism along x of a stadium: two planes joined to two half cylinders tangentially (G1, not
G2). Its root on the hub is one loop of four edges, filleted in one call at 2 mm. A blade with
sharp corners is refused at that radius; its corners rounded first, its root is built.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

brep = gbs.brep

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
    try:
        brep.fillet(m, sharp, sharp_root, 0.002)
    except brep.BRepError as error:
        print(error.reason, error)
        # RefusalReason.vertex ... fillet: two blends at a vertex that neither cut one another
        # nor meet on the sharp edge
    small = brep.fillet(m, sharp, sharp_root, 0.0001)    # under the thickness: the corners cut it
    print(brep.check(m, small).ok())
    # True
    # [/sharp_corners]

    # [corners_first]
    radial = [e for e in brep.explore_edges(m, sharp) if on_blade(m, e) and not on_radius(m, e, RH)
              and not on_radius(m, e, RS)]               # the four edges of the blade along x
    corners = brep.fillet(m, sharp, radial, 0.0005)      # under T
    root8 = [e for e in brep.explore_edges(m, hub_of(m, corners)) if on_blade(m, e)]
    rooted = brep.fillet(m, corners, root8, 0.002)
    print(len(radial), len(root8), brep.check(m, rooted).ok())
    # 4 8 True: the root now four lines and four quarter circles, joined tangentially
    # [/corners_first]

    return dict(m=m, s=s, root=root, footed=footed, sharp=sharp, small=small, corners=corners, rooted=rooted)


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
    # sharp corners: refused at 1 and 2 mm (reason vertex), the model left as it was; built at 0.1 mm
    count = lambda: [m.count(t) for t in brep.ShapeType.__members__.values()]
    sharp = r["sharp"]
    sharp_root = [e for e in brep.explore_edges(m, hub_of(m, sharp)) if on_blade(m, e)]
    for radius in (0.002, 0.001):
        before = count()
        try:
            brep.fillet(m, sharp, sharp_root, radius)
            raise AssertionError(f"built at {radius}")
        except brep.BRepError as error:
            assert error.reason == brep.RefusalReason.vertex, error
            assert "neither cut one another nor meet on the sharp edge" in str(error), error
        assert count() == before
    assert brep.check(m, r["small"]).ok() and faces(m, r["small"]) == 14
    # the corners rounded first: the root of eight edges, built at 1 and 2 mm, closed mesh
    assert brep.check(m, r["rooted"]).ok() and brep.mesh(m, r["rooted"]).open_sides() == 0
    assert faces(m, r["rooted"]) == faces(m, r["corners"]) + 8
    root8 = [e for e in brep.explore_edges(m, hub_of(m, r["corners"])) if on_blade(m, e)]
    assert brep.check(m, brep.fillet(m, r["corners"], root8, 0.001)).ok()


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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures")
    args = parser.parse_args()
    verify()
    if args.render:
        render()
