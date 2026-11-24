"""Fillets between two faces, in the native BREP of gbs: the examples of the section "Fillets
between two faces" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python face_blends.py            # runs the examples and checks their results
    python face_blends.py --render   # also renders the figures of the section

The behaviour is the one of pull request #246 (stage 8, PR 1), merged into master after the
version these pages describe: `available()` tells whether the module loaded has it. A box edge
chamfered, then filleted between its top and its side over the chamfer; a boss chamfered at its
foot, filleted between the plate and its wall; faces that already share an edge; the refusals;
the flanks of a rib, which meet above its top with a draft and below it in undercut (wrongly
accepted before pull request #253: the example checks either behaviour).
"""
from __future__ import annotations

import argparse
import math
import pathlib

import pygbs.gbs as gbs

from fillets import box, edge_near, faces, volume
from pockets import cylinder, prism

brep = gbs.brep


def available():
    """Whether the module loaded fillets between two faces (pull request #246)."""
    return hasattr(brep, "fillet_faces")


def face_where(m, shape, keep):
    """The face of `shape` whose vertices all pass `keep`."""
    return next(f for f in brep.explore_faces(m, shape)
                if all(keep(m.vertex(v).pnt) for v in brep.explore_vertices(m, f)))


def boss(m):
    """A plate 3 x 3 x 0.5 under z = 0, a cylinder of radius 0.5 and
    height 0.8 standing on it, fused."""
    plate = prism(m, [(-1.5, -1.5), (1.5, -1.5), (1.5, 1.5), (-1.5, 1.5)], -0.5, 0.5)
    return brep.explore_solids(m, brep.fuse(m, plate, cylinder(m, 0.5, 0.8)).shape)[0]


def refusal(call, *args):
    """The code and the message of the BRepError raised by call(*args)."""
    try:
        call(*args)
    except brep.BRepError as error:
        return error.code, str(error)
    raise AssertionError("not refused")


def chapter():
    m = brep.Model()

    # [face_fillet]
    s = box(m, 2.0, 1.0, 1.0)
    edge = edge_near(m, s, (2.0, 0.5, 1.0))          # along y, on top
    c = brep.chamfer(m, s, [edge], 0.1)
    top = face_where(m, c, lambda p: abs(p[2] - 1.0) < 1e-12)
    side = face_where(m, c, lambda p: abs(p[0] - 2.0) < 1e-12)
    f = brep.fillet_faces(m, c, [top], [side], 0.3)
    print(len(brep.explore_faces(m, c)), len(brep.explore_faces(m, f)))
    # 7 7: the chamfer swallowed, a fillet in its place
    # the edge before the chamfer, filleted
    edge_fillet = brep.fillet(m, s, [edge], 0.3)
    same = abs(volume(m, f) - volume(m, edge_fillet)) < 1e-9
    print(same)                                        # True
    # [/face_fillet]

    # [face_fillet_boss]
    b = boss(m)
    foot = edge_near(m, b, (0.5, 0.0, 0.0))           # the foot of the cylinder
    cb = brep.chamfer(m, b, [foot], 0.06)
    plate = face_where(m, cb, lambda p: abs(p[2]) < 1e-12)
    wall = next(x for x in brep.explore_faces(m, cb)
                if isinstance(m.face(x).surface, gbs.CylindricalSurface))
    fb = brep.fillet_faces(m, cb, [plate], [wall], 0.15)
    print(sorted({type(m.face(x).surface).__name__
                  for x in brep.explore_faces(m, fb)}))
    # ['CylindricalSurface', 'Plane', 'ToroidalSurface']: the chamfer filled
    # [/face_fillet_boss]

    # [face_fillet_neighbours]
    s_top = face_where(m, s, lambda p: abs(p[2] - 1.0) < 1e-12)
    back = face_where(m, s, lambda p: abs(p[1] - 1.0) < 1e-12)
    fn = brep.fillet_faces(m, s, [s_top], [back], 0.2)  # they share an edge
    # the fillet of that edge
    # [/face_fillet_neighbours]

    # [face_fillet_refused]
    bottom = face_where(m, c, lambda p: abs(p[2]) < 1e-12)
    for one, two, radius in (([top], [side], 0.13),     # spills over the chamfer
                             ([top], [bottom], 0.2),    # parallel faces
                             ([top], [top], 0.2)):      # a face on both sides
        try:
            brep.fillet_faces(m, c, one, two, radius)
        except brep.BRepError as error:
            print(error.code)
    # BuildErrc.non_generic_configuration
    # BuildErrc.non_generic_configuration
    # BuildErrc.invalid_id
    # [/face_fillet_refused]

    # [face_fillet_far_side]
    from full_round import rib      # a rib on a plate: the solid, a flank, the top, the other flank

    drafted, d1, _, d2 = rib(m, 0.4, 1.0, math.radians(10.0))
    over_top = brep.fillet_faces(m, drafted, [d1], [d2], 0.3)       # the top swallowed
    undercut, u1, _, u2 = rib(m, 0.4, 1.0, math.radians(-10.0))     # wider at its top
    try:
        wrong = brep.fillet_faces(m, undercut, [u1], [u2], 0.2)
        print(len(brep.explore_faces(m, wrong)))        # 6 of 10 faces: a wrong solid
    except brep.BRepError as error:
        wrong = None
        print(error.code)       # once fixed: BuildErrc.non_generic_configuration
    # [/face_fillet_far_side]

    return dict(drafted=drafted, over_top=over_top, undercut=undercut, flanks=(u1, u2), wrong=wrong,
                m=m, s=s, edge=edge, c=c, top=top, side=side, f=f, edge_fillet=edge_fillet,
                b=b, foot=foot, cb=cb, plate=plate, wall=wall, fb=fb, s_top=s_top, back=back,
                fn=fn, bottom=bottom)


def verify():
    r = chapter()
    m, s, c = r["m"], r["s"], r["c"]
    # the flanks of a rib with a draft of 10 degrees meet above its top: the top swallowed
    assert faces(m, r["over_top"]) == faces(m, r["drafted"]) == 10 and brep.check(m, r["over_top"]).ok()
    assert volume(m, r["over_top"]) < volume(m, r["drafted"])
    # in undercut they meet below the rib, inside the plate, on the far side of the top. Before
    # pull request #253 the plate was taken for the strip: a solid of 6 faces without the plate,
    # which passes check. Since then: refused, the model left as it was
    undercut, (u1, u2) = r["undercut"], r["flanks"]
    if r["wrong"] is not None:
        assert faces(m, r["wrong"]) == 6 and brep.check(m, r["wrong"]).ok()
        assert volume(m, r["wrong"]) < 0.02 * volume(m, undercut)
    else:
        before = [m.count(t) for t in brep.ShapeType.__members__.values()]
        for radius in (0.1, 0.2, 0.3):
            code, message = refusal(brep.fillet_faces, m, undercut, [u1], [u2], radius)
            assert code == brep.BuildErrc.non_generic_configuration
            assert "on the far side" in message and "a full round fillet" in message
        assert [m.count(t) for t in brep.ShapeType.__members__.values()] == before
    # the box: the chamfer swallowed, the fillet that of the edge before the chamfer
    assert (faces(m, s), faces(m, c), faces(m, r["f"])) == (6, 7, 7) and brep.check(m, r["f"]).ok()
    assert abs(volume(m, r["f"]) - (2.0 - (1.0 - math.pi / 4.0) * 0.09)) < 1e-9
    assert abs(volume(m, r["f"]) - volume(m, r["edge_fillet"])) < 1e-12
    assert [type(m.face(x).surface).__name__ for x in brep.explore_faces(m, r["f"])].count(
        "CylindricalSurface") == 1
    # the given solid is left as it was
    assert faces(m, c) == 7 and abs(volume(m, c) - (2.0 - 0.005)) < 1e-12
    # the overflow: the arc must stay inside the chamfer, r (sqrt 2 - 1) >= 0.1 / sqrt 2,
    # r >= 0.1 / (2 - sqrt 2) = 0.17071
    limit = 0.1 / (2.0 - math.sqrt(2.0))
    for radius, accepted in ((0.13, False), (0.17, False), (0.171, True), (0.5, True)):
        try:
            x = brep.fillet_faces(m, c, [r["top"]], [r["side"]], radius)
            assert accepted and radius > limit
            assert abs(volume(m, x) - (2.0 - (1.0 - math.pi / 4.0) * radius ** 2)) < 1e-9
        except brep.BRepError as error:
            assert not accepted and radius < limit
            assert error.code == brep.BuildErrc.non_generic_configuration and "spills over" in str(error)
    # the boss: a torus round the foot, the fillet of the foot before the chamfer
    b, cb, fb = r["b"], r["cb"], r["fb"]
    kinds = [type(m.face(x).surface).__name__ for x in brep.explore_faces(m, fb)]
    assert faces(m, cb) == faces(m, fb) == 9 and kinds.count("ToroidalSurface") == 1
    assert brep.check(m, fb).ok()
    for radius in (0.12, 0.15, 0.2):
        x = fb if radius == 0.15 else brep.fillet_faces(m, cb, [r["plate"]], [r["wall"]], radius)
        assert abs(volume(m, x) - volume(m, brep.fillet(m, b, [r["foot"]], radius))) < 1e-8
    assert volume(m, fb) > volume(m, cb) > volume(m, b)      # concave: matter added
    code, message = refusal(brep.fillet_faces, m, cb, [r["plate"]], [r["wall"]], 0.03)
    assert code == brep.BuildErrc.non_generic_configuration and "spills over" in message
    # faces that share an edge: the fillet of that edge
    plain = brep.fillet(m, s, [edge_near(m, s, (1.0, 1.0, 1.0))], 0.2)
    assert abs(volume(m, r["fn"]) - volume(m, plain)) < 1e-12 and faces(m, r["fn"]) == 7
    # the refusals leave the model as it was
    before = [m.count(t) for t in brep.ShapeType.__members__.values()]
    code, message = refusal(brep.fillet_faces, m, c, [r["top"]], [r["bottom"]], 0.2)
    assert code == brep.BuildErrc.non_generic_configuration and "parallel faces" in message
    code, message = refusal(brep.fillet_faces, m, c, [r["top"]], [r["top"]], 0.2)
    assert code == brep.BuildErrc.invalid_id and "on both sides" in message
    code, message = refusal(brep.fillet_faces, m, c, [], [r["side"]], 0.2)
    assert code == brep.BuildErrc.invalid_id and "no face on a side" in message
    code, message = refusal(brep.fillet_faces, m, c, [r["top"]], [r["s_top"]], 0.2)
    assert code == brep.BuildErrc.invalid_id
    assert [m.count(t) for t in brep.ShapeType.__members__.values()] == before


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    fine = brep.MeshOptions(deflection=2e-4)

    # the sections across the chamfered edge, at y = 0: the arcs of 0.13 (spilling over the
    # chamfer), of the limit 0.1 / (2 - sqrt 2) and of 0.3
    p = rd.plotter()
    p.add_mesh(pv.Line((1.55, 0.0, 1.0), (1.9, 0.0, 1.0)), color="#222222", line_width=4)
    p.add_mesh(pv.Line((2.0, 0.0, 0.9), (2.0, 0.0, 0.55)), color="#222222", line_width=4)
    p.add_mesh(pv.Line((1.9, 0.0, 1.0), (2.0, 0.0, 0.9)), color="#888888", line_width=4)
    for k, radius in enumerate((0.13, 0.1 / (2.0 - math.sqrt(2.0)), 0.3)):
        t = np.linspace(0.0, math.pi / 2.0, 97)
        pts = np.c_[2.0 - radius + radius * np.sin(t), np.zeros_like(t), 1.0 - radius + radius * np.cos(t)]
        p.add_mesh(pv.lines_from_points(pts), color=rd.PALETTE[k], line_width=6)
    p.enable_parallel_projection()
    p.camera.position, p.camera.focal_point = (1.8, -5.0, 0.78), (1.8, 0.0, 0.78)
    p.camera.up = (0.0, 0.0, 1.0)
    p.camera.parallel_scale = 0.27
    rd.save(p, out / "fb_sections.png")

    def pair(name, shapes, camera, zoom, shift):
        p = rd.plotter()
        for k, x in enumerate(shapes):
            move = brep.Placement.frame([k * a for a in shift], [1, 0, 0], [0, 1, 0], [0, 0, 1])
            rd.add_shape(p, m, brep.copy_shape(m, x, move) if k else x, options=fine)
        p.camera_position = camera
        p.reset_camera()
        p.camera.zoom(zoom)
        rd.save(p, out / name)

    # the chamfered box, then filleted between its top and its side over the chamfer
    pair("fb_box.png", [r["c"], r["f"]], [(3.2, -4.6, 3.4), (2.2, 0.5, 0.5), (0.0, 0.0, 1.0)], 1.25,
         (2.6, 0.0, 0.0))
    # the boss chamfered at its foot, then filleted between the plate and its wall
    pair("fb_boss.png", [r["cb"], r["fb"]], [(2.4, -6.8, 4.6), (1.9, 0.0, 0.0), (0.0, 0.0, 1.0)], 1.3,
         (3.8, 0.0, 0.0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
