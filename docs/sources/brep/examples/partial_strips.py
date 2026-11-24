"""Which faces a fillet between two faces swallows, in the native BREP of gbs: the examples of the
section "Which faces a face fillet swallows" of `docs/sources/brep/guide/08_fillets_and_chamfers.md`.

    python partial_strips.py            # runs the examples and checks their results
    python partial_strips.py --render   # also renders the figures of the section

The behaviour is the one of pull request #249 (stage 8, PR 2: partial strips, laws by position and
sections of face fillets), merged into master after the version these pages describe:
`available()` tells whether the module loaded has it. A U channel whose concave edge between its wall and its floor carries a face tapering to a
point on the edge, a chamfer stopped half way, or a chamfer in the middle of the edge; each is
filleted between the wall and the floor and compared with the fillet of the sharp edge.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import numpy as np
import pygbs.gbs as gbs

from face_blends import boss, face_where
from fillets import box, edge_near, faces, volume

brep = gbs.brep

Y = 0.6        # the wall of the U at y = -Y, the floor at z = 0
U = [(-1.0, -0.6), (1.0, -0.6), (1.0, 1.0), (Y, 1.0), (Y, 0.0), (-Y, 0.0), (-Y, 1.0), (-1.0, 1.0)]
C = 0.12       # the legs of the face in the corner, at its widest
CORNER = [(-Y - 0.05, -0.05), (-Y + C + 0.05, -0.05), (-Y - 0.05, C + 0.05)]


def available():
    """Whether the module loaded has the partial strips of pull request #249."""
    return hasattr(brep, "fillet_faces_chordal")


def planar_face(m, points):
    """The planar face bounded by the polygon `points` (3D, counter-clockwise about its normal)."""
    p = np.asarray(points, dtype=float)
    normal = np.cross(p[1] - p[0], p[2] - p[0])
    normal /= np.linalg.norm(normal)
    x = (p[1] - p[0]) / np.linalg.norm(p[1] - p[0])
    plane = gbs.Plane([list(p[0]), list(normal), list(x)], [-10.0, 10.0, -10.0, 10.0])
    vertices = [brep.make_vertex(m, list(q)) for q in p]
    n = len(vertices)
    edges = [brep.make_edge(m, vertices[i], vertices[(i + 1) % n]) for i in range(n)]
    return brep.make_face(m, plane, brep.make_wire(m, edges))


def prism_x(m, profile, x0, length):
    """The polygon `profile` (y, z) of the plane x = x0, extruded along x by `length`."""
    face = planar_face(m, [(x0, y, z) for y, z in profile])
    return brep.explore_solids(m, brep.make_prism(m, face, [length, 0.0, 0.0]).shape)[0]


def channel(m):
    """The U channel, 2 long along x."""
    return prism_x(m, U, 0.0, 2.0)


def with_tapered_face(m):
    """The U with a wedge in its corner: in the channel, a face C wide at x = 0 tapering to a
    point on the edge at x = 1."""
    a, b = [0.0, -0.65, -0.05], [0.0, -0.65, 0.17]
    c, d = [0.0, -0.43, -0.05], [0.22 / C, -0.65, -0.05]
    tet = [planar_face(m, q) for q in ((a, c, b), (a, b, d), (a, d, c), (b, c, d))]
    wedge = brep.make_solid(m, brep.sew(m, tet, 1e-9, 16).shells[0], [])
    return brep.explore_solids(m, brep.fuse(m, channel(m), wedge).shape)[0]


def with_chamfer(m, x0, length):
    """The U with its corner filled by a triangle C wide, from x0 along `length`."""
    filler = prism_x(m, CORNER, x0, length)
    return brep.explore_solids(m, brep.fuse(m, channel(m), filler).shape)[0]


def boss_half_chamfered(m, over_seam):
    """The boss of face_blends.py, its foot chamfered over half a turn: a half ring of triangular
    section fused there, on the side of the seam of the cylinder (x > 0) or away from it."""
    section = planar_face(m, [(0.0, 0.48, -0.02), (0.0, 0.57, -0.02), (0.0, 0.48, 0.07)])
    axis = [0.0, 0.0, -1.0 if over_seam else 1.0]
    ring = brep.make_revolution(m, section, [0.0, 0.0, 0.0], axis, math.pi)
    ring = brep.explore_solids(m, ring.shape)[0]
    return brep.explore_solids(m, brep.fuse(m, boss(m), ring).shape)[0]


def wall(m, s):
    return face_where(m, s, lambda p: abs(p[1] + Y) < 1e-12 and p[2] > -1e-12)


def floor(m, s):
    return face_where(m, s, lambda p: abs(p[2]) < 1e-12 and abs(p[1]) < Y + 1e-12)


def chapter():
    m = brep.Model()

    # [tapered]
    s = with_tapered_face(m)        # a face tapering to a point on the edge
    f = brep.fillet_faces(m, s, [wall(m, s)], [floor(m, s)], 0.3)
    u = channel(m)                            # the same U, its edge sharp
    plain = brep.fillet(m, u, [edge_near(m, u, (1.0, -Y, 0.0))], 0.3)
    print(len(brep.explore_faces(m, f)), len(brep.explore_faces(m, plain)))
    # 11 11
    same = abs(volume(m, f) - volume(m, plain)) < 1e-9
    print(same)                               # True: the face swallowed
    # [/tapered]

    # [stopped]
    stopped = with_chamfer(m, 0.0, 1.0)       # a chamfer stopped half way
    middle = with_chamfer(m, 0.6, 0.8)        # a chamfer in the middle
    for x in (stopped, middle):
        g = brep.fillet_faces(m, x, [wall(m, x)], [floor(m, x)], 0.3)
        print(abs(volume(m, g) - volume(m, plain)) < 1e-9)   # True
    # [/stopped]

    # [spills]
    try:
        brep.fillet_faces(m, s, [wall(m, s)], [floor(m, s)], 0.2)
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration
    # [/spills]

    # [edge_refused]
    try:
        brep.fillet(m, s, [edge_near(m, s, (1.5, -Y, 0.0))], 0.3)
    except brep.BRepError as error:
        print(str(error).split(": ")[-1])
    # fillet_faces swallows them
    # [/edge_refused]

    # [law_by_position]
    law = brep.RadiusLaw([brep.BlendPoint.at_point([0.0, -Y, 0.0], 0.3),
                          brep.BlendPoint.at_point([2.0, -Y, 0.0], 0.5)],
                         brep.BlendVariation.Smooth)
    grown = brep.fillet_faces(m, s, [wall(m, s)], [floor(m, s)], law)
    # [/law_by_position]

    # [chordal]
    chord = brep.fillet_faces_chordal(m, s, [wall(m, s)], [floor(m, s)], 0.3 * math.sqrt(2.0))
    print(abs(volume(m, chord) - volume(m, f)) < 1e-11)     # True: the cylinder of radius 0.3
    # [/chordal]

    return dict(m=m, s=s, f=f, u=u, plain=plain, stopped=stopped, middle=middle, law=law,
                grown=grown, chord=chord)


def verify():
    r = chapter()
    m, s, u = r["m"], r["s"], r["u"]
    wall_s, floor_s = wall(m, s), floor(m, s)
    # the tapered face: swallowed, one cylinder in one piece, the fillet of the sharp edge
    for radius in (0.3, 0.5):
        f = brep.fillet_faces(m, s, [wall_s], [floor_s], radius)
        ref = brep.fillet(m, u, [edge_near(m, u, (1.0, -Y, 0.0))], radius)
        kinds = [type(m.face(x).surface).__name__ for x in brep.explore_faces(m, f)]
        assert faces(m, f) == faces(m, ref) == 11 and kinds.count("CylindricalSurface") == 1
        assert brep.check(m, f).ok() and abs(volume(m, f) - volume(m, ref)) < 1e-9
    assert faces(m, s) == 11
    # the chamfer stopped half way, and in the middle (two common edges): the same
    for x, before in ((r["stopped"], 12), (r["middle"], 13)):
        assert faces(m, x) == before
        g = brep.fillet_faces(m, x, [wall(m, x)], [floor(m, x)], 0.3)
        assert faces(m, g) == 11 and brep.check(m, g).ok()
        assert abs(volume(m, g) - volume(m, r["plain"])) < 1e-9
    # the overflow: the arc r (sqrt 2 - 1) from the corner must cover the face, C / sqrt 2 from it
    limit = C / math.sqrt(2.0) / (math.sqrt(2.0) - 1.0)        # 0.2049
    before = [m.count(t) for t in brep.ShapeType.__members__.values()]
    for radius, accepted in ((0.2, False), (0.21, True)):
        try:
            brep.fillet_faces(m, s, [wall_s], [floor_s], radius)
            assert accepted and radius > limit
        except brep.BRepError as error:
            assert not accepted and radius < limit
            assert error.code == brep.BuildErrc.non_generic_configuration and "spills over" in str(error)
            assert [m.count(t) for t in brep.ShapeType.__members__.values()] == before
    # fillet of the sharp edge does not cross the strip: refused, the message names fillet_faces
    for radius in (0.2, 0.3, 0.5):
        try:
            brep.fillet(m, s, [edge_near(m, s, (1.5, -Y, 0.0))], radius)
            raise AssertionError("not refused")
        except brep.BRepError as error:
            assert str(error).endswith("faces between its faces there, fillet_faces swallows them")
    # the end face of a box is kept (stage 8, PR 1): the chamfered box, as in face_blends.py
    b = box(m, 2.0, 1.0, 1.0)
    ch = brep.chamfer(m, b, [edge_near(m, b, (2.0, 0.5, 1.0))], 0.1)
    top = face_where(m, ch, lambda p: abs(p[2] - 1.0) < 1e-12)
    side = face_where(m, ch, lambda p: abs(p[0] - 2.0) < 1e-12)
    fb = brep.fillet_faces(m, ch, [top], [side], 0.3)
    assert faces(m, fb) == 7 and abs(volume(m, fb) - (2.0 - (1.0 - math.pi / 4.0) * 0.09)) < 1e-9
    # a law by position: the smooth law 0.3 -> 0.5 along the corner, a valid solid; the same
    # points as (edge, fraction) on the sharp edge give the same solid
    assert brep.check(m, r["grown"]).ok() and faces(m, r["grown"]) == 11
    edge = edge_near(m, u, (1.0, -Y, 0.0))
    ends = [m.edge(edge).curve.value(t) for t in (m.edge(edge).u1, m.edge(edge).u2)]
    fractions = (0.0, 1.0) if ends[0][0] < ends[1][0] else (1.0, 0.0)
    by_edge = brep.RadiusLaw([brep.BlendPoint(edge, fractions[0], 0.3), brep.BlendPoint(edge, fractions[1], 0.5)],
                             brep.BlendVariation.Smooth)
    ref = brep.fillet(m, u, [edge], by_edge)
    assert abs(volume(m, r["grown"]) - volume(m, ref)) < 1e-8
    # a law of one value given by position: the constant law of that value (code review of the
    # pull request), for the fillet of an edge, its geometry alone and the fillet of two faces
    one = brep.RadiusLaw([brep.BlendPoint.at_point([1.0, -Y, 0.0], 0.3)])
    assert abs(volume(m, brep.fillet(m, u, [edge], one)) - volume(m, r["plain"])) < 1e-11
    assert abs(volume(m, brep.fillet_faces(m, s, [wall_s], [floor_s], one)) - volume(m, r["f"])) < 1e-11
    g, g0 = brep.fillet_geometry(m, u, edge, one), brep.fillet_geometry(m, u, edge, 0.3)
    for k in range(2):
        for w in (0.1, 0.5, 0.9):
            t = g.a + (g.b - g.a) * w
            assert math.dist(g.contacts[k].curve.value(t), g0.contacts[k].curve.value(t)) < 1e-12
    # the constant chord between the two faces: the geometry of fillet_chordal on the sharp edge;
    # between two planes, the exact cylinder of the constant radius c / sqrt 2
    chord = r["chord"]
    ref = brep.fillet_chordal(m, u, [edge], 0.3 * math.sqrt(2.0))
    kinds = [type(m.face(x).surface).__name__ for x in brep.explore_faces(m, chord)]
    assert faces(m, chord) == 11 and kinds.count("CylindricalSurface") == 1 and brep.check(m, chord).ok()
    assert abs(volume(m, chord) - volume(m, ref)) < 1e-11
    assert abs(volume(m, chord) - volume(m, r["f"])) < 1e-11
    # a strip from the common edge back to it: the foot of a boss chamfered over half a turn, the
    # chamfer away from the seam of the cylinder or over it (the rest of the foot is then one edge,
    # both ends on the strip); one torus, the fillet of the foot without the chamfer
    b0 = boss(m)
    for radius in (0.12, 0.2):
        ref = brep.fillet(m, b0, [edge_near(m, b0, (0.5, 0.0, 0.0))], radius)
        for over_seam in (False, True):
            b = boss_half_chamfered(m, over_seam)
            plate = face_where(m, b, lambda p: abs(p[2]) < 1e-12 and math.hypot(p[0], p[1]) > 0.5 - 1e-9)
            round_wall = [x for x in brep.explore_faces(m, b)
                          if type(m.face(x).surface).__name__ == "CylindricalSurface"]
            assert faces(m, b) == 11 and len(round_wall) == 1
            g = brep.fillet_faces(m, b, [plate], round_wall, radius)
            kinds = [type(m.face(x).surface).__name__ for x in brep.explore_faces(m, g)]
            assert faces(m, g) == faces(m, ref) == 9 and kinds.count("ToroidalSurface") == 1
            assert brep.check(m, g).ok() and abs(volume(m, g) - volume(m, ref)) < 1e-8
    # a point of a law far from every edge: refused
    far = brep.RadiusLaw([brep.BlendPoint.at_point([0.0, -Y, 0.0], 0.3),
                          brep.BlendPoint.at_point([0.0, 50.0, 50.0], 0.5)], brep.BlendVariation.Linear)
    try:
        brep.fillet_faces(m, s, [wall_s], [floor_s], far)
        raise AssertionError("not refused")
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_bounds


def render(out=None):
    """Renders the figures of the section into `out` (the images folder of the guide by default)."""
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    m = r["m"]
    fine = brep.MeshOptions(deflection=2e-4)
    def pair(name, before, after):
        p = rd.plotter()
        for k, x in enumerate((after, before)):
            # side by side across the line of sight: before (moved) on the left, after on the right
            move = brep.Placement.frame([2.2 * k, 2.6 * k, 0.0], [1, 0, 0], [0, 1, 0], [0, 0, 1])
            rd.add_shape(p, m, brep.copy_shape(m, x, move) if k else x, options=fine)
        # from the open ends at x = 0, where the faces in the corner are widest
        p.camera_position = [(-2.6, 4.2, 3.0), (2.1, 1.0, 0.1), (0.0, 0.0, 1.0)]
        p.reset_camera()
        p.camera.zoom(1.25)
        rd.save(p, out / name)

    s = r["s"]
    pair("ps_tapered.png", s, r["f"])
    x = r["stopped"]
    pair("ps_stopped.png", x, brep.fillet_faces(m, x, [wall(m, x)], [floor(m, x)], 0.3))
    x = r["middle"]
    pair("ps_middle.png", x, brep.fillet_faces(m, x, [wall(m, x)], [floor(m, x)], 0.3))
    pair("ps_law.png", s, r["grown"])

    # the end of the U in section, x = 0: the face C wide in the corner, the arcs of 0.2 (refused),
    # of the limit C / (2 - sqrt 2) (tangent to the face) and of 0.3; left the corner, right the
    # window framed on the left, enlarged: the arc of 0.2 cuts the face by 0.002 only
    limit = C / (2.0 - math.sqrt(2.0))
    centre = 0.064                      # on the diagonal of the corner, near the face
    window = 0.045                      # half the height of the enlarged window
    p = pv.Plotter(off_screen=True, window_size=rd.SIZE, shape=(1, 2), border=False)
    p.set_background("white")
    for focal, scale, framed in ((0.2, 0.3, True), (centre, window, False)):
        col = 0 if framed else 1
        p.subplot(0, col)
        p.add_mesh(pv.Line((0.0, -Y, 0.42), (0.0, -Y, 0.0)), color="#222222", line_width=4)
        p.add_mesh(pv.Line((0.0, -Y, 0.0), (0.0, -Y + 0.42, 0.0)), color="#222222", line_width=4)
        p.add_mesh(pv.Line((0.0, -Y, C), (0.0, -Y + C, 0.0)), color="#888888", line_width=4)
        for k, radius in enumerate((0.2, limit, 0.3)):
            t = np.linspace(math.pi, 1.5 * math.pi, 2001)
            y, z = -Y + radius + radius * np.cos(t), radius + radius * np.sin(t)
            p.add_mesh(pv.lines_from_points(np.c_[np.zeros_like(t), y, z]), color=rd.PALETTE[k],
                       line_width=5)
        # the enlarged window, 3 wide for 4 high as the right half of the picture, framed on both
        h, w = (window, 0.75 * window) if framed else (0.997 * window, 0.995 * 0.75 * window)
        corners = ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1))
        edge = np.array([(0.0, -Y + centre + a * w, centre + b * h) for a, b in corners])
        p.add_mesh(pv.lines_from_points(edge), color="#555555", line_width=2)
        p.enable_parallel_projection()
        p.camera.position = (-5.0, -Y + focal, focal)
        p.camera.focal_point = (0.0, -Y + focal, focal)
        p.camera.up = (0.0, 0.0, 1.0)
        p.camera.parallel_scale = scale
    rd.save(p, out / "ps_section.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the section")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
