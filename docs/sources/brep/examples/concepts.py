"""The concepts of the native BREP of gbs: the examples of the pages
`docs/sources/brep/concepts/*.md` (data model, orientation, pcurves, tolerances, invariants and
errors).

    python concepts.py            # runs the examples and checks their results
    python concepts.py --render   # also renders the figures of the pages

Each page has its function (`data_model`, `orientation`, `pcurves`, `tolerances`, `errors`); the
regions between the markers `# [name]` and `# [/name]` are shown in the pages, `verify()` checks
every result the pages state.
"""
from __future__ import annotations

import argparse
import copy
import math
import pathlib
import sys

import pygbs.gbs as gbs

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from getting_started import corner_edges, cylinder, plate  # noqa: E402

brep = gbs.brep
T = brep.ShapeType
O = brep.Orientation
I = brep.Issue

STEP_FILES = pathlib.Path(__file__).resolve().parents[4] / "tests" / "in" / "step"


def box(m, corner, size):
    """The box of corner `corner` and sides `size`: a rectangle of the
    plane z = corner[2], extruded along z."""
    x, y, z = corner
    a, b, c = size
    points = [[x, y, z], [x + a, y, z], [x + a, y + b, z], [x, y + b, z]]
    vertices = [brep.make_vertex(m, p) for p in points]
    edges = [brep.make_edge(m, vertices[i], vertices[(i + 1) % 4])
             for i in range(4)]
    plane = gbs.Plane([[x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-1.0, a + 1.0, -1.0, b + 1.0])
    face = brep.make_face(m, plane, brep.make_wire(m, edges))
    sweep = brep.make_prism(m, face, [0.0, 0.0, c])
    return brep.explore_solids(m, sweep.shape)[0]


def loop(m, points):
    """A closed wire of straight edges through `points`, in their order."""
    vertices = [brep.make_vertex(m, p) for p in points]
    n = len(vertices)
    return brep.make_wire(m, [brep.make_edge(m, vertices[i],
                                             vertices[(i + 1) % n])
                              for i in range(n)])


def circle(m, centre, radius):
    """A closed wire of one edge: the circle of axis z, counter-clockwise
    seen from +z."""
    curve = gbs.EllipseCurve(radius, radius,
                             [centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                             0.0, 2.0 * math.pi)
    v = brep.make_vertex(m, list(curve.value(0.0)))
    edge = brep.make_edge(m, curve, 0.0, 2.0 * math.pi, v, v)
    return brep.make_wire(m, [edge])


def holed_face(m):
    """A rectangle of the plane z = 0 with a round hole and a triangular
    one; the wires are given in the wrong senses."""
    plane = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                      [-1.0, 5.0, -1.0, 4.0])
    # clockwise seen from +z
    outer = loop(m, [[0.0, 0.0, 0.0], [0.0, 3.0, 0.0],
                     [4.0, 3.0, 0.0], [4.0, 0.0, 0.0]])
    # counter-clockwise seen from +z
    round_hole = circle(m, [1.2, 1.5, 0.0], 0.6)
    triangle = loop(m, [[2.4, 0.8, 0.0], [3.4, 0.8, 0.0], [2.9, 2.2, 0.0]])
    return plane, outer, [round_hole, triangle]


def natural_surfaces():
    """A cylinder, a sphere and a cone with its apex, side by side."""
    frame = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
    at = lambda y: [[0.0, y, 0.0], frame[1], frame[2]]  # noqa: E731
    return {
        "cylinder": gbs.CylindricalSurface(1.0, at(0.0),
                                           [0.0, 2.0 * math.pi, -1.0, 1.0]),
        "sphere": gbs.SphericalSurface(1.0, at(3.2)),
        # the apex at v = -sqrt(3), where the radius 1 + v tan(30°) is 0
        "cone": gbs.ConicalSurface(1.0, math.pi / 6.0, at(6.6),
                                   [0.0, 2.0 * math.pi, -math.sqrt(3.0), 0.4]),
    }


def seams_and_poles(m, face):
    """The seam edges of a face (used twice by its outer wire) and its
    degenerate edges."""
    coedges = m.wire(m.face(face).wires[0]).coedges
    used = [ce.edge for ce in coedges]
    seams = {e for e in used if used.count(e) == 2}
    poles = {e for e in used if m.edge(e).degenerate}
    return seams, poles


def oblique_patch(m, options=None):
    """A patch of the cylinder of radius 1 bounded by two arcs of ellipses
    (its sections by the planes z = 1 + x/2 and z = 2 + x/2) and two
    segments; returns the face and its four edges."""
    surface = gbs.CylindricalSurface(1.0, box=[0.0, 2.0 * math.pi, 0.0, 3.0])
    n = math.hypot(0.5, 1.0)

    def ellipse(z):
        frame = [[0.0, 0.0, z], [-0.5 / n, 0.0, 1.0 / n],
                 [1.0 / n, 0.0, 0.5 / n]]
        return gbs.EllipseCurve(n, 1.0, frame, 0.0, 2.0 * math.pi)

    a0, a1 = 0.5, 2.5
    low, high = ellipse(1.0), ellipse(2.0)
    corners = (low.value(a0), low.value(a1), high.value(a1), high.value(a0))
    v = [brep.make_vertex(m, list(p)) for p in corners]
    edges = [brep.make_edge(m, low, a0, a1, v[0], v[1]),
             brep.make_edge(m, v[1], v[2]),
             brep.make_edge(m, high, a0, a1, v[3], v[2]),
             brep.make_edge(m, v[3], v[0])]
    wire = brep.make_wire(m, edges)
    face = brep.make_face(m, surface, wire, [],
                          options or brep.MakeFaceOptions())
    return face, edges


def band(m, a0, a1):
    """A closed wire on the cylinder of radius 1 and axis z: two arcs of
    circles at z = 0.5 and z = 1.5, from the angle a0 to a1, and two
    vertical segments."""
    def arc(z):
        frame = [[0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]
        return gbs.EllipseCurve(1.0, 1.0, frame, -math.pi, math.pi)

    low, high = arc(0.5), arc(1.5)
    v = [brep.make_vertex(m, list(c.value(t))) for c, t in ((low, a0), (low, a1), (high, a1), (high, a0))]
    return brep.make_wire(m, [brep.make_edge(m, low, a0, a1, v[0], v[1]), brep.make_edge(m, v[1], v[2]),
                              brep.make_edge(m, high, a0, a1, v[3], v[2]), brep.make_edge(m, v[3], v[0])])


def deviation(m, face, coedge, n=101):
    """Largest distance between the edge of `coedge` and the image of its
    pcurve on the surface of `face`, on n parameters."""
    surface = m.face(face).surface
    edge = m.edge(coedge.edge)
    worst = 0.0
    for k in range(n):
        t = edge.u1 + (edge.u2 - edge.u1) * k / (n - 1)
        u, v = coedge.pcurve.value(t)
        p = edge.curve.value(t) if edge.curve else m.vertex(edge.v1).pnt
        worst = max(worst, math.dist(surface.value(u, v), p))
    return worst


def counts(m):
    """The numbers of live entities of each type."""
    return [m.count(t) for t in T.__members__.values()]


def compose(a, b):
    """Composition of two senses (Reversed with Reversed gives Forward)."""
    return O.Forward if a == b else O.Reversed


# ---------------------------------------------------------------------------
# data_model.md
# ---------------------------------------------------------------------------


def data_model():
    """The examples of the page on the data model."""
    # [walk]
    m = brep.Model()
    s = box(m, [0.0, 0.0, 0.0], [3.0, 2.0, 1.0])
    solid = m.solid(s)           # Solid(outer=ShellId(0), voids=[])
    shell = m.shell(solid.outer)
    use = shell.faces[0]         # FaceUse(face=FaceId(1), orient=Forward)
    face = m.face(use.face)      # its surface and its wires
    wire = m.wire(face.wires[0])           # the outer wire of the face
    coedge = wire.coedges[0]               # a use of an edge, with a pcurve
    edge = m.edge(coedge.edge)
    vertex = m.vertex(edge.v1)
    print(edge.u1, edge.u2, vertex.pnt)    # 0.0 3.0 [0.0, 0.0, 0.0]
    # [/walk]

    # [sharing]
    print(len(brep.explore_vertices(m, s)),
          len(brep.explore_edges(m, s)),
          len(brep.explore_faces(m, s)))        # 8 12 6
    index = brep.TopologyIndex(m, s)
    print(index.faces_of(coedge.edge))     # [FaceId(1), FaceId(5)]
    print(index.coedges_of(coedge.edge))   # [(WireId(1), 0), (WireId(5), 0)]
    print(m.count(T.Vertex), m.count(T.Face))   # 12 7: the profile too
    # [/sharing]

    # [copies]
    v = m.vertex(edge.v1)         # a copy
    v.tol = 1e-5
    print(m.vertex(edge.v1).tol)  # 1e-06: the model is unchanged
    m.set_vertex(edge.v1, v)      # written back
    print(m.vertex(edge.v1).tol)  # 1e-05
    # [/copies]

    # [erase]
    print(m.count(T.Edge), m.ids(T.Edge)[-1])   # 16 EdgeId(19)
    dead = [k for k in range(20) if not m.alive(brep.EdgeId(k))]
    print(dead)               # [9, 13, 17, 18]: merged by make_prism
    other = brep.Model()
    a = brep.make_vertex(other, [0.0, 0.0, 0.0])
    b = brep.make_vertex(other, [1.0, 0.0, 0.0])
    c = brep.make_vertex(other, [2.0, 0.0, 0.0])
    e = brep.make_edge(other, b, c)
    other.erase(a)
    print(other.alive(a), other.count(T.Vertex))  # False 2
    remap = other.compact()       # renumbers: a was 0, b becomes 0
    print(remap.map(a), remap.map(b))  # VertexId(invalid) VertexId(0)
    print(other.edge(remap.map(e)).v1)  # VertexId(0)
    print(other.vertex(a).pnt)    # [1.0, 0.0, 0.0]: the stale id a names b
    # [/erase]

    # [append]
    added = m.append(other)       # copies the live entities of other
    moved = added.map(remap.map(e))     # the id of the edge e in m
    print(m.alive(moved), m.count(T.Vertex))   # True 14
    twin = copy.copy(m)           # another model; the geometry is shared
    # [/append]

    # [equal]
    same = brep.equal(twin, m)
    print(same, brep.first_difference(twin, m))  # True None
    third = copy.copy(m)
    third.erase(moved)
    difference = brep.first_difference(third, m)
    print(difference)                     # edge 28: alive on one side only
    # [/equal]

    # [attributes]
    m.set_name(s, "block")
    m.set_external_id(s, 1042)    # e.g. the #id of a STEP entity
    print(m.name(s), m.external_id(s))  # block 1042
    m.set_external_id(s, None)    # removed
    m.unit_scale = 25.4           # one unit is one inch: nothing is scaled
    # [/attributes]

    # [instances]
    part = brep.new_part(m)       # a key, unique in the model
    place = brep.Placement.frame([10.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                                 [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    brep.set_instance(m, s, brep.InstanceOf(part, place))
    print(brep.instance(m, s).part == part)  # True
    # [/instances]

    return dict(m=m, s=s, solid=solid, shell=shell, use=use, face=face, wire=wire, coedge=coedge, edge=edge,
                vertex=vertex, index=index, other=other, a=a, b=b, c=c, e=e, remap=remap, added=added, moved=moved, twin=twin,
                third_difference=difference, same=same,
                part=part, place=place)


# ---------------------------------------------------------------------------
# orientation.md
# ---------------------------------------------------------------------------


def orientation():
    """The examples of the page on orientation."""
    m = brep.Model()

    # [wire]
    p = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    v = [brep.make_vertex(m, x) for x in p]
    e01 = brep.make_edge(m, v[0], v[1])
    e21 = brep.make_edge(m, v[2], v[1])   # from v2 to v1
    e23 = brep.make_edge(m, v[2], v[3])
    e03 = brep.make_edge(m, v[0], v[3])
    w = brep.make_wire(m, [e23, e01, e21, e03])   # any order, any sense
    for ce in m.wire(w).coedges:
        print(ce.edge.index, ce.orient.name)
    # 2 Forward / 3 Reversed / 0 Forward / 1 Reversed
    # [/wire]
    square = w

    # [face]
    plane, outer, holes = holed_face(m)
    use = brep.make_face_use(m, plane, outer, holes)
    print(use.orient)           # Orientation.Reversed: outer was turned
    face = m.face(use.face)
    for wire in face.wires:     # signed areas in (u, v)
        print(round(brep.uv_signed_area(m, wire), 3))
    # 12.0 (outer), -1.098 (round hole), -0.7 (triangle)
    # [/face]

    # [shell]
    s = box(m, [0.0, 0.0, 0.0], [3.0, 2.0, 1.0])
    shell = m.solid(s).outer
    senses = {}                 # edge -> effective senses of its uses
    for fu in m.shell(shell).faces:
        for wid in m.face(fu.face).wires:
            for ce in m.wire(wid).coedges:
                sense = compose(ce.orient, fu.orient)
                senses.setdefault(ce.edge, []).append(sense)
    print(all(len(x) == 2 and x[0] != x[1] for x in senses.values()))
    print(brep.signed_volume(m, shell))   # 6.0: turned outwards
    # [/shell]

    # [cavity]
    inner = box(m, [1.0, 0.5, 0.25], [1.0, 1.0, 0.5])
    hollow = brep.cut(m, s, inner).solids[0]
    so = m.solid(hollow)
    print(brep.signed_volume(m, so.outer))     # 6.0
    print(brep.signed_volume(m, so.voids[0]))  # -0.5: turned inwards
    # [/cavity]

    # [flip]
    flipped = m.shell(shell)
    flipped.faces = [brep.FaceUse(u.face, brep.reverse(u.orient))
                     for u in flipped.faces]
    m.set_shell(shell, flipped)            # every face turned over
    print(brep.check(m, s).entries)        # [solid not outward on #0]
    print(brep.signed_volume(m, shell))    # -6.0
    turned = brep.make_solid(m, shell)     # turns the shell outwards
    print(brep.signed_volume(m, m.solid(turned).outer))  # 6.0
    # [/flip]

    return dict(m=m, square=square, plane=plane, use=use, face=face, s=s, shell=shell, senses=senses, hollow=hollow,
                turned=turned)


# ---------------------------------------------------------------------------
# pcurves.md
# ---------------------------------------------------------------------------


def pcurves():
    """The examples of the page on pcurves."""
    m = brep.Model()

    # [natural]
    surfaces = natural_surfaces()
    faces = {name: brep.make_face(m, srf) for name, srf in surfaces.items()}
    for name, f in faces.items():
        seams, poles = seams_and_poles(m, f)
        print(name, len(brep.explore_vertices(m, f)),
              len(brep.explore_edges(m, f)), len(seams), len(poles))
    # cylinder 2 3 1 0 / sphere 2 3 1 2 / cone 2 3 1 1
    # [/natural]

    # [seam]
    f = faces["cylinder"]
    for ce in m.wire(m.face(f).wires[0]).coedges:
        e = m.edge(ce.edge)
        print(ce.edge.index, ce.orient.name,
              ce.pcurve.value(e.u1), ce.pcurve.value(e.u2))
    # 0 Forward [0.0, -1.0] [6.283..., -1.0]     (v = -1)
    # 1 Forward [6.283..., -1.0] [6.283..., 1.0] (the seam, u = 2 pi)
    # 2 Reversed [0.0, 1.0] [6.283..., 1.0]      (v = 1)
    # 1 Reversed [0.0, -1.0] [0.0, 1.0]          (the seam, u = 0)
    # [/seam]

    # [closure]
    for name, srf in surfaces.items():
        c = brep.surface_closure(srf, 1e-6)
        print(name, c.closed_u, c.closed_v, c.degenerate_v1, c.degenerate_v2)
    # cylinder True False False False
    # sphere True False True True
    # cone True False True False
    # [/closure]

    # [projected]
    face, edges = oblique_patch(m)
    print([m.edge(e).tol for e in edges])
    # [2.79e-06, 1e-06, 2.79e-06, 1e-06]: the arcs of ellipses
    tight = brep.MakeFaceOptions()
    tight.pcurve_tol = 1e-6       # default: 1e-5
    face2, edges2 = oblique_patch(m, tight)
    print([m.edge(e).tol for e in edges2])     # [1e-06, ...]
    # [/projected]

    # [crosses_seam]
    surface = gbs.CylindricalSurface(1.0, box=[0.0, 2.0 * math.pi, 0.0, 2.0])
    wire = band(m, -0.5, 0.5)     # from the angle -0.5 to 0.5: across u = 0
    try:
        brep.make_face(m, surface, wire)
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.crosses_seam
        # [/crosses_seam]
        crossing = error

    return dict(m=m, surfaces=surfaces, faces=faces, face=face, edges=edges, face2=face2, edges2=edges2,
                crossing=crossing)


# ---------------------------------------------------------------------------
# tolerances.md
# ---------------------------------------------------------------------------


def square(m, x0, x1):
    """The square [x0, x1] x [0, 1] of the plane z = 0."""
    return brep.make_face(m, gbs.Plane(box=[-1.0, 3.0, -1.0, 2.0]),
                          loop(m, [[x0, 0.0, 0.0], [x1, 0.0, 0.0],
                                   [x1, 1.0, 0.0], [x0, 1.0, 0.0]]))


def tolerances():
    """The examples of the page on tolerances."""
    # [defaults]
    m = brep.Model()
    v = brep.make_vertex(m, [0.0, 0.0, 0.0])
    print(m.vertex(v).tol)                 # 1e-06
    options = brep.MakeFaceOptions()
    print(options.tol, options.pcurve_tol)  # 1e-06 1e-05
    # [/defaults]

    # [sew]
    gap = 3e-5
    a = square(m, 0.0, 1.0)
    b = square(m, 1.0 + gap, 2.0)          # 3e-5 to the right of a
    report = brep.sew(m, [a, b], tol=1e-4)
    print(report.merged)                   # [(EdgeId(1), EdgeId(7))]
    kept = m.edge(report.merged[0][0])
    print(kept.tol, m.vertex(kept.v1).tol)  # 3.0e-05 3.0e-05
    print(brep.check(m, report.shells[0]).ok())  # True
    # [/sew]

    # [confusion]
    for tol, dz in ((1e-6, 9e-6), (1e-6, 1.1e-5), (1e-5, 5e-5)):
        m2 = brep.Model()
        base = box(m2, [0.0, 0.0, 0.0], [2.0, 2.0, 1.0])
        top = box(m2, [0.5, 0.5, 1.0 + dz], [1.0, 1.0, 1.0])  # dz above
        result = brep.fuse(m2, base, top, tol=tol)
        widest = max(m2.edge(e).tol
                     for e in brep.explore_edges(m2, result.shape))
        print(tol, dz, len(result.solids), widest)
    # 1e-06 9e-06 1 9.0e-06: within 10 tol, one solid
    # 1e-06 1.1e-05 2 1e-06: beyond, two solids
    # 1e-05 5e-05 1 5.0e-05: the radius follows tol
    # [/confusion]
    confusion = [(1e-6, 9e-6), (1e-6, 1.1e-5), (1e-5, 5e-5)]

    # [step]
    m3 = brep.Model()
    root, read = brep.read_step(m3, str(STEP_FILES / "plate_inch.stp"))
    print(read.length_unit, read.length_factor)  # INCH 25.4
    print(read.file_tolerance)                   # 2.54e-06 (mm)
    print({m3.edge(e).tol for e in brep.explore_edges(m3, root)})
    # {2.54e-06}: the uncertainty of the file
    # [/step]

    return dict(m=m, v=v, options=options, report=report, kept=kept, gap=gap, confusion=confusion, m3=m3,
                root=root, read=read)


# ---------------------------------------------------------------------------
# invariants_and_errors.md
# ---------------------------------------------------------------------------


def errors():
    """The examples of the page on invariants and errors."""
    # [broken]
    m = brep.Model()
    s = box(m, [0.0, 0.0, 0.0], [3.0, 2.0, 1.0])
    v = brep.explore_vertices(m, s)[0]
    moved = m.vertex(v)
    moved.pnt = [moved.pnt[0] + 1e-3, moved.pnt[1], moved.pnt[2]]
    m.set_vertex(v, moved)           # a vertex off its three edges
    e = brep.explore_edges(m, s)[5]
    wide = m.edge(e)
    wide.tol = 1e-4                  # wider than its vertices
    m.set_edge(e, wide)
    shell = m.shell(m.solid(s).outer)
    uses = list(shell.faces)
    uses[2] = brep.FaceUse(uses[2].face, brep.reverse(uses[2].orient))
    shell.faces = uses               # one face turned over
    m.set_shell(m.solid(s).outer, shell)
    report = brep.check(m, s)
    for entry in report.entries:
        print(entry)
    # [/broken]

    # [failure]
    m2 = brep.Model()
    drilled = brep.cut(m2, plate(m2, 4.0, 3.0, 0.5),
                       cylinder(m2, [2.0, 1.5, -0.5], 0.6, 1.5)).solids[0]
    edges = corner_edges(m2, drilled, 4.0, 3.0)
    before = counts(m2)
    try:
        brep.fillet(m2, drilled, edges, 1.6)   # too large
    except brep.BRepError as error:
        print(error.code)       # BuildErrc.non_generic_configuration
        print(error.shapes)     # (EdgeId(42), EdgeId(41)): edges of the plate
        print([m2.alive(x) for x in error.shapes])  # [True, True]
        fillet_error = error
    print(counts(m2) == before)  # True: the model as it was
    # [/failure]

    # [no_code]
    try:
        m2.unit_scale = 0.0
    except brep.BRepError as error:
        print(error.code, error)   # None brep: unit scale must be ...
        # [/no_code]
        unit_error = error

    # [section]
    before = counts(m2)
    cut_plane = gbs.Plane([[0.0, 0.0, 0.25], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                          [-1.0, 5.0, -1.0, 4.0])
    result = brep.section(m2, drilled, cut_plane)
    print(len(result.edges), len(result.wires))   # 5 2
    print([n - k for n, k in zip(counts(m2), before)])
    # [5, 5, 2, 0, 0, 0, 1]: vertices, edges, wires, ..., compounds added
    # [/section]

    return dict(m=m, s=s, v=v, e=e, report=report, m2=m2, drilled=drilled, edges=edges, fillet_error=fillet_error,
                unit_error=unit_error, section=result, section_before=before)


# ---------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------


def verify():
    """Runs the examples of the five pages and checks every result they state."""
    # ---- data model
    r = data_model()
    m, s = r["m"], r["s"]
    assert r["solid"].outer == brep.ShellId(0) and list(r["solid"].voids) == []
    assert r["use"].face == brep.FaceId(1) and r["use"].orient == O.Forward
    assert len(r["wire"].coedges) == 4 and r["wire"].closed
    assert (r["edge"].u1, r["edge"].u2) == (0.0, 3.0) and r["vertex"].pnt == [0.0, 0.0, 0.0]
    assert r["vertex"].tol == 1e-6 and m.vertex(r["edge"].v2).pnt == [3.0, 0.0, 0.0]
    assert isinstance(r["coedge"].pcurve, gbs.BSCurve2d)
    assert [len(f(m, s)) for f in (brep.explore_vertices, brep.explore_edges, brep.explore_faces)] == [8, 12, 6]
    assert r["index"].faces_of(r["coedge"].edge) == [brep.FaceId(1), brep.FaceId(5)]
    assert r["index"].coedges_of(r["coedge"].edge) == [(brep.WireId(1), 0), (brep.WireId(5), 0)]
    # the two uses of the shared edge run in opposite senses once their faces are applied
    uses = {u.face: u.orient for u in r["shell"].faces}
    senses = [compose(m.wire(w).coedges[k].orient, uses[r["index"].face_of(w)])
              for w, k in r["index"].coedges_of(r["coedge"].edge)]
    assert senses[0] != senses[1]
    assert m.vertex(r["edge"].v1).tol == 1e-5
    other = r["other"]
    # after compact, the stale id a (VertexId(0)) names b, and c (VertexId(2)) names nothing
    assert other.alive(r["a"]) and other.vertex(r["a"]).pnt == [1.0, 0.0, 0.0] and other.count(T.Vertex) == 2
    assert not r["remap"].map(r["a"]).valid() and r["remap"].map(r["b"]) == brep.VertexId(0)
    assert other.edge(r["remap"].map(r["e"])).v1 == brep.VertexId(0)
    assert m.alive(r["moved"]) and m.count(T.Vertex) == 14
    assert [k for k in range(20) if not m.alive(brep.EdgeId(k))] == [9, 13, 17, 18]
    # a stale id names another entity after compact: c was VertexId(2), its index now names nothing
    assert not other.alive(r["c"])
    # equality: a copy is equal, the first difference described
    assert r["same"]          # (m has changed since: its unit, its names)
    assert r["third_difference"] == f"edge {int(r['moved'])}: alive on one side only" == "edge 28: alive on one side only"
    # the twin is another model: changing it leaves m as it was
    twin = r["twin"]
    twin.erase(s)
    assert m.alive(s) and not twin.alive(s)
    assert m.name(s) == "block" and m.external_id(s) is None and m.unit_scale == 25.4
    assert brep.instance(m, s).part == r["part"] and brep.instance(m, s).place.t == [10.0, 0.0, 0.0]
    try:  # a key that new_part did not give
        brep.set_instance(m, s, brep.InstanceOf(r["part"] + 5, r["place"]))
        assert False
    except brep.BRepError as error:
        assert error.code is None
    try:  # dead id
        m.vertex(brep.VertexId(10_000))
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_id and list(error.shapes) == [brep.VertexId(10_000)]
        assert str(error) == "brep: invalid id: invalid vertex id 10000"
    try:  # the attributes too
        m.name(brep.VertexId(10_000))
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.invalid_id
    try:  # an edge that is not degenerate needs a curve
        e = m.edge(r["coedge"].edge)
        e.curve = None
        m.set_edge(r["coedge"].edge, e)
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.null_curve
    try:  # two units
        brep.Model().append(m)
        assert False
    except brep.BRepError as error:
        assert error.code is None and "different units" in str(error)
    # ids: invalid by default, hashable, typed
    assert not brep.VertexId().valid() and brep.VertexId(3) != brep.EdgeId(3)
    assert int(brep.EdgeId(3)) == 3 and brep.shape_type(brep.EdgeId(3)) == T.Edge
    import pickle
    assert pickle.loads(pickle.dumps(brep.FaceId(7))) == brep.FaceId(7) and len({brep.FaceId(7), brep.FaceId(7)}) == 1
    # the twin shares the geometry; append keeps names and shifts part keys
    f = r["use"].face
    assert twin.face(f).surface_id == m.face(f).surface_id != 0
    src = brep.Model()
    src.unit_scale = 25.4
    x = brep.make_vertex(src, [5.0, 5.0, 5.0])
    src.set_name(x, "far")
    brep.set_instance(src, x, brep.InstanceOf(brep.new_part(src), brep.Placement()))
    moved = m.append(src).map(x)
    assert m.name(moved) == "far" and brep.instance(m, moved).part == r["part"] + 1
    # erase does not cascade: the wires of an erased face stay
    wires = m.face(f).wires
    m.erase(f)
    assert all(m.alive(w) for w in wires)
    assert brep.check(m, s).has(I.dead_reference, m.solid(s).outer)
    # the pieces of a split face share its surface (surface_id)
    m10 = brep.Model()
    p10 = plate(m10, 4.0, 3.0, 0.5)
    brep.split(m10, p10, gbs.Plane([[2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [-1.0, 4.0, -1.0, 2.0]))
    ids = [m10.face(x).surface_id for x in brep.explore_faces(m10, p10)]
    assert len(ids) == 10 and len(set(ids)) == 6  # four faces cut in two

    # ---- orientation
    r = orientation()
    m = r["m"]
    assert [(ce.edge.index, ce.orient.name) for ce in m.wire(r["square"]).coedges] == [
        (2, "Forward"), (3, "Reversed"), (0, "Forward"), (1, "Reversed")]
    assert r["use"].orient == O.Reversed
    areas = [brep.uv_signed_area(m, w) for w in r["face"].wires]
    assert math.isclose(areas[0], 12.0) and areas[1] < 0 and areas[2] < 0
    assert round(areas[1], 3) == -1.098 and round(areas[2], 3) == -0.7
    assert abs(areas[1] + math.pi * 0.36) / (math.pi * 0.36) < 0.035  # the polygon of 16 points per co-edge
    assert brep.check(m, r["use"].face).ok()
    assert all(len(x) == 2 and x[0] != x[1] for x in r["senses"].values()) and len(r["senses"]) == 12
    so = m.solid(r["hollow"])
    assert math.isclose(brep.signed_volume(m, so.outer), 6.0) and math.isclose(brep.signed_volume(m, so.voids[0]), -0.5)
    assert brep.check(m, r["hollow"]).ok()
    assert math.isclose(brep.signed_volume(m, m.solid(r["turned"]).outer), 6.0)
    assert brep.check(m, r["turned"]).ok()
    # the bottom of the box (its profile, of normal +z) is used Reversed, the five other faces Forward
    m9 = brep.Model()
    s9 = box(m9, [0.0, 0.0, 0.0], [3.0, 2.0, 1.0])
    for fu in m9.shell(m9.solid(s9).outer).faces:
        srf = m9.face(fu.face).surface
        p9 = srf.value(*brep.interior_point(m9, fu.face))
        assert (fu.orient == O.Reversed) == (abs(p9[2]) < 1e-12)
    # a plane turned down: the same wire gives a reversed use
    m2 = brep.Model()
    down = gbs.Plane([[0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]], [-1.0, 5.0, -4.0, 1.0])
    use = brep.make_face_use(m2, down, loop(m2, [[0, 0, 0], [4, 0, 0], [4, 3, 0], [0, 3, 0]]))
    assert use.orient == O.Reversed
    # one face turned over: its four edges are reported
    m3 = brep.Model()
    s3 = box(m3, [0.0, 0.0, 0.0], [3.0, 2.0, 1.0])
    sh = m3.shell(m3.solid(s3).outer)
    uses = list(sh.faces)
    uses[2] = brep.FaceUse(uses[2].face, brep.reverse(uses[2].orient))
    sh.faces = uses
    m3.set_shell(m3.solid(s3).outer, sh)
    rep = brep.check(m3, s3)
    assert rep.count(I.shell_not_orientable) == 4 and not brep.is_orientable(m3, m3.solid(s3).outer)

    # ---- pcurves
    r = pcurves()
    m = r["m"]
    expected = {"cylinder": (2, 3, 1, 0), "sphere": (2, 3, 1, 2), "cone": (2, 3, 1, 1)}
    for name, f in r["faces"].items():
        seams, poles = seams_and_poles(m, f)
        assert (len(brep.explore_vertices(m, f)), len(brep.explore_edges(m, f)), len(seams), len(poles)) == expected[name]
        assert m.face(f).natural_bounds and brep.check(m, f).ok()
        for e in poles:
            ed = m.edge(e)
            assert ed.curve is None and ed.v1 == ed.v2
        for ce in m.wire(m.face(f).wires[0]).coedges:
            e = m.edge(ce.edge)
            # same parameter as the edge, exact (CurveOnSurface on the face's surface)
            assert ce.pcurve.bounds() == [e.u1, e.u2]
            assert isinstance(ce.pcurve, gbs.BSCurve2d) and ce.pcurve.degree() == 1
            assert e.degenerate or isinstance(e.curve, gbs.CurveOnSurface3d)
            assert e.tol == 1e-6
            if not e.degenerate:
                assert deviation(m, f, ce) < 1e-12
    # plane and torus
    m4 = brep.Model()
    pf = brep.make_face(m4, gbs.Plane())
    assert (len(brep.explore_vertices(m4, pf)), len(brep.explore_edges(m4, pf))) == (4, 4)
    tf = brep.make_face(m4, gbs.ToroidalSurface(2.0, 0.5))
    assert (len(brep.explore_vertices(m4, tf)), len(brep.explore_edges(m4, tf))) == (1, 2)
    assert len(seams_and_poles(m4, tf)[0]) == 2
    # a cylindrical face alone is a manifold, orientable, open shell
    shc = brep.sew(m4, [brep.make_face(m4, gbs.CylindricalSurface(1.0))]).shells[0]
    assert brep.is_manifold(m4, shc) and brep.is_orientable(m4, shc) and not brep.is_closed(m4, shc)
    # a sphere alone is a closed shell: its degenerate edges are not counted as uses
    sh = brep.sew(m4, [brep.make_face(m4, gbs.SphericalSurface(1.0))]).shells[0]
    assert brep.is_closed(m4, sh)
    # the seam: Forward with u = u2, Reversed with u = u1
    cyl = r["faces"]["cylinder"]
    assert [(ce.edge.index, ce.orient.name) for ce in m.wire(m.face(cyl).wires[0]).coedges] == [
        (0, "Forward"), (1, "Forward"), (2, "Reversed"), (1, "Reversed")]
    seam = seams_and_poles(m, cyl)[0].pop()
    for ce in m.wire(m.face(cyl).wires[0]).coedges:
        if ce.edge == seam:
            e = m.edge(seam)
            u = ce.pcurve.value(e.u1)[0]
            assert math.isclose(u, 2 * math.pi) if ce.orient == O.Forward else u == 0.0
    for name, srf in r["surfaces"].items():
        c = brep.surface_closure(srf, 1e-6)
        assert (c.closed_u, c.closed_v, c.degenerate_u1, c.degenerate_u2) == (True, False, False, False)
        assert (c.degenerate_v1, c.degenerate_v2) == {"cylinder": (False, False), "sphere": (True, True),
                                                      "cone": (True, False)}[name]
    # projected pcurves: the deviation is in the tolerance of the edge, below pcurve_tol
    tols = [m.edge(e).tol for e in r["edges"]]
    assert 2.78e-6 < tols[0] < 2.80e-6 and 2.78e-6 < tols[2] < 2.80e-6 and tols[1] == tols[3] == 1e-6
    for ce in m.wire(m.face(r["face"]).wires[0]).coedges:
        assert ce.pcurve.bounds() == [m.edge(ce.edge).u1, m.edge(ce.edge).u2]
        # the recorded deviation is an estimate: 4001 samples find 0.02 % more on the arcs
        dev, tol = deviation(m, r["face"], ce, 4001), m.edge(ce.edge).tol
        assert dev <= tol * 1.0003
        # the 9 parameters of check are nodes of the interpolation, where the pcurve is exact
        assert deviation(m, r["face"], ce, 9) < 1e-12
    for e in r["edges"]:
        ed = m.edge(e)
        assert m.vertex(ed.v1).tol >= ed.tol and m.vertex(ed.v2).tol >= ed.tol
    assert all(m.edge(e).tol == 1e-6 for e in r["edges2"])
    assert brep.check(m, r["face"]).ok() and brep.check(m, r["face2"]).ok()
    assert r["crossing"].code == brep.BuildErrc.crosses_seam
    # planar faces: exact pcurves for the B-spline segments, a projected one for the circle
    m5 = brep.Model()
    plane, outer, holes = holed_face(m5)
    f5 = brep.make_face(m5, plane, outer, holes)
    for w in m5.face(f5).wires:
        for ce in m5.wire(w).coedges:
            e = m5.edge(ce.edge)
            if isinstance(e.curve, gbs.BSCurve3d):
                assert deviation(m5, f5, ce) < 1e-12 and e.tol == 1e-6
            else:
                assert isinstance(e.curve, gbs.EllipseCurve) and 1.5e-6 < e.tol < 1.6e-6
                assert 1.5e-6 < deviation(m5, f5, ce, 401) <= e.tol

    # ---- tolerances
    r = tolerances()
    m = r["m"]
    assert m.vertex(r["v"]).tol == 1e-6 and (r["options"].tol, r["options"].pcurve_tol) == (1e-6, 1e-5)
    assert r["report"].merged == [(brep.EdgeId(1), brep.EdgeId(7))] and len(r["report"].shells) == 1
    assert math.isclose(r["kept"].tol, r["gap"], rel_tol=1e-6)
    assert m.vertex(r["kept"].v1).tol >= r["kept"].tol and m.vertex(r["kept"].v2).tol >= r["kept"].tol
    for (tol, gap), solids in zip(r["confusion"], (1, 2, 1)):
        m2 = brep.Model()
        base = box(m2, [0.0, 0.0, 0.0], [2.0, 2.0, 1.0])
        top = box(m2, [0.5, 0.5, 1.0 + gap], [1.0, 1.0, 1.0])
        res = brep.fuse(m2, base, top, tol=tol)
        widest = max(m2.edge(e).tol for e in brep.explore_edges(m2, res.shape))
        assert len(res.solids) == solids and brep.check(m2, res.shape).ok()
        assert math.isclose(widest, gap, rel_tol=1e-6) if solids == 1 else widest == 1e-6
    read, m3, root = r["read"], r["m3"], r["root"]
    assert read.length_unit == "INCH" and read.length_factor == 25.4 and math.isclose(read.file_tolerance, 2.54e-6)
    assert m3.unit_scale == 1.0 and read.check.ok()
    for get, ids in ((m3.vertex, brep.explore_vertices), (m3.edge, brep.explore_edges), (m3.face, brep.explore_faces)):
        assert all(math.isclose(get(x).tol, 2.54e-6) for x in ids(m3, root))
    # the order vertex >= edge >= face over the part of the first chapter
    m6 = brep.Model()
    drilled = brep.cut(m6, plate(m6, 4.0, 3.0, 0.5), cylinder(m6, [2.0, 1.5, -0.5], 0.6, 1.5)).solids[0]
    part = brep.fillet(m6, drilled, corner_edges(m6, drilled, 4.0, 3.0), 0.4)
    for e in brep.explore_edges(m6, part):
        ed = m6.edge(e)
        assert m6.vertex(ed.v1).tol >= ed.tol and m6.vertex(ed.v2).tol >= ed.tol
    for f in brep.explore_faces(m6, part):
        for w in m6.face(f).wires:
            assert all(m6.edge(ce.edge).tol >= m6.face(f).tol for ce in m6.wire(w).coedges)

    # ---- invariants and errors
    r = errors()
    m, rep = r["m"], r["report"]
    assert [x.issue for x in rep.entries] == [I.vertex_off_curve, I.vertex_off_curve, I.tolerance_order_violated,
                                              I.tolerance_order_violated, I.vertex_off_curve, I.shell_not_orientable,
                                              I.shell_not_orientable, I.shell_not_orientable, I.shell_not_orientable]
    # the repr names the entity by its id
    shown = [repr(x) for x in rep.entries][:3]
    assert shown == ["vertex off curve on EdgeId(4) (v1 at 0.001000)",
                     "vertex off curve on EdgeId(5) (v1 at 0.001000)",
                     "tolerance order violated on EdgeId(12) (vertex tolerance below edge tolerance)"]
    assert rep.count(I.vertex_off_curve) == 3 and rep.has(I.tolerance_order_violated, r["e"]) and not rep
    # topology only: the moved vertex is not seen
    topo = brep.check(m, r["s"], geometry=False)
    assert topo.count(I.vertex_off_curve) == 0 and topo.count(I.tolerance_order_violated) == 2
    assert topo.count(I.shell_not_orientable) == 4
    # check never raises: a dead root is reported
    m.erase(r["s"])
    dead = brep.check(m, r["s"])
    assert [(x.issue, x.detail) for x in dead.entries] == [(I.dead_reference, "root")]
    fe = r["fillet_error"]
    assert fe.code == brep.BuildErrc.non_generic_configuration and isinstance(fe, RuntimeError)
    # the shapes of the failure: edges of the model as it was, alive after the rollback, a given
    # edge and its neighbour where the blend is too wide; a tuple
    assert fe.shapes == (brep.EdgeId(42), brep.EdgeId(41)) and fe.shapes[0] in r["edges"]
    assert all(r["m2"].alive(x) for x in fe.shapes)
    assert "a blend wider than a face at an end of its edge" in str(fe)
    assert r["unit_error"].code is None and r["unit_error"].shapes == ()
    sec = r["section"]
    assert len(sec.edges) == 5 and len(sec.wires) == 2 and sec.complete
    assert [n - k for n, k in zip(counts(r["m2"]), r["section_before"])] == [5, 5, 2, 0, 0, 0, 1]
    # a builder that fails leaves the model unchanged
    m7 = brep.Model()
    e1 = brep.make_edge(m7, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    e2 = brep.make_edge(m7, [3.0, 0.0, 0.0], [4.0, 0.0, 0.0])
    before = counts(m7)
    try:
        brep.make_wire(m7, [e1, e2])
        assert False
    except brep.BRepError as error:
        assert error.code == brep.BuildErrc.disconnected and list(error.shapes) == []
    assert counts(m7) == before
    # sew and split_edge leave the model unchanged when they fail; copy_shape raises on a dead id
    f1 = square(m7, 0.0, 1.0)
    before = counts(m7)
    for call, code in ((lambda: brep.sew(m7, [f1], tol=-1.0), brep.BuildErrc.invalid_tolerance),
                       (lambda: brep.split_edge(m7, e1, 5.0), None),
                       (lambda: brep.copy_shape(m7, brep.SolidId(3), brep.Placement()), brep.BuildErrc.invalid_id)):
        try:
            call()
            assert False
        except brep.BRepError as error:
            assert code is None or error.code == code
        assert counts(m7) == before
    assert m7.name(f1) == ""
    # the codes and issues of the tables
    assert len(brep.BuildErrc.__members__) == 34 and len(brep.Issue.__members__) == 25
    assert brep.BuildErrc.cancelled.value == 33 and len(brep.RefusalReason.__members__) == 15
    # an error without a code has no reason either; the limit is NaN by default
    assert brep.BRepError.reason is None and math.isnan(brep.BRepError.limit)
    # classify: a Location, never a BuildResult; classify_face gives None for a face without inside
    m8 = brep.Model()
    d8 = brep.cut(m8, plate(m8, 4.0, 3.0, 0.5), cylinder(m8, [2.0, 1.5, -0.5], 0.6, 1.5)).solids[0]
    L = brep.Location
    assert brep.classify(m8, d8, [2.0, 1.5, 0.25]) == L.Out and brep.classify(m8, d8, [0.5, 0.5, 0.25]) == L.In


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------


def save_plot(fig, path):
    """Writes a matplotlib figure (white background), reduced to 256 colors like `_render.save`."""
    import matplotlib.pyplot as plt
    from PIL import Image

    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=100, facecolor="white")
    plt.close(fig)
    with Image.open(path) as image:
        small = image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    small.save(path, optimize=True)
    print(f"written {path} ({path.stat().st_size // 1024} kB)", flush=True)


def coedge_polyline(m, ce, n=64):
    """Points (u, v) of a co-edge in the sense of the wire."""
    e = m.edge(ce.edge)
    pts = [ce.pcurve.value(e.u1 + (e.u2 - e.u1) * k / n) for k in range(n + 1)]
    return pts[::-1] if ce.orient == O.Reversed else pts


def arrow_on(ax, pts, color, size=18):
    """An arrow in the middle of the polyline `pts`, in its sense."""
    k = len(pts) // 2
    ax.annotate("", xy=pts[k + 1], xytext=pts[k - 1],
                arrowprops=dict(arrowstyle="-|>", color=color, lw=2, mutation_scale=size))


def render_face_wires(out):
    """The holed face in (u, v): its outer wire counter-clockwise, its holes clockwise."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path

    m = brep.Model()
    plane, outer, holes = holed_face(m)
    face = m.face(brep.make_face(m, plane, outer, holes))
    fig, ax = plt.subplots(figsize=(12, 8))
    loops = [[p for ce in m.wire(w).coedges for p in coedge_polyline(m, ce)] for w in face.wires]
    verts, codes = [], []
    for pts in loops:
        verts += pts + [pts[0]]
        codes += [Path.MOVETO] + [Path.LINETO] * (len(pts) - 1) + [Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor="#dbe7f3", edgecolor="none"))
    colors = ["#1f5f99", "#d2691e", "#d2691e"]
    for w, color in zip(face.wires, colors):
        for ce in m.wire(w).coedges:
            pts = coedge_polyline(m, ce)
            ax.plot(*zip(*pts), color=color, lw=2.5)
            arrow_on(ax, pts, color)
    for w, color, (x, y) in zip(face.wires, colors, [(2.0, 3.25), (1.2, 2.3), (2.9, 2.45)]):
        area = brep.uv_signed_area(m, w)
        ax.text(x, y, f"area {area:+.2f}", color=color, ha="center", fontsize=15)
    ax.text(2.0, -0.45, "outer wire: counter-clockwise (area > 0); holes: clockwise (area < 0)",
            ha="center", fontsize=15)
    ax.set_xlim(-0.6, 4.6)
    ax.set_ylim(-0.8, 3.6)
    ax.set_aspect("equal")
    ax.set_xlabel("u", fontsize=16)
    ax.set_ylabel("v", fontsize=16)
    ax.tick_params(labelsize=13)
    ax.grid(color="#e6e6e6")
    fig.tight_layout()
    save_plot(fig, out / "cn_face_wires_uv.png")


def render_natural_pcurves(out):
    """The wires of the natural faces of a cylinder, a sphere and a cone in (u, v)."""
    import matplotlib.pyplot as plt

    m = brep.Model()
    fig, axes = plt.subplots(1, 3, figsize=(12, 8))
    for ax, (name, srf) in zip(axes, natural_surfaces().items()):
        f = brep.make_face(m, srf)
        seams, poles = seams_and_poles(m, f)
        for ce in m.wire(m.face(f).wires[0]).coedges:
            pts = coedge_polyline(m, ce)
            if ce.edge in seams:
                color, style, label = "#e8710a", "-", f"seam ({ce.orient.name})"
            elif ce.edge in poles:
                color, style, label = "#c0392b", "--", "degenerate"
            else:
                color, style, label = "#222222", "-", None
            ax.plot(*zip(*pts), color=color, lw=3, ls=style)
            arrow_on(ax, pts, color, 22)
            if label:
                (u0, v0), (u1, v1) = pts[0], pts[-1]
                vertical = abs(u1 - u0) < 1e-9
                um, vm = (u0 + u1) / 2, v0 + 0.25 * (v1 - v0) if vertical else (v0 + v1) / 2
                dx = (0.45 if um > 3 else -0.45) if vertical else 0.0
                dy = 0.0 if vertical else (0.12 if vm > 0 else -0.12)
                ax.text(um + dx, vm + dy, label, color=color, fontsize=12, rotation=90 if vertical else 0,
                        ha="center", va="center")
        u1, u2, v1, v2 = srf.bounds()
        ax.set_xlim(u1 - 0.9, u2 + 0.9)
        ax.set_ylim(v1 - 0.35, v2 + 0.35)
        ax.set_title(name, fontsize=17)
        ax.set_xlabel("u", fontsize=15)
        ax.tick_params(labelsize=12)
        ax.grid(color="#e6e6e6")
    axes[0].set_ylabel("v", fontsize=15)
    fig.tight_layout()
    save_plot(fig, out / "cn_natural_pcurves.png")


def render(out=None):
    """Renders the figures of the pages into `out` (the images folder of the guide by default)."""
    import numpy as np
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES

    # the box, an edge and its two faces
    m = brep.Model()
    s = box(m, [0.0, 0.0, 0.0], [3.0, 2.0, 1.0])
    index = brep.TopologyIndex(m, s)
    # the edge x = 3, z = 1 on the top
    edge = [e for e in brep.explore_edges(m, s)
            if all(abs(m.vertex(v).pnt[0] - 3.0) < 1e-9 and abs(m.vertex(v).pnt[2] - 1.0) < 1e-9
                   for v in (m.edge(e).v1, m.edge(e).v2))][0]
    near = index.faces_of(edge)
    p = rd.plotter()
    for k, f in enumerate(brep.explore_faces(m, s)):
        if f in near:
            rd.add_shape(p, m, f, color=["#4e79a7", "#59a14f"][near.index(f)], edges=False)
        else:
            rd.add_shape(p, m, f, color="#dddddd", edges=False)
    p.add_mesh(rd.edge_lines(m, s), color="#222222", line_width=2)
    p.add_mesh(rd.edge_lines(m, edge), color="#d62728", line_width=10, render_lines_as_tubes=True)
    points = np.array([m.vertex(v).pnt for v in brep.explore_vertices(m, s)])
    p.add_mesh(pv.PolyData(points).glyph(geom=pv.Sphere(radius=0.05), scale=False), color="#222222")
    rd.frame(p, zoom=1.0)
    rd.save(p, out / "cn_shared_edge.png")

    # the uses of the faces of the box: the normal Su x Sv, green when Forward, red when Reversed
    p = rd.plotter()
    rd.add_shape(p, m, s, opacity=0.35)
    for fu in m.shell(m.solid(s).outer).faces:
        srf = m.face(fu.face).surface
        u, v = brep.interior_point(m, fu.face)
        o = np.array(srf.value(u, v))
        n = np.cross(srf.value(u, v, 1, 0), srf.value(u, v, 0, 1))
        n /= np.linalg.norm(n)
        color = "#2ca02c" if fu.orient == O.Forward else "#d62728"
        p.add_mesh(pv.Arrow(start=o, direction=n, scale=0.8), color=color)
    rd.frame(p, zoom=1.5)
    rd.save(p, out / "cn_face_uses.png")

    # natural faces: the seams in orange, the degenerate edges (points) in red
    m = brep.Model()
    p = rd.plotter()
    for name, srf in natural_surfaces().items():
        f = brep.make_face(m, srf)
        rd.add_shape(p, m, f, color="#a6cee3", options=brep.MeshOptions(deflection=0.002))
        seams, poles = seams_and_poles(m, f)
        for e in seams:
            p.add_mesh(rd.edge_lines(m, e, seams=True), color="#e8710a", line_width=9, render_lines_as_tubes=True)
        for e in poles:
            centre = m.vertex(m.edge(e).v1).pnt
            p.add_mesh(pv.Sphere(radius=0.1, center=centre), color="#c0392b")
    # seen from +x, where the seams (u = 0) are
    p.camera_position = [(16.0, 1.0, 5.0), (0.0, 3.3, -0.1), (0.0, 0.0, 1.0)]
    p.reset_camera()
    p.camera.zoom(1.3)
    rd.save(p, out / "cn_natural_faces.png")

    render_face_wires(out)
    render_natural_pcurves(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the pages")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
