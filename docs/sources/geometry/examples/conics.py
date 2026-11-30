"""Conics and primitives: the examples of the chapter
`docs/sources/geometry/guide/04_conics_and_primitives.md`.

    python conics.py            # runs the examples and checks their results
    python conics.py --render   # also renders the figures of the chapter

Circles, ellipses and their arcs as exact NURBS; cylinders, cones, spheres, tori, revolutions and
extrusions as exact NURBS surfaces; the same shapes as analytic primitives.
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import pygbs.gbs as gbs

PI = math.pi
# a frame: the origin, the axis z of the frame, the direction x of the frame
FRAME = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]


def arcs():
    """Arcs of circle and of ellipse as exact rational curves."""
    # [arcs]
    # three quarters of a circle of radius 2, in the plane (x, y) of the frame
    arc = gbs.build_circle_arc(2.0, 0.0, 1.5 * PI, FRAME)
    arc.degree()            # 2
    arc.bounds()            # [0.0, 1.5 pi]: the angles, in radians
    arc.knots()             # [0, pi/2, pi, 3 pi/2]: one piece per quarter turn
    len(arc.poles())        # 7

    # in the plane: a centre in place of a frame
    flat = gbs.build_circle_arc(2.0, 0.0, 1.5 * PI, [0.0, 0.0])

    # half an ellipse of radii 2 (along x) and 1 (along y)
    half_ellipse = gbs.build_ellipse_arc(2.0, 1.0, 0.0, PI, FRAME)
    # [/arcs]

    # [angle]
    # the parameter of the point at the angle 2 radians, and back
    u = gbs.ellipse_arc_parameter(0.0, 1.5 * PI, 2.0)   # 2.0149
    theta = gbs.ellipse_arc_angle(0.0, 1.5 * PI, u)     # 2.0
    # [/angle]

    # [full]
    circle = gbs.build_circle2d(1.0, [0.0, 0.0])    # a full circle of the plane, on [0, 1]
    circle3d = gbs.build_circle3d(1.0, [0.0, 0.0, 1.0])     # parallel to the plane (x, y)
    ellipse = gbs.build_ellipse3d(2.0, 1.0)
    segment = gbs.build_segment3d([0.0, 0.0, 0.0], [2.0, 0.0, 0.0])     # degree 1, on [0, 2]
    # [/full]
    return dict(arc=arc, flat=flat, half_ellipse=half_ellipse, u=u, theta=theta, circle=circle,
                circle3d=circle3d, ellipse=ellipse, segment=segment)


def nurbs_surfaces():
    """The elementary surfaces as exact rational B-spline surfaces."""
    # [nurbs_surfaces]
    # u is the angle around the axis z of the frame
    cylinder = gbs.build_cylinder(1.5, FRAME, 0.0, 3.0)         # radius; v from 0 to 3 along the axis
    cone = gbs.build_cone(1.0, PI / 6, FRAME, 0.0, 2.0)         # radius at v = 0, half angle
    sphere = gbs.build_sphere(1.0, FRAME)                       # v the latitude, from -pi/2 to pi/2
    torus = gbs.build_torus(2.0, 0.5, FRAME)                    # v the angle around the small circle
    quarter = gbs.build_cylinder(1.5, FRAME, 0.0, 3.0, 0.0, PI / 2)     # a part of the turn
    # [/nurbs_surfaces]
    return dict(cylinder=cylinder, cone=cone, sphere=sphere, torus=torus, quarter=quarter)


def swept_surfaces():
    """A curve turned around an axis, and a curve pushed along a vector."""
    # [swept]
    profile = gbs.BSCurve3d([[0.5, 0.0, 0.0], [1.2, 0.0, 1.0], [0.4, 0.0, 2.0], [0.9, 0.0, 3.0]],
                            [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3)
    # around the axis [origin, direction]; u is the angle, v the parameter of the profile
    revolved = gbs.build_revolution(profile, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    part = gbs.build_revolution(profile, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]], 0.0, 0.75 * PI)

    # along a vector; u is the parameter of the profile, v goes from 0 to 1 along the vector
    extruded = gbs.build_extrusion(profile, [0.0, 2.0, 0.0])
    # [/swept]
    return profile, revolved, part, extruded


def primitives():
    """The same shapes as analytic curves and surfaces."""
    # [primitives]
    # curves: on an interval given at construction
    line = gbs.LineCurve([0.0, 0.0, 0.0], [1.0, 1.0, 0.0], 0.0, 2.0)    # origin + t vector
    ellipse = gbs.EllipseCurve(2.0, 1.0, FRAME, 0.0, PI)                # t is the angle

    # surfaces: on a box [u1, u2, v1, v2] given at construction
    plane = gbs.Plane(FRAME, [0.0, 2.0, 0.0, 1.0])
    cylinder = gbs.CylindricalSurface(1.5, FRAME, [0.0, 2 * PI, 0.0, 3.0])
    cone = gbs.ConicalSurface(1.0, PI / 6, FRAME, [0.0, 2 * PI, 0.0, 2.0])
    sphere = gbs.SphericalSurface(1.0, FRAME)
    torus = gbs.ToroidalSurface(2.0, 0.5, FRAME)
    # [/primitives]

    # [inverse]
    cylinder.value(0.7, 2.0)                    # the point at the angle 0.7, at the height 2
    u, v = cylinder.parameters([0.0, 1.5, 2.0])         # back from a point: pi/2, 2

    # the exact NURBS of a primitive, and the parameters of a point on it
    nurbs = cylinder.to_nurbs()
    un, vn = cylinder.nurbs_parameters(0.7, 2.0)        # 0.7044, 2: not the angle
    # [/inverse]
    return dict(line=line, ellipse=ellipse, plane=plane, cylinder=cylinder, cone=cone, sphere=sphere,
                torus=torus, uv=(u, v), nurbs=nurbs, nurbs_uv=(un, vn))


def exact_offsets():
    """The offset of a primitive is a primitive."""
    # [offsets]
    cylinder = gbs.CylindricalSurface(1.5, FRAME, [0.0, 2 * PI, 0.0, 3.0])
    larger, shift = gbs.offset_surface(cylinder, 0.5)   # a CylindricalSurface of radius 2
    sphere = gbs.SphericalSurface(1.0, FRAME)
    nothing = gbs.offset_surface(sphere, -1.5)          # None: beyond the centre
    # [/offsets]
    return larger, shift, nothing


def verify():
    """Runs the chapter and checks every result it states."""
    r = arcs()
    arc = r["arc"]
    assert arc.degree() == 2 and len(arc.poles()) == 7 and arc.mults() == [3, 2, 2, 3]
    assert np.allclose(arc.bounds(), [0.0, 1.5 * PI]) and np.allclose(arc.knots(), [0.0, PI / 2, PI, 1.5 * PI])
    w = math.sqrt(0.5)
    assert np.allclose(arc.weights(), [1.0, w, 1.0, w, 1.0, w, 1.0])
    us = np.linspace(0.0, 1.5 * PI, 301)
    assert max(abs(math.hypot(*arc.value(u)[:2]) - 2.0) for u in us) < 1e-14
    # the parameter is the angle at the knots only
    for k in arc.knots():
        p = arc.value(k)
        assert math.dist(p, [2.0 * math.cos(k), 2.0 * math.sin(k), 0.0]) < 1e-14
    p = arc.value(2.0)
    assert abs(math.atan2(p[1], p[0]) - 2.0) > 1e-2
    assert abs(r["u"] - 2.01488) < 1e-5 and abs(r["theta"] - 2.0) < 1e-14
    p = arc.value(r["u"])
    assert math.dist(p, [2.0 * math.cos(2.0), 2.0 * math.sin(2.0), 0.0]) < 1e-14
    assert max(math.dist(r["flat"].value(u), arc.value(u)[:2]) for u in us) < 1e-14
    e = r["half_ellipse"]
    for t in np.linspace(0.0, PI, 50):
        x, y, z = e.value(t)
        assert abs((x / 2.0) ** 2 + y ** 2 - 1.0) < 1e-14 and z == 0.0
    c = r["circle"]
    assert c.bounds() == [0.0, 1.0] and len(c.poles()) == 9 and c.mults() == [3, 2, 2, 2, 3]
    assert max(abs(math.hypot(*c.value(u)) - 1.0) for u in np.linspace(0.0, 1.0, 101)) < 1e-14
    assert math.dist(c.value(0.0), c.value(1.0)) < 1e-15
    assert np.allclose(r["circle3d"].value(0.0), [1.0, 0.0, 1.0])
    assert r["segment"].degree() == 1 and r["segment"].bounds() == [0.0, 2.0]
    for bad in (lambda: gbs.build_circle_arc(-1.0, 0.0, 1.0), lambda: gbs.build_circle_arc(1.0, 1.0, 1.0),
                lambda: gbs.build_circle_arc(1.0, 0.0, 7.0)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("an invalid arc must be refused")

    s = nurbs_surfaces()
    cyl = s["cylinder"]
    assert np.allclose(cyl.bounds(), [0.0, 2 * PI, 0.0, 3.0])
    assert (cyl.degreeU(), cyl.degreeV(), cyl.nPolesU(), cyl.nPolesV()) == (2, 1, 9, 2)
    assert (s["sphere"].nPolesU(), s["sphere"].nPolesV()) == (9, 5) and (s["torus"].nPolesU(), s["torus"].nPolesV()) == (9, 9)
    assert np.allclose(s["sphere"].bounds(), [0.0, 2 * PI, -PI / 2, PI / 2])
    assert np.allclose(s["quarter"].bounds(), [0.0, PI / 2, 0.0, 3.0]) and s["quarter"].nPolesU() == 3
    for u in np.linspace(0.0, 2 * PI, 13):
        for t in np.linspace(0.0, 1.0, 5):
            x, y, z = cyl.value(u, 3.0 * t)
            assert abs(math.hypot(x, y) - 1.5) < 1e-14 and abs(z - 3.0 * t) < 1e-14
            x, y, z = s["cone"].value(u, 2.0 * t)       # the radius grows by tan(half angle) per unit
            assert abs(math.hypot(x, y) - (1.0 + z * math.tan(PI / 6))) < 1e-14
            assert abs(np.linalg.norm(s["sphere"].value(u, -PI / 2 + PI * t)) - 1.0) < 1e-14
            x, y, z = s["torus"].value(u, 2 * PI * t)
            assert abs(math.hypot(math.hypot(x, y) - 2.0, z) - 0.5) < 1e-14

    profile, revolved, part, extruded = swept_surfaces()
    assert np.allclose(revolved.bounds(), [0.0, 2 * PI, 0.0, 1.0]) and np.allclose(part.bounds(), [0.0, 0.75 * PI, 0.0, 1.0])
    assert (revolved.degreeU(), revolved.degreeV(), revolved.nPolesU(), revolved.nPolesV()) == (2, 3, 9, 4)
    for v in np.linspace(0.0, 1.0, 11):
        x, _, z = profile.value(v)
        for u in (0.0, PI / 2, PI, 4.0):
            px, py, pz = revolved.value(u, v)
            assert abs(math.hypot(px, py) - x) < 1e-14 and abs(pz - z) < 1e-14
        assert revolved.value(0.0, v) == profile.value(v) or math.dist(revolved.value(0.0, v), profile.value(v)) < 1e-14
        assert math.dist(extruded.value(v, 1.0), [x, 2.0, z]) < 1e-14 and math.dist(extruded.value(v, 0.0), [x, 0.0, z]) < 1e-14
    assert isinstance(extruded, gbs.BSSurface3d) and extruded.degreeV() == 1
    # the extrusion of a rational curve is rational
    assert isinstance(gbs.build_extrusion(gbs.build_circle_arc(1.0, 0.0, PI), [0.0, 0.0, 2.0]), gbs.BSSurfaceRational3d)

    p = primitives()
    assert p["line"].bounds() == [0.0, 2.0] and p["line"].value(2.0) == [2.0, 2.0, 0.0]
    assert np.allclose(p["ellipse"].value(0.7), [2.0 * math.cos(0.7), math.sin(0.7), 0.0])
    assert abs(p["ellipse"].parameter(p["ellipse"].value(0.7)) - 0.7) < 1e-14 and not p["ellipse"].is_circle()
    assert p["plane"].value(2.0, 1.0) == [2.0, 1.0, 0.0]
    cyl = p["cylinder"]
    assert np.allclose(cyl.value(0.7, 2.0), [1.5 * math.cos(0.7), 1.5 * math.sin(0.7), 2.0])
    assert np.allclose(p["uv"], [PI / 2, 2.0])
    assert np.allclose(p["cone"].value(0.0, 2.0), [1.0 + 2.0 * math.tan(PI / 6), 0.0, 2.0])
    assert np.allclose(p["sphere"].value(1.0, PI / 2), [0.0, 0.0, 1.0]) and np.allclose(p["torus"].value(0.0, PI / 2), [2.0, 0.0, 0.5])
    # the primitive and its NURBS: the same points, at parameters that differ between the knots
    nurbs, (un, vn) = p["nurbs"], p["nurbs_uv"]
    assert isinstance(nurbs, gbs.BSSurfaceRational3d) and abs(un - 0.70439) < 1e-5 and vn == 2.0
    assert math.dist(nurbs.value(un, vn), cyl.value(0.7, 2.0)) < 1e-14
    assert math.dist(nurbs.value(0.7, 2.0), cyl.value(0.7, 2.0)) > 1e-3
    e_nurbs = p["ellipse"].to_nurbs()
    assert math.dist(e_nurbs.value(p["ellipse"].nurbs_parameter(0.7)), p["ellipse"].value(0.7)) < 1e-14
    # primitives are curves and surfaces like the others
    assert isinstance(p["ellipse"], gbs.Curve3d) and isinstance(cyl, gbs.Surface3d)
    assert abs(gbs.length(p["line"]) - 2.0 * math.sqrt(2.0)) < 1e-9
    try:
        gbs.ConicalSurface(1.0, 0.0)
    except ValueError:
        pass
    else:
        raise AssertionError("a cone of half angle 0 must be refused")

    larger, shift, nothing = exact_offsets()
    assert isinstance(larger, gbs.CylindricalSurface) and larger.radius() == 2.0 and shift == 0.0 and nothing is None


def render(out=None):
    """Renders the figures of the chapter into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)

    # the arc: its polygon, its weights, and points evenly spaced in its parameter
    r = arcs()
    arc = r["flat"]
    fig, ax = rd.figure(size=(1000, 800))
    pts = rd.curve_points(arc, 300)
    poles, weights = np.array(arc.polesProjected()), arc.weights()
    ax.plot(poles[:, 0], poles[:, 1], "-o", color=rd.POLYGON, lw=1, ms=5)
    ax.plot(pts[:, 0], pts[:, 1], color=rd.CURVE, lw=2.5)
    for pole, w in zip(poles, weights):
        ax.annotate(f"{w:.4g}", pole, textcoords="offset points", xytext=(7, 7), fontsize=9)
    u1, u2 = arc.bounds()
    for k, u in enumerate(np.linspace(u1, u2, 25)):
        p = arc.value(float(u))
        ax.plot([0.0, p[0]], [0.0, p[1]], color="#bbbbbb", lw=0.7, zorder=0)
        ax.plot(p[0], p[1], "o", color=rd.POINT if k % 8 else rd.ACCENT, ms=4 if k % 8 else 8)
    ax.set_aspect("equal")
    ax.axis("off")
    rd.save_figure(fig, folder / "cn_arc.png")

    # the five elementary surfaces, side by side
    import pyvista as pv

    s = nurbs_surfaces()
    plane = gbs.Plane(FRAME, [-1.5, 1.5, -1.5, 1.5])
    shapes = [("plane", plane, (4, 4)), ("cylinder", s["cylinder"], (8, 3)), ("cone", s["cone"], (8, 3)),
              ("sphere", s["sphere"], (8, 6)), ("torus", s["torus"], (8, 8))]
    p = pv.Plotter(off_screen=True, window_size=(1500, 520), shape=(1, 5), border=False)
    p.set_background("white")
    for k, (name, surface, iso) in enumerate(shapes):
        p.subplot(0, k)
        rd.add_surface(p, surface, iso=iso, nu=72, nv=48)
        p.view_vector((1.0, -1.2, 0.8), viewup=(0.0, 0.0, 1.0))
        p.reset_camera()
        p.camera.zoom(1.05)
    rd.save(p, folder / "cn_surfaces.png")

    # a revolution with its net of poles, and an extrusion
    profile, revolved, part, extruded = swept_surfaces()
    p = rd.plotter()
    rd.add_surface(p, part, iso=(6, 6))
    poles = part.polesProjected()
    n_u, n_v = part.nPolesU(), part.nPolesV()
    for j in range(n_v):
        rd.add_polygon(p, poles[n_u * j:n_u * (j + 1)])
    for i in range(n_u):
        rd.add_polygon(p, [poles[i + n_u * j] for j in range(n_v)])
    rd.add_curve(p, profile, width=7)
    p.add_mesh(rd.polyline([[0.0, 0.0, -0.3], [0.0, 0.0, 3.3]]), color="#333333", line_width=2, lighting=False)
    rd.frame(p, view=(0.2, 1.0, 0.45), zoom=1.0)
    rd.save(p, folder / "cn_revolution.png")

    p = rd.plotter()
    rd.add_surface(p, extruded, iso=(6, 2))
    rd.add_curve(p, profile, width=7)
    rd.frame(p, view=(1.0, 0.6, 0.45), zoom=1.0)
    rd.save(p, folder / "cn_extrusion.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("conics: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
