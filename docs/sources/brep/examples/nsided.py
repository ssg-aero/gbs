"""N-sided filling with gbs: the examples of the chapter
`docs/sources/brep/guide/09_n_sided_filling.md`.

    python nsided.py            # runs the examples and checks their results
    python nsided.py --render   # also renders the figures of the chapter

The octant of a sphere filled from its three quarter circles, with and without a guide sphere;
holes of five and six sides cut in a saddle and in a paraboloid, filled from their sides and the
tangent planes along them; the refusals.
"""
from __future__ import annotations

import argparse
import math
import pathlib

import numpy as np
import pygbs.gbs as gbs


def octant_ribbons():
    """The three quarter great circles bounding the octant x, y, z > 0 of
    the unit sphere, each with a constant cross direction into the hole."""
    q = math.pi / 2
    sides = [  # (normal of its plane, its start), the cross direction
        (([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), [0.0, 0.0, 1.0]),
        (([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), [1.0, 0.0, 0.0]),
        (([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]), [0.0, 1.0, 0.0]),
    ]
    ribbons = []
    for (normal, start), c in sides:
        arc = gbs.EllipseCurve(1.0, 1.0, [[0.0, 0.0, 0.0], normal, start])
        cross = gbs.BSCurve3d([c, c], [0.0, 0.0, q, q], 1)   # constant
        ribbons.append(gbs.Ribbon(arc, cross, 0.0, q))
    return ribbons


def polygon(n, radius=1.0):
    """The regular polygon of n vertices on the circle of `radius`, in
    turn counter-clockwise."""
    return [np.array([radius * math.cos(2 * math.pi * k / n),
                      radius * math.sin(2 * math.pi * k / n)])
            for k in range(n)]


def graph_ribbons(f, grad, corners):
    """The ribbons of the hole above the polygon `corners` in the graph
    z = f(x, y) of a quadratic f: over each side, the parabola of the
    graph (a Bezier curve of degree 2) and the derivative of the graph
    across the side, into the hole (linear along it)."""
    ribbons = []
    for a, b in zip(corners, corners[1:] + corners[:1]):
        d = b - a
        mid = a + d / 2  # its height: f(a) + grad f(a) . d / 2
        poles = [[*a, f(a)], [*mid, f(a) + grad(a) @ d / 2], [*b, f(b)]]
        curve = gbs.BSCurve3d(poles, [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)
        n = np.array([-d[1], d[0]]) / np.linalg.norm(d)   # left: inside
        cross = gbs.BSCurve3d([[*n, grad(a) @ n], [*n, grad(b) @ n]],
                              [0.0, 0.0, 1.0, 1.0], 1)
        ribbons.append(gbs.Ribbon(curve, cross))           # on [0, 1]
    return ribbons


def paraboloid(p):
    return (p[0] ** 2 + p[1] ** 2) / 2


def paraboloid_grad(p):
    return np.array([p[0], p[1]])


def saddle(p):
    return (p[0] ** 2 - p[1] ** 2) / 2


def saddle_grad(p):
    return np.array([p[0], -p[1]])


def inside(poly, uv):
    """Whether the point uv is inside the convex polygon `poly` (its
    vertices counter-clockwise)."""
    for a, b in zip(poly, poly[1:] + poly[:1]):
        side = np.subtract(b, a)
        if side[0] * (uv[1] - a[1]) - side[1] * (uv[0] - a[0]) <= 0:
            return False
    return True


def largest_gap(result, gap, n=61):
    """The largest |gap(p)| over the points p of the surface inside the
    polygon of its domain (a grid of n x n parameters)."""
    worst = 0.0
    for u in np.linspace(-1.0, 1.0, n):
        for v in np.linspace(-1.0, 1.0, n):
            if inside(result.polygon, (u, v)):
                p = np.asarray(result.surface.value(u, v))
                worst = max(worst, abs(gap(p)))
    return worst


def chapter():
    """The examples of the chapter, in order; returns what the figures and
    the checks need."""
    # [octant]
    ribbons = octant_ribbons()
    least = gbs.fill_n_sided(ribbons)
    print(least.deviation < 1e-5, least.angle < 1e-5)   # True True
    print(least.spans, len(least.polygon))              # 32 3

    def to_sphere(p):
        return np.linalg.norm(p) - 1.0

    print(f"{largest_gap(least, to_sphere):.2g}")       # 0.041
    # [/octant]

    # [guide]
    options = gbs.NSidedOptions()
    options.sphere = gbs.GuideSphere([0.0, 0.0, 0.0], 1.0, 1e4)
    guided = gbs.fill_n_sided(ribbons, options)
    print(f"{largest_gap(guided, to_sphere):.2g}")      # 0.00046
    # [/guide]

    # [holes]
    hexagon = graph_ribbons(paraboloid, paraboloid_grad, polygon(6))
    cup = gbs.fill_n_sided(hexagon)
    gap = largest_gap(cup, lambda p: p[2] - paraboloid(p))
    print(cup.spans, f"{gap:.2g}")                      # 8 7e-06
    pentagon = graph_ribbons(saddle, saddle_grad, polygon(5))
    seat = gbs.fill_n_sided(pentagon)
    gap = largest_gap(seat, lambda p: p[2] - saddle(p))
    print(seat.spans, f"{gap:.2g}")                     # 8 1.1e-05
    # [/holes]

    # [errors]
    try:
        gbs.fill_n_sided([ribbons[0], ribbons[2], ribbons[1]])
    except ValueError as error:
        print(error)  # fill_n_sided: the sides do not follow one another ...
    few = gbs.NSidedOptions()
    few.max_spans = 8
    try:
        gbs.fill_n_sided(ribbons, few)
    except RuntimeError as error:
        print(error)  # fill_n_sided: the tolerances are not reached with 8 ...
    # [/errors]

    return dict(ribbons=ribbons, least=least, guided=guided, hexagon=hexagon, cup=cup, pentagon=pentagon, seat=seat,
                to_sphere=to_sphere)


def verify():
    """Runs the chapter and checks every result it states."""
    r = chapter()
    least, guided, cup, seat = r["least"], r["guided"], r["cup"], r["seat"]
    for s in (least, guided, cup, seat):
        assert s.deviation <= 1e-5 and s.angle <= 1e-5
        assert type(s.surface).__name__ == "BSSurface3d" and s.surface.bounds() == [-1.0, 1.0, -1.0, 1.0]
    assert least.spans == 32 and len(least.polygon) == 3
    # the polygon: the regular one inscribed in the unit circle
    for k, (u, v) in enumerate(least.polygon):
        assert math.isclose(math.hypot(u, v), 1.0, rel_tol=1e-12)
    gap = largest_gap(least, r["to_sphere"])
    assert 0.035 < gap < 0.045  # about 4 % of the radius
    gap = largest_gap(guided, r["to_sphere"])
    assert 1e-4 < gap < 1e-3
    assert cup.spans == 8 and len(cup.polygon) == 6 and seat.spans == 8 and len(seat.polygon) == 5
    assert largest_gap(cup, lambda p: p[2] - paraboloid(p)) < 1e-5
    assert largest_gap(seat, lambda p: p[2] - saddle(p)) < 2e-5
    # the sides of the surface: along the curves of the ribbons (side i of ribbon i, linearly)
    for s, ribbons in ((cup, r["hexagon"]), (seat, r["pentagon"])):
        m = len(s.polygon)
        for i, rb in enumerate(ribbons):
            a, b = np.array(s.polygon[i]), np.array(s.polygon[(i + 1) % m])
            for t in np.linspace(0.0, 1.0, 9):
                uv = a + t * (b - a)
                assert np.linalg.norm(np.asarray(s.surface.value(*uv)) - np.asarray(rb.curve.value(t))) < 1e-5

    # GuideSphere is read only: a new one is assigned
    o = gbs.NSidedOptions()
    assert o.sphere is None and o.max_spans == 64 and o.approx_tol == 1e-5 and o.angular_tol == 1e-5
    o.sphere = gbs.GuideSphere([0.0, 0.0, 0.0], 1.0, 1e4)
    try:
        o.sphere.weight = 2.0
        raise AssertionError("GuideSphere is read only")
    except AttributeError:
        pass
    # Ribbon on [0, 1] by default
    rb = gbs.Ribbon(r["ribbons"][0].curve, r["ribbons"][0].cross)
    assert (rb.t0, rb.t1) == (0.0, 1.0)

    # refusals: ValueError on ribbons or options out of range, RuntimeError on tolerances not reached
    ribbons = r["ribbons"]

    def raises(kind, text, *args):
        try:
            gbs.fill_n_sided(*args)
        except kind as error:
            assert text in str(error), str(error)
            return
        raise AssertionError("not refused")

    raises(ValueError, "fewer than three ribbons", ribbons[:2])
    raises(ValueError, "the sides do not follow one another", [ribbons[0], ribbons[2], ribbons[1]])
    q = math.pi / 2
    out = gbs.BSCurve3d([[-1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]], [0.0, 0.0, q, q], 1)
    raises(ValueError, "normals disagree", [ribbons[0], gbs.Ribbon(ribbons[1].curve, out, 0.0, q), ribbons[2]])
    o = gbs.NSidedOptions()
    o.max_spans = 4
    raises(ValueError, "fewer than 8 spans allowed", ribbons, o)
    o = gbs.NSidedOptions()
    o.side_weight = 0.0
    raises(ValueError, "not positive", ribbons, o)
    o = gbs.NSidedOptions()
    o.max_spans = 8
    raises(RuntimeError, "the tolerances are not reached with 8 spans", ribbons, o)
    # a hole that is not convex at a corner: a dart in the plane z = 0
    dart = [np.array(p) for p in ((0.0, 0.0), (1.0, -1.0), (0.4, 0.0), (1.0, 1.0))]
    raises(ValueError, "not convex", graph_ribbons(lambda p: 0.0, lambda p: np.zeros(2), dart))
    # not a BRepError: fill_n_sided is not an operation of the model
    assert not issubclass(ValueError, gbs.brep.BRepError)
    assert issubclass(gbs.brep.BRepError, RuntimeError)  # (an except RuntimeError catches both)
    assert limit_ratio(r) > 80  # the guide sphere: about ninety times closer


def limit_ratio(r):
    return largest_gap(r["least"], r["to_sphere"]) / largest_gap(r["guided"], r["to_sphere"])


def domain_mesh(poly, n=24):
    """Points (u, v) and triangles covering the convex polygon `poly`: the fan of its sides from the
    centre, each triangle cut into n^2."""
    pts, tris = [], []
    for k in range(len(poly)):
        a, b = np.asarray(poly[k]), np.asarray(poly[(k + 1) % len(poly)])
        index = {}
        for i in range(n + 1):
            for j in range(n + 1 - i):
                index[i, j] = len(pts)
                pts.append((a * i + b * j) / n)
        for i in range(n):
            for j in range(n - i):
                tris.append((index[i, j], index[i + 1, j], index[i, j + 1]))
                if i + j < n - 1:
                    tris.append((index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]))
    return np.array(pts), np.array(tris)


def surface_poly(surface, poly, n=24):
    import pyvista as pv

    uv, tris = domain_mesh(poly, n)
    xyz = np.array([surface.value(u, v) for u, v in uv])
    return pv.PolyData(xyz, np.hstack([np.full((len(tris), 1), 3), tris]).ravel())


def ring_poly(f, corners, outer=1.7, n=24):
    """The graph z = f(x, y) between the polygon `corners` and the polygon `outer` times larger."""
    import pyvista as pv

    pts, tris = [], []
    m = len(corners)
    for k in range(m):
        a, b = corners[k], corners[(k + 1) % m]
        base = len(pts)
        for i in range(n + 1):
            s = 1.0 + (outer - 1.0) * i / n
            for j in range(n + 1):
                p = s * (a + (b - a) * j / n)
                pts.append([p[0], p[1], f(p)])
        for i in range(n):
            for j in range(n):
                q = base + i * (n + 1) + j
                tris += [(q, q + n + 1, q + 1), (q + 1, q + n + 1, q + n + 2)]
    return pv.PolyData(np.array(pts), np.hstack([np.full((len(tris), 1), 3), np.array(tris)]).ravel())


def render(out=None):
    """Renders the figures of the chapter into `out` (the images folder of the guide by default)."""
    import pyvista as pv

    import _render as rd

    out = pathlib.Path(out) if out else rd.IMAGES
    r = chapter()
    lighting = rd.LIGHTING

    def plotter(shape):
        p = pv.Plotter(off_screen=True, window_size=rd.SIZE, shape=shape, border=False)
        p.set_background("white")
        p.enable_anti_aliasing("ssaa")
        return p

    def sides(p, ribbons):
        for rb in ribbons:
            pts = np.array([rb.curve.value(rb.t0 + (rb.t1 - rb.t0) * k / 64) for k in range(65)])
            p.add_mesh(pv.lines_from_points(pts), color="#222222", line_width=4)

    # the octant: the distance of the surface to the sphere (signed: < 0 inside), without and with the guide sphere
    p = plotter((1, 2))
    limit = largest_gap(r["least"], r["to_sphere"])
    for k, (s, title) in enumerate(((r["least"], "least bending energy"), (r["guided"], "guide sphere"))):
        p.subplot(0, k)
        poly = surface_poly(s.surface, s.polygon, 32)
        poly["distance to the sphere"] = np.linalg.norm(poly.points, axis=1) - 1.0
        p.add_mesh(poly, scalars="distance to the sphere", cmap="coolwarm", clim=(-limit, limit), smooth_shading=True,
                   show_scalar_bar=(k == 1), scalar_bar_args=dict(title="distance to the sphere", color="black",
                                                                  vertical=False, position_x=0.15, width=0.7),
                   **lighting)
        sides(p, r["ribbons"])
        p.add_text(f"{title}: {largest_gap(s, r['to_sphere']):.2g}", font_size=12, color="black")
        p.view_vector((1.0, 1.0, 1.0), viewup=(0.0, 0.0, 1.0))
        p.reset_camera()
        p.camera.zoom(1.25)
    rd.save(p, out / "ns_octant.png")

    # the holes: the surface round each in grey, the filling in orange
    p = plotter((1, 2))
    cases = ((r["cup"], r["hexagon"], paraboloid, 6, "six sides in a paraboloid"),
             (r["seat"], r["pentagon"], saddle, 5, "five sides in a saddle"))
    for k, (s, ribbons, f, n, title) in enumerate(cases):
        p.subplot(0, k)
        p.add_mesh(ring_poly(f, polygon(n)), color="#c8c8c8", smooth_shading=True, **lighting)
        p.add_mesh(surface_poly(s.surface, s.polygon), color="#f28e2b", smooth_shading=True, **lighting)
        sides(p, ribbons)
        p.add_text(title, font_size=12, color="black")
        p.view_vector((1.0, -1.4, 1.3), viewup=(0.0, 0.0, 1.0))
        p.reset_camera()
        p.camera.zoom(1.3)
    rd.save(p, out / "ns_holes.png")

    # the domain of the hexagon: the polygon in [-1, 1]^2, the spans of the B-spline
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    s = r["cup"]
    fig, ax = plt.subplots(figsize=(12, 8), dpi=100)
    fig.patch.set_facecolor("white")
    for t in np.linspace(-1.0, 1.0, s.spans + 1):
        ax.plot([t, t], [-1, 1], color="#bbbbbb", lw=0.8)
        ax.plot([-1, 1], [t, t], color="#bbbbbb", lw=0.8)
    circle = np.linspace(0.0, 2 * math.pi, 200)
    ax.plot(np.cos(circle), np.sin(circle), "--", color="#888888", lw=1)
    poly = np.array(s.polygon + s.polygon[:1])
    ax.fill(poly[:, 0], poly[:, 1], color="#f28e2b", alpha=0.35)
    ax.plot(poly[:, 0], poly[:, 1], color="#222222", lw=2.5)
    m = len(s.polygon)
    for i in range(m):
        a, b = np.array(s.polygon[i]), np.array(s.polygon[(i + 1) % m])
        mid = (a + b) / 2
        ax.annotate("", xy=a + 0.62 * (b - a), xytext=a + 0.38 * (b - a),
                    arrowprops=dict(arrowstyle="->", color="#222222", lw=2))
        ax.text(*(mid * 0.72), f"ribbon {i}", ha="center", va="center", fontsize=13)
        ax.text(*(a * 1.09), f"$V_{i}$", ha="center", va="center", fontsize=14)
    ax.set_xlim(-1.15, 1.15)
    ax.set_ylim(-1.15, 1.15)
    ax.set_aspect("equal")
    ax.set_xlabel("u", fontsize=13)
    ax.set_ylabel("v", fontsize=13)
    ax.set_title(f"Domain of the filling of the hexagon: [-1, 1]², {s.spans} x {s.spans} spans", fontsize=14)
    path = out / "ns_domain.png"
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    with Image.open(path) as image:
        small = image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    small.save(path, optimize=True)
    print(f"written {path} ({path.stat().st_size // 1024} kB)", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="render the figures of the chapter")
    parser.add_argument("--out", help="folder of the figures (default: the images of the guide)")
    args = parser.parse_args()
    verify()
    print("checked")
    if args.render:
        render(args.out)
