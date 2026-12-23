import sys
import pytest
import numpy as np
# TODO: check if better using install path
# sys.path.insert(1, 'build/')
import pygbs.gbs as gbs
from math import sqrt

tol = 1e-6
def distance(v1,v2):
    return sqrt(sum( (x-y)**2 for x , y in zip(v1,v2)))
def test_ctor():

    crv = gbs.BSCurve3d(
        [[0.,0.,0.],[1.,0.,0.]],
        [0.,0.,1.,1.],
        1)

    x = crv.value(0.5)

    assert x[0] == pytest.approx(0.5,tol)
    assert x[1] == pytest.approx(0.,tol)
    assert x[2] == pytest.approx(0.,tol)

    crv = gbs.BSCurve2d(
        [[0.,0.],[1.,0.]],
        [0.,0.,1.,1.],
        1)

    x = crv.value(0.5)

    assert x[0] == pytest.approx(0.5,tol)
    assert x[1] == pytest.approx(0.,tol)

    crv = gbs.BSCurve1d(
        [[0.],[1.]],
        [0.,0.,1.,1.],
        1)

    x = crv.value(0.5)

    assert x[0] == pytest.approx(0.5,tol)
    # # simple precision
    # crv = gbs.BSCurve3d_f(
    #     [[0.,0.,0.],[1.,0.,0.]],
    #     [0.,0.,1.,1.],
    #     1)

    # x = crv.value(0.5)

    # assert x[0] == pytest.approx(0.5,tol)
    # assert x[1] == pytest.approx(0.,tol)
    # assert x[2] == pytest.approx(0.,tol)

    # crv = gbs.BSCurve2d_f(
    #     [[0.,0.],[1.,0.]],
    #     [0.,0.,1.,1.],
    #     1)

    # x = crv.value(0.5)

    # assert x[0] == pytest.approx(0.5,tol)
    # assert x[1] == pytest.approx(0.,tol)

    # crv = gbs.BSCurve1d_f(
    #     [[0.],[1.]],
    #     [0.,0.,1.,1.],
    #     1)

    # x = crv.value(0.5)

    # assert x[0] == pytest.approx(0.5,tol)

    # Rational
    crv = gbs.BSCurveRational3d(
        [[0.,0.,0.,1.],[1.,0.,0.,1.]],
        [0.,0.,1.,1.],
        1)

    x = crv.value(0.5)

    assert x[0] == pytest.approx(0.5,tol)
    assert x[1] == pytest.approx(0.,tol)
    assert x[2] == pytest.approx(0.,tol)

    crv = gbs.BSCurve2d(
        [[0.,0.],[1.,0.]],
        [0.,0.,1.,1.],
        1)

    x = crv.value(0.5)

    assert x[0] == pytest.approx(0.5,tol)
    assert x[1] == pytest.approx(0.,tol)

    crv = gbs.BSCurve1d(
        [[0.],[1.]],
        [0.,0.,1.,1.],
        1)

    x = crv.value(0.5)
        
def test_methods():
    crv = gbs.BSCurve3d(
        [
            [0.,0.,0.],
            [0.,1.,0.],
            [1.,1.,0.],
            [1.,1.,1.],
            [1.,1.,2.],
            [3.,1.,1.],
            [0.,4.,1.],
        ],
        [0., 0., 0., 1, 2, 3, 4, 5., 5., 5.],
        2)
    crv_cp = gbs.BSCurve3d( crv )
    crv.increaseDegree()
    p_cp = crv_cp.degree()
    p    = crv.degree()
    assert p_cp == p - 1
    u = np.linspace(0,5,101)
    for u_ in u:
        assert gbs.dist( crv.value( u_ ) , crv_cp.value( u_ ) ) <= tol

    pts = crv(u)

    assert pts.shape == (len(u),3)
    # #97: the bulk evaluator returns a contiguous (N,dim) float64 numpy array
    # (single memcpy, no Python-list round-trip), and value(u_lst) agrees with it.
    assert pts.dtype == np.float64
    assert pts.flags['C_CONTIGUOUS']
    assert np.array_equal(pts, crv.value(u, 0))

    for u_, pt in zip(u, pts):
        assert gbs.dist( crv.value( u_ ) , pt ) <= tol

    writer = gbs.IgesWriter()

    writer.add_geometry(crv)

    writer.write('curves.igs')

def test_reduce_degree():
    # #78: elevate then reduce restores the curve; a genuine quadratic is refused
    crv = gbs.BSCurve3d(
        [
            [0.,0.,0.],
            [0.,1.,0.],
            [1.,1.,0.],
            [1.,1.,1.],
            [1.,1.,2.],
            [3.,1.,1.],
            [0.,4.,1.],
        ],
        [0., 0., 0., 1, 2, 3, 4, 5., 5., 5.],
        2)
    elevated = gbs.BSCurve3d(crv)
    elevated.increaseDegree()
    ok, err = elevated.reduceDegree(1e-10)
    assert ok and err < 1e-10
    assert elevated.degree() == 2
    assert elevated.knotsFlats() == crv.knotsFlats()
    assert np.allclose(elevated.poles(), crv.poles(), atol=1e-10)

    ok, err = elevated.reduceDegree(1e-6)
    assert not ok and err > 1e-6
    assert elevated.degree() == 2

def test_increase_degree_with_close_knots():
    # #303: two close interior knots, the curve unchanged by the elevation
    p = 6
    poles = [[float(i), float(i % 2)] for i in range(p + 3)]
    for h in (1e-1, 1e-6, 1e-9):
        crv = gbs.BSCurve2d(poles, [0.] * (p + 1) + [0.4, 0.4 + h] + [1.] * (p + 1), p)
        elevated = gbs.BSCurve2d(crv)
        elevated.increaseDegree()
        assert elevated.degree() == p + 1
        gap = max(gbs.dist(crv(u), elevated(u)) for u in np.linspace(0., 1., 1001))
        assert gap < 1e-13
    # degree 9, simple knots well apart: no loss either
    p = 9
    knots = [0.14, 0.29, 0.42, 0.59, 0.71, 0.85]
    poles = [[np.sin(1.7 * i), np.cos(0.9 * i)] for i in range(p + 1 + len(knots))]
    crv = gbs.BSCurve2d(poles, [0.] * (p + 1) + knots + [1.] * (p + 1), p)
    elevated = gbs.BSCurve2d(crv)
    elevated.increaseDegree()
    gap = max(gbs.dist(crv(u), elevated(u)) for u in np.linspace(0., 1., 1001))
    assert gap < 1e-13

def test_trim_snaps_both_ends_at_the_scale_of_the_curve():
    # #304: the cut at 0.5 is made at the knot 1e-13 before it, whatever the other end
    k = 0.5 - 1e-13
    for u1 in (-10., -1.):
        crv = gbs.BSCurve2d([[0., 0.], [1., 1.], [2., 0.]], [-10., -10., k, 1., 1.], 1)
        crv.trim(u1, 0.5)
        assert crv.knotsFlats() == [u1, u1, k, k]

def test_to_3d():
    crv_2d = gbs.BSCurve2d(
        [[0.,0.],[1.,0.]],
        [0.,0.,1.,1.],
        1)
    crv_3d = gbs.to_bscurve_3d(crv_2d,1.)

    assert crv_3d(0.5)[0] == pytest.approx(crv_2d(0.5)[0])
    assert crv_3d(0.5)[1] == pytest.approx(crv_2d(0.5)[1])
    assert crv_3d(0.5)[2] == pytest.approx(1.)

def test_offset():
    e = 0.3
    def offset(u,d=0):
        if d == 0:
            return e * u
        elif d == 1:
            return e
        return 0.
    
    crv_2d = gbs.BSCurve2d(
        [[0.,0.],[.5,0.2],[1.,0.]],
        [0.,0., 0., 1.,1.,1.],
    2)

    offset_crv = gbs.CurveOffset2d_func(crv_2d,offset)

    U = gbs.deviation_based_params(offset_crv,np=30)
    assert len(U) >= 30
    for u in U:
        assert gbs.dist( offset_crv(u) , crv_2d(u) ) == pytest.approx( offset(u) )

        
def test_offset_polyline():
    crv = gbs.BSCurve2d([[0., 0.], [1., 0.], [1., 1.]], [0., 0., 0.5, 1., 1.], 1)
    offset = gbs.BSCfunction([0.1, 0.1], [0., 0., 1., 1.], 1)

    crv_offset = gbs.offset_polyline(crv, offset)

    assert crv_offset.degree() == 1
    assert crv_offset.poles() == [pytest.approx(p) for p in [[0., 0.1], [0.9, 0.1], [0.9, 1.]]]

    u_turn = gbs.BSCurve2d([[0., 0.], [1., 0.], [0.5, 0.]], [0., 0., 0.5, 1., 1.], 1)
    with pytest.raises(ValueError, match="offset_polyline: no mitre"):
        gbs.offset_polyline(u_turn, offset)
    with pytest.raises(ValueError, match="offset_polyline: a law on"):
        gbs.offset_polyline(crv, gbs.BSCfunction([0.1, 0.1], [0., 0., 0.8, 0.8], 1))


def test_ext():

    crv_2d = gbs.BSCurve2d(
        [[0.,0.],[1.,0.]],
        [0.,0.,1.,1.],
        1)
    crv = gbs.CurveExtended2d(crv_2d)
    
    assert crv( 2.0)[0] == pytest.approx( 2. )
    assert crv(-1.0)[0] == pytest.approx(-1. )

    assert crv( 2.0, 1)[0] == pytest.approx( 1. )
    assert crv(-1.0, 1)[0] == pytest.approx( 1. )

    assert crv( 2.0, 2)[0] == pytest.approx( 0. )
    assert crv(-1.0, 2)[0] == pytest.approx( 0. )


def test_derivative_curve():
    # #83: the hodograph reproduces the point derivatives
    crv = gbs.BSCurve3d(
        [
            [0.,0.,0.],
            [0.,1.,0.],
            [1.,1.,0.],
            [1.,1.,1.],
            [1.,1.,2.],
            [3.,1.,1.],
            [0.,4.,1.],
        ],
        [0., 0., 0., 0., 1, 2, 3, 5., 5., 5., 5.],
        3)
    for k in (1, 2, 3):
        dcrv = gbs.derivative_curve(crv, k)
        assert dcrv.degree() == 3 - k
        for u_ in np.linspace(0, 5, 51):
            assert gbs.dist(dcrv.value(u_), crv.value(u_, k)) <= tol
    assert gbs.derivative_curve(crv).degree() == 2

def test_arc_length_distrib_params():
    # Half unit circle: arc length = angle
    crv = gbs.build_circle3d(1.)
    pi = np.pi
    s = [0., 0.05, 0.2, 0.5, 0.9, 1.]
    U = gbs.arc_length_distrib_params(crv, 0., 0.5, s, n_law=200)
    assert U[0] == 0. and U[-1] == 0.5
    for u, s_ in zip(U, s):
        assert distance(crv(u), [np.cos(pi * s_), np.sin(pi * s_), 0.]) < tol

    # Law s(xi) = xi^2: nodes clustered at the start
    U = gbs.arc_length_distrib_params(crv, 0., 0.5, 11, lambda xi: xi * xi, n_law=200)
    assert len(U) == 11
    for i, u in enumerate(U):
        s_ = (i / 10) ** 2
        assert distance(crv(u), [np.cos(pi * s_), np.sin(pi * s_), 0.]) < tol

    with pytest.raises(ValueError):
        gbs.arc_length_distrib_params(crv, 0., 0.5, [0., 0.6, 0.4, 1.])

    # Whole curve (bounds overloads)
    u1, u2 = crv.bounds()
    U = gbs.arc_length_distrib_params(crv, [0., 0.25, 1.], n_law=200)
    assert U[0] == u1 and U[-1] == u2
    assert distance(crv(U[1]), [0., 1., 0.]) < 1e-4
    assert len(gbs.arc_length_distrib_params(crv, 5, lambda xi: xi, n_law=200)) == 5

    # Empty request, invalid inputs
    assert len(gbs.arc_length_distrib_params(crv, 0., 0.5, [])) == 0
    with pytest.raises(ValueError):  # NaN
        gbs.arc_length_distrib_params(crv, 0., 0.5, [0., float("nan"), 1.])
    with pytest.raises(ValueError):  # u2 < u1
        gbs.arc_length_distrib_params(crv, 0.5, 0., [0., 1.])
    with pytest.raises(ValueError):  # np < 2
        gbs.arc_length_distrib_params(crv, 0., 0.5, 1, lambda xi: xi)
    with pytest.raises(ValueError):  # law out of [0, 1]
        gbs.arc_length_distrib_params(crv, 0., 0.5, 11, lambda xi: 2. * xi)
    with pytest.raises(ValueError):  # uniform_distrib_params shares the checks
        gbs.uniform_distrib_params(crv, 0.5, 0., 11)


def test_line_negative_parameter():
    L1 = gbs.Line2d([0., 0.], [1., 0.])
    u1, u2 = L1.bounds()
    assert u1 == -sys.float_info.max
    assert u2 == sys.float_info.max
    assert distance(L1(-2.), [-2., 0.]) < tol

    # closed form line/line intersection, negative parameter on L2
    L2 = gbs.Line2d([0.5, 0.5], [0.5, 1.5])
    v1, v2 = gbs.extrema_curve_curve(L1, L2)
    assert v1 == pytest.approx(0.5)
    assert v2 == pytest.approx(-0.5)

    # projection behind the line origin
    u, d = gbs.extrema_curve_point(L1, [-2., 1.], u0=0., tol_u=1e-8)
    assert u == pytest.approx(-2., abs=1e-6)
    assert d == pytest.approx(1., abs=1e-6)

    # no bracketing over an unbounded range
    with pytest.raises(ValueError):
        gbs.extrema_curve_point(L1, [-2., 1.], tol_u=1e-8)

def test_extrema_true_distance():
    # the extrema return the distance, not its square
    crv = gbs.BSCurve3d([[0., 0., 0.], [1., 0., 0.]], [0., 0., 1., 1.], 1)
    u, d = gbs.extrema_curve_point(crv, [0.5, 0.5, 0.], 1e-6)
    assert u == pytest.approx(0.5, abs=1e-9)
    assert d == pytest.approx(0.5, abs=1e-9)
    other = gbs.BSCurve3d([[0.5, -1., 0.25], [0.5, 1., 0.25]], [0., 0., 1., 1.], 1)
    u1, u2, d = gbs.extrema_curve_curve(crv, other, 1e-6)
    assert d == pytest.approx(0.25, abs=1e-9)

def test_extrema_without_nlopt():
    # NLopt is gone: no solver argument, no nlopt_algorithm enum, no number of samples for the
    # curves; the former positional forms are refused instead of being read as other arguments
    crv = gbs.BSCurve3d([[0., 0., 0.], [1., 0., 0.]], [0., 0., 1., 1.], 1)
    p = [0.5, 0.5, 0.]
    assert not hasattr(gbs, "nlopt_algorithm")
    with pytest.raises(TypeError):
        gbs.extrema_curve_point(crv, p, 1e-6, solver=None)
    with pytest.raises(TypeError):
        gbs.extrema_curve_point(crv, p, 1e-6, 30)  # was n_bracket, not a start and a tolerance
    with pytest.raises(TypeError):
        gbs.extrema_curve_point(crv, p, 1e-6, n_bracket=30)
    other = gbs.BSCurve3d([[0.5, -1., 0.25], [0.5, 1., 0.25]], [0., 0., 1., 1.], 1)
    with pytest.raises(TypeError):
        gbs.extrema_curve_curve(crv, other, 1e-6, 30, 30)  # was n_bracket_u, n_bracket_v
    # surfaces: the grid (surfaces outside 3D) is keyword-only
    srf = gbs.BSSurface3d([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]], [0., 0., 1., 1.], [0., 0., 1., 1.], 1, 1)
    q = [0.25, 0.5, 0.3]
    with pytest.raises(TypeError):
        gbs.extrema_surf_pnt(srf, q, 1e-6, 30, 30)
    u, v, d = gbs.extrema_surf_pnt(srf, q, 1e-6, n_bracket_u=10, n_bracket_v=10)
    assert d == pytest.approx(0.3, abs=1e-9)
    u, v, uc, d = gbs.extrema_surf_curve(srf, other, 1e-6, n_bracket_u=10, n_bracket_v=10, n_bracket_w=10)
    assert d == pytest.approx(0.25, abs=1e-9)

def test_compute_rolling_ball():
    # lines y = 0 and y = x: the ball tangent to y = 0 at (a, 0) has its centre at (a, a / (1 + sqrt(2)))
    c1 = gbs.build_segment2d([0., 0.], [4., 0.])
    c2 = gbs.build_segment2d([0., 0.], [4., 4.])
    a = 1.
    u2, centre, parallel = gbs.compute_rolling_ball(c1, c2, a)
    assert not parallel
    assert distance(centre, [a, a / (1. + sqrt(2.))]) < 1e-9

def test_high_degree_evaluation():
    # Degree 40, above the 24 of the allocation-free evaluators: the same
    # algorithm on heap buffers, milliseconds (the recursive fallback took
    # about two hours per evaluation). Poles at the Greville abscissae: linear
    # precision, x(u) = u, x'(u) = 1, whatever the degree.
    p = 40
    k = [0.] * (p + 1) + [0.5, 0.9, 0.9, 1.4] + [2.] * (p + 1)
    n = len(k) - p - 1
    poles = [[sum(k[i + 1:i + p + 1]) / p, 0.5, 0.] for i in range(n)]
    crv = gbs.BSCurve3d(poles, k, p)
    for s in range(21):
        u = 0.1 * s
        x = crv.value(u)
        assert x[0] == pytest.approx(u, abs=1e-12)
        assert x[1] == pytest.approx(0.5, abs=1e-12)
        dx = crv.value(u, 1)
        assert dx[0] == pytest.approx(1., abs=1e-10)
        assert dx[1] == pytest.approx(0., abs=1e-10)
