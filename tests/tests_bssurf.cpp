#include <chrono>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <doctest_gtest.hpp>
#include <gbs/bssurf.h>

#ifdef GBS_USE_MODULES
    import vecop;
#else
    #include <gbs/vecop.ixx>
#endif
#include <gbs/bssinterp.h>
#include <gbs/bssapprox.h>
#include <gbs-io/fromtext.h>
#include <gbs/transform.h>
#include <gbs/bsctools.h>
#include <gbs/bssbuild.h>
#include <gbs-render/vtkGbsRender.h>
#include "tests_helpers.h"

const double tol = 1e-10;
using gbs::operator-;

#ifdef TEST_PLOT_ON
    const bool PLOT_ON = true;
#else
    const bool PLOT_ON = false;
#endif

TEST(tests_bssurf, ctor)
{
    std::vector<double> ku = {0.,0.,0.,1.,2.,3.,4.,4.,5.,5.,5.};
    std::vector<double> kv = {0.,0.,0.,1.,2.,3.,3.,3.};
    size_t p = 2;
    size_t q = 2;
    auto u = 2.5;
    auto v = 1.;


    std::vector<std::array<double,4> > poles_t = {
        {0,2,4,1},{0,2,4,1}, {0,6,4,2},    {0,2,0,1},{0,2,0,1},
        {0,2,4,1},{0,2,4,1}, {0,6,4,2},    {0,2,0,1},{0,2,0,1},
        {0,2,4,1},{0,2,4,1}, {0,6,4,2},    {0,2,0,1},{0,2,0,1},
        {0,2,4,1},{4,6,8,2}, {12,24,12,6}, {4,6,0,2},{0,2,0,1},
        {0,2,4,1},{4,2,4,1}, {8,6,4,2},    {4,2,0,1},{0,2,0,1},
        {0,2,4,1},{4,2,4,1}, {8,6,4,2},    {4,2,0,1},{0,2,0,1},
        {0,2,4,1},{4,2,4,1}, {8,6,4,2},    {4,2,0,1},{0,2,0,1},
        {0,2,4,1},{4,2,4,1}, {8,6,4,2},    {4,2,0,1},{0,2,0,1}
                                                    };

    //Pij avec i inner loop
    std::vector<std::array<double,4> > poles(poles_t.size());
    int ni = 5 , nj =8;
    for (int i = 0; i < ni; i++)
    {
        for (int j = 0; j < nj; j++)
        {
            poles[j + nj * i] = poles_t[i + ni * j];
        }
    }

    gbs::BSSurface<double,4> srf(poles,ku,kv,p,q);
    gbs::BSSurfaceRational<double,3> srfNURBS(poles,ku,kv,p,q);

    auto pt1 = srf.value(u,v);
    ASSERT_LT(gbs::norm(pt1 - std::array<double,4>({54/8.,98/8.,68/8.,27/8.})),tol); // NURBS's Book



    auto ptr1 = srfNURBS.value(u,v);
    ASSERT_LT(gbs::norm(ptr1-std::array<double,3>({2.,98/27.,68./27.})),tol); // NURBS's Book

    auto polesU = srfNURBS.polesU(0);
    auto polesV = srfNURBS.polesV(0);

    // gbs::NURBSSurface<double,3> srf_nurbs(poles,ku,kv,p,q);
    // auto ptr1 = srf_nurbs.value2(u,v);
    // ASSERT_LT(gbs::norm(ptr1-std::array<double,3>({2.,98/27.,68./27.})),tol);


    // occt_utils::
}

TEST(tests_bssurf, increaseDegree)
{
    std::vector<double> ku = {0.,0.,1.,1.};
    std::vector<double> kv = {0.,0.,0.,1.,1.,1.};
    size_t p = 1;
    size_t q = 2;
    gbs::points_vector<double,3> poles = 
    {                                       // ----U----
        {0,0,0},{1,0,0},                    // |
        {0,1,0},{1,1,1},                    // V
        {0,2,0},{1,2,0},                    // |
    };

    gbs::BSSurface<double,3> srf(poles,ku,kv,p,q);

    srf.increaseDegreeU();
    ASSERT_EQ(srf.degreeU(),p+1);
    srf.increaseDegreeU();
    ASSERT_EQ(srf.degreeU(),p+2);

    srf.increaseDegreeV();
    ASSERT_EQ(srf.degreeV(),q+1);

    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[0]-srf(0,0)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[1]-srf(1,0)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[4]-srf(0,1)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[5]-srf(1,1)), 0.
    );

    if(PLOT_ON)
        gbs::plot(
            srf,
            srf.poles()
        );

}

TEST(tests_bssurf, invertUV)
{
    std::vector<double> ku = {0.,0.,1.,1.};
    std::vector<double> kv = {0.,0.,0.,1.,1.,1.};
    size_t p = 1;
    size_t q = 2;
    gbs::points_vector<double,3> poles = 
    {                                       // ----U----
        {0,0,0},{1,0,0},                    // |
        {0,1,0},{1,1,1},                    // V
        {0,2,0},{1,2,0},                    // |
    };

    gbs::BSSurface<double,3> srf(poles,ku,kv,p,q);
    gbs::BSSurface<double,3> srf_orig(poles,ku,kv,p,q);

    srf.invertUV();

    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[0]-srf(0,0)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[1]-srf(0,1)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[4]-srf(1,0)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[5]-srf(1,1)), 0.
    );
    if(PLOT_ON)
        gbs::plot(
            srf,
            srf_orig,
            srf.poles()
        );

}

TEST(tests_bssurf, insertKnotU)
{
    using namespace gbs;
    using T = double;
    const size_t d = 3;

    // auto crv1_2d = bscurve_approx_from_points<T,2>("../tests/in/e1098.dat",3,KnotsCalcMode::CHORD_LENGTH,1);
    // auto crv2_2d = bscurve_approx_from_points<T,2>("../tests/in/e817.dat",4,KnotsCalcMode::CHORD_LENGTH,1);
    // auto crv3_2d = bscurve_approx_from_points<T,2>("../tests/in/e186.dat",5,KnotsCalcMode::CHORD_LENGTH,1);
    // translate(crv2_2d,{-0.5,0.});
    // rotate(crv2_2d,std::numbers::pi/8.);
    // translate(crv2_2d,{0.5,0.});

    // translate(crv3_2d,{-0.5,0.});
    // rotate(crv3_2d,std::numbers::pi/6.);
    // translate(crv3_2d,{0.5,0.});

    // auto c1 = add_dimension(crv1_2d,0.0);
    // auto c2 = add_dimension(crv2_2d,1.0);
    // auto c3 = add_dimension(crv3_2d,2.0);

    size_t n{11};
    std::list<BSCurve<T,3>> bs_lst;
    std::vector<T> v(n);
    auto th = make_range(-std::numbers::pi_v<T> / 4, std::numbers::pi_v<T> / 3, n);
    std::string dir = get_directory(__FILE__);
    for(size_t i{}; i < n ; i++){
        T v_ = i / (n-1.);
        auto crv_2d = bscurve_approx_from_points<T,2>(dir + "/in/e1098.dat",5,KnotsCalcMode::CHORD_LENGTH,1);
        translate(crv_2d,{-0.5,0.});
        rotate(crv_2d, th[i]);
        translate(crv_2d,{0.5,0.});
        auto c = add_dimension(crv_2d,v_);
        v[i] = v_;
        bs_lst.push_back(c);
    }

    size_t q{5};

    auto srf = loft(bs_lst, v , q);

    // plot(make_actor(srf, {((51.0) / (255.0)), ((161.0) / (255.0)), ((201.0) / (255.0))}, 100, 100 ));

    {
        auto u = 0.5 * (srf.knotsU()[3] + srf.knotsU()[4]);

        auto isoU = srf.isoU(u);

        ASSERT_NEAR(distance(isoU.begin(), srf(u, 0.)), 0., 1e-6);
    }

    for(auto u_ : srf.knotsU())
    {

        auto isoU = srf.isoU(u_);

        ASSERT_NEAR(distance(isoU.begin(), srf(u_, 0.)), 0., 1e-6);
    }
    for(auto v_ : v){
        auto isoV = srf.isoV(v_);
        ASSERT_NEAR(distance(isoV.begin(), srf(0,v_)), 0., 1e-6);
    }
}

TEST(tests_bssurf, isoUV_mult)
{
    using T = double;
    using I = size_t;
    const I d = 2;

    gbs::points_vector<T,d> P{
        {0.,0.},
        {1.,0.},
        {2.,0.},
        {3.,0.},
        {4.,0.},
        {5.,0.}
    };

    I p = 5;
    std::vector<T> u = {0., 6.};
    std::vector<I> m = {p+1, p+1};
    auto k = gbs::flat_knots(u, m);

    T u0{1.};
    gbs::insert_knot(u0, p, k, P);
    T u1{2.5};
    for(I i{}; i < p; i++) 
        gbs::insert_knot(u1, p, k, P);

    T u2{1.5};
        gbs::insert_knot(u2, p, k, P);

    auto it = std::ranges::find_if(k | std::views::reverse, [u1](T u_){return std::abs(u_-u1) < gbs::knot_eps<T>;});
    auto normal_it = it.base();
    auto i = std::distance(k.begin(), normal_it)-p-1;
    auto pt= gbs::eval_value_decasteljau(u1, k, P, p);
    ASSERT_LT(gbs::distance(P[i], pt), 1e-6);

    

}

TEST(tests_bssurf, isoUV)
{
    std::vector<double> ku = {0.,0.,1.,1.};
    std::vector<double> kv = {0.,0.,0.,1.,1.,1.};
    size_t p = 1;
    size_t q = 2;
    gbs::points_vector<double,3> poles = 
    {                                       // ----U----
        {0,0,0},{1,0,0},                    // |
        {0,1,0},{1,1,1},                    // V
        {0,2,0},{1,2,0},                    // |
    };

    gbs::BSSurface<double,3> srf(poles,ku,kv,p,q);
    double u = 0.1;
    double v = 0.5;
    auto [ u1, u2, v1, v2] = srf.bounds();
    auto isoU = srf.isoU(u);
    auto isoV = srf.isoV(v);
    auto isoU1= srf.isoU(u1);
    auto isoU2= srf.isoU(u2);
    auto isoV1= srf.isoV(v1);
    auto isoV2= srf.isoV(v2);
    for(size_t i{}; i < 101; i++)
    {
        ASSERT_LE(
            gbs::norm(isoU(i / 100.) - srf(u, i / 100.)), 1e-15);
        ASSERT_LE(
            gbs::norm(isoU1(i / 100.) - srf(u1, i / 100.)), 1e-15);
        ASSERT_LE(
            gbs::norm(isoU2(i / 100.) - srf(u2, i / 100.)), 1e-15);
    }
    for(size_t i{}; i < 101; i++)
    {
        ASSERT_LE(
            gbs::norm(isoV(i / 100.) - srf(i / 100., v)), 1e-15);
        ASSERT_LE(
            gbs::norm(isoV1(i / 100.) - srf(i / 100., v1)), 1e-15);
        ASSERT_LE(
            gbs::norm(isoV2(i / 100.) - srf(i / 100., v2)), 1e-15);
    }
    if(PLOT_ON)
        gbs::plot(
            srf
            ,isoU
            ,isoV
            ,isoU1
            ,isoV1
            ,isoU2
            ,isoV2
        );

}

TEST(tests_bssurf, reverseU)
{
    std::vector<double> ku = {0.,0.,1.,1.};
    std::vector<double> kv = {0.,0.,0.,1.,1.,1.};
    size_t p = 1;
    size_t q = 2;
    gbs::points_vector<double,3> poles = 
    {                                       // ----U----
        {0,0,0},{1,0,0},                    // |
        {0,1,0},{1,1,1},                    // V
        {0,2,0},{1,2,0},                    // |
    };

    gbs::BSSurface<double,3> srf(poles,ku,kv,p,q);

    srf.reverseU();
    srf.reverseV();


    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[0]-srf(1,1)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[1]-srf(0,1)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[4]-srf(1,0)), 0.
    );
    ASSERT_DOUBLE_EQ
    (
        gbs::norm(poles[5]-srf(0,0)), 0.
    );

    // gbs::plot(
    //     srf,
    //     srf.poles()
    // );

}

TEST(tests_bssurf, trimU)
{
    std::vector<double> ku = {0.,0.,1.,1.};
    std::vector<double> kv = {0.,0.,0.,1.,1.,1.};
    size_t p = 1;
    size_t q = 2;
    gbs::points_vector<double,3> poles = 
    {                                       // ----U----
        {0,0,0},{1,0,0},                    // |
        {0,1,0},{1,1,1},                    // V
        {0,2,0},{1,2,0},                    // |
    };

    gbs::BSSurface<double,3> srf(poles,ku,kv,p,q);
    gbs::BSSurface<double,3> srf_ref(poles,ku,kv,p,q);
    auto uISo1 = srf.isoU(0.);
    auto uISo2 = srf.isoU(1.);
    auto vISo1 = srf.isoV(0.);
    auto vISo2 = srf.isoV(1.);

    srf.trimU(0.3,0.7);
    srf.trimV(0.2,0.8);

    ASSERT_DOUBLE_EQ(srf.bounds()[0],0.3);
    ASSERT_DOUBLE_EQ(srf.bounds()[1],0.7);
    ASSERT_LT(gbs::distance(srf(0.3,0.2), srf_ref(0.3,0.2)),1e-6);
    ASSERT_LT(gbs::distance(srf(0.3,0.8), srf_ref(0.3,0.8)),1e-6);
    ASSERT_LT(gbs::distance(srf(0.7,0.2), srf_ref(0.7,0.2)),1e-6);
    ASSERT_LT(gbs::distance(srf(0.7,0.8), srf_ref(0.7,0.8)),1e-6);
    ASSERT_LT(gbs::distance(srf(0.5,0.2), srf_ref(0.5,0.2)),1e-6);
    ASSERT_LT(gbs::distance(srf(0.5,0.8), srf_ref(0.5,0.8)),1e-6);


    if(PLOT_ON)
        gbs::plot(
            srf,
            srf.poles(),
            uISo1,
            uISo2,
            vISo1,
            vISo2
        );

}

TEST(tests_bssurf,interp1)
{
    //Pij avec j inner loop
    // ---U--
    // |
    // V
    // |
    const std::vector<std::array<double,3> > points =
    {
        {0,0,0},{1,0,0},
        {0,1,0},{1,1,1},
        {0,2,1},{2,1,0},
        {3,2,0},{3,2,0},
    };
    std::vector<double> ku = {0.,0.,1.,1.};
    std::vector<double> kv = {0.,0.,0.,0.5,1.,1.,1.};
    size_t p = 1;
    size_t q = 2;
    std::vector<double> u = {0.,1.};
    std::vector<double> v = {0.,0.33,0.66,1.};
    auto poles = gbs::build_poles(points,ku,kv,u,v,p,q);

    gbs::BSSurface<double,3> srf(poles,ku,kv,p,q) ;

    for (int j = 0; j < v.size(); j++)
    {
        for (int i = 0; i < u.size(); i++)
        {
            auto pt = srf.value(u[i],v[j]);
            ASSERT_LT(gbs::norm(points[i+u.size()*j] - pt ), tol);
        }
    }

}



TEST(tests_bssurf,interp_general_cstr)
{
    // ---U--
    // |
    // V
    // |
    using T = double;
    const size_t dim =3;

    auto cstr = [](T u,T v, const gbs::point<T,dim> &x, size_t du, size_t dv)
    {
        return std::make_tuple(u, v, x, du, dv);
    };

    gbs::points_vector<T,dim> pts{
        {0,0,0},{1,0,0},{2,0,1},{3,0,0},
        {0,1,0},{1,1,1},{2,1,2},{3,1,0},
    };
    gbs::points_vector<T,dim> tgs{
        {0,1,0},{0,1,0},{0,1,0},{0,1,0},
        {0,1,0},{0,1,0},{0,1,0},{0,1,0},
    };
    std::vector<T> u{0.1,0.33,0.66,0.9};
    std::vector<T> v{0.1,0.9};

    const std::vector<gbs::bss_constraint<double,3>> Q =
    {
        cstr(u[0],v[0],pts[0],0,0), cstr(u[1],v[0],pts[1],0,0),cstr(u[2],v[0],pts[2],0,0), cstr(u[3],v[0],pts[3],0,0),
        cstr(u[0],v[1],pts[4],0,0), cstr(u[1],v[1],pts[5],0,0),cstr(u[2],v[1],pts[6],0,0), cstr(u[3],v[1],pts[7],0,0),
        cstr(u[0],v[0],tgs[0],0,1), cstr(u[1],v[0],tgs[1],0,1),cstr(u[2],v[0],tgs[2],0,1), cstr(u[3],v[0],tgs[3],0,1),
        cstr(u[0],v[1],tgs[4],0,1), cstr(u[1],v[1],tgs[5],0,1),cstr(u[2],v[1],tgs[6],0,1), cstr(u[3],v[1],tgs[7],0,1),
    };

    auto [u_min, u_max, v_min, v_max] = gbs::get_constraints_bounds(Q);
    ASSERT_NEAR(u_min,u.front(),1e-6);
    ASSERT_NEAR(u_max,u.back(),1e-6);
    ASSERT_NEAR(v_min,v.front(),1e-6);
    ASSERT_NEAR(v_max,v.back(),1e-6);

    size_t p = 3;
    size_t q = 2;
    size_t n_polesv = 4;
    auto srf = gbs::interpolate(Q,n_polesv,p,q) ;

    for (int j = 0; j < v.size(); j++)
    {
        for (int i = 0; i < u.size(); i++)
        {
            auto pt = srf.value(u[i],v[j]);
            auto tg = srf.value(u[i],v[j],0,1);
            ASSERT_LT(gbs::norm(pts[i+u.size()*j] - pt ), tol);
            ASSERT_LT(gbs::norm(tgs[i+u.size()*j] - tg ), tol);
        }
    }

    if(PLOT_ON)
        gbs::plot(srf,pts);

}

TEST(tests_bssurf,extract_row_col)
{
    const std::vector<std::array<double,3> > points =
    {
        {0,0,0},{1,0,0},
        {0,1,0},{1,1,1},
        {0,2,1},{2,1,0},
        {3,2,0},{3,2,0},
    };

    for (auto i = 0; i < 4; i++)
    {
        for (auto j = 0; j < 2; j++)
        {
            auto point_U = gbs::extract_U(i, points, 2);
            ASSERT_LT(gbs::norm(points[j + 2 * i] - point_U[j]), tol);
        }
    }
}
TEST(cpp_algo, reduce)
{
    const std::vector<double> v(10'000'007, 0.5);

    {
        const auto t1 = std::chrono::high_resolution_clock::now();
        const double result = std::accumulate(v.cbegin(), v.cend(), 0.0);
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << std::fixed << "std::accumulate result " << result
                  << " took " << ms.count() << " ms/n";
    }

    {
        const auto t1 = std::chrono::high_resolution_clock::now();
        const double result = std::reduce(GBS_PAR_EXEC v.cbegin(), v.cend());
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "std::reduce result "
                  << result << " took " << ms.count() << " ms/n";
    }
}

TEST(cpp_algo, par_vs_seq)
{
    {
        std::vector<double> v1(10);
        const auto t1 = std::chrono::high_resolution_clock::now();
        std::fill(
            GBS_SEQ_EXEC
            v1.begin(), v1.end(), 1.);
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "fill took " << ms.count() << " ms/n in seq for a vec of size:" << v1.size() << std::endl;
    }
    {
        std::vector<double> v1(10);
        const auto t1 = std::chrono::high_resolution_clock::now();
        std::fill(
            GBS_PAR_EXEC
            v1.begin(), v1.end(), 1.);
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "fill took " << ms.count() << " ms/n in // for a vec of size:" << v1.size() << std::endl;
    }
    {
        std::vector<double> v1(10);
        const auto t1 = std::chrono::high_resolution_clock::now();
        std::transform(
            GBS_SEQ_EXEC
            v1.begin(), v1.end(),
            v1.begin(),
            [](const auto v_){return 2*v_;});
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "transform took " << ms.count() << " ms/n in seq for a vec of size:" << v1.size() << std::endl;
    }
    {
        std::vector<double> v1(10);
        const auto t1 = std::chrono::high_resolution_clock::now();
        std::transform(
            GBS_PAR_EXEC
            v1.begin(), v1.end(),
            v1.begin(),
            [](const auto v_){return 2*v_;});
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "transform took " << ms.count() << " ms/n in // for a vec of size:" << v1.size() << std::endl;
    }
    size_t n = 100000000;
    {
        std::vector<double> v1(n);
        std::vector<double> v2(n);
        const auto t1 = std::chrono::high_resolution_clock::now();
        std::transform(
            GBS_SEQ_EXEC
            v1.begin(), v1.end(),
            v2.begin(),
            [](const auto v_){return 2*v_;});
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "transform took " << ms.count() << " ms/n in seq for a vec of size:" << v1.size() << std::endl;
    }
    {
        std::vector<double> v1(n);
        std::vector<double> v2(n);
        const auto t1 = std::chrono::high_resolution_clock::now();
        std::transform(
            GBS_PAR_EXEC
            v1.begin(), v1.end(),
            v2.begin(),
            [](const auto v_){return 2*v_;});
        const auto t2 = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> ms = t2 - t1;
        std::cout << "transform took " << ms.count() << " ms/n in // for a vec of size:" << v1.size() << std::endl;
    }
}

TEST(tests_bssurf, eval_except)
{
    gbs::BSSurface<double,2> srf {
        {
            {0., 0.},
            {1., 0.},
            {0., 1.},
            {1., 1.},
        },
        {0., 0., 1., 1.},
        {0., 0., 1., 1.},
        1,
        1
    };
    ASSERT_THROW(srf.value(2.0,0.5), gbs::OutOfBoundsSurfaceUEval<double>);
    ASSERT_THROW(srf.value(0.5,2.0), gbs::OutOfBoundsSurfaceVEval<double>);
}

TEST(tests_bssurf, approx_constrained)
{
    // ---U--
    // |
    // V
    // |
    using T = double;
    const size_t dim =3;

    auto cstr = [](T u,T v, const gbs::point<T,dim> &x, size_t du, size_t dv)
    {
        return std::make_tuple(u, v, x, du, dv);
    };

    gbs::points_vector<T,dim> pts{
        {0,0,0},{1,0,0},{2,0,1},{3,0,0},
        {0,1,0},{1,1,1},{2,1,2},{3,1,0},
    };
    gbs::points_vector<T,dim> tgs{
        {0,1,0},{0,1,0},{0,1,0},{0,1,0},
        {0,1,0},{0,1,0},{0,1,0},{0,1,0},
    };
    std::vector<T> u{0.1,0.33,0.66,0.9};
    std::vector<T> v{0.1,0.9};

    const std::vector<gbs::bss_constraint<double,3>> Q =
    {
        cstr(u[0],v[0],pts[0],0,0), cstr(u[1],v[0],pts[1],0,0),cstr(u[2],v[0],pts[2],0,0), cstr(u[3],v[0],pts[3],0,0),
        cstr(u[0],v[1],pts[4],0,0), cstr(u[1],v[1],pts[5],0,0),cstr(u[2],v[1],pts[6],0,0), cstr(u[3],v[1],pts[7],0,0),
        cstr(u[0],v[0],tgs[0],0,1), cstr(u[1],v[0],tgs[1],0,1),cstr(u[2],v[0],tgs[2],0,1), cstr(u[3],v[0],tgs[3],0,1),
        cstr(u[0],v[1],tgs[4],0,1), cstr(u[1],v[1],tgs[5],0,1),cstr(u[2],v[1],tgs[6],0,1), cstr(u[3],v[1],tgs[7],0,1),
    };

    size_t p = 3;
    size_t q = 3;

    std::vector<T> ku{0.,0.,0.,0.,1.,1.,1.,1.};
    std::vector<T> kv{0.,0.,0.,0.,1.,1.,1.,1.};

    auto srf = gbs::approx(Q,ku,kv,p,q);

    // 16 constraints, 16 poles (4x4) -> square, so every constraint (point value
    // for (du,dv)=(0,0), v-tangent for (0,1)) is satisfied to solver precision.
    // This locks the banded, derivative-order tensor-product assembly (A2).
    using gbs::operator-;
    for (const auto &c : Q)
    {
        auto [cu, cv, cx, cdu, cdv] = c;
        ASSERT_LT(gbs::norm(srf.value(cu, cv, cdu, cdv) - cx), 1e-8);
    }

    if(PLOT_ON)
        gbs::plot(srf,pts);
}

// A2 (assembly): fill_poles_matrix now writes the (p+1)(q+1) non-zero band of each
// tensor-product collocation row via fill_basis_row (one A2.3 pass per direction)
// instead of a recursive basis_function for every column. With interior knots in
// both directions (multiple spans), the banded matrix must equal the original
// dense/recursive one to ~1e-12.
TEST(tests_bssurf, fill_poles_matrix_banded_matches_recursive_A2)
{
    using T = double;
    const size_t p = 3, q = 2;
    std::vector<T> ku{0., 0., 0., 0., 0.3, 0.7, 1., 1., 1., 1.}; // n_poles_u = 6
    std::vector<T> kv{0., 0., 0., 0.4, 1., 1., 1.};              // n_poles_v = 4
    const size_t npu = ku.size() - (p + 1), npv = kv.size() - (q + 1);
    std::vector<T> u{0.05, 0.2, 0.45, 0.6, 0.85, 0.95};
    std::vector<T> v{0.1, 0.5, 0.8, 0.95};
    const size_t nu = u.size(), nv = v.size();

    gbs::MatrixX<T> N(nu * nv, npu * npv);
    gbs::fill_poles_matrix(N, ku, kv, u, v, p, q);

    gbs::MatrixX<T> Nref(nu * nv, npu * npv);
    Nref.setZero();
    for (size_t iv = 0; iv < nv; ++iv)
        for (size_t iu = 0; iu < nu; ++iu)
        {
            size_t iRow = iu + nu * iv;
            for (size_t j = 0; j < npv; ++j)
            {
                T Nvj = gbs::basis_function(v[iv], j, q, size_t{0}, kv);
                for (size_t i = 0; i < npu; ++i)
                    Nref(iRow, i + npu * j) =
                        gbs::basis_function(u[iu], i, p, size_t{0}, ku) * Nvj;
            }
        }

    ASSERT_LT((N - Nref).cwiseAbs().maxCoeff(), 1e-12);
}

// Grid (tensor-product) interpolation via the separable solver (issue #34, PR1):
// (a) the produced poles must equal the previous dense Kronecker solve to ~1e-9,
// and (b) the surface must interpolate the grid at the chosen params.
TEST(tests_bssurf, grid_interp_separable_matches_dense)
{
    using T = double;
    const size_t p = 3, q = 2;
    const std::vector<T> u{0., 0.2, 0.55, 1.};   // nu = 4 (>= p+1)
    const std::vector<T> v{0., 0.4, 1.};         // nv = 3 (>= q+1)
    const size_t nu = u.size(), nv = v.size();
    const auto ku = gbs::build_simple_mult_flat_knots<T>(u, p);
    const auto kv = gbs::build_simple_mult_flat_knots<T>(v, q);

    gbs::points_vector<T, 3> Q(nu * nv); // U-first storage: iu + nu*iv
    for (size_t iv = 0; iv < nv; ++iv)
        for (size_t iu = 0; iu < nu; ++iu)
            Q[iu + nu * iv] = {u[iu], v[iv],
                               0.3 + std::sin(2.0 * u[iu]) * std::cos(1.7 * v[iv])};

    // Separable solver (the function under test).
    auto poles = gbs::build_poles<T, 3>(Q, ku, kv, u, v, p, q);

    // Dense reference: the previous path (full Kronecker matrix + dense LU).
    gbs::MatrixX<T> N(nu * nv, nu * nv);
    gbs::fill_poles_matrix(N, ku, kv, u, v, p, q);
    auto lu = N.partialPivLu();
    gbs::points_vector<T, 3> poles_ref(nu * nv);
    for (int d = 0; d < 3; ++d)
    {
        gbs::VectorX<T> b(nu * nv);
        for (size_t i = 0; i < nu * nv; ++i) b(i) = Q[i][d];
        auto x = lu.solve(b);
        for (size_t i = 0; i < nu * nv; ++i) poles_ref[i][d] = x(i);
    }

    for (size_t i = 0; i < nu * nv; ++i)
        ASSERT_LT(gbs::norm(poles[i] - poles_ref[i]), 1e-9) << "pole " << i;

    // Interpolation property: the surface passes through the grid points.
    gbs::BSSurface<T, 3> srf(poles, ku, kv, p, q);
    for (size_t iv = 0; iv < nv; ++iv)
        for (size_t iu = 0; iu < nu; ++iu)
            ASSERT_LT(gbs::norm(srf.value(u[iu], v[iv]) - Q[iu + nu * iv]), 1e-9)
                << "u=" << u[iu] << " v=" << v[iv];
}

// ===========================================================================
// Coverage edge cases (issue #50): surface constructor validation, out-of-
// domain evaluation and the surface-interpolation argument guards.
// ===========================================================================

// The BSSurface constructor rejects an inconsistent pole count and an invalid
// knot/degree combination in either parametric direction.
TEST(tests_bssurf, ctor_rejects_invalid)
{
    using T = double;
    std::vector<T> kU = {0., 0., 1., 1.}; // clamped degree 1 -> 2 poles
    std::vector<T> kV = {0., 0., 1., 1.};
    std::vector<std::array<T, 3>> poles4 = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {1., 1., 0.}};

    // Wrong pole count (need 2x2 = 4, give 3).
    {
        std::vector<std::array<T, 3>> poles3 = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
        ASSERT_THROW((gbs::BSSurface<T, 3>(poles3, kU, kV, 1, 1)), std::invalid_argument);
    }
    // Invalid U knots (out of order).
    {
        std::vector<T> kU_bad = {0., 0., 2., 1.};
        ASSERT_THROW((gbs::BSSurface<T, 3>(poles4, kU_bad, kV, 1, 1)), std::invalid_argument);
    }
    // Invalid V knots (out of order).
    {
        std::vector<T> kV_bad = {0., 0., 2., 1.};
        ASSERT_THROW((gbs::BSSurface<T, 3>(poles4, kU, kV_bad, 1, 1)), std::invalid_argument);
    }
}

// Evaluating outside the U or V domain throws the matching directional error.
TEST(tests_bssurf, eval_out_of_bounds_throws)
{
    using T = double;
    std::vector<T> kU = {0., 0., 1., 1.};
    std::vector<T> kV = {0., 0., 1., 1.};
    std::vector<std::array<T, 3>> poles = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {1., 1., 0.}};
    gbs::BSSurface<T, 3> srf(poles, kU, kV, 1, 1);

    ASSERT_THROW(srf.value(2.0, 0.5), gbs::OutOfBoundsSurfaceUEval<T>);
    ASSERT_THROW(srf.value(0.5, 2.0), gbs::OutOfBoundsSurfaceVEval<T>);
}

// The constraint-based surface interpolation rejects constraints outside the
// declared bounds and a constraint count that is not a multiple of n_polesv.
TEST(tests_bssurf, surf_interpolation_argument_guards)
{
    using T = double;
    auto cstr = [](T u, T v, const gbs::point<T, 3> &x, size_t du, size_t dv) {
        return std::make_tuple(u, v, x, du, dv);
    };

    // Constraint at u = 2 lies outside the unit-square bounds.
    {
        std::vector<gbs::bss_constraint<T, 3>> Q = {
            cstr(0.0, 0.0, {0., 0., 0.}, 0, 0),
            cstr(2.0, 1.0, {1., 1., 0.}, 0, 0)};
        ASSERT_THROW((gbs::interpolate(Q, size_t{2}, size_t{1}, size_t{1})),
                     std::invalid_argument);
    }
    // 3 constraints is not a multiple of n_polesv = 2 (all within bounds).
    {
        std::vector<gbs::bss_constraint<T, 3>> Q = {
            cstr(0.0, 0.0, {0., 0., 0.}, 0, 0),
            cstr(1.0, 0.0, {1., 0., 0.}, 0, 0),
            cstr(0.0, 1.0, {0., 1., 0.}, 0, 0)};
        ASSERT_THROW((gbs::interpolate(Q, size_t{2}, size_t{1}, size_t{1})),
                     std::length_error);
    }
}

namespace
{
    // Bidegree (p, q) clamped surface with interior knots in both directions.
    gbs::BSSurface<double, 3> make_reduction_test_surface(size_t p, size_t q)
    {
        auto knots = [](size_t d, std::vector<double> inner)
        {
            std::vector<double> k(d + 1, 0.);
            k.insert(k.end(), inner.begin(), inner.end());
            k.insert(k.end(), d + 1, 1.);
            return k;
        };
        auto ku = knots(p, {0.3, 0.6, 0.6});
        auto kv = knots(q, {0.5});
        const size_t nu = ku.size() - p - 1, nv = kv.size() - q - 1;
        gbs::points_vector<double, 3> poles;
        for (size_t j = 0; j < nv; j++)
            for (size_t i = 0; i < nu; i++)
                poles.push_back({double(i), double(j), std::sin(0.9 * i) * std::cos(0.6 * j)});
        return gbs::BSSurface<double, 3>(poles, ku, kv, p, q);
    }

    double sampled_deviation(const gbs::BSSurface<double, 3> &s1, const gbs::BSSurface<double, 3> &s2)
    {
        double d{};
        for (double u : gbs::make_range<double>(0., 1., 101))
            for (double v : gbs::make_range<double>(0., 1., 101))
                d = std::max(d, gbs::norm(s1(u, v) - s2(u, v)));
        return d;
    }
}

// #78: elevating then reducing restores the surface in each direction, and the
// rows stay on one knot vector.
TEST(tests_bssurf, reduceDegree_round_trip)
{
    auto srf = make_reduction_test_surface(3, 2);

    auto s = srf;
    s.increaseDegreeU();
    auto [ok_u, err_u] = s.reduceDegreeU(1e-10);
    ASSERT_TRUE(ok_u);
    ASSERT_LT(err_u, 1e-10);
    ASSERT_EQ(s.degreeU(), 3u);
    ASSERT_TRUE(s.knotsFlatsU() == srf.knotsFlatsU());
    ASSERT_EQ(s.poles().size(), srf.poles().size());
    for (size_t i = 0; i < srf.poles().size(); i++)
        ASSERT_LT(gbs::distance(s.poles()[i], srf.poles()[i]), 1e-10);

    s.increaseDegreeV();
    auto [ok_v, err_v] = s.reduceDegreeV(1e-10);
    ASSERT_TRUE(ok_v);
    ASSERT_EQ(s.degreeV(), 2u);
    ASSERT_TRUE(s.knotsFlatsV() == srf.knotsFlatsV());
    for (size_t i = 0; i < srf.poles().size(); i++)
        ASSERT_LT(gbs::distance(s.poles()[i], srf.poles()[i]), 1e-10);
}

// #78: a non-reducible surface is refused and untouched; with a loose tolerance
// the reported error bounds the actual deviation.
TEST(tests_bssurf, reduceDegree_tolerance)
{
    auto srf = make_reduction_test_surface(3, 2);

    auto refused = srf;
    auto [ok, err] = refused.reduceDegreeU(1e-6);
    ASSERT_FALSE(ok);
    ASSERT_GT(err, 1e-6);
    ASSERT_EQ(refused.degreeU(), 3u);
    ASSERT_TRUE(refused.poles() == srf.poles());
    ASSERT_TRUE(refused.knotsFlatsU() == srf.knotsFlatsU());

    auto [ok_v, err_v] = refused.reduceDegreeV(1e-6);
    ASSERT_FALSE(ok_v);
    ASSERT_TRUE(refused.poles() == srf.poles());
    ASSERT_TRUE(refused.knotsFlatsV() == srf.knotsFlatsV());

    auto reduced = srf;
    auto [ok2, err2] = reduced.reduceDegreeU(10.);
    ASSERT_TRUE(ok2);
    ASSERT_EQ(reduced.degreeU(), 2u);
    ASSERT_LE(sampled_deviation(srf, reduced), err2 * (1. + 1e-12));
    ASSERT_LE(err2, 10.);
}

// Reversed in u, a surface keeps its u ends exactly (see tests_bscurve,
// reverse_keeps_exact_ends).
TEST(tests_bssurf, reverseU_keeps_exact_ends)
{
    const double a = std::numbers::pi, b = 5.497787143782138;
    std::vector<double> ku = {a, a, b, b};
    std::vector<double> kv = {0., 0., 1., 1.};
    gbs::points_vector<double, 3> poles = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 1}};
    gbs::BSSurface<double, 3> srf(poles, ku, kv, 1, 1);
    srf.reverseU();
    ASSERT_EQ(srf.knotsFlatsU().front(), a);
    ASSERT_EQ(srf.knotsFlatsU().back(), b);
    ASSERT_EQ(srf.bounds()[0], a);
    ASSERT_EQ(srf.bounds()[1], b);
    ASSERT_LT(gbs::norm(srf(a, 0.) - poles[1]), 1e-14);

    // a knot an ulp off an end stays inside the u range once mirrored, in order
    const double k1 = 5.2594950837976278, k2 = 14.733684576324601;
    std::vector<double> kn = {k1, k1, std::nextafter(k1, k2), k2, k2};
    gbs::points_vector<double, 3> pn = {{0, 0, 0}, {1, 0, 0}, {2, 0, 1}, {0, 1, 0}, {1, 1, 0}, {2, 1, 1}};
    gbs::BSSurface<double, 3> near(pn, kn, kv, 1, 1);
    near.reverseU();
    ASSERT_TRUE(std::ranges::is_sorted(near.knotsFlatsU()));
    ASSERT_EQ(near.knotsFlatsU().front(), k1);
    ASSERT_EQ(near.knotsFlatsU().back(), k2);
}

// #304: the rows of a surface are trimmed as curves, both ends snapped at the scale of the knots given.
TEST(tests_bssurf, trim_snaps_both_ends_at_the_scale_of_the_surface)
{
    const double k = 0.5 - 1e-13;
    const std::vector<double> ku{-10., -10., k, 1., 1.}; // degree 1, 3 poles
    const std::vector<double> kv{0., 0., 1., 1.};       // degree 1, 2 poles
    gbs::points_vector<double, 3> poles;
    for (int j = 0; j < 2; ++j)
        for (int i = 0; i < 3; ++i)
            poles.push_back({double(i), double(j), double(i % 2)});
    const gbs::BSSurface<double, 3> ref(poles, ku, kv, 1, 1);
    for (double u1 : {-10., -1.})
    {
        CAPTURE(u1);
        auto s = ref;
        s.trimU(u1, 0.5);
        ASSERT_EQ(s.knotsFlatsU(), (std::vector<double>{u1, u1, k, k}));
        ASSERT_EQ(s.poles().size(), 4u);
        // and in v, the surface with its directions exchanged
        auto t = ref;
        t.invertUV();
        t.trimV(u1, 0.5);
        ASSERT_EQ(t.knotsFlatsV(), (std::vector<double>{u1, u1, k, k}));
    }
}

// A trim that leaves nothing (issue #272: a cut snapped onto the knot at the other end, an interval
// without a span) is refused in u and in v, and the surface left as it was: its directions too, which
// trimV exchanges while it works. split_u and split_v refuse a cut on a bound, where a side is empty.
TEST(tests_bssurf, trim_empty_interval_refused)
{
    const std::vector<double> ku = {0., 0., 0., 0., 0.5, 1., 1., 1., 1.}; // degree 3, 5 poles
    const std::vector<double> kv = {2., 2., 2., 3., 4., 4., 4.};          // degree 2, 4 poles
    gbs::points_vector<double, 3> poles;
    for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 5; ++i)
            poles.push_back({double(i), double(j), 0.1 * i * j});
    const gbs::BSSurface<double, 3> ref(poles, ku, kv, 3, 2);
    const double tiny = 4 * std::numeric_limits<double>::epsilon();

    auto same = [&](const auto &s) {
        return s.degreeU() == ref.degreeU() && s.degreeV() == ref.degreeV() && s.knotsFlatsU() == ref.knotsFlatsU() &&
               s.knotsFlatsV() == ref.knotsFlatsV() && s.poles() == ref.poles() && s.bounds() == ref.bounds();
    };

    for (const auto [a, b] : {std::pair{0., tiny}, std::pair{1. - tiny, 1.}, std::pair{0.3, 0.3}, std::pair{0.5, 0.5}, std::pair{1.5, 2.}})
    {
        auto s = ref;
        ASSERT_THROW(s.trimU(a, b), std::invalid_argument);
        ASSERT_TRUE(same(s));
    }
    for (const auto [a, b] : {std::pair{2., 2. + tiny}, std::pair{4. - tiny, 4.}, std::pair{2.6, 2.6}, std::pair{3., 3.}, std::pair{0., 1.}})
    {
        auto s = ref;
        ASSERT_THROW(s.trimV(a, b), std::invalid_argument);
        ASSERT_TRUE(same(s));
    }

    // a rational surface as well
    {
        gbs::points_vector<double, 4> hp;
        for (const auto &q : poles)
            hp.push_back({q[0], q[1], q[2], 1.});
        const gbs::BSSurfaceRational<double, 3> rref(hp, ku, kv, 3, 2);
        auto r = rref;
        ASSERT_THROW(r.trimV(3., 3.), std::invalid_argument);
        ASSERT_EQ(r.degreeU(), 3u);
        ASSERT_EQ(r.knotsFlatsU(), ku);
        ASSERT_EQ(r.knotsFlatsV(), kv);
        ASSERT_EQ(r.poles(), hp);
        ASSERT_EQ(r.bounds(), rref.bounds());
    }

    // a trim that keeps something still works after a refused one
    {
        auto s = ref;
        ASSERT_THROW(s.trimV(3., 3.), std::invalid_argument);
        s.trimV(2.5, 3.5);
        ASSERT_EQ(s.degreeU(), 3u);
        ASSERT_EQ(s.knotsFlatsV().front(), 2.5);
        ASSERT_EQ(s.knotsFlatsV().back(), 3.5);
        ASSERT_LT(gbs::norm(s.value(0.3, 3.) - ref.value(0.3, 3.)), 1e-12);
    }

    ASSERT_THROW(gbs::split_u(ref, 0.), std::invalid_argument);
    ASSERT_THROW(gbs::split_u(ref, 1.), std::invalid_argument);
    ASSERT_THROW(gbs::split_v(ref, 2.), std::invalid_argument);
    ASSERT_THROW(gbs::split_v(ref, 4. - tiny), std::invalid_argument);
    const auto [low, high] = gbs::split_v(ref, 3.);
    ASSERT_LT(gbs::norm(low.value(0.3, 2.5) - ref.value(0.3, 2.5)), 1e-12);
    ASSERT_LT(gbs::norm(high.value(0.3, 3.5) - ref.value(0.3, 3.5)), 1e-12);
}
