#include <doctest_gtest.hpp>
#ifdef GBS_USE_MODULES
    import knots_functions;
#endif
#include <gbs/bscurve.h>
#include <gbs/bscinterp.h>
#include <gbs/bscanalysis.h>
#include <gbs/bssbuild.h>

#include <gbs-render/vtkGbsRender.h>

#include <Eigen/Dense>

#include <algorithm>
#include <random>
const double tol = 1e-7;

#ifdef TEST_PLOT_ON
    const bool PLOT_ON = true;
#else
    const bool PLOT_ON = false;
#endif

using namespace gbs;
TEST(tests_knotsfunctions, insert_knot)
{
    std::vector<double> k = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<std::array<double,3> > poles =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;

    auto c1_3d_dp = gbs::BSCurve<double,3>(poles,k,p);
    auto c1_3d_dp_cp(c1_3d_dp);

    auto check_curve = [&]()
    {
        for (int i = 0; i < 100; i++)
        {
            auto u = i / 99. * k.back();
            auto d = distance(c1_3d_dp.value(u), c1_3d_dp_cp.value(u));
            ASSERT_LT(d, tol);
        }
    };

    c1_3d_dp.insertKnot(0.5,2);
    std::vector<int> mult;
    std::vector<double> knots;
    gbs::unflat_knots(c1_3d_dp.knotsFlats(), mult, knots);
    ASSERT_EQ(mult[1],2);
    check_curve();

    c1_3d_dp.insertKnot(1.5,10);
    gbs::unflat_knots(c1_3d_dp.knotsFlats(), mult, knots);
    ASSERT_EQ(mult[3],2);
    check_curve();

    c1_3d_dp.insertKnot(4.5,1);
    check_curve();


    std::vector<std::array<double,4> > polesW =
    {
        {0.,0.,0.,1.5},
        {0.,1.,0.,1.},
        {1.,1.,0.,1.},
        {1.,1.,1.,1.},
        {1.,1.,2.,1.},
        {3.,1.,1.,1.},
        {0.,4.*0.5,1.*0.5,0.5},
    };

    auto c1_3d_dp_w = gbs::BSCurveRational<double,3>(polesW,k,p);
    auto c1_3d_dp_w_cp(c1_3d_dp_w);
    c1_3d_dp_w.insertKnot(2.5,1);
    for( int i = 0 ; i < 100; i++)
    {
        auto u = i / 99. * 5.;
        auto d = distance(c1_3d_dp_w.value(u),c1_3d_dp_w_cp.value(u));
        ASSERT_LT(d,tol);
    }

    auto c2_3d_dp = gbs::BSCurve<double,3>(poles,k,p);
    auto pt = c2_3d_dp(2.33);
    auto ik = c2_3d_dp.insertKnot(2.33,p);


    if(PLOT_ON) gbs::plot(
        gbs::crv_dsp<double,3,false>{
            .c =&c2_3d_dp,
            .col_crv = {1.,0.,0.},
            .poles_on = true,
            .col_poles = {0.,1.,0.},
            .col_ctrl = {0.,0.,0.},
            .show_curvature=true,
            } // c++20
            ,
        gbs::crv_dsp<double,3,false>{
            .c =&c1_3d_dp,
            .col_crv = {1.,0.,0.},
            .poles_on = true,
            .col_poles = {0.,1.,0.},
            .col_ctrl = {0.,0.,0.},
            .show_curvature=true,
            } // c++20
        );

}

TEST(tests_knotsfunctions, insert_knots)
{
    std::vector<double> k = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<std::array<double,3> > poles =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;

    size_t n_ref = 100;
    auto u = gbs::make_range(k.front(), k.back(), n_ref);
    std::vector<std::array<double,3> > ref_values(n_ref);
    std::transform(
        u.begin(), u.end(),
        ref_values.begin(),
        [&](auto u_){return gbs::eval_value_decasteljau(u_, k, poles, p);}
    );


    // Insert a new knot
    {
        double u_ = 2.3;
        size_t r  = 2;
        auto i = gbs::insert_knots(u_, p, r, k, poles);
        ASSERT_LT(gbs::distance(gbs::eval_value_decasteljau(u_, k, poles, p), poles[i]), 1e-6);
        for (size_t i{}; i < n_ref; i++)
        {
            auto pt = gbs::eval_value_decasteljau(u[i], k, poles, p);
            ASSERT_LT(gbs::distance(pt, ref_values[i]), 1e-6);
        }
    }
    // Increase multiplicity of an existing pole
    {
        double u_ = 4.;
        size_t r  = 1;
        auto i = gbs::insert_knots(u_, p, r, k, poles);
        ASSERT_LT(gbs::distance(gbs::eval_value_decasteljau(u_, k, poles, p), poles[i]), 1e-6);
        for (size_t i{}; i < n_ref; i++)
        {
            auto pt = gbs::eval_value_decasteljau(u[i], k, poles, p);
            ASSERT_LT(gbs::distance(pt, ref_values[i]), 1e-6);
        }
    }
    // Check nothing done if multiplicity is full
    {
        double u_ = 4.;
        size_t r = 3;
        auto n = poles.size();
        auto m = k.size();
        auto i = gbs::insert_knots(u_, p, r, k, poles);
        ASSERT_EQ(n, poles.size());
        ASSERT_EQ(m, k.size());
        ASSERT_LT(gbs::distance(gbs::eval_value_decasteljau(u_, k, poles, p), poles[i]), 1e-6);
        for (size_t i{}; i < n_ref; i++)
        {
            auto pt = gbs::eval_value_decasteljau(u[i], k, poles, p);
            ASSERT_LT(gbs::distance(pt, ref_values[i]), 1e-6);
        }
    }
    // Check nothing done if at begin
    {
        double u_ = k.front();
        size_t r = 1;
        auto n = poles.size();
        auto m = k.size();
        auto i = gbs::insert_knots(u_, p, r, k, poles);
        ASSERT_EQ(n, poles.size());
        ASSERT_EQ(m, k.size());
        ASSERT_LT(gbs::distance(gbs::eval_value_decasteljau(u_, k, poles, p), poles[i]), 1e-6);
        for (size_t i{}; i < n_ref; i++)
        {
            auto pt = gbs::eval_value_decasteljau(u[i], k, poles, p);
            ASSERT_LT(gbs::distance(pt, ref_values[i]), 1e-6);
        }
    }
    // Check nothing done if at end
    {
        double u_ = k.back();
        size_t r = 1;
        auto n = poles.size();
        auto m = k.size();
        auto i = gbs::insert_knots(u_, p, r, k, poles);
        ASSERT_EQ(n, poles.size());
        ASSERT_EQ(m, k.size());
        ASSERT_LT(gbs::distance(gbs::eval_value_decasteljau(u_, k, poles, p), poles[i]), 1e-6);
        for (size_t i{}; i < n_ref; i++)
        {
            auto pt = gbs::eval_value_decasteljau(u[i], k, poles, p);
            ASSERT_LT(gbs::distance(pt, ref_values[i]), 1e-6);
        }
    }
}

TEST(tests_knotsfunctions, refine)
{
    std::vector<double> k = { 0. , 0.1 , 0.4 , 0.8 , 1.};
    std::vector<size_t> m = {6,1,3,2,6};
    auto k_flat = flat_knots(k,m);

    std::vector<double> k_;
    unflat_knots(k_flat,m,k_);
    auto p = m.front()-1;
    auto np= k_flat.size()-p-1;
    std::vector<std::array<double,3> > poles(np);
    std::generate(poles.begin(),poles.end(),[&,a=0.]() mutable
    {
        auto p = std::array<double,3>{1.*cos(a),1.*sin(a),0.3*a};
        a+=2*std::numbers::pi/(np-1.);
        return p; }
    );
    auto c1_3d_dp = gbs::BSCurve<double,3>(poles,k_flat,p);


    auto mult_max = *std::max_element(std::next(m.begin()),std::next(m.end(),-1));

    for(auto i = 1 ; i < k.size()-1; i++)
    {
        if(m[i]!=mult_max)
        {
            for(auto j = 0 ; j < mult_max-m[i]; j++) 
            {
                insert_knot(k[i],p,k_flat,poles);
            }
        }
    }

    ASSERT_EQ(poles.size(), k_flat.size()-p-1);

}

TEST(tests_knotsfunctions, changeBounds)
{
    std::vector<double> k = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<std::array<double,3> > poles =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;

    auto c1_3d_dp = gbs::BSCurve<double,3>(poles,k,p);
    gbs::change_bounds(1.,2.,k);
    auto c2_3d_dp = gbs::BSCurve<double,3>(poles,k,p);

    ASSERT_NEAR(k.front(),1.,knot_eps<double>);
    ASSERT_NEAR(k.back(),2.,knot_eps<double>);

    auto pts = gbs::discretize(c2_3d_dp,20);
    auto [u_max, d_max, d_avg] = gbs::dev_from_points(pts,c1_3d_dp);
    ASSERT_LT(d_max,1.5e-5);
}

TEST(tests_knotsfunctions, increase_deg_Pieg94)
{
    using namespace gbs;
    using T = double;
    const size_t dim{2};

    T ua =0.3;
    T ub=0.7;
    size_t ma = 1;
    size_t mb = 1;
    std::vector<T> U = {0., 0., 0., 0., ua, ub, 1., 1., 1., 1.};
    std::vector<std::array<T,dim> > Pw =
    {
        { 0.0, 0.0},
        {-0.2, 0.5},
        { 0.2, 1.0},
        { 0.8, 1.0},
        { 1.2, 0.5},
        { 1.0, 0.0}
    };
    size_t p = 3;  
    
    auto c1 = gbs::BSCurve<T,dim>(Pw,U,p);

    auto bezier_seg = bezier_segments(c1.knotsFlats(), c1.poles(), c1.degree());

    size_t t{2};
    bezier_seg[0].first = increase_bezier_degree(bezier_seg[0].first,p,t);
    bezier_seg[1].first = increase_bezier_degree(bezier_seg[1].first,p,t);
    bezier_seg[2].first = increase_bezier_degree(bezier_seg[2].first,p,t);

    p+=t;

    auto bez0 = gbs::BSCurve<T,dim>(bezier_seg[0].first,{bezier_seg[0].second.first,bezier_seg[0].second.second},{p+1,p+1},p);
    auto bez1 = gbs::BSCurve<T,dim>(bezier_seg[1].first,{bezier_seg[1].second.first,bezier_seg[1].second.second},{p+1,p+1},p);
    auto bez2 = gbs::BSCurve<T,dim>(bezier_seg[2].first,{bezier_seg[2].second.first,bezier_seg[2].second.second},{p+1,p+1},p);

    std::vector<std::array<T,dim> > Pw_new;
    Pw_new.insert(Pw_new.end(),bezier_seg[0].first.begin(),bezier_seg[0].first.end());
    Pw_new.insert(Pw_new.end(),std::next(bezier_seg[1].first.begin()),bezier_seg[1].first.end());
    Pw_new.insert(Pw_new.end(),std::next(bezier_seg[2].first.begin()),bezier_seg[2].first.end());

    U = flat_knots<T,size_t>({0.,ua,ub,1.},{p+1,p,p,p+1});
    remove_knot(ua, p-(ma+t), U, Pw_new, p);
    remove_knot(ub, p-(mb+t), U, Pw_new, p);
    auto c2 = gbs::BSCurve<T,dim>(Pw_new,U,p);

    auto c3{c1};
    c3.increaseDegree(t);

    if(PLOT_ON)
    {
        plot(
            crv_dsp<T,dim,false>{.c=&c1  ,.poles_on=true, .col_poles={1,0,0}},
            // crv_dsp<T,dim,false>{.c=&bez0,.poles_on=true, .col_poles={0,1,0}},
            // crv_dsp<T,dim,false>{.c=&bez1,.poles_on=true, .col_poles={0,1,0}},
            // crv_dsp<T,dim,false>{.c=&bez2,.poles_on=true, .col_poles={0,1,0}},
            crv_dsp<T,dim,false>{.c=&c3  ,.poles_on=true, .col_poles={0,1,}},
            crv_dsp<T,dim,false>{.c=&c2  ,.poles_on=true, .col_poles={0,0,1}}
        );
    }

}

TEST(tests_knotsfunctions, remove_knot_algo)
{
    // Regression for #59 (A5.8 RemoveCurveKnot): removing a freshly inserted knot
    // num times must return num and the insert+remove round-trip must restore the
    // original U/Pw to ~machine epsilon. Re-enabled once #59 landed; also serves as
    // the A5.8 transcription acceptance check for audit #43.
    using namespace gbs;
    using T = double;
    const size_t dim{3};

    std::vector<T> U = {0., 0., 0., 0.,1, 2, 2, 3, 4, 5., 5., 5., 5.};
    std::vector<std::array<T,dim> > Pw =
    {
        {0.,0.,0.},
        {0.,0.,1.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {2.,1.,2.},
        {0.,4.,1.},
    };
    size_t p = 3;

    // Pre-insertion state: an exact insert+remove round-trip of a freshly inserted
    // knot must restore U and Pw (NURBS Book A5.8, still "to verify" in audit #43).
    const std::vector<T> U0 = U;
    const std::vector<std::array<T,dim>> Pw0 = Pw;

    size_t num{2};
    T u{1.5};
    for(size_t i{}; i<num; i++)
        insert_knot(u, p, U, Pw);

    // After insertion u has multiplicity num: the only basis functions non-zero at u
    // are those over the support window [first, last] (A2.1 find_span/basis, #42/#49).
    auto r = std::distance( U.begin(), std::ranges::upper_bound(U, u) ) -1;
    auto s = multiplicity(u,U);
    auto n = Pw.size();
    auto first = r-p;
    auto last  = r-s;
    for(size_t i{}; i < first; i++)
        ASSERT_DOUBLE_EQ(basis_function(u, i, p, 0, U), 0.);
    for(size_t i= last+1; i < n; i++)
        ASSERT_DOUBLE_EQ(basis_function(u, i, p, 0, U), 0.);

    // Remove the inserted knot num times through the audited A5.8 implementation.
    auto removed = remove_knot(u, p, num, U, Pw, tol);

    // The round-trip restores the original knot vector and poles exactly.
    ASSERT_EQ(removed, num);
    ASSERT_EQ(U.size()-p-1, Pw.size());
    ASSERT_EQ(U, U0);
    ASSERT_EQ(Pw.size(), Pw0.size());
    for(size_t i{}; i<Pw0.size(); ++i)
        ASSERT_LT( gbs::distance(Pw[i], Pw0[i]), tol );
}

TEST(tests_knotsfunctions, remove_knot)
{
    std::vector<double> k = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<std::array<double,3> > poles =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;

    auto c1_3d_dp = gbs::BSCurve<double,3>(poles,k,p);

    double u = 0.5;

    auto insert_func = [&](size_t t)
    {
        for (size_t i{}; i < t; i++)
            insert_knot(u, p, k, poles);
    };

    insert_func(p+2);

    size_t t{2};

    ASSERT_EQ( remove_knot(u,p,t,k,poles,tol), p );

    auto c2_3d_dp = gbs::BSCurve<double,3>(poles,k,p);

    int n = 1000;
    for( int i = 0 ; i < n; i++)
    {
        auto u = i / (n-1.) * 5.;
        auto d =gbs::distance(c1_3d_dp.value(u),c2_3d_dp.value(u));
        ASSERT_LT(d,tol);
    }

}

TEST(tests_knotsfunctions, reparam1)
{
    std::vector<double> k1 = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<std::array<double,3> > poles1 =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;
    auto c1_3d_dp = gbs::BSCurve<double,3>(poles1,k1,p);

    auto n = poles1.size();

    std::vector<double> k2 = {0., 0., 0., 0.5, 1., 2.5, 4, 5., 5., 5.};

    auto u = gbs::make_range(0., 5., n);

    Eigen::MatrixXd N(n, n);
    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = 0; j < n; j++)
        {
            {
                N(i, j) = gbs::basis_function(u[i], j, p,0, k2);
            }
        }
    }
    auto N_inv = N.partialPivLu(); //TODO solve banded system

    gbs::VectorX<double> b(n);
    std::vector<std::array<double, 3>> poles2(n);
    for (int d = 0; d < 3; d++)
    {
        for (int i = 0; i < n; i++)
        {
            b(i) = c1_3d_dp.value(u[i])[d];//Pas top 
        }

        auto x = N_inv.solve(b);
        
        for (int i = 0; i < n; i++)
        {
            poles2[i][d] = x(i);
        }
    }

    auto c2_3d_dp = gbs::BSCurve<double,3>(poles2,k2,p);

}

TEST(tests_knotsfunctions, reparam2)
{
    std::vector<double> k1 = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<std::array<double,3> > poles1 =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;
    auto c1_3d_dp = gbs::BSCurve<double,3>(poles1,k1,p);


    std::vector<double> k2 = {0., 0., 0., 0.5, 1., 2.5, 4, 5., 5., 5.};

    auto n = 1000;
    auto np = poles1.size();
    auto u = gbs::make_range(0., 5., n);

    Eigen::MatrixXd N(n, np);
    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = 0; j < np; j++)
        {
            {
                N(i, j) = gbs::basis_function(u[i], j, p,0, k2);
            }
        }
    }
    // auto N_inv = (N.transpose() * N ).partialPivLu(); //TODO solve banded system
    auto N_inv = N.colPivHouseholderQr();

    gbs::VectorX<double> b(n);
    std::vector<std::array<double, 3>> poles2(np);

    for (int d = 0; d < 3; d++)
    {
        for (int i = 0; i < n; i++)
        {
            b(i) = c1_3d_dp.value(u[i])[d];
        }

        auto x = N_inv.solve(b);
        
        for (int i = 0; i < np; i++)
        {
            poles2[i][d] = x(i);
        }
    }

    auto c2_3d_dp = gbs::BSCurve<double,3>(poles2,k2,p);

}

TEST(tests_knotsfunctions, reparam3)
{
    size_t p = 3;
    std::vector<double> k1 = {0., 0., 0., 0., 1, 2, 3, 4, 5.,5., 5., 5.};

    std::vector<std::array<double,3> > poles1 =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {0.3,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    auto np = poles1.size();
    ASSERT_EQ(k1.size()-p-1,np);

    auto c1_3d_dp = gbs::BSCurve<double,3>(poles1,k1,p);

    // std::vector<double> k2 = {0., 0., 0., 0., 0.5, 1., 2.5, 4, 5., 5., 5., 5.};
    std::vector<double> k2 = {0., 0., 0., 0., 0.5, 1.,2., 2.5,3., 4, 5., 5., 5., 5.};
    // std::vector<double> k2 = {0., 0., 0., 0., 0.5, 1.,1.5, 2.5,3.1, 4, 5., 5., 5., 5.};
    np = k2.size()-p-1;

    auto n = 300;
    auto u = gbs::make_range(0., 5., n);

    Eigen::MatrixXd N(n-2, np-2);
    for (size_t i = 1; i < n-1; i++)
    {
        for (size_t j = 1; j < np-1; j++)
        {
            {
                N(i-1, j-1) = gbs::basis_function(u[i], j, p,0, k2);
            }
        }
    }
    // auto N_inv = (N.transpose() * N ).partialPivLu(); //TODO solve banded system
    auto N_inv = N.colPivHouseholderQr();

    gbs::VectorX<double> b(n-2);
    std::vector<std::array<double, 3>> poles2(np);
    poles2.front() = poles1.front();
    poles2.back() = poles1.back();
    for (int d = 0; d < 3; d++)
    {
        for (int i = 1; i < n-1; i++)
        {
            b(i-1) = c1_3d_dp.value(u[i])[d] - gbs::basis_function(u[i], 0, p,0, k2) * (poles2.front()[d]) - gbs::basis_function(u[i], np-1, p,0, k2) * (poles2.back()[d]);
        }

        auto x = N_inv.solve(b);
        
        for (int i = 1; i < np-1; i++)
        {
            poles2[i][d] = x(i-1);
        }
    }
    auto c2_3d_dp = gbs::BSCurve<double,3>(poles2,k2,p);

    auto d = distance(c1_3d_dp.value(1.),c2_3d_dp.value(0.5));

}

// TEST(tests_knotsfunctions, reparam4)
// {
//     size_t p = 5;
//     std::vector<double> k1 = {0., 0., 0., 0., 0., 0., 1., 1., 1., 1., 1., 1. };

//     std::vector<std::array<double,3> > poles1 =
//     {
//         {0.,0.,0.},
//         {0.,1.,0.},
//         {0.3,1.,0.},
//         {1.,1.,0.},
//         {1.,1.,1.},
//         {1.,1.,2.},
//         {3.,1.,1.},
//         {1.,2.,1.2},
//         {0.,4.,1.},
//     };
//     auto np = poles1.size();
//     ASSERT_EQ(k1.size()-p-1,np);

//     auto c1_3d_dp = gbs::BSCurve(poles1,k1,p);
// /*
//     // std::vector<double> k2 = {0., 0., 0., 0., 0.5, 1., 2.5, 4, 5., 5., 5., 5.};
//     std::vector<double> k2 = {0., 0., 0., 0., 0.5, 1.,2., 2.5,3., 4, 5., 5., 5., 5.};
//     // std::vector<double> k2 = {0., 0., 0., 0., 0.5, 1.,1.5, 2.5,3.1, 4, 5., 5., 5., 5.};
//     np = k2.size()-p-1;

//     auto n = 300;
//     auto u = gbs::make_range(0., 5., n);

//     Eigen::MatrixXd N(n-2, np-2);
//     for (size_t i = 1; i < n-1; i++)
//     {
//         for (size_t j = 1; j < np-1; j++)
//         {
//             {
//                 N(i-1, j-1) = gbs::basis_function(u[i], j, p,0, k2);
//             }
//         }
//     }
//     // auto N_inv = (N.transpose() * N ).partialPivLu(); //TODO solve banded system
//     auto N_inv = N.colPivHouseholderQr();

//     Eigen::VectorX<double> b(n-2);
//     std::vector<std::array<double, 3>> poles2(np);
//     poles2.front() = poles1.front();
//     poles2.back() = poles1.back();
//     for (int d = 0; d < 3; d++)
//     {
//         for (int i = 1; i < n-1; i++)
//         {
//             b(i-1) = c1_3d_dp.value(u[i])[d] - gbs::basis_function(u[i], 0, p,0, k2) * (poles2.front()[d]) - gbs::basis_function(u[i], np-1, p,0, k2) * (poles2.back()[d]);
//         }

//         auto x = N_inv.solve(b);
        
//         for (int i = 1; i < np-1; i++)
//         {
//             poles2[i][d] = x(i-1);
//         }
//     }
//     auto c2_3d_dp = gbs::BSCurve(poles2,k2,p);
// */
//     std::vector<Handle_Geom_Curve> crv_lst;
//     crv_lst.push_back( occt_utils::BSplineCurve( c1_3d_dp ));
//     // crv_lst.push_back( occt_utils::BSplineCurve( c2_3d_dp ));

//     // for(auto c : crv_lst) GeomTools::Dump(c,std::cout);

//     occt_utils::to_iges(crv_lst,"tests/out/reparam4.igs");
// }

TEST(tests_knotsfunctions, surf_knot_insert)
{

    size_t p = 2;
    std::vector<double> k = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    gbs::points_vector_3d_d poles1 =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {0.7,1.,0.},
        {1.,1.3,0.},
        {1.8,1.,0.3},
        {3.,1.,0.},
        {0.,4.,0.},
    };
    gbs::points_vector_3d_d poles2 =
    {
        {0.,0.,1.},
        {0.,1.,1.},
        {1.,1.,1.},
        {1.3,0.4,1.},
        {1.5,0.5,1.},
        {3.,1.,1.5},
        {2.,4.,1.},
    };
    gbs::points_vector_3d_d poles3 =
    {
        {0.,0.,2.},
        {0.,1.,2.},
        {0.5,1.,2.},
        {1.,1.,2.5},
        {1.5,1.,2.5},
        {3.,1.,2.},
        {1.,4.,2.},
    };
    gbs::BSCurve3d_d c1(poles1,k,p);
    gbs::BSCurve3d_d c2(poles2,k,p);
    gbs::BSCurve3d_d c3(poles3,k,p);
    gbs::BSCurve3d_d sp({{1.5,1.5,0.},{1.5,1.5,3.}},{0.,0.,3.,3.},1);

    std::list<gbs::BSCurveGeneral<double,3,false>*> bs_lst = {&c1,&c2,&c3};
    auto s = gbs::loft( bs_lst , sp);
    auto s1{s};

    auto u = 2.3;
    auto v = 0.33;

    auto pt_check = s(u,v);

    // s.insertKnotU(u,2); 
    // s.insertKnotV(v);

    auto pt = s(u,v);
    // gbs::plot(s,s1);
    BSCurve<double, 3> c{s.polesU(2), s.knotsFlatsU(), s.degreeU()};
    // BSCurve<double, 3> c{s.polesV(2), s.knotsFlatsV(), s.degreeV()};
    // c.changeBounds(0, 1);
    // std::cerr << c(0.5)[0] << " " << c(0.5)[1] << " " << c(0.5)[2];
    if(PLOT_ON) gbs::plot(c,s,s1,gbs::make_actor(points_vector<double,3>{pt_check},25.));
    // gbs::plot(
    //     gbs::crv_dsp<double, 3, false>{
    //         .c = &c});

    // ASSERT_LT(distance(pt,pt_check ),tol);

}

TEST(tests_knotsfunctions, bezier_segments)
{
    using T = double;
    using namespace gbs;
    using namespace std;
    const size_t dim{3};

    vector<T> k = {0., 0., 0., 1, 2, 2, 4, 5., 5., 5.};
    vector<array<T,dim> > poles =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;
    auto crv = gbs::BSCurve<double,3>(poles,k,p);

    // Split bezier
    auto bezier_seg = bezier_segments(k, poles, p);

    vector<BSCurve<T,dim>> c_lst(bezier_seg.size());
    transform(bezier_seg.begin(), bezier_seg.end(),c_lst.begin(),
        [p](const auto &pa){
            return BSCurve<T,dim>{pa.first, {pa.second.first, pa.second.second},{p+1,p+1},p};
        }
    );

    ranges::for_each( c_lst, [&crv](const auto &seg){
        auto [u1, u2] = seg.bounds();
        ASSERT_LT(norm(crv(u1)-seg(u1)), tol);
        ASSERT_LT(norm(crv(u2)-seg(u2)), tol);
    });

    if(PLOT_ON)
    {
        vector<crv_dsp<T,dim,false>> d_lst(c_lst.size());
        srand( (unsigned)time( NULL ) );
        transform(c_lst.begin(), c_lst.end(),d_lst.begin(),
        [](const auto &c){
            return crv_dsp<T,dim,false>{
                .c =&c,
                .col_crv = {(T) rand()/RAND_MAX,(T) rand()/RAND_MAX,(T) rand()/RAND_MAX},
                .poles_on = true,
                .col_poles = {0.,1.,0.},};
        });
        plot(d_lst);
    }

}

TEST(tests_knotsfunctions, increase_bezier_degree)
{
    using T = double;
    using namespace gbs;
    using namespace std;
    const size_t dim{3};

    vector<array<T,dim> > poles =
    {
        {0.,0.,0.2},
        {0.,1.,0.2},
        {1.,1.,0.2},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
    };
    size_t p = 5;
    size_t t = 3;

    auto poles_t = increase_bezier_degree(poles, p, t);

    BSCurve<T,dim> c1{poles,{0.,1.},{p+1,p+1},p};
    BSCurve<T,dim> c2{poles_t,{0.,1.},{p+t+1,p+t+1},p+t};
    BSCurveRational<T,dim-1> c1r{poles,{0.,1.},{p+1,p+1},p};
    BSCurveRational<T,dim-1> c2r{poles_t,{0.,1.},{p+t+1,p+t+1},p+t};

    for(int i{}; i < 100; i++)
    {
        T u = i / 99.;
        ASSERT_LT(norm(c1(u)-c2(u)), tol);
        ASSERT_LT(norm(c1r(u)-c2r(u)), tol);
    }

    if(PLOT_ON)
    {
        crv_dsp<T,dim,false> d_c1{
            .c =&c1,
            .col_crv = {1.,0.,0.},
            .poles_on = true,
            .col_poles = {1.,0.,0.},
        };
        crv_dsp<T,dim,false> d_c2{
            .c =&c2,
            .col_crv = {0.,0.,1.},
            .poles_on = true,
            .col_poles = {0.,0.,1.},
        };
        plot(d_c1, d_c2);

        crv_dsp<T,dim-1,true> d_c1r{
            .c =&c1r,
            .col_crv = {1.,0.,0.},
            .poles_on = true,
            .col_poles = {1.,0.,0.},
        };
        crv_dsp<T,dim-1,true> d_c2r{
            .c =&c2r,
            .col_crv = {0.,0.,1.},
            .poles_on = true,
            .col_poles = {0.,0.,1.},
        };
        plot(d_c1r, d_c2r);
    }
}

TEST(tests_knotsfunctions, increase_degree)
{
    using T = double;
    using namespace gbs;
    using namespace std;
    const size_t dim{3};

    vector<T> k = {0., 0., 0., 1, 2, 2, 4, 5., 5., 5.};
    vector<array<T,dim> > poles =
    {
        {0.,0.,0.},
        {0.,1.,0.},
        {1.,1.,0.},
        {1.,1.,1.},
        {1.,1.,2.},
        {3.,1.,1.},
        {0.,4.,1.},
    };
    size_t p = 2;
    auto crv1 = gbs::BSCurve<double,3>(poles,k,p);
    auto crv2 = gbs::BSCurve<double,3>(poles,k,p);
    size_t t = 3;
    crv1.increaseDegree(t);

    ASSERT_EQ(crv1.degree(),p+t);

    size_t np = 1000;
    for(size_t i{}; i < np; i++)
    {
        T u = 5. * i / (np-1.);
        ASSERT_LT( distance(crv1(u),crv2(u)), std::numeric_limits<T>::epsilon()*100);
    }
  
    if(PLOT_ON){
        crv_dsp<T,dim,false> d_c1{
            .c =&crv1,
            .col_crv = {1.,0.,0.},
            .poles_on = true,
            .col_poles = {1.,0.,0.},
        };
        crv_dsp<T,dim,false> d_c2{
            .c =&crv2,
            .col_crv = {0.,0.,1.},
            .poles_on = true,
            .col_poles = {0.,0.,1.},
        };
        plot( d_c1, d_c2 );
    }
}

namespace
{
    // Degree-p clamped curve with interior knots of multiplicity 1 and 2 and a
    // non-planar control net: generically NOT reducible.
    gbs::BSCurve<double, 3> make_reduction_test_curve(size_t p)
    {
        std::vector<double> k(p + 1, 0.);
        for (double u : {0.2, 0.45, 0.45, 0.7, 0.9})
            k.push_back(u);
        k.insert(k.end(), p + 1, 1.);
        const size_t n = k.size() - p - 1;
        gbs::points_vector<double, 3> poles(n);
        for (size_t i = 0; i < n; i++)
            poles[i] = {double(i), std::sin(1.3 * i), std::cos(0.7 * i) + 0.1 * i * i};
        return gbs::BSCurve<double, 3>(poles, k, p);
    }

    template <typename Crv>
    double sampled_deviation(const Crv &c1, const Crv &c2)
    {
        double d{};
        for (double u : gbs::make_range<double>(0., 1., 2001))
            d = std::max(d, gbs::norm(c1.value(u) - c2.value(u)));
        return d;
    }
}

// #78: Bezier degree reduction (Eqs. 5.41/5.42) inverts degree elevation exactly.
TEST(tests_knotsfunctions, reduce_bezier_degree_inverts_elevation)
{
    for (size_t p : {1, 2, 3, 4, 5})
    {
        std::vector<std::array<double, 2>> P(p + 1);
        for (size_t i = 0; i <= p; i++)
            P[i] = {std::cos(1.1 * i), std::sin(0.9 * i) + i};
        auto Q = gbs::reduce_bezier_degree(gbs::increase_bezier_degree(P, p, 1));
        CAPTURE(p);
        ASSERT_EQ(Q.size(), P.size());
        for (size_t i = 0; i <= p; i++)
            ASSERT_LT(gbs::distance(Q[i], P[i]), 1e-12);
    }
}

// #78: elevating then reducing restores the original curve (knots and poles).
TEST(tests_knotsfunctions, reduce_degree_round_trip)
{
    for (size_t p : {2, 3, 4, 5})
    {
        auto crv = make_reduction_test_curve(p);
        auto elevated = crv;
        elevated.increaseDegree();
        auto [ok, err] = elevated.reduceDegree(1e-10);
        CAPTURE(p);
        ASSERT_TRUE(ok);
        ASSERT_LT(err, 1e-10);
        ASSERT_EQ(elevated.degree(), p);
        ASSERT_TRUE(elevated.knotsFlats() == crv.knotsFlats());
        ASSERT_EQ(elevated.poles().size(), crv.poles().size());
        for (size_t i = 0; i < crv.poles().size(); i++)
            ASSERT_LT(gbs::distance(elevated.poles()[i], crv.poles()[i]), 1e-10);
    }
}

// #78: a genuinely degree-p curve is refused within a tight tolerance and left
// untouched; with a loose tolerance it is reduced and the reported error bounds
// the actual deviation.
TEST(tests_knotsfunctions, reduce_degree_tolerance)
{
    for (size_t p : {2, 3, 4})
    {
        auto crv = make_reduction_test_curve(p);
        CAPTURE(p);

        auto refused = crv;
        auto [ok, err] = refused.reduceDegree(1e-6);
        ASSERT_FALSE(ok);
        ASSERT_GT(err, 1e-6);
        ASSERT_EQ(refused.degree(), p);
        ASSERT_TRUE(refused.knotsFlats() == crv.knotsFlats());
        ASSERT_TRUE(refused.poles() == crv.poles());

        // Several tolerances, so that simple knots get fully removed (target
        // multiplicity 0) or kept: the bound must hold in every case.
        for (double t : {0.5, 2., 10.})
        {
            auto reduced = crv;
            auto [ok2, err2] = reduced.reduceDegree(t);
            CAPTURE(t);
            ASSERT_LE(sampled_deviation(crv, reduced), (ok2 ? err2 : 0.) * (1. + 1e-12));
            ASSERT_EQ(reduced.degree(), ok2 ? p - 1 : p);
            if (ok2)
                ASSERT_LE(err2, t);
        }
        auto reduced = crv;
        ASSERT_TRUE(reduced.reduceDegree(10.).first);
    }
}

// #78: a cubic that is really a quadratic reduces with its interior knots
// removed down to the quadratic's continuity.
TEST(tests_knotsfunctions, reduce_degree_removes_knots)
{
    auto quad = make_reduction_test_curve(2);
    auto cubic = quad;
    cubic.increaseDegree();
    // interior multiplicities after elevation are s+1; Bezier decomposition of
    // the reduced curve must be cleaned back to s
    auto [U, M] = gbs::knots_and_mults(cubic.knotsFlats());
    ASSERT_EQ(M[1], 2u);
    cubic.reduceDegree(1e-10);
    auto [U2, M2] = gbs::knots_and_mults(cubic.knotsFlats());
    ASSERT_TRUE(U2 == U);
    ASSERT_EQ(M2[1], 1u);
    ASSERT_EQ(M2[2], 2u);
}

TEST(tests_knotsfunctions, reduce_degree_needs_degree_2)
{
    gbs::BSCurve<double, 2> line({{0., 0.}, {1., 1.}}, {0., 0., 1., 1.}, 1);
    ASSERT_THROW(line.reduceDegree(1.), std::invalid_argument);
}

namespace
{
    // Degree-p clamped curve in two pieces: the knot 0.5 has the multiplicity p+1, and the
    // poles on each side of it differ. A simple knot before the break, a double one after.
    std::vector<double> broken_curve_knots(size_t p)
    {
        std::vector<double> k(p + 1, 0.);
        k.push_back(0.3);
        k.insert(k.end(), p + 1, 0.5);
        k.push_back(0.8);
        if (p >= 2)
            k.push_back(0.8);
        k.insert(k.end(), p + 1, 1.);
        return k;
    }

    gbs::BSCurve<double, 3> make_broken_curve(size_t p)
    {
        const auto k = broken_curve_knots(p);
        const size_t n = k.size() - p - 1;
        gbs::points_vector<double, 3> poles(n);
        for (size_t i = 0; i < n; i++)
            poles[i] = {double(i), std::sin(1.3 * i), std::cos(0.7 * i) + 0.1 * i * i};
        return gbs::BSCurve<double, 3>(poles, k, p);
    }
}

// #297: the Bezier segments on each side of a knot of multiplicity p+1 keep their own end pole.
TEST(tests_knotsfunctions, bezier_segments_of_a_broken_curve)
{
    for (size_t p : {1, 2, 3, 4})
    {
        CAPTURE(p);
        const auto crv = make_broken_curve(p);
        const auto segs = gbs::bezier_segments(crv.knotsFlats(), crv.poles(), p);
        ASSERT_EQ(segs.size(), 4u);
        const std::vector<double> ends{0., 0.3, 0.5, 0.8, 1.};
        for (size_t s = 0; s < segs.size(); s++)
        {
            ASSERT_EQ(segs[s].first.size(), p + 1);
            ASSERT_EQ(segs[s].second.first, ends[s]);
            ASSERT_EQ(segs[s].second.second, ends[s + 1]);
            const gbs::BSCurve<double, 3> seg{segs[s].first, {ends[s], ends[s + 1]}, {p + 1, p + 1}, p};
            for (double x : {0.01, 0.25, 0.5, 0.75, 0.99})
            {
                const double u = ends[s] + x * (ends[s + 1] - ends[s]);
                ASSERT_LT(gbs::distance(seg(u), crv(u)), 1e-12);
            }
        }
        // continuous at 0.3 and 0.8, in two pieces at 0.5
        ASSERT_LT(gbs::distance(segs[0].first.back(), segs[1].first.front()), 1e-12);
        ASSERT_GT(gbs::distance(segs[1].first.back(), segs[2].first.front()), 0.1);
        ASSERT_LT(gbs::distance(segs[2].first.back(), segs[3].first.front()), 1e-12);
    }
}

// #297: a multiplicity above p+1, or poles that do not match the knots, are refused.
TEST(tests_knotsfunctions, bezier_segments_refuses_invalid_knots)
{
    const std::vector<std::array<double, 2>> poles(7, {0., 0.});
    ASSERT_THROW(gbs::bezier_segments(std::vector<double>{0., 0., 0., 1., 1., 1., 1., 2., 2., 2.}, poles, 2),
                 std::invalid_argument);
    // 6 poles where these knots of degree 2 take 5
    ASSERT_THROW(gbs::bezier_segments(std::vector<double>{0., 0., 0., 1., 1., 2., 2., 2.},
                                      std::vector<std::array<double, 2>>(6, {0., 0.}), 2),
                 std::invalid_argument);
}

// #297: degree elevation of a curve in two pieces returned never, or crashed.
TEST(tests_knotsfunctions, increase_degree_of_a_broken_curve)
{
    for (size_t p : {1, 2, 3, 4})
        for (size_t t : {1, 2, 3})
        {
            CAPTURE(p);
            CAPTURE(t);
            const auto crv = make_broken_curve(p);
            auto elevated = crv;
            elevated.increaseDegree(t);
            ASSERT_EQ(elevated.degree(), p + t);
            // every multiplicity grows by t: the continuity of the curve is unchanged
            const auto [U, M] = gbs::knots_and_mults(crv.knotsFlats());
            const auto [U2, M2] = gbs::knots_and_mults(elevated.knotsFlats());
            ASSERT_TRUE(U2 == U);
            for (size_t i = 0; i < M.size(); i++)
                ASSERT_EQ(M2[i], M[i] + t);
            ASSERT_LT(sampled_deviation(crv, elevated), 1e-12);
        }
}

TEST(tests_knotsfunctions, increase_degree_of_a_broken_rational_curve)
{
    const size_t p = 2;
    const auto k = broken_curve_knots(p);
    const size_t n = k.size() - p - 1;
    gbs::points_vector<double, 4> poles(n);
    for (size_t i = 0; i < n; i++)
    {
        const double w = 1. + 0.3 * (i % 3);
        poles[i] = {w * double(i), w * std::sin(1.3 * i), w * std::cos(0.7 * i), w};
    }
    const gbs::BSCurveRational<double, 3> crv(poles, k, p);
    auto elevated = crv;
    elevated.increaseDegree(2);
    ASSERT_EQ(elevated.degree(), p + 2);
    ASSERT_LT(sampled_deviation(crv, elevated), 1e-12);
}

// #303: degree elevation of a curve with two close interior knots moved the curve: the knots
// removed after the elevation of the Bezier segments divided by the gap between them.
TEST(tests_knotsfunctions, increase_degree_with_close_knots)
{
    // the case of the issue: degree 6, knots 0.4 and 0.4 + h
    for (double h : {1e-1, 1e-3, 1e-6, 1e-7, 1e-8, 1e-9, 1e-12})
    {
        CAPTURE(h);
        const size_t p = 6;
        gbs::points_vector<double, 2> poles;
        for (size_t i = 0; i < p + 3; i++)
            poles.push_back({double(i), double(i % 2)});
        std::vector<double> k(p + 1, 0.);
        k.push_back(0.4);
        k.push_back(0.4 + h);
        k.insert(k.end(), p + 1, 1.);
        const gbs::BSCurve<double, 2> crv(poles, k, p);
        auto elevated = crv;
        elevated.increaseDegree();
        ASSERT_LT(sampled_deviation(crv, elevated), 1e-13);
    }
    // degrees 1 to 9, elevated by 1 to 3, the close knots of multiplicities 1 to p, a break or not;
    // sampled across the close knots too
    std::mt19937 gen(303);
    std::uniform_real_distribution<double> coord(-1., 1.);
    for (size_t p : {1, 2, 3, 5, 6, 9})
        for (size_t t : {1, 2, 3})
            for (double h : {1e-3, 1e-9, 1e-12})
                for (size_t m1 : {size_t{1}, p})
                    for (size_t m2 : {size_t{1}, std::max<size_t>(1, p - 1)})
                        for (bool brk : {false, true})
                        {
                            CAPTURE(p);
                            CAPTURE(t);
                            CAPTURE(h);
                            CAPTURE(m1);
                            CAPTURE(m2);
                            CAPTURE(brk);
                            std::vector<double> k(p + 1, 0.);
                            k.insert(k.end(), m1, 0.4);
                            k.insert(k.end(), m2, 0.4 + h);
                            if (brk)
                                k.insert(k.end(), p + 1, 0.7);
                            k.insert(k.end(), p + 1, 1.);
                            gbs::points_vector<double, 3> poles(k.size() - p - 1);
                            for (auto &q : poles)
                                q = {coord(gen), coord(gen), coord(gen)};
                            const gbs::BSCurve<double, 3> crv(poles, k, p);
                            auto elevated = crv;
                            elevated.increaseDegree(t);
                            const auto [U, M] = gbs::knots_and_mults(crv.knotsFlats());
                            const auto [U2, M2] = gbs::knots_and_mults(elevated.knotsFlats());
                            ASSERT_TRUE(U2 == U);
                            for (size_t i = 0; i < M.size(); i++)
                                ASSERT_EQ(M2[i], M[i] + t);
                            double d = sampled_deviation(crv, elevated);
                            for (double u : gbs::make_range<double>(0.4 - h, 0.4 + 2. * h, 101))
                                d = std::max(d, gbs::norm(crv.value(u) - elevated.value(u)));
                            ASSERT_LT(d, 1e-13);
                        }
    // degrees 7 to 10 without close knots, simple or multiple: the removals of a knot are many, with
    // a_i all alike; solving the whole chain one way (the stable side of a_i = 1/2) moved such curves
    // by up to 2e-4
    for (size_t p : {7, 8, 9, 10})
        for (size_t t : {1, 2, 3})
            for (int c = 0; c < 10; c++)
            {
                CAPTURE(p);
                CAPTURE(t);
                CAPTURE(c);
                std::uniform_real_distribution<double> unit(0., 1.);
                std::vector<double> k(p + 1, 0.);
                const int n_k = 2 + c % 5;
                for (int i = 1; i <= n_k; i++)
                    k.insert(k.end(), c < 5 ? 1 : 1 + gen() % p, (i + 0.4 * (unit(gen) - 0.5)) / (n_k + 1));
                k.insert(k.end(), p + 1, 1.);
                gbs::points_vector<double, 3> poles(k.size() - p - 1);
                for (auto &q : poles)
                    q = {coord(gen), coord(gen), coord(gen)};
                const gbs::BSCurve<double, 3> crv(poles, k, p);
                auto elevated = crv;
                elevated.increaseDegree(t);
                ASSERT_LT(sampled_deviation(crv, elevated), 2e-13);
            }
    // a rational curve and a surface take the same path
    {
        const size_t p = 5;
        std::vector<double> k(p + 1, 0.);
        k.push_back(0.4);
        k.push_back(0.4 + 1e-9);
        k.insert(k.end(), p + 1, 1.);
        const size_t n = k.size() - p - 1;
        gbs::points_vector<double, 4> wp(n);
        for (size_t i = 0; i < n; i++)
        {
            const double w = 1. + 0.3 * (i % 3);
            wp[i] = {w * double(i), w * double(i % 2), w * std::cos(0.7 * i), w};
        }
        const gbs::BSCurveRational<double, 3> rational(wp, k, p);
        auto elevated = rational;
        elevated.increaseDegree();
        ASSERT_LT(sampled_deviation(rational, elevated), 1e-13);

        gbs::points_vector<double, 3> sp;
        for (size_t j = 0; j < 3; j++)
            for (size_t i = 0; i < n; i++)
                sp.push_back({double(i), double(j), double((i + j) % 2)});
        const gbs::BSSurface<double, 3> srf(sp, k, {0., 0., 0., 1., 1., 1.}, p, 2);
        auto raised = srf;
        raised.increaseDegreeU();
        double d{};
        for (double u : gbs::make_range<double>(0., 1., 1001))
            for (double v : {0., 0.3, 1.})
                d = std::max(d, gbs::norm(srf(u, v) - raised(u, v)));
        ASSERT_LT(d, 1e-13);
    }
}

// #297: curves brought to one degree and one knot vector, a curve in two pieces among them.
TEST(tests_knotsfunctions, unify_curves_with_a_broken_curve)
{
    const auto broken = make_broken_curve(2);
    const auto smooth = make_reduction_test_curve(4);
    std::vector<gbs::BSCurve<double, 3>> curves{broken, smooth};
    gbs::unify_curves(curves);
    ASSERT_EQ(curves[0].degree(), 4u);
    ASSERT_EQ(curves[1].degree(), 4u);
    ASSERT_TRUE(curves[0].knotsFlats() == curves[1].knotsFlats());
    ASSERT_LT(sampled_deviation(broken, curves[0]), 1e-12);
    ASSERT_LT(sampled_deviation(smooth, curves[1]), 1e-12);
}

// #297: the break is given inside the knots only. A first knot of multiplicity p (knots not
// clamped) facing a clamped curve is left as it was: no pole read before the first one.
// (unify_curves refuses knots that are not clamped, in its degree elevation.)
TEST(tests_knotsfunctions, unify_knots_end_knot_of_multiplicity_p)
{
    const gbs::points_vector<double, 3> poles{{0., 0., 0.}, {1., 1., 0.}, {2., 1., 0.}, {3., 0., 0.}};
    const gbs::BSCurve<double, 3> open(poles, std::vector<double>{0., 0., 0., 0.5, 1., 1., 1., 1.}, 3);
    const gbs::BSCurve<double, 3> clamped(poles, std::vector<double>{0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    std::vector infos{open.info(), clamped.info()};
    gbs::unify_knots(infos);
    ASSERT_TRUE(std::get<1>(infos[0]) == open.knotsFlats());
    ASSERT_TRUE(std::get<0>(infos[0]) == open.poles());
    // the clamped curve received the knot 0.5
    ASSERT_EQ(std::get<0>(infos[1]).size(), 5u);

    std::vector<gbs::BSCurve<double, 3>> curves{open, clamped};
    ASSERT_THROW(gbs::unify_curves(curves), std::invalid_argument);
}

// #297: a knot a few ulps from the break (one knot of multiplicity 2 within knot_eps, two knots
// by their values): the curves keep their shape and end with the same knots.
TEST(tests_knotsfunctions, unify_curves_break_next_to_a_near_knot)
{
    const size_t p = 3;
    const double near = 0.5 + 1e-14;
    ASSERT_NE(near, 0.5);
    const std::vector<double> k{0., 0., 0., 0., 0.5, near, 1., 1., 1., 1.};
    gbs::points_vector<double, 3> poles(k.size() - p - 1);
    for (size_t i = 0; i < poles.size(); i++)
        poles[i] = {double(i), std::sin(1.3 * i), std::cos(0.7 * i)};
    const gbs::BSCurve<double, 3> smooth(poles, k, p);

    const std::vector<double> kb{0., 0., 0., 0., 0.5, 0.5, 0.5, 0.5, 1., 1., 1., 1.};
    gbs::points_vector<double, 3> poles_b(kb.size() - p - 1);
    for (size_t i = 0; i < poles_b.size(); i++)
        poles_b[i] = {double(i), std::cos(1.1 * i), 2.};
    const gbs::BSCurve<double, 3> broken(poles_b, kb, p);

    for (bool broken_first : {false, true})
    {
        CAPTURE(broken_first);
        std::vector<gbs::BSCurve<double, 3>> curves{broken_first ? broken : smooth, broken_first ? smooth : broken};
        gbs::unify_curves(curves);
        ASSERT_TRUE(curves[0].knotsFlats() == curves[1].knotsFlats());
        ASSERT_LT(sampled_deviation(broken_first ? broken : smooth, curves[0]), 1e-10);
        ASSERT_LT(sampled_deviation(broken_first ? smooth : broken, curves[1]), 1e-10);
    }
}

// #297: elevating then reducing a curve in two pieces restores it, the break included.
TEST(tests_knotsfunctions, reduce_degree_of_a_broken_curve)
{
    for (size_t p : {2, 3, 4})
    {
        CAPTURE(p);
        const auto crv = make_broken_curve(p);
        auto elevated = crv;
        elevated.increaseDegree();
        auto [ok, err] = elevated.reduceDegree(1e-10);
        ASSERT_TRUE(ok);
        ASSERT_LT(err, 1e-10);
        ASSERT_EQ(elevated.degree(), p);
        ASSERT_TRUE(elevated.knotsFlats() == crv.knotsFlats());
        ASSERT_EQ(elevated.poles().size(), crv.poles().size());
        for (size_t i = 0; i < crv.poles().size(); i++)
            ASSERT_LT(gbs::distance(elevated.poles()[i], crv.poles()[i]), 1e-10);
    }
}

TEST(tests_knotsfunctions, simple_mult_flat_knots_even)
{
    // the interior knots spread evenly: the last span was twice as long (j / (n - p + 1))
    const auto k = gbs::build_simple_mult_flat_knots<double>(0., 1., 6, 2);
    const std::vector<double> expected{0., 0., 0., 0.25, 0.5, 0.75, 1., 1., 1.};
    ASSERT_EQ(k.size(), expected.size());
    for (size_t i = 0; i < k.size(); ++i)
        ASSERT_NEAR(k[i], expected[i], 1e-15);
    const auto k2 = gbs::build_simple_mult_flat_knots<double>(2., 5., 4, 3);
    ASSERT_EQ(k2, (std::vector<double>{2., 2., 2., 2., 5., 5., 5., 5.}));
}

// The ends of the knots moved onto the bounds asked for exactly, as the bounds of the curve or
// surface are: with parameters of a few hundreds, k1 + (k2 - k1) * 1 missed k2 by an ulp (beyond
// knot_eps) in some draws, depending on the contraction of the expression into an FMA.
TEST(tests_knotsfunctions, change_bounds_ends_exact)
{
    std::mt19937 g{3};
    std::uniform_real_distribution<double> d{0., 1.};
    for (int i = 0; i < 2000; ++i)
    {
        const double k1 = 100. + 900. * d(g), k2 = k1 + 50. + 500. * d(g);
        std::vector<double> k{0., 0., 0., 0., 1., 2., 3., 3., 3., 3.};
        gbs::change_bounds(k1, k2, k);
        ASSERT_EQ(k.front(), k1);
        ASSERT_EQ(k.back(), k2);
        ASSERT_TRUE(std::ranges::is_sorted(k));
        gbs::BSCurve<double, 2> c{{{0., 0.}, {1., 1.}, {2., 0.}, {3., 1.}, {4., 0.}, {5., 1.}}, {0., 0., 0., 0., 1., 2., 3., 3., 3., 3.}, 3};
        c.changeBounds(k1, k2);
        ASSERT_EQ(c.knotsFlats().back(), c.bounds()[1]);
        ASSERT_NO_THROW(c.value(k2));
    }
}
