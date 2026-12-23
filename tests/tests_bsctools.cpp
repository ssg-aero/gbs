#include <doctest_gtest.hpp>
#include <gbs/bsctools.h>
#include <gbs/bscbuild.h>
#include <gbs-render/vtkGbsRender.h>

using gbs::operator-;
using gbs::operator+;

#ifdef TEST_PLOT_ON
    const bool PLOT_ON = true;
#else
    const bool PLOT_ON = false;
#endif

TEST(tests_bsctools, trim)
{
    std::vector<double> k = {0., 0., 0., 1. / 4., 1. / 4., 1. / 2., 1. / 2., 3. / 4., 3. / 4., 1., 1., 1.};
    auto wi = sqrt(2.) / 2.;
    auto r = 1.23;
    std::vector<std::array<double, 4>> poles =
        {
            {r, 0., 0., 1.},
            {wi * r, wi * r, 0., wi},
            {0., r, 0., 1.},
            {-wi * r, wi * r, 0., wi},
            {-r, 0., 0., 1.},
            {-wi * r, -wi * r, 0., wi},
            {0., -r, 0., 1.},
            {wi * r, -wi * r, 0., wi},
            {r, 0., 0., 1.},
        };

    size_t p = 2;


    auto c1_3d_dp_ref = gbs::BSCurveRational<double, 3>(poles, k, p);

    gbs::trim(p, k, poles, 0., 3. / 8.);
    gbs::trim(p, k, poles, 0.1, 3. / 8.);

    auto c1_3d_dp = gbs::BSCurveRational<double, 3>(poles, k, p);

    ASSERT_TRUE(gbs::distance(c1_3d_dp.begin(),c1_3d_dp_ref(0.1)) < 1e-6);
    ASSERT_TRUE(gbs::distance(c1_3d_dp.end(),c1_3d_dp_ref(3. / 8.)) < 1e-6);

}

// A cut within knot_eps of a knot is made at that knot; on the knot at the other end of the curve, it left
// p + 1 knots and no pole, without an error (issue #272). Such a trim is refused, and the curve kept.
TEST(tests_bsctools, trim_empty_interval_refused)
{
    const size_t p = 3;
    const std::vector<double> knots{0., 0., 0., 0., 0.2, 0.4, 0.6, 0.8, 1., 1., 1., 1.};
    std::vector<std::array<double, 2>> poles;
    for (int i = 0; i < 8; ++i)
        poles.push_back({double(i), double(i % 2)});
    const double tiny = 4 * std::numeric_limits<double>::epsilon(); // well below knot_eps
    ASSERT_LT(tiny, gbs::knot_eps<double>);

    {
        auto k = knots;
        auto q = poles;
        ASSERT_THROW(gbs::trim_end(p, k, q, tiny), std::invalid_argument);
        ASSERT_THROW(gbs::trim_end(p, k, q, 0.), std::invalid_argument);
        ASSERT_THROW(gbs::trim_end(p, k, q, -0.1), std::invalid_argument);
        ASSERT_THROW(gbs::trim_begin(p, k, q, 1. - tiny), std::invalid_argument);
        ASSERT_THROW(gbs::trim_begin(p, k, q, 1.), std::invalid_argument);
        ASSERT_THROW(gbs::trim_begin(p, k, q, 1.1), std::invalid_argument);
        ASSERT_EQ(k, knots);
        ASSERT_EQ(q, poles);
    }

    // the curve: knots, poles and bounds as before a refused trim
    const gbs::BSCurve<double, 2> ref{poles, knots, p};
    for (const auto [u1, u2] : {std::pair{0., tiny},       // at the first knot
                                std::pair{1. - tiny, 1.},  // at the last one
                                std::pair{0.4, 0.4},       // on an inner knot
                                std::pair{0.3, 0.3},       // between two knots
                                std::pair{0.3, 0.3 + tiny},
                                std::pair{0.4 - tiny, 0.4 + tiny},
                                std::pair{-1., -0.5},      // off the curve
                                std::pair{1.5, 2.}})
    {
        auto c = ref;
        ASSERT_THROW(c.trim(u1, u2), std::invalid_argument);
        ASSERT_EQ(c.knotsFlats(), knots);
        ASSERT_EQ(c.poles(), poles);
        ASSERT_EQ(c.bounds(), ref.bounds());
    }

    // the shortest pieces kept: a little over knot_eps, at an end and inside
    for (const auto [u1, u2] : {std::pair{0., 4 * gbs::knot_eps<double>},
                                std::pair{1. - 4 * gbs::knot_eps<double>, 1.},
                                std::pair{0.3, 0.3 + 4 * gbs::knot_eps<double>}})
    {
        auto c = ref;
        c.trim(u1, u2);
        ASSERT_EQ(c.poles().size(), p + 1);
        ASSERT_EQ(c.knotsFlats().size(), 2 * (p + 1));
        ASSERT_LT(gbs::distance(c.begin(), ref(u1)), 1e-12);
        ASSERT_LT(gbs::distance(c.end(), ref(u2)), 1e-12);
    }

    // without dropping the knots: refused as well, the bounds kept; else the bounds in increasing order
    {
        auto c = ref;
        ASSERT_THROW(c.trim(0.3, 0.3, false), std::invalid_argument);
        ASSERT_THROW(c.trim(1.5, 2., false), std::invalid_argument);
        ASSERT_EQ(c.bounds(), ref.bounds());
        c.trim(0.7, 0.2, false);
        ASSERT_EQ(c.bounds(), (std::array<double, 2>{0.2, 0.7}));
        ASSERT_EQ(c.poles(), poles);
        auto d = ref;
        d.trim(0.7, 0.2);
        ASSERT_EQ(d.bounds(), (std::array<double, 2>{0.2, 0.7}));
        ASSERT_EQ(d.knotsFlats().front(), 0.2);
        ASSERT_EQ(d.knotsFlats().back(), 0.7);
    }

    // a rational curve, and in single precision
    {
        std::vector<std::array<double, 3>> hp;
        for (int i = 0; i < 8; ++i)
            hp.push_back({double(i), double(i % 2), 1. + 0.1 * (i % 3)});
        gbs::BSCurveRational<double, 2> r{hp, knots, p};
        ASSERT_THROW(r.trim(0., tiny), std::invalid_argument);
        ASSERT_THROW(r.trim(1. - tiny, 1.), std::invalid_argument);
        ASSERT_EQ(r.poles(), hp);
        ASSERT_EQ(r.knotsFlats(), knots);

        const std::vector<float> kf{0.f, 0.f, 0.f, 0.f, 0.5f, 1.f, 1.f, 1.f, 1.f};
        const std::vector<std::array<float, 2>> pf{{0.f, 0.f}, {1.f, 1.f}, {2.f, 0.f}, {3.f, 1.f}, {4.f, 0.f}};
        gbs::BSCurve<float, 2> f{pf, kf, p};
        const float tiny_f = 4 * std::numeric_limits<float>::epsilon();
        ASSERT_THROW(f.trim(0.f, tiny_f), std::invalid_argument);
        ASSERT_THROW(f.trim(1.f - tiny_f, 1.f), std::invalid_argument);
        ASSERT_EQ(f.poles(), pf);
        ASSERT_EQ(f.knotsFlats(), kf);
    }
}

// Beyond 128 an ulp is larger than knot_eps: the cuts are snapped and the empty intervals refused at the
// scale of the knots (knot_tol), or a cut an ulp off a knot at 1000 would keep a span of an ulp.
TEST(tests_bsctools, trim_at_the_scale_of_the_knots)
{
    const size_t p = 3;
    const std::vector<double> knots{0., 0., 0., 0., 200., 400., 600., 800., 1000., 1000., 1000., 1000.};
    std::vector<std::array<double, 2>> poles;
    for (int i = 0; i < 8; ++i)
        poles.push_back({double(i), double(i % 2)});
    ASSERT_DOUBLE_EQ(gbs::knot_tol(knots), 1000. * gbs::knot_eps<double>);
    const gbs::BSCurve<double, 2> ref{poles, knots, p};
    const double before_end = std::nextafter(1000., 0.), before_400 = std::nextafter(400., 0.), after_400 = std::nextafter(400., 1000.);
    ASSERT_GT(1000. - before_end, gbs::knot_eps<double>); // an ulp there, beyond the absolute tolerance

    for (const auto [u1, u2] : {std::pair{before_end, 1000.}, std::pair{before_400, after_400}, std::pair{300., std::nextafter(300., 1000.)}})
    {
        ASSERT_TRUE(gbs::trim_leaves_nothing(knots, u1, u2));
        auto c = ref;
        ASSERT_THROW(c.trim(u1, u2), std::invalid_argument);
        ASSERT_EQ(c.knotsFlats(), knots);
        ASSERT_EQ(c.poles(), poles);
    }

    // an ulp off a knot, the cut is made at the knot: no span of an ulp
    auto head = ref, tail = ref;
    head.trim(0., before_400);
    tail.trim(after_400, 1000.);
    ASSERT_EQ(head.knotsFlats(), (std::vector<double>{0., 0., 0., 0., 200., 400., 400., 400., 400.}));
    ASSERT_EQ(tail.knotsFlats(), (std::vector<double>{400., 400., 400., 400., 600., 800., 1000., 1000., 1000., 1000.}));
    ASSERT_LT(gbs::distance(head.end(), ref(400.)), 1e-12);
    ASSERT_LT(gbs::distance(tail.begin(), ref(400.)), 1e-12);
}

// #304: trim cut the lower end first, then snapped the upper end with the tolerance of the knots left,
// knot_eps at their new scale. With the scale of the curve brought from 10 to 1, a cut 1e-13 after a
// knot was no longer made at the knot, and left a span of 1e-13. Both ends now take the tolerance of
// the knots given (here 2.2e-13), whatever the other end.
TEST(tests_bsctools, trim_snaps_both_ends_at_the_scale_of_the_curve)
{
    const std::vector<std::array<double, 2>> poles{{0., 0.}, {1., 1.}, {2., 0.}};
    const double k = 0.5 - 1e-13; // an interior knot just before the cut at 0.5
    const std::vector<double> knots{-10., -10., k, 1., 1.};
    ASSERT_GT(gbs::knot_tol(knots), 1e-13);
    ASSERT_LT(gbs::knot_tol(std::vector<double>{-1., 1.}), 1e-13);
    for (double u1 : {-10., -1.})
    {
        CAPTURE(u1);
        gbs::BSCurve<double, 2> c{poles, knots, 1};
        c.trim(u1, 0.5);
        ASSERT_EQ(c.knotsFlats(), (std::vector<double>{u1, u1, k, k}));
        auto kf = knots;
        auto pf = poles;
        gbs::trim(1, kf, pf, u1, 0.5);
        ASSERT_EQ(kf, (std::vector<double>{u1, u1, k, k}));
        ASSERT_EQ(pf.size(), 2u);
    }
    // the other way round: a knot just after the lower cut, the upper cut bringing the scale from 10 to 1
    // (the lower cut, made first, was right already)
    const double k2 = -0.5 + 1e-13;
    const std::vector<double> knots2{-1., -1., k2, 10., 10.};
    for (double u2 : {10., 1.})
    {
        CAPTURE(u2);
        gbs::BSCurve<double, 2> c{poles, knots2, 1};
        c.trim(-0.5, u2);
        ASSERT_EQ(c.knotsFlats(), (std::vector<double>{k2, k2, u2, u2}));
    }
    // trim_begin and trim_end alone keep the tolerance of the knots they are given
    {
        auto kf = std::vector<double>{-1., -1., k, 1., 1.};
        auto pf = poles;
        gbs::trim_end(1, kf, pf, 0.5);
        ASSERT_EQ(kf, (std::vector<double>{-1., -1., k, 0.5, 0.5}));
        kf = std::vector<double>{-1., -1., k, 1., 1.};
        pf = poles;
        gbs::trim_end(1, kf, pf, 0.5, gbs::knot_tol(knots));
        ASSERT_EQ(kf, (std::vector<double>{-1., -1., k, k}));
    }
    // the signatures of 0.8.0 are kept: the tolerance is an overload, not a default argument
    {
        double (*snap)(const std::vector<double> &, double) = &gbs::snap_to_knot<double>;
        void (*begin)(size_t, std::vector<double> &, std::vector<std::array<double, 2>> &, double) = &gbs::trim_begin<double, 2>;
        void (*end)(size_t, std::vector<double> &, std::vector<std::array<double, 2>> &, double) = &gbs::trim_end<double, 2>;
        ASSERT_EQ(snap(knots, 0.5), k);
        auto kf = knots;
        auto pf = poles;
        begin(1, kf, pf, -1.);
        end(1, kf, pf, 0.5);
        ASSERT_EQ(kf, (std::vector<double>{-1., -1., k, 0.5, 0.5})); // each cut at the scale of its own knots
    }
}

TEST(tests_bsctools, unify_curves)
{

    std::vector<double> k1 = {0., 0., 0., 1, 2, 3, 4, 5., 5., 5.};
    std::vector<double> k2 = {0., 0., 0.1, 1.3, 1.8, 2.1, 2.6, 3., 3.};
    std::vector<std::array<double, 3>> poles =
        {
            {0., 0., 0.},
            {0., 1., 0.},
            {1., 1., 0.},
            {1., 1., 1.},
            {1., 1., 2.},
            {3., 1., 1.},
            {0., 4., 1.},
        };
    size_t p1 = 2;
    size_t p2 = 1;

    gbs::BSCurve3d_d c1(poles, k1, p1);
    gbs::BSCurve3d_d c2(poles, k2, p2);

    std::list<gbs::BSCurve3d_d> bsc_lst = {c1, c2};

    gbs::unify_curves(bsc_lst);

    ASSERT_EQ(bsc_lst.front().degree(), p1);
    ASSERT_EQ(bsc_lst.back().degree(), p1);

    // the geometry is kept, c2 set to the bounds of c1: [0, 3] -> [0, 5]
    for (double u : gbs::make_range(0., 5., 51))
    {
        ASSERT_LT(gbs::distance(bsc_lst.front()(u), c1(u)), 1e-12);
        ASSERT_LT(gbs::distance(bsc_lst.back()(u), c2(u * 3. / 5.)), 1e-12);
    }

    auto k1_ = bsc_lst.front().knotsFlats();
    auto k2_ = bsc_lst.back().knotsFlats();

    ASSERT_EQ(k1_.size(), k2_.size());
    ASSERT_TRUE(
        std::equal(
            k1_.begin(),
            k1_.end(),
            k2_.begin(),
            [](const auto &k1, const auto &k2) {
                return fabs(k1 - k2) < gbs::knot_eps<double>;
            }));

    // rational curves: unified in their homogeneous poles, the geometry kept
    std::vector<double> w = {1., 0.8, 1.2, 1., 0.9, 1.1, 1.};
    gbs::BSCurveRational3d_d r1(poles, k1, w, p1), r2(poles, k2, w, p2);
    std::vector<gbs::BSCurveRational3d_d> r_lst = {r1, r2};
    gbs::unify_curves(r_lst);
    ASSERT_EQ(r_lst.back().degree(), p1);
    ASSERT_EQ(r_lst.front().knotsFlats().size(), r_lst.back().knotsFlats().size());
    for (double u : gbs::make_range(0., 5., 51))
    {
        ASSERT_LT(gbs::distance(r_lst.front()(u), r1(u)), 1e-12);
        ASSERT_LT(gbs::distance(r_lst.back()(u), r2(u * 3. / 5.)), 1e-12);
    }

    // fewer than two curves: left as they are
    std::vector<gbs::BSCurve3d_d> none;
    gbs::unify_curves(none);
    ASSERT_TRUE(none.empty());
    std::list<gbs::BSCurve3d_d> one = {c2};
    gbs::unify_curves(one);
    ASSERT_EQ(one.front().degree(), p2);
    ASSERT_TRUE(one.front().knotsFlats() == c2.knotsFlats());
}

TEST(tests_bsctools, join)
{

    std::vector<double> k1 = {0., 0., 0., 0.25, 0.5, 0.75, 1., 1., 1.};
    std::vector<double> k2 = {0., 0., 0., 0.33, 0.66, 1., 1., 1.};
    std::vector<std::array<double, 4>> poles1 =
        {
            {0., 1., 0., 1},
            {1., 1., 0., 1.5},
            {1., 2., 0., 1.},
            {2., 3., 0., 0.5},
            {3., 3., 0., 1.2},
            {4., 2., 0., 1.},
        };
    // gbs::scale_weights(poles1);
    // std::cerr << poles1.back().back() << std::endl;
    // gbs::scale_poles(poles1,1. / poles1.back().back());
    // std::cerr << poles1.back().back() << std::endl;

    // std::vector<std::array<double,3> > poles1 =
    // {
    //     {0.,1.,0.},
    //     {0.,1.,0.},
    //     {1.,2.,0.},
    //     {2.,3.,0.},
    //     {3.,3.,0.},
    //     {4.,2.,0.},
    // };

    std::vector<std::array<double, 3>> poles2 =
        {
            {4., 2., 0.},
            {5., 1., 0.},
            {5., 0., 0.},
            {4., -1., 0.},
            {3., -1., 0.},
        };
    size_t p1 = 2;
    size_t p2 = 2;

    gbs::BSCurveRational3d_d c1(poles1, k1, p1);
    gbs::BSCurve3d_d c2(poles2, k2, p2);
    auto c3 = gbs::join(&c1, &c2);
    auto c4 = gbs::join(c1, c2);
    // ASSERT_TRUE(std::is_sorted(k1.begin(), k1.end(), std::less_equal<double>()));

    ASSERT_LT(gbs::norm(c1.begin() - c3->begin()), 1e-6);
    ASSERT_LT(gbs::norm(c1.end() - c3->value(1.)), 1e-6);
    ASSERT_LT(gbs::norm(c2.begin() - c3->value(1.)), 1e-6);
    ASSERT_LT(gbs::norm(c2.end() - c3->end()), 1e-6);

    if (PLOT_ON)
        gbs::plot( c1, c2, *c3);
}

TEST(tests_bsctools, cn_connect)
{
    std::vector<double> k1 = {0., 0., 0., 0., 1., 1., 1., 1.};
    std::vector<double> k2 = {0., 0., 0., 0., 1., 1., 1., 1.};
    std::vector<std::array<double, 3>> poles1 =
        {
            {0., 1., 0.},
            {1., 2., 0.},
            {2., 2., 0.},
            {3., 0., 0.},
        };

    std::vector<std::array<double, 3>> poles2 =
        {
            {0., 0.5, 0.},
            {1., 1., 0.},
            {2., 1.3, 0.},
            {3., 0., 0.},
        };
    size_t p1 = 3;
    size_t p2 = 3;

    gbs::BSCurve3d_d c1(poles1, k1, p1);
    gbs::BSCurve3d_d c2(poles2, k2, p2);
    c1.reverse();

    auto c3 = gbs::c2_connect(c1, c2);
    auto c4 = gbs::c3_connect(c1, c2);

    if (PLOT_ON)
        gbs::plot( c1, c2, c4);

    for (int i = 0; i < 3; i++)
    {
        ASSERT_LT(gbs::norm(c1.end(i) - c3.begin(i)), 1e-6);
        ASSERT_LT(gbs::norm(c2.begin(i) - c3.end(i)), 1e-6);
        ASSERT_LT(gbs::norm(c1.end(i) - c3.begin(i)), 1e-6);
        ASSERT_LT(gbs::norm(c2.begin(i) - c3.end(i)), 1e-6);
    }

    for (int i = 0; i < 4; i++)
    {
        ASSERT_LT(gbs::norm(c1.end(i) - c4.begin(i)), 1e-6);
        ASSERT_LT(gbs::norm(c2.begin(i) - c4.end(i)), 1e-6);
        ASSERT_LT(gbs::norm(c1.end(i) - c4.begin(i)), 1e-6);
        ASSERT_LT(gbs::norm(c2.begin(i) - c4.end(i)), 1e-6);
    }
}

TEST(tests_bsctools, c2_connect_2d)
{
    // auto crv1 = gbs::build_segment<double, 2>({1., 1.0}, {0., 1.});
    // auto crv2 = gbs::build_segment<double, 2>({0., -1.}, {1., -1.});
    auto crv1 = gbs::BSCurve<double,2>(
        {
            {2., 1.5},
            // {1.2, 1.5},
            {1., 1.5}, 
            {0., 1.},
        },
        {0.,0.,0.,1.,1.,1.},
        2
    );
    auto crv2 = gbs::BSCurve<double,2>(
        {
            {0.2, -1.},
            {1., -1}, 
            {2., -1.5},
        },
        {0.,0.,0.,1.,1.,1.},
        2
    );

    auto c1 = gbs::c2_connect(crv1, crv2, 1.);
    auto c2 = gbs::c2_connect(crv1, crv2, 2.);
    auto c3 = gbs::c2_connect(crv1,crv2, 3.);

    auto c2_1 = gbs::c2_connect(crv1, crv2,crv1.bounds()[0]+0.1,crv2.bounds()[0],true,true, 2.);

    if(PLOT_ON)
        gbs::plot(
            gbs::crv_dsp<double, 2, false>{
                .c = &(crv1),
                .col_crv = {0,0,0},
                .poles_on = false,
                .line_width=3.,
                .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(crv2),
                .col_crv = {0,0,0},
                .poles_on = false,
                .line_width=3.,
                .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c1),
                .col_crv = {1,0,0},
                // .poles_on = false,
                .poles_on = true,
                .line_width=1.,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c2),
                .col_crv = {0,1,0},
                // .col_crv = {1,0,0},
                // .poles_on = false,
                .poles_on = true,
                .line_width=1.,
                // .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c2_1),
                .col_crv = {0,1,1},
                // .col_crv = {1,0,0},
                // .poles_on = false,
                .poles_on = true,
                .line_width=1.,
                // .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c3),
                .col_crv = {0,0,1},
                // .poles_on = false,
                .poles_on = true,
                .line_width=3.,
                .show_curvature=true,
            }
        );

}

TEST(tests_bsctools, c3_connect_2d)
{
    // auto crv1 = gbs::build_segment<double, 2>({1., 1.5}, {0., 1.});
    // auto crv2 = gbs::build_segment<double, 2>({0.2, -1.}, {1., -1.});
    // auto crv1 = gbs::BSCurve<double,2>(
    //     {
    //         {2., 1.8},
    //         {1.2, 1.8},
    //         {1., 1.5}, 
    //         {0., 1.},
    //     },
    //     {0.,0.,0.,0.,1.,1.,1.,1.},
    //     3
    // );
    // auto crv2 = gbs::BSCurve<double,2>(
    //     {
    //         {0.2, -1.},
    //         // {1., -1.5}, 
    //         {1.5, -1.5}, 
    //         {2., -1.5},
    //     },
    //     {0.,0.,0.,1.,1.,1.},
    //     2
    // );

        auto crv1 = gbs::BSCurve<double,2>(
        {
            {2., 1.5},
            // {1.2, 1.5},
            {1., 1.5}, 
            {0., 1.},
        },
        {0.,0.,0.,1.,1.,1.},
        2
    );
    auto crv2 = gbs::BSCurve<double,2>(
        {
            {0.2, -1.},
            {1., -1}, 
            {2., -1.5},
        },
        {0.,0.,0.,1.,1.,1.},
        2
    );

    auto c1 = gbs::c3_connect(crv1, crv2, 1.);
    auto c2 = gbs::c3_connect(crv1, crv2, 2.);
    auto c3 = gbs::c3_connect(crv1,crv2, 3.);

    if(PLOT_ON)
        gbs::plot(
            gbs::crv_dsp<double, 2, false>{
                .c = &(crv1),
                .col_crv = {0,0,0},
                .poles_on = false,
                .line_width=3.,
                .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(crv2),
                .col_crv = {0,0,0},
                .poles_on = false,
                .line_width=3.,
                .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c1),
                .col_crv = {1,0,0},
                // .poles_on = false,
                .poles_on = true,
                .line_width=1.,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c2),
                .col_crv = {0,1,0},
                // .col_crv = {1,0,0},
                // .poles_on = false,
                .poles_on = true,
                .line_width=1.,
                // .show_curvature=true,
            },
            gbs::crv_dsp<double, 2, false>{
                .c = &(c3),
                .col_crv = {0,0,1},
                // .poles_on = false,
                .poles_on = true,
                .line_width=3.,
                .show_curvature=true,
            }
        );

}

TEST(tests_bsctools, extend_to_point)
{
    using T = double;
    // using T = float;
    std::vector<T> k = {-0.5,-0.5, -0.5, 0.25, 0.5, 0.75, 1., 1., 1.};
    std::vector<std::array<T, 3>> poles =
        {
            {0., 1., 1},
            {1., .9, 1.5},
            {1., 2., 1.},
            {2., 3., 0.5},
            {3., 3., 1.2},
            {4., 2., 2.},
        };
    size_t p = 2;
    gbs::BSCurve<T,3> c1(poles, k, p);

    gbs::point<T,3> pt2 {4.,3.,1.};
    gbs::point<T,3> pt3 {0.,1.3,0.};
    bool natural_end = true;
    auto c2 = extended_to_point(c1,pt2,natural_end);
    auto c3 = extended_to_point(c1,pt3,false,natural_end);
    auto c4 = extended(c1,1.,true,false,natural_end);
    size_t max_cont = 2;
    auto c5 = extended(c1,0.2,false,true,natural_end,max_cont);

    ASSERT_LT(gbs::norm(c2.end()-pt2),1e-8);
    ASSERT_LT(gbs::norm(c2(c1.bounds()[1])-c1.end()),1e-8);
    ASSERT_LT(gbs::norm(c2(c1.bounds()[1],1)-c1.end(1)),1e-8);
    ASSERT_LT(gbs::norm(c3.begin()-pt3),1e-8);
    ASSERT_LT(gbs::norm(c3(c1.bounds()[0])-c1.begin()),1e-8);
    ASSERT_LT(gbs::norm(c3(c1.bounds()[0],1)-c1.begin(1)),1e-8);
    ASSERT_LT(gbs::norm(c1.end()-c4.end())-1.0,1e-8);
    ASSERT_LT(gbs::norm(c4(c1.bounds()[0])-c1.begin()),1e-8);
    ASSERT_LT(gbs::norm(c4(c1.bounds()[0],1)-c1.begin(1)),1e-8);
    ASSERT_LT(gbs::norm(c4(c1.bounds()[1])-c1.end()),1e-8);
    ASSERT_LT(gbs::norm(c4(c1.bounds()[1],1)-c1.end(1)),1e-8);
    ASSERT_LT(gbs::norm(c5(c1.bounds()[0])-c1.begin()),1e-8);
    ASSERT_LT(gbs::norm(c5(c1.bounds()[0],1)-c1.begin(1)),1e-8);

    if(PLOT_ON)
        gbs::plot(
            gbs::crv_dsp<T, 3, false>{
                .c = &(c1),
                .col_crv = {0,0,0},
                // .poles_on = true,
                // .line_width=3.,
                .show_curvature=true,
            },
            gbs::crv_dsp<T, 3, false>{
                .c = &(c5),
                .col_crv = {1,0,0},
                // .poles_on = true,
                // .line_width=3.,
                .show_curvature=true,
            },
            c1,
            c2,
            c3,
            c4,
            c5,
            gbs::points_vector<T,3>{pt2,c1.end(),pt3,c1.begin(),c4.end(),c5.begin()}
        );

}

TEST(tests_bsctools, extend_to_point_rational)
{
    using T = double;
    // using T = float;
    std::vector<T> k = {-0.5,-0.5, -0.5,-0.5, 0.25,  0.75, 1., 1.,1., 1.};
    std::vector<std::array<T, 3>> poles =
        {
            {0., 1., 1},
            {1., .9, 1.5},
            {1., 2., 1.},
            {2., 3., 0.5},
            {3., 3., 1.2},
            {4., 2., 2.},
        };
    size_t p = 3;
    gbs::BSCurveRational<T,2> c1(poles, k, p);

    gbs::point<T,2> pt2 {4.4,3.};
    gbs::point<T,2> pt3 {0.,0.};
    bool natural_end = true;
    auto c2 = extended_to_point(c1,pt2,natural_end);
    size_t max_cont = 1;
    auto c3 = extended_to_point(c1,pt3,false,natural_end,max_cont);

    ASSERT_LT(gbs::norm(c2.end()-pt2),1e-8);
    ASSERT_LT(gbs::norm(c2(c1.bounds()[1])-c1.end()),1e-8);
    ASSERT_LT(gbs::norm(c2(c1.bounds()[1],1)-c1.end(1)),1e-8);

    ASSERT_LT(gbs::norm(c3.begin()-pt3),1e-8);
    ASSERT_LT(gbs::norm(c3(c1.bounds()[0])-c1.begin()),1e-8);
    ASSERT_LT(gbs::norm(c3(c1.bounds()[0],1)-c1.begin(1)),1e-8);

    if(PLOT_ON)
        gbs::plot(
            c2,
            c3,
            gbs::points_vector<T,2>{c1.end(),c2.end(),c1.begin(),c3.begin()}
        );
}

TEST(tests_bsctools, add_dimension_rational)
{
    using namespace gbs;
    // rational poles are homogeneous (w x, w y, w): the new coordinate goes before the weight
    const auto c2 = build_circle<double, 2>(1.5, {0.5, -1.});
    const double z = 2.5;
    const auto c3 = add_dimension(c2, z);
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(c3)>, BSCurveRational<double, 3>>);
    for (auto w : c3.weights())
        ASSERT_GT(w, 0.);
    for (double u : {0., 0.1, 0.25, 0.4, 0.5, 0.75, 0.9, 1.})
    {
        const auto p2 = c2.value(u);
        const auto p3 = c3.value(u);
        ASSERT_NEAR(p3[0], p2[0], 1e-14);
        ASSERT_NEAR(p3[1], p2[1], 1e-14);
        ASSERT_NEAR(p3[2], z, 1e-14);
    }
    // non-rational curves are unchanged
    const auto s2 = build_segment<double, 2>({0., 1.}, {2., 3.});
    const auto s3 = add_dimension(s2, z);
    for (double u : {s2.bounds()[0], 0.5 * (s2.bounds()[0] + s2.bounds()[1]), s2.bounds()[1]})
    {
        ASSERT_NEAR(s3.value(u)[0], s2.value(u)[0], 1e-14);
        ASSERT_NEAR(s3.value(u)[1], s2.value(u)[1], 1e-14);
        ASSERT_NEAR(s3.value(u)[2], z, 1e-14);
    }
}

TEST(tests_bsctools, blossom)
{
    using T = double;
    // a cubic on uneven knots, a double knot inside
    const std::vector<T> k{0., 0., 0., 0., 0.3, 0.5, 0.5, 1.2, 2., 2., 2., 2.};
    const gbs::points_vector<T, 3> poles{{0., 0., 0.}, {1., 2., 0.5}, {2., -1., 1.}, {3., 3., 0.}, {4., 0., -1.}, {5., 1., 2.}, {6., -2., 0.}, {7., 0., 1.}};
    const size_t q = 3, n = poles.size();
    const gbs::BSCurve<T, 3> crv(poles, k, q);
    const auto dist = [](const auto &a, const auto &b) { return gbs::norm(a - b); };
    // the curve on the diagonal, on each span
    for (size_t s = q; s < n; ++s)
    {
        if (!(k[s] < k[s + 1]))
            continue;
        for (T f : {0., 0.25, 0.6, 1.})
        {
            const T u = k[s] + f * (k[s + 1] - k[s]);
            ASSERT_LT(dist(gbs::blossom(poles, k, q, s, {u, u, u}), crv(u)), 1e-13);
        }
    }
    // each pole is the blossom at the knots after it, of every span of its support, read in place
    for (size_t i = 0; i < n; ++i)
        for (size_t s = std::max(i, q); s <= std::min(i + q, n - 1); ++s)
            if (k[s] < k[s + 1])
                ASSERT_LT(dist(gbs::blossom(poles, k, q, s, std::span(k).subspan(i + 1, q)), poles[i]), 1e-13);
    ASSERT_EQ(gbs::blossom(poles, k, q, 7, std::array{k[5], k[6], k[7]}), gbs::blossom(poles, k, q, 7, {k[5], k[6], k[7]}));
    // symmetric, affine in each value, defined outside the span
    const size_t s = 7; // [1.2, 2]
    const auto f = [&](T a, T b, T c) { return gbs::blossom(crv, s, {a, b, c}); };
    ASSERT_LT(dist(f(0.1, 1.7, 2.6), f(2.6, 0.1, 1.7)), 1e-13);
    ASSERT_LT(dist(f(0.1, 1.7, 2.6), f(1.7, 2.6, 0.1)), 1e-13);
    const T x = -0.4, y = 3.1, a = 0.3;
    const auto fx = f(x, 1.5, 0.9), fy = f(y, 1.5, 0.9), fa = f(a * x + (1 - a) * y, 1.5, 0.9);
    for (size_t c = 0; c < 3; ++c)
        ASSERT_NEAR(fa[c], a * fx[c] + (1 - a) * fy[c], 1e-12);
    // the poles of the curve after a knot insertion are blossoms at the new knots
    auto refined = crv;
    refined.insertKnot(1.6);
    const auto &kr = refined.knotsFlats();
    for (size_t i = 5; i < refined.poles().size(); ++i)
        ASSERT_LT(dist(gbs::blossom(poles, k, q, s, {kr[i + 1], kr[i + 2], kr[i + 3]}), refined.poles()[i]), 1e-13);
    // a rational curve: the homogeneous blossom, its point on the diagonal
    const gbs::BSCurveRational<T, 3> rat(poles, k, {1., 0.5, 2., 1., 0.7, 1.5, 1., 1.}, q);
    for (T u : {0.1, 0.4, 0.9, 1.7})
    {
        const size_t su = u < 0.3 ? 3 : u < 0.5 ? 4 : u < 1.2 ? 6 : 7;
        const auto h = gbs::blossom(rat, su, {u, u, u});
        ASSERT_LT(dist(gbs::point<T, 3>{h[0] / h[3], h[1] / h[3], h[2] / h[3]}, rat(u)), 1e-13);
    }
    // degree 0: the pole of the span
    ASSERT_EQ(gbs::blossom(gbs::points_vector<T, 3>{{1., 2., 3.}, {4., 5., 6.}}, std::vector<T>{0., 1., 2.}, 0, 1, {})[0], 4.);
    // a degree beyond the poles held on the stack (15): a Bezier curve of degree 20, its pole i the
    // blossom at i ones and 20 - i zeros
    {
        const size_t p = 20;
        gbs::points_vector<T, 2> pb(p + 1);
        for (size_t i = 0; i <= p; ++i)
            pb[i] = {T(i), std::sin(T(i))};
        std::vector<T> kb(p + 1, 0.);
        kb.resize(2 * p + 2, 1.);
        const gbs::BSCurve<T, 2> bez(pb, kb, p);
        for (T u : {0., 0.3, 0.75, 1.})
            ASSERT_LT(dist(gbs::blossom(bez, p, std::vector<T>(p, u)), bez(u)), 1e-12);
        for (size_t i = 0; i <= p; ++i)
        {
            std::vector<T> ones(p, 0.);
            std::fill_n(ones.end() - std::ptrdiff_t(i), i, 1.);
            ASSERT_LT(dist(gbs::blossom(bez, p, ones), pb[i]), 1e-12);
        }
    }
    // in float
    {
        const std::vector<float> kf{0.f, 0.f, 0.f, 0.5f, 1.f, 1.f, 1.f};
        const gbs::points_vector<float, 2> pf{{0.f, 0.f}, {1.f, 2.f}, {2.f, -1.f}, {3.f, 1.f}};
        const gbs::BSCurve<float, 2> cf(pf, kf, 2);
        ASSERT_LT(gbs::norm(gbs::blossom(cf, 3, {0.7f, 0.7f}) - cf(0.7f)), 1e-6f);
        ASSERT_LT(gbs::norm(gbs::blossom(pf, kf, 2, 2, {0.f, 0.5f}) - pf[1]), 1e-6f);
    }
    // what is refused
    ASSERT_THROW(gbs::blossom(poles, k, q, s, {1., 2.}), std::invalid_argument);         // not q values
    ASSERT_THROW(gbs::blossom(poles, k, q, 5, {1., 2., 3.}), std::invalid_argument);     // empty span [0.5, 0.5]
    ASSERT_THROW(gbs::blossom(poles, k, q, 2, {1., 2., 3.}), std::invalid_argument);     // before the first span
    ASSERT_THROW(gbs::blossom(poles, k, q, n, {1., 2., 3.}), std::invalid_argument);     // after the last
    ASSERT_THROW(gbs::blossom(poles, std::vector<T>(k.begin() + 1, k.end()), q, s, {1., 2., 3.}), std::invalid_argument);
    // knots read decreasing (k[5] < k[4], the span [k[3], k[4]] not empty) or not a number: refused,
    // not a NaN or a wrong point
    {
        auto bad = k;
        bad[4] = 0.6;
        ASSERT_THROW(gbs::blossom(poles, bad, q, 3, {0.1, 0.1, 0.1}), std::invalid_argument);
        bad = k;
        bad[2] = std::numeric_limits<T>::quiet_NaN();
        ASSERT_THROW(gbs::blossom(poles, bad, q, 4, {0.4, 0.4, 0.4}), std::invalid_argument);
        // a knot out of order beyond the ones read changes nothing
        bad = k;
        bad[0] = 1.;
        ASSERT_EQ(gbs::blossom(poles, bad, q, 3, {0.1, 0.1, 0.1}), gbs::blossom(poles, k, q, 3, {0.1, 0.1, 0.1}));
    }
    // the curve forms, refused alike
    ASSERT_THROW(gbs::blossom(crv, 5, {1., 2., 3.}), std::invalid_argument);
    ASSERT_THROW(gbs::blossom(crv, n, {1., 2., 3.}), std::invalid_argument);
    ASSERT_THROW(gbs::blossom(crv, s, std::vector<T>{1., 2.}), std::invalid_argument);
    ASSERT_THROW(gbs::blossom(rat, 2, {1., 2., 3.}), std::invalid_argument);
}

TEST(tests_bsctools, extrapolated)
{
    using T = double;
    // the curve continued past its ends by the polynomials of its end spans, unchanged within its bounds
    const std::vector<T> k{0., 0., 0., 0., 0.3, 0.5, 0.5, 1.2, 2., 2., 2., 2.};
    const gbs::points_vector<T, 3> poles{{0., 0., 0.}, {1., 2., 0.5}, {2., -1., 1.}, {3., 3., 0.}, {4., 0., -1.}, {5., 1., 2.}, {6., -2., 0.}, {7., 0., 1.}};
    const size_t q = 3;
    const gbs::BSCurve<T, 3> crv(poles, k, q);
    const auto dist = [](const auto &a, const auto &b) { return gbs::norm(a - b); };
    const auto ext = gbs::extrapolated(crv, {0.4, 0.7});
    ASSERT_NEAR(ext.bounds()[0], -0.4, 1e-15);
    ASSERT_NEAR(ext.bounds()[1], 2.7, 1e-15);
    ASSERT_EQ(ext.poles().size(), poles.size());
    for (T u : {0., 0.1, 0.3, 0.45, 0.5, 1., 1.6, 2.})
        ASSERT_LT(dist(ext(u), crv(u)), 1e-12);
    for (T u : {-0.4, -0.25, -0.01})
        ASSERT_LT(dist(ext(u), gbs::blossom(crv, 3, {u, u, u})), 1e-12);
    for (T u : {2.01, 2.3, 2.7})
        ASSERT_LT(dist(ext(u), gbs::blossom(crv, 7, {u, u, u})), 1e-12);
    // one end only
    const auto after = gbs::extrapolated(crv, {0., 0.5});
    ASSERT_EQ(after.bounds()[0], 0.);
    ASSERT_NEAR(after.bounds()[1], 2.5, 1e-15);
    // a rational curve, in its homogeneous poles
    const gbs::BSCurveRational<T, 3> rat(poles, k, {1., 0.5, 2., 1., 0.7, 1.5, 1., 1.}, q);
    const auto rext = gbs::extrapolated(rat, {0.2, 0.3});
    for (T u : {0., 0.4, 1.3, 2.})
        ASSERT_LT(dist(rext(u), rat(u)), 1e-12);
    for (T u : {-0.2, 2.3})
    {
        const auto h = gbs::blossom(rat, u < 0. ? 3 : 7, {u, u, u});
        ASSERT_LT(dist(rext(u), gbs::point<T, 3>{h[0] / h[3], h[1] / h[3], h[2] / h[3]}), 1e-12);
    }
    // refused: a parameter not finite, knots not clamped
    ASSERT_THROW(gbs::extrapolated(crv, {std::numeric_limits<T>::infinity(), 0.}), std::invalid_argument);
    const gbs::BSCurve<T, 3> unclamped(poles, std::vector<T>{0., 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1., 1.1}, q);
    ASSERT_THROW(gbs::extrapolated(unclamped, {0.1, 0.1}), std::invalid_argument);
}
