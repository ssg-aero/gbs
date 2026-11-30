// Full round fillets on sets of faces (stage 8, docs/sources/design/brep_palier8_face_blends.md,
// § 3; PR 7, docs/sources/design/brep8_pr07_full_round_face_sets.md): sides and middle each made
// of faces joined tangentially, the guide a chain of edges, the contacts passing from face to face
// where the faces of the three sets do not break at the same places.
#include <doctest_gtest.hpp>
#include <gbs-brep/full_round.h>
#include <gbs-brep/sew.h>
#include <gbs-brep/sweep.h>
#include <gbs-brep/unify.h>
#include <gbs/bscinterp.h>
#include <gbs-brep/blend.h>
#include <gbs-brep/split.h>

#include <regex>

#include <array>
#include <chrono>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    const point<T, 3> X{1., 0., 0.}, Y{0., 1., 0.}, Z{0., 0., 1.};

    auto ms(std::chrono::steady_clock::time_point t0)
    {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    }

    T volume(const Model<T> &m, SolidId s)
    {
        return signed_volume(m, m.solid(s).outer, 512);
    }

    std::size_t n_faces(const Model<T> &m, SolidId s)
    {
        return explore<FaceId>(m, ShapeId{s}).size();
    }

    void expect_valid(const Model<T> &m, SolidId s)
    {
        const auto report = check(m, ShapeId{s});
        for (const auto &e : report.entries)
            INFO(to_string(e.issue) << " " << e.detail);
        ASSERT_TRUE(report.ok());
    }

    /// The live entities of the model (vertices, edges, faces): unchanged by a refusal.
    std::array<std::size_t, 3> census(const Model<T> &m)
    {
        return {m.template ids<VertexId>().size(), m.template ids<EdgeId>().size(), m.template ids<FaceId>().size()};
    }

    /// The face of s through p (its surface within 1e-7, p inside it).
    FaceId face_near(const Model<T> &m, SolidId s, const point<T, 3> &p)
    {
        for (auto f : explore<FaceId>(m, ShapeId{s}))
        {
            const auto &srf = *m.face(f).surface;
            const auto y = extrema_surf_pnt(srf, p, 1e-12, std::array<std::size_t, 2>{20, 20});
            if (y[2] < 1e-7 && classify(m, f, point<T, 2>{y[0], y[1]}, 1e-7) == Location::In)
                return f;
        }
        return FaceId{};
    }

    /// The heights of the vertices of f.
    std::size_t n_heights(const Model<T> &m, FaceId f)
    {
        std::vector<T> z;
        for (auto v : explore<VertexId>(m, ShapeId{f}))
            if (std::ranges::none_of(z, [&](T x) { return std::abs(x - m.vertex(v).pnt[2]) < 1e-9; }))
                z.push_back(m.vertex(v).pnt[2]);
        return z.size();
    }

    /// The edges between two of the faces `fillets` of r: tangent (their normals within angular_tol at 9 points); their number.
    std::size_t expect_tangent(const Model<T> &m, SolidId r, const std::vector<FaceId> &fillets, T angular_tol = 1e-5)
    {
        const blend_detail::SolidView<T> sv{m, r};
        std::size_t n = 0;
        for (auto e : explore<EdgeId>(m, ShapeId{r}))
        {
            const auto us = sv.users(e);
            if (us.size() != 2 || us[0] == us[1] || m.edge(e).degenerate || !std::ranges::contains(fillets, us[0]) || !std::ranges::contains(fillets, us[1]))
                continue;
            ++n;
            EXPECT_TRUE(face_blend_detail::smooth(m, sv, e, us[0], us[1], angular_tol));
        }
        return n;
    }

    /// The prism of height h on the closed chain of edges of the plane z = 0.
    SolidId extrude(Model<T> &m, const std::vector<EdgeId> &edges, T h)
    {
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-20., 20., -20., 20.}), unwrap(make_wire(m, edges))));
        return explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., h})).shape).front();
    }

    EdgeId line(Model<T> &m, const point<T, 3> &a, const point<T, 3> &b)
    {
        return unwrap(make_edge(m, a, b));
    }

    /// The arc of the circle of centre c and radius r from a1 to a2 about the normal n (x along X).
    EdgeId arc(Model<T> &m, const point<T, 3> &c, T r, T a1, T a2, const point<T, 3> &n = {0., 0., 1.})
    {
        return unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{c, n, X}}, a1, a2)}));
    }

    /// The faces of s whose vertices all pass `keep`.
    template <typename F>
    std::vector<FaceId> faces_where(const Model<T> &m, SolidId s, F &&keep)
    {
        std::vector<FaceId> r;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
        {
            bool all = true;
            for (auto v : explore<VertexId>(m, ShapeId{f}))
                all = all && keep(m.vertex(v).pnt);
            if (all)
                r.push_back(f);
        }
        return r;
    }

    /// The sets of a full round: the first side, the middle, the second side.
    struct Sets
    {
        SolidId solid;
        std::vector<FaceId> f1, mid, f2;
    };

    constexpr T L = 2., rho = 1., W = 0.5, H = 1.;

    /**
     * A wall bent in L standing alone, H high, W thick: its inner flank y = 0 (x from -L to 0),
     * an arc of centre (0, rho), x = rho (y up to rho + L); its outer flank y = -W, an arc of
     * centre (-delta, rho + delta) and radius rho + W + delta, x = rho + W. Its far end a plane,
     * or a half cylinder tangent to both flanks (`rounded`). Its top the middle, its flanks the
     * sides (three faces each, joined tangentially).
     */
    Sets l_wall(Model<T> &m, T delta = 0., bool rounded = false)
    {
        const T R = rho + W + delta;
        const std::array<point<T, 3>, 4> in{{{-L, 0., 0.}, {0., 0., 0.}, {rho, rho, 0.}, {rho, rho + L, 0.}}};
        const std::array<point<T, 3>, 4> out{{{-L, -W, 0.}, {-delta, -W, 0.}, {rho + W, rho + delta, 0.}, {rho + W, rho + L, 0.}}};
        std::vector<EdgeId> e{line(m, in[0], in[1]), arc(m, {0., rho, 0.}, rho, -pi / 2., 0.), line(m, in[2], in[3])};
        e.push_back(rounded ? arc(m, {rho + W / 2., rho + L, 0.}, W / 2., 0., pi) : line(m, in[3], out[3]));
        e.push_back(line(m, out[3], out[2]));
        e.push_back(arc(m, {-delta, rho + delta, 0.}, R, 0., pi / 2., {0., 0., -1.}));
        e.push_back(line(m, out[1], out[0]));
        e.push_back(line(m, out[0], in[0]));
        Sets r{extrude(m, e, H), {}, {}, {}};
        auto on = [&](const std::array<point<T, 3>, 4> &cloud) {
            return faces_where(m, r.solid, [&](const point<T, 3> &p) {
                return std::ranges::any_of(cloud, [&](const point<T, 3> &q) { return std::hypot(p[0] - q[0], p[1] - q[1]) < 1e-9; });
            });
        };
        auto upright = [&](std::vector<FaceId> fs) {
            std::erase_if(fs, [&](FaceId f) { return n_heights(m, f) != 2; });
            return fs;
        };
        r.f1 = upright(on(in));
        r.f2 = upright(on(out));
        r.mid = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[2] - H) < 1e-12; });
        return r;
    }

    /// The sets of a blade: suction side, trailing edge, pressure side.
    struct Blade
    {
        SolidId solid;
        std::vector<FaceId> suction, trailing, pressure;
    };

    /**
     * The blade with a blunt trailing edge of `tests_brep_full_round.cpp` (span 1.5, swept and
     * twisted), its sides and the face of its trailing edge each cut at the parameters `at` of
     * the span (v): every face a piece of the same surface. Uncut with `at` empty.
     */
    Blade blade(Model<T> &m, const std::vector<T> &at)
    {
        constexpr std::size_t nu = 5, nv = 4;
        const std::array<T, nv> z{0., 0.5, 1., 1.5}, e{0.04, 0.035, 0.03, 0.022}, xte{1., 1.04, 1.1, 1.18}, twist{0., 0.06, 0.12, 0.2};
        const std::array<std::array<T, 2>, nu - 1> up{{{0., 0.}, {0.05, 0.08}, {0.4, 0.16}, {0.8, 0.1}}}, down{{{0., 0.}, {0.05, -0.05}, {0.4, -0.04}, {0.8, -0.03}}};
        auto pole = [&](const std::array<T, 2> &p, std::size_t j) {
            const T c = std::cos(twist[j]), s = std::sin(twist[j]);
            return point<T, 3>{c * p[0] - s * p[1], s * p[0] + c * p[1], z[j]};
        };
        points_vector<T, 3> pu, pd, pt;
        for (std::size_t j = 0; j < nv; ++j)
        {
            for (std::size_t i = 0; i + 1 < nu; ++i)
                pu.push_back(pole(up[i], j)), pd.push_back(pole(down[i], j));
            pu.push_back(pole({xte[j], e[j]}, j)), pd.push_back(pole({xte[j], -e[j]}, j));
            pt.push_back(pole({xte[j], -e[j]}, j)), pt.push_back(pole({xte[j], e[j]}, j));
        }
        const std::vector<T> ku{0., 0., 0., 0., 0.5, 1., 1., 1., 1.}, kv{0., 0., 0., 0., 1., 1., 1., 1.}, k1{0., 0., 1., 1.};
        const BSSurface<T, 3> su{pu, ku, kv, 3, 3}, sd{pd, ku, kv, 3, 3}, st{pt, k1, kv, 1, 3};
        std::vector<T> cuts{0.};
        cuts.insert(cuts.end(), at.begin(), at.end());
        cuts.push_back(1.);
        std::vector<FaceId> faces;
        std::array<std::vector<std::shared_ptr<BSSurface<T, 3>>>, 3> pieces;
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t i = 0; i + 1 < cuts.size(); ++i)
            {
                auto p = std::make_shared<BSSurface<T, 3>>(k == 0 ? su : k == 1 ? st : sd);
                if (at.size())
                    p->trimV(cuts[i], cuts[i + 1]);
                pieces[k].push_back(p);
                faces.push_back(unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{p})));
            }
        for (const std::size_t j : {std::size_t{0}, nv - 1})
        {
            auto row = [&](const points_vector<T, 3> &p) {
                return std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>(p.begin() + std::ptrdiff_t(j * nu), p.begin() + std::ptrdiff_t((j + 1) * nu)), ku, 3);
            };
            const auto cu = row(pu), cd = row(pd);
            const auto v0 = unwrap(make_vertex(m, cu->value(0.))), vu = unwrap(make_vertex(m, cu->value(1.))), vd = unwrap(make_vertex(m, cd->value(1.)));
            const std::vector<EdgeId> es{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{cd}, 0., 1., v0, vd)), unwrap(make_edge(m, vd, vu)),
                                         unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{cu}, 0., 1., v0, vu))};
            const auto plane = std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z[j]}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.});
            faces.push_back(unwrap(make_face(m, plane, unwrap(make_wire(m, es)))));
        }
        const auto sewn = unwrap(sew(m, faces));
        Blade b{unwrap(make_solid(m, sewn.shells.front())), {}, {}, {}};
        for (std::size_t k = 0; k < 3; ++k)
            for (const auto &p : pieces[k])
            {
                const auto bd = p->bounds();
                const auto f = face_near(m, b.solid, p->value(k == 1 ? 0.5 : 0.6, (bd[2] + bd[3]) / 2.));
                (k == 0 ? b.suction : k == 1 ? b.trailing : b.pressure).push_back(f);
            }
        return b;
    }
}

TEST(tests_brep_full_round_sets, blade_in_patches)
{
    // the blade cut at mid span: the breaks of the sides and of the trailing edge at v = 1/2, not
    // on one plane across the guide (2.5e-3 apart along it on the suction side, 1.3e-2 on the
    // pressure side): the same solid as the blade uncut
    Model<T> m;
    const auto whole = blade(m, {});
    const auto r0 = unwrap(fillet_full_round(m, whole.solid, whole.suction, whole.trailing, whole.pressure));
    const T dv0 = volume(m, whole.solid) - volume(m, r0);
    const auto cut = blade(m, {0.5});
    ASSERT_EQ(cut.suction.size(), 2u);
    ASSERT_EQ(cut.trailing.size(), 2u);
    ASSERT_EQ(cut.pressure.size(), 2u);
    expect_valid(m, cut.solid);
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = fillet_full_round(m, cut.solid, cut.suction, cut.trailing, cut.pressure);
    const auto dt = ms(t0);
    if (!r)
        MESSAGE(r.error().message);
    ASSERT_TRUE(r.has_value());
    expect_valid(m, *r);
    const T dv = volume(m, cut.solid) - volume(m, *r);
    MESSAGE("blade in patches: " << dt << " ms, " << n_faces(m, *r) << " faces, volume taken off " << dv << " (uncut " << dv0 << ", gap " << std::abs(dv - dv0) << ")");
    // five fillets: the sides break 1.3e-2 and 2.5e-3 before the middle does along the guide, and
    // the contact on the middle crosses its break just after it (one fillet per piece where the
    // faces holding the contacts are the same: skins, not merged)
    ASSERT_EQ(n_faces(m, *r), 11u);
    // the same volume as the blade uncut within the approximation of the skins, the gap shrinking with approx_tol
    ASSERT_LT(std::abs(dv - dv0), 2e-6);
    FilletOptions<T> fine;
    fine.approx_tol = 1e-7;
    const auto r0f = unwrap(fillet_full_round(m, whole.solid, whole.suction, whole.trailing, whole.pressure, fine));
    const auto rf = unwrap(fillet_full_round(m, cut.solid, cut.suction, cut.trailing, cut.pressure, fine));
    expect_valid(m, rf);
    const T gap = std::abs((volume(m, cut.solid) - volume(m, rf)) - (volume(m, whole.solid) - volume(m, r0f)));
    MESSAGE("at approx_tol = 1e-7: gap " << gap);
    ASSERT_LT(gap, 0.1 * std::abs(dv - dv0) + 1e-9);
    std::vector<FaceId> fillets;
    for (auto f : explore<FaceId>(m, ShapeId{*r}))
        if (dynamic_cast<const BSSurfaceRational<T, 3> *>(m.face(f).surface.get()))
            fillets.push_back(f);
    ASSERT_EQ(fillets.size(), 5u);
    ASSERT_EQ(expect_tangent(m, *r, fillets), 4u);
}

namespace
{
    /**
     * The volume of the L wall (its closed form: the volume integral of the solid given is 2.9e-8
     * off, its faces on the arcs of the profile, as the volume integral of the stage notes; that of
     * the result is within 1e-10).
     */
    T l_volume(bool rounded = false)
    {
        return (2. * L * W + pi / 4. * ((rho + W) * (rho + W) - rho * rho) + (rounded ? pi * W * W / 8. : 0.)) * H;
    }

    /// The area a full round of radius r takes off a rib 2 r wide, across.
    constexpr T across = (2. - pi / 2.);

    /// The faces of r above the height z (the fillets of a wall H high).
    std::vector<FaceId> above(const Model<T> &m, SolidId r, T z)
    {
        return faces_where(m, r, [&](const point<T, 3> &p) { return p[2] > z; });
    }

    FilletOptions<T> tight()
    {
        FilletOptions<T> o;
        o.tol = 1e-7;
        return o;
    }
}

TEST(tests_brep_full_round_sets, l_wall)
{
    // the scenario of PR 7: a wall bent in L, its flanks each a plane, a cylinder and a plane, its
    // top one face; a half cylinder, a half torus and a half cylinder, exact, joined tangentially
    Model<T> m;
    const auto w = l_wall(m);
    ASSERT_EQ(w.f1.size(), 3u);
    ASSERT_EQ(w.mid.size(), 1u);
    ASSERT_EQ(w.f2.size(), 3u);
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    const auto dt = ms(t0);
    expect_valid(m, r);
    const T r0 = W / 2., expected = r0 * r0 * across * (2. * L + (rho + W / 2.) * pi / 2.);
    const T dv = l_volume() - volume(m, r);
    MESSAGE("L wall: " << dt << " ms, volume taken off " << std::setprecision(12) << dv << ", expected " << expected << ", gap " << std::abs(dv - expected));
    ASSERT_NEAR(dv, 0.159972133404, 1e-9);
    ASSERT_NEAR(dv, expected, 1e-9);
    ASSERT_EQ(n_faces(m, r), 12u);
    const auto fillets = above(m, r, H - r0 - 1e-6);
    ASSERT_EQ(fillets.size(), 3u);
    std::size_t cyl = 0, tor = 0;
    for (auto f : fillets)
        cyl += dynamic_cast<const CylindricalSurface<T> *>(m.face(f).surface.get()) != nullptr,
            tor += dynamic_cast<const ToroidalSurface<T> *>(m.face(f).surface.get()) != nullptr;
    ASSERT_EQ(cyl, 2u);
    ASSERT_EQ(tor, 1u);
    ASSERT_EQ(expect_tangent(m, r, fillets), 2u);
}

TEST(tests_brep_full_round_sets, l_wall_rounded_end)
{
    // the far end of the wall a half cylinder tangent to both flanks: the chain of fillets closed
    // there by a quarter of a sphere (PR 6 at the end of a chain)
    Model<T> m;
    const auto w = l_wall(m, 0., true);
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    expect_valid(m, r);
    const T r0 = W / 2., expected = r0 * r0 * across * (2. * L + (rho + W / 2.) * pi / 2.) + pi * r0 * r0 * r0 / 6.;
    const T dv = l_volume(true) - volume(m, r);
    MESSAGE("L wall, rounded end: volume taken off " << std::setprecision(12) << dv << ", expected " << expected << ", gap " << std::abs(dv - expected));
    ASSERT_NEAR(dv, 0.168153364273, 1e-9);
    ASSERT_NEAR(dv, expected, 1e-9);
    ASSERT_EQ(n_faces(m, r), 13u);
    ASSERT_EQ(faces_where(m, r, [](const point<T, 3> &) { return true; }).size(), 13u);
    std::size_t spheres = 0;
    for (auto f : explore<FaceId>(m, ShapeId{r}))
        spheres += dynamic_cast<const SphericalSurface<T> *>(m.face(f).surface.get()) != nullptr;
    ASSERT_EQ(spheres, 1u);
}

TEST(tests_brep_full_round_sets, l_wall_breaks_apart)
{
    // the outer arc not concentric with the inner one (delta = 0.1): the flanks break at
    // different stations, the contact on the outer flank passing to its next face away from the
    // vertices of the guide; the wall wider round the corner, the radius following it
    Model<T> m;
    const auto w = l_wall(m, 0.1);
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2));
    const auto dt = ms(t0);
    expect_valid(m, r);
    const auto fillets = above(m, r, H - 0.3);
    MESSAGE("L wall, breaks apart: " << dt << " ms, " << n_faces(m, r) << " faces, " << fillets.size() << " fillets, volume taken off "
                                     << volume(m, w.solid) - volume(m, r));
    ASSERT_GE(fillets.size(), 4u);
    ASSERT_EQ(expect_tangent(m, r, fillets), fillets.size() - 1);
    // a little less than the concentric wall takes off (narrower round the corner: rho + W - 0.41 delta on its diagonal)
    const T r0 = W / 2., dv = volume(m, w.solid) - volume(m, r), concentric = r0 * r0 * across * (2. * L + (rho + W / 2.) * pi / 2.);
    ASSERT_LT(dv, concentric);
    ASSERT_GT(dv, 0.9 * concentric);
}

namespace
{
    /**
     * A straight rib standing alone along x, W wide, its top three faces joined tangentially along
     * it (flat up to x = 1, an arc of radius 1 over 30 degrees going down, a ramp to x = 3): the
     * profile of the plane y = -W/2 extruded along y. Its flanks the sides (one face each).
     */
    Sets hump(Model<T> &m)
    {
        const T R = 1., th = pi / 6., Hh = 1.5, Lx = 3.;
        const point<T, 3> ny{0., -1., 0.};
        const T xa = 1. + R * std::sin(th), za = Hh - R + R * std::cos(th), zl = za - (Lx - xa) * std::tan(th);
        const T y = -W / 2.;
        const std::vector<EdgeId> e{line(m, {0., y, 0.}, {Lx, y, 0.}), line(m, {Lx, y, 0.}, {Lx, y, zl}), line(m, {Lx, y, zl}, {xa, y, za}),
                                    unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(R, R, ax2<T, 3>{{{1., y, Hh - R}, ny, X}}, pi / 2. - th, pi / 2.)})),
                                    line(m, {1., y, Hh}, {0., y, Hh}), line(m, {0., y, Hh}, {0., y, 0.})};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., y, 0.}, ny, X}}, std::array<T, 4>{-20., 20., -20., 20.}), unwrap(make_wire(m, e))));
        Sets r{explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., W, 0.})).shape).front(), {}, {}, {}};
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + W / 2.) < 1e-12; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - W / 2.) < 1e-12; });
        for (auto g : faces_where(m, r.solid, [](const point<T, 3> &p) { return p[2] > 0.4; }))
        {
            std::vector<T> xs;
            for (auto v : explore<VertexId>(m, ShapeId{g}))
                xs.push_back(m.vertex(v).pnt[0]);
            const bool end = std::ranges::all_of(xs, [&](T x) { return std::abs(x) < 1e-9; }) || std::ranges::all_of(xs, [&](T x) { return std::abs(x - Lx) < 1e-9; });
            if (!end && !std::ranges::contains(r.f1, g) && !std::ranges::contains(r.f2, g))
                r.mid.push_back(g);
        }
        return r;
    }

    /// A straight rib standing alone, 3 long, W wide, H high, its top cut in two coplanar faces along the line from (a, -W/2) to (b, W/2).
    Sets oblique_rib(Model<T> &m, T a = 1.2, T b = 1.8)
    {
        const T y = W / 2.;
        Sets r{extrude(m, {line(m, {0., -y, 0.}, {3., -y, 0.}), line(m, {3., -y, 0.}, {3., y, 0.}), line(m, {3., y, 0.}, {0., y, 0.}), line(m, {0., y, 0.}, {0., -y, 0.})}, H), {}, {}, {}};
        const auto top = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[2] - H) < 1e-12; }).front();
        const auto e = line(m, {a, -y, H}, {b, y, H});
        const auto &ed = m.edge(e);
        const auto pc = std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{{a, -y}, {b, y}}, std::vector<T>{ed.u1, ed.u1, ed.u2, ed.u2}, 1);
        r.mid = unwrap(split_face(m, top, std::vector<FaceCut<T>>{{e, pc}})).faces;
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - y) < 1e-12; });
        return r;
    }

    /// The faces a refusal says to add to the set `name` ("faces1", "middle", "faces2"): the advice read as written.
    std::vector<FaceId> to_add(const std::string &message, const std::string &name)
    {
        std::vector<FaceId> r;
        const auto at = message.find("to " + name + " ");
        if (at == std::string::npos)
            return r;
        const auto end = message.find(';', at);
        const std::string part = message.substr(at, end == std::string::npos ? std::string::npos : end - at);
        const std::regex id{"FaceId\\((\\d+)\\)"};
        for (auto it = std::sregex_iterator(part.begin(), part.end(), id); it != std::sregex_iterator(); ++it)
            r.push_back(FaceId{std::uint32_t(std::stoul((*it)[1].str()))});
        return r;
    }

    /// The sets of s completed as the refusal r of a full round says (`to_add`).
    Sets completed(const Sets &s, const BuildResult<SolidId> &r)
    {
        auto x = s;
        for (auto [name, set] : {std::pair{"faces1", &x.f1}, std::pair{"middle", &x.mid}, std::pair{"faces2", &x.f2}})
            for (auto f : to_add(r.error().message, name))
                set->push_back(f);
        return x;
    }

    /// The refusal of the full round of the sets w: its code, a part of its message; the model unchanged.
    BuildResult<SolidId> refused(Model<T> &m, const Sets &w, const std::string &why, const FilletOptions<T> &o = {})
    {
        const auto before = census(m);
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        CHECK_FALSE(r.has_value());
        if (r)
            return r;
        MESSAGE(r.error().message);
        CHECK_EQ(r.error().code, BuildErrc::NonGeneric);
        CHECK_NE(r.error().message.find(why), std::string::npos);
        CHECK_EQ(census(m), before);
        return r;
    }
}

TEST(tests_brep_full_round_sets, hump)
{
    // the top of a rib in three faces joined tangentially along it (flat, an arc, a ramp): the
    // middle a set of three faces, the guide a chain of three edges; a half cylinder, a part of a
    // torus and a half cylinder, exact; the volume of the closed form (the section, the area
    // 2 r^2 (1 - pi/4), swept along the line of its centroid, a depth d under the top)
    Model<T> m;
    const auto w = hump(m);
    ASSERT_EQ(w.mid.size(), 3u);
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    const auto dt = ms(t0);
    expect_valid(m, r);
    const T r0 = W / 2., A = r0 * r0 * across, d = r0 * (5. / 3. - pi / 2.) / across, th = pi / 6., R = 1.;
    const T x0 = 1. + R * std::sin(th) - d * std::sin(th);
    const T expected = A * (1. + th * (R - d) + (3. - x0) / std::cos(th));
    // (the volume of the rib: its profile, the area under the flat, the arc and the ramp, times W;
    // the volume integral of the solid given is a few 1e-9 off)
    const T xa = 1. + R * std::sin(th), za = 1.5 - R + R * std::cos(th), zl = za - (3. - xa) * std::tan(th);
    const T given = (1.5 + (1.5 - R) * R * std::sin(th) + R * std::sin(th) * R * std::cos(th) / 2. + R * R * th / 2. + (3. - xa) * (za + zl) / 2.) * W;
    MESSAGE("hump: volume integral of the solid given off by " << volume(m, w.solid) - given);
    const T dv = given - volume(m, r);
    MESSAGE("hump: " << dt << " ms, volume taken off " << std::setprecision(12) << dv << ", expected " << expected << ", gap " << std::abs(dv - expected));
    ASSERT_NEAR(expected, 0.087414065828, 1e-12);
    ASSERT_NEAR(dv, expected, 1e-9);
    ASSERT_EQ(n_faces(m, r), 8u);
    const auto fillets = above(m, r, 0.2);
    std::vector<FaceId> exact;
    for (auto f : explore<FaceId>(m, ShapeId{r}))
        if (dynamic_cast<const CylindricalSurface<T> *>(m.face(f).surface.get()) || dynamic_cast<const ToroidalSurface<T> *>(m.face(f).surface.get()))
            exact.push_back(f);
    ASSERT_EQ(exact.size(), 3u);
    ASSERT_EQ(expect_tangent(m, r, exact), 2u);
}

TEST(tests_brep_full_round_sets, oblique_middle)
{
    // the top of a rib cut obliquely in two coplanar faces: the break meets the sides at different
    // stations (the contact on the middle passes from one face to the other in between); the
    // fillets of the pieces, on one cylinder, merged: the solid of the top unified first, one face
    Model<T> m;
    const auto w = oblique_rib(m);
    ASSERT_EQ(w.mid.size(), 2u);
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    expect_valid(m, r);
    Model<T> m2;
    const auto w2 = oblique_rib(m2);
    auto uses = m2.shell(m2.solid(w2.solid).outer).faces;
    (void)unify_faces(m2, uses, 1e-6);
    const auto top = faces_where(m2, w2.solid, [](const point<T, 3> &p) { return std::abs(p[2] - H) < 1e-12; });
    ASSERT_EQ(top.size(), 1u);
    const auto r2 = unwrap(fillet_full_round(m2, w2.solid, w2.f1, top, w2.f2, tight()));
    const T r0 = W / 2.;
    MESSAGE("oblique middle: " << n_faces(m, r) << " faces (unified first: " << n_faces(m2, r2) << "), volume gap " << volume(m, r) - volume(m2, r2));
    ASSERT_EQ(n_faces(m, r), n_faces(m2, r2));
    ASSERT_NEAR(volume(m, r), volume(m2, r2), 1e-9);
    ASSERT_NEAR(volume(m, w.solid) - volume(m, r), r0 * r0 * across * 3., 1e-9);
    std::size_t cylinders = 0;
    for (auto f : explore<FaceId>(m, ShapeId{r}))
        cylinders += dynamic_cast<const CylindricalSurface<T> *>(m.face(f).surface.get()) != nullptr;
    ASSERT_EQ(cylinders, 1u);
}

TEST(tests_brep_full_round_sets, incomplete_sets)
{
    // a side or the middle given in part: the refusal names the faces to add to each set; added
    // as it says, the full round is built
    {
        // the L wall, a plane on each side (the first leg): its flanks go on along the top
        Model<T> m;
        const auto w = l_wall(m);
        auto part = w;
        const auto leg = faces_where(m, w.solid, [](const point<T, 3> &p) { return p[0] <= 1e-9 && p[1] <= 1e-9; });
        auto first = [&](const std::vector<FaceId> &fs) {
            std::vector<FaceId> r;
            for (auto f : fs)
                if (std::ranges::contains(leg, f))
                    r.push_back(f);
            return r;
        };
        part.f1 = first(w.f1), part.f2 = first(w.f2);
        ASSERT_EQ(part.f1.size(), 1u);
        const auto res = refused(m, part, "the sides or the middle go on tangentially past the faces given");
        const auto done = completed(part, res);
        ASSERT_EQ(done.f1.size(), 3u);
        ASSERT_EQ(done.f2.size(), 3u);
        const auto r = unwrap(fillet_full_round(m, done.solid, done.f1, done.mid, done.f2, tight()));
        expect_valid(m, r);
        ASSERT_NEAR(l_volume() - volume(m, r), 0.159972133404, 1e-9);
        // one face per side: the same refusal (it was "a rounded end of several faces: unify_faces")
        const auto one = refused(m, Sets{w.solid, {part.f1}, w.mid, {part.f2}}, "add to faces1");
        ASSERT_EQ(to_add(one.error().message, "faces1").size(), 2u);
    }
    {
        // the hump, its middle piece of top only: the middle goes on both ways
        Model<T> m;
        const auto w = hump(m);
        for (auto g : w.mid)
        {
            const auto res = refused(m, Sets{w.solid, w.f1, {g}, w.f2}, "add to middle");
            const auto done = completed(Sets{w.solid, w.f1, {g}, w.f2}, res);
            ASSERT_EQ(done.mid.size(), 3u);
            expect_valid(m, unwrap(fillet_full_round(m, done.solid, done.f1, done.mid, done.f2)));
        }
    }
    {
        // the blade in patches, its lower patches only
        Model<T> m;
        const auto b = blade(m, {0.5});
        const Sets lower{b.solid, {b.suction[0]}, {b.trailing[0]}, {b.pressure[0]}};
        const auto res = refused(m, lower, "the sides or the middle go on tangentially past the faces given");
        const auto done = completed(lower, res);
        ASSERT_EQ(done.f1.size(), 2u);
        ASSERT_EQ(done.mid.size(), 2u);
        ASSERT_EQ(done.f2.size(), 2u);
        expect_valid(m, unwrap(fillet_full_round(m, done.solid, done.f1, done.mid, done.f2)));
    }
}

namespace
{
    /// A thin wall whose edge follows a stadium (the ring between two stadiums, rho and rho + Wr from the segment x in [0, Ls], y = 0, extruded by Hs).
    constexpr T Ls = 2., rho_s = 0.6, Ws = 0.3, Hs = 1.;

    std::vector<EdgeId> stadium(Model<T> &m, T half)
    {
        return {line(m, {0., -half, 0.}, {Ls, -half, 0.}), arc(m, {Ls, 0., 0.}, half, -pi / 2., pi / 2.), line(m, {Ls, half, 0.}, {0., half, 0.}),
                arc(m, {0., 0., 0.}, half, pi / 2., 3. * pi / 2.)};
    }

    Sets stadium_wall(Model<T> &m)
    {
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-20., 20., -20., 20.}),
                                        unwrap(make_wire(m, stadium(m, rho_s + Ws))), std::vector<WireId>{unwrap(make_wire(m, stadium(m, rho_s)))}));
        Sets r{explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., Hs})).shape).front(), {}, {}, {}};
        auto dist = [](const point<T, 3> &p) { return std::hypot(p[0] - std::clamp(p[0], 0., Ls), p[1]); };
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(dist(p) - rho_s) < 1e-9; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(dist(p) - rho_s - Ws) < 1e-9; });
        std::erase_if(r.f1, [&](FaceId g) { return n_heights(m, g) != 2; });
        std::erase_if(r.f2, [&](FaceId g) { return n_heights(m, g) != 2; });
        r.mid = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[2] - Hs) < 1e-12; });
        return r;
    }
}

TEST(tests_brep_full_round_sets, refusals)
{
    {
        // the stadium wall, a plane on each side: its flanks go on round the loop (it was "a middle
        // face with holes: split it"); given whole, a chain round a loop, not handled yet: the
        // edges of the top filleted at a radius under half its width instead
        Model<T> m;
        const auto w = stadium_wall(m);
        ASSERT_EQ(w.f1.size(), 4u);
        ASSERT_EQ(w.f2.size(), 4u);
        auto plane = [&](const std::vector<FaceId> &fs) {
            for (auto f : fs)
                if (dynamic_cast<const Plane<T> *>(m.face(f).surface.get()))
                    return std::vector<FaceId>{f};
            return std::vector<FaceId>{};
        };
        const Sets part{w.solid, plane(w.f1), w.mid, plane(w.f2)};
        const auto res = refused(m, part, "the sides or the middle go on tangentially past the faces given");
        const auto done = completed(part, res);
        ASSERT_EQ(done.f1.size(), 4u);
        ASSERT_EQ(done.f2.size(), 4u);
        const auto loop = refused(m, done, "fillet the edges of the middle with the sides instead, at a radius under half its width");
        std::vector<EdgeId> edges;
        for (auto e : explore<EdgeId>(m, ShapeId{w.mid.front()}))
            edges.push_back(e);
        expect_valid(m, unwrap(fillet(m, w.solid, edges, 0.49 * Ws)));
    }
    {
        // a rib whose top is a ridge (two planes): no ball tangent there; the edges of the middle
        // faces with the sides filleted instead
        Model<T> m;
        const T y = W / 2.;
        const std::vector<EdgeId> e{line(m, {0., -y, 0.}, {0., y, 0.}), line(m, {0., y, 0.}, {0., y, H}), line(m, {0., y, H}, {0., 0., H + 0.1}),
                                    line(m, {0., 0., H + 0.1}, {0., -y, H}), line(m, {0., -y, H}, {0., -y, 0.})};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, X, Y}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{3., 0., 0.})).shape).front();
        const Sets w{s, faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12; }),
                     faces_where(m, s, [&](const point<T, 3> &p) { return p[2] > H - 1e-12; }), faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] - y) < 1e-12; })};
        ASSERT_EQ(w.mid.size(), 2u);
        (void)refused(m, w, "fillet the edges of the middle faces with the sides instead, at a radius under half the width");
        std::vector<EdgeId> edges;
        for (auto g : w.mid)
            for (auto x : explore<EdgeId>(m, ShapeId{g}))
                for (auto side : {w.f1.front(), w.f2.front()})
                    if (std::ranges::contains(explore<EdgeId>(m, ShapeId{side}), x))
                        edges.push_back(x);
        ASSERT_EQ(edges.size(), 2u);
        expect_valid(m, unwrap(fillet(m, s, edges, 0.49 * y)));
    }
}

TEST(tests_brep_full_round_sets, one_face_on_both_sides_in_pieces)
{
    // a U of one face (walls and floor of one B-spline of degree 1) closed by a flat top, split
    // across at x = 1 (the U and the top each in two faces): the same faces on both sides with
    // sets, not handled; unified as the refusal says (one face on each side and one in the
    // middle), the full round of one face on both sides is built
    Model<T> m;
    const T w = 0.5, h = 1., L = 2.;
    const auto u = std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{{0., -w / 2., h}, {0., -w / 2., 0.}, {0., w / 2., 0.}, {0., w / 2., h}},
                                                   std::vector<T>{0., 0., 1. / 3., 2. / 3., 1., 1.}, 1);
    const auto a = unwrap(make_vertex(m, point<T, 3>{0., -w / 2., h})), b = unwrap(make_vertex(m, point<T, 3>{0., w / 2., h}));
    const std::vector<EdgeId> e{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{u}, 0., 1., a, b)), unwrap(make_edge(m, b, a))};
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, X, Y}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{L, 0., 0.})).shape).front();
    (void)unwrap(split(m, ShapeId{s}, std::shared_ptr<Surface<T, 3>>{std::make_shared<Plane<T>>(ax2<T, 3>{{{1., 0., 0.}, X, Y}}, std::array<T, 4>{-5., 5., -5., 5.})}));
    auto sets = [&] {
        Sets r{s, {}, {}, {}};
        for (auto g : explore<FaceId>(m, ShapeId{s}))
        {
            if (dynamic_cast<const Plane<T> *>(m.face(g).surface.get()))
            {
                // (the top: at the height h, along x; the ends, at x = 0 and L, have their two vertices there too)
                std::vector<T> xs;
                for (auto v : explore<VertexId>(m, ShapeId{g}))
                    xs.push_back(m.vertex(v).pnt[0]);
                if (std::ranges::contains(faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[2] - h) < 1e-12; }), g) &&
                    std::ranges::max(xs) - std::ranges::min(xs) > 0.5)
                    r.mid.push_back(g);
            }
            else
                r.f1.push_back(g), r.f2.push_back(g);
        }
        return r;
    };
    const auto w2 = sets();
    ASSERT_EQ(w2.mid.size(), 2u);
    ASSERT_EQ(w2.f1.size(), 2u);
    (void)refused(m, w2, "give one face on each side and one in the middle (unify_faces merges");
    auto uses = m.shell(m.solid(s).outer).faces;
    (void)unify_faces(m, uses, 1e-6);
    const auto w3 = sets();
    ASSERT_EQ(w3.mid.size(), 1u);
    ASSERT_EQ(w3.f1.size(), 1u);
    const auto r = unwrap(fillet_full_round(m, s, w3.f1, w3.mid, w3.f2));
    expect_valid(m, r);
}
