// Full round fillets on sets of faces (stage 8, docs/sources/design/brep_palier8_face_blends.md,
// § 3; PR 7, docs/sources/design/brep8_pr07_full_round_face_sets.md): sides and middle each made
// of faces joined tangentially, the guide a chain of edges, the contacts passing from face to face
// where the faces of the three sets do not break at the same places.
#include <gbs-brep/mesh.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>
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
#include <format>
#include <map>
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
            MESSAGE(to_string(e.issue) << " " << e.detail);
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

    /// The tolerance of the entities made by the fixtures (lowered with the scale of a piece: a
    /// model at 1e-3 made at 1e-6 would hold no break finer than a thousandth of its size).
    T fixture_tol = 1e-6;

    /// The prism of height h on the closed chain of edges of the plane z = 0.
    SolidId extrude(Model<T> &m, const std::vector<EdgeId> &edges, T h)
    {
        MakeFaceOptions<T> mo;
        mo.tol = fixture_tol;
        SweepOptions<T> so;
        so.tol = fixture_tol;
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-20., 20., -20., 20.}),
                                        unwrap(make_wire(m, edges, fixture_tol)), std::vector<WireId>{}, mo));
        return explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., h}, so)).shape).front();
    }

    EdgeId line(Model<T> &m, const point<T, 3> &a, const point<T, 3> &b)
    {
        return unwrap(make_edge(m, a, b, fixture_tol));
    }

    /// The arc of the circle of centre c and radius r from a1 to a2 about the normal n (x along X).
    EdgeId arc(Model<T> &m, const point<T, 3> &c, T r, T a1, T a2, const point<T, 3> &n = {0., 0., 1.})
    {
        return unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{c, n, X}}, a1, a2)}, fixture_tol));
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
    Sets l_wall(Model<T> &m, T delta = 0., bool rounded = false, T advance = 0.)
    {
        const T R = rho + W + delta;
        const std::array<point<T, 3>, 4> in{{{-L, 0., 0.}, {0., 0., 0.}, {rho, rho, 0.}, {rho, rho + L, 0.}}};
        const std::array<point<T, 3>, 4> out{{{-L, -W, 0.}, {-delta, -W, 0.}, {rho + W, rho + delta, 0.}, {rho + W, rho + L, 0.}}};
        std::vector<EdgeId> e{line(m, in[0], in[1]), arc(m, {0., rho, 0.}, rho, -pi / 2., 0.), line(m, in[2], in[3])};
        // (a rounded end; `advance`: its centre that much back along the leg, the arc through the
        // ends of the flanks meeting them at a sine of advance / its radius: nearly tangent)
        const T re = std::hypot(W / 2., advance), a0 = std::atan2(advance, W / 2.);
        e.push_back(rounded ? arc(m, {rho + W / 2., rho + L - advance, 0.}, re, a0, pi - a0) : line(m, in[3], out[3]));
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

    /// The L wall of `l_wall` scaled by k, its outer bend delta (scaled already) off concentric.
    Sets l_wall_scaled(Model<T> &m, T delta, T k)
    {
        const T Lk = L * k, rk = rho * k, Wk = W * k, Hk = H * k, R = rk + Wk + delta;
        const std::array<point<T, 3>, 4> in{{{-Lk, 0., 0.}, {0., 0., 0.}, {rk, rk, 0.}, {rk, rk + Lk, 0.}}};
        const std::array<point<T, 3>, 4> out{{{-Lk, -Wk, 0.}, {-delta, -Wk, 0.}, {rk + Wk, rk + delta, 0.}, {rk + Wk, rk + Lk, 0.}}};
        std::vector<EdgeId> e{line(m, in[0], in[1]), arc(m, {0., rk, 0.}, rk, -pi / 2., 0.), line(m, in[2], in[3]), line(m, in[3], out[3]), line(m, out[3], out[2]),
                              arc(m, {-delta, rk + delta, 0.}, R, 0., pi / 2., {0., 0., -1.}), line(m, out[1], out[0]), line(m, out[0], in[0])};
        Sets r{extrude(m, e, Hk), {}, {}, {}};
        auto on = [&](const std::array<point<T, 3>, 4> &cloud) {
            auto fs = faces_where(m, r.solid, [&](const point<T, 3> &p) {
                return std::ranges::any_of(cloud, [&](const point<T, 3> &q) { return std::hypot(p[0] - q[0], p[1] - q[1]) < 1e-9 * k; });
            });
            std::erase_if(fs, [&](FaceId f) { return n_heights(m, f) != 2; });
            return fs;
        };
        r.f1 = on(in);
        r.f2 = on(out);
        r.mid = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - Hk) < 1e-12 * k; });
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
    Blade blade(Model<T> &m, const std::vector<T> &at, bool g1_leading_edge = false)
    {
        constexpr std::size_t nu = 5, nv = 4;
        const std::array<T, nv> z{0., 0.5, 1., 1.5}, e{0.04, 0.035, 0.03, 0.022}, xte{1., 1.04, 1.1, 1.18}, twist{0., 0.06, 0.12, 0.2};
        // (a leading edge G1: the second poles of both sides along the opposite normals, code review of PR 7)
        const T lx = g1_leading_edge ? 0. : 0.05, ly = g1_leading_edge ? 0.05 : 0.08;
        const std::array<std::array<T, 2>, nu - 1> up{{{0., 0.}, {lx, ly}, {0.4, 0.16}, {0.8, 0.1}}}, down{{{0., 0.}, {lx, -0.05}, {0.4, -0.04}, {0.8, -0.03}}};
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
        // (one form for the list, the contract of the message: "FaceId(i), FaceId(j)", second code review)
        CHECK_EQ(res.error().message.find(" and FaceId("), std::string::npos);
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
        // face with holes: split it", then "round a loop, not handled yet"): the faces to add
        // named, as for an open chain (PR 7b); given whole, built (tests_brep_full_round_chain_loops);
        // the edges of the top filleted at a radius under half its width, as before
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
        const auto res = refused(m, part, "go on tangentially past the faces given");
        CHECK_EQ(res.error().reason, RefusalReason::PartialChain);
        CHECK_EQ(res.error().message.find("round a loop"), std::string::npos);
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

// ---- code review of PR 7 and usage report of its documentation

namespace
{
    /// A straight rib standing alone along x, 3 long, W wide, H high: its flanks and its top in one face each.
    Sets rib(Model<T> &m)
    {
        const T y = W / 2.;
        Sets r{extrude(m, {line(m, {0., -y, 0.}, {3., -y, 0.}), line(m, {3., -y, 0.}, {3., y, 0.}), line(m, {3., y, 0.}, {0., y, 0.}), line(m, {0., y, 0.}, {0., -y, 0.})}, H), {}, {}, {}};
        return r;
    }

    /// The face of s holding the middle of the polyline pts, cut along it.
    std::vector<FaceId> cut(Model<T> &m, SolidId s, const point<T, 3> &at, const std::vector<point<T, 3>> &pts)
    {
        const auto f = face_near(m, s, at);
        REQUIRE(f.valid());
        const auto &srf = *m.face(f).surface;
        std::vector<VertexId> vs;
        for (const auto &p : pts)
            vs.push_back(unwrap(make_vertex(m, p, fixture_tol)));
        std::vector<FaceCut<T>> cuts;
        for (std::size_t i = 0; i + 1 < pts.size(); ++i)
        {
            const auto e = unwrap(make_edge(m, vs[i], vs[i + 1], fixture_tol));
            const auto &ed = m.edge(e);
            const auto a = extrema_surf_pnt(srf, pts[i], 1e-12, std::array<std::size_t, 2>{20, 20});
            const auto b = extrema_surf_pnt(srf, pts[i + 1], 1e-12, std::array<std::size_t, 2>{20, 20});
            cuts.push_back({e, std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{{a[0], a[1]}, {b[0], b[1]}}, std::vector<T>{ed.u1, ed.u1, ed.u2, ed.u2}, 1)});
        }
        return unwrap(split_face(m, f, cuts, fixture_tol)).faces;
    }

    std::vector<FaceId> cut(Model<T> &m, SolidId s, const point<T, 3> &p, const point<T, 3> &q)
    {
        return cut(m, s, 0.5 * (p + q), std::vector<point<T, 3>>{p, q});
    }

    /// The sets of a rib cut in pieces: the faces of its top and of its flanks.
    void collect(const Model<T> &m, Sets &r)
    {
        const T y = W / 2.;
        r.mid = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[2] - H) < 1e-12; });
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - y) < 1e-12; });
    }

    /// The volume a full round takes off the rib (closed form: the rib given is a box).
    T rib_taken(const Model<T> &m, SolidId r)
    {
        return 3. * W * H - volume(m, r);
    }

    constexpr T rib_closed_form = (W / 2.) * (W / 2.) * (2. - pi / 2.) * 3.;

    FilletOptions<T> with_tol(T tol)
    {
        FilletOptions<T> o;
        o.tol = tol;
        return o;
    }
}

TEST(tests_brep_full_round_sets, breaks_nearly_aligned_on_the_guide)
{
    // (review 1) the top cut across at x = 1.5 + eps, the first flank at x = 1.5: an edge of the
    // guide eps long, between 10 and 100 tol (the fillet of edges of that chain is refused the
    // same way, stage 4): refused, naming the two faces of the middle whose edge with the first
    // side is that short, with what to do; done as it says (the top unified), built
    const T y = W / 2.;
    for (T eps : {1e-6, 5e-6, 2e-5})
    {
        INFO("eps " << eps);
        Model<T> m;
        auto r = rib(m);
        (void)cut(m, r.solid, {1.5 + eps, -y, H}, {1.5 + eps, y, H});
        (void)cut(m, r.solid, {1.5, -y, 0.}, {1.5, -y, H});
        collect(m, r);
        const auto res = refused(m, r, "unify_faces", with_tol(1e-6));
        CHECK_EQ(res.error().message.find("a contact ends at a vertex of a face"), std::string::npos);
        for (auto g : r.mid)
            CHECK(std::ranges::contains(res.error().shapes, ShapeId{g}));
        auto uses = m.shell(m.solid(r.solid).outer).faces;
        (void)unify_faces(m, uses, 1e-6);
        collect(m, r);
        REQUIRE_EQ(r.mid.size(), 1u);
        const auto built = unwrap(fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, with_tol(1e-6)));
        expect_valid(m, built);
    }
}

TEST(tests_brep_full_round_sets, crossing_found_precisely)
{
    // (review 2) the first flank cut obliquely from (x = 1, z = 0) to (x = 2, z = 1): the contact,
    // at z = H - W/2, crosses the cut at x = 1.75. The vertex of the result there on the cut
    // within tol / 10 of it, the volume within 1e-9 of the closed form, and built at tol = 1e-8
    const T y = W / 2.;
    for (T tol : {1e-7, 1e-8})
    {
        INFO("tol " << tol);
        Model<T> m;
        auto r = rib(m);
        (void)cut(m, r.solid, {1., -y, 0.}, {2., -y, H});
        collect(m, r);
        const auto res = fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, with_tol(tol));
        if (!res)
            MESSAGE(res.error().message);
        REQUIRE(res.has_value());
        expect_valid(m, *res);
        CHECK(std::abs(rib_taken(m, *res) - rib_closed_form) < 1e-9);
        // the vertex of the contact on the cut (x = 1 + z): its distance to the cut line
        T gap = std::numeric_limits<T>::infinity();
        for (auto v : explore<VertexId>(m, ShapeId{*res}))
        {
            const auto p = m.vertex(v).pnt;
            if (std::abs(p[1] + y) < 1e-6 && std::abs(p[2] - (H - W / 2.)) < 1e-3)
                gap = std::min(gap, std::abs(p[0] - (1. + p[2])) / std::sqrt(2.));
        }
        MESSAGE("vertex off the cut by " << gap);
        CHECK(gap <= tol / 10.);
    }
}

TEST(tests_brep_full_round_sets, contacts_joined_when_merged)
{
    // (review 3) the top cut obliquely: the fillets of the pieces merged into one cylinder, the
    // edges of their contacts joined: the vertices and edges of the solid with the top unified first
    Model<T> m;
    const auto w = oblique_rib(m);
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    Model<T> m2;
    const auto w2 = oblique_rib(m2);
    auto uses = m2.shell(m2.solid(w2.solid).outer).faces;
    (void)unify_faces(m2, uses, 1e-6);
    const auto top = faces_where(m2, w2.solid, [](const point<T, 3> &p) { return std::abs(p[2] - H) < 1e-12; });
    const auto r2 = unwrap(fillet_full_round(m2, w2.solid, w2.f1, top, w2.f2, tight()));
    expect_valid(m, r);
    CHECK_EQ(explore<VertexId>(m, ShapeId{r}).size(), explore<VertexId>(m2, ShapeId{r2}).size());
    CHECK_EQ(explore<EdgeId>(m, ShapeId{r}).size(), explore<EdgeId>(m2, ShapeId{r2}).size());
}

namespace
{
    /// What a solid keeps of the tolerances promised (second code review): see `kept`.
    struct Kept
    {
        T turn{}, gap{};
    };
    Kept kept(const Model<T> &m, SolidId r);
}

TEST(tests_brep_full_round_sets, blade_narrow_band)
{
    // (review 4) the blade cut at v = 1/2 and 1/2 + w on its three faces: a band of patches
    // narrower than the contacts are apart along the guide; built, or refused cleanly with what to do
    for (T w : {1e-3, 3e-3, 1e-2})
    {
        INFO("band " << w);
        Model<T> m;
        const auto b = blade(m, {0.5, 0.5 + w});
        const auto before = census(m);
        const auto res = fillet_full_round(m, b.solid, b.suction, b.trailing, b.pressure);
        if (!res)
        {
            MESSAGE(res.error().message);
            CHECK_EQ(res.error().message.find("out of bounds"), std::string::npos);
            CHECK_NE(res.error().message.find("unify_faces"), std::string::npos);
            CHECK_EQ(census(m), before);
            continue;
        }
        expect_valid(m, *res);
        // (the volume of the blade uncut within that of the blade in patches, second code review)
        Model<T> m0;
        const auto whole = blade(m0, {});
        const auto r0 = unwrap(fillet_full_round(m0, whole.solid, whole.suction, whole.trailing, whole.pressure));
        CHECK(std::abs((volume(m, b.solid) - volume(m, *res)) - (volume(m0, whole.solid) - volume(m0, r0))) < 2e-8);
        const auto kp = kept(m, *res);
        CHECK(kp.turn <= 1e-5);
        CHECK(kp.gap <= 1e-5);
    }
}

TEST(tests_brep_full_round_sets, nearly_tangent_end)
{
    // (review 5) the L wall, its far end an arc meeting the flanks at a sine of 0.01: the
    // refusal of its free end gives the angular_tol and the tol of a rounded end (PR 6), the
    // faces named; raised as it says, the rounded end is built
    Model<T> m;
    const auto w = l_wall(m, 0., true, 0.01 * W / 2.);
    const auto res = refused(m, w, "raise angular_tol over", tight());
    const auto &msg = res.error().message;
    auto value_after = [&](const std::string &what) {
        const auto at = msg.find(what);
        REQUIRE(at != std::string::npos);
        return std::stod(msg.substr(at + what.size()));
    };
    FilletOptions<T> o = tight();
    o.angular_tol = value_after("raise angular_tol over ") * 1.05;
    if (msg.find(" and tol over ") != std::string::npos)
        o.tol = value_after(" and tol over ") * 1.05;
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o));
    expect_valid(m, r);
    std::size_t spheres = 0;
    for (auto f : explore<FaceId>(m, ShapeId{r}))
        spheres += dynamic_cast<const SphericalSurface<T> *>(m.face(f).surface.get()) != nullptr;
    CHECK_EQ(spheres, 1u);
}

TEST(tests_brep_full_round_sets, band_without_contact)
{
    // (review 6, 9) the first flank cut along its length just under the top: a band along the
    // middle that holds no contact. Given with the face under it: refused, naming the band,
    // whatever their order, advising unify_faces; unified, built. Given alone (one face per
    // set): the contact runs off it, onto the face under it, which the refusal says to add
    const T y = W / 2.;
    for (bool band_first : {true, false})
    {
        Model<T> m;
        auto r = rib(m);
        (void)cut(m, r.solid, {0., -y, H - 0.01}, {3., -y, H - 0.01});
        collect(m, r);
        const auto band = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12 && p[2] >= H - 0.01 - 1e-12; });
        REQUIRE_EQ(band.size(), 1u);
        std::ranges::sort(r.f1, [&](FaceId a, FaceId) { return (a == band.front()) == band_first; });
        const auto res = refused(m, r, "unify_faces", tight());
        CHECK(std::ranges::contains(res.error().shapes, ShapeId{band.front()}));
        auto uses = m.shell(m.solid(r.solid).outer).faces;
        (void)unify_faces(m, uses, 1e-6);
        collect(m, r);
        REQUIRE_EQ(r.f1.size(), 1u);
        const auto built = unwrap(fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, tight()));
        expect_valid(m, built);
        CHECK(std::abs(rib_taken(m, built) - rib_closed_form) < 1e-9);
    }
    {
        Model<T> m;
        auto r = rib(m);
        (void)cut(m, r.solid, {0., -y, H - 0.01}, {3., -y, H - 0.01});
        collect(m, r);
        const auto band = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12 && p[2] >= H - 0.01 - 1e-12; });
        const Sets one{r.solid, band, r.mid, r.f2};
        const auto res = refused(m, one, "add to faces1", tight());
        const auto done = completed(one, res);
        REQUIRE_EQ(done.f1.size(), 2u);
        // (the band and the face under it: the refusal of the band, then unified as it says)
        const auto again = refused(m, done, "unify_faces", tight());
        (void)again;
    }
}

TEST(tests_brep_full_round_sets, face_off_the_middle_holding_a_contact)
{
    // (review 7) a V cut in the first flank from the floor, its apex above the contact line: the
    // contact passes onto the V and back, the V does not reach the middle; refused, naming the
    // V, advising unify_faces (coplanar faces); unified, built
    const T y = W / 2.;
    Model<T> m;
    auto r = rib(m);
    (void)cut(m, r.solid, {0.3, -y, 0.3}, std::vector<point<T, 3>>{{1.2, -y, 0.}, {1.5, -y, 0.8}, {1.8, -y, 0.}});
    collect(m, r);
    const auto vee = face_near(m, r.solid, {1.5, -y, 0.4});
    const auto res = refused(m, r, "unify_faces", tight());
    CHECK(std::ranges::contains(res.error().shapes, ShapeId{vee}));
    auto uses = m.shell(m.solid(r.solid).outer).faces;
    (void)unify_faces(m, uses, 1e-6);
    collect(m, r);
    const auto built = unwrap(fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, tight()));
    expect_valid(m, built);
}

TEST(tests_brep_full_round_sets, face_given_twice)
{
    // (review 8) the rim of a disc given twice in the middle: the same as given once (a loop of
    // one face, PR 4), not a set of faces
    Model<T> m;
    const auto c = unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(1., 1., ax2<T, 3>{{{0., 0., 0.}, Z, X}}, 0., 2. * pi)}));
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), unwrap(make_wire(m, std::vector<EdgeId>{c}))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 0.3})).shape).front();
    std::vector<FaceId> bottom, top, rim;
    for (auto g : explore<FaceId>(m, ShapeId{s}))
        if (!dynamic_cast<const Plane<T> *>(m.face(g).surface.get()))
            rim.push_back(g);
        else if (std::ranges::contains(faces_where(m, s, [](const point<T, 3> &p) { return p[2] > 0.29; }), g))
            top.push_back(g);
        else
            bottom.push_back(g);
    REQUIRE_EQ(rim.size(), 1u);
    const auto once = unwrap(fillet_full_round(m, s, bottom, rim, top));
    const auto twice = fillet_full_round(m, s, std::vector<FaceId>{bottom.front(), bottom.front()}, std::vector<FaceId>{rim.front(), rim.front()}, top);
    if (!twice)
        MESSAGE(twice.error().message);
    REQUIRE(twice.has_value());
    CHECK(std::abs(volume(m, *twice) - volume(m, once)) < 1e-12);
}

TEST(tests_brep_full_round_sets, geometry_of_one_face_each)
{
    // (usage 1) full_round_geometry takes one face per set: its refusal of a side that goes on
    // does not say to add faces to it, but to give the sets to fillet_full_round, which builds them
    Model<T> m;
    const auto w = l_wall(m);
    const auto leg = faces_where(m, w.solid, [](const point<T, 3> &p) { return p[0] <= 1e-9 && p[1] <= 1e-9; });
    FaceId a, b;
    for (auto f : w.f1)
        if (std::ranges::contains(leg, f))
            a = f;
    for (auto f : w.f2)
        if (std::ranges::contains(leg, f))
            b = f;
    const auto g = full_round_geometry(m, w.solid, a, w.mid.front(), b);
    REQUIRE_FALSE(g.has_value());
    MESSAGE(g.error().message);
    CHECK_NE(g.error().message.find("fillet_full_round"), std::string::npos);
    CHECK_EQ(g.error().message.find("add to faces1"), std::string::npos);
    // (the reason that of the overload of lists, PartialChain; it was Unspecified, code review of PR 7b)
    CHECK_EQ(g.error().reason, RefusalReason::PartialChain);
    const auto gl = full_round_geometry(m, w.solid, std::vector<FaceId>{a}, w.mid, std::vector<FaceId>{b});
    REQUIRE_FALSE(gl.has_value());
    CHECK_EQ(gl.error().reason, RefusalReason::PartialChain);
    expect_valid(m, unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2)));
}

TEST(tests_brep_full_round_sets, rounded_end_in_a_set)
{
    // (usage 2) the half cylinder of the rounded end of the L wall given with the first flank
    // (it is tangent to it): refused, naming it, saying to leave it out; left out, built
    Model<T> m;
    const auto w = l_wall(m, 0., true);
    const auto end = face_near(m, w.solid, {rho + W / 2., rho + L + W / 2., H / 2.});
    REQUIRE(end.valid());
    auto with = w;
    with.f1.push_back(end);
    const auto res = refused(m, with, "leave it out", tight());
    CHECK(std::ranges::contains(res.error().shapes, ShapeId{end}));
    expect_valid(m, unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight())));
}

TEST(tests_brep_full_round_sets, same_set_on_both_sides)
{
    // (usage 3) the same set given as both sides by mistake: a message of its own
    Model<T> m;
    const auto w = l_wall(m);
    (void)refused(m, Sets{w.solid, w.f1, w.mid, w.f1}, "the same faces given as both sides");
}

TEST(tests_brep_full_round_sets, loop_given_in_part)
{
    // (usage 5) the stadium wall, a plane on each side: the sets, completed, go round a loop;
    // said at once before PR 7b (not handled then), now the refusal of a set given in part, the
    // faces to add named (PR 7b)
    Model<T> m;
    const auto w = stadium_wall(m);
    auto plane = [&](const std::vector<FaceId> &fs) {
        for (auto f : fs)
            if (dynamic_cast<const Plane<T> *>(m.face(f).surface.get()))
                return std::vector<FaceId>{f};
        return std::vector<FaceId>{};
    };
    const auto res = refused(m, Sets{w.solid, plane(w.f1), w.mid, plane(w.f2)}, "go on tangentially past the faces given");
    CHECK_EQ(res.error().reason, RefusalReason::PartialChain);
    CHECK_EQ(to_add(res.error().message, "faces1").size(), 3u);
    CHECK_EQ(to_add(res.error().message, "faces2").size(), 3u);
}

TEST(tests_brep_full_round_sets, reasons)
{
    // (usage 6) the refusal of a set given in part has the reason of a chain blended in part; a
    // contact running off its face keeps no reason (too large would mean a radius to reduce, PR 3)
    Model<T> m;
    const auto w = l_wall(m);
    const auto leg = faces_where(m, w.solid, [](const point<T, 3> &p) { return p[0] <= 1e-9 && p[1] <= 1e-9; });
    std::vector<FaceId> a;
    for (auto f : w.f1)
        if (std::ranges::contains(leg, f))
            a.push_back(f);
    const auto r1 = fillet_full_round(m, w.solid, a, w.mid, w.f2);
    REQUIRE_FALSE(r1.has_value());
    CHECK_EQ(r1.error().reason, RefusalReason::PartialChain);
    // (a rib lower than the radius: its flanks 0.3 high, its top 0.8 wide)
    Model<T> m2;
    const T y = 0.4;
    const auto s = extrude(m2, {line(m2, {0., -y, 0.}, {3., -y, 0.}), line(m2, {3., -y, 0.}, {3., y, 0.}), line(m2, {3., y, 0.}, {0., y, 0.}), line(m2, {0., y, 0.}, {0., -y, 0.})}, 0.3);
    const auto r2 = fillet_full_round(m2, s, faces_where(m2, s, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12; }),
                                      faces_where(m2, s, [](const point<T, 3> &p) { return std::abs(p[2] - 0.3) < 1e-12; }),
                                      faces_where(m2, s, [&](const point<T, 3> &p) { return std::abs(p[1] - y) < 1e-12; }));
    REQUIRE_FALSE(r2.has_value());
    MESSAGE(r2.error().message);
    CHECK_EQ(r2.error().reason, RefusalReason::Unspecified);
}

// ---- second code review of PR 7

namespace
{
    /// What a solid keeps of the tolerances promised: the largest sine between two faces nearly
    /// tangent along an edge (under 1e-2 at its middle: the joints of the fillets, the flanks),
    /// over 9 points; the largest gap between an end of an edge and its vertex.
    Kept kept(const Model<T> &m, SolidId r)
    {
        const blend_detail::SolidView<T> sv{m, r};
        Kept k;
        for (auto e : explore<EdgeId>(m, ShapeId{r}))
        {
            const auto &ed = m.edge(e);
            if (ed.degenerate || !ed.curve)
                continue;
            k.gap = std::max({k.gap, norm(ed.curve->value(ed.u1) - m.vertex(ed.v1).pnt), norm(ed.curve->value(ed.u2) - m.vertex(ed.v2).pnt)});
            const auto us = sv.users(e);
            if (us.size() != 2 || us[0] == us[1])
                continue;
            const auto pa = sv.pcurve(us[0], e), pb = sv.pcurve(us[1], e);
            if (!pa || !pb)
                continue;
            auto sine = [&](T u) {
                return norm(cross(sv.outward(us[0], *m.face(us[0]).surface, pa->value(u)), sv.outward(us[1], *m.face(us[1]).surface, pb->value(u))));
            };
            if (!(sine((ed.u1 + ed.u2) / 2.) < 1e-2))
                continue;
            for (int i = 0; i < 65; ++i)
                k.turn = std::max(k.turn, sine(ed.u1 + (ed.u2 - ed.u1) * (T(i) + 0.5) / 65.));
        }
        return k;
    }

    /// The advice of a refusal of breaks too near one another followed: tol lowered as it says.
    FilletOptions<T> lowered(const std::string &msg, FilletOptions<T> o = {})
    {
        const auto at = msg.find("lower tol under ");
        REQUIRE(at != std::string::npos);
        o.tol = std::stod(msg.substr(at + 16)) * 0.95;
        if (const auto ap = msg.find("approx_tol under "); ap != std::string::npos)
            o.approx_tol = std::stod(msg.substr(ap + 17)) * 0.95;
        return o;
    }

    /// The options of a piece at the scale k: tol and approx_tol with it.
    FilletOptions<T> scaled(T tol, T k)
    {
        FilletOptions<T> o;
        o.tol = tol;
        o.approx_tol = 1e-5 * k;
        return o;
    }

    /// The rib scaled by k, its sets after cuts: `kind` 0 the flanks cut at 1.5 and 1.5 + eps,
    /// 1 the top at 1.5 + eps and the first flank at 1.5, 2 the second flank at 1.5 and 1.5 + eps
    /// (a face of the set eps wide).
    Sets cut_rib(Model<T> &m, int kind, T eps, T k)
    {
        const T y = W / 2. * k, h = H * k, x = 1.5 * k;
        Sets r{extrude(m, {line(m, {0., -y, 0.}, {3. * k, -y, 0.}), line(m, {3. * k, -y, 0.}, {3. * k, y, 0.}), line(m, {3. * k, y, 0.}, {0., y, 0.}), line(m, {0., y, 0.}, {0., -y, 0.})}, h),
               {}, {}, {}};
        if (kind == 0)
            (void)cut(m, r.solid, {x, -y, 0.}, {x, -y, h}), (void)cut(m, r.solid, {x + eps, y, 0.}, {x + eps, y, h});
        else if (kind == 1)
            (void)cut(m, r.solid, {x + eps, -y, h}, {x + eps, y, h}), (void)cut(m, r.solid, {x, -y, 0.}, {x, -y, h});
        else
            (void)cut(m, r.solid, {x, y, 0.}, {x, y, h}),
                (void)cut(m, r.solid, point<T, 3>{x + eps + 0.1 * k, y, h / 2.}, std::vector<point<T, 3>>{{x + eps, y, 0.}, {x + eps, y, h}});
        r.mid = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - h) < 1e-12 * k; });
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + y) < 1e-12 * k; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - y) < 1e-12 * k; });
        return r;
    }

}

TEST(tests_brep_full_round_sets, blade_with_a_tangent_leading_edge)
{
    // (second review 1) the blade in patches, its sides meeting tangentially at the leading edge:
    // not a rounded end given in a set; built, as the blade uncut
    Model<T> m;
    const auto whole = blade(m, {}, true);
    const auto r0 = unwrap(fillet_full_round(m, whole.solid, whole.suction, whole.trailing, whole.pressure));
    const auto cut = blade(m, {0.5}, true);
    const auto r = fillet_full_round(m, cut.solid, cut.suction, cut.trailing, cut.pressure);
    if (!r)
        MESSAGE(r.error().message);
    REQUIRE(r.has_value());
    expect_valid(m, *r);
    CHECK_EQ(n_faces(m, *r), 11u);
    CHECK(std::abs((volume(m, cut.solid) - volume(m, *r)) - (volume(m, whole.solid) - volume(m, r0))) < 2e-8);
}

TEST(tests_brep_full_round_sets, breaks_near_one_another)
{
    // (second review 2 to 5) breaks of two sets eps apart along the guide, eps from 0.1 to 1000
    // tol, at tol 1e-6 and 1e-5, the rib at the scales 1e-3, 1 and 1e3 (tol with it): the second
    // flank (kind 0), the top on the guide (1), a face of the second flank eps wide (2). Built
    // within the tolerances, or refused saying what to do, done, built within them; the volume
    // of the closed form within 10 tol of the size
    std::map<std::string, int> outcome;
    for (T k : {1e-3, 1., 1e3})
        for (T tol : {1e-6, 1e-5})
            for (int kind : {0, 1, 2})
                for (T f : {0.1, 1., 10., 30., 50., 99.5, 150., 300., 1000.})
                {
                    INFO("scale " << k << ", tol " << tol << ", kind " << kind << ", eps " << f << " tol");
                    Model<T> m;
                    // (tol with the scale; the entities made at a hundredth of it)
                    const T t = tol * k;
                    fixture_tol = t / 100.;
                    const auto w = cut_rib(m, kind, f * t, k);
                    FilletOptions<T> o = scaled(t, k);
                    auto res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
                    std::string how = "built";
                    if (!res)
                    {
                        const auto &msg = res.error().message;
                        INFO(msg);
                        if (msg.find("lower tol under ") != std::string::npos)
                        {
                            o = lowered(msg, o);
                            how = "lowered";
                            res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
                        }
                        else
                        {
                            REQUIRE_NE(msg.find("unify_faces"), std::string::npos);
                            auto uses = m.shell(m.solid(w.solid).outer).faces;
                            (void)unify_faces(m, uses, t);
                            Sets u = w;
                            u.mid = faces_where(m, w.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - H * k) < 1e-12 * k; });
                            u.f1 = faces_where(m, w.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + W / 2. * k) < 1e-12 * k; });
                            u.f2 = faces_where(m, w.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - W / 2. * k) < 1e-12 * k; });
                            how = "unified";
                            res = fillet_full_round(m, u.solid, u.f1, u.mid, u.f2, o);
                        }
                        if (!res)
                            MESSAGE(res.error().message);
                        if (!res && res.error().message.find("lune") != std::string::npos)
                        {
                            ++outcome["lune"];
                            continue;
                        }
                    }
                    REQUIRE(res.has_value());
                    expect_valid(m, *res);
                    const auto kp = kept(m, *res);
                    CHECK(kp.turn <= o.angular_tol);
                    CHECK(kp.gap <= 3. * o.tol);
                    const T dv = 3. * W * H * k * k * k - volume(m, *res) - rib_closed_form * k * k * k;
                    CHECK(std::abs(dv) <= 10. * t * k * k);
                    ++outcome[how];
                    MESSAGE(std::format("k {:g} tol {:g} kind {} eps {:g} tol: {}, turn {:.2g}, vertex gap {:.2g} tol, dV {:.2g}", k, t, kind, f, how, kp.turn,
                                        kp.gap / o.tol, dv / (k * k * k)));
                }
    for (const auto &[how, n] : outcome)
        MESSAGE(how << ": " << n);
    fixture_tol = 1e-6;
}

TEST(tests_brep_full_round_sets, curved_breaks_near_one_another)
{
    // (second review 2) the L wall whose outer flank passes from the plane to the cylinder delta
    // before the inner one at both ends of the bend: a curved break; at tol 1e-6 and 1e-5 and the
    // scales 1e-3, 1, 1e3. Built with the fillets tangent within angular_tol and the vertices
    // within 10 tol, or refused saying what to do, done, built so; the volume against that of the
    // concentric wall
    std::map<std::string, int> outcome;
    for (T k : {1e-3, 1., 1e3})
        for (T tol : {1e-6, 1e-5})
            for (T f : {0.1, 1., 10., 30., 50., 99.5, 150., 300., 1000.})
            {
                INFO("scale " << k << ", tol " << tol << ", delta " << f << " tol");
                const T t = tol * k;
                fixture_tol = t / 100.;
                auto build = [&](Model<T> &m, FilletOptions<T> o, std::string &how) {
                    const auto w = l_wall_scaled(m, f * t, k);
                    auto res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
                    how = "built";
                    if (!res)
                    {
                        const auto first = res.error().message;
                        INFO(first);
                        o = lowered(first, o);
                        how = "lowered";
                        res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
                        if (!res)
                            MESSAGE(first << " | then: " << res.error().message);
                        // (a lune after the advice: refused, documented, `limits.md`)
                        if (!res && res.error().message.find("lune") != std::string::npos)
                        {
                            how = "lune";
                            return std::tuple{T(0), Kept{}, o.tol};
                        }
                    }
                    REQUIRE(res.has_value());
                    expect_valid(m, *res);
                    const auto kp = kept(m, *res);
                    CHECK(kp.turn <= o.angular_tol);
                    CHECK(kp.gap <= 3. * o.tol + o.approx_tol);
                    // (no face narrower than tol, fifth review 2)
                    for (auto f : explore<FaceId>(m, ShapeId{*res}))
                        CHECK_FALSE(full_round_detail::narrow_of(m, f, o.tol).has_value());
                    return std::tuple{volume(m, w.solid) - volume(m, *res), kp, o.tol};
                };
                Model<T> m;
                std::string how;
                const auto [dv, kp, used] = build(m, scaled(t, k), how);
                if (how == "lune")
                {
                    ++outcome[how];
                    MESSAGE(std::format("k {:g} tol {:g} delta {:g} tol: lune", k, t, f));
                    continue;
                }
                // (the volume between that of the concentric wall and less by 0.07 delta: the bend
                // narrower by up to 0.41 delta; the closed form of the concentric wall otherwise)
                const T r0 = W / 2. * k, concentric = r0 * r0 * across * (2. * L * k + (rho * k + W * k / 2.) * pi / 2.);
                const T off = (concentric - dv) / (k * k * k);
                CHECK(off >= -10. * t / k);
                CHECK(off <= 0.1 * f * t / k + 10. * t / k);
                ++outcome[how];
                MESSAGE(std::format("k {:g} tol {:g} delta {:g} tol: {}, turn {:.2g}, vertex gap {:.2g} tol, volume under the concentric wall by {:.2g}", k, t, f, how,
                                    kp.turn, kp.gap / used, off));
            }
    for (const auto &[how, n] : outcome)
        MESSAGE(how << ": " << n);
    fixture_tol = 1e-6;
}

TEST(tests_brep_full_round_sets, face_off_the_middle_curved)
{
    // (second review 7) the first flank cut by a curved bump whose face holds the contact without
    // reaching the middle: refused, naming the faces of the side, advising unify_faces; unified, built
    const T y = W / 2.;
    Model<T> m;
    auto r = rib(m);
    const points_vector<T, 3> p3{{1., -y, 0.}, {1.2, -y, 1.2}, {1.8, -y, 1.2}, {2., -y, 0.}};
    const auto c = std::make_shared<BSCurve<T, 3>>(p3, std::vector<T>{0., 0., 0., 0., 1., 1., 1., 1.}, 3);
    const auto f = face_near(m, r.solid, {0.3, -y, 0.3});
    const auto &srf = *m.face(f).surface;
    points_vector<T, 2> p2;
    for (const auto &p : p3)
    {
        const auto a = extrema_surf_pnt(srf, p, 1e-12, std::array<std::size_t, 2>{20, 20});
        p2.push_back({a[0], a[1]});
    }
    const auto e = unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c}, 0., 1., unwrap(make_vertex(m, p3.front())), unwrap(make_vertex(m, p3.back()))));
    (void)unwrap(split_face(m, f, std::vector<FaceCut<T>>{{e, std::make_shared<BSCurve<T, 2>>(p2, std::vector<T>{0., 0., 0., 0., 1., 1., 1., 1.}, 3)}}));
    collect(m, r);
    const auto bump = face_near(m, r.solid, {1.5, -y, 0.4});
    const auto res = refused(m, r, "unify_faces", tight());
    CHECK(std::ranges::contains(res.error().shapes, ShapeId{bump}));
    auto uses = m.shell(m.solid(r.solid).outer).faces;
    (void)unify_faces(m, uses, 1e-6);
    collect(m, r);
    expect_valid(m, unwrap(fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, tight())));
}

TEST(tests_brep_full_round_sets, blade_cut_near_its_tip)
{
    // (second review 8) the blade cut at v = 0.95 on its three faces: a contact runs off a patch;
    // the refusal says to merge the patches (unify_faces): merged, the blade uncut, built
    Model<T> m;
    const auto b = blade(m, {0.95});
    const auto r = fillet_full_round(m, b.solid, b.suction, b.trailing, b.pressure);
    if (r)
    {
        expect_valid(m, *r);
        const auto kp = kept(m, *r);
        CHECK(kp.turn <= FilletOptions<T>{}.angular_tol);
        CHECK(kp.gap <= 3. * FilletOptions<T>{}.tol + FilletOptions<T>{}.approx_tol);
        return;
    }
    MESSAGE(r.error().message);
    REQUIRE_NE(r.error().message.find("unify_faces"), std::string::npos);
    auto uses = m.shell(m.solid(b.solid).outer).faces;
    (void)unify_faces(m, uses, 1e-6);
    std::vector<FaceId> bs;
    for (auto f : explore<FaceId>(m, ShapeId{b.solid}))
        if (dynamic_cast<const BSSurface<T, 3> *>(m.face(f).surface.get()))
            bs.push_back(f);
    REQUIRE_EQ(bs.size(), 3u);
    // (the faces found again: suction, trailing edge, pressure, by their points)
    FaceId su, te, pr;
    for (auto f : bs)
    {
        const auto &s = *m.face(f).surface;
        const auto bd = s.bounds();
        const auto p = s.value((bd[0] + bd[1]) / 2., (bd[2] + bd[3]) / 2.);
        if (dynamic_cast<const BSSurface<T, 3> *>(&s)->degreeU() == 1)
            te = f;
        else if (p[1] > 0.)
            su = f;
        else
            pr = f;
    }
    const auto built = unwrap(fillet_full_round(m, b.solid, std::vector<FaceId>{su}, std::vector<FaceId>{te}, std::vector<FaceId>{pr}));
    expect_valid(m, built);
    const auto kp = kept(m, built);
    const FilletOptions<T> o;
    CHECK(kp.turn <= o.angular_tol);
    CHECK(kp.gap <= 3. * o.tol + o.approx_tol);
}

TEST(tests_brep_full_round_sets, input_entities_off_far_from_the_fillets)
{
    // (third review 1) the rib cut on both flanks, apart, an imported corner far from the fillets
    // 3e-6 off the ends of its edges (its tolerance 3e-5: valid): the check of the result is on
    // what the full round made only; built at the default options
    const T y = W / 2.;
    for (T off : {3e-7, 3e-6, 3e-5})
    {
        INFO("off " << off);
        Model<T> m;
        auto r = rib(m);
        (void)cut(m, r.solid, {1.5, -y, 0.}, {1.5, -y, H});
        (void)cut(m, r.solid, {2.0, y, 0.}, {2.0, y, H});
        collect(m, r);
        for (auto v : explore<VertexId>(m, ShapeId{r.solid}))
            if (norm(m.vertex(v).pnt - point<T, 3>{0., -y, 0.}) < 1e-9)
            {
                m.vertex(v).pnt = point<T, 3>{0., -y, off};
                m.vertex(v).tol = std::max(m.vertex(v).tol, 10. * off);
            }
        REQUIRE(check(m, ShapeId{r.solid}).ok());
        const auto res = fillet_full_round(m, r.solid, r.f1, r.mid, r.f2);
        if (!res)
            MESSAGE(res.error().message);
        REQUIRE(res.has_value());
        expect_valid(m, *res);
        CHECK(std::abs(rib_taken(m, *res) - rib_closed_form) < 1e-8);
    }
}

TEST(tests_brep_full_round_sets, check_refuses_what_it_should)
{
    // (third review 5) the L wall at tol 1e-5, its outer bend 10 tol off concentric: the breaks of
    // the flanks within 10 tol of one another taken as one place, the skins of the bend turn by
    // 7e-5 against the cylinders; only the check of the result refuses it (without it, built
    // off angular_tol). The advice followed once: built within the tolerances
    fixture_tol = 1e-7;
    Model<T> m;
    const auto w = l_wall_scaled(m, 10. * 1e-5, 1.);
    FilletOptions<T> o;
    o.tol = 1e-5;
    const auto first = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
    REQUIRE_FALSE(first.has_value());
    MESSAGE(first.error().message);
    CHECK_NE(first.error().message.find("meet off the tolerances"), std::string::npos);
    const auto lo = lowered(first.error().message, o);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, lo);
    if (!r)
        MESSAGE(r.error().message);
    // (the advice followed, a lune between the pieces: refused, an exception of `limits.md`)
    if (!r)
    {
        CHECK_NE(r.error().message.find("lune"), std::string::npos);
        fixture_tol = 1e-6;
        return;
    }
    expect_valid(m, *r);
    const auto kp = kept(m, *r);
    CHECK(kp.turn <= lo.angular_tol);
    CHECK(kp.gap <= 3. * lo.tol + lo.approx_tol);
    fixture_tol = 1e-6;
}

TEST(tests_brep_full_round_sets, breaks_within_tol_one_place)
{
    // (third review 3) the L wall whose outer bend is 1 tol off concentric, at tol 1e-5 and 1e-7:
    // breaks within tol of one another one place, built at once as before the second review
    for (T tol : {1e-5, 1e-7})
    {
        INFO("tol " << tol);
        fixture_tol = tol / 100.;
        Model<T> m;
        const auto w = l_wall_scaled(m, tol, 1.);
        FilletOptions<T> o;
        o.tol = tol;
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        if (!r)
            MESSAGE(r.error().message);
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        const auto kp = kept(m, *r);
        CHECK(kp.turn <= o.angular_tol);
        CHECK(kp.gap <= 3. * o.tol + o.approx_tol);
    }
    fixture_tol = 1e-6;
}

namespace
{
    SolidId fillet_instead(Model<T> &m, const Sets &w, T r, const FilletOptions<T> &o);
}

TEST(tests_brep_full_round_sets, scale_1e3_at_the_default_options)
{
    // (third review 2) the L wall at the scale 1e3, its bend 0.01, 1 and 10 off concentric, at the
    // default options (approx_tol 10 tol): built, as before the second review, the ends of the
    // edges within 2 tol + approx_tol where the fillets are skins; or refused with an advice that,
    // followed once, builds
    for (T delta : {0.01, 1., 10.})
    {
        INFO("delta " << delta);
        Model<T> m;
        const auto w = l_wall_scaled(m, delta, 1e3);
        FilletOptions<T> o;
        auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        // (a lune turned back: refused, the edges filleted instead, fourth review 1)
        if (!r && r.error().message.find("lune") != std::string::npos)
        {
            MESSAGE(r.error().message);
            expect_valid(m, fillet_instead(m, w, 0.45 * W * 1e3, o));
            continue;
        }
        if (!r)
        {
            MESSAGE(r.error().message);
            o = lowered(r.error().message, o);
            r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
            if (!r)
                MESSAGE(r.error().message);
        }
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        const auto kp = kept(m, *r);
        CHECK(kp.turn <= o.angular_tol);
        CHECK(kp.gap <= 3. * o.tol + o.approx_tol);
    }
}

TEST(tests_brep_full_round_sets, narrow_face_of_the_first_side)
{
    // (third review 7) the first flank alone cut at 1.5 and 1.5 + eps, the top whole: no break of
    // the middle there; built within the tolerances, or refused without speaking of the middle,
    // the advice followed once building
    const T y = W / 2.;
    for (T f : {0.1, 1., 10., 50., 99.5, 300.})
    {
        INFO("eps " << f << " tol");
        Model<T> m;
        auto r = rib(m);
        (void)cut(m, r.solid, {1.5, -y, 0.}, {1.5, -y, H});
        (void)cut(m, r.solid, point<T, 3>{1.6 + f * 1e-6, -y, H / 2.}, std::vector<point<T, 3>>{{1.5 + f * 1e-6, -y, 0.}, {1.5 + f * 1e-6, -y, H}});
        collect(m, r);
        FilletOptions<T> o;
        auto res = fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, o);
        if (!res)
        {
            const auto &msg = res.error().message;
            MESSAGE(msg);
            CHECK_EQ(msg.find("of the middle"), std::string::npos);
            if (msg.find("lower tol under ") != std::string::npos)
                o = lowered(msg, o);
            else
            {
                REQUIRE_NE(msg.find("unify_faces"), std::string::npos);
                auto uses = m.shell(m.solid(r.solid).outer).faces;
                (void)unify_faces(m, uses, 1e-6);
                collect(m, r);
            }
            res = fillet_full_round(m, r.solid, r.f1, r.mid, r.f2, o);
        }
        REQUIRE(res.has_value());
        expect_valid(m, *res);
        const auto kp = kept(m, *res);
        CHECK(kp.turn <= o.angular_tol);
        CHECK(kp.gap <= 3. * o.tol);
        CHECK(std::abs(rib_taken(m, *res) - rib_closed_form) < 1e-8);
    }
}

TEST(tests_brep_full_round_sets, kept_within_on_a_solid_made)
{
    // (third review 4 to 6) the check on a solid made: the oblique top, its two fillets merged on
    // one cylinder; that face tilted by 1e-4 about the vertical: its edges with the flanks turn by
    // as much, seen; a vertex of it moved by 1e-4: seen; a vertex not a number: seen (a NaN is no
    // pass); a vertex far from it moved: not counted
    Model<T> m;
    const auto w = oblique_rib(m);
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    std::set<FaceId> fresh;
    for (auto f : explore<FaceId>(m, ShapeId{r}))
        if (dynamic_cast<const CylindricalSurface<T> *>(m.face(f).surface.get()))
            fresh.insert(f);
    REQUIRE_EQ(fresh.size(), 1u);
    const auto f = *fresh.begin();
    const auto k0 = full_round_detail::kept_within(m, r, fresh, 1e-7);
    MESSAGE("as made: turn " << k0.turn << ", off " << k0.off);
    CHECK(k0.turn <= 1e-10);
    CHECK(k0.off <= 1e-7);
    // (a corner of the base, far from the fillet, moved: not counted)
    for (auto v : explore<VertexId>(m, ShapeId{r}))
        if (m.vertex(v).pnt[2] == 0.)
        {
            m.vertex(v).pnt[2] += 1e-3;
            break;
        }
    CHECK(full_round_detail::kept_within(m, r, fresh, 1e-7).off <= 1e-7);
    // (the fillet tilted by 1e-4 about the vertical through its middle)
    const auto keep = m.face(f).surface;
    const T a = 1e-4, c = std::cos(a), s = std::sin(a);
    m.face(f).surface = std::dynamic_pointer_cast<ElementarySurface<T>>(keep)->moved([&](const point<T, 3> &p) {
        const T x = p[0] - 1.5, y = p[1];
        return point<T, 3>{1.5 + c * x - s * y, s * x + c * y, p[2]};
    });
    const auto k1 = full_round_detail::kept_within(m, r, fresh, 1e-7);
    MESSAGE("tilted: turn " << k1.turn);
    CHECK(k1.turn >= 0.5e-4);
    m.face(f).surface = keep;
    // (a vertex of the fillet moved by 1e-4, then not a number)
    VertexId v = m.edge(m.wire(m.face(f).wires.front()).coedges.front().edge).v1;
    const auto p0 = m.vertex(v).pnt;
    m.vertex(v).pnt[2] += 1e-4;
    CHECK(full_round_detail::kept_within(m, r, fresh, 1e-7).off >= 0.9e-4);
    m.vertex(v).pnt[2] = std::numeric_limits<T>::quiet_NaN();
    const auto k2 = full_round_detail::kept_within(m, r, fresh, 1e-7);
    MESSAGE("vertex not a number: turn " << k2.turn << ", off " << k2.off);
    CHECK_FALSE(k2.off <= 1.);
    m.vertex(v).pnt = p0;
    // (each coordinate not a number in turn, on each vertex of the fillet: whatever edge reaches
    // it first, seen; then an infinity)
    std::set<VertexId> ends;
    for (auto w : m.face(f).wires)
        for (const auto &ce : m.wire(w).coedges)
            ends.insert(m.edge(ce.edge).v1), ends.insert(m.edge(ce.edge).v2);
    REQUIRE_GE(ends.size(), 2u);
    for (auto u : ends)
        for (const T bad : {std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::infinity()})
            for (std::size_t i = 0; i < 3; ++i)
            {
                const auto q0 = m.vertex(u).pnt;
                m.vertex(u).pnt[i] = bad;
                const auto k3 = full_round_detail::kept_within(m, r, fresh, 1e-7);
                if (k3.off <= 1.)
                    MESSAGE("vertex " << u.index << " coordinate " << i << " = " << bad << ": turn " << k3.turn << ", off " << k3.off);
                CHECK_FALSE(k3.off <= 1.);
                m.vertex(u).pnt = q0;
            }
    CHECK(full_round_detail::kept_within(m, r, fresh, 1e-7).off <= 1e-7);
}

TEST(tests_brep_full_round_sets, tangent_blade_cut_at_0_7)
{
    // (third review 8) the blade with a tangent leading edge cut at v = 0.7 on its three faces: no
    // ball found at a station near the cut (as before PR 7's reviews; the blade without a tangent
    // leading edge cut there is built); refused saying so, the model unchanged. The patches merged
    // (unify_faces), the blade whole: built
    Model<T> m;
    const auto b = blade(m, {0.7}, true);
    const auto before = census(m);
    const auto r = fillet_full_round(m, b.solid, b.suction, b.trailing, b.pressure);
    if (r)
    {
        expect_valid(m, *r);
        return;
    }
    MESSAGE(r.error().message);
    CHECK_NE(r.error().message.find("no ball touches the three faces"), std::string::npos);
    CHECK_EQ(census(m), before);
    CHECK_NE(r.error().message.find("unify_faces"), std::string::npos);
    auto uses = m.shell(m.solid(b.solid).outer).faces;
    (void)unify_faces(m, uses, 1e-6);
    std::vector<FaceId> bs;
    for (auto f : explore<FaceId>(m, ShapeId{b.solid}))
        if (dynamic_cast<const BSSurface<T, 3> *>(m.face(f).surface.get()))
            bs.push_back(f);
    MESSAGE("after unify_faces: " << bs.size() << " B-spline faces");
    REQUIRE_EQ(bs.size(), 3u);
    FaceId su, te, pr;
    for (auto f : bs)
    {
        const auto &s = *m.face(f).surface;
        const auto bd = s.bounds();
        const auto p = s.value((bd[0] + bd[1]) / 2., (bd[2] + bd[3]) / 2.);
        if (dynamic_cast<const BSSurface<T, 3> *>(&s)->degreeU() == 1)
            te = f;
        else if (p[1] > 0.)
            su = f;
        else
            pr = f;
    }
    const auto built = fillet_full_round(m, b.solid, std::vector<FaceId>{su}, std::vector<FaceId>{te}, std::vector<FaceId>{pr});
    if (!built)
        MESSAGE(built.error().message);
    REQUIRE(built.has_value());
    expect_valid(m, *built);
}

namespace
{
    /// The L wall of `l_wall` scaled by k, its outer bend delta (scaled already) off concentric, its
    /// far end rounded or not.
    Sets l_wall_rk(Model<T> &m, T delta, T k, bool rounded)
    {
        const T Lk = L * k, rk = rho * k, Wk = W * k, Hk = H * k, R = rk + Wk + delta;
        const std::array<point<T, 3>, 4> in{{{-Lk, 0., 0.}, {0., 0., 0.}, {rk, rk, 0.}, {rk, rk + Lk, 0.}}};
        const std::array<point<T, 3>, 4> out{{{-Lk, -Wk, 0.}, {-delta, -Wk, 0.}, {rk + Wk, rk + delta, 0.}, {rk + Wk, rk + Lk, 0.}}};
        std::vector<EdgeId> e{line(m, in[0], in[1]), arc(m, {0., rk, 0.}, rk, -pi / 2., 0.), line(m, in[2], in[3]),
                              rounded ? arc(m, {rk + Wk / 2., rk + Lk, 0.}, Wk / 2., 0., pi) : line(m, in[3], out[3]), line(m, out[3], out[2]),
                              arc(m, {-delta, rk + delta, 0.}, R, 0., pi / 2., {0., 0., -1.}), line(m, out[1], out[0]), line(m, out[0], in[0])};
        Sets r{extrude(m, e, Hk), {}, {}, {}};
        auto on = [&](const std::array<point<T, 3>, 4> &cloud) {
            auto fs = faces_where(m, r.solid, [&](const point<T, 3> &p) {
                return std::ranges::any_of(cloud, [&](const point<T, 3> &q) { return std::hypot(p[0] - q[0], p[1] - q[1]) < 1e-9 * k; });
            });
            std::erase_if(fs, [&](FaceId f) { return n_heights(m, f) != 2; });
            return fs;
        };
        r.f1 = on(in);
        r.f2 = on(out);
        if (rounded)
        {
            const auto end = face_near(m, r.solid, {rk + Wk / 2., rk + Lk + Wk / 2., Hk / 2.});
            std::erase(r.f1, end);
            std::erase(r.f2, end);
        }
        r.mid = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - Hk) < 1e-12 * k; });
        return r;
    }

    /// The faces of r bounded by two edges within `within` of each other (a lens: no area), and
    /// the spheres.
    std::pair<std::size_t, std::size_t> lenses_and_spheres(const Model<T> &m, SolidId r, T within)
    {
        std::size_t lenses = 0, spheres = 0;
        for (auto f : explore<FaceId>(m, ShapeId{r}))
        {
            spheres += dynamic_cast<const SphericalSurface<T> *>(m.face(f).surface.get()) != nullptr;
            lenses += full_round_detail::narrow_of(m, f, within).has_value();
        }
        return {lenses, spheres};
    }
}

namespace
{
    /// The edges of the middle of w (with the sides and the ends), filleted at r as the refusal of a lune says.
    SolidId fillet_instead(Model<T> &m, const Sets &w, T r, const FilletOptions<T> &o)
    {
        const blend_detail::SolidView<T> sv{m, w.solid};
        const std::set<FaceId> mid(w.mid.begin(), w.mid.end());
        std::vector<EdgeId> edges;
        for (auto e : explore<EdgeId>(m, ShapeId{w.solid}))
            if (const auto us = sv.users(e); us.size() == 2 && mid.contains(us[0]) != mid.contains(us[1]))
                edges.push_back(e);
        return unwrap(fillet(m, w.solid, edges, r, o));
    }

    /// A full round refused for a lune turned back (fourth review 1): the faces given unchanged,
    /// the message saying to fillet the edges instead; done, valid, no face of no area.
    void lune_refused(Model<T> &m, const Sets &w, const FilletOptions<T> &o, T width)
    {
        const auto before = census(m);
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        // (fifth review 2: a lune narrower than tol whose neighbours join is dropped; built then,
        // with no face narrower than tol, G1)
        if (r)
        {
            expect_valid(m, *r);
            std::size_t narrow = 0;
            for (auto f : explore<FaceId>(m, ShapeId{*r}))
                narrow += full_round_detail::narrow_of(m, f, o.tol).has_value();
            CHECK_EQ(narrow, 0u);
            const auto kp = kept(m, *r);
            CHECK(kp.turn <= o.angular_tol);
            CHECK(kp.gap <= 3. * o.tol + o.approx_tol);
            MESSAGE("built, the lune dropped: " << n_faces(m, *r) << " faces, turn " << kp.turn);
            return;
        }
        MESSAGE(r.error().message);
        CHECK_NE(r.error().message.find("lune"), std::string::npos);
        CHECK_NE(r.error().message.find("fillet the edges of the middle"), std::string::npos);
        CHECK_EQ(census(m), before);
        const auto f = fillet_instead(m, w, 0.45 * width, o);
        expect_valid(m, f);
        CHECK_EQ(lenses_and_spheres(m, f, 1e-3 * width).first, 0u);
    }
}

TEST(tests_brep_full_round_sets, no_face_without_area)
{
    // (fourth review 1) the L wall whose outer bend is 0.1 off concentric, at tol 1e-7: the blends
    // of stage 4 put a lune of the ball between a cylinder and a skin whose sections differ by more
    // than 10 tol + approx_tol, turned back (a face of no area, its normal against its
    // neighbours'; dce1e51 returned it). Refused, the model unchanged; the edges filleted instead,
    // as the message says: built. At tol 1e-6 the sections join: 14 faces, no sphere, G1
    Model<T> m;
    const auto w = l_wall(m, 0.1);
    FilletOptions<T> o;
    o.tol = 1e-7;
    lune_refused(m, w, o, W);
    Model<T> m6;
    const auto w6 = l_wall(m6, 0.1);
    const auto r6 = unwrap(fillet_full_round(m6, w6.solid, w6.f1, w6.mid, w6.f2));
    CHECK_EQ(n_faces(m6, r6), 14u);
    const auto [lenses, spheres] = lenses_and_spheres(m6, r6, 1e-3);
    CHECK_EQ(lenses, 0u);
    CHECK_EQ(spheres, 0u);
    const auto kp = kept(m6, r6);
    CHECK(kp.turn <= FilletOptions<T>{}.angular_tol);
}

TEST(tests_brep_full_round_sets, no_face_without_area_rounded_scaled)
{
    // (fourth review 1) the L wall with a rounded end at the scale 1e3, its bend 100 off
    // concentric, at the default options: the same lune; refused, the edges filleted instead: built
    fixture_tol = 1e-6;
    Model<T> m;
    const auto w = l_wall_rk(m, 100., 1e3, true);
    lune_refused(m, w, FilletOptions<T>{}, W * 1e3);
}

TEST(tests_brep_full_round_sets, fold_refused)
{
    // (fourth review 1) a fold on a solid made: the merged fillet of the oblique top turned by pi
    // about the vertical through the middle of an edge it shares with a flank (the normals of
    // the two faces opposed along it): seen by kept_within as a turn of 1, whatever the middle
    Model<T> m;
    const auto w = oblique_rib(m);
    const auto r = unwrap(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, tight()));
    std::set<FaceId> fresh;
    for (auto f : explore<FaceId>(m, ShapeId{r}))
        if (dynamic_cast<const CylindricalSurface<T> *>(m.face(f).surface.get()))
            fresh.insert(f);
    REQUIRE_EQ(fresh.size(), 1u);
    const auto f = *fresh.begin();
    CHECK(full_round_detail::kept_within(m, r, fresh, 1e-7).turn <= 1e-10);
    // (the face reversed: its normal opposed everywhere, the edges with the flanks folds)
    for (auto &fu : m.shell(m.solid(r).outer).faces)
        if (fu.face == f)
            fu.orient = fu.orient == Orientation::Forward ? Orientation::Reversed : Orientation::Forward;
    const auto k = full_round_detail::kept_within(m, r, fresh, 1e-7);
    MESSAGE("folded: turn " << k.turn);
    CHECK(k.turn >= 1.);
}

TEST(tests_brep_full_round_sets, advice_lowering_tol_builds)
{
    // (fifth review 1) the rib, its flanks cut 2 tol apart at tol 1e-7: refused, saying to lower
    // tol (not to move the breaks: lowering tol builds); done once: built within the tolerances
    const T tol = 1e-7;
    fixture_tol = tol / 100.;
    FilletOptions<T> o;
    o.tol = tol;
    Model<T> m;
    const auto w = cut_rib(m, 0, 2. * tol, 1.);
    const auto first = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
    REQUIRE_FALSE(first.has_value());
    MESSAGE(first.error().message);
    CHECK_EQ(first.error().message.find("apart at least"), std::string::npos);
    o = lowered(first.error().message, o);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
    if (!r)
        MESSAGE(r.error().message);
    REQUIRE(r.has_value());
    expect_valid(m, *r);
    const auto kp = kept(m, *r);
    CHECK(kp.turn <= o.angular_tol);
    CHECK(kp.gap <= 3. * o.tol);
    CHECK(std::abs(rib_taken(m, *r) - rib_closed_form) < 1e-8);
    fixture_tol = 1e-6;
}

namespace
{
    /// The solid r of m meshed, and written to STEP and read back as a solid of as many faces,
    /// valid, of the same volume (sixth review 2: a solid holding a lune a little wider than tol
    /// passed `check` but neither).
    void meshed_and_read_back(const Model<T> &m, SolidId r)
    {
        const auto ms = mesh(m, ShapeId{r});
        if (!ms)
            MESSAGE(ms.error().message);
        CHECK(ms.has_value());
        const std::array<ShapeId, 1> sh{ShapeId{r}};
        const auto st = step::write_step(m, sh);
        REQUIRE(st.has_value());
        Model<T> m2;
        const auto rd = step::read_step(m2, st->first);
        REQUIRE(rd.has_value());
        std::size_t solids = 0, faces = 0;
        T vol = 0.;
        for (auto so : explore<SolidId>(m2, rd->root))
        {
            ++solids, faces += n_faces(m2, so), vol += volume(m2, so);
            CHECK(check(m2, ShapeId{so}).ok());
        }
        CHECK_EQ(solids, 1u);
        CHECK_EQ(faces, n_faces(m, r));
        CHECK(std::abs(vol - volume(m, r)) <= 1e-6 * std::abs(volume(m, r)));
    }
}

TEST(tests_brep_full_round_sets, no_lune_narrower_than_tol)
{
    // (fifth and sixth reviews) the L wall whose outer bend is off concentric, at tol 1e-7, 1e-8
    // and 3e-8: the blends put lunes of their ball between pieces, up to a few tol wide (a solid
    // holding one passed `check` but was neither meshed nor read back from STEP; 1108561 refused
    // those at tol 3e-8, its polyline too coarse). Built, the lunes dropped: no face made narrower
    // than lune_width tol, G1, meshed and read back from STEP
    struct Case
    {
        T tol, delta;
    };
    for (const auto c : {Case{1e-7, 0.01}, Case{1e-7, 0.1}, Case{1e-7, 7e-7}, Case{1e-7, 1e-6}, Case{1e-8, 3e-8}, Case{3e-8, 9e-8}, Case{3e-8, 3e-6}})
    {
        INFO("tol " << c.tol << ", delta " << c.delta);
        fixture_tol = c.tol / 100.;
        Model<T> m;
        const auto w = l_wall_scaled(m, c.delta, 1.);
        FilletOptions<T> o;
        o.tol = c.tol;
        auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        if (!r)
        {
            MESSAGE(r.error().message);
            o = lowered(r.error().message, o);
            r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
            if (!r)
                MESSAGE(r.error().message);
        }
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        std::size_t lunes = 0;
        for (auto f : explore<FaceId>(m, ShapeId{*r}))
            lunes += full_round_detail::lune_of(m, f, o.tol).has_value();
        CHECK_EQ(lunes, 0u);
        const auto kp = kept(m, *r);
        CHECK(kp.turn <= o.angular_tol);
        CHECK(kp.gap <= 3. * o.tol + o.approx_tol);
        meshed_and_read_back(m, *r);
    }
    fixture_tol = 1e-6;
}

TEST(tests_brep_full_round_sets, rounded_end_given_in_part)
{
    // the L wall at a rounded end, a plane of each flank given (its first leg): the sides go on
    // up to the rounded end. fillet_full_round refuses them as given in part (PartialChain), the
    // faces to add named (it said "a rounded end of several faces: unify_faces", then "give every
    // face of each side up to the end", code reviews of PR 7b); full_round_sets completes them to
    // the sets given by hand (it gave 1/1/1: the tangent chain of a side went round the rounded
    // end to the other side, second code review of PR 7b), built as they are, the same solid
    const auto build = [](bool completed) {
        Model<T> m;
        const auto w = l_wall(m, 0., true);
        const auto leg = faces_where(m, w.solid, [](const point<T, 3> &p) { return p[0] <= 1e-9 && p[1] <= 1e-9; });
        auto first = [&](const std::vector<FaceId> &fs) {
            std::vector<FaceId> r;
            for (auto f : fs)
                if (std::ranges::contains(leg, f))
                    r.push_back(f);
            return r;
        };
        const Sets part{w.solid, first(w.f1), w.mid, first(w.f2)};
        REQUIRE_EQ(part.f1.size(), 1u);
        REQUIRE_EQ(part.f2.size(), 1u);
        if (!completed)
        {
            const auto before = census(m);
            const auto res = fillet_full_round(m, part.solid, part.f1, part.mid, part.f2);
            REQUIRE_FALSE(res.has_value());
            MESSAGE(res.error().message);
            CHECK_EQ(res.error().reason, RefusalReason::PartialChain);
            CHECK_EQ(to_add(res.error().message, "faces1").size(), w.f1.size() - 1);
            CHECK_EQ(to_add(res.error().message, "faces2").size(), w.f2.size() - 1);
            CHECK_EQ(res.error().message.find("unify_faces"), std::string::npos);
            CHECK_EQ(census(m), before);
            const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2);
            REQUIRE(r.has_value());
            expect_valid(m, *r);
            return std::pair{n_faces(m, *r), volume(m, *r)};
        }
        const auto sets = full_round_sets(m, part.solid, part.f1, part.mid, part.f2);
        REQUIRE(sets.has_value());
        const auto &[f1, mid, f2] = *sets;
        CHECK_EQ(std::set<FaceId>(f1.begin(), f1.end()), std::set<FaceId>(w.f1.begin(), w.f1.end()));
        CHECK_EQ(std::set<FaceId>(mid.begin(), mid.end()), std::set<FaceId>(w.mid.begin(), w.mid.end()));
        CHECK_EQ(std::set<FaceId>(f2.begin(), f2.end()), std::set<FaceId>(w.f2.begin(), w.f2.end()));
        const auto r = fillet_full_round(m, w.solid, f1, mid, f2);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        return std::pair{n_faces(m, *r), volume(m, *r)};
    };
    const auto by_hand = build(false), completed = build(true);
    CHECK_EQ(completed.first, by_hand.first);
    CHECK_LT(std::abs(completed.second - by_hand.second), 1e-12 * by_hand.second);
}

TEST(tests_brep_full_round_sets, straight_rib_rounded_ends_flanks_in_part)
{
    // a straight rib with rounded ends (the prism of a slot, 3 long, 0.8 wide, 1 high, scaled by
    // k), each flank in 2 or 3 coplanar faces, the first of each given: refused as given in part
    // (PartialChain), the faces to add named (it said "a rounded end of several faces: unify
    // them first", the rounded ends being one face each: unify_faces merged the pieces of the
    // flanks, second code review of PR 7b); full_round_sets completes the flanks up to the
    // rounded ends (it gave 1/1/1), built as they are, the volume of the flanks given whole
    for (T k : {1., 100., 1000.})
        for (int n : {2, 3})
        {
            INFO("scale " << k << ", flanks in " << n);
            fixture_tol = 1e-8 * k;
            const T Lk = 3. * k, h = 0.4 * k, Hk = 1. * k;
            auto make = [&](Model<T> &m) {
                std::vector<EdgeId> e;
                for (int i = 0; i < n; ++i)
                    e.push_back(line(m, {Lk * i / n, -h, 0.}, {Lk * (i + 1) / n, -h, 0.}));
                e.push_back(arc(m, {Lk, 0., 0.}, h, -pi / 2., pi / 2.));
                for (int i = n; i > 0; --i)
                    e.push_back(line(m, {Lk * i / n, h, 0.}, {Lk * (i - 1) / n, h, 0.}));
                e.push_back(arc(m, {0., 0., 0.}, h, pi / 2., 3. * pi / 2.));
                Sets r{extrude(m, e, Hk), {}, {}, {}};
                r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + h) < 1e-9 * k; });
                r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - h) < 1e-9 * k; });
                r.mid = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - Hk) < 1e-9 * k; });
                return r;
            };
            FilletOptions<T> o;
            o.tol = 1e-6 * k;
            o.approx_tol = 1e-5 * k;
            Model<T> m0;
            const auto w0 = make(m0);
            REQUIRE_EQ(w0.f1.size(), std::size_t(n));
            REQUIRE_EQ(w0.f2.size(), std::size_t(n));
            REQUIRE_EQ(w0.mid.size(), 1u);
            const auto whole = fillet_full_round(m0, w0.solid, w0.f1, w0.mid, w0.f2, o);
            INFO((whole ? std::string("whole: built") : whole.error().message));
            REQUIRE(whole.has_value());
            Model<T> m;
            const auto w = make(m);
            const std::vector<FaceId> f1{w.f1.front()}, f2{w.f2.front()};
            const auto before = census(m);
            const auto res = fillet_full_round(m, w.solid, f1, w.mid, f2, o);
            REQUIRE_FALSE(res.has_value());
            MESSAGE(res.error().message);
            CHECK_EQ(res.error().reason, RefusalReason::PartialChain);
            CHECK_EQ(res.error().message.find("rounded end of several faces"), std::string::npos);
            CHECK_EQ(to_add(res.error().message, "faces1").size(), std::size_t(n - 1));
            CHECK_EQ(to_add(res.error().message, "faces2").size(), std::size_t(n - 1));
            CHECK_EQ(census(m), before);
            const auto sets = full_round_sets(m, w.solid, f1, w.mid, f2, o);
            REQUIRE(sets.has_value());
            CHECK_EQ((*sets)[0].size(), std::size_t(n));
            CHECK_EQ((*sets)[1].size(), 1u);
            CHECK_EQ((*sets)[2].size(), std::size_t(n));
            const auto r = fillet_full_round(m, w.solid, (*sets)[0], (*sets)[1], (*sets)[2], o);
            INFO((r ? std::string("built") : r.error().message));
            REQUIRE(r.has_value());
            expect_valid(m, *r);
            CHECK_LT(std::abs(volume(m, *r) - volume(m0, *whole)), 1e-12 * volume(m0, *whole));
        }
    fixture_tol = 1e-6;
}

TEST(tests_brep_full_round_sets, sets_checked_before_completed)
{
    // full_round_sets refuses at once (InvalidId) the sets that fillet_full_round would refuse
    // for what they are: a face in two sets, a side with no edge with the middle, both sides on
    // one flank (code review of PR 7b); fillet_full_round refuses the last the same way (it said
    // "a middle face with holes: split it"); the model unchanged
    Model<T> m;
    const auto w = l_wall(m);
    const auto bottom = faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[2]) < 1e-12; });
    REQUIRE_EQ(bottom.size(), 1u);
    // (two faces of the inner flank next to each other: the leg and the bend)
    std::vector<FaceId> f1{w.f1[0]}, f2;
    for (auto g : w.f1)
        if (g != w.f1[0] && std::ranges::any_of(explore<EdgeId>(m, ShapeId{g}), [&](EdgeId e) { return std::ranges::contains(explore<EdgeId>(m, ShapeId{w.f1[0]}), e); }))
            f2 = {g};
    REQUIRE_EQ(f2.size(), 1u);
    const auto before = census(m);
    struct Case
    {
        std::string what, why;
        std::vector<FaceId> f1, mid, f2;
    };
    for (const auto &c : {Case{"the bottom as faces1", "no face of faces1 has an edge with the middle", bottom, w.mid, {w.f2[0]}},
                          Case{"the top as faces1 and the middle", "a face given in faces1 and in middle", w.mid, w.mid, {w.f2[0]}},
                          Case{"the outer flank in faces1 and faces2", "a face given in faces1 and in faces2", {w.f2[0]}, w.mid, {w.f2[0]}},
                          Case{"two faces of the inner flank", "they are on one side", f1, w.mid, f2}})
    {
        INFO(c.what);
        const auto sets = full_round_sets(m, w.solid, c.f1, c.mid, c.f2);
        REQUIRE_FALSE(sets.has_value());
        MESSAGE(sets.error().message);
        CHECK_EQ(sets.error().code, BuildErrc::InvalidId);
        CHECK_NE(sets.error().message.find(c.why), std::string::npos);
        CHECK_EQ(census(m), before);
    }
    const auto r = fillet_full_round(m, w.solid, f1, w.mid, f2);
    REQUIRE_FALSE(r.has_value());
    MESSAGE(r.error().message);
    CHECK_EQ(r.error().code, BuildErrc::InvalidId);
    CHECK_NE(r.error().message.find("they are on one side"), std::string::npos);
    CHECK_EQ(census(m), before);
}
