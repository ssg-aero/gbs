// Full round fillets ending on several faces (stage 8, PR 7c,
// docs/sources/design/brep8_pr07c_full_round_end_faces.md): a rounded end in several faces (the
// circle of the last ball cut where they meet), a free end cut by several faces in turn, and the
// blends of edges whose contact ends on a vertex of the solid given.
#include <doctest_gtest.hpp>
#include <gbs-brep/blend.h>
#include <gbs-brep/boolean.h>
#include <gbs-brep/full_round.h>
#include <gbs-brep/mesh.h>
#include <gbs-brep/sew.h>
#include <gbs-brep/split.h>
#include <gbs-brep/sweep.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>

#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <numbers>
#include <set>
#include <string>
#include <vector>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    const point<T, 3> X{1., 0., 0.}, Z{0., 0., 1.};

    // the rib: half width h, height H, its flanks L long
    constexpr T h = 0.4, L = 3., H = 1.;

    T volume(const Model<T> &m, SolidId s)
    {
        return signed_volume(m, m.solid(s).outer, 512);
    }

    std::array<std::size_t, 3> census(const Model<T> &m)
    {
        return {m.template ids<VertexId>().size(), m.template ids<EdgeId>().size(), m.template ids<FaceId>().size()};
    }

    template <typename F>
    std::vector<FaceId> faces_where(const Model<T> &m, SolidId s, F &&keep)
    {
        std::vector<FaceId> r;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            if (std::ranges::all_of(explore<VertexId>(m, ShapeId{f}), [&](VertexId v) { return keep(m.vertex(v).pnt); }))
                r.push_back(f);
        return r;
    }

    template <typename S>
    std::size_t n_on(const Model<T> &m, SolidId s)
    {
        std::size_t n = 0;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            n += dynamic_cast<const S *>(m.face(f).surface.get()) ? 1 : 0;
        return n;
    }

    /// Valid, meshed closed, written to STEP and read back with as many faces and the same volume.
    void expect_whole(const Model<T> &m, SolidId r, T k)
    {
        const auto report = check(m, ShapeId{r});
        for (const auto &e : report.entries)
            MESSAGE(to_string(e.issue) << " " << e.detail);
        REQUIRE(report.ok());
        const auto msh = mesh(m, ShapeId{r});
        REQUIRE(msh.has_value());
        CHECK_EQ(open_sides(*msh), 0u);
        const std::array<ShapeId, 1> sh{ShapeId{r}};
        step::StepWriteOptions so;
        so.approx_tol = 1e-5 * k;
        so.knot_tol = 1e-6 * k;
        const auto st = step::write_step(m, sh, so);
        REQUIRE(st.has_value());
        Model<T> m2;
        const auto rd = step::read_step(m2, st->first);
        REQUIRE(rd.has_value());
        const auto solids = explore<SolidId>(m2, rd->root);
        REQUIRE_EQ(solids.size(), 1u);
        CHECK_EQ(explore<FaceId>(m2, ShapeId{solids.front()}).size(), explore<FaceId>(m, ShapeId{r}).size());
        // (at the scale 1e-3, 1.5e-5 off for the sphere of a rounded end of one face, as before this PR)
        CHECK_LT(std::abs(volume(m2, solids.front()) / volume(m, r) - 1.), k < 1. ? 2e-5 : 1e-6);
    }

    /// Valid and meshed closed (a solid whose faces have an inside: check alone does not see a face without one).
    void expect_closed(const Model<T> &m, SolidId r)
    {
        REQUIRE(check(m, ShapeId{r}).ok());
        const auto msh = mesh(m, ShapeId{r});
        INFO((msh ? std::string("meshed") : msh.error().message));
        REQUIRE(msh.has_value());
        CHECK_EQ(open_sides(*msh), 0u);
    }

    /// Built and meshed closed, or refused as not generic with the model as it was: never a solid without inside (review of 770735f).
    template <typename R>
    void built_whole_or_clean(const Model<T> &m, const R &r, const std::array<std::size_t, 3> &before)
    {
        if (r)
            expect_closed(m, *r);
        else
        {
            INFO(r.error().message);
            CHECK_EQ(r.error().code, BuildErrc::NonGeneric);
            CHECK_EQ(census(m), before);
        }
    }

    EdgeId line(Model<T> &m, const point<T, 3> &a, const point<T, 3> &b, T k)
    {
        return unwrap(make_edge(m, a * k, b * k, 1e-9 * k));
    }

    EdgeId arc(Model<T> &m, const point<T, 3> &c, T r, T a1, T a2, T k)
    {
        return unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r * k, r * k, ax2<T, 3>{{c * k, Z, X}}, a1, a2)}, 1e-9 * k));
    }

    /// The solid of the outline in the plane through the origin of normal n (first direction X), moved along d.
    SolidId prism(Model<T> &m, const std::vector<EdgeId> &outline, const point<T, 3> &n, const point<T, 3> &d, T k)
    {
        MakeFaceOptions<T> mo;
        mo.tol = 1e-9 * k;
        SweepOptions<T> so;
        so.tol = 1e-9 * k;
        const T b = 20. * k;
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, n, X}}, std::array<T, 4>{-b, b, -b, b}),
                                        unwrap(make_wire(m, outline, 1e-9 * k)), std::vector<WireId>{}, mo));
        return explore<SolidId>(m, unwrap(make_prism(m, f, d * k, so)).shape).front();
    }

    struct Sets
    {
        SolidId solid;
        std::vector<FaceId> f1, mid, f2;
    };

    using Outline = std::function<std::vector<EdgeId>(Model<T> &, T)>;

    /// The rib at the scale k: its end at x = L the edges `end` from (L, -h) to (L, h), its flanks in n faces; `both`: the same end at x = 0.
    Sets rib(Model<T> &m, const std::function<std::vector<EdgeId>(Model<T> &, T, bool)> &end, T k, int n = 1, bool both = false)
    {
        std::vector<EdgeId> e;
        for (int i = 0; i < n; ++i)
            e.push_back(line(m, {L * i / n, -h, 0.}, {L * (i + 1) / n, -h, 0.}, k));
        for (auto x : end(m, k, true))
            e.push_back(x);
        for (int i = n; i > 0; --i)
            e.push_back(line(m, {L * i / n, h, 0.}, {L * (i - 1) / n, h, 0.}, k));
        if (both)
            for (auto x : end(m, k, false))
                e.push_back(x);
        else
            e.push_back(line(m, {0., h, 0.}, {0., -h, 0.}, k));
        Sets r{prism(m, e, Z, {0., 0., H}, k), {}, {}, {}};
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] + h * k) < 1e-13 * k; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[1] - h * k) < 1e-13 * k; });
        r.mid = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - H * k) < 1e-9 * k; });
        REQUIRE_EQ(r.f1.size(), std::size_t(n));
        REQUIRE_EQ(r.f2.size(), std::size_t(n));
        return r;
    }

    /// A half cylinder cut at the angles `cuts` (from -90 degrees to 90 degrees at x = L).
    auto round_end(std::vector<T> cuts)
    {
        return [cuts](Model<T> &m, T k, bool right) {
            std::vector<T> a{-pi / 2.};
            a.insert(a.end(), cuts.begin(), cuts.end());
            a.push_back(pi / 2.);
            std::vector<EdgeId> e;
            for (std::size_t i = 0; i + 1 < a.size(); ++i)
                e.push_back(arc(m, {right ? L : 0., 0., 0.}, h, a[i] + (right ? 0. : pi), a[i + 1] + (right ? 0. : pi), k));
            return e;
        };
    }

    /// Planes through the points (x, y), x from x = L, between (L, -h) and (L, h).
    auto plane_end(std::vector<std::array<T, 2>> p)
    {
        return [p](Model<T> &m, T k, bool) {
            std::vector<point<T, 3>> q{{L, -h, 0.}};
            for (const auto &[x, y] : p)
                q.push_back({L + x, y, 0.});
            q.push_back({L, h, 0.});
            std::vector<EdgeId> e;
            for (std::size_t i = 0; i + 1 < q.size(); ++i)
                e.push_back(line(m, q[i], q[i + 1], k));
            return e;
        };
    }

    /// The volume of the full round of the rib with that end of planes: its length at y times its height under the cylinder.
    T planes_volume(std::vector<std::array<T, 2>> p)
    {
        std::vector<std::array<T, 2>> q{{0., -h}};
        q.insert(q.end(), p.begin(), p.end());
        q.push_back({0., h});
        // the integral of (c + s y) (H - h + sqrt(h^2 - y^2)) over [a, b], in closed form
        auto area = [](T y) { return 0.5 * (y * std::sqrt(std::max(0., h * h - y * y)) + h * h * std::asin(std::clamp(y / h, -1., 1.))); };
        auto moment = [](T y) { return -std::pow(std::max(0., h * h - y * y), 1.5) / 3.; };
        T v = 0.;
        for (std::size_t i = 0; i + 1 < q.size(); ++i)
        {
            const T a = q[i][1], b = q[i + 1][1], s = (q[i + 1][0] - q[i][0]) / (b - a), c = L + q[i][0] - s * a;
            v += c * ((H - h) * (b - a) + area(b) - area(a)) + s * ((H - h) * (b * b - a * a) / 2. + moment(b) - moment(a));
        }
        return v;
    }

    FilletOptions<T> scaled(T k, T tol = 1e-7)
    {
        FilletOptions<T> o;
        o.tol = tol * k;
        o.approx_tol = 1e-5 * k;
        return o;
    }

    /// Refused as not generic, the model as it was.
    template <typename R>
    void expect_clean(const Model<T> &m, const R &r, const std::array<std::size_t, 3> &before)
    {
        REQUIRE_FALSE(r.has_value());
        INFO(r.error().message);
        CHECK_EQ(r.error().code, BuildErrc::NonGeneric);
        CHECK_EQ(census(m), before);
    }
}

TEST(tests_brep_full_round_ends, rounded_end_in_faces)
{
    // the half cylinder at an end (and at both) in two to four faces, cut in the middle or not: the
    // faces kept, one sphere at each end, the volume of the closed form; the sides swapped; the
    // arc of the cap in as many pieces
    struct Case
    {
        std::vector<T> cuts;
        T k;
        int n;
        bool both;
    };
    for (const auto &c : {Case{{0.}, 1., 1, false}, Case{{0.}, 1., 1, true}, Case{{0.5}, 1., 1, true}, Case{{-0.6, 0.4}, 1., 1, true}, Case{{-1.4, 0., 1.4}, 1., 2, true},
                          Case{{0.}, 1e-3, 1, true}, Case{{0.}, 1e3, 1, true}, Case{{-0.6, 0.4}, 1e-3, 2, false}, Case{{-0.6, 0.4}, 1e3, 2, false}})
    {
        INFO("cuts " << c.cuts.size() << ", scale " << c.k << ", flanks in " << c.n << ", both ends " << c.both);
        const std::size_t ends = c.both ? 2 : 1;
        for (const bool swapped : {false, true})
        {
            Model<T> m;
            auto w = rib(m, round_end(c.cuts), c.k, c.n, c.both);
            if (swapped)
                std::swap(w.f1, w.f2);
            const auto given = explore<FaceId>(m, ShapeId{w.solid}).size();
            const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, scaled(c.k));
            INFO((r ? std::string("built") : r.error().message));
            REQUIRE(r.has_value());
            expect_whole(m, *r, c.k);
            CHECK_EQ(n_on<SphericalSurface<T>>(m, *r), ends);
            CHECK_EQ(explore<FaceId>(m, ShapeId{*r}).size(), given + ends); // (the cylinder in the place of the top)
            const T exact = L * (2. * h * (H - h) + pi * h * h / 2.) + T(ends) * (pi * h * h / 2. * (H - h) + pi * h * h * h / 3.);
            CHECK_LT(std::abs(volume(m, *r) / (c.k * c.k * c.k) - exact), 1e-8);
        }
        if (c.n == 1)
        {
            Model<T> m;
            const auto w = rib(m, round_end(c.cuts), c.k, 1, c.both);
            const auto g = full_round_geometry(m, w.solid, w.f1.front(), w.mid.front(), w.f2.front(), scaled(c.k));
            REQUIRE(g.has_value());
            REQUIRE_EQ(g->caps.size(), ends);
            for (const auto &cap : g->caps)
            {
                REQUIRE_EQ(cap.pieces.size(), c.cuts.size() + 1);
                CHECK_EQ(cap.face, cap.pieces.front().face);
                CHECK_EQ(cap.on_face, cap.pieces.front().on_face);
                CHECK_EQ(cap.pieces.front().arc->bounds()[0], cap.arc->bounds()[0]);
                CHECK_EQ(cap.pieces.back().arc->bounds()[1], cap.arc->bounds()[1]);
                for (std::size_t i = 0; i < cap.pieces.size(); ++i)
                {
                    const auto &p = cap.pieces[i];
                    CHECK(p.deviation <= cap.deviation);
                    if (i > 0)
                        CHECK_EQ(p.arc->bounds()[0], cap.pieces[i - 1].arc->bounds()[1]);
                    const auto [u1, u2] = p.arc->bounds();
                    for (const T s : {0., 0.3, 1.})
                    {
                        const auto uv = p.on_face->value(u1 + s * (u2 - u1));
                        CHECK_LT(norm(m.face(p.face).surface->value(uv[0], uv[1]) - p.arc->value(u1 + s * (u2 - u1))), 1e-7 * c.k);
                    }
                }
            }
        }
    }
}

TEST(tests_brep_full_round_ends, drafted_end_in_faces)
{
    // a stadium rib with a draft, its end x = L a half cone in two or three faces: the volume of
    // the closed form (two pieces of sphere between a great circle and the small circle of the cone)
    struct Case
    {
        T deg, k;
        std::vector<T> cuts;
    };
    for (const auto &c : {Case{8., 1., {0.}}, Case{8., 1., {-0.5, 0.7}}, Case{2., 1., {0.}}, Case{15., 1., {0.3}}, Case{8., 1e-3, {0.}}, Case{8., 1e3, {0.}}})
    {
        INFO("draft " << c.deg << ", scale " << c.k << ", cuts " << c.cuts.size());
        const T k = c.k, a = c.deg * pi / 180., yt = 0.25, len = 2., yb = yt + H * std::tan(a);
        Model<T> m;
        std::vector<T> at{-pi / 2.};
        at.insert(at.end(), c.cuts.begin(), c.cuts.end());
        at.push_back(pi / 2.);
        auto polygon = [&](const std::vector<point<T, 3>> &p) {
            std::vector<EdgeId> e;
            for (std::size_t i = 0; i < p.size(); ++i)
                e.push_back(line(m, p[i], p[(i + 1) % p.size()], k));
            const auto n = cross(p[1] - p[0], p[2] - p[0]), x = p[1] - p[0];
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0] * k, n / norm(n), x / norm(x)}}, std::array<T, 4>{-10. * k, 10. * k, -10. * k, 10. * k}), unwrap(make_wire(m, e))));
        };
        auto flat = [&](T y, T z) {
            std::vector<EdgeId> e{line(m, {0., -y, z}, {len, -y, z}, k)};
            for (std::size_t i = 0; i + 1 < at.size(); ++i)
                e.push_back(arc(m, {len, 0., z}, y, at[i], at[i + 1], k));
            e.push_back(line(m, {len, y, z}, {0., y, z}, k));
            e.push_back(arc(m, {0., 0., z}, y, pi / 2., 3. * pi / 2., k));
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z * k}, Z, X}}, std::array<T, 4>{-10. * k, 10. * k, -10. * k, 10. * k}), unwrap(make_wire(m, e))));
        };
        auto cone = [&](T x, const point<T, 3> &dir, T a1, T a2) {
            return unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{std::make_shared<ConicalSurface<T>>(yb * k, -a, ax2<T, 3>{{{x * k, 0., 0.}, Z, dir}}, std::array<T, 4>{a1, a2, 0., H * k})}));
        };
        const auto f1 = polygon({{0., -yb, 0.}, {len, -yb, 0.}, {len, -yt, H}, {0., -yt, H}}), f2 = polygon({{len, yb, 0.}, {0., yb, 0.}, {0., yt, H}, {len, yt, H}});
        std::vector<FaceId> faces{f1, f2, flat(yt, H), flat(yb, 0.), cone(0., T(-1) * X, -pi / 2., pi / 2.)};
        for (std::size_t i = 0; i + 1 < at.size(); ++i)
            faces.push_back(cone(len, X, at[i], at[i + 1]));
        SewOptions<T> so;
        so.tol = 1e-9 * k;
        const auto s = unwrap(make_solid(m, unwrap(sew(m, faces, so)).shells.front()));
        auto with = [&](T y0, T y1) {
            return faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] - (y0 + (y1 - y0) * p[2] / (H * k)) ) < 1e-10 * k; });
        };
        const auto g1 = with(-yb * k, -yt * k), g2 = with(yb * k, yt * k);
        const auto top = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[2] - H * k) < 1e-9 * k; });
        REQUIRE_EQ(g1.size(), 1u);
        REQUIRE_EQ(g2.size(), 1u);
        const auto r = fillet_full_round(m, s, g1, top, g2, scaled(k));
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_whole(m, *r, k);
        CHECK_EQ(n_on<SphericalSurface<T>>(m, *r), 2u);
        const T given = (yb + yt) * H * len + pi * H * (yb * yb + yb * yt + yt * yt) / 3.;
        const T rr = yt * std::cos(a) / (1. - std::sin(a)), b = pi / 4. - a / 2.;
        const T taken = len * 2. * rr * rr * (std::tan(b) - b) + 2. * pi * rr * rr * rr * (1. - std::sin(a)) * (1. - std::sin(a)) / (6. * (1. + std::sin(a)));
        CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - (given - taken)), 1e-8);
    }
}

TEST(tests_brep_full_round_ends, free_end_in_faces)
{
    // an end of planes: flat in two (in the middle: the edge between them meets the ball where it
    // starts, on the top) and in three, chamfered, a prow in the middle and off it, an end going
    // in: cut by each face in turn, the volume of the closed form, the faces of the end kept
    for (const auto &[what, p] : std::map<std::string, std::vector<std::array<T, 2>>>{{"flat in two in the middle", {{0., 0.}}},
                                                                                     {"flat in two", {{0., 0.1}}},
                                                                                     {"flat in three", {{0., -0.1}, {0., 0.1}}},
                                                                                     {"flat in three, one cut in the middle", {{0., 0.}, {0., 0.1}}},
                                                                                     {"chamfered", {{0.15, -0.2}, {0.15, 0.2}}},
                                                                                     {"prow in the middle", {{0.3, 0.}}},
                                                                                     {"prow", {{0.3, 0.1}}},
                                                                                     {"long prow in the middle", {{1., 0.}}},
                                                                                     {"long prow", {{2., -0.15}}},
                                                                                     {"going in", {{-0.2, 0.}}}})
        for (const T k : {1., 1e-3, 1e3})
            for (const int n : {1, 2})
            {
                INFO(what << ", scale " << k << ", flanks in " << n);
                for (const bool swapped : {false, true})
                {
                    Model<T> m;
                    auto w = rib(m, plane_end(p), k, n);
                    if (swapped)
                        std::swap(w.f1, w.f2);
                    const auto given = explore<FaceId>(m, ShapeId{w.solid}).size();
                    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, scaled(k));
                    INFO((r ? std::string("built") : r.error().message));
                    REQUIRE(r.has_value());
                    expect_whole(m, *r, k);
                    CHECK_EQ(explore<FaceId>(m, ShapeId{*r}).size(), given);
                    CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - planes_volume(p)), 1e-8);
                }
            }
}

TEST(tests_brep_full_round_ends, cut_near_the_middle)
{
    // the edge between the two faces of the end 0.1 to 10^5 tol off the middle: the ball passes
    // under the top of that edge by (d / h)^2 h / 2, under tol up to a few hundred tol off; all
    // built, the volume of the closed form within tol times the size of the end
    for (const T tol : {1e-6, 1e-7})
        for (const T k : {1., 1e-3, 1e3})
            for (const T x : {0.3, 0.})
                for (const T q : {0., 0.1, 0.5, 0.9, 1.1, 2., 5., 10., 100., 300., 500., 800., 1000., 2000., 5000., 1e4, 1e5})
                    for (const T sign : {1., -1.})
                    {
                        INFO("tol " << tol << ", scale " << k << ", prow " << x << ", off " << sign * q << " tol");
                        Model<T> m;
                        const std::vector<std::array<T, 2>> p{{x, sign * q * tol}};
                        const auto w = rib(m, plane_end(p), k);
                        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, scaled(k, tol));
                        INFO((r ? std::string("built") : r.error().message));
                        REQUIRE(r.has_value());
                        expect_closed(m, *r);
                        CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - planes_volume(p)), tol);
                    }
}

TEST(tests_brep_full_round_ends, sets_completed)
{
    // the flanks in two faces, the first of each given: completed up to the rounded end in several
    // faces (it was read as the flanks going on round the end: returned as given), then built;
    // given in part, refused naming the faces to add, none of them of the end
    for (const auto &cuts : {std::vector<T>{0.}, std::vector<T>{-0.6, 0.4}, std::vector<T>{-1., 0., 1.}})
        for (const bool both : {false, true})
            for (const T k : {1., 1e-3, 1e3})
            {
                INFO("cuts " << cuts.size() << ", both ends " << both << ", scale " << k);
                Model<T> m;
                const auto w = rib(m, round_end(cuts), k, 2, both);
                const std::vector<FaceId> f1{w.f1.front()}, f2{w.f2.front()};
                const auto before = census(m);
                const auto part = fillet_full_round(m, w.solid, f1, w.mid, f2, scaled(k));
                expect_clean(m, part, before);
                CHECK_EQ(part.error().reason, RefusalReason::PartialChain);
                const auto sets = full_round_sets(m, w.solid, f1, w.mid, f2, scaled(k));
                REQUIRE(sets.has_value());
                auto as_set = [](const std::vector<FaceId> &f) { return std::set<FaceId>(f.begin(), f.end()); };
                CHECK_EQ(as_set((*sets)[0]), as_set(w.f1));
                CHECK_EQ(as_set((*sets)[1]), as_set(w.mid));
                CHECK_EQ(as_set((*sets)[2]), as_set(w.f2));
                const auto r = fillet_full_round(m, w.solid, (*sets)[0], (*sets)[1], (*sets)[2], scaled(k));
                INFO((r ? std::string("built") : r.error().message));
                REQUIRE(r.has_value());
                CHECK_EQ(n_on<SphericalSurface<T>>(m, *r), both ? 2u : 1u);
            }
}

TEST(tests_brep_full_round_ends, refused)
{
    // a flat end with its edges rounded, tangent to the sides, its faces not one round: refused as
    // before, the fillet of the edges advised, built
    const T rc = 0.1;
    Model<T> m;
    const auto w = rib(m, [&](Model<T> &mm, T k, bool) {
        return std::vector<EdgeId>{arc(mm, {L, -h + rc, 0.}, rc, -pi / 2., 0., k), line(mm, {L + rc, -h + rc, 0.}, {L + rc, h - rc, 0.}, k), arc(mm, {L, h - rc, 0.}, rc, 0., pi / 2., k)};
    }, 1.);
    const auto before = census(m);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, scaled(1.));
    expect_clean(m, r, before);
    CHECK_NE(r.error().message.find("that are not one rounded end"), std::string::npos);
    CHECK_NE(r.error().message.find("fillet the edges of the middle with the sides instead"), std::string::npos);
}

namespace
{
    /// A block (x to L, y from 0 to 1, z to H) whose end x = L goes down to z = H - d only, sloping
    /// back from there to x = L - 0.3 at z = 0; its edge y = 0, z = H.
    std::pair<SolidId, EdgeId> bevelled(Model<T> &m, T d, T k)
    {
        const std::vector<point<T, 3>> p{{0., 0., 0.}, {L - 0.3, 0., 0.}, {L, 0., H - d}, {L, 0., H}, {0., 0., H}};
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < p.size(); ++i)
            e.push_back(line(m, p[i], p[(i + 1) % p.size()], k));
        const auto s = prism(m, e, {0., -1., 0.}, {0., 1., 0.}, k);
        for (auto x : explore<EdgeId>(m, ShapeId{s}))
            if (const auto a = m.vertex(m.edge(x).v1).pnt, b = m.vertex(m.edge(x).v2).pnt;
                std::abs(a[1]) < 1e-12 * k && std::abs(b[1]) < 1e-12 * k && std::abs(a[2] - H * k) < 1e-9 * k && std::abs(b[2] - H * k) < 1e-9 * k)
                return {s, x};
        return {s, EdgeId{}};
    }
}

TEST(tests_brep_full_round_ends, edge_blend_on_a_vertex)
{
    // the blend of an edge whose contact ends on the far vertex of the edge next to it (the end
    // face as high as the radius): refused before ("a contact meets the face at an end of its edge
    // at a vertex of it"), that edge goes whole; fillet and chamfer; the vertex up to 1000 tol off:
    // built within tol of it and past it, refused, the model as it was, where it stops short
    const T r0 = 0.3;
    for (const T k : {1., 1e-3, 1e3})
        for (const bool round : {true, false})
            for (const T tol : {1e-6, 1e-7})
                for (const T q : {0., 0.1, 0.5, 0.9, 1.1, 2., 5., 10., 100., 300., 1000.})
                    for (const T sign : {1., -1.})
                    {
                        INFO("scale " << k << (round ? ", fillet" : ", chamfer") << ", tol " << tol << ", the end face higher than the radius by " << sign * q << " tol");
                        Model<T> m;
                        const T d = r0 + sign * q * tol;
                        const auto [s, e] = bevelled(m, d, k);
                        REQUIRE(e.valid());
                        const auto before = census(m);
                        const T given = volume(m, s);
                        const std::vector<EdgeId> es{e};
                        const auto r = round ? fillet(m, s, es, r0 * k, scaled(k, tol)) : chamfer(m, s, es, r0 * k, scaled(k, tol));
                        if (sign < 0. && q > 1.)
                        {
                            expect_clean(m, r, before);
                            continue;
                        }
                        INFO((r ? std::string("built") : r.error().message));
                        REQUIRE(r.has_value());
                        if (q == 0.)
                        {
                            expect_whole(m, *r, k);
                            // (a face more, the edge of the end face with the flank gone)
                            CHECK_EQ(explore<FaceId>(m, ShapeId{*r}).size(), explore<FaceId>(m, ShapeId{s}).size() + 1);
                            CHECK_EQ(explore<VertexId>(m, ShapeId{*r}).size(), explore<VertexId>(m, ShapeId{s}).size() + 1);
                        }
                        else
                            expect_closed(m, *r);
                        const T taken = L * r0 * r0 * (round ? 1. - pi / 4. : 0.5);
                        CHECK_LT(std::abs((given - volume(m, *r)) / (k * k * k) - taken), std::max(1e-8, 2. * tol));
                    }
}

TEST(tests_brep_full_round_ends, edge_fillet_on_a_vertex_of_four_edges)
{
    // the end face of a block cut by an edge from the corner to a point of the fillet, and by
    // another from there: the fillet ends on a vertex of four edges, the edge between the two
    // faces goes whole
    const T r0 = 0.3;
    for (const T k : {1., 1e-3, 1e3})
    {
        INFO("scale " << k);
        Model<T> m;
        const std::vector<point<T, 3>> p{{0., 0., 0.}, {L, 0., 0.}, {L, 0., H}, {0., 0., H}};
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < p.size(); ++i)
            e.push_back(line(m, p[i], p[(i + 1) % p.size()], k));
        const auto s = prism(m, e, {0., -1., 0.}, {0., 1., 0.}, k);
        const auto end = faces_where(m, s, [&](const point<T, 3> &q) { return std::abs(q[0] - L * k) < 1e-9 * k; });
        REQUIRE_EQ(end.size(), 1u);
        const T c = r0 * (1. - std::sqrt(0.5));
        const point<T, 3> corner{L, 0., H}, on{L, c, H - c}, far{L, 1., 0.};
        std::vector<FaceCut<T>> cuts;
        const auto &srf = *m.face(end.front()).surface;
        const auto vw = unwrap(make_vertex(m, on * k, 1e-9 * k));
        auto vertex_at = [&](const point<T, 3> &q) {
            for (auto v : explore<VertexId>(m, ShapeId{s}))
                if (norm(m.vertex(v).pnt - q * k) < 1e-9 * k)
                    return v;
            return VertexId{};
        };
        auto cut = [&](VertexId a, VertexId b) {
            const auto x = unwrap(make_edge(m, a, b, 1e-9 * k));
            const auto &ed = m.edge(x);
            const auto u = extrema_surf_pnt(srf, m.vertex(a).pnt, 1e-12 * k, std::array<std::size_t, 2>{20, 20}), v = extrema_surf_pnt(srf, m.vertex(b).pnt, 1e-12 * k, std::array<std::size_t, 2>{20, 20});
            cuts.push_back({x, std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{{u[0], u[1]}, {v[0], v[1]}}, std::vector<T>{ed.u1, ed.u1, ed.u2, ed.u2}, 1)});
        };
        cut(vertex_at(corner), vw);
        cut(vw, vertex_at(far));
        REQUIRE_EQ(unwrap(split_face(m, end.front(), cuts, 1e-9 * k)).faces.size(), 2u);
        REQUIRE(check(m, ShapeId{s}).ok());
        EdgeId top;
        for (auto x : explore<EdgeId>(m, ShapeId{s}))
            if (const auto a = m.vertex(m.edge(x).v1).pnt, b = m.vertex(m.edge(x).v2).pnt;
                std::abs(a[1]) < 1e-12 * k && std::abs(b[1]) < 1e-12 * k && std::abs(a[2] - H * k) < 1e-9 * k && std::abs(b[2] - H * k) < 1e-9 * k)
                top = x;
        REQUIRE(top.valid());
        const auto r = fillet(m, s, std::vector<EdgeId>{top}, r0 * k, scaled(k));
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_whole(m, *r, k);
        CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - (L * H - L * r0 * r0 * (1. - pi / 4.))), 1e-8);
    }
}

TEST(tests_brep_full_round_ends, edge_blends_taking_a_face_whole)
{
    // a radius the width of a face (the contact along its far edge), two fillets whose contacts
    // meet: still refused, the model as it was (no face left without inside)
    for (const T k : {1., 1e-3, 1e3})
        for (const T w : {0.3, 0.6})
            for (const T q : {0., 0.5, 2.})
            {
                INFO("scale " << k << ", width " << w << " less " << q << " tol");
                Model<T> m;
                const T y = w - q * 1e-7;
                const std::vector<point<T, 3>> p{{0., 0., 0.}, {L, 0., 0.}, {L, y, 0.}, {2., y, 0.}, {1., y, 0.}, {0., y, 0.}};
                std::vector<EdgeId> e;
                for (std::size_t i = 0; i < p.size(); ++i)
                    e.push_back(line(m, p[i], p[(i + 1) % p.size()], k));
                const auto s = prism(m, e, Z, {0., 0., H}, k);
                std::vector<EdgeId> es;
                for (auto x : explore<EdgeId>(m, ShapeId{s}))
                    if (const auto a = m.vertex(m.edge(x).v1).pnt, b = m.vertex(m.edge(x).v2).pnt;
                        std::abs(a[2] - H * k) < 1e-9 * k && std::abs(b[2] - H * k) < 1e-9 * k && std::abs(a[1] - b[1]) < 1e-9 * k && (w > 0.5 || a[1] < 0.1 * k))
                        es.push_back(x);
                REQUIRE_EQ(es.size(), w > 0.5 ? 4u : 1u);
                const auto before = census(m);
                expect_clean(m, fillet(m, s, es, 0.3 * k, scaled(k)), before);
                expect_clean(m, chamfer(m, s, es, 0.3 * k, scaled(k)), before);
            }
}

namespace
{
    /// The planar polygons F (in turn round their outward normal) sewn into a solid, at the scale k.
    SolidId polyhedron(Model<T> &m, const std::vector<std::vector<point<T, 3>>> &F, T k)
    {
        std::vector<FaceId> fs;
        for (const auto &P : F)
        {
            point<T, 3> n{};
            for (std::size_t i = 1; i + 1 < P.size(); ++i)
                n = n + cross(P[i] - P[0], P[i + 1] - P[0]);
            std::vector<EdgeId> es;
            for (std::size_t i = 0; i < P.size(); ++i)
                es.push_back(line(m, P[i], P[(i + 1) % P.size()], k));
            const auto x = P[1] - P[0];
            fs.push_back(unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{P[0] * k, n / norm(n), x / norm(x)}}, std::array<T, 4>{-20. * k, 20. * k, -20. * k, 20. * k}),
                                          unwrap(make_wire(m, es, 1e-9 * k)))));
        }
        SewOptions<T> so;
        so.tol = 1e-9 * k;
        return unwrap(make_solid(m, unwrap(sew(m, fs, so)).shells.front()));
    }

    /// The edges of s along x at y = 0, z = H (the top edge of the blocks below).
    std::vector<EdgeId> top_edges(const Model<T> &m, SolidId s, T k, T z = H)
    {
        std::vector<EdgeId> r;
        for (auto x : explore<EdgeId>(m, ShapeId{s}))
            if (const auto a = m.vertex(m.edge(x).v1).pnt, b = m.vertex(m.edge(x).v2).pnt;
                std::abs(a[1]) < 1e-9 * k && std::abs(b[1]) < 1e-9 * k && std::abs(a[2] - z * k) < 1e-9 * k && std::abs(b[2] - z * k) < 1e-9 * k)
                r.push_back(x);
        return r;
    }
}

TEST(tests_brep_full_round_ends, edge_blend_landing_along_the_border)
{
    // the blend of an edge whose contact lands on a vertex then runs along the border of the face
    // (review of 770735f, B1): the far edge of a top as wide as the radius in several edges, a
    // top as wide as the radius over part of its length, a border along the contact next to the
    // end, the triangle at the end of a frustum with its hypotenuse in pieces. It built a solid
    // whose faces have no inside (check true, the mesh open); built and meshed closed, or refused
    // as before PR 7c
    const T r0 = 0.3;
    using P = std::vector<point<T, 3>>;
    std::vector<std::pair<std::string, P>> tops;
    for (int n : {2, 3})
    {
        P p{{0., 0., 0.}, {L, 0., 0.}};
        for (int i = 0; i <= n; ++i)
            p.push_back({L - L * i / n, r0, 0.});
        tops.emplace_back(std::format("far edge in {}", n), p);
    }
    for (T a : {1., 2.})
        tops.emplace_back(std::format("as wide as the radius over {}", a), P{{0., 0., 0.}, {L, 0., 0.}, {L, r0, 0.}, {L - a, r0, 0.}, {L - a, 0.8, 0.}, {0., 0.8, 0.}});
    for (T a : {0.01, 0.1, 0.5})
        tops.emplace_back(std::format("border along the contact over {}", a), P{{0., 0., 0.}, {L, 0., 0.}, {L, r0, 0.}, {L - a, r0, 0.}, {L - a - 0.1, 0.8, 0.}, {0., 0.8, 0.}});
    for (const T k : {1., 1e-3, 1e3})
        for (const auto &[what, p] : tops)
            for (const bool round : {true, false})
            {
                INFO(what << ", scale " << k << (round ? ", fillet" : ", chamfer"));
                Model<T> m;
                std::vector<EdgeId> e;
                for (std::size_t i = 0; i < p.size(); ++i)
                    e.push_back(line(m, p[i], p[(i + 1) % p.size()], k));
                const auto s = prism(m, e, Z, {0., 0., H}, k);
                const auto es = top_edges(m, s, k);
                REQUIRE_EQ(es.size(), 1u);
                const auto before = census(m);
                built_whole_or_clean(m, round ? fillet(m, s, es, r0 * k, scaled(k, 1e-6)) : chamfer(m, s, es, r0 * k, scaled(k, 1e-6)), before);
            }
    for (const T k : {1., 1e-3, 1e3})
        for (int n : {2, 3})
            for (const bool round : {true, false})
            {
                INFO("frustum, hypotenuse in " << n << ", scale " << k << (round ? ", fillet" : ", chamfer"));
                P hyp;
                for (int i = 0; i <= n; ++i)
                    hyp.push_back({L, r0 * (1. - T(i) / n), -r0 * T(i) / n});
                const point<T, 3> A{L, 0., 0.}, B0{0., 0., 0.}, f0{0., 1., 0.}, f1{0., 0., -1.};
                P end{A};
                end.insert(end.end(), hyp.begin(), hyp.end());
                P back{f0, f1};
                back.insert(back.end(), hyp.rbegin(), hyp.rend());
                Model<T> m;
                const auto s = polyhedron(m, {end, {B0, f0, f1}, {B0, f0, hyp.front(), A}, {B0, f1, hyp.back(), A}, back}, k);
                std::vector<EdgeId> es;
                for (auto x : explore<EdgeId>(m, ShapeId{s}))
                    if (const auto a = m.vertex(m.edge(x).v1).pnt, b = m.vertex(m.edge(x).v2).pnt;
                        std::abs(a[1]) < 1e-9 * k && std::abs(b[1]) < 1e-9 * k && std::abs(a[2]) < 1e-9 * k && std::abs(b[2]) < 1e-9 * k)
                        es.push_back(x);
                REQUIRE_EQ(es.size(), 1u);
                const auto before = census(m);
                built_whole_or_clean(m, round ? fillet(m, s, es, r0 * k, scaled(k, 1e-6)) : chamfer(m, s, es, r0 * k, scaled(k, 1e-6)), before);
            }
}

TEST(tests_brep_full_round_ends, rounded_end_on_a_step)
{
    // a rib whose rounded end, in one face or several, stands on a step as high as the foot of the
    // last ball (review of 770735f, B2): the circle of the ball along the foot of the faces of the
    // end, the contacts landing on their vertices. It built a solid whose end faces have no inside
    // (one face at the scale 1e-3 too); built and meshed closed, or refused
    for (const T k : {1., 1e-3, 1e3})
        for (const auto &cuts : {std::vector<T>{}, std::vector<T>{0.}, std::vector<T>{-1., 0., 1.}})
            for (const T d : {0., 1e-8, -1e-8})
            {
                INFO("scale " << k << ", cuts " << cuts.size() << ", step " << d << " off");
                Model<T> m;
                auto w = rib(m, round_end(cuts), k);
                const T z = H - h - d;
                const T x0 = L, x1 = L + 1.5, y0 = -1., y1 = 1., z0 = -0.5;
                const auto step = polyhedron(m,
                                             {{{x0, y0, z0}, {x0, y1, z0}, {x1, y1, z0}, {x1, y0, z0}},
                                              {{x0, y0, z}, {x1, y0, z}, {x1, y1, z}, {x0, y1, z}},
                                              {{x0, y0, z0}, {x1, y0, z0}, {x1, y0, z}, {x0, y0, z}},
                                              {{x0, y1, z0}, {x0, y1, z}, {x1, y1, z}, {x1, y1, z0}},
                                              {{x0, y0, z0}, {x0, y0, z}, {x0, y1, z}, {x0, y1, z0}},
                                              {{x1, y0, z0}, {x1, y1, z0}, {x1, y1, z}, {x1, y0, z}}},
                                             k);
                const auto s = unwrap(fuse(m, ShapeId{w.solid}, ShapeId{step})).solids.front();
                REQUIRE(check(m, ShapeId{s}).ok());
                auto on = [&](int i, T v, T lo) { return faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[i] - v * k) < 1e-8 * k && p[2] > lo * k; }); };
                const auto f1 = on(1, -h, -0.01), mid = on(2, H, 0.), f2 = on(1, h, -0.01);
                const auto before = census(m);
                built_whole_or_clean(m, fillet_full_round(m, s, f1, mid, f2, scaled(k)), before);
            }
}

TEST(tests_brep_full_round_ends, edge_fillet_at_a_shallow_ridge)
{
    // the fillet of a ridge 0.26 degrees each side, its end in three faces meeting at its vertex
    // (review of 770735f, I1): the ball passes within tol of the vertex, the edges of the end met
    // inside them; built before PR 7c, refused by 770735f ("out of turn"): built, meshed closed
    for (const T k : {1., 1e-3, 1e3})
        for (const T x : {0., 0.1})
        {
            INFO("scale " << k << ", fan out " << x);
            const T s = 4.5e-3, D = 0.3, r = 0.05;
            const point<T, 3> top{1., 0., 0.}, l0{1., -1., -s}, l1{1., -1., -D}, r0{1., 1., -D}, r1{1., 1., -s}, a{1. + x, -0.2, -D}, b{1. + x, 0.2, -D};
            std::vector<std::vector<point<T, 3>>> F{{{0., 0., 0.}, {0., -1., -s}, {0., -1., -D}, {0., 1., -D}, {0., 1., -s}},
                                                    {{0., 0., 0.}, {0., -1., -s}, l0, top},
                                                    {{0., 0., 0.}, {0., 1., -s}, r1, top},
                                                    {{0., -1., -s}, {0., -1., -D}, l1, l0},
                                                    {{0., 1., -s}, {0., 1., -D}, r0, r1},
                                                    {{0., -1., -D}, l1, a, b, r0, {0., 1., -D}}};
            if (x == 0.)
                F.insert(F.end(), {{top, l0, l1, a}, {top, a, b}, {top, b, r0, r1}});
            else
                F.insert(F.end(), {{top, l0, l1}, {top, l1, a}, {top, a, b}, {top, b, r0}, {top, r0, r1}});
            Model<T> m;
            const auto so = polyhedron(m, F, k);
            REQUIRE(check(m, ShapeId{so}).ok());
            const auto es = top_edges(m, so, k, 0.);
            REQUIRE_EQ(es.size(), 1u);
            const auto res = fillet(m, so, es, r * k, scaled(k, 1e-6));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            expect_closed(m, *res);
        }
}

TEST(tests_brep_full_round_ends, sets_past_a_u_turn)
{
    // a rib bent in U, its outer flank turning by 180 degrees in two or three faces round a centre
    // that falls in the top (review of 770735f, I2): the turn is not an end (both its ends lead to
    // the outer flank); full_round_sets completes the outer flank through it, as before PR 7c
    constexpr T q = pi / 2.;
    const T Ro = 1., ri = 0.6, d = 0.62, Lg = 3.;
    for (int n : {2, 3})
    {
        INFO("outer turn in " << n);
        Model<T> m;
        std::vector<EdgeId> e{line(m, {-Lg, -Ro, 0.}, {0., -Ro, 0.}, 1.)};
        for (int i = 0; i < n; ++i)
            e.push_back(arc(m, {0., 0., 0.}, Ro, -q + pi * i / n, -q + pi * (i + 1) / n, 1.));
        for (auto x : {line(m, {0., Ro, 0.}, {-Lg, Ro, 0.}, 1.), line(m, {-Lg, Ro, 0.}, {-Lg, ri, 0.}, 1.), line(m, {-Lg, ri, 0.}, {-d, ri, 0.}, 1.)})
            e.push_back(x);
        e.push_back(arc(m, {-d, 0., 0.}, ri, -q, q, 1.));
        e.push_back(line(m, {-d, -ri, 0.}, {-Lg, -ri, 0.}, 1.));
        e.push_back(line(m, {-Lg, -ri, 0.}, {-Lg, -Ro, 0.}, 1.));
        const auto s = prism(m, e, Z, {0., 0., H}, 1.);
        const auto top = faces_where(m, s, [](const point<T, 3> &p) { return std::abs(p[2] - H) < 1e-9; });
        const auto fo = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] + Ro) < 1e-9; });
        const auto fi = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] + ri) < 1e-9; });
        REQUIRE_EQ(fo.size(), 1u);
        REQUIRE_EQ(fi.size(), 1u);
        const auto sets = full_round_sets(m, s, fo, top, fi, scaled(1.));
        REQUIRE(sets.has_value());
        CHECK_EQ((*sets)[0].size(), std::size_t(n + 2));
        CHECK_EQ((*sets)[1].size(), 1u);
        CHECK_EQ((*sets)[2].size(), 3u);
    }
}

TEST(tests_brep_full_round_ends, refused_advice_followed)
{
    // the flat end with its edges rounded: the advice of the refusal followed as written, the
    // edges of the middle with the sides and every edge joined tangentially to them (the rim of
    // the top but its back edge: one tangent chain), built (the edges with the sides alone are a
    // chain blended in part; finishing pass of PR 7c)
    const T rc = 0.1;
    Model<T> m;
    const auto w = rib(m, [&](Model<T> &mm, T k, bool) {
        return std::vector<EdgeId>{arc(mm, {L, -h + rc, 0.}, rc, -pi / 2., 0., k), line(mm, {L + rc, -h + rc, 0.}, {L + rc, h - rc, 0.}, k), arc(mm, {L, h - rc, 0.}, rc, 0., pi / 2., k)};
    }, 1.);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, scaled(1.));
    REQUIRE_FALSE(r.has_value());
    CHECK_NE(r.error().message.find("with every edge joined tangentially to them (a chain of tangent edges is filleted whole"), std::string::npos);
    std::vector<EdgeId> chain, with_sides;
    for (auto e : explore<EdgeId>(m, ShapeId{w.mid.front()}))
    {
        const auto a = m.vertex(m.edge(e).v1).pnt, b = m.vertex(m.edge(e).v2).pnt;
        if (std::abs(a[0]) < 1e-9 && std::abs(b[0]) < 1e-9)
            continue; // (the back edge, sharp)
        chain.push_back(e);
        if (std::abs(std::abs(a[1]) - h) < 1e-9 && std::abs(std::abs(b[1]) - h) < 1e-9)
            with_sides.push_back(e);
    }
    REQUIRE_EQ(chain.size(), 5u);
    REQUIRE_EQ(with_sides.size(), 2u);
    const auto part = fillet(m, w.solid, with_sides, 0.09, scaled(1.));
    REQUIRE_FALSE(part.has_value());
    CHECK_NE(part.error().message.find("chain of tangent edges blended in part"), std::string::npos);
    const auto whole = fillet(m, w.solid, chain, 0.09, scaled(1.));
    INFO((whole ? std::string("built") : whole.error().message));
    REQUIRE(whole.has_value());
    expect_closed(m, *whole);
}

TEST(tests_brep_full_round_ends, narrow_piece_of_a_rounded_end)
{
    // a rounded end with a piece 10 to 1000 tol wide at its tip or off it, which make_prism makes a
    // plane, turning from its neighbours by more than angular_tol: refused (as a set given in part,
    // or the balls nesting once the sets are completed), the message giving the angular_tol that
    // makes it a rounded end in pieces; followed, built, the volume of the closed form (it advised
    // to add the pieces of the end to the sides, then to fillet the edges, both refused in turn;
    // finishing pass of PR 7c)
    const T exact = L * (2. * h * (H - h) + pi * h * h / 2.) + pi * h * h / 2. * (H - h) + pi * h * h * h / 3.;
    int advised = 0;
    for (const T n : {10., 100., 1000.})
        for (const T at : {0., 0.5})
            for (const bool sets : {false, true})
            {
                const T tol = 1e-6, d = n * tol / h;
                INFO("piece " << n << " tol, at " << at << ", sets completed first " << sets);
                Model<T> m;
                const auto w = rib(m, round_end({at, at + d}), 1.);
                auto o = scaled(1., tol);
                auto run = [&](const FilletOptions<T> &oo) -> BuildResult<SolidId> {
                    if (!sets)
                        return fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, oo);
                    const auto s = full_round_sets(m, w.solid, w.f1, w.mid, w.f2, oo);
                    REQUIRE(s.has_value());
                    return fillet_full_round(m, w.solid, (*s)[0], (*s)[1], (*s)[2], oo);
                };
                const auto before = census(m);
                auto r = run(o);
                if (!r)
                {
                    INFO(r.error().message);
                    CHECK_EQ(census(m), before);
                    CHECK_EQ(r.error().message.find("fillet its two edges"), std::string::npos);
                    const auto at_advice = r.error().message.find("raise angular_tol to ");
                    REQUIRE_NE(at_advice, std::string::npos);
                    o.angular_tol = std::stod(r.error().message.substr(at_advice + 21));
                    ++advised;
                    r = run(o);
                }
                INFO((r ? std::string("built") : r.error().message));
                REQUIRE(r.has_value());
                expect_closed(m, *r);
                CHECK_EQ(n_on<SphericalSurface<T>>(m, *r), 1u);
                CHECK_LT(std::abs(volume(m, *r) - exact), 1e-8);
            }
    CHECK_GT(advised, 0);
}

TEST(tests_brep_full_round_ends, flat_end_in_a_fan)
{
    // a flat end in three faces in a fan from one vertex of the top: in the middle, where the ball
    // touches the top, refused (out of turn), the model as it was; off the middle, built, the
    // volume of a flat end (review of 0c9bf15, minor 1)
    using P = std::vector<point<T, 3>>;
    for (const T k : {1., 1e-3, 1e3})
        for (const T y0 : {0., 0.15, -0.15})
        {
            INFO("scale " << k << ", fan from y = " << y0);
            const point<T, 3> Tp{L, y0, H}, A0{L, -h, 0.}, A1{L, -h, H}, B0{L, h, 0.}, B1{L, h, H}, l0{L, -0.1, 0.}, l1{L, 0.1, 0.};
            const std::vector<P> F{{{0., -h, 0.}, A0, l0, l1, B0, {0., h, 0.}},
                                   {{0., -h, H}, A1, Tp, B1, {0., h, H}},
                                   {{0., -h, 0.}, A0, A1, {0., -h, H}},
                                   {{0., h, 0.}, B0, B1, {0., h, H}},
                                   {{0., -h, 0.}, {0., h, 0.}, {0., h, H}, {0., -h, H}},
                                   {Tp, A1, A0, l0},
                                   {Tp, l0, l1},
                                   {Tp, l1, B0, B1}};
            Model<T> m;
            const auto s = polyhedron(m, F, k);
            const auto f1 = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] + h * k) < 1e-9 * k; });
            const auto f2 = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] - h * k) < 1e-9 * k; });
            const auto mid = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[2] - H * k) < 1e-9 * k; });
            REQUIRE_EQ(mid.size(), 1u);
            const auto before = census(m);
            const auto r = fillet_full_round(m, s, f1, mid, f2, scaled(k));
            if (y0 == 0.)
            {
                expect_clean(m, r, before);
                CHECK_NE(r.error().message.find("out of turn"), std::string::npos);
                continue;
            }
            INFO((r ? std::string("built") : r.error().message));
            REQUIRE(r.has_value());
            expect_closed(m, *r);
            CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - planes_volume({})), 1e-8);
        }
}

TEST(tests_brep_full_round_ends, flat_end_with_a_narrow_strip)
{
    // a flat end in three faces, the middle one a strip 0.5 to 1000 tol wide across the middle of
    // the top: refused (a blend meeting several edges at their common vertex), the model as it
    // was, or built and meshed closed with the volume of a flat end; never a solid without inside
    // (review of 0c9bf15, minor 4: refused from 0.5 to 30 tol, built at 1000 tol)
    using P = std::vector<point<T, 3>>;
    const T tol = 1e-7;
    for (const T k : {1., 1e-3, 1e3})
        for (const T n : {0.5, 1., 2., 4., 8., 10., 30., 1000.})
        {
            INFO("scale " << k << ", strip " << n << " tol");
            const T w = n * tol / 2.;
            const point<T, 3> A0{L, -h, 0.}, A1{L, -h, H}, B0{L, h, 0.}, B1{L, h, H}, a0{L, -w, 0.}, a1{L, -w, H}, b0{L, w, 0.}, b1{L, w, H};
            const std::vector<P> F{{{0., -h, 0.}, A0, a0, b0, B0, {0., h, 0.}},
                                   {{0., -h, H}, A1, a1, b1, B1, {0., h, H}},
                                   {{0., -h, 0.}, A0, A1, {0., -h, H}},
                                   {{0., h, 0.}, B0, B1, {0., h, H}},
                                   {{0., -h, 0.}, {0., h, 0.}, {0., h, H}, {0., -h, H}},
                                   {A0, A1, a1, a0},
                                   {a0, a1, b1, b0},
                                   {b0, b1, B1, B0}};
            Model<T> m;
            const auto s = polyhedron(m, F, k);
            const auto f1 = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] + h * k) < 1e-9 * k; });
            const auto f2 = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] - h * k) < 1e-9 * k; });
            const auto mid = faces_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[2] - H * k) < 1e-9 * k; });
            const auto before = census(m);
            const auto r = fillet_full_round(m, s, f1, mid, f2, scaled(k, tol));
            built_whole_or_clean(m, r, before);
            if (r)
                CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - planes_volume({})), tol);
            if (n == 1000.)
                CHECK(r.has_value());
        }
}
