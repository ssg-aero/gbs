// Full round fillets on sets of faces round a loop (stage 8,
// docs/sources/design/brep_palier8_face_blends.md, § 3; PR 7b,
// docs/sources/design/brep8_pr07b_full_round_chain_loops.md): the guide a chain of edges without
// ends, every vertex of it a joint, the last piece joined to the first.
#include <doctest_gtest.hpp>
#include <gbs-brep/blend.h>
#include <gbs-brep/full_round.h>
#include <gbs-brep/mesh.h>
#include <gbs-brep/split.h>
#include <gbs-brep/sweep.h>
#include <gbs-brep/unify.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>

#include <array>
#include <cmath>
#include <format>
#include <iomanip>
#include <set>
#include <numbers>
#include <regex>
#include <string>
#include <vector>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    const point<T, 3> X{1., 0., 0.}, Z{0., 0., 1.};

    /// The section a full round of radius r takes off, over r^2 (two corners of a square less a half disc).
    constexpr T taken_over_r2 = 2. - pi / 2.;

    T fixture_tol = 1e-7;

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

    std::array<std::size_t, 3> census(const Model<T> &m)
    {
        return {m.template ids<VertexId>().size(), m.template ids<EdgeId>().size(), m.template ids<FaceId>().size()};
    }

    template <typename S>
    std::vector<FaceId> faces_on(const Model<T> &m, SolidId s)
    {
        std::vector<FaceId> r;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            if (dynamic_cast<const S *>(m.face(f).surface.get()))
                r.push_back(f);
        return r;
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

    /// The heights of the vertices of f.
    std::size_t n_heights(const Model<T> &m, FaceId f)
    {
        std::vector<T> z;
        for (auto v : explore<VertexId>(m, ShapeId{f}))
            if (std::ranges::none_of(z, [&](T x) { return std::abs(x - m.vertex(v).pnt[2]) < 1e-9 * (1. + std::abs(x)); }))
                z.push_back(m.vertex(v).pnt[2]);
        return z.size();
    }

    /// The edges between two of the faces `fillets` of r: tangent within angular_tol at 9 points; their number.
    std::size_t expect_tangent(const Model<T> &m, SolidId r, const std::vector<FaceId> &fillets, T angular_tol)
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

    /// The faces of r above the height z (the fillets of a full round of the top of a wall h high, z = h - r).
    std::vector<FaceId> above(const Model<T> &m, SolidId r, T z)
    {
        return faces_where(m, r, [&](const point<T, 3> &p) { return p[2] > z - 1e-9 * (1. + std::abs(z)); });
    }

    /// A closed mesh of r (every edge of its triangles used twice); r written to STEP and read
    /// back as one solid of as many faces, valid, of the same volume within 1e-6. The writer's
    /// approx_tol and knot_tol with the size k of the part (absolute, 1e-5 and 1e-6 by default:
    /// at the size 1e-3 the knot spans of the skins shorter than 1e-6 are removed, which takes
    /// off a slab as thick as the breaks are apart).
    void expect_closed_mesh(const Model<T> &m, SolidId r, T k = 1.)
    {
        const auto msh = mesh(m, ShapeId{r});
        INFO((msh ? std::string("meshed") : msh.error().message));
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
        std::size_t solids = 0, faces = 0;
        T vol = 0.;
        for (auto so : explore<SolidId>(m2, rd->root))
        {
            ++solids, faces += n_faces(m2, so), vol += volume(m2, so);
            CHECK(check(m2, ShapeId{so}).ok());
        }
        CHECK_EQ(solids, 1u);
        CHECK_EQ(faces, n_faces(m, r));
        CHECK_LE(std::abs(vol - volume(m, r)), 1e-6 * std::abs(volume(m, r)));
    }

    EdgeId line(Model<T> &m, const point<T, 3> &a, const point<T, 3> &b)
    {
        return unwrap(make_edge(m, a, b, fixture_tol));
    }

    EdgeId arc(Model<T> &m, const point<T, 3> &c, T r, T a1, T a2)
    {
        return unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{c, Z, X}}, a1, a2)}, fixture_tol));
    }

    /// The prism of height h on the outer chain of edges `outer` (and holes `inner`) of the plane z = 0.
    SolidId prism(Model<T> &m, const std::vector<EdgeId> &outer, const std::vector<std::vector<EdgeId>> &inner, T h)
    {
        MakeFaceOptions<T> mo;
        mo.tol = fixture_tol;
        SweepOptions<T> so;
        so.tol = fixture_tol;
        std::vector<WireId> holes;
        for (const auto &w : inner)
            holes.push_back(unwrap(make_wire(m, w, fixture_tol)));
        const T b = 100. * (1. + h);
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-b, b, -b, b}),
                                        unwrap(make_wire(m, outer, fixture_tol)), holes, mo));
        return explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., h}, so)).shape).front();
    }

    struct Sets
    {
        SolidId solid;
        std::vector<FaceId> f1, mid, f2;
    };

    FilletOptions<T> with_tol(T tol)
    {
        FilletOptions<T> o;
        o.tol = tol;
        return o;
    }

    /// The faces a refusal says to add to the set `name` ("faces1", "middle", "faces2").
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

    /// The refusal of the full round of the sets w: NonGeneric, a part of its message; the model unchanged.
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

    /// The edges of the faces `mid` with the faces `sides`, filleted at radius rad (the advice of a refusal followed).
    BuildResult<SolidId> fillet_edges(Model<T> &m, const Sets &w, T rad, const FilletOptions<T> &o = {})
    {
        std::set<EdgeId> sides;
        for (const auto *set : {&w.f1, &w.f2})
            for (auto f : *set)
                for (auto e : explore<EdgeId>(m, ShapeId{f}))
                    sides.insert(e);
        std::vector<EdgeId> es;
        for (auto f : w.mid)
            for (auto e : explore<EdgeId>(m, ShapeId{f}))
                if (sides.contains(e) && !std::ranges::contains(es, e))
                    es.push_back(e);
        return fillet(m, w.solid, es, rad, o);
    }

    // ---- the stadium wall: the ring between two stadiums about the segment x in [0, L], y = 0,
    // of half widths rho and rho + w, h high (its top the middle, its flanks the sides)
    constexpr T Ls = 2., rho_s = 0.6, Ws = 0.3, Hs = 1.;

    /// The stadium of half width `half` about [x0, x0 + l] (its arcs in quarters: `quarters`).
    std::vector<EdgeId> stadium(Model<T> &m, T k, T x0, T l, T half, bool quarters = false)
    {
        std::vector<EdgeId> r{line(m, {k * x0, -k * half, 0.}, {k * (x0 + l), -k * half, 0.})};
        if (quarters)
            r.push_back(arc(m, {k * (x0 + l), 0., 0.}, k * half, -pi / 2., 0.)), r.push_back(arc(m, {k * (x0 + l), 0., 0.}, k * half, 0., pi / 2.));
        else
            r.push_back(arc(m, {k * (x0 + l), 0., 0.}, k * half, -pi / 2., pi / 2.));
        r.push_back(line(m, {k * (x0 + l), k * half, 0.}, {k * x0, k * half, 0.}));
        if (quarters)
            r.push_back(arc(m, {k * x0, 0., 0.}, k * half, pi / 2., pi)), r.push_back(arc(m, {k * x0, 0., 0.}, k * half, pi, 3. * pi / 2.));
        else
            r.push_back(arc(m, {k * x0, 0., 0.}, k * half, pi / 2., 3. * pi / 2.));
        return r;
    }

    /// The stadium wall at the scale k, its outer arcs moved out along x by delta (`delta`: breaks of F2 delta away from those of F1).
    Sets stadium_wall(Model<T> &m, T k = 1., T delta = 0., bool quarters = false)
    {
        Sets r{prism(m, stadium(m, k, -delta, Ls + 2. * delta, rho_s + Ws, quarters), {stadium(m, k, 0., Ls, rho_s, quarters)}, k * Hs), {}, {}, {}};
        auto dist = [&](const point<T, 3> &p) { return std::hypot(p[0] / k - std::clamp(p[0] / k, 0., Ls), p[1] / k); };
        for (auto f : explore<FaceId>(m, ShapeId{r.solid}))
        {
            if (n_heights(m, f) != 2)
                continue;
            bool inner = true;
            for (auto v : explore<VertexId>(m, ShapeId{f}))
                inner = inner && std::abs(dist(m.vertex(v).pnt) - rho_s) < 1e-9;
            (inner ? r.f1 : r.f2).push_back(f);
        }
        r.mid = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - k * Hs) < 1e-12 * k; });
        return r;
    }

    /// The volume a full round of the concentric stadium wall takes off (Pappus: the centroid of the section in the middle of the wall).
    /// The stadium wall given at the scale k, concentric (closed form: two stadiums).
    T stadium_given(T k = 1., T delta = 0.)
    {
        auto area = [](T a, T l) { return 2. * a * l + pi * a * a; };
        return k * k * k * Hs * (area(rho_s + Ws, Ls + 2. * delta) - area(rho_s, Ls));
    }

    T stadium_taken(T k = 1.)
    {
        const T r = Ws / 2.;
        return k * k * k * r * r * taken_over_r2 * (2. * Ls + 2. * pi * (rho_s + Ws / 2.));
    }
}

TEST(tests_brep_full_round_chain_loops, stadium_wall)
{
    // the scenario of PR 7b: the stadium wall, its inner flank (4 faces), its top (a ring), its
    // outer flank (4 faces); a full round all round: 13 faces, two cylinders and two halves of
    // tori, the joints G1; the volume taken off in closed form
    for (const bool swapped : {false, true})
    {
        INFO((swapped ? "sides swapped" : "inner flank first"));
        Model<T> m;
        auto w = stadium_wall(m);
        ASSERT_EQ(w.f1.size(), 4u);
        ASSERT_EQ(w.mid.size(), 1u);
        ASSERT_EQ(w.f2.size(), 4u);
        if (swapped)
            std::swap(w.f1, w.f2);
        const auto o = with_tol(1e-7);
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        CHECK_EQ(n_faces(m, *r), 13u);
        CHECK_EQ(faces_on<CylindricalSurface<T>>(m, *r).size(), 6u); // (the half cylinders of the flanks, the two fillets along the straight parts)
        CHECK_EQ(faces_on<ToroidalSurface<T>>(m, *r).size(), 2u);
        const auto fillets = above(m, *r, Hs - Ws / 2.);
        CHECK_EQ(fillets.size(), 4u);
        CHECK_EQ(expect_tangent(m, *r, fillets, o.angular_tol), 4u);
        const T taken = stadium_given() - volume(m, *r);
        MESSAGE("stadium wall: taken " << std::setprecision(12) << taken << ", closed form " << stadium_taken() << ", gap " << taken - stadium_taken());
        CHECK_LT(std::abs(taken - stadium_taken()), 1e-9);
        expect_closed_mesh(m, *r);
    }
}

TEST(tests_brep_full_round_chain_loops, stadium_variants)
{
    // the arcs in quarters (6 / 1 / 6): the same solid as 4 / 1 / 4 (the quarters of one torus
    // merged); the top cut across both straight parts (4 / 2 / 4): the same solid (the fillets
    // on one cylinder merged across the cut)
    for (int kind : {0, 1})
    {
        INFO((kind == 0 ? "arcs in quarters" : "top cut in two"));
        Model<T> m;
        auto w = stadium_wall(m, 1., 0., kind == 0);
        if (kind == 1)
        {
            // (the top cut along x = Ls / 2, across both straight parts)
            const auto top = w.mid.front();
            const auto &srf = *m.face(top).surface;
            std::vector<FaceCut<T>> cuts;
            for (const T sgn : {-1., 1.})
            {
                const point<T, 3> a{Ls / 2., sgn * rho_s, Hs}, b{Ls / 2., sgn * (rho_s + Ws), Hs};
                const auto e = line(m, a, b);
                const auto &ed = m.edge(e);
                const auto ua = extrema_surf_pnt(srf, a, 1e-12, std::array<std::size_t, 2>{20, 20});
                const auto ub = extrema_surf_pnt(srf, b, 1e-12, std::array<std::size_t, 2>{20, 20});
                cuts.push_back({e, std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{{ua[0], ua[1]}, {ub[0], ub[1]}}, std::vector<T>{ed.u1, ed.u1, ed.u2, ed.u2}, 1)});
            }
            (void)unwrap(split_face(m, top, cuts, fixture_tol));
            w.mid = faces_where(m, w.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - Hs) < 1e-12; });
            REQUIRE_EQ(w.mid.size(), 2u);
        }
        else
            REQUIRE_EQ(w.f1.size(), 6u);
        const auto o = with_tol(1e-7);
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        const auto fillets = above(m, *r, Hs - Ws / 2.);
        MESSAGE("fillets " << fillets.size() << ", faces " << n_faces(m, *r));
        CHECK_GE(expect_tangent(m, *r, fillets, o.angular_tol), 4u);
        const T taken = stadium_given() - volume(m, *r);
        MESSAGE("taken " << std::setprecision(12) << taken << ", gap " << taken - stadium_taken());
        CHECK_LT(std::abs(taken - stadium_taken()), 1e-9);
        expect_closed_mesh(m, *r);
    }
}

namespace
{
    // ---- the plate with rounded corners: a x b, its corners rounded at rc, t thick; its rim the
    // middle (4 planes and 4 quarters of cylinders), its top and bottom the sides
    constexpr T Ap = 4., Bp = 2., Rc = 0.5, Tp = 0.2;

    Sets plate(Model<T> &m, T k = 1.)
    {
        const T xa = (Ap / 2. - Rc) * k, yb = (Bp / 2. - Rc) * k, a = Ap / 2. * k, b = Bp / 2. * k, rc = Rc * k;
        const std::vector<EdgeId> es{line(m, {-xa, -b, 0.}, {xa, -b, 0.}), arc(m, {xa, -yb, 0.}, rc, -pi / 2., 0.),
                                     line(m, {a, -yb, 0.}, {a, yb, 0.}),   arc(m, {xa, yb, 0.}, rc, 0., pi / 2.),
                                     line(m, {xa, b, 0.}, {-xa, b, 0.}),   arc(m, {-xa, yb, 0.}, rc, pi / 2., pi),
                                     line(m, {-a, yb, 0.}, {-a, -yb, 0.}), arc(m, {-xa, -yb, 0.}, rc, pi, 3. * pi / 2.)};
        Sets r{prism(m, es, {}, Tp * k), {}, {}, {}};
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - Tp * k) < 1e-12 * k; });
        r.f2 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2]) < 1e-12 * k; });
        for (auto f : explore<FaceId>(m, ShapeId{r.solid}))
            if (n_heights(m, f) == 2)
                r.mid.push_back(f);
        return r;
    }

    /// The distance from the middle face of the centroid of the section a full round of radius r takes off.
    T centroid_in(T r)
    {
        return r * (5. / 3. - pi / 2.) / taken_over_r2;
    }

    /// A disc of radius R, t thick, its rim in two halves of a cylinder (`halves`) or one.
    Sets disc(Model<T> &m, T R, T t, bool halves)
    {
        std::vector<EdgeId> es;
        if (halves)
            es = {arc(m, {0., 0., 0.}, R, 0., pi), arc(m, {0., 0., 0.}, R, pi, 2. * pi)};
        else
            es = {unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(R, R, ax2<T, 3>{{{0., 0., 0.}, Z, X}})}, fixture_tol))};
        Sets r{prism(m, es, {}, t), {}, {}, {}};
        r.f1 = faces_where(m, r.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - t) < 1e-12; });
        r.f2 = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[2]) < 1e-12; });
        r.mid = faces_on<CylindricalSurface<T>>(m, r.solid);
        return r;
    }
}

TEST(tests_brep_full_round_chain_loops, plate_rim)
{
    // the rim of a plate with rounded corners (1 / 8 / 1): four cylinders and four quarters of
    // tori, the top and the bottom each cut along the whole of their wire; Pappus
    Model<T> m;
    const auto w = plate(m);
    REQUIRE_EQ(w.mid.size(), 8u);
    const auto o = with_tol(1e-7);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
    INFO((r ? std::string("built") : r.error().message));
    REQUIRE(r.has_value());
    expect_valid(m, *r);
    CHECK_EQ(n_faces(m, *r), 10u);
    CHECK_EQ(faces_on<CylindricalSurface<T>>(m, *r).size(), 4u);
    CHECK_EQ(faces_on<ToroidalSurface<T>>(m, *r).size(), 4u);
    std::vector<FaceId> fillets = faces_on<CylindricalSurface<T>>(m, *r);
    for (auto f : faces_on<ToroidalSurface<T>>(m, *r))
        fillets.push_back(f);
    CHECK_EQ(expect_tangent(m, *r, fillets, o.angular_tol), 8u);
    const T rr = Tp / 2.;
    const T taken = rr * rr * taken_over_r2 * (2. * (Ap - 2. * Rc) + 2. * (Bp - 2. * Rc) + 2. * pi * (Rc - centroid_in(rr)));
    const T given = Tp * (Ap * Bp - (4. - pi) * Rc * Rc);
    MESSAGE("plate rim: taken " << std::setprecision(12) << given - volume(m, *r) << ", closed form " << taken << ", gap " << given - volume(m, *r) - taken);
    CHECK_LT(std::abs(given - volume(m, *r) - taken), 1e-9);
    expect_closed_mesh(m, *r);
}

TEST(tests_brep_full_round_chain_loops, disc_rim_in_two_halves)
{
    // the rim of a disc in two halves of a cylinder (1 / 2 / 1): the same solid as the rim in one
    // face (PR 4), its torus in one face or two halves of it (decision 4 of PR 7b)
    const T R = 1., t = 0.3;
    Model<T> m;
    const auto w = disc(m, R, t, true);
    REQUIRE_EQ(w.mid.size(), 2u);
    const auto o = with_tol(1e-7);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
    INFO((r ? std::string("built") : r.error().message));
    REQUIRE(r.has_value());
    expect_valid(m, *r);
    const auto tori = faces_on<ToroidalSurface<T>>(m, *r);
    MESSAGE("disc in two halves: " << n_faces(m, *r) << " faces, " << tori.size() << " tori");
    CHECK_GE(tori.size(), 1u);
    CHECK_LE(tori.size(), 2u);
    CHECK_EQ(n_faces(m, *r), 2u + tori.size());
    Model<T> m1;
    const auto w1 = disc(m1, R, t, false);
    const auto r1 = unwrap(fillet_full_round(m1, w1.solid, w1.f1, w1.mid, w1.f2, o));
    MESSAGE("volume against the rim in one face: " << volume(m, *r) - volume(m1, r1));
    CHECK_LT(std::abs(volume(m, *r) - volume(m1, r1)), 1e-9);
    const T rr = t / 2.;
    CHECK_LT(std::abs(pi * R * R * t - volume(m, *r) - rr * rr * taken_over_r2 * 2. * pi * (R - centroid_in(rr))), 1e-8);
    expect_closed_mesh(m, *r);
}

TEST(tests_brep_full_round_chain_loops, given_in_part)
{
    // the stadium wall, a plane on each side: refused as a set given in part, the six faces to
    // add named (it was "round a loop" twice, with no reason); added as it says, built
    Model<T> m;
    const auto w = stadium_wall(m);
    auto plane = [&](const std::vector<FaceId> &fs) {
        for (auto f : fs)
            if (dynamic_cast<const Plane<T> *>(m.face(f).surface.get()))
                return std::vector<FaceId>{f};
        return std::vector<FaceId>{};
    };
    for (const bool lists : {true, false})
    {
        Sets part{w.solid, plane(w.f1), w.mid, plane(w.f2)};
        // (one face each: the path of one face; sets: the chain)
        if (lists)
            part.f1.push_back(part.f1.front());
        const auto res = refused(m, part, "go on tangentially past the faces given");
        CHECK_EQ(res.error().reason, RefusalReason::PartialChain);
        CHECK_EQ(res.error().message.find("round a loop"), std::string::npos);
        CHECK_EQ(res.error().shapes.size(), 6u);
        auto x = part;
        for (auto f : to_add(res.error().message, "faces1"))
            x.f1.push_back(f);
        for (auto f : to_add(res.error().message, "faces2"))
            x.f2.push_back(f);
        const auto r = fillet_full_round(m, x.solid, x.f1, x.mid, x.f2);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        CHECK_EQ(n_faces(m, *r), 13u);
    }
}

namespace
{
    constexpr T Ri = 0.6, Ro = 0.9, Ht = 1.;

    /// The end of a tube (Ri, Ro, Ht high): each flank closed by its seam at `seam` (radians),
    /// or in faces broken at the angles `breaks`; its top the middle; the inner flank faces1.
    Sets tube(Model<T> &m, const std::vector<T> &inner_breaks, T inner_seam, const std::vector<T> &outer_breaks, T outer_seam)
    {
        auto circle = [&](T r, const std::vector<T> &breaks, T seam) {
            std::vector<EdgeId> es;
            if (breaks.empty())
                es.push_back(unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{{0., 0., 0.}, Z, {std::cos(seam), std::sin(seam), 0.}}})}, fixture_tol)));
            else
                for (std::size_t i = 0; i < breaks.size(); ++i)
                    es.push_back(arc(m, {0., 0., 0.}, r, breaks[i], i + 1 < breaks.size() ? breaks[i + 1] : breaks.front() + 2. * pi));
            return es;
        };
        Sets w{prism(m, circle(Ro, outer_breaks, outer_seam), {circle(Ri, inner_breaks, inner_seam)}, Ht), {}, {}, {}};
        w.mid = faces_where(m, w.solid, [&](const point<T, 3> &p) { return std::abs(p[2] - Ht) < 1e-12; });
        for (auto f : faces_on<CylindricalSurface<T>>(m, w.solid))
            (std::abs(static_cast<const CylindricalSurface<T> &>(*m.face(f).surface).radius() - Ri) < 1e-9 ? w.f1 : w.f2).push_back(f);
        return w;
    }

    /// The volume a full round takes off the end of the tube (Pappus: the centroid in the middle of the wall).
    T tube_taken()
    {
        const T r = (Ro - Ri) / 2.;
        return r * r * taken_over_r2 * 2. * pi * (Ri + r);
    }

    T tube_given()
    {
        return pi * (Ro * Ro - Ri * Ri) * Ht;
    }

    /// The end of the tube w built (its flank given first `closed_first`): one torus, the volume taken off in closed form.
    void expect_tube_end(Model<T> &m, const Sets &w, const std::string &what)
    {
        INFO(what);
        const auto o = with_tol(1e-7);
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        const auto tori = faces_on<ToroidalSurface<T>>(m, *r);
        MESSAGE(what << ": " << n_faces(m, *r) << " faces, " << tori.size() << " tori, taken " << std::setprecision(12) << tube_given() - volume(m, *r) << " (closed form "
                     << tube_taken() << ")");
        CHECK_EQ(n_faces(m, *r), 1u + w.f1.size() + w.f2.size() + tori.size());
        CHECK_GE(tori.size(), 1u);
        CHECK_LT(std::abs(tube_given() - volume(m, *r) - tube_taken()), 1e-8);
        const auto kp_tori = expect_tangent(m, *r, tori, o.angular_tol);
        (void)kp_tori;
        expect_closed_mesh(m, *r);
    }
}

TEST(tests_brep_full_round_chain_loops, tube_end)
{
    // the end of a tube whose flanks are in faces or closed by their seams elsewhere: a flank
    // closed, the other in two faces, in both orders (the closed one taken first: the loop starts
    // on its seam); both in faces, their breaks apart; one torus, the volume of the closed form
    {
        Model<T> m;
        expect_tube_end(m, tube(m, {}, 0., {pi / 2., 3. * pi / 2.}, 0.), "inner closed (seam at 0), outer in two (90, 270)");
    }
    {
        Model<T> m;
        auto w = tube(m, {0., pi}, 0., {}, pi / 4.);
        expect_tube_end(m, w, "inner in two (0, 180), outer closed (seam at 45)");
        std::swap(w.f1, w.f2);
        expect_tube_end(m, w, "outer closed (seam at 45) given first, inner in two (0, 180)");
    }
    {
        Model<T> m;
        auto w = tube(m, {}, 0., {pi / 2., 3. * pi / 2.}, 0.);
        std::swap(w.f1, w.f2);
        expect_tube_end(m, w, "outer in two (90, 270) given first, inner closed (seam at 0)");
    }
    {
        Model<T> m;
        expect_tube_end(m, tube(m, {0., pi}, 0., {pi / 6., 5. * pi / 6., 3. * pi / 2.}, 0.), "inner in two (0, 180), outer in three (30, 150, 270)");
    }
}

namespace
{
    /// What a solid keeps of the tolerances: the largest sine between two faces nearly tangent
    /// along an edge (under 1e-2 at its middle), over 65 points; the largest gap between an end
    /// of an edge and its vertex.
    struct Kept
    {
        T turn{}, gap{};
    };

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
                const auto na = sv.outward(us[0], *m.face(us[0]).surface, pa->value(u)), nb = sv.outward(us[1], *m.face(us[1]).surface, pb->value(u));
                return na * nb > 0. ? norm(cross(na, nb)) : 1.;
            };
            if (!(sine((ed.u1 + ed.u2) / 2.) < 1e-2))
                continue;
            for (int i = 0; i < 65; ++i)
                k.turn = std::max(k.turn, sine(ed.u1 + (ed.u2 - ed.u1) * (T(i) + 0.5) / 65.));
        }
        return k;
    }

    /// The advice of a refusal followed: tol (and approx_tol) lowered as it says.
    FilletOptions<T> lowered(const std::string &msg, FilletOptions<T> o)
    {
        const auto at = msg.find("lower tol under ");
        REQUIRE(at != std::string::npos);
        o.tol = std::stod(msg.substr(at + 16)) * 0.95;
        if (const auto ap = msg.find("approx_tol under "); ap != std::string::npos)
            o.approx_tol = std::stod(msg.substr(ap + 17)) * 0.95;
        return o;
    }
}

TEST(tests_brep_full_round_chain_loops, stadium_off_centre)
{
    // the stadium wall whose outer arcs are moved out along x by delta = 0.05 and 0.1 (its
    // outer flank not concentric: the breaks of F2 delta away from those of F1): the fillets in a
    // chain, G1; the volume between that of the concentric wall and that of a wall wider by delta
    for (const T delta : {0.05, 0.1})
    {
        INFO("delta " << delta);
        Model<T> m;
        const auto w = stadium_wall(m, 1., delta);
        auto o = with_tol(1e-7);
        auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        if (!r)
        {
            MESSAGE("refused: " << r.error().message);
            o = lowered(r.error().message, o);
            r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        }
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        const auto kp = kept(m, *r);
        CHECK_LE(kp.turn, o.angular_tol);
        CHECK_LE(kp.gap, 3. * o.tol + o.approx_tol);
        const T taken = stadium_given(1., delta) - volume(m, *r), wider = stadium_taken() * std::pow(1. + delta / Ws, 2.) * (1. + delta / Ls);
        MESSAGE(std::format("delta {:g}: {} faces, taken {:.10f} (concentric {:.10f}, wider {:.10f}), turn {:.2g}, vertex gap {:.2g}", delta, n_faces(m, *r), taken,
                            stadium_taken(), wider, kp.turn, kp.gap));
        CHECK_GT(taken, stadium_taken());
        CHECK_LT(taken, wider);
        expect_closed_mesh(m, *r);
    }
}

TEST(tests_brep_full_round_chain_loops, stadium_breaks_near_one_another)
{
    // the stadium wall whose outer arcs are moved out by delta from 0.1 to 1000 tol (the breaks
    // of F2 delta away from those of F1 along the guide), at tol 1e-6 and 1e-5 and the scales
    // 1e-3, 1, 1e3 (tol with it): built within the tolerances, or refused saying what to do,
    // done once, built within them; or refused after the advice with a lune (`limits.md`). The
    // volume between that of the concentric wall and that of a wall wider by delta
    std::map<std::string, int> outcome;
    for (T k : {1e-3, 1., 1e3})
        for (T tol : {1e-6, 1e-5})
            for (T f : {0.1, 1., 10., 100., 1000.})
            {
                INFO("scale " << k << ", tol " << tol << ", delta " << f << " tol");
                Model<T> m;
                const T t = tol * k;
                fixture_tol = t / 100.;
                const auto w = stadium_wall(m, k, f * t / k);
                FilletOptions<T> o;
                o.tol = t;
                o.approx_tol = 1e-5 * k;
                auto res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
                std::string how = "built";
                if (!res)
                {
                    const auto first = res.error().message;
                    INFO(first);
                    o = lowered(first, o);
                    how = "lowered";
                    res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
                    if (!res)
                        MESSAGE(first << " | then: " << res.error().message);
                    if (!res && res.error().message.find("lune") != std::string::npos)
                    {
                        ++outcome["lune"];
                        MESSAGE(std::format("k {:g} tol {:g} delta {:g} tol: lune", k, t, f));
                        continue;
                    }
                }
                REQUIRE(res.has_value());
                expect_valid(m, *res);
                const auto kp = kept(m, *res);
                CHECK_LE(kp.turn, o.angular_tol);
                CHECK_LE(kp.gap, 3. * o.tol + o.approx_tol);
                for (auto g : explore<FaceId>(m, ShapeId{*res}))
                    CHECK_FALSE(full_round_detail::narrow_of(m, g, o.tol).has_value());
                const T taken = (stadium_given(k, f * t / k) - volume(m, *res)) / (k * k * k);
                const T d = f * t / k, wider = stadium_taken() * std::pow(1. + d / Ws, 2.) * (1. + d / Ls);
                CHECK_GE(taken, stadium_taken() - 10. * t / k);
                CHECK_LE(taken, wider + 10. * t / k);
                expect_closed_mesh(m, *res, k);
                ++outcome[how];
                MESSAGE(std::format("k {:g} tol {:g} delta {:g} tol: {}, turn {:.2g}, vertex gap {:.2g} tol, taken over the concentric wall by {:.2g}", k, t, f, how,
                                    kp.turn, kp.gap / o.tol, taken - stadium_taken()));
            }
    for (const auto &[how, n] : outcome)
        MESSAGE(how << ": " << n);
    fixture_tol = 1e-7;
}

TEST(tests_brep_full_round_chain_loops, geometry_of_sets)
{
    // full_round_geometry on sets: one EdgeBlend per piece, in the order of the chain, the model
    // unchanged; the pieces of the stadium wall: two cylinders and two tori, each on its edge of
    // the guide, its range that edge; one face each: the one of the overload of one face each
    Model<T> m;
    const auto w = stadium_wall(m);
    const auto before = census(m);
    const auto gs = full_round_geometry(m, w.solid, w.f1, w.mid, w.f2);
    INFO((gs ? std::string("found") : gs.error().message));
    REQUIRE(gs.has_value());
    CHECK_EQ(census(m), before);
    REQUIRE_EQ(gs->size(), 4u);
    std::size_t cylinders = 0, tori = 0;
    for (const auto &g : *gs)
    {
        REQUIRE(g.surface);
        CHECK(g.exact);
        cylinders += dynamic_cast<const CylindricalSurface<T> *>(g.surface.get()) != nullptr;
        tori += dynamic_cast<const ToroidalSurface<T> *>(g.surface.get()) != nullptr;
        const auto &ed = m.edge(g.edge);
        CHECK(std::ranges::contains(explore<EdgeId>(m, ShapeId{w.mid.front()}), g.edge));
        CHECK_LE(std::abs(std::min(g.t1, g.t2) - ed.u1), 1e-12);
        CHECK_LE(std::abs(std::max(g.t1, g.t2) - ed.u2), 1e-12);
    }
    CHECK_EQ(cylinders, 2u);
    CHECK_EQ(tori, 2u);
    // (consecutive pieces joined: the end of one at the start of the next, round the loop)
    for (std::size_t i = 0; i < gs->size(); ++i)
    {
        const auto &a = (*gs)[i], &b = (*gs)[(i + 1) % gs->size()];
        const auto &ea = m.edge(a.edge), &eb = m.edge(b.edge);
        const bool shared = ea.v1 == eb.v1 || ea.v1 == eb.v2 || ea.v2 == eb.v1 || ea.v2 == eb.v2;
        CHECK(shared);
    }
    // (a set given in part: PartialChain, the faces to add named)
    const auto part = full_round_geometry(m, w.solid, std::vector<FaceId>{w.f1.front()}, w.mid, w.f2);
    REQUIRE_FALSE(part.has_value());
    CHECK_EQ(part.error().reason, RefusalReason::PartialChain);
    CHECK_EQ(to_add(part.error().message, "faces1").size(), 3u);
    // (one face each: the EdgeBlend of the overload of one face each)
    Model<T> m1;
    const auto d = disc(m1, 1., 0.3, false);
    const auto one = full_round_geometry(m1, d.solid, d.f1, d.mid, d.f2);
    REQUIRE(one.has_value());
    REQUIRE_EQ(one->size(), 1u);
    const auto g1 = unwrap(full_round_geometry(m1, d.solid, d.f1.front(), d.mid.front(), d.f2.front()));
    CHECK_EQ(one->front().edge, g1.edge);
    CHECK(dynamic_cast<const ToroidalSurface<T> *>(one->front().surface.get()));
}

TEST(tests_brep_full_round_chain_loops, sets_completed)
{
    // full_round_sets: from a plane of each flank and the top of the stadium wall, the four
    // faces of each flank, the given first; the full round of the sets completed built; the
    // model unchanged; an end face not added (the rounded end of a rib)
    Model<T> m;
    const auto w = stadium_wall(m);
    auto plane = [&](const std::vector<FaceId> &fs) {
        for (auto f : fs)
            if (dynamic_cast<const Plane<T> *>(m.face(f).surface.get()))
                return std::vector<FaceId>{f};
        return std::vector<FaceId>{};
    };
    const auto p1 = plane(w.f1), p2 = plane(w.f2);
    const auto before = census(m);
    const auto sets = full_round_sets(m, w.solid, p1, w.mid, p2);
    REQUIRE(sets.has_value());
    CHECK_EQ(census(m), before);
    const auto &[f1, mid, f2] = *sets;
    CHECK_EQ(f1.size(), 4u);
    CHECK_EQ(mid.size(), 1u);
    CHECK_EQ(f2.size(), 4u);
    CHECK_EQ(f1.front(), p1.front());
    CHECK_EQ(std::set<FaceId>(f1.begin(), f1.end()), std::set<FaceId>(w.f1.begin(), w.f1.end()));
    CHECK_EQ(std::set<FaceId>(f2.begin(), f2.end()), std::set<FaceId>(w.f2.begin(), w.f2.end()));
    const auto r = fillet_full_round(m, w.solid, f1, mid, f2);
    REQUIRE(r.has_value());
    expect_valid(m, *r);
    // (complete already: the same)
    const auto again = unwrap(full_round_sets(m, w.solid, f1, mid, f2));
    CHECK_EQ(again[0], f1);
    CHECK_EQ(again[2], f2);
    // (a dead face: InvalidId)
    const auto bad = full_round_sets(m, w.solid, std::vector<FaceId>{FaceId{}}, mid, f2);
    REQUIRE_FALSE(bad.has_value());
    CHECK_EQ(bad.error().code, BuildErrc::InvalidId);
}

namespace
{
    /// A rib 3 long along x, W wide, H high; its end at x = 3 cut along the vertical through y = 0 (`cut_end`).
    constexpr T Wr = 0.5, Hr = 1.;

    Sets rib(Model<T> &m, const std::vector<EdgeId> &outline)
    {
        Sets r{prism(m, outline, {}, Hr), {}, {}, {}};
        r.f1 = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[1] + Wr / 2.) < 1e-12; });
        r.f2 = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[1] - Wr / 2.) < 1e-12; });
        r.mid = faces_where(m, r.solid, [](const point<T, 3> &p) { return std::abs(p[2] - Hr) < 1e-12; });
        return r;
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

    /// The face of s holding the middle of the segment pq, cut along it.
    void cut(Model<T> &m, SolidId s, const point<T, 3> &p, const point<T, 3> &q)
    {
        const auto f = face_near(m, s, 0.5 * (p + q));
        REQUIRE(f.valid());
        const auto &srf = *m.face(f).surface;
        const auto e = unwrap(make_edge(m, unwrap(make_vertex(m, p, fixture_tol)), unwrap(make_vertex(m, q, fixture_tol)), fixture_tol));
        const auto &ed = m.edge(e);
        const auto a = extrema_surf_pnt(srf, p, 1e-12, std::array<std::size_t, 2>{20, 20});
        const auto b = extrema_surf_pnt(srf, q, 1e-12, std::array<std::size_t, 2>{20, 20});
        (void)unwrap(split_face(m, f,
                                std::vector<FaceCut<T>>{{e, std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{{a[0], a[1]}, {b[0], b[1]}},
                                                                                            std::vector<T>{ed.u1, ed.u1, ed.u2, ed.u2}, 1)}},
                                fixture_tol));
    }
}

TEST(tests_brep_full_round_chain_loops, end_in_several_faces)
{
    // an end of the middle in several faces that is not a rounded end, cut by each in turn (PR 7c;
    // PR 7b refused it, naming the faces): a flat end cut in two coplanar faces, the volume of the
    // end in one face, unified too; a prow (two planes in a V), and the fillet of its edges
    const T y = Wr / 2.;
    {
        Model<T> m;
        auto w = rib(m, {line(m, {0., -y, 0.}, {3., -y, 0.}), line(m, {3., -y, 0.}, {3., y, 0.}), line(m, {3., y, 0.}, {0., y, 0.}), line(m, {0., y, 0.}, {0., -y, 0.})});
        cut(m, w.solid, {3., 0., 0.}, {3., 0., Hr});
        const auto ends = faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[0] - 3.) < 1e-12; });
        REQUIRE_EQ(ends.size(), 2u);
        const auto res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_valid(m, *res);
        CHECK_LT(std::abs(3. * Wr * Hr - volume(m, *res) - y * y * taken_over_r2 * 3.), 1e-8);
        auto uses = m.shell(m.solid(w.solid).outer).faces;
        (void)unify_faces(m, uses, 1e-6);
        w = Sets{w.solid,
                 faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[1] + Wr / 2.) < 1e-12; }),
                 faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[2] - Hr) < 1e-12; }),
                 faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[1] - Wr / 2.) < 1e-12; })};
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        CHECK_LT(std::abs(3. * Wr * Hr - volume(m, *r) - y * y * taken_over_r2 * 3.), 1e-8);
    }
    {
        Model<T> m;
        const auto w = rib(m, {line(m, {0., -y, 0.}, {2., -y, 0.}), line(m, {2., -y, 0.}, {2.4, 0., 0.}), line(m, {2.4, 0., 0.}, {2., y, 0.}), line(m, {2., y, 0.}, {0., y, 0.}),
                               line(m, {0., y, 0.}, {0., -y, 0.})});
        const auto res = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_valid(m, *res);
        const auto r = fillet_edges(m, w, 0.49 * y);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
    }
}

TEST(tests_brep_full_round_chain_loops, stopped)
{
    // the stop of a full round round a loop: asked before it starts, at its first stop point,
    // halfway and at its last, Cancelled, the model as it was; not asked, built
    Model<T> m;
    const auto w = stadium_wall(m);
    const auto before = census(m);
    std::size_t calls = 0;
    FilletOptions<T> o;
    o.stop = [&] {
        ++calls;
        return false;
    };
    REQUIRE(fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o).has_value());
    REQUIRE_GT(calls, 2u);
    MESSAGE("stadium wall: " << calls << " stop points");
    Model<T> m2;
    const auto w2 = stadium_wall(m2);
    const auto before2 = census(m2);
    for (const std::size_t k : {std::size_t{1}, calls / 2, calls})
    {
        INFO("stopped from the stop point " << k);
        std::size_t c = 0;
        FilletOptions<T> os;
        os.stop = [&] { return ++c >= k; };
        const auto r = fillet_full_round(m2, w2.solid, w2.f1, w2.mid, w2.f2, os);
        REQUIRE_FALSE(r.has_value());
        CHECK_EQ(r.error().code, BuildErrc::Cancelled);
        CHECK_EQ(census(m2), before2);
    }
    (void)before;
}

namespace
{
    /// A wall on the arcs of the circles of radii ri and ro (z = 0 to 1), from a0 to a1 (radians;
    /// round the whole turn when a1 = a0 + 2 pi, ends on radial planes otherwise), the inner flank
    /// broken at `inner` and the outer at `outer`; its top the middle, the inner flank faces1.
    Sets arc_wall(Model<T> &m, T ri, T ro, const std::vector<T> &inner, const std::vector<T> &outer, T a0, T a1)
    {
        const bool ring = std::abs(a1 - a0 - 2. * pi) < 1e-12;
        auto chain = [&](T r, std::vector<T> cuts) {
            std::vector<EdgeId> es;
            if (ring)
                cuts.push_back(cuts.front() + 2. * pi);
            else
                cuts.insert(cuts.begin(), a0), cuts.push_back(a1);
            for (std::size_t i = 0; i + 1 < cuts.size(); ++i)
                es.push_back(arc(m, {0., 0., 0.}, r, cuts[i], cuts[i + 1]));
            return es;
        };
        const auto at = [](T r, T a) { return point<T, 3>{r * std::cos(a), r * std::sin(a), 0.}; };
        Sets w;
        if (ring)
            w.solid = prism(m, chain(ro, outer), {chain(ri, inner)}, 1.);
        else
        {
            auto es = chain(ro, outer);
            es.push_back(line(m, at(ro, a1), at(ri, a1)));
            auto in = chain(ri, inner);
            std::ranges::reverse(in);
            es.insert(es.end(), in.begin(), in.end());
            es.push_back(line(m, at(ri, a0), at(ro, a0)));
            w.solid = prism(m, es, {}, 1.);
        }
        w.mid = faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[2] - 1.) < 1e-12; });
        for (auto f : faces_on<CylindricalSurface<T>>(m, w.solid))
            (std::abs(static_cast<const CylindricalSurface<T> &>(*m.face(f).surface).radius() - ri) < 1e-9 ? w.f1 : w.f2).push_back(f);
        return w;
    }
}

TEST(tests_brep_full_round_chain_loops, fillets_merged_within_their_window)
{
    // the fillets of a ring whose breaks are 1e-5 rad apart (the outer radius 0.6 + 0.3, one ulp
    // under 0.9), built at the tolerance the refusal advises, and of an open arc of that wall:
    // the fillets merged on one torus keep their pcurves within the window of the torus (they
    // were read 4e-6 off their edges, `check` false, code review of PR 7b)
    const std::vector<T> breaks{0., 2.0944, 4.18879};
    auto moved = [&](T d) {
        auto r = breaks;
        for (auto &x : r)
            x += d;
        return r;
    };
    struct Case
    {
        std::string what;
        T d, tol, a0, a1;
    };
    for (const auto &c : {Case{"ring, breaks 1e-5 rad apart, tol 2.97e-8", 1e-5, 2.97e-8, 0., 2. * pi},
                          Case{"ring, breaks 1.5e-5 rad apart, tol 2e-8", 1.5e-5, 2e-8, 0., 2. * pi},
                          Case{"open arc from -1 to 5.5 rad, breaks 1e-5 rad apart, tol 5e-8", 1e-5, 5e-8, -1., 5.5}})
    {
        INFO(c.what);
        Model<T> m;
        const auto w = arc_wall(m, 0.6, 0.6 + 0.3, breaks, moved(c.d), c.a0, c.a1);
        FilletOptions<T> o;
        o.tol = c.tol;
        o.approx_tol = 1e-5;
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        MESSAGE(c.what << ": " << n_faces(m, *r) << " faces, " << faces_on<ToroidalSurface<T>>(m, *r).size() << " tori");
        // (the advice of the refusal that guards it, followed on the ring: the edges filleted; on
        // the open arc the fillet of the edges runs off a face 6e-6 wide, `limits.md`)
        if (c.a0 != 0.)
            continue;
        // (what is promised whatever the number of tori: the volume of the closed form, decision 4)
        CHECK_LT(std::abs(tube_given() - volume(m, *r) - tube_taken()), 1e-8);
        const auto e = fillet_edges(m, w, 0.149);
        INFO((e ? std::string("built") : e.error().message));
        REQUIRE(e.has_value());
        expect_valid(m, *e);
    }
    // (the open arc at tol 1e-6, 1e-7: refused, never advising the fillet of the edges, which is
    // refused there (a contact runs off a face 6e-6 wide); its advice followed, built; second code
    // review of PR 7b)
    for (const T tol : {1e-6, 1e-7})
    {
        INFO("open arc, tol " << tol);
        Model<T> m;
        const auto w = arc_wall(m, 0.6, 0.6 + 0.3, breaks, moved(1e-5), -1., 5.5);
        FilletOptions<T> o;
        o.tol = tol;
        o.approx_tol = 1e-5;
        auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        for (int k = 0; k < 3 && !r; ++k)
        {
            MESSAGE(r.error().message);
            CHECK_EQ(r.error().message.find("fillet the edges"), std::string::npos);
            o = lowered(r.error().message, o);
            r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        }
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
    }
}

TEST(tests_brep_full_round_chain_loops, torus_windows_kept_to_their_faces)
{
    // the stadium wall whose outer arcs are moved out by 0.1 to 1000 tol, built (at the tol advised
    // where refused): the fillets
    // of the pieces merged on each torus keep a window about their faces, half a turn each way
    // (the merges took a rounding of the pcurves, 4e-16 to 1e-14 past the window, for an
    // overshoot and widened it to a whole period, second code review of PR 7b)
    std::size_t seen = 0;
    for (T k : {1e-3, 1., 1e3})
        for (T f : {0.1, 1., 10., 100., 1000.})
        {
            INFO("scale " << k << ", delta " << f << " tol");
            Model<T> m;
            const T t = 1e-6 * k;
            fixture_tol = t / 100.;
            const auto w = stadium_wall(m, k, f * t / k);
            FilletOptions<T> o;
            o.tol = t;
            o.approx_tol = 1e-5 * k;
            auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
            if (!r)
                r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, lowered(r.error().message, o));
            if (!r)
                continue;
            expect_valid(m, *r);
            for (auto g : faces_on<ToroidalSurface<T>>(m, *r))
            {
                const auto b = m.face(g).surface->bounds();
                INFO("torus window " << b[0] << " " << b[1] << " " << b[2] << " " << b[3]);
                CHECK_LT(b[1] - b[0], 2. * pi - 0.5);
                CHECK_LT(b[3] - b[2], 2. * pi - 0.5);
                ++seen;
            }
        }
    fixture_tol = 1e-6;
    CHECK_GT(seen, 0u);
}

TEST(tests_brep_full_round_chain_loops, made_faults_seen)
{
    // what `check` sees on the faces a full round made, with its tolerances: nothing on a full
    // round built; a pcurve of a fillet moved off its edge, seen (the net under the refusals,
    // code review of PR 7b)
    Model<T> m;
    const auto w = stadium_wall(m);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2);
    REQUIRE(r.has_value());
    CHECK(full_round_detail::made_faults(m, w.solid, w.solid, *r).empty());
    const auto tori = faces_on<ToroidalSurface<T>>(m, *r);
    REQUIRE_FALSE(tori.empty());
    auto &ce = m.wire(m.face(tori.front()).wires.front()).coedges.front();
    ce.pcurve = std::make_shared<BSCurve<T, 2>>(BSCurve<T, 2>{{{0., 0.}, {1e-3, 1e-3}}, {m.edge(ce.edge).u1, m.edge(ce.edge).u1, m.edge(ce.edge).u2, m.edge(ce.edge).u2}, 1});
    const auto faults = full_round_detail::made_faults(m, w.solid, w.solid, *r);
    CHECK_FALSE(faults.empty());
    CHECK_FALSE(check(m, ShapeId{*r}).ok());
}

TEST(tests_brep_full_round_chain_loops, side_given_with_a_fault)
{
    // the stadium wall whose first flank plane has the pcurve of its bottom edge moved off it (a
    // face given with a fault, away from the fillets): refused at once, saying the fault is in
    // the face given and naming it (it said "the blends of the pieces do not join at these
    // tolerances: lower tol", second code review of PR 7b), the model unchanged
    Model<T> m;
    const auto w = stadium_wall(m);
    FaceId side;
    for (auto f : w.f1)
        if (dynamic_cast<const Plane<T> *>(m.face(f).surface.get()))
            side = f;
    REQUIRE(side.valid());
    const auto mid_edges = explore<EdgeId>(m, ShapeId{w.mid.front()});
    bool moved = false;
    for (auto &ce : m.wire(m.face(side).wires.front()).coedges)
        if (!moved && !std::ranges::contains(mid_edges, ce.edge) &&
            std::ranges::all_of(std::array{m.edge(ce.edge).v1, m.edge(ce.edge).v2}, [&](VertexId v) { return m.vertex(v).pnt[2] < 1e-9; }))
        {
            const auto &e = m.edge(ce.edge);
            ce.pcurve = std::make_shared<BSCurve<T, 2>>(BSCurve<T, 2>{{{0., 0.}, {1e-3, 1e-3}}, {e.u1, e.u1, e.u2, e.u2}, 1});
            moved = true;
        }
    REQUIRE(moved);
    REQUIRE_FALSE(check(m, ShapeId{side}).ok());
    const auto before = census(m);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2);
    REQUIRE_FALSE(r.has_value());
    MESSAGE(r.error().message);
    CHECK_NE(r.error().message.find("a face given fails check"), std::string::npos);
    CHECK_NE(r.error().message.find("repair it first"), std::string::npos);
    CHECK(std::ranges::contains(r.error().shapes, ShapeId{side}));
    CHECK_EQ(census(m), before);
}

TEST(tests_brep_full_round_chain_loops, tube_end_on_a_closed_bspline)
{
    // the end of a tube whose inner flank is the prism of an ellipse (one face on a closed
    // B-spline, not periodic) and whose outer flank is a circle in three arcs, given either way:
    // refused saying so (it was refused as a loop not starting on the seam, code review of PR
    // 7b), the model unchanged; the advice followed (the edges filleted), built; with the outer
    // flank one closed face, built (PR 5)
    for (const bool inner_first : {true, false})
    {
        INFO((inner_first ? "inner first" : "outer first"));
        Model<T> m;
        const auto ellipse =
            unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(0.62, 0.58, ax2<T, 3>{{{0., 0., 0.}, Z, X}}, 0., 2. * pi)}, fixture_tol));
        std::vector<EdgeId> outer;
        const std::vector<T> breaks{0.3, 2.3, 4.4, 0.3 + 2. * pi};
        for (std::size_t i = 0; i + 1 < breaks.size(); ++i)
            outer.push_back(arc(m, {0., 0., 0.}, 0.9, breaks[i], breaks[i + 1]));
        Sets w{prism(m, outer, {{ellipse}}, 1.), {}, {}, {}};
        w.mid = faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[2] - 1.) < 1e-12; });
        w.f1 = faces_where(m, w.solid, [](const point<T, 3> &p) { return std::hypot(p[0], p[1]) < 0.7; });
        std::erase(w.f1, w.mid.front());
        w.f2 = faces_on<CylindricalSurface<T>>(m, w.solid);
        REQUIRE_EQ(w.f1.size(), 1u);
        REQUIRE_EQ(w.f2.size(), 3u);
        if (!inner_first)
            std::swap(w.f1, w.f2);
        const auto res = refused(m, w, "a side closed by its seam on a surface that is not a primitive");
        // (only the advice that builds: one face on each side is handled, but unify_faces does not
        // join the edges of the pieces, refused then for several edges, second code review of PR 7b)
        CHECK_EQ(res.error().message.find("one closed edge"), std::string::npos);
        CHECK_EQ(res.error().message.find("unify_faces"), std::string::npos);
        CHECK_EQ(res.error().message.find("unify_faces"), std::string::npos);
        CHECK_NE(res.error().message.find("fillet the edges of the middle with the sides instead"), std::string::npos);
        // (the advice followed: the edges filleted)
        {
            const auto e = fillet_edges(m, w, 0.13);
            INFO((e ? std::string("built") : e.error().message));
            REQUIRE(e.has_value());
            expect_valid(m, *e);
        }
    }
    // (the outer flank one closed face meeting the top along one circle: built, PR 5)
    for (const bool inner_first : {true, false})
    {
        INFO((inner_first ? "one face each, inner first" : "one face each, outer first"));
        Model<T> m;
        const auto ellipse =
            unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(0.62, 0.58, ax2<T, 3>{{{0., 0., 0.}, Z, X}}, 0., 2. * pi)}, fixture_tol));
        const auto circle = unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(0.9, 0.9, ax2<T, 3>{{{0., 0., 0.}, Z, X}})}, fixture_tol));
        const auto s = prism(m, {circle}, {{ellipse}}, 1.);
        const auto top = faces_where(m, s, [](const point<T, 3> &p) { return std::abs(p[2] - 1.) < 1e-12; });
        auto inner = faces_where(m, s, [](const point<T, 3> &p) { return std::hypot(p[0], p[1]) < 0.7; });
        std::erase(inner, top.front());
        const auto outer = faces_on<CylindricalSurface<T>>(m, s);
        REQUIRE_EQ(inner.size(), 1u);
        REQUIRE_EQ(outer.size(), 1u);
        const auto r = inner_first ? fillet_full_round(m, s, inner, top, outer) : fillet_full_round(m, s, outer, top, inner);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
    }
}

TEST(tests_brep_full_round_chain_loops, both_sides_closed_with_sets)
{
    // the end of a tube of revolution whose inner flank is in two bands (cut across its height),
    // each closed by its seam, the outer flank one face: the guide closed along both sides with
    // a set of faces; refused saying so, the model unchanged (the refusal the Python docstring
    // names, reached, code review of PR 7b); the advice followed: one face on each side (the
    // upper band), built
    Model<T> m;
    const std::vector<std::array<T, 2>> rz{{0.6, 0.}, {0.9, 0.}, {0.9, 1.}, {0.6, 1.}, {0.6, 0.5}};
    std::vector<EdgeId> e;
    for (std::size_t i = 0; i < rz.size(); ++i)
    {
        const auto &a = rz[i], &b = rz[(i + 1) % rz.size()];
        e.push_back(line(m, {a[0], 0., a[1]}, {b[0], 0., b[1]}));
    }
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, {0., -1., 0.}, X}}, std::array<T, 4>{-20., 20., -20., 20.}),
                                    unwrap(make_wire(m, e, fixture_tol))));
    const auto s = explore<SolidId>(m, unwrap(make_revolution(m, ShapeId{f}, ax1<T, 3>{point<T, 3>{0., 0., 0.}, Z}, 2. * pi)).shape).front();
    const auto top = faces_where(m, s, [](const point<T, 3> &p) { return std::abs(p[2] - 1.) < 1e-12; });
    const auto inner = faces_where(m, s, [](const point<T, 3> &p) { return std::abs(std::hypot(p[0], p[1]) - 0.6) < 1e-9; });
    const auto outer = faces_where(m, s, [](const point<T, 3> &p) { return std::abs(std::hypot(p[0], p[1]) - 0.9) < 1e-9; });
    REQUIRE_EQ(top.size(), 1u);
    REQUIRE_EQ(inner.size(), 2u);
    REQUIRE_EQ(outer.size(), 1u);
    const Sets w{s, inner, top, outer};
    (void)refused(m, w, "a middle round a loop along closed edges with both sides, with sets of faces");
    const auto upper = faces_where(m, s, [](const point<T, 3> &p) { return std::abs(std::hypot(p[0], p[1]) - 0.6) < 1e-9 && p[2] > 0.25; });
    REQUIRE_EQ(upper.size(), 1u);
    const auto r = fillet_full_round(m, s, upper, top, outer);
    INFO((r ? std::string("built") : r.error().message));
    REQUIRE(r.has_value());
    expect_valid(m, *r);
}

TEST(tests_brep_full_round_chain_loops, breaks_apart_in_the_message)
{
    // the ring whose outer breaks are 1e-5 rad off the inner ones, at tol 1e-6, in both orders:
    // refused, the message giving the breaks apart along the guide (the edges of the middle with
    // faces1): 6e-6 on the inner circle (radius 0.6), 9e-6 on the outer one (0.9). It gave the
    // shortest piece, 1.04 (code review of PR 7b), then the offset on the other side, 9e-6 and
    // 6e-6 (second code review); its advice followed, built
    const std::vector<T> breaks{0., 2.0944, 4.18879};
    std::vector<T> moved = breaks;
    for (auto &x : moved)
        x += 1e-5;
    for (const bool swapped : {false, true})
    {
        INFO((swapped ? "outer first" : "inner first"));
        Model<T> m;
        auto w = arc_wall(m, 0.6, 0.6 + 0.3, breaks, moved, 0., 2. * pi);
        if (swapped)
            std::swap(w.f1, w.f2);
        FilletOptions<T> o;
        o.tol = 1e-6;
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, o);
        REQUIRE_FALSE(r.has_value());
        MESSAGE(r.error().message);
        const auto at = r.error().message.find("nearest ");
        REQUIRE(at != std::string::npos);
        const T d = std::stod(r.error().message.substr(at + 8));
        const T along = (swapped ? 0.9 : 0.6) * 1e-5;
        CHECK_LT(std::abs(d - along), 0.02 * along);
        const auto x = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, lowered(r.error().message, o));
        INFO((x ? std::string("built") : x.error().message));
        REQUIRE(x.has_value());
        expect_valid(m, *x);
    }
}

namespace
{
    /// A plane whose points cannot be read: a read past its bounds (`OutOfBoundsEval`), or another domain error.
    struct Unreadable : Plane<T>
    {
        bool bounds;
        explicit Unreadable(bool b) : Plane<T>{ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-1., 1., -1., 1.}}, bounds{b} {}
        auto value(T u, T, size_t = 0, size_t = 0) const -> point<T, 3> override
        {
            if (bounds)
                throw OutOfBoundsEval<T>{u, {-1., 1.}};
            throw std::domain_error("not a read past the bounds");
        }
    };
}

TEST(tests_brep_full_round_chain_loops, crease_curve_catches_reads_past_bounds_only)
{
    // the crease of two skins: a read past the bounds of a surface, no crease (PR 7b); another
    // domain error (of the interpolation of the crease) escapes as before (it was taken for no
    // crease, code review of PR 7b)
    const std::shared_ptr<Surface<T, 3>> past = std::make_shared<Unreadable>(true), other = std::make_shared<Unreadable>(false);
    CHECK_FALSE(fillet_detail::crease_curve<T>(past, 0., past, 0., false, 1e-7).has_value());
    CHECK_THROWS_AS((void)fillet_detail::crease_curve<T>(other, 0., other, 0., false, 1e-7), std::domain_error);
}

TEST(tests_brep_full_round_chain_loops, plate_rim_at_three_scales)
{
    // the rim of the plate with rounded corners at the scales 1e-3, 1, 1e3, tol 1e-7 of its size:
    // 10 faces, valid, the volume taken off that of the closed form within 1e-8 of the volume
    // given, a closed mesh
    for (const T k : {1e-3, 1., 1e3})
    {
        INFO("scale " << k);
        fixture_tol = 1e-9 * k;
        Model<T> m;
        const auto w = plate(m, k);
        REQUIRE_EQ(w.mid.size(), 8u);
        const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, with_tol(1e-7 * k));
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        CHECK_EQ(n_faces(m, *r), 10u);
        const T rr = Tp / 2.;
        const T taken = rr * rr * taken_over_r2 * (2. * (Ap - 2. * Rc) + 2. * (Bp - 2. * Rc) + 2. * pi * (Rc - centroid_in(rr)));
        const T given = Tp * (Ap * Bp - (4. - pi) * Rc * Rc);
        // (measured: 3.8e-9 of the volume given at the scale 1e-3, 8e-12 at 1 and 1e3. At 1e-3 the
        // volume of the solid given, before any fillet, is already 2.3e-7 off its closed form (3e-9
        // at 1, 2e-11 at 1e3), whatever the box of its planes, the points of the quadrature (512
        // or 1024) or approx_tol: not the full round, second code review of PR 7b)
        const T gap = std::abs((given * k * k * k - volume(m, *r)) / (k * k * k) - taken);
        MESSAGE(std::format("scale {:g}: volume taken off {:.3g} from its closed form, {:.2g} of the volume given", k, gap / taken, gap / given));
        CHECK_LT(gap, 1e-8 * given);
        expect_closed_mesh(m, *r, k);
    }
    fixture_tol = 1e-7;
}

TEST(tests_brep_full_round_chain_loops, stadium_top_cut_across_an_arc)
{
    // the stadium wall whose top is cut across the guide where it turns (along y = 0 at the end
    // x = Ls): two faces in the middle, the cut on the half torus; the same solid as the top whole
    Model<T> m;
    auto w = stadium_wall(m);
    cut(m, w.solid, {Ls + rho_s, 0., Hs}, {Ls + rho_s + Ws, 0., Hs});
    cut(m, w.solid, {-rho_s, 0., Hs}, {-rho_s - Ws, 0., Hs});
    w.mid = faces_where(m, w.solid, [](const point<T, 3> &p) { return std::abs(p[2] - Hs) < 1e-12; });
    REQUIRE_EQ(w.mid.size(), 2u);
    const auto r = fillet_full_round(m, w.solid, w.f1, w.mid, w.f2, with_tol(1e-7));
    INFO((r ? std::string("built") : r.error().message));
    REQUIRE(r.has_value());
    expect_valid(m, *r);
    MESSAGE("top cut across both arcs: " << n_faces(m, *r) << " faces, " << faces_on<ToroidalSurface<T>>(m, *r).size() << " tori");
    CHECK_LT(std::abs(stadium_given() - volume(m, *r) - stadium_taken()), 1e-9);
    expect_closed_mesh(m, *r);
}
