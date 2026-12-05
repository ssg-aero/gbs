// The fillet of the root of a blade whose faces are joined tangentially: the contact on the blade
// passes from one face onto the next where it crosses the edge between them, which need not be
// at the section through their vertex on the hub; the faces of a side of fillet_faces are joined
// as the edges of a chain are in fillet (docs/sources/design/brep_fillet_blade_root.md, PR 2).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-brep/boolean.h>
#include <gbs-io/brep_json.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>

#include <array>
#include <cmath>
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
    const point<T, 3> X{1., 0., 0.}, Y{0., 1., 0.}, Z{0., 0., 1.};

    T volume(const Model<T> &m, SolidId s)
    {
        return signed_volume(m, m.solid(s).outer, 512);
    }

    SolidId solid_of(Model<T> &m, const BuildResult<SweepResult<T>> &r)
    {
        return explore<SolidId>(m, unwrap(r).shape).front();
    }

    /// The solid s written to STEP and read back: its number of faces and its volume, in the units of m.
    std::pair<std::size_t, T> through_step(const Model<T> &m, SolidId s, T k)
    {
        const std::array<ShapeId, 1> sh{ShapeId{s}};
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
        // (read back in millimetres)
        const T u = m2.unitScale() / m.unitScale();
        return {explore<FaceId>(m2, ShapeId{solids.front()}).size(), volume(m2, solids.front()) * u * u * u};
    }

    /// Valid, meshed closed, written to STEP and read back with as many faces and the same volume (within `within`).
    void expect_whole(const Model<T> &m, SolidId r, T k, T within = 1e-6)
    {
        const auto report = check(m, ShapeId{r});
        for (const auto &e : report.entries)
            MESSAGE(to_string(e.issue) << " " << e.detail);
        REQUIRE(report.ok());
        const auto msh = mesh(m, ShapeId{r});
        REQUIRE(msh.has_value());
        CHECK_EQ(open_sides(*msh), 0u);
        const auto [n, v] = through_step(m, r, k);
        CHECK_EQ(n, explore<FaceId>(m, ShapeId{r}).size());
        MESSAGE("read back from STEP: volume off by " << v / volume(m, r) - 1.);
        CHECK_LT(std::abs(v / volume(m, r) - 1.), within);
    }

    /// Every face of s without a name named `other`: the faces without a name after a fillet are its own.
    void name_the_others(Model<T> &m, SolidId s, const std::string &other)
    {
        for (auto g : explore<FaceId>(m, ShapeId{s}))
            if (m.name(ShapeId{g}).empty())
                m.setName(ShapeId{g}, other);
    }

    /// The options of a fillet at the scale k: tol 1e-7 k (as the full rounds at three scales), approx_tol and the tolerance of the intersections times k.
    FilletOptions<T> scaled(T k)
    {
        FilletOptions<T> o;
        o.tol = 1e-7 * k;
        o.approx_tol *= k;
        o.intersect.tol *= k;
        return o;
    }

    /**
     * The largest sine between the outward normals of the two faces of an edge, over the edges
     * whose faces have names a and b such that `of(a, b)`, at 21 points of each: the normal of
     * each face where the point of the edge projects on its surface (the pcurves are within the
     * tolerance of the edge, a tilt of tol / r at a ball of radius r).
     */
    template <typename Of>
    T kink_where(const Model<T> &m, SolidId s, Of &&of)
    {
        const blend_detail::SolidView<T> sv{m, s};
        T worst = 0;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto &ed = m.edge(e);
            const auto us = sv.users(e);
            if (ed.degenerate || !ed.curve || us.size() != 2 || !of(m.name(ShapeId{us[0]}), m.name(ShapeId{us[1]})))
                continue;
            for (int i = 0; i <= 20; ++i)
            {
                const T t = ed.u1 + (ed.u2 - ed.u1) * T(i) / 20.;
                const auto p = ed.curve->value(t);
                std::array<point<T, 3>, 2> n;
                for (std::size_t q = 0; q < 2; ++q)
                {
                    const auto &sf = *m.face(us[q]).surface;
                    const auto uv = sv.pcurve(us[q], e)->value(t);
                    const auto x = extrema_surf_pnt(sf, p, uv[0], uv[1], 1e-14);
                    n[q] = sv.outward(us[q], sf, {x[0], x[1]});
                    n[q] = n[q] / norm(n[q]);
                }
                worst = std::max(worst, n[0] * n[1] > 0. ? norm(cross(n[0], n[1])) : 1.);
            }
        }
        return worst;
    }

    /// The largest kink across the contacts of the fillet (its faces have no name, the others one) with faces not named `cut` (a free end of the fillet on a face that cuts it, not tangent).
    T contact_kink(const Model<T> &m, SolidId s, const std::string &cut = {})
    {
        return kink_where(m, s, [&](const std::string &a, const std::string &b) { return a.empty() != b.empty() && a != cut && b != cut; });
    }

    /// The largest kink across the arcs joining two blends (two faces without a name).
    T joint_kink(const Model<T> &m, SolidId s)
    {
        return kink_where(m, s, [](const std::string &a, const std::string &b) { return a.empty() && b.empty(); });
    }

    /**
     * The tangency measured across the contacts and the arcs joining the blends, 6e-7 to 4.3e-6:
     * the normal of an approximated fillet is checked against the exact envelope on arcs longer
     * than 10 approx_tol (`skinned`). It was checked on arcs longer than 1e3 approx_tol only,
     * 1 cm by default, and strayed up to 2.5e-3 on smaller ones.
     */
    constexpr T tangency = 1e-5;

    /// The names of the faces of the solid.
    std::multiset<std::string> names(const Model<T> &m, SolidId s)
    {
        std::multiset<std::string> r;
        for (auto g : explore<FaceId>(m, ShapeId{s}))
            if (const auto n = m.name(ShapeId{g}); !n.empty())
                r.insert(n);
        return r;
    }

    /// The edges between the face named "hub" and a face of the blade (named "blade...").
    std::vector<EdgeId> root_edges(const Model<T> &m, SolidId s)
    {
        const blend_detail::SolidView<T> sv{m, s};
        std::vector<EdgeId> r;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto us = sv.users(e);
            if (us.size() != 2)
                continue;
            const std::string a = m.name(ShapeId{us[0]}), b = m.name(ShapeId{us[1]});
            if ((a == "hub" && b.starts_with("blade")) || (b == "hub" && a.starts_with("blade")))
                r.push_back(e);
        }
        return r;
    }

    /**
     * A sector of an annulus about z (hub radius 0.1 k, outer radius 0.15 k, 60 degrees, height
     * 0.06 k) minus a blade: a stadium in the plane x = 0.08 k (its sides along z from 0.02 k to
     * z2, half width w, its ends half circles: tangent to the sides, G1 and not G2), swept along
     * x by 0.1 k and leaning along z by `lean` times that. The hub face is named "hub", the faces
     * of the blade "blade_side1", "blade_side2", "blade_le", "blade_te".
     */
    struct Sector
    {
        Model<T> m;
        SolidId s;
        std::vector<EdgeId> root;
    };

    Sector sector(T k, T z2, T w, T lean = 0.)
    {
        Sector P;
        auto &m = P.m;
        const T RH = 0.1 * k, RS = 0.15 * k, H = 0.06 * k, a = pi / 6.;
        auto p = [&](T r, T t) { return point<T, 3>{r * std::cos(t), r * std::sin(t), 0.}; };
        // (the tolerances of the model at the scale)
        const T tol = 1e-9 * k;
        MakeFaceOptions<T> mo;
        mo.tol = tol;
        SweepOptions<T> so;
        so.tol = tol;
        auto line = [&](const point<T, 3> &a1, const point<T, 3> &a2) { return unwrap(make_edge(m, a1, a2, tol)); };
        auto curve = [&](std::shared_ptr<Curve<T, 3>> c) { return unwrap(make_edge(m, std::move(c), tol)); };
        auto plane = [&](const ax2<T, 3> &ax, const std::vector<EdgeId> &es) {
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-k, k, -k, k}), unwrap(make_wire(m, es, tol)), std::vector<WireId>{}, mo));
        };
        auto circle = [&](T r) { return curve(std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{{0., 0., 0.}, Z, X}}, -a, a)); };
        const auto f = plane(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, {circle(RH), line(p(RH, a), p(RS, a)), circle(RS), line(p(RS, -a), p(RH, -a))});
        const auto annulus = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., H}, so));
        // the stadium: (u, v) = (z, -y) in the plane x = x0
        const T x0 = 0.08 * k, z1 = 0.02 * k;
        auto pt = [&](T u, T v) { return point<T, 3>{x0, -v, u}; };
        auto on = [&](T cu, T t) { return pt(cu + w * std::cos(t), w * std::sin(t)); };
        auto end = [&](T cu, T t1, T t2) { return curve(std::make_shared<EllipseCurve<T>>(w, w, ax2<T, 3>{{pt(cu, 0.), X, Z}}, t1, t2)); };
        const auto pf = plane(ax2<T, 3>{{pt(0., 0.), X, Z}}, {line(on(z1, -pi / 2.), on(z2, -pi / 2.)), end(z2, -pi / 2., pi / 2.), line(on(z2, pi / 2.), on(z1, pi / 2.)), end(z1, pi / 2., 3. * pi / 2.)});
        const auto blade = solid_of(m, make_prism(m, pf, point<T, 3>{0.1 * k, 0., lean * 0.1 * k}, so));
        BooleanOptions<T> bo;
        bo.tol *= k;
        const auto c = unwrap(cut(m, ShapeId{annulus}, ShapeId{blade}, bo));
        REQUIRE_EQ(c.solids.size(), 1u);
        P.s = c.solids.front();
        // the names: the hub by its radius, the faces of the blade by where their middle is
        for (auto g : explore<FaceId>(m, ShapeId{P.s}))
        {
            const auto vs = explore<VertexId>(m, ShapeId{g});
            if (std::ranges::all_of(vs, [&](VertexId v) { return std::abs(std::hypot(m.vertex(v).pnt[0], m.vertex(v).pnt[1]) - RH) < 1e-6 * k; }))
            {
                m.setName(ShapeId{g}, "hub");
                continue;
            }
            if (!std::ranges::all_of(vs, [&](VertexId v) { return std::abs(m.vertex(v).pnt[1]) <= w * (1. + 1e-9); }))
                continue;
            T zm = 0, ym = 0;
            for (auto v : vs)
                zm += m.vertex(v).pnt[2] / T(vs.size()), ym += m.vertex(v).pnt[1] / T(vs.size());
            const bool side = dynamic_cast<const Plane<T> *>(m.face(g).surface.get()) != nullptr;
            // (an end: past the middle of the sides, which lean by lean (x - x0))
            m.setName(ShapeId{g}, side ? (ym > 0. ? "blade_side1" : "blade_side2") : (zm > (z1 + z2) / 2. + lean * 0.05 * k ? "blade_te" : "blade_le"));
        }
        name_the_others(m, P.s, "sector");
        P.root = root_edges(m, P.s);
        return P;
    }

    /**
     * The area of the corner taken off by a ball of radius r rolling in the plane z = const
     * between the side y = w of the blade and the hub (the circle of radius R about z): the
     * region bounded by the side from the corner to the ball, the ball, and the hub back to the
     * corner (Green's theorem on the segment and the two arcs).
     */
    T corner_area(T R, T w, T r)
    {
        const T yc = w + r, xc = std::sqrt((R + r) * (R + r) - yc * yc), x0 = std::sqrt(R * R - w * w);
        auto segment = [](T x1, T y1, T x2, T y2) { return (x1 * y2 - x2 * y1) / 2.; };
        auto arc = [](T cx, T cy, T rr, T a1, T a2) { return (rr * rr * (a2 - a1) + rr * (cx * (std::sin(a2) - std::sin(a1)) - cy * (std::cos(a2) - std::cos(a1)))) / 2.; };
        const T on_side = -pi / 2., on_hub = std::atan2(-yc, -xc);
        return std::abs(segment(x0, w, xc, w) + arc(xc, yc, r, on_side, on_hub > on_side ? on_hub - 2. * pi : on_hub) + arc(0., 0., R, std::atan2(yc, xc), std::atan2(w, x0)));
    }
}

TEST(tests_brep_fillet_tangent_faces, trailing_edge_of_a_stator)
{
    // the root of a stator blade on its hub round its trailing edge (a piece of the fluid round
    // it, cut by a box of 10 mm): the sides of the blade and the face of the trailing edge (0.65
    // mm in radius) are joined tangentially, G1 and not G2, and the edges between them lean off
    // the sections through their vertices on the hub. The contact of the ball on the blade passes
    // from a side onto the trailing edge where it crosses their edge, 0.1 to 0.4 mm along the
    // root from the section through the vertex. The blends of the chain join there. They were
    // joined at the vertex, where the balls of a side and of the trailing edge are 1e-4 apart at
    // 2 mm: refused ("blended edges meeting at a vertex but not tangentially")
    Model<T> m = unwrap(io::read_brep_file<T>(std::string(GBS_TESTS_IN_DIR) + "/blade_root_trailing_edge.json"));
    const auto s = m.template ids<SolidId>().front();
    REQUIRE(check(m, ShapeId{s}).ok());
    const auto root = root_edges(m, s);
    REQUIRE_EQ(root.size(), 3u);
    REQUIRE_EQ(names(m, s), (std::multiset<std::string>{"blade_side1", "blade_side2", "blade_te", "hub"}));
    name_the_others(m, s, "box");
    const auto given = names(m, s);
    // the kink of the blade at the edges between its faces
    const T blade = kink_where(m, s, [](const std::string &a, const std::string &b) { return a.starts_with("blade") && b.starts_with("blade"); });
    CHECK_LT(blade, 1e-4);
    for (const T r : {0.002, 0.001, 0.0005})
    {
        INFO("r = " << r);
        const auto res = fillet(m, s, root, r);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        // (read back, the piece alone is 2.3e-5 off in volume, filleted 2.3e-4 at 2 mm: the same
        // solid point by point, the volume itself off, a known limit of signed_volume)
        expect_whole(m, *res, 1e-3, 3e-4);
        CHECK_EQ(names(m, *res), given);
        CHECK_EQ(explore<FaceId>(m, ShapeId{*res}).size(), explore<FaceId>(m, ShapeId{s}).size() + 3u);
        // each blend tangent to its faces; two blends meet at their arc as the faces of the blade
        // meet at their edge, 5.7e-5 to 6.6e-5 apart on the piece (a chain: 1.4e-3 at most)
        const T contact = contact_kink(m, *res, "box"), joint = joint_kink(m, *res);
        MESSAGE("r = " << r << ": largest kink " << contact << " across the contacts, " << joint << " across the joints");
        CHECK_LE(contact, tangency);
        CHECK_LE(joint, blade + tangency);
        CHECK_LT(volume(m, *res), volume(m, s));
    }
}

TEST(tests_brep_fillet_tangent_faces, blade_in_a_sector)
{
    // a blade of half width 0.6 mm, its ends half circles (G1, not G2, with its sides), on the
    // hub of a sector: its root filleted at 2 mm at the scales 1e-3, 1 and 1e3. Its sides are
    // straight along the hub: the fillet there is a cylinder of the corner area taken off per
    // length, measured by the difference of two blades 10 k apart in length. At 2 mm the blends
    // of a side and of an end were refused at their vertex: the arcs of their balls there, the
    // same arc (within 2.4e-7), were not seen so (the projection of one on the other, within
    // tol / 10, stopped on the bounds of its surface at the ends of the arc)
    for (const T k : {1e-3, 1., 1e3})
    {
        INFO("scale " << k);
        const T r = 0.002 * k, w = 0.0006 * k;
        std::array<T, 2> taken{};
        for (std::size_t i = 0; i < 2; ++i)
        {
            auto P = sector(k, (i == 0 ? 0.04 : 0.05) * k, w);
            auto &m = P.m;
            REQUIRE(check(m, ShapeId{P.s}).ok());
            REQUIRE_EQ(P.root.size(), 4u);
            const auto given = names(m, P.s);
            REQUIRE_EQ(given.size(), explore<FaceId>(m, ShapeId{P.s}).size());
            const auto res = fillet(m, P.s, P.root, r, scaled(k));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            expect_whole(m, *res, k);
            CHECK_EQ(names(m, *res), given);
            const T kink = std::max(contact_kink(m, *res), joint_kink(m, *res));
            MESSAGE("scale " << k << ": largest kink " << kink);
            CHECK_LE(kink, tangency);
            taken[i] = volume(m, P.s) - volume(m, *res);
        }
        // the two sides 10 k longer: twice the corner area times 10 k more taken off
        const T straight = 2. * corner_area(0.1 * k, w, r) * 0.01 * k;
        MESSAGE("scale " << k << ": straight portion " << taken[1] - taken[0] << " for " << straight);
        // (6e-6, 1.8e-5 at the scale 1e-3; 1.8e-4 while the normal of the fillet of an end was not
        // checked, `tangency`)
        CHECK_LT(std::abs((taken[1] - taken[0]) / straight - 1.), 5e-5);
    }
}

TEST(tests_brep_fillet_tangent_faces, leaning_blade)
{
    // the blade of blade_in_a_sector leaning along z (by 0.1 of its span): the edges between
    // its sides and its ends lean off the sections through their vertices on the hub, the
    // contact crosses them 0.2 mm (on a side) to 0.75 mm (on an end) along the root from there.
    // Refused at 1 and 2 mm before (the balls at the vertex apart)
    for (const T r : {0.002, 0.001})
    {
        INFO("r = " << r);
        auto P = sector(1., 0.04, 0.0006, 0.1);
        auto &m = P.m;
        REQUIRE(check(m, ShapeId{P.s}).ok());
        REQUIRE_EQ(P.root.size(), 4u);
        const auto res = fillet(m, P.s, P.root, r);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_whole(m, *res, 1.);
        CHECK_EQ(names(m, *res), names(m, P.s));
        const T kink = std::max(contact_kink(m, *res), joint_kink(m, *res));
        MESSAGE("r = " << r << ": largest kink " << kink);
        CHECK_LE(kink, tangency);
    }
}

TEST(tests_brep_fillet_tangent_faces, sides_of_fillet_faces_as_a_chain)
{
    // fillet_faces between a floor and a wall in two planes turning by e about a vertical edge:
    // the wall is one side where its faces are joined within angular_tol, as before, or as the
    // edges of a chain are in fillet (their normals within 1e-6 on their cosine, e up to 1.4e-3)
    auto wall = [](Model<T> &m, T e) {
        const std::vector<point<T, 3>> p{{0., 0., 0.}, {1., 0., 0.}, {2., std::sin(e), 0.}, {2., 1., 0.}, {0., 1., 0.}};
        std::vector<EdgeId> es;
        for (std::size_t i = 0; i < p.size(); ++i)
            es.push_back(unwrap(make_edge(m, p[i], p[(i + 1) % p.size()])));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0], Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, es))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        // the floor z = 0, the wall the two faces at the vertex (1, 0, 0) but the floor
        std::vector<FaceId> floor, side;
        std::vector<EdgeId> edges;
        for (auto g : explore<FaceId>(m, ShapeId{s}))
        {
            const auto vs = explore<VertexId>(m, ShapeId{g});
            auto all = [&](auto &&f) { return std::ranges::all_of(vs, [&](VertexId v) { return f(m.vertex(v).pnt); }); };
            if (all([](const point<T, 3> &q) { return std::abs(q[2]) < 1e-12; }))
                floor.push_back(g);
            else if (!all([](const point<T, 3> &q) { return std::abs(q[2] - 1.) < 1e-12; }) &&
                     std::ranges::any_of(vs, [&](VertexId v) { return norm(m.vertex(v).pnt - point<T, 3>{1., 0., 0.}) < 1e-12; }))
                side.push_back(g);
        }
        // (the edges of the floor with them)
        const blend_detail::SolidView<T> sv{m, s};
        for (auto ed : explore<EdgeId>(m, ShapeId{floor.front()}))
            if (std::ranges::any_of(sv.users(ed), [&](FaceId g) { return std::ranges::contains(side, g); }))
                edges.push_back(ed);
        return std::tuple{s, floor, side, edges};
    };
    {
        // e = 1e-4 > angular_tol: a side now (refused before, "not joined tangentially"), the fillet of the chain of its edges with the floor
        Model<T> m;
        const auto [s, floor, side, edges] = wall(m, 1e-4);
        REQUIRE_EQ(side.size(), 2u);
        REQUIRE_EQ(edges.size(), 2u);
        const auto by_faces = fillet_faces(m, s, floor, side, 0.05);
        INFO((by_faces ? std::string("built") : by_faces.error().message));
        REQUIRE(by_faces.has_value());
        const auto by_edges = unwrap(fillet(m, s, edges, 0.05));
        REQUIRE(check(m, ShapeId{*by_faces}).ok());
        CHECK_EQ(volume(m, *by_faces), doctest::Approx(volume(m, by_edges)).epsilon(1e-12));
    }
    {
        // e = 5e-3: not a side, beyond angular_tol and the criterion of a chain
        Model<T> m;
        const auto [s, floor, side, edges] = wall(m, 5e-3);
        const auto r = fillet_faces(m, s, floor, side, 0.05);
        REQUIRE_FALSE(r.has_value());
        CHECK_EQ(r.error().code, BuildErrc::InvalidId);
        CHECK_NE(r.error().message.find("not joined tangentially"), std::string::npos);
    }
    for (const T e : {0.1, 0.5})
    {
        // a crease of 0.1 and 0.5 rad, a side through an angular_tol of 0.6: built, as before
        INFO("e = " << e);
        Model<T> m;
        const auto [s, floor, side, edges] = wall(m, e);
        FilletOptions<T> o;
        o.angular_tol = 0.6;
        const auto r = fillet_faces(m, s, floor, side, 0.05, o);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        CHECK(check(m, ShapeId{*r}).ok());
        CHECK_LT(volume(m, *r), volume(m, s));
    }
}
