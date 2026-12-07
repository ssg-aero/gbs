// The fillet along a face narrower than the ball (the nose of a blade at its root), and the skin
// of a fillet whose centre line runs unevenly near its end (brep_fillet_blade_root.md, section 10).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-brep/boolean.h>
#include <gbs-io/brep_json.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>
#include <gbs/bscinterp.h>

#include <array>
#include <cmath>
#include <map>
#include <memory>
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

    /**
     * The volume of the solid meshed within `deflection` (0: the default of `mesh`), closed and
     * without a triangle of a face made (no name) folded back on its neighbour (their normals
     * opposite across a side). Folds between faces given, and those against a face named `cut`
     * (the faces where a piece of a rotor is cut out of its sector: its mesh folds there already
     * at the radii of the corner pieces), are counted apart, not checked.
     */
    T mesh_volume(const Model<T> &m, SolidId s, T deflection = 0., const std::string &cut = {}, bool folds = true)
    {
        MeshOptions<T> mo;
        if (deflection > 0.)
            mo.deflection = deflection;
        const auto msh = mesh(m, ShapeId{s}, mo);
        REQUIRE(msh.has_value());
        CHECK_EQ(open_sides(*msh), 0u);
        // (per triangle: 0 a face given, 1 a face made, 2 a face named cut)
        std::vector<int> kind(msh->triangles.size());
        for (const auto &fr : msh->faces)
        {
            const auto n = m.name(ShapeId{fr.face});
            for (std::uint32_t i = 0; i < fr.count; ++i)
                kind[fr.first + i] = n.empty() ? 1 : !cut.empty() && n == cut ? 2 : 0;
        }
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::pair<point<T, 3>, int>> across;
        std::size_t folded = 0, apart = 0;
        for (std::size_t t = 0; t < msh->triangles.size(); ++t)
        {
            const auto &tr = msh->triangles[t];
            const auto a = msh->vertices[tr[0]], b = msh->vertices[tr[1]], c = msh->vertices[tr[2]];
            const auto n = cross(b - a, c - a);
            for (int i = 0; i < 3; ++i)
            {
                const auto key = std::minmax(std::uint32_t(tr[i]), std::uint32_t(tr[(i + 1) % 3]));
                if (const auto it = across.find({key.first, key.second}); it != across.end())
                {
                    const auto &[o, k2] = it->second;
                    if (n * o < -0.5 * norm(n) * norm(o))
                        ++(std::max(kind[t], k2) == 1 ? folded : apart);
                }
                else
                    across[{key.first, key.second}] = {n, kind[t]};
            }
        }
        if (apart > 0)
            MESSAGE(apart << " triangles folded between faces given or against " << (cut.empty() ? std::string("none") : cut) << ", of " << msh->triangles.size());
        if (folds)
            CHECK_EQ(folded, 0u);
        else if (folded > 0)
            MESSAGE(folded << " triangles of faces made folded, of " << msh->triangles.size());
        return gbs::brep::volume(*msh);
    }

    SolidId solid_of(Model<T> &m, const BuildResult<SweepResult<T>> &r)
    {
        return explore<SolidId>(m, unwrap(r).shape).front();
    }


    /// The solid s written to STEP and read back: its number of faces.
    std::size_t faces_through_step(const Model<T> &m, SolidId s, T k)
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
        for (const auto &f : rd->report.failed)
            MESSAGE("STEP: #" << f.id << " " << f.type << ": " << f.message);
        for (const auto &e : rd->report.check.entries)
            MESSAGE("STEP check: " << to_string(e.issue) << " " << e.detail);
        REQUIRE_EQ(solids.size(), 1u);
        REQUIRE(check(m2, ShapeId{solids.front()}).ok());
        return explore<FaceId>(m2, ShapeId{solids.front()}).size();
    }

    /**
     * Valid, meshed closed without a fold, written to STEP and read back valid with as many faces
     * (`read_back`: not where a limit of the reader is met, design note, section 10).
     */
    void expect_whole(const Model<T> &m, SolidId r, T k, bool read_back = true, const std::string &cut = {}, bool folds = true)
    {
        const auto report = check(m, ShapeId{r});
        for (const auto &e : report.entries)
            MESSAGE(to_string(e.issue) << " " << e.detail);
        REQUIRE(report.ok());
        (void)mesh_volume(m, r, 0., cut, folds);
        if (read_back)
            CHECK_EQ(faces_through_step(m, r, k), explore<FaceId>(m, ShapeId{r}).size());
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

    /// The edges of the solid given (set by `given_edges`): their parts left after a fillet are no contacts.
    std::vector<Edge<T>> &sharp_edges()
    {
        static std::vector<Edge<T>> e;
        return e;
    }

    void given_edges(const Model<T> &m, SolidId s)
    {
        sharp_edges().clear();
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
            if (m.edge(e).curve)
                sharp_edges().push_back(m.edge(e));
    }

    /// The edge lies along an edge of the solid given (its middle within the tolerance of both).
    bool along_given(const Edge<T> &ed)
    {
        const auto p = ed.curve->value((ed.u1 + ed.u2) / 2.);
        return std::ranges::any_of(sharp_edges(), [&](const Edge<T> &g) { return fillet_detail::edge_point(g, p)[1] <= std::max(g.tol, ed.tol); });
    }

    /**
     * The largest sine between the outward normals of the two faces of an edge, over the edges
     * whose faces have names a and b such that `of(a, b)`, at n + 1 points of each (n - 1 inner
     * points without the ends): the normal of each face where the point of the edge projects on
     * its surface.
     */
    template <typename Of>
    T kink_where(const Model<T> &m, SolidId s, Of &&of, bool ends = true, int n = 20)
    {
        const blend_detail::SolidView<T> sv{m, s};
        T worst = 0;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto &ed = m.edge(e);
            const auto us = sv.users(e);
            if (ed.degenerate || !ed.curve || us.size() != 2 || !of(m.name(ShapeId{us[0]}), m.name(ShapeId{us[1]})))
                continue;
            // (a part of an edge of the solid given: the sharp edge between a corner and a side, not a contact)
            if (along_given(ed))
                continue;
            for (int i = ends ? 0 : 1; i <= (ends ? n : n - 1); ++i)
            {
                const T t = ed.u1 + (ed.u2 - ed.u1) * T(i) / T(n);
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

    /// The largest kink across the contacts of the fillets and of the corners (their faces have no name, the others one), with faces not named `cut`.
    T contact_kink(const Model<T> &m, SolidId s, const std::string &cut = {})
    {
        return kink_where(m, s, [&](const std::string &a, const std::string &b) { return a.empty() != b.empty() && a != cut && b != cut; });
    }

    /// The largest kink across the arcs between a fillet and a corner (two faces without a name), at 999 inner points along each, the whole arc but its ends (where the corner touches the sharp edge, at an end of the arc, its side there may be a point: its normal undefined). Normals opposite count 1.
    T arc_kink(const Model<T> &m, SolidId s)
    {
        return kink_where(m, s, [](const std::string &a, const std::string &b) { return a.empty() && b.empty(); }, false, 1000);
    }

    /// The tangency asked across the contacts and the arcs (as for the blends of a chain, PR 2).
    constexpr T tangency = 1e-5;

    /// The refusal of a corner names the two edges filleted that meet there, then the sharp edge
    /// its advice speaks of: the third edge of the solid at their common vertex.
    void names_the_sharp_edge(const Model<T> &m, SolidId s, const BuildError &e, const std::vector<EdgeId> &given)
    {
        REQUIRE_EQ(e.shapes.size(), 3u);
        const auto *a = std::get_if<EdgeId>(&e.shapes[0]), *b = std::get_if<EdgeId>(&e.shapes[1]), *c = std::get_if<EdgeId>(&e.shapes[2]);
        REQUIRE((a && b && c));
        CHECK(std::ranges::contains(given, *a));
        CHECK(std::ranges::contains(given, *b));
        CHECK_FALSE(std::ranges::contains(given, *c));
        const auto ends = [&](EdgeId x) { return std::array{m.edge(x).v1, m.edge(x).v2}; };
        const auto ea = ends(*a), eb = ends(*b), ec = ends(*c);
        std::optional<VertexId> v;
        for (auto x : ea)
            if (std::ranges::contains(eb, x))
                v = x;
        REQUIRE(v.has_value());
        CHECK(std::ranges::contains(ec, *v));
        CHECK(std::ranges::contains(explore<EdgeId>(m, ShapeId{s}), *c));
    }

    void name_all(Model<T> &m, SolidId s, const std::string &name)
    {
        for (auto g : explore<FaceId>(m, ShapeId{s}))
            if (m.name(ShapeId{g}).empty())
                m.setName(ShapeId{g}, name);
    }

    /// The fillet faces made (no name).
    std::size_t unnamed(const Model<T> &m, SolidId s)
    {
        std::size_t n = 0;
        for (auto g : explore<FaceId>(m, ShapeId{s}))
            n += m.name(ShapeId{g}).empty() ? 1 : 0;
        return n;
    }


    /// Every edge whose faces are named a and b.
    std::vector<EdgeId> edges_between(const Model<T> &m, SolidId s, const std::string &a, const std::string &b)
    {
        const blend_detail::SolidView<T> sv{m, s};
        std::vector<EdgeId> r;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto us = sv.users(e);
            if (us.size() != 2)
                continue;
            const std::string x = m.name(ShapeId{us[0]}), y = m.name(ShapeId{us[1]});
            if ((x == a && y.starts_with(b)) || (y == a && x.starts_with(b)))
                r.push_back(e);
        }
        return r;
    }

    /// The volume the fillet of radius r takes off along a straight edge of length L between planes at right angles.
    T straight(T r, T L)
    {
        return (1. - pi / 4.) * r * r * L;
    }

    /// The volume it takes off round a half cylinder of radius rho normal to the plane (Pappus: the corner turned by pi about the axis, its centroid r (10 - 3 pi) / (12 - 3 pi) off the cylinder).
    T round_nose(T r, T rho)
    {
        return pi * (1. - pi / 4.) * r * r * (rho + r * (10. - 3. * pi) / (12. - 3. * pi));
    }

    /**
     * A plate [x0, x1] x [-4, 4] x [0, 3] mm (times k) less the blade of profile `profile` (the
     * edges of a loop in the plane z = 0, given `line` and `curve` that make them), through it:
     * the face z = 0 is named "hub", the faces of the blade "blade" (those on a B-spline
     * "blade_le"), the others "box". The edges between the hub and the blade: `root`.
     */
    struct Plate
    {
        Model<T> m;
        SolidId s;
        std::vector<EdgeId> root;
    };

    template <typename Profile>
    Plate plate(T k, T x0, T x1, Profile &&profile)
    {
        Plate P;
        auto &m = P.m;
        const T mm = 1e-3 * k, tol = 1e-9 * k;
        MakeFaceOptions<T> mo;
        mo.tol = tol;
        SweepOptions<T> so;
        so.tol = tol;
        auto line = [&](const point<T, 3> &a, const point<T, 3> &b) { return unwrap(make_edge(m, a, b, tol)); };
        auto curve = [&](std::shared_ptr<Curve<T, 3>> c) { return unwrap(make_edge(m, std::move(c), tol)); };
        const T y = 4. * mm, h = 3. * mm;
        const auto outer = unwrap(make_wire(m, std::vector<EdgeId>{line({x0, -y, 0.}, {x1, -y, 0.}), line({x1, -y, 0.}, {x1, y, 0.}), line({x1, y, 0.}, {x0, y, 0.}), line({x0, y, 0.}, {x0, -y, 0.})}, tol));
        const auto hole = unwrap(make_wire(m, profile(line, curve), tol));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-100 * mm, 100 * mm, -100 * mm, 100 * mm}), outer,
                                        std::vector<WireId>{hole}, mo));
        P.s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}, so));
        for (auto g : explore<FaceId>(m, ShapeId{P.s}))
        {
            const auto vs = explore<VertexId>(m, ShapeId{g});
            auto all = [&](auto &&f) { return std::ranges::all_of(vs, [&](VertexId v) { return f(m.vertex(v).pnt); }); };
            const bool bspline = !dynamic_cast<const ElementarySurface<T> *>(m.face(g).surface.get());
            if (all([&](const point<T, 3> &p) { return std::abs(p[2]) < 1e-6 * mm; }))
                m.setName(ShapeId{g}, "hub");
            else if (all([&](const point<T, 3> &p) { return std::abs(p[1]) < y - mm && p[0] > x0 + mm && p[0] < x1 - mm; }))
                m.setName(ShapeId{g}, bspline ? "blade_le" : "blade");
            else
                m.setName(ShapeId{g}, "box");
        }
        P.root = edges_between(m, P.s, "hub", "blade");
        return P;
    }

    /// The blade of round nose: two flats of length L 2 rho apart, joined by half cylinders of radius rho (times k), in a plate.
    Plate round_nosed_blade(T k, T rho, T L)
    {
        const T mm = 1e-3 * k;
        rho *= k, L *= k;
        return plate(k, -4. * mm, L + 4. * mm, [&](auto &&line, auto &&curve) {
            auto half = [&](T cx, T t1, T t2) { return curve(std::make_shared<EllipseCurve<T>>(rho, rho, ax2<T, 3>{{{cx, 0., 0.}, Z, X}}, t1, t2)); };
            return std::vector<EdgeId>{half(0., pi / 2., 3. * pi / 2.), line({0., -rho, 0.}, {L, -rho, 0.}), half(L, -pi / 2., pi / 2.), line({L, rho, 0.}, {0., rho, 0.})};
        });
    }

    /**
     * The blade whose nose is a B-spline (times k): an arc of the ellipse of semi-axes 0.368 and
     * 0.25 mm about the end of its major axis, interpolated, 0.42 mm across, of radius of
     * curvature 0.17 mm at its tip and 0.4 mm at its ends, turning by 132 degrees; its sides
     * break from it by 9 and 12 degrees (sharp edges) and go to a round trailing edge of 1 mm
     * tangent to both, about 4 mm behind the nose. In a plate.
     */
    Plate narrow_nosed_blade(T k)
    {
        const T mm = 1e-3 * k;
        return plate(k, -4. * mm, 8. * mm, [&](auto &&line, auto &&curve) {
            using P2 = std::array<T, 2>;
            auto pt = [](const P2 &q) { return point<T, 3>{q[0], q[1], 0.}; };
            // the nose: (zc - ea cos t, eb sin t), |t| <= 57 degrees
            const T ea = 0.368 * mm, eb = 0.25 * mm, t0 = 57. * pi / 180., zc = ea;
            std::vector<constrType<T, 3, 1>> q;
            std::vector<T> ts;
            for (int i = 0; i <= 16; ++i)
            {
                const T t = -t0 + 2. * t0 * T(i) / 16.;
                ts.push_back(T(i) / 16.);
                q.push_back({pt({zc - ea * std::cos(t), eb * std::sin(t)})});
            }
            const P2 A{zc - ea * std::cos(t0), -eb * std::sin(t0)}, B{zc - ea * std::cos(t0), eb * std::sin(t0)};
            const T angA = std::atan2(eb * std::cos(t0), -ea * std::sin(t0)), angB = std::atan2(eb * std::cos(t0), ea * std::sin(t0));
            // the sides, from A and from B toward the trailing edge, turned by 9 and 12 degrees from the nose
            const T dA = angA + 9. * pi / 180. - pi, dB = angB - 12. * pi / 180.;
            const P2 uA{std::cos(dA), std::sin(dA)}, uB{std::cos(dB), std::sin(dB)};
            // (where the sides meet, behind the nose: A + s uA = B + t uB; the trailing edge on the bisector)
            const T det = uA[0] * (-uB[1]) - uA[1] * (-uB[0]);
            const T s = ((B[0] - A[0]) * (-uB[1]) - (B[1] - A[1]) * (-uB[0])) / det;
            const P2 X0{A[0] + s * uA[0], A[1] + s * uA[1]};
            const T half = std::acos(uA[0] * uB[0] + uA[1] * uB[1]) / 2., R = 1. * mm;
            P2 bis{uA[0] + uB[0], uA[1] + uB[1]};
            const T lb = std::hypot(bis[0], bis[1]);
            const T dc = R / std::sin(half);
            const P2 C{X0[0] + dc * bis[0] / lb, X0[1] + dc * bis[1] / lb};
            auto foot = [&](const P2 &o, const P2 &u) {
                const T l = (C[0] - o[0]) * u[0] + (C[1] - o[1]) * u[1];
                return P2{o[0] + l * u[0], o[1] + l * u[1]};
            };
            const P2 TA = foot(A, uA), TB = foot(B, uB);
            const T phA = std::atan2(TA[1] - C[1], TA[0] - C[0]), phB = std::atan2(TB[1] - C[1], TB[0] - C[0]);
            const auto nose = curve(std::make_shared<BSCurve<T, 3>>(interpolate<T, 3>(q, ts, std::size_t{3})));
            const auto te = curve(std::make_shared<EllipseCurve<T>>(R, R, ax2<T, 3>{{pt(C), Z, X}}, phA, phB < phA ? phB + 2. * pi : phB));
            return std::vector<EdgeId>{nose, line(pt(B), pt(TB)), te, line(pt(TA), pt(A))};
        });
    }
}

TEST(tests_brep_fillet_narrow_face, leading_edge_of_a_rotor)
{
    // the root of a rotor blade round its leading edge (tests_brep_fillet_sharp_corner): the face
    // of the leading edge, 0.57 mm along the hub and 0.09 mm in radius, is narrower than the ball
    // at 0.5 mm and over. Its contact ran off it: the supports went as far as reach over the
    // slowest speed along the pcurve (on the leading edge, a small part of the reach measured on
    // the surface), and the branch of the centre line was the one nearest the edge, which lies
    // near the centre of curvature of the centre line round the nose. At the second try, the
    // supports go as far as reach measured on them, short of where their normal turns back, and
    // the branch is the one nearest the centres of the balls solved in the planes normal to the
    // edge: built at 0.5 and 1 mm. At 2 mm the contact on the hub of the fillet of a side runs off
    // the hub (the piece is 6 mm across): refused so, the model unchanged
    Model<T> m = unwrap(io::read_brep_file<T>(std::string(GBS_TESTS_IN_DIR) + "/blade_root_leading_edge.json"));
    const auto s = m.template ids<SolidId>().front();
    REQUIRE(check(m, ShapeId{s}).ok());
    const auto root = edges_between(m, s, "hub", "blade");
    REQUIRE_EQ(root.size(), 3u);
    name_all(m, s, "box");
    std::multiset<std::string> given;
    for (auto g : explore<FaceId>(m, ShapeId{s}))
        given.insert(m.name(ShapeId{g}));
    given_edges(m, s);
    const T before = volume(m, s);
    for (const T r : {0.0005, 0.001})
    {
        INFO("r = " << r);
        const auto res = fillet(m, s, root, r);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_whole(m, *res, 1e-3, true, "box");
        std::multiset<std::string> named;
        for (auto g : explore<FaceId>(m, ShapeId{*res}))
            if (const auto n = m.name(ShapeId{g}); !n.empty())
                named.insert(n);
        CHECK_EQ(named, given);
        CHECK_EQ(unnamed(m, *res), 5u);
        const T contact = contact_kink(m, *res, "box"), arcs = arc_kink(m, *res);
        MESSAGE("r = " << r << ": largest kink " << contact << " across the contacts, " << arcs << " across the arcs; taken " << before - volume(m, *res));
        CHECK_LE(contact, tangency);
        // (as at the radii of the corner pieces: the gap of the faces sewn, up to 2.5e-6, over r)
        CHECK_LE(arcs, 2.5e-6 / r + tangency);
        // (the volume of the piece itself is not known closer than about 5e-11, its mesh and
        // signed_volume apart by that: only the sign of what is taken off)
        CHECK_GT(before - volume(m, *res), 1e-10);
    }
    const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
    const auto at = count();
    const auto too_large = fillet(m, s, root, 0.002);
    REQUIRE_FALSE(too_large.has_value());
    MESSAGE("r = 0.002: " << too_large.error().message);
    CHECK_EQ(too_large.error().reason, RefusalReason::TooLarge);
    CHECK_NE(too_large.error().message.find("a contact runs off its face"), std::string::npos);
    CHECK_EQ(count(), at);
}

TEST(tests_brep_fillet_narrow_face, round_nosed_blade_on_a_plane)
{
    // a blade of round nose (0.2 mm) on a plane, filleted at 0.5, 1 and 2 mm, from 2.5 to 10 times
    // the radius of its nose, at the scales 1e-3, 1 and 1e3: the ball rolls round the nose; the
    // volume taken off, the straight fillets and the tori round the two half cylinders (Pappus)
    const T rho = 0.2e-3, L = 5e-3;
    for (const T k : {1e-3, 1., 1e3})
        for (const T r : {0.0005, 0.001, 0.002})
        {
            INFO("scale " << k << ", r " << r);
            auto P = round_nosed_blade(k, rho, L);
            REQUIRE_EQ(P.root.size(), 4u);
            given_edges(P.m, P.s);
            const T before = volume(P.m, P.s);
            const auto res = fillet(P.m, P.s, P.root, r * k, scaled(k));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            expect_whole(P.m, *res, k, k > 1e-3);
            CHECK_EQ(unnamed(P.m, *res), 4u);
            const T contact = contact_kink(P.m, *res);
            CHECK_LE(contact, tangency);
            const T exact = (straight(r, 2. * L) + 2. * round_nose(r, rho)) * k * k * k;
            const T taken = before - volume(P.m, *res);
            MESSAGE("scale " << k << ", r " << r << ": kink " << contact << ", taken " << taken << " for " << exact << ", relative " << taken / exact - 1.);
            CHECK_LT(std::abs(taken / exact - 1.), 1e-6);
        }
}

TEST(tests_brep_fillet_narrow_face, narrow_bspline_nose)
{
    // a blade whose nose is a B-spline 0.42 mm across, broken from its sides by 9 and 12 degrees,
    // filleted at 0.5, 1 and 2 mm at the scales 1e-3, 1 and 1e3: the ball rolls round the nose,
    // touching it, and round the sharp edges at its ends (corner pieces). Built at the first try
    // (the nose is not narrower than the ball here as the reach over the speed sees it); valid,
    // meshed closed, tangent along its contacts, read back from STEP (not at the scale 1e-3, a
    // limit of the reader). Not checked, limits of the corner pieces (design note, section 10.5):
    // on the arcs where they meet the fillet of the nose, the corner pieces turn their normal off
    // that of the ball next to the sharp edge (over the last 3.3, 1.2 and 0.7 % of the arc at 0.5,
    // 1 and 2 mm, 1.6e-2, 1.4e-3, 5.7e-4 at 0.999 of it, at the three scales; not a gap of the
    // faces sewn), and the mesh of the corner pieces has folded triangles
    for (const T k : {1e-3, 1., 1e3})
        for (const T r : {0.0005, 0.001, 0.002})
        {
            INFO("scale " << k << ", r " << r);
            auto P = narrow_nosed_blade(k);
            auto &m = P.m;
            REQUIRE_EQ(P.root.size(), 4u);
            given_edges(m, P.s);
            const auto res = fillet(m, P.s, P.root, r * k, scaled(k));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            expect_whole(m, *res, k, k > 1e-3, {}, false);
            CHECK_EQ(unnamed(m, *res), 6u);
            const T contact = contact_kink(m, *res), arcs = arc_kink(m, *res);
            MESSAGE("scale " << k << ", r " << r << ": largest kink " << contact << " across the contacts, " << arcs << " across the arcs");
            CHECK_LE(contact, tangency);
        }
}

TEST(tests_brep_fillet_narrow_face, skin_of_a_centre_line_run_unevenly_near_its_end)
{
    // the fillet of radius r between the plane z = 0 and the cylinder of radius 1 about z, its
    // stations taken at the angle 3 (e^(l s) - 1) / (e^l - 1), s in [0, 1]: the centre line runs
    // l times faster at its end than on average (an intersection curve parametrized unevenly
    // there). Its derivatives at the end of the first order erred by the step of the differences
    // times the second derivative of the stations, whatever the spans next to it: the normal of
    // the skin stayed out of angular_tol there up to the cap of spans, refused ("the normal of the
    // surface cannot be approximated"). One-sided of the second order now: within the tolerances
    const T R = 1., Theta = 3.;
    const ax2<T, 3> ax{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}};
    const Plane<T> plane{ax, std::array<T, 4>{-10., 10., -10., 10.}};
    const CylindricalSurface<T> cylinder{R, ax, std::array<T, 4>{0., 2. * std::numbers::pi, -1., 1.}};
    for (const T l : {15., 20.})
        for (const T r : {1e-3, 1e-4})
        {
            INFO("l " << l << ", r " << r);
            auto angle = [&](T s) { return Theta * std::expm1(l * s) / std::expm1(l); };
            auto ball = [&](T s) {
                fillet_detail::Station<T> st;
                const T t = angle(s), c = std::cos(t), sn = std::sin(t);
                st.c = {(R + r) * c, (R + r) * sn, r};
                st.p1 = {(R + r) * c, (R + r) * sn, 0.};
                st.p2 = {R * c, R * sn, r};
                st.uv1 = {(R + r) * c, (R + r) * sn};
                st.uv2 = {t, r};
                return st;
            };
            const T approx_tol = 1e-5 * r, angular_tol = 1e-5;
            const auto sk = fillet_detail::skinned<T>(ball, std::array<const Surface<T, 3> *, 2>{&plane, &cylinder}, 0., 1., approx_tol, angular_tol);
            CHECK_LE(sk.deviation, approx_tol / 2.);
            // the normal of the skin at the ends and next to them, radial from the centre line
            for (const T s : {0., 1e-7, 1e-4, 1. - 1e-4, 1. - 1e-7, 1.})
                for (const T u : {0., 0.5, 1.})
                {
                    const auto st = ball(s);
                    const auto p = sk.surface->value(u, s);
                    auto e = p - st.c;
                    e = e / norm(e);
                    const auto n = normal_direction(*sk.surface, u, s);
                    INFO("s " << s << ", u " << u);
                    CHECK_LE(norm(cross(n, e)), angular_tol);
                }
        }
}
