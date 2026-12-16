// Fillets parting at a vertex round a sharp edge whose convexity is not theirs: the ball of each
// fillet goes on until it touches that edge, then rolls round it, touching it and the face between
// the fillets, to the ball of the other (docs/sources/design/brep_fillet_blade_root.md, PR 3).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-brep/boolean.h>
#include <gbs-io/brep_json.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>

#include <array>
#include <cmath>
#include <limits>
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
    const point<T, 3> X{1., 0., 0.}, Y{0., 1., 0.}, Z{0., 0., 1.};

    T volume(const Model<T> &m, SolidId s)
    {
        return signed_volume(m, m.solid(s).outer, 512);
    }

    /// The volume of the solid meshed within `deflection` (closed): a measure that does not go through `signed_volume`.
    T mesh_volume(const Model<T> &m, SolidId s, T deflection)
    {
        MeshOptions<T> mo;
        mo.deflection = deflection;
        const auto msh = mesh(m, ShapeId{s}, mo);
        REQUIRE(msh.has_value());
        REQUIRE_EQ(open_sides(*msh), 0u);
        return gbs::brep::volume(*msh);
    }

    /**
     * The parity of the crossings of the ray from p along d with the triangles of a mesh (1
     * inside): a classification that does not go through `classify`. `grazing` when the ray passes
     * within 1e-9 (barycentric) of an edge of a triangle.
     */
    int mesh_parity(const Mesh<T> &msh, const point<T, 3> &p, const point<T, 3> &d, bool &grazing)
    {
        int n = 0;
        for (const auto &tr : msh.triangles)
        {
            const auto a = msh.vertices[tr[0]], b = msh.vertices[tr[1]], c = msh.vertices[tr[2]];
            const auto e1 = b - a, e2 = c - a, h = cross(d, e2);
            const T det = e1 * h;
            if (std::abs(det) < 1e-30)
                continue;
            const auto q0 = p - a;
            const T u = (q0 * h) / det;
            if (u < -1e-12 || u > 1. + 1e-12)
                continue;
            const auto q = cross(q0, e1);
            const T v = (d * q) / det;
            if (v < -1e-12 || u + v > 1. + 1e-12)
                continue;
            if (u < 1e-9 || v < 1e-9 || u + v > 1. - 1e-9)
                grazing = true;
            if ((e2 * q) / det > 0.)
                ++n;
        }
        return n % 2;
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
     * Valid, meshed closed, written to STEP and read back valid with as many faces (`read_back`:
     * not where a limit of the reader is met, design note, section 9.4).
     */
    void expect_whole(const Model<T> &m, SolidId r, T k, bool read_back = true)
    {
        const auto report = check(m, ShapeId{r});
        for (const auto &e : report.entries)
            MESSAGE(to_string(e.issue) << " " << e.detail);
        REQUIRE(report.ok());
        const auto msh = mesh(m, ShapeId{r});
        REQUIRE(msh.has_value());
        CHECK_EQ(open_sides(*msh), 0u);
        if (!msh->incomplete.empty())
            MESSAGE(msh->incomplete.size() << " face(s) of the mesh incomplete: refinement stopped short of its criteria");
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

    /**
     * A block: the square [-k, k]^2 less the wedge from the origin between the x axis and the
     * direction at `turn` degrees, swept along (lean k, lean_y k, k), the whole turned by R (`l_block`).
     * Its reentrant edge from the origin is concave, sharp; the two edges of the top at its end are
     * convex. The top is named "top", the other faces "side".
     */
    struct Block
    {
        Model<T> m;
        SolidId s;
        std::array<EdgeId, 2> at; ///< the two top edges at the reentrant corner
    };

    /// A rotation (rows), and the identity.
    using Rotation = std::array<point<T, 3>, 3>;
    constexpr Rotation identity{{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};

    /// The rotation by `angle` about the unit axis `a` (Rodrigues).
    Rotation rotation(point<T, 3> a, T angle)
    {
        a = a / norm(a);
        const T c = std::cos(angle), s = std::sin(angle), t = 1. - c;
        return Rotation{{{t * a[0] * a[0] + c, t * a[0] * a[1] - s * a[2], t * a[0] * a[2] + s * a[1]},
                         {t * a[0] * a[1] + s * a[2], t * a[1] * a[1] + c, t * a[1] * a[2] - s * a[0]},
                         {t * a[0] * a[2] - s * a[1], t * a[1] * a[2] + s * a[0], t * a[2] * a[2] + c}}};
    }

    point<T, 3> turned(const Rotation &R, const point<T, 3> &p) { return {R[0] * p, R[1] * p, R[2] * p}; }

    point<T, 3> back_of(const Rotation &R, const point<T, 3> &p) { return p[0] * R[0] + p[1] * R[1] + p[2] * R[2]; }

    Block l_block(T k, T turn, T lean = 0., T lean_y = 0., const Rotation &R = identity)
    {
        Block B;
        auto &m = B.m;
        const T a = turn * pi / 180.;
        std::vector<point<T, 3>> P{{-k, -k, 0.}, {k, -k, 0.}, {k, 0., 0.}, {0., 0., 0.}, {k * std::cos(a), k * std::sin(a), 0.}};
        if (turn < 135.)
            P.push_back({-k, k, 0.});
        for (auto &p : P)
            p = turned(R, p);
        const T tol = 1e-9 * k;
        std::vector<EdgeId> es;
        for (std::size_t i = 0; i < P.size(); ++i)
            es.push_back(unwrap(make_edge(m, P[i], P[(i + 1) % P.size()], tol)));
        MakeFaceOptions<T> mo;
        mo.tol = tol;
        SweepOptions<T> so;
        so.tol = tol;
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{turned(R, {0., 0., 0.}), turned(R, Z), turned(R, X)}}, std::array<T, 4>{-2 * k, 2 * k, -2 * k, 2 * k}),
                                        unwrap(make_wire(m, es, tol)), std::vector<WireId>{}, mo));
        B.s = solid_of(m, make_prism(m, f, turned(R, point<T, 3>{lean * k, lean_y * k, k}), so));
        const point<T, 3> corner{lean * k, lean_y * k, k};
        std::size_t n = 0;
        for (auto e : explore<EdgeId>(m, ShapeId{B.s}))
        {
            const auto &ed = m.edge(e);
            const bool top = std::abs(back_of(R, ed.curve->value((ed.u1 + ed.u2) / 2.))[2] - k) < 1e-9 * k;
            if (top && (norm(back_of(R, m.vertex(ed.v1).pnt) - corner) < 1e-9 * k || norm(back_of(R, m.vertex(ed.v2).pnt) - corner) < 1e-9 * k))
                B.at[std::min<std::size_t>(n++, 1)] = e;
        }
        REQUIRE_EQ(n, 2u);
        for (auto g : explore<FaceId>(m, ShapeId{B.s}))
        {
            const auto vs = explore<VertexId>(m, ShapeId{g});
            m.setName(ShapeId{g}, std::ranges::all_of(vs, [&](VertexId v) { return std::abs(back_of(R, m.vertex(v).pnt)[2] - k) < 1e-9 * k; }) ? "top" : "side");
        }
        return B;
    }

    /// The volume a fillet of radius r takes off along a length L of a straight edge between planes at right angles.
    T straight(T r, T L)
    {
        return (1. - pi / 4.) * r * r * L;
    }

    /// The volume the ball of radius r takes off rolling by `angle` round a sharp edge normal to a plane (Pappus: the area of the corner times the path of its centroid, r (10 - 3 pi) / (12 - 3 pi) from the edge).
    T rolled(T r, T angle)
    {
        return angle * (1. - pi / 4.) * r * r * r * (10. - 3. * pi) / (12. - 3. * pi);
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

    /**
     * A sector of an annulus about z (hub radius 0.1 k, outer 0.15 k, 60 degrees, height 0.06 k)
     * less a blade swept along x by 0.1 k from a profile in the plane x = 0.08 k, (u, v) = (z, -y).
     * The hub is named "hub", the faces of the blade "blade", the others "sector".
     */
    struct Sector
    {
        Model<T> m;
        SolidId s;
        std::vector<EdgeId> root;
    };

    template <typename Profile>
    Sector sector(T k, Profile &&profile)
    {
        Sector P;
        auto &m = P.m;
        const T RH = 0.1 * k, RS = 0.15 * k, H = 0.06 * k, a = pi / 6.;
        auto p = [&](T r, T t) { return point<T, 3>{r * std::cos(t), r * std::sin(t), 0.}; };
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
        const T x0 = 0.08 * k;
        auto pt = [&](T u, T v) { return point<T, 3>{x0, -v, u}; };
        auto seg = [&](T u1, T v1, T u2, T v2) { return line(pt(u1, v1), pt(u2, v2)); };
        auto arc = [&](T cu, T cv, T rr, T t1, T t2) { return curve(std::make_shared<EllipseCurve<T>>(rr, rr, ax2<T, 3>{{pt(cu, cv), X, Z}}, t1, t2)); };
        const auto pf = plane(ax2<T, 3>{{pt(0., 0.), X, Z}}, profile(seg, arc));
        const auto blade = solid_of(m, make_prism(m, pf, point<T, 3>{0.1 * k, 0., 0.}, so));
        BooleanOptions<T> bo;
        bo.tol *= k;
        const auto c = unwrap(cut(m, ShapeId{annulus}, ShapeId{blade}, bo));
        REQUIRE_EQ(c.solids.size(), 1u);
        P.s = c.solids.front();
        for (auto g : explore<FaceId>(m, ShapeId{P.s}))
        {
            const auto vs = explore<VertexId>(m, ShapeId{g});
            if (std::ranges::all_of(vs, [&](VertexId v) { return std::abs(std::hypot(m.vertex(v).pnt[0], m.vertex(v).pnt[1]) - RH) < 1e-6 * k; }))
                m.setName(ShapeId{g}, "hub");
            else if (std::ranges::all_of(vs, [&](VertexId v) { return std::abs(m.vertex(v).pnt[1]) < 0.01 * k && m.vertex(v).pnt[2] > 0.01 * k && m.vertex(v).pnt[2] < 0.05 * k; }))
                m.setName(ShapeId{g}, "blade");
            else
                m.setName(ShapeId{g}, "sector");
        }
        P.root = edges_between(m, P.s, "hub", "blade");
        return P;
    }

    /**
     * A plate [-4, 8] x [-4, 4] x [0, 3] mm (times k) less a blade through it whose nose is a
     * B-spline: an arc of the ellipse of semi-axes 0.368 and 0.25 mm about the end of its major
     * axis, interpolated, 0.42 mm across, turning by 132 degrees; its sides break from it by 9 and
     * 12 degrees (sharp edges, normal to the plate) and go to a round trailing edge of 1 mm
     * tangent to both, about 4 mm behind the nose. The face z = 0 is named "hub", the faces of the
     * blade "blade", the others "box".
     */
    Sector nosed_plate(T k)
    {
        Sector P;
        auto &m = P.m;
        const T mm = 1e-3 * k, tol = 1e-9 * k;
        MakeFaceOptions<T> mo;
        mo.tol = tol;
        SweepOptions<T> so;
        so.tol = tol;
        auto line = [&](const point<T, 3> &a, const point<T, 3> &b) { return unwrap(make_edge(m, a, b, tol)); };
        auto curve = [&](std::shared_ptr<Curve<T, 3>> c) { return unwrap(make_edge(m, std::move(c), tol)); };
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
        // (where the sides meet, behind the nose; the trailing edge on the bisector)
        const T det = uA[0] * (-uB[1]) - uA[1] * (-uB[0]);
        const T sa = ((B[0] - A[0]) * (-uB[1]) - (B[1] - A[1]) * (-uB[0])) / det;
        const P2 X0{A[0] + sa * uA[0], A[1] + sa * uA[1]};
        const T half = std::acos(uA[0] * uB[0] + uA[1] * uB[1]) / 2., R = 1. * mm;
        const P2 bis{uA[0] + uB[0], uA[1] + uB[1]};
        const T lb = std::hypot(bis[0], bis[1]), dc = R / std::sin(half);
        const P2 C{X0[0] + dc * bis[0] / lb, X0[1] + dc * bis[1] / lb};
        auto foot = [&](const P2 &o, const P2 &u) {
            const T l = (C[0] - o[0]) * u[0] + (C[1] - o[1]) * u[1];
            return P2{o[0] + l * u[0], o[1] + l * u[1]};
        };
        const P2 TA = foot(A, uA), TB = foot(B, uB);
        const T phA = std::atan2(TA[1] - C[1], TA[0] - C[0]), phB = std::atan2(TB[1] - C[1], TB[0] - C[0]);
        const auto nose = curve(std::make_shared<BSCurve<T, 3>>(interpolate<T, 3>(q, ts, std::size_t{3})));
        const auto te = curve(std::make_shared<EllipseCurve<T>>(R, R, ax2<T, 3>{{pt(C), Z, X}}, phA, phB < phA ? phB + 2. * pi : phB));
        const T x0 = -4. * mm, x1 = 8. * mm, y = 4. * mm, h = 3. * mm;
        const auto outer = unwrap(make_wire(m, std::vector<EdgeId>{line({x0, -y, 0.}, {x1, -y, 0.}), line({x1, -y, 0.}, {x1, y, 0.}), line({x1, y, 0.}, {x0, y, 0.}), line({x0, y, 0.}, {x0, -y, 0.})}, tol));
        const auto hole = unwrap(make_wire(m, std::vector<EdgeId>{nose, line(pt(B), pt(TB)), te, line(pt(TA), pt(A))}, tol));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-100 * mm, 100 * mm, -100 * mm, 100 * mm}), outer,
                                        std::vector<WireId>{hole}, mo));
        P.s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}, so));
        for (auto g : explore<FaceId>(m, ShapeId{P.s}))
        {
            const auto vs = explore<VertexId>(m, ShapeId{g});
            auto all = [&](auto &&f) { return std::ranges::all_of(vs, [&](VertexId v) { return f(m.vertex(v).pnt); }); };
            if (all([&](const point<T, 3> &p) { return std::abs(p[2]) < 1e-6 * mm; }))
                m.setName(ShapeId{g}, "hub");
            else if (all([&](const point<T, 3> &p) { return std::abs(p[1]) < y - mm && p[0] > x0 + mm && p[0] < x1 - mm; }))
                m.setName(ShapeId{g}, "blade");
            else
                m.setName(ShapeId{g}, "box");
        }
        P.root = edges_between(m, P.s, "hub", "blade");
        return P;
    }
}

TEST(tests_brep_fillet_sharp_corner, round_the_reentrant_edge_of_a_block)
{
    // the two top edges of a block at its reentrant corner, filleted: they part there round the
    // sharp edge (concave, the fillets convex). Each fillet ends on the arc of its ball that
    // touches the edge, and the ball rolls round the edge on the top a quarter turn: the corner
    // is a quarter of the torus of its centre circle (radius r round the edge), pinched on the
    // edge. It was refused ("two blends at a vertex that neither cut one another nor meet on the
    // sharp edge"). The volume taken off: the two straight fillets, and the corner by Pappus,
    // measured on a closed mesh and by signed_volume
    for (const T k : {1e-3, 1., 1e3})
    {
        INFO("scale " << k);
        auto B = l_block(k, 90.);
        auto &m = B.m;
        const T r = 0.2 * k;
        given_edges(m, B.s);
        const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, r, scaled(k));
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_whole(m, *res, k);
        CHECK_EQ(explore<FaceId>(m, ShapeId{*res}).size(), explore<FaceId>(m, ShapeId{B.s}).size() + 3u);
        CHECK_EQ(unnamed(m, *res), 3u);
        const T contact = contact_kink(m, *res), arcs = arc_kink(m, *res);
        MESSAGE("scale " << k << ": largest kink " << contact << " across the contacts, " << arcs << " across the arcs");
        CHECK_LE(contact, tangency);
        CHECK_LE(arcs, tangency);
        const T exact = straight(r, 2. * k) + rolled(r, pi / 2.);
        const T by_mesh = mesh_volume(m, B.s, 1e-7 * k) - mesh_volume(m, *res, 1e-7 * k);
        const T by_integral = volume(m, B.s) - volume(m, *res);
        MESSAGE("scale " << k << ": taken off " << by_mesh << " (mesh), " << by_integral << " (signed_volume) for " << exact);
        CHECK_LT(std::abs(by_mesh / exact - 1.), 1e-3);
        CHECK_LT(std::abs(by_integral / exact - 1.), 1e-4);
    }
}

TEST(tests_brep_fillet_sharp_corner, round_corners_of_any_angle)
{
    // the reentrant corner of 30 to 179.7 degrees: the ball rolls by 150 to 0.3 degrees round the
    // edge. A corner narrower than the limit of a joint (its two balls within it) is a joint of a
    // chain (`nearly_flat_corners`)
    for (const T turn : {30., 120., 150., 170., 179., 179.7})
    {
        INFO("turn " << turn);
        auto B = l_block(1., turn);
        auto &m = B.m;
        given_edges(m, B.s);
        const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.2);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_whole(m, *res, 1.);
        CHECK_EQ(unnamed(m, *res), 3u);
        CHECK_LE(contact_kink(m, *res), tangency);
        CHECK_LE(arc_kink(m, *res), tangency);
    }
}

TEST(tests_brep_fillet_sharp_corner, round_a_leaning_edge)
{
    // the sharp edge leaning by 1.1 degrees off the normal of the top: the balls of the two
    // fillets touch it at points 4e-3 r apart; the edge is split at both, its part between them
    // bounds the corner and the side whose fillet ends nearer the top
    {
        // leaning over the corner: the ball rolling round the edge reaches into its own envelope
        // near the edge by 5e-5 r (at r = 0.1, half of approx_tol); past the edge of regression of
        // that fold, over the last 2.6 % of the arc between the corner and the second fillet, the
        // envelope turns back, its normal reversed. Refused however shallow the fold (design note,
        // section 9, decision 6), saying what to do, the model left as it was
        auto B = l_block(1., 90., 0.02);
        auto &m = B.m;
        const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
        const auto before = count();
        const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.1);
        REQUIRE_FALSE(res.has_value());
        MESSAGE(res.error().message);
        CHECK_EQ(res.error().reason, RefusalReason::Geometry);
        CHECK_NE(res.error().message.find("turns back on itself"), std::string::npos);
        CHECK_NE(res.error().message.find("fillet that edge first"), std::string::npos);
        CHECK_EQ(count(), before);
    }
    // leaning away from the corner: no fold reaches the arcs, built. Not read back from STEP: the
    // reader projects the sharp edge between the contacts again on the corner, rather than take
    // the pcurve written (u = 1, exact), and the side of the corner there stops moving at its end
    // (its points within (dv)^2 of the end): projected 0.125 short of it in v, 1.6e-5 off, over
    // the tolerance of the edge read (a limit of the reader: written exactly, the surface and
    // that pcurve; 8.9e-6 off with contracted multiply-adds, within it)
    auto B = l_block(1., 90., -0.02);
    auto &m = B.m;
    const auto before = explore<EdgeId>(m, ShapeId{B.s}).size();
    given_edges(m, B.s);
    const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.1);
    INFO((res ? std::string("built") : res.error().message));
    REQUIRE(res.has_value());
    expect_whole(m, *res, 1., false);
    CHECK_EQ(unnamed(m, *res), 3u);
    const T contact = contact_kink(m, *res), arcs = arc_kink(m, *res);
    MESSAGE("leaning away by 1.1 degrees: largest kink " << contact << " across the contacts, " << arcs << " across the arcs");
    CHECK_LE(contact, tangency);
    CHECK_LE(arcs, tangency);
    // (the two edges filleted become two contacts each, plus the arcs, the hub arc and the sharp edge in three)
    CHECK_GT(explore<EdgeId>(m, ShapeId{*res}).size(), before);
}

TEST(tests_brep_fillet_sharp_corner, a_nearly_upright_edge)
{
    // the reentrant edge of the block leaning by 1e-7 to 2.5e-6 (rad) in x and in y, the noise of
    // an edge upright in another system: the balls touch it at points up to a few 1e-7 apart, the
    // side of the corner on it nearly a point. The arcs of the fillets are put on the end sections
    // of the corner: projected on its surface, an end of an arc landed anywhere along that side
    // (check true, but the volume 15 to 25 % off and the default mesh folded). The part of the
    // sharp edge along the corner keeps the parameter of the edge, over a few 1e-7 near 0.8: an
    // ulp of it moved its pcurve by 1e-9, and classify put points deep in the solid outside (from
    // 5e-7 to 2e-6). Against the parity of rays through a fine mesh, at 300 points round the corner
    const T r = 0.2;
    const T exact = straight(r, 2.) + rolled(r, pi / 2.);
    for (const T lean : {1e-7, 5e-7, 1e-6, 2e-6, 2.5e-6})
        for (const bool along_y : {false, true})
        {
            INFO("lean " << lean << (along_y ? " in y" : " in x"));
            auto B = along_y ? l_block(1., 90., 0., lean) : l_block(1., 90., lean);
            auto &m = B.m;
            given_edges(m, B.s);
            const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, r, scaled(1.));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            REQUIRE(check(m, ShapeId{*res}).ok());
            CHECK_LT(std::abs((volume(m, B.s) - volume(m, *res)) / exact - 1.), 1e-4);
            const auto msh = mesh(m, ShapeId{*res});
            REQUIRE(msh.has_value());
            CHECK_EQ(open_sides(*msh), 0u);
            CHECK(msh->folded.empty());
            CHECK_LT(std::abs((gbs::brep::volume(*msh) - volume(m, *res)) / exact), 0.05);
            CHECK_LE(arc_kink(m, *res), tangency);
            MeshOptions<T> mo;
            mo.deflection = 1e-6;
            const auto fine = mesh(m, ShapeId{*res}, mo);
            REQUIRE(fine.has_value());
            std::size_t compared = 0, differ = 0;
            for (int i = 0; i < 300; ++i)
            {
                // (points spread by a fixed sequence over the box of 3 r round the corner)
                const T a = std::fmod(0.618034 * i, 1.), b = std::fmod(0.7548777 * i, 1.), c = std::fmod(0.5698403 * i, 1.);
                const point<T, 3> p{0.6 * (2. * a - 1.), 0.6 * (2. * b - 1.), 1. - 0.6 * c};
                bool g1 = false, g2 = false;
                const int x1 = mesh_parity(*fine, p, point<T, 3>{0.31, 0.53, 0.79}, g1), x2 = mesh_parity(*fine, p, point<T, 3>{-0.61, 0.23, 0.41}, g2);
                if (g1 || g2 || x1 != x2)
                    continue;
                const auto l = classify(m, *res, p, 1e-12);
                if (l == Location::On)
                    continue;
                ++compared;
                differ += (l == Location::In) != (x1 == 1) ? 1 : 0;
            }
            CHECK_GT(compared, 250u);
            CHECK_EQ(differ, 0u);
        }
    // leaning by 3e-6 to 1e-5: the normal of the corner reversed at its point nearest the sharp
    // edge only, the rounding of a normal next to a side nearly a point; refused (design note,
    // section 9.5), without the advice of a fold; at 1e-5 in x, its normal not approximated
    for (const T lean : {3e-6, 5e-6, 1e-5})
        for (const bool along_y : {false, true})
        {
            INFO("lean " << lean << (along_y ? " in y" : " in x"));
            auto B = along_y ? l_block(1., 90., 0., lean) : l_block(1., 90., lean);
            auto &m = B.m;
            const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
            const auto before = count();
            const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, r, scaled(1.));
            REQUIRE_FALSE(res.has_value());
            INFO(res.error().message);
            // (at 1e-5 in x, or a few ulps off, the normal not approximated: a fold of 1.8e-12, said)
            if (res.error().reason == RefusalReason::Approximation)
                CHECK_NE(res.error().message.find("reaches into its own envelope"), std::string::npos);
            else
            {
                CHECK_EQ(res.error().reason, RefusalReason::Geometry);
                CHECK_NE(res.error().message.find("reversed at its point nearest that edge"), std::string::npos);
                CHECK_EQ(res.error().message.find("fillet that edge first"), std::string::npos);
            }
            CHECK_EQ(count(), before);
        }
}

TEST(tests_brep_fillet_sharp_corner, refuse_an_edge_leaning_away_without_a_fold)
{
    // leaning away from the corner by 1e-3 in x: the normal of the corner is not approximated
    // within angular_tol (the foot of the ball goes out and back along the sharp edge), with no
    // fold: the depth measured, a few 1e-16, is the rounding. Refused without saying that the ball
    // reaches into its envelope, nor to fillet the edge; the model left as it was
    auto B = l_block(1., 90., -1e-3);
    auto &m = B.m;
    const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
    const auto before = count();
    const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.2, scaled(1.));
    REQUIRE_FALSE(res.has_value());
    MESSAGE(res.error().message);
    CHECK_EQ(res.error().reason, RefusalReason::Approximation);
    CHECK_NE(res.error().message.find("does not reach into its own envelope"), std::string::npos);
    CHECK_EQ(res.error().message.find("fillet that edge first"), std::string::npos);
    CHECK_EQ(count(), before);
}

TEST(tests_brep_fillet_sharp_corner, nearly_flat_corners)
{
    // corners of 179.9 to 179.99999 degrees, at three scales: tangent for a chain (their edges
    // within 1e-6 on the cosine), they went to the joint of a chain, which refused balls farther
    // apart than its limit (179.92 to 179.9995 degrees). Their balls apart beyond the limit of a
    // joint (10 tol and the approx_tol), the ball rolls round the sharp edge: one face; within it
    // (179.9999 degrees and flatter), the fillets join on an arc as a chain, their kink that of
    // the corner. The derivatives of the corner over the cube root of epsilon in phi at least: over
    // 1e-4 of a span of 1.7e-5 (179.999 degrees), the rounding of the stations turned its normal
    // near the sharp edge by 2e-4
    for (const T k : {1e-3, 1., 1e3})
        for (const T turn : {179.9, 179.92, 179.95, 179.99, 179.995, 179.999, 179.9995, 179.9999, 179.99999})
        {
            INFO("scale " << k << " turn " << turn);
            auto B = l_block(k, turn);
            auto &m = B.m;
            given_edges(m, B.s);
            const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.2 * k, scaled(k));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            // (at 179.9995 degrees the corner is 8.7e-6 rad wide: read back since the reader keeps
            // the pcurves written)
            expect_whole(m, *res, k);
            CHECK_EQ(unnamed(m, *res), turn < 179.9999 ? 3u : 2u);
            CHECK_LE(contact_kink(m, *res), tangency);
            CHECK_LE(arc_kink(m, *res), tangency);
        }
}

TEST(tests_brep_fillet_sharp_corner, a_corner_turned_off_the_axes)
{
    // the block turned by 0.7 rad about (1, 2, 3): its coordinates rounded. At 90 to 179.99
    // degrees, built and tangent, whatever the rounding: the angle of the turn also a few ulps
    // off 0.7 (the cosine and sine of another libm, or other contractions of the arithmetic, round
    // the block otherwise). The side of the corner on the sharp edge is a point, the corner moving
    // there as the square of the distance to it: the feet of the stations there pinned to the bit,
    // its poles equal, its derivatives taken on their differences. Without, the rounding of the
    // coordinates turned its normal next to that side by up to 2.5e-5 at 179.99 degrees, built or
    // refused depending on the draw
    std::size_t draws = 0;
    T worst = 0;
    for (const int ulps : {0, -17, -6, -2, 5, 17})
    {
        T angle = 0.7;
        for (int i = 0; i < std::abs(ulps); ++i)
            angle = std::nextafter(angle, ulps < 0 ? 0. : 1.);
        const auto R = rotation({1., 2., 3.}, angle);
        for (const T k : {1e-3, 1., 1e3})
            for (const T turn : {90., 179.7, 179.9, 179.99})
            {
                INFO("ulps " << ulps << " scale " << k << " turn " << turn);
                auto B = l_block(k, turn, 0., 0., R);
                auto &m = B.m;
                given_edges(m, B.s);
                const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.2 * k, scaled(k));
                INFO((res ? std::string("built") : res.error().message));
                REQUIRE(res.has_value());
                ++draws;
                // (the corners read back from STEP once, at the angle of 0.7 rad)
                expect_whole(m, *res, k, ulps == 0);
                CHECK_EQ(unnamed(m, *res), 3u);
                const T contact = contact_kink(m, *res), arcs = arc_kink(m, *res);
                CHECK_LE(contact, tangency);
                CHECK_LE(arcs, tangency);
                worst = std::max({worst, contact, arcs});
            }
    }
    CHECK_EQ(draws, 72u);
    MESSAGE("turned off the axes, 72 draws: largest kink " << worst << " across the contacts and the arcs");
}

TEST(tests_brep_fillet_sharp_corner, refuse_a_folding_corner)
{
    // the sharp edge leaning by 5.7 degrees: the ball rolling round it reaches into its own
    // envelope near the edge by about 0.13 lambda^2 r, 2.5e-4 at r = 0.2, over approx_tol. Only
    // the envelope is built (the exact fillet is the envelope cut along its self-intersection):
    // refused, saying what to do, the model left as it was
    auto B = l_block(1., 90., 0.1);
    auto &m = B.m;
    const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
    const auto before = count();
    const auto res = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.2);
    REQUIRE_FALSE(res.has_value());
    MESSAGE(res.error().message);
    CHECK_EQ(res.error().reason, RefusalReason::Geometry);
    CHECK_NE(res.error().message.find("reaches into its own envelope"), std::string::npos);
    CHECK_NE(res.error().message.find("fillet that edge first"), std::string::npos);
    names_the_sharp_edge(m, B.s, res.error(), {B.at[0], B.at[1]});
    CHECK_EQ(count(), before);
    // at a smaller radius the fold is within approx_tol, but reaches the arcs: refused as
    // reversed over 12.5 % of an arc, or as a surface not approximated within angular_tol where
    // the skinning meets the fold first (the rounding decides: without contracted multiply-adds,
    // as before the derivatives of a surface were taken on the differences of its poles); either
    // way saying how deep the fold is
    const auto small = fillet(m, B.s, std::vector<EdgeId>{B.at[0], B.at[1]}, 0.002);
    REQUIRE_FALSE(small.has_value());
    MESSAGE(small.error().message);
    if (small.error().reason == RefusalReason::Approximation)
        CHECK_NE(small.error().message.find("reaches into its own envelope"), std::string::npos);
    else
    {
        CHECK_EQ(small.error().reason, RefusalReason::Geometry);
        CHECK_NE(small.error().message.find("turns back on itself"), std::string::npos);
    }
    CHECK_NE(small.error().message.find("fillet that edge first"), std::string::npos);
    names_the_sharp_edge(m, B.s, small.error(), {B.at[0], B.at[1]});
    CHECK_EQ(count(), before);
    // leaning by 2.9 degrees, at r = 0.01: the fold within approx_tol, but reaching the arc
    // between the corner and the second fillet over its last 6.7 %: refused as reversed, or, where
    // the skinning meets that sliver at a point it checks first, as a normal not approximated
    // (the rounding decides: without contracted multiply-adds). Either way the fold given, the
    // advice to fillet that edge first and the sharp edge named
    auto L = l_block(1., 90., 0.05);
    const auto before2 = std::array{L.m.template ids<FaceId>().size(), L.m.template ids<EdgeId>().size(), L.m.template ids<VertexId>().size()};
    const auto res2 = fillet(L.m, L.s, std::vector<EdgeId>{L.at[0], L.at[1]}, 0.01);
    REQUIRE_FALSE(res2.has_value());
    MESSAGE(res2.error().message);
    if (res2.error().reason == RefusalReason::Approximation)
        CHECK_NE(res2.error().message.find("reaches into its own envelope"), std::string::npos);
    else
    {
        CHECK_EQ(res2.error().reason, RefusalReason::Geometry);
        CHECK_NE(res2.error().message.find("turns back on itself"), std::string::npos);
    }
    CHECK_NE(res2.error().message.find("fillet that edge first"), std::string::npos);
    names_the_sharp_edge(L.m, L.s, res2.error(), {L.at[0], L.at[1]});
    CHECK_EQ((std::array{L.m.template ids<FaceId>().size(), L.m.template ids<EdgeId>().size(), L.m.template ids<VertexId>().size()}), before2);
}

TEST(tests_brep_fillet_sharp_corner, concave_fillets_round_a_convex_edge)
{
    // an L-shaped pocket in a block: the edges of its floor are concave, the edge of its
    // reentrant corner convex. The concave fillets of the floor at that corner part round it:
    // the ball, outside the solid, rolls round the edge on the floor
    Model<T> m;
    auto square = [&](T x0, T y0, T x1, T y1, T z) {
        std::vector<EdgeId> es;
        const std::array<point<T, 3>, 4> q{{{x0, y0, z}, {x1, y0, z}, {x1, y1, z}, {x0, y1, z}}};
        for (std::size_t i = 0; i < 4; ++i)
            es.push_back(unwrap(make_edge(m, q[i], q[(i + 1) % 4])));
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z}, Z, X}}, std::array<T, 4>{-4., 4., -4., 4.}), unwrap(make_wire(m, es))));
    };
    const auto box = solid_of(m, make_prism(m, square(-2., -2., 2., 2., 0.), point<T, 3>{0., 0., 2.}));
    // the pocket: the L of the square [-1, 1]^2 less its quadrant x, y > 0, from z = 1 up
    std::vector<EdgeId> es;
    const std::array<point<T, 3>, 6> P{{{-1., -1., 1.}, {1., -1., 1.}, {1., 0., 1.}, {0., 0., 1.}, {0., 1., 1.}, {-1., 1., 1.}}};
    for (std::size_t i = 0; i < 6; ++i)
        es.push_back(unwrap(make_edge(m, P[i], P[(i + 1) % 6])));
    const auto lf = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 1.}, Z, X}}, std::array<T, 4>{-4., 4., -4., 4.}), unwrap(make_wire(m, es))));
    const auto pocket = solid_of(m, make_prism(m, lf, point<T, 3>{0., 0., 2.}));
    const auto c = unwrap(cut(m, ShapeId{box}, ShapeId{pocket}));
    REQUIRE_EQ(c.solids.size(), 1u);
    const auto s = c.solids.front();
    name_all(m, s, "given");
    // the two edges of the floor (z = 1) at the reentrant corner (0, 0, 1)
    std::vector<EdgeId> at;
    for (auto e : explore<EdgeId>(m, ShapeId{s}))
    {
        const auto &ed = m.edge(e);
        const bool floor = std::abs(ed.curve->value((ed.u1 + ed.u2) / 2.)[2] - 1.) < 1e-9;
        if (floor && (norm(m.vertex(ed.v1).pnt - point<T, 3>{0., 0., 1.}) < 1e-9 || norm(m.vertex(ed.v2).pnt - point<T, 3>{0., 0., 1.}) < 1e-9))
            at.push_back(e);
    }
    REQUIRE_EQ(at.size(), 2u);
    const T r = 0.2;
    given_edges(m, s);
    const auto res = fillet(m, s, at, r);
    INFO((res ? std::string("built") : res.error().message));
    REQUIRE(res.has_value());
    expect_whole(m, *res, 1.);
    CHECK_EQ(unnamed(m, *res), 3u);
    CHECK_LE(contact_kink(m, *res), tangency);
    CHECK_LE(arc_kink(m, *res), tangency);
    // material added: the two straight fillets and the corner
    const T exact = straight(r, 2.) + rolled(r, pi / 2.);
    const T added = mesh_volume(m, *res, 1e-7) - mesh_volume(m, s, 1e-7);
    MESSAGE("added " << added << " for " << exact);
    CHECK_LT(std::abs(added / exact - 1.), 1e-3);
}

TEST(tests_brep_fillet_sharp_corner, blade_with_a_square_trailing_edge)
{
    // a blade of round leading edge (2 mm) and trailing edge cut square on the hub of a sector:
    // its root filleted at 2, 1 and 0.1 mm at the scales 1e-3, 1 and 1e3. At its two corners of
    // 90 degrees the fillets part round the sharp edges of the blade. Refused before ("two blends
    // at a vertex that neither cut one another nor meet on the sharp edge")
    auto profile = [](T k) {
        return [k](auto &&seg, auto &&arc) {
            const T rl = 0.002 * k, z1 = 0.02 * k, z2 = 0.04 * k;
            return std::vector<EdgeId>{seg(z1, -rl, z2, -rl), seg(z2, -rl, z2, rl), seg(z2, rl, z1, rl), arc(z1, 0., rl, pi / 2., 3. * pi / 2.)};
        };
    };
    for (const T k : {1e-3, 1., 1e3})
        for (const T r : {0.002, 0.001, 0.0001})
        {
            INFO("scale " << k << ", r " << r);
            auto P = sector(k, profile(k));
            auto &m = P.m;
            REQUIRE_EQ(P.root.size(), 4u);
            given_edges(m, P.s);
            const auto res = fillet(m, P.s, P.root, r * k, scaled(k));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            // (the hub curved: the balls touch the sharp edges at points up to 3e-4 r apart, a
            // side of the corner on the sharp edge nearly a point. Read back but at 1 mm at the
            // scale 1e-3 (a loop of the hub read short of its seam by the reader: the shell
            // returned, not the solid) and at 2 mm at the scale 1 (an edge read 1e-5 off its
            // surface, approx_tol of the writer: `check` false), limits of the reader,
            // `step_reader.md` section 14.4)
            const bool reader_limit = (k == 1e-3 && r == 0.001) || (k == 1. && r == 0.002);
            expect_whole(m, *res, k, !reader_limit);
            // four fillets, two corners
            CHECK_EQ(unnamed(m, *res), 6u);
            const T contact = contact_kink(m, *res), arcs = arc_kink(m, *res);
            MESSAGE("scale " << k << ", r " << r << ": largest kink " << contact << " across the contacts, " << arcs << " across the arcs");
            CHECK_LE(contact, tangency);
            CHECK_LE(arcs, tangency);
        }
}

TEST(tests_brep_fillet_sharp_corner, blade_with_ends_of_segments)
{
    // a blade whose ends are made of segments turning by 15 degrees (24 corners of 15 degrees and
    // 4 of 7.5 degrees), its segments 0.39 mm long, filleted at 2 and 0.1 mm: each corner rolled
    // round its sharp edge, the fillets of the segments between them. Refused before ("two blends
    // at a vertex do not meet along a curve across the narrower")
    auto profile = [](auto &&seg, auto &&) {
        const T rl = 0.0015, z1 = 0.02, z2 = 0.04;
        const int n = 12;
        std::vector<std::array<T, 2>> q;
        for (int i = 0; i <= n; ++i)
            q.push_back({z2 + rl * std::cos(-pi / 2. + pi * i / n), rl * std::sin(-pi / 2. + pi * i / n)});
        for (int i = 0; i <= n; ++i)
            q.push_back({z1 + rl * std::cos(pi / 2. + pi * i / n), rl * std::sin(pi / 2. + pi * i / n)});
        std::vector<EdgeId> r;
        for (std::size_t i = 0; i < q.size(); ++i)
            r.push_back(seg(q[i][0], q[i][1], q[(i + 1) % q.size()][0], q[(i + 1) % q.size()][1]));
        return r;
    };
    // (the hub curved, the sharp edges of the segments lean off its normal: at some of the 52
    // arcs the envelope turns back near the edge, over up to 2.6 % of the arc at 2 mm, its normal
    // reversed there. Refused however shallow the fold, design note, section 9, decision 6, the
    // model left as it was)
    for (const T r : {0.002, 0.0001})
    {
        INFO("r " << r);
        auto P = sector(1., profile);
        auto &m = P.m;
        REQUIRE_EQ(P.root.size(), 26u);
        const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
        const auto before = count();
        const auto res = fillet(m, P.s, P.root, r, scaled(1.));
        REQUIRE_FALSE(res.has_value());
        MESSAGE("r " << r << ": " << res.error().message);
        // (the normal turning fast next to the edge where the fold reaches the arcs: refused as
        // the corner cannot be approximated, or for the sliver reversed, the fold given either way)
        CHECK((res.error().reason == RefusalReason::Geometry || res.error().reason == RefusalReason::Approximation));
        CHECK_NE(res.error().message.find("turns back on itself"), std::string::npos);
        CHECK_NE(res.error().message.find("fillet that edge first"), std::string::npos);
        names_the_sharp_edge(m, P.s, res.error(), P.root);
        CHECK_EQ(count(), before);
    }
}

TEST(tests_brep_fillet_sharp_corner, blade_of_rectangular_section)
{
    // the blade of the guide, 1.2 mm thick, on the curved hub: its sharp edges lean 6e-3 rad off
    // the normal of the hub toward its corners. Built up to 0.8 mm, its arcs tangent within
    // angular_tol: the foot of the ball moves along the sharp edge, the arc meeting the edge at
    // that small angle, and the normal of the corner next to the edge follows the part of S_v
    // across it, a few 1e-9 of the span (its derivatives taken along the edge, `skinned`; the
    // rounding of the foot across it gave 2.5e-5 at 0.1 mm, 2.1e-5 at 0.8 mm before). Refused at
    // 2 mm, the fold given; the refusal names the sharp edge after the two edges of the root
    auto profile = [](auto &&seg, auto &&) {
        const T t = 0.0006, z1 = 0.02, z2 = 0.04;
        return std::vector<EdgeId>{seg(z1, -t, z2, -t), seg(z2, -t, z2, t), seg(z2, t, z1, t), seg(z1, t, z1, -t)};
    };
    for (const T r : {0.0001, 0.0004, 0.0008})
    {
        INFO("r " << r);
        auto P = sector(1., profile);
        given_edges(P.m, P.s);
        const auto res = fillet(P.m, P.s, P.root, r);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        CHECK(check(P.m, ShapeId{*res}).ok());
        CHECK_EQ(unnamed(P.m, *res), 8u);
        const T contact = contact_kink(P.m, *res), arcs = arc_kink(P.m, *res);
        MESSAGE("r " << r << ": largest kink " << contact << " across the contacts, " << arcs << " across the arcs");
        CHECK_LE(contact, tangency);
        CHECK_LE(arcs, tangency);
    }
    auto P = sector(1., profile);
    const auto res = fillet(P.m, P.s, P.root, 0.002);
    REQUIRE_FALSE(res.has_value());
    MESSAGE("r 0.002: " << res.error().message);
    CHECK((res.error().reason == RefusalReason::Geometry || res.error().reason == RefusalReason::Approximation));
    CHECK_NE(res.error().message.find("turns back on itself"), std::string::npos);
    CHECK_NE(res.error().message.find("fillet that edge first"), std::string::npos);
    names_the_sharp_edge(P.m, P.s, res.error(), P.root);
}

TEST(tests_brep_fillet_sharp_corner, leading_edge_of_a_rotor)
{
    // the root of a rotor blade round its leading edge (a piece of the fluid, the faces of the
    // blade sewn within 2.5e-6): the leading edge (0.57 mm along the hub) meets the sides at
    // sharp edges of 9.4 and 12.3 degrees, leaning 14 degrees off the hub. Filleted at 0.2 and 0.1
    // mm, under the radius of the leading edge times about 2: the fillets part round both
    // edges. (At 0.5 and 1 mm, built at the second try of the fillet of the leading edge,
    // tests_brep_fillet_narrow_face; at 2 mm, refused: a contact runs off its face)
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
    for (const T r : {0.0002, 0.0001})
    {
        INFO("r = " << r);
        const auto res = fillet(m, s, root, r);
        INFO((res ? std::string("built") : res.error().message));
        REQUIRE(res.has_value());
        expect_whole(m, *res, 1e-3);
        std::multiset<std::string> named;
        for (auto g : explore<FaceId>(m, ShapeId{*res}))
            if (const auto n = m.name(ShapeId{g}); !n.empty())
                named.insert(n);
        CHECK_EQ(named, given);
        CHECK_EQ(unnamed(m, *res), 5u);
        const T contact = contact_kink(m, *res, "box"), arcs = arc_kink(m, *res);
        MESSAGE("r = " << r << ": largest kink " << contact << " across the contacts, " << arcs << " across the arcs");
        CHECK_LE(contact, tangency);
        // (the ball of the corner touches the sharp edge as the side of the first fillet has it,
        // the ball of the second fillet as its own side has it: within the gap of the faces there,
        // up to 2.5e-6, a kink of that gap over r at their arc)
        CHECK_LE(arcs, 2.5e-6 / r + tangency);
    }
    const auto too_large = fillet(m, s, root, 0.002);
    REQUIRE_FALSE(too_large.has_value());
    CHECK_EQ(too_large.error().reason, RefusalReason::TooLarge);
}

TEST(tests_brep_fillet_sharp_corner, a_mitre_where_the_edge_has_their_convexity)
{
    // the blade with its sides turned inward by 0.3 degrees at its round leading edge: those
    // corners are concave for the blade, the sharp edges convex as the fillets. The fillets cut
    // one another there (a mitre), not rolled round the edge; the curve of the mitre of so small
    // a break is not approximated: refused, the model left as it was (the corners of the trailing
    // edge, rolled, were refused before it, "the contacts of two blends at a vertex do not cross")
    auto profile = [](auto &&seg, auto &&arc) {
        const T rl = 0.002, z1 = 0.02, z2 = 0.04, sp = (z2 - z1) * std::tan(0.3 * pi / 180.);
        return std::vector<EdgeId>{seg(z1, -rl, z2, -rl - sp), seg(z2, -rl - sp, z2, rl + sp), seg(z2, rl + sp, z1, rl), arc(z1, 0., rl, pi / 2., 3. * pi / 2.)};
    };
    auto P = sector(1., profile);
    auto &m = P.m;
    REQUIRE_EQ(P.root.size(), 4u);
    const auto count = [&] { return std::array{m.template ids<FaceId>().size(), m.template ids<EdgeId>().size(), m.template ids<VertexId>().size()}; };
    const auto before = count();
    const auto res = fillet(m, P.s, P.root, 0.002);
    REQUIRE_FALSE(res.has_value());
    CHECK_EQ(res.error().reason, RefusalReason::Approximation);
    CHECK_NE(res.error().message.find("mitre curve"), std::string::npos);
    CHECK_EQ(count(), before);
}

namespace
{
    /**
     * The triangles of the mesh of s folded back on a neighbour (their normals opposite across a
     * side) where one of the two is on a face made (no name): their number, how many touch a face
     * of `corners`, and the largest distance from the middle of their common side to the nearest
     * of `points`.
     */
    struct Folds
    {
        std::size_t count = 0, on_corners = 0;
        T farthest = 0;
    };

    Folds folds_of_the_mesh(const Model<T> &m, SolidId s, const std::vector<FaceId> &corners, const std::vector<point<T, 3>> &points)
    {
        const auto msh = mesh(m, ShapeId{s});
        REQUIRE(msh.has_value());
        std::vector<FaceId> face(msh->triangles.size());
        for (const auto &fr : msh->faces)
            for (std::uint32_t i = 0; i < fr.count; ++i)
                face[fr.first + i] = fr.face;
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::pair<point<T, 3>, std::size_t>> across;
        Folds f;
        for (std::size_t t = 0; t < msh->triangles.size(); ++t)
        {
            const auto &tr = msh->triangles[t];
            const auto a = msh->vertices[tr[0]], b = msh->vertices[tr[1]], c = msh->vertices[tr[2]];
            const auto n = cross(b - a, c - a);
            for (int i = 0; i < 3; ++i)
            {
                const auto key = std::minmax({std::uint32_t(tr[i]), std::uint32_t(tr[(i + 1) % 3])});
                const auto it = across.find(key);
                if (it == across.end())
                {
                    across[key] = {n, t};
                    continue;
                }
                const auto &[o, t2] = it->second;
                if (!(m.name(ShapeId{face[t]}).empty() || m.name(ShapeId{face[t2]}).empty()) || !(n * o < -0.5 * norm(n) * norm(o)))
                    continue;
                ++f.count;
                if (std::ranges::contains(corners, face[t]) || std::ranges::contains(corners, face[t2]))
                    ++f.on_corners;
                const auto mid = (msh->vertices[key.first] + msh->vertices[key.second]) / 2.;
                T d = std::numeric_limits<T>::max();
                for (const auto &q : points)
                    d = std::min(d, norm(mid - q));
                f.farthest = std::max(f.farthest, d);
            }
        }
        return f;
    }
}

TEST(tests_brep_fillet_sharp_corner, arcs_round_a_nose_of_b_spline)
{
    // a blade whose nose is a B-spline between flat sides, at sharp edges normal to the hub: the
    // fillet round the nose is a B-spline surface, its end arc within its approximation of the
    // balls (about 1e-11 here) off the end section of the corner, made of the exact ball. The
    // corner has its side on the sharp edge at one point, its stations all tangent to the edge
    // there: within (1 - u) r of that point it moves along v by (1 - u)^2 r, so that the arc,
    // projected on it, lands off its end section by that gap over (1 - u)^2 r, and the normal
    // there turns with v (by 1.6e-2 at 0.999 of the arc of 0.5 mm). The faces are tangent along
    // the arc where their pcurves put it, to the end; the normal where the arc projects, out to
    // a few 1e-2 of r from that end (design note, section 9.8). The mesh of the corners folds in
    // that same strip, within a triangle of that point (design note, section 10.5): its folds are
    // counted and placed, all on the corners and within 0.1 r of the point. Read back from STEP at
    // the scales 1 and 1e3 (at 1e-3, a limit of the reader: at 1 mm a loop read short of the
    // parameter of its seam, the shell returned, not the solid)
    for (const T k : {1e-3, 1., 1e3})
        for (const T r : {0.0005, 0.001, 0.002})
        {
            INFO("k = " << k << ", r = " << r);
            auto P = nosed_plate(k);
            auto &m = P.m;
            REQUIRE_EQ(P.root.size(), 4u);
            given_edges(m, P.s);
            const auto res = fillet(m, P.s, P.root, r * k, scaled(k));
            INFO((res ? std::string("built") : res.error().message));
            REQUIRE(res.has_value());
            expect_whole(m, *res, k, k > 1e-3);
            CHECK_LE(contact_kink(m, *res), tangency);
            const blend_detail::SolidView<T> sv{m, *res};
            std::size_t arcs = 0;
            T at_pcurves = 0, reach = 0;
            for (auto e : explore<EdgeId>(m, ShapeId{*res}))
            {
                const auto &ed = m.edge(e);
                const auto us = sv.users(e);
                if (ed.degenerate || !ed.curve || us.size() != 2 || !m.name(ShapeId{us[0]}).empty() || !m.name(ShapeId{us[1]}).empty() || along_given(ed))
                    continue;
                // (an arc between a fillet and a corner, its side on the sharp edge a point: not one
                // between the fillets of tangent edges)
                auto pointed = [&](FaceId g) {
                    return std::ranges::any_of(explore<EdgeId>(m, ShapeId{g}), [&](EdgeId x) { return m.edge(x).degenerate; });
                };
                if (!pointed(us[0]) && !pointed(us[1]))
                    continue;
                // the end of the arc on the sharp edge: where the corner has its side
                auto on_sharp = [&](const point<T, 3> &p) {
                    return std::ranges::any_of(sharp_edges(), [&](const Edge<T> &g) { return fillet_detail::edge_point(g, p)[1] <= 1e-7 * k; });
                };
                const auto p1 = ed.curve->value(ed.u1), p2 = ed.curve->value(ed.u2);
                REQUIRE_NE(on_sharp(p1), on_sharp(p2));
                ++arcs;
                const auto tip = on_sharp(p1) ? p1 : p2;
                const int n = 4000;
                for (int i = 1; i < n; ++i)
                {
                    const T t = ed.u1 + (ed.u2 - ed.u1) * T(i) / T(n);
                    const auto p = ed.curve->value(t);
                    std::array<point<T, 3>, 2> np, nx;
                    for (std::size_t q = 0; q < 2; ++q)
                    {
                        const auto &sf = *m.face(us[q]).surface;
                        const auto uv = sv.pcurve(us[q], e)->value(t);
                        const auto x = extrema_surf_pnt(sf, p, uv[0], uv[1], 1e-14);
                        np[q] = sv.outward(us[q], sf, uv);
                        nx[q] = sv.outward(us[q], sf, {x[0], x[1]});
                        np[q] = np[q] / norm(np[q]), nx[q] = nx[q] / norm(nx[q]);
                    }
                    at_pcurves = std::max(at_pcurves, np[0] * np[1] > 0. ? norm(cross(np[0], np[1])) : 1.);
                    if (!(nx[0] * nx[1] > 0. && norm(cross(nx[0], nx[1])) <= tangency))
                        reach = std::max(reach, norm(p - tip));
                }
            }
            CHECK_EQ(arcs, 4u);
            MESSAGE("k = " << k << ", r = " << r << ": largest kink across the arcs at their pcurves " << at_pcurves << ", where they project within "
                           << reach / (r * k) << " r of their end on the sharp edge");
            CHECK_LE(at_pcurves, tangency);
            CHECK_LE(reach, 0.1 * r * k);
            // (the corners and the points of their sides on the sharp edges)
            std::vector<FaceId> corners;
            std::vector<point<T, 3>> points;
            for (auto g : explore<FaceId>(m, ShapeId{*res}))
                for (auto x : explore<EdgeId>(m, ShapeId{g}))
                    if (m.edge(x).degenerate)
                    {
                        corners.push_back(g);
                        points.push_back(m.vertex(m.edge(x).v1).pnt);
                    }
            REQUIRE_EQ(points.size(), 2u);
            const auto folds = folds_of_the_mesh(m, *res, corners, points);
            MESSAGE("k = " << k << ", r = " << r << ": " << folds.count << " folded triangles, " << folds.on_corners << " on the corners, within "
                           << folds.farthest / (r * k) << " r of their points");
            CHECK_EQ(folds.on_corners, folds.count);
            CHECK_LE(folds.farthest, 0.1 * r * k);
            // (the mesher leaves the folded triangles within the deflection as they are once they
            // stop decreasing: 154 at 0.5 mm, 40 at 1 and 2 mm; 1.3e5 at 0.5 mm before, the points
            // given to them piling up to max_points)
            CHECK_LE(folds.count, 400u);
        }
}
