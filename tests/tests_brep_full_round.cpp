// Full round fillets (stage 8, docs/sources/design/brep_palier8_face_blends.md, § 3; PR 3,
// docs/sources/design/brep8_pr03_full_round.md): the middle face between two faces replaced by
// the fillet tangent to the three. Ribs against closed forms (a half cylinder between parallel
// flanks, a cylinder of radius (w / 2) cos a / (1 - sin a) with a draft a), the bottom of a slot
// (concave), a tapered rib and the blunt trailing edge of a blade (approximated surfaces: contacts
// tangent, radius smooth), refusals.
#include <doctest_gtest.hpp>
#include <gbs-brep/boolean.h>
#include <gbs-brep/full_round.h>
#include <gbs-brep/sew.h>
#include <gbs-brep/sweep.h>
#include <gbs/bscinterp.h>
#include <gbs/bselementary.h>
#include <gbs/bssbuild.h>
#include <blade_fixture.h>

#include <array>
#include <sstream>
#include <iomanip>
#include <chrono>
#include <cmath>
#include <format>
#include <functional>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    const point<T, 3> X{1., 0., 0.}, Y{0., 1., 0.}, Z{0., 0., 1.};

    SolidId solid_of(Model<T> &m, const BuildResult<SweepResult<T>> &r)
    {
        return explore<SolidId>(m, unwrap(r).shape).front();
    }

    /// The prism along x of length L on the profile (y, z) given in the plane x = 0 (counter-clockwise about x).
    SolidId profile(Model<T> &m, const std::vector<std::array<T, 2>> &yz, T L)
    {
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < yz.size(); ++i)
        {
            const auto &a = yz[i], &b = yz[(i + 1) % yz.size()];
            e.push_back(unwrap(make_edge(m, point<T, 3>{0., a[0], a[1]}, point<T, 3>{0., b[0], b[1]})));
        }
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, X, Y}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        return solid_of(m, make_prism(m, f, point<T, 3>{L, 0., 0.}));
    }

    /// The live entities of the model (vertices, edges, faces): unchanged by a refusal.
    std::array<std::size_t, 3> census(const Model<T> &m)
    {
        return {m.template ids<VertexId>().size(), m.template ids<EdgeId>().size(), m.template ids<FaceId>().size()};
    }

    /// The refusal of r: its code and a part of its message.
    void expect_refused(const BuildResult<SolidId> &r, BuildErrc code, const std::string &why)
    {
        ASSERT_FALSE(r.has_value());
        MESSAGE(r.error().message);
        ASSERT_EQ(r.error().code, code);
        ASSERT_NE(r.error().message.find(why), std::string::npos);
    }

    /// The face of s through p (its surface within 1e-7 S, p inside it), the model of size S.
    FaceId face_near(const Model<T> &m, SolidId s, const point<T, 3> &p, T S = 1.)
    {
        for (auto f : explore<FaceId>(m, ShapeId{s}))
        {
            const auto &srf = *m.face(f).surface;
            const auto y = extrema_surf_pnt(srf, p, 1e-12, std::array<std::size_t, 2>{20, 20});
            if (y[2] < 1e-7 * S && classify(m, f, point<T, 2>{y[0], y[1]}, 1e-7 * S) == Location::In)
                return f;
        }
        return FaceId{};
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

    /// The faces of s on a surface of type S.
    template <typename S>
    std::vector<FaceId> faces_on(const Model<T> &m, SolidId s)
    {
        std::vector<FaceId> r;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            if (dynamic_cast<const S *>(m.face(f).surface.get()))
                r.push_back(f);
        return r;
    }

    /// A rib of width w at its top (z = 1 + h) and of draft a (its flanks nearer at the top) on a plate 4 x 1, along x over L.
    SolidId rib(Model<T> &m, T w, T h, T a, T L)
    {
        const T d = h * std::tan(a);
        return profile(m, {{-2., 0.}, {2., 0.}, {2., 1.}, {w / 2. + d, 1.}, {w / 2., 1. + h}, {-w / 2., 1. + h}, {-w / 2. - d, 1.}, {-2., 1.}}, L);
    }

    /// The options of the tests of volume: tol = 1e-7, the volumes then within 1e-9 of the closed forms (the curves at
    /// the free ends are within tol / 10 of their half circles; at the default tol, 1e-6, the volumes within 3e-9)
    FilletOptions<T> tight()
    {
        FilletOptions<T> o;
        o.tol = 1e-7;
        return o;
    }

    auto ms(std::chrono::steady_clock::time_point t0)
    {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    }
}

TEST(tests_brep_full_round, straight_rib)
{
    // the top of a rib with parallel flanks: a half cylinder of radius w / 2, exact; the area
    // taken off its section w^2 / 2 - pi w^2 / 8
    for (const T w : {0.4, 0.8})
    {
        Model<T> m;
        const T h = 1., L = 3.;
        const auto s = rib(m, w, h, 0., L);
        const auto top = face_near(m, s, {1., 0., 1. + h}), f1 = face_near(m, s, {1., -w / 2., 1. + h / 2.}), f2 = face_near(m, s, {1., w / 2., 1. + h / 2.});
        const auto before = census(m);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, tight()));
        const auto dt = ms(t0);
        expect_valid(m, r);
        ASSERT_EQ(n_faces(m, r), n_faces(m, s));
        const auto cyl = faces_on<CylindricalSurface<T>>(m, r);
        ASSERT_EQ(cyl.size(), 1u);
        const auto &c = static_cast<const CylindricalSurface<T> &>(*m.face(cyl.front()).surface);
        ASSERT_NEAR(c.radius(), w / 2., 1e-12);
        const auto bd = c.bounds();
        ASSERT_NEAR(bd[1] - bd[0], pi, 1e-9);
        const T expected = volume(m, s) - L * (w * w / 2. - pi * w * w / 8.);
        MESSAGE("w = " << w << ": volume gap " << volume(m, r) - expected << ", " << dt << " ms");
        ASSERT_NEAR(volume(m, r), expected, 1e-9);
        // the solid given untouched, nothing left over
        expect_valid(m, s);
        const auto after = census(m), mine = std::array<std::size_t, 3>{explore<VertexId>(m, ShapeId{r}).size(), explore<EdgeId>(m, ShapeId{r}).size(), n_faces(m, r)};
        for (std::size_t i = 0; i < 3; ++i)
            ASSERT_EQ(after[i], before[i] + mine[i]);
    }
}

TEST(tests_brep_full_round, drafted_rib)
{
    // flanks at the draft a: a cylinder of radius (w / 2) cos a / (1 - sin a), its arc pi - 2 a;
    // the area taken off: the two corners between the top, a flank and the arc,
    // r^2 (tan(b) - b) with b = pi / 4 - a / 2 the half angle of each corner seen from the centre
    for (const T deg : {5., 15., -10.})
    {
        Model<T> m;
        const T w = 0.6, h = 1., L = 2., a = deg * pi / 180.;
        const auto s = rib(m, w, h, a, L);
        const T d = h * std::tan(a) / 2.;
        const auto top = face_near(m, s, {1., 0., 1. + h}), f1 = face_near(m, s, {1., -w / 2. - d, 1. + h / 2.}), f2 = face_near(m, s, {1., w / 2. + d, 1. + h / 2.});
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, tight()));
        const auto dt = ms(t0);
        expect_valid(m, r);
        const auto cyl = faces_on<CylindricalSurface<T>>(m, r);
        ASSERT_EQ(cyl.size(), 1u);
        const auto &c = static_cast<const CylindricalSurface<T> &>(*m.face(cyl.front()).surface);
        const T rr = (w / 2.) * std::cos(a) / (1. - std::sin(a));
        ASSERT_NEAR(c.radius(), rr, 1e-12);
        const auto bd = c.bounds();
        ASSERT_NEAR(bd[1] - bd[0], pi - 2. * a, 1e-9);
        const T b = pi / 4. - a / 2.;
        const T expected = volume(m, s) - L * 2. * rr * rr * (std::tan(b) - b);
        MESSAGE("draft " << deg << " deg: r = " << rr << ", volume gap " << volume(m, r) - expected << ", " << dt << " ms");
        ASSERT_NEAR(volume(m, r), expected, 1e-9);
    }
}

namespace
{
    /// The prism along z of height h on the polygon (x, y) (counter-clockwise).
    SolidId tower(Model<T> &m, const std::vector<std::array<T, 2>> &xy, T h)
    {
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < xy.size(); ++i)
        {
            const auto &a = xy[i], &b = xy[(i + 1) % xy.size()];
            e.push_back(unwrap(make_edge(m, point<T, 3>{a[0], a[1], 0.}, point<T, 3>{b[0], b[1], 0.})));
        }
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        return solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}));
    }

    /// The area between a right corner and the arc of radius r tangent to both its sides, and the distance of its centroid from the centre along a side.
    constexpr T corner_area(T r) { return r * r * (1. - pi / 4.); }

    /**
     * The full round of s with its sides swapped (f2 the first): valid, the faces of s, the volume
     * of x (the full round in the order given) within gap. A loop of PR 4 failed in one order (the
     * second side reversed in its shell where the middle face is not: the bottom of a disc).
     */
    void expect_same_swapped(Model<T> &m, SolidId s, FaceId f1, FaceId mid, FaceId f2, SolidId x, T gap, const FilletOptions<T> &o, const std::string &what)
    {
        const auto y = fillet_full_round(m, s, std::vector<FaceId>{f2}, std::vector<FaceId>{mid}, std::vector<FaceId>{f1}, o);
        INFO(what << ", sides swapped: " << (y ? std::string("built") : y.error().message));
        ASSERT_TRUE(y.has_value());
        expect_valid(m, *y);
        ASSERT_EQ(n_faces(m, *y), n_faces(m, s));
        MESSAGE(what << ", sides swapped: volume differs by " << volume(m, *y) - volume(m, x));
        ASSERT_NEAR(volume(m, *y), volume(m, x), gap);
    }

    /// The interior knots of the rational B-spline s in u and in v where it is only C0 (a multiplicity of its degree): in v, along the guide, the creases of a skin (in u, the joint of the two halves of a rational arc).
    std::array<std::vector<T>, 2> c0_knots(const Surface<T, 3> &s)
    {
        std::array<std::vector<T>, 2> r;
        const auto *b = dynamic_cast<const BSSurfaceRational<T, 3> *>(&s);
        if (!b)
            return r;
        const std::array<std::pair<std::vector<T>, std::size_t>, 2> kp{std::pair{b->knotsFlatsU(), b->degreeU()}, std::pair{b->knotsFlatsV(), b->degreeV()}};
        for (std::size_t d = 0; d < 2; ++d)
        {
            const auto km = knots_and_mults(kp[d].first);
            for (std::size_t i = 1; i + 1 < km.first.size(); ++i)
                if (km.second[i] >= kp[d].second)
                    r[d].push_back(km.first[i]);
        }
        return r;
    }

    /**
     * The volume the full round takes off a rib of height h, its top narrowing from w0 (x = 0) to
     * w1 (x = L) between vertical flanks: the cone of apex A, where the flanks meet the top
     * (x_A = L w0 / (w0 - w1)), tangent to the three planes through A. Its axis under the top by
     * its half angle a, tan a = sin b, tan b = w0 / (2 x_A) the half angle of the flanks. Across
     * the plane x = 0 the cone is an ellipse of half axes w0 / 2 and x_A tan(2 a) / 2, tangent to the
     * three lines: two corners of area (2 - pi / 2) times their product. The volume taken off,
     * the cone over that region from A between x = 0 and x = L (homothetic from A).
     */
    T tapered_taken(T w0, T w1, T L)
    {
        const T xa = L * w0 / (w0 - w1), b = std::atan(w0 / (2. * xa)), a = std::atan(std::sin(b));
        const T s0 = (w0 / 2.) * (xa * std::tan(2. * a) / 2.) * (2. - pi / 2.);
        const T k = (xa - L) / xa;
        return s0 * xa / 3. * (1. - k * k * k);
    }
    constexpr T corner_centroid(T r) { return r / (6. * (1. - pi / 4.)); }

    /// The face of r that is none of those of s (by its surface): the fillet.
    FaceId new_face(const Model<T> &m, SolidId r, SolidId s)
    {
        std::vector<const Surface<T, 3> *> old;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            old.push_back(m.face(f).surface.get());
        FaceId found{};
        int n = 0;
        for (auto f : explore<FaceId>(m, ShapeId{r}))
        {
            const auto *srf = m.face(f).surface.get();
            // (a face cut keeps its surface, or that surface continued: a plane stays a plane)
            if (std::ranges::contains(old, srf) || dynamic_cast<const Plane<T> *>(srf))
                continue;
            found = f, ++n;
        }
        return n == 1 ? found : FaceId{};
    }
}

TEST(tests_brep_full_round, tolerance)
{
    // the gap to the closed form is that of the curves where the end faces cut the fillet
    // (cubic B-splines within tol / 10 of the half circles, as at the end of any fillet): at
    // tol = 1e-9 the volume is the closed form within 1e-10
    Model<T> m;
    const T w = 0.8, h = 1., L = 3.;
    const auto s = rib(m, w, h, 0., L);
    const auto top = face_near(m, s, {1., 0., 1. + h}), f1 = face_near(m, s, {1., -w / 2., 1. + h / 2.}), f2 = face_near(m, s, {1., w / 2., 1. + h / 2.});
    FilletOptions<T> o;
    o.tol = 1e-9;
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, o));
    expect_valid(m, r);
    const T expected = volume(m, s) - L * 2. * corner_area(w / 2.);
    MESSAGE("tol 1e-9: volume gap " << volume(m, r) - expected);
    ASSERT_NEAR(volume(m, r), expected, 1e-10);
}

TEST(tests_brep_full_round, slot_bottom)
{
    // the bottom of a slot between parallel walls: concave, the ball outside the solid, the
    // fillet adds the two corners between the bottom, a wall and the half circle
    Model<T> m;
    const T w = 0.6, L = 2.;
    const auto s = profile(m, {{-1., 0.}, {1., 0.}, {1., 2.}, {w / 2., 2.}, {w / 2., 1.}, {-w / 2., 1.}, {-w / 2., 2.}, {-1., 2.}}, L);
    const auto bottom = face_near(m, s, {1., 0., 1.}), f1 = face_near(m, s, {1., -w / 2., 1.5}), f2 = face_near(m, s, {1., w / 2., 1.5});
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{bottom}, std::vector<FaceId>{f2}, tight()));
    const auto dt = ms(t0);
    expect_valid(m, r);
    const auto cyl = faces_on<CylindricalSurface<T>>(m, r);
    ASSERT_EQ(cyl.size(), 1u);
    ASSERT_NEAR(static_cast<const CylindricalSurface<T> &>(*m.face(cyl.front()).surface).radius(), w / 2., 1e-12);
    const T expected = volume(m, s) + L * 2. * corner_area(w / 2.);
    MESSAGE("slot: volume gap " << volume(m, r) - expected << ", " << dt << " ms");
    ASSERT_NEAR(volume(m, r), expected, 1e-9);
}

TEST(tests_brep_full_round, oblique_end)
{
    // a rib standing alone whose end is oblique (at 30 and 60 degrees from the square end): the
    // end face cuts the half cylinder along an arc of ellipse, further along one flank than
    // along the other; the corners taken off are prisms cut by that plane, their volume the
    // area of a corner by its length at its centroid, the sum of both by the length at the middle
    for (const T deg : {30., 60.})
    {
        Model<T> m;
        const T w = 0.5, h = 1., L = 2., k = std::tan(deg * pi / 180.);
        const auto s = tower(m, {{0., -w / 2.}, {L, -w / 2.}, {L + w * k, w / 2.}, {0., w / 2.}}, h);
        const auto top = face_near(m, s, {1., 0., h}), f1 = face_near(m, s, {1., -w / 2., h / 2.}), f2 = face_near(m, s, {1., w / 2., h / 2.});
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, tight()));
        const auto dt = ms(t0);
        expect_valid(m, r);
        ASSERT_EQ(faces_on<CylindricalSurface<T>>(m, r).size(), 1u);
        const T expected = volume(m, s) - 2. * corner_area(w / 2.) * (L + w * k / 2.);
        MESSAGE("end at " << deg << " deg: volume gap " << volume(m, r) - expected << ", " << dt << " ms");
        ASSERT_NEAR(volume(m, r), expected, 1e-9);
    }
}

TEST(tests_brep_full_round, tapered_rib)
{
    // a rib whose top narrows from 0.6 to 0.2 between vertical flanks: three planes meeting at a
    // point A, the balls of radius proportional to their distance from A: the cone of apex A,
    // exact; its contacts tangent to the flanks
    Model<T> m;
    const T h = 1., L = 2., w0 = 0.6, w1 = 0.2;
    const auto s = tower(m, {{0., -w0 / 2.}, {L, -w1 / 2.}, {L, w1 / 2.}, {0., w0 / 2.}}, h);
    const auto top = face_near(m, s, {1., 0., h}), f1 = face_near(m, s, {1., -(w0 + w1) / 4., h / 2.}), f2 = face_near(m, s, {1., (w0 + w1) / 4., h / 2.});
    const auto g = unwrap(full_round_geometry(m, s, f1, top, f2));
    // (three planes, the radius linear: the exact cone)
    ASSERT_TRUE(g.exact);
    ASSERT_NE(dynamic_cast<const ConicalSurface<T> *>(g.surface.get()), nullptr);
    // the apex: where the flanks and the top meet, x = L w0 / (w0 - w1); the centres on the line
    // from it, the radius proportional to the distance from it
    const point<T, 3> A{L * w0 / (w0 - w1), 0., h};
    const auto c0 = g.spine->value(g.t1);
    const T r0 = norm(c0 - g.contacts[0].curve->value(g.t1)), d0 = norm(c0 - A);
    for (int i = 0; i <= 16; ++i)
    {
        const T t = g.t1 + (g.t2 - g.t1) * T(i) / 16.;
        const auto c = g.spine->value(t);
        ASSERT_LE(norm(cross(c - A, c0 - A)) / d0, 1e-5);
        for (const auto &ct : g.contacts)
            ASSERT_NEAR(norm(c - ct.curve->value(t)), r0 * norm(c - A) / d0, 1e-5);
    }
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}));
    const auto dt = ms(t0);
    expect_valid(m, r);
    ASSERT_EQ(n_faces(m, r), n_faces(m, s));
    // every point of the fillet on the cone of apex A round the line of the centres
    const auto f = new_face(m, r, s);
    ASSERT_TRUE(f.valid());
    const auto axis = (c0 - A) / d0;
    const T tan_half = r0 / std::sqrt(d0 * d0 - r0 * r0);
    T worst{};
    for (const auto &uv : interior_points(m, f, 1e-7))
    {
        const auto p = m.face(f).surface->value(uv[0], uv[1]) - A;
        const T along = p * axis;
        worst = std::max(worst, std::abs(norm(p - along * axis) - along * tan_half));
    }
    const T taken = volume(m, s) - volume(m, r);
    MESSAGE("tapered rib: " << dt << " ms, gap to the cone " << worst << ", volume taken off " << taken << " (closed form " << tapered_taken(w0, w1, L) << ")");
    ASSERT_LE(worst, 1e-12);
    ASSERT_NEAR(taken, tapered_taken(w0, w1, L), 1e-9);
}

namespace
{
    /// The faces of a blade with a blunt trailing edge: its suction side, its pressure side, the face of its trailing edge.
    struct Blade
    {
        SolidId solid;
        FaceId suction, pressure, trailing;
    };

    /**
     * A blade of span 1.5 along z, its chord about 1 along x: two cubic B-spline sides from a
     * sharp leading edge to a trailing edge of thickness 0.08 at the root and 0.044 at the tip,
     * swept back and twisted (the trailing edge face ruled between the ends of the sides), closed
     * by the planes of the root and of the tip. The three faces have the same poles along their
     * common edges.
     */
    Blade blunt_blade(Model<T> &m)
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
        const auto su = std::make_shared<BSSurface<T, 3>>(pu, ku, kv, std::size_t{3}, std::size_t{3});
        const auto sd = std::make_shared<BSSurface<T, 3>>(pd, ku, kv, std::size_t{3}, std::size_t{3});
        const auto st = std::make_shared<BSSurface<T, 3>>(pt, k1, kv, std::size_t{1}, std::size_t{3});
        std::vector<FaceId> faces{unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{su})), unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{sd})),
                                  unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{st}))};
        for (const std::size_t j : {std::size_t{0}, nv - 1})
        {
            // the section there: the first or the last row of poles of each side, and the trailing edge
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
        const auto s = unwrap(make_solid(m, sewn.shells.front()));
        return {s, face_near(m, s, su->value(0.6, 0.5)), face_near(m, s, sd->value(0.6, 0.5)), face_near(m, s, st->value(0.5, 0.5))};
    }
}

TEST(tests_brep_full_round, blade_trailing_edge)
{
    // the blunt trailing edge of a blade between its B-spline sides: the face of the trailing
    // edge replaced by the fillet tangent to it and to both sides, its radius following the
    // thickness; the surface approximated within approx_tol, its contacts tangent to the sides
    Model<T> m;
    const auto bl = blunt_blade(m);
    expect_valid(m, bl.solid);
    const auto g = unwrap(full_round_geometry(m, bl.solid, bl.suction, bl.trailing, bl.pressure));
    ASSERT_FALSE(g.exact);
    ASSERT_LE(g.deviation, 1e-5);
    // the radius: smooth (its second differences small against it), about half the thickness
    std::vector<T> rs;
    for (int i = 0; i <= 32; ++i)
    {
        const T t = g.t1 + (g.t2 - g.t1) * T(i) / 32.;
        const auto c = g.spine->value(t);
        rs.push_back(norm(c - g.contacts[0].curve->value(t)));
        ASSERT_NEAR(norm(c - g.contacts[1].curve->value(t)), rs.back(), 1e-6);
    }
    T kink{};
    for (std::size_t i = 1; i + 1 < rs.size(); ++i)
        kink = std::max(kink, std::abs(rs[i - 1] - 2. * rs[i] + rs[i + 1]));
    MESSAGE("radius from " << rs.front() << " to " << rs.back() << ", largest second difference " << kink);
    ASSERT_GT(std::ranges::min(rs), 0.02);
    ASSERT_LT(std::ranges::max(rs), 0.06);
    ASSERT_LT(kink, 1e-3 * rs.front());
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, bl.solid, std::vector<FaceId>{bl.suction}, std::vector<FaceId>{bl.trailing}, std::vector<FaceId>{bl.pressure}));
    const auto dt = ms(t0);
    expect_valid(m, r);
    ASSERT_EQ(n_faces(m, r), n_faces(m, bl.solid));
    // tangent to the sides along the contacts: the normals of the fillet and of each side there
    T worst{};
    for (std::size_t k = 0; k < 2; ++k)
        for (int i = 1; i < 16; ++i)
        {
            const T t = g.t1 + (g.t2 - g.t1) * T(i) / 16.;
            const auto uv = g.contacts[k].pcurve->value(t), w = g.contacts[k].on_blend->value(t);
            worst = std::max(worst, norm(cross(normal_direction(*g.contacts[k].support, uv[0], uv[1]), normal_direction(*g.surface, w[0], w[1]))));
        }
    const T dv = volume(m, bl.solid) - volume(m, r);
    MESSAGE("blade: " << dt << " ms, deviation " << g.deviation << ", sine of the angle of the normals at the contacts " << worst << ", volume taken off " << dv);
    ASSERT_LE(worst, 1e-5);
    // what is taken off: about two corners of a section of radius the mean one, over the span
    ASSERT_GT(dv, 0.);
    ASSERT_LT(dv, 1.5 * 2. * 0.06 * 0.06);
}

TEST(tests_brep_full_round, refusals)
{
    Model<T> m;
    const T w = 0.8, h = 1., L = 3.;
    const auto s = rib(m, w, h, 0., L);
    const auto top = face_near(m, s, {1., 0., 1. + h}), f1 = face_near(m, s, {1., -w / 2., 1. + h / 2.}), f2 = face_near(m, s, {1., w / 2., 1. + h / 2.});
    const auto plate = face_near(m, s, {1., 1.5, 1.}), under = face_near(m, s, {1., 0., 0.}), end = face_near(m, s, {0., 0., 0.5});
    const auto elsewhere = rib(m, w, h, 0., L); // (another solid of the model)
    const auto before = census(m);
    auto round = [&](std::vector<FaceId> a, std::vector<FaceId> mid, std::vector<FaceId> b, const FilletOptions<T> &o = {}) {
        const auto r = fillet_full_round(m, s, a, mid, b, o);
        // (a refusal leaves the model as it was)
        if (!r)
            for (std::size_t i = 0; i < 3; ++i)
                ASSERT_EQ(census(m)[i], before[i]);
        return r;
    };
    // the faces given
    expect_refused(round({}, {top}, {f2}), BuildErrc::InvalidId, "no face on a side or in the middle");
    expect_refused(round({f1}, {top}, {f1}), BuildErrc::InvalidId, "the same face on both sides, which does not meet the middle face along two edges");
    expect_refused(round({top}, {top}, {f2}), BuildErrc::InvalidId, "a face given both as a side and as the middle face");
    FilletOptions<T> setback;
    setback.setbacks = {Setback<T>{VertexId{}, EdgeId{}, 0.1}};
    expect_refused(round({f1}, {top}, {f2}, setback), BuildErrc::InvalidBounds, "setbacks");
    expect_refused(round({f1}, {top}, {under}), BuildErrc::InvalidId, "the middle face has no edge with a side");
    // (a side of several faces: joined tangentially, PR 7; the plate meets the flank at a sharp edge)
    expect_refused(round({f1, plate}, {top}, {f2}), BuildErrc::InvalidId, "faces of a side that are not joined tangentially");
    expect_refused(round({f1}, {face_near(m, elsewhere, {1., 0., 1. + h})}, {f2}), BuildErrc::InvalidId, "not a face of the solid");
    // the options: the arc of circle only
    FilletOptions<T> conic;
    conic.section = BlendSection<T>::conic(0.5);
    expect_refused(round({f1}, {top}, {f2}, conic), BuildErrc::InvalidBounds, "a conic or G2 section");
    // a middle face convex along a side and concave along the other: the flank between the top and the plate
    expect_refused(round({top}, {f2}, {plate}), BuildErrc::NonGeneric, "convex along a side and concave along the other");
    // the end face as the middle: below it the plate and its foot, two faces that do not cut the ball (PR 7c;
    // refused for being several before)
    expect_refused(round({f1}, {end}, {f2}), BuildErrc::NonGeneric, "fillet the edges of the middle with the sides instead");
    ASSERT_TRUE(round({f1}, {top}, {f2}).has_value());
}

TEST(tests_brep_full_round, refusals_of_shape)
{
    // a rib lower than half its width: the ball touches the flanks below their foot
    {
        Model<T> m;
        const T w = 0.8, h = 0.3;
        const auto s = rib(m, w, h, 0., 3.);
        const auto before = census(m);
        const auto r = fillet_full_round(m, s, std::vector<FaceId>{face_near(m, s, {1., -w / 2., 1. + h / 2.})}, std::vector<FaceId>{face_near(m, s, {1., 0., 1. + h})},
                                         std::vector<FaceId>{face_near(m, s, {1., w / 2., 1. + h / 2.})});
        expect_refused(r, BuildErrc::NonGeneric, "a contact runs off its face");
        // (a refusal of the blend of an edge, TooLarge there: a full round has no radius to reduce)
        ASSERT_EQ(r.error().reason, RefusalReason::Unspecified);
        ASSERT_TRUE(std::isnan(r.error().limit));
        ASSERT_EQ(census(m), before);
    }
    // a top narrowing to a point: its sides meet there
    {
        Model<T> m;
        const T w = 0.5, h = 1.;
        const auto s = tower(m, {{0., -w / 2.}, {2., 0.}, {0., w / 2.}}, h);
        const auto before = census(m);
        const auto r = fillet_full_round(m, s, std::vector<FaceId>{face_near(m, s, {1., -w / 4., h / 2.})}, std::vector<FaceId>{face_near(m, s, {0.5, 0., h})},
                                         std::vector<FaceId>{face_near(m, s, {1., w / 4., h / 2.})});
        expect_refused(r, BuildErrc::NonGeneric, "narrowing to a point");
        ASSERT_EQ(census(m), before);
    }
    // a rib ending in a prow: two faces at that end of its top, each cutting the full round (refused before PR 7c)
    {
        Model<T> m;
        const T w = 0.5, h = 1., L = 2.;
        const auto s = tower(m, {{0., -w / 2.}, {L, -w / 2.}, {L + 0.4, 0.}, {L, w / 2.}, {0., w / 2.}}, h);
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{face_near(m, s, {1., -w / 2., h / 2.})}, std::vector<FaceId>{face_near(m, s, {1., 0., h})},
                                                std::vector<FaceId>{face_near(m, s, {1., w / 2., h / 2.})}));
        expect_valid(m, r);
    }
    // an end at 88 degrees (past the end of the guide by 57 radii): accepted, the fillet
    // continued from the start as far as the other edge runs (refused before the review: the
    // retries of the blends stop at 8 radii)
    {
        Model<T> m;
        const T w = 0.5, h = 1., L = 2., k = std::tan(88. * pi / 180.);
        const auto s = tower(m, {{0., -w / 2.}, {L, -w / 2.}, {L + w * k, w / 2.}, {0., w / 2.}}, h);
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{face_near(m, s, {1., -w / 2., h / 2.})}, std::vector<FaceId>{face_near(m, s, {1., 0., h})},
                                                std::vector<FaceId>{face_near(m, s, {1., w / 2., h / 2.})}, tight()));
        expect_valid(m, r);
        ASSERT_NEAR(volume(m, r), volume(m, s) - 2. * corner_area(w / 2.) * (L + w * k / 2.), 1e-9);
    }
}

TEST(tests_brep_full_round, sides_swapped)
{
    // a short rib (0.5) with its end at 60 degrees: the top is a trapezium, its edge with one flank
    // 0.5 long, with the other 1.37; the guide (the edge with faces1) on either: the same solid.
    // Longer ribs whose end is at 80 and 84 degrees (past the end by 11 and 19 radii): the
    // fillet continued from the start by as far as the other edge runs past the guide
    for (const auto &[L, deg] : {std::pair{0.5, 60.}, std::pair{2., 80.}, std::pair{2., 84.}})
    {
        T v[2]{};
        for (const int swap : {0, 1})
        {
            Model<T> m;
            const T w = 0.5, h = 1., k = std::tan(deg * pi / 180.);
            const auto s = tower(m, {{0., -w / 2.}, {L, -w / 2.}, {L + w * k, w / 2.}, {0., w / 2.}}, h);
            auto top = face_near(m, s, {L / 2., 0., h}), f1 = face_near(m, s, {L / 2., -w / 2., h / 2.}), f2 = face_near(m, s, {L / 2., w / 2., h / 2.});
            if (swap)
                std::swap(f1, f2);
            const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, tight()));
            expect_valid(m, r);
            ASSERT_EQ(faces_on<CylindricalSurface<T>>(m, r).size(), 1u);
            v[swap] = volume(m, r);
            const T expected = volume(m, s) - 2. * corner_area(w / 2.) * (L + w * k / 2.);
            MESSAGE("L = " << L << ", end at " << deg << " deg, guide on the " << std::string(swap ? "long" : "short") << " side: volume gap " << v[swap] - expected);
            ASSERT_NEAR(v[swap], expected, 1e-9);
        }
        ASSERT_NEAR(v[0], v[1], 1e-10);
    }
}

TEST(tests_brep_full_round, extension_zero)
{
    // no extension asked: the fillet goes on past the end faces as far as they need (the retries of the blends)
    Model<T> m;
    const T w = 0.6, h = 1., L = 2.;
    const auto s = rib(m, w, h, 0., L);
    const auto top = face_near(m, s, {1., 0., 1. + h}), f1 = face_near(m, s, {1., -w / 2., 1. + h / 2.}), f2 = face_near(m, s, {1., w / 2., 1. + h / 2.});
    auto o = tight();
    o.extension = 0.;
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, o));
    expect_valid(m, r);
    ASSERT_NEAR(volume(m, r), volume(m, s) - L * 2. * corner_area(w / 2.), 1e-9);
}

TEST(tests_brep_full_round, drafted_slot)
{
    // a slot whose walls open by 10 degrees from a bottom 0.5 wide: concave, the cylinder of
    // radius (w / 2) cos a / (1 - sin a), the two corners added, r^2 (tan b - b) each
    Model<T> m;
    const T w = 0.5, a = 10. * pi / 180., d = std::tan(a), L = 2.;
    const auto s = profile(m, {{-1.5, 0.}, {1.5, 0.}, {1.5, 2.}, {w / 2. + d, 2.}, {w / 2., 1.}, {-w / 2., 1.}, {-w / 2. - d, 2.}, {-1.5, 2.}}, L);
    const auto bottom = face_near(m, s, {1., 0., 1.}), f1 = face_near(m, s, {1., -w / 2. - d / 2., 1.5}), f2 = face_near(m, s, {1., w / 2. + d / 2., 1.5});
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{bottom}, std::vector<FaceId>{f2}, tight()));
    expect_valid(m, r);
    const auto cyl = faces_on<CylindricalSurface<T>>(m, r);
    ASSERT_EQ(cyl.size(), 1u);
    const T rr = (w / 2.) * std::cos(a) / (1. - std::sin(a)), b = pi / 4. - a / 2.;
    ASSERT_NEAR(static_cast<const CylindricalSurface<T> &>(*m.face(cyl.front()).surface).radius(), rr, 1e-12);
    const T expected = volume(m, s) + L * 2. * rr * rr * (std::tan(b) - b);
    MESSAGE("drafted slot: volume gap " << volume(m, r) - expected);
    ASSERT_NEAR(volume(m, r), expected, 1e-9);
}

TEST(tests_brep_full_round, curved_rib)
{
    // a rib along a quarter of a circle of radius 2 (its section revolved about z): flanks on
    // coaxial cylinders, the top a plane, one radius w / 2: the quarter of a torus; the
    // volume by Pappus (each corner of area r^2 (1 - pi / 4), its centroid r / (6 (1 - pi / 4))
    // from the centre toward its flank)
    Model<T> m;
    const T w = 0.4, h = 1., R = 2.;
    std::vector<EdgeId> e;
    const std::vector<std::array<T, 2>> rz{{R - w / 2., 0.}, {R + w / 2., 0.}, {R + w / 2., h}, {R - w / 2., h}};
    for (std::size_t i = 0; i < rz.size(); ++i)
    {
        const auto &a = rz[i], &b = rz[(i + 1) % rz.size()];
        e.push_back(unwrap(make_edge(m, point<T, 3>{a[0], 0., a[1]}, point<T, 3>{b[0], 0., b[1]})));
    }
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, {0., -1., 0.}, X}}, std::array<T, 4>{-20., 20., -20., 20.}), unwrap(make_wire(m, e))));
    const auto s = explore<SolidId>(m, unwrap(make_revolution(m, ShapeId{f}, ax1<T, 3>{point<T, 3>{0., 0., 0.}, Z}, pi / 2.)).shape).front();
    const T c = std::cos(pi / 4.), sn = std::sin(pi / 4.);
    const auto top = face_near(m, s, {R * c, R * sn, h}), f1 = face_near(m, s, {(R - w / 2.) * c, (R - w / 2.) * sn, h / 2.}),
               f2 = face_near(m, s, {(R + w / 2.) * c, (R + w / 2.) * sn, h / 2.});
    // (a torus, exact since PR 4: the centres on a circle, the radius constant, the contacts
    // through the stations; the guide, a curve on a surface from the revolution, is not
    // parametrized by the angle)
    const auto g = unwrap(full_round_geometry(m, s, f1, top, f2, tight()));
    ASSERT_TRUE(g.exact);
    ASSERT_NE(dynamic_cast<const ToroidalSurface<T> *>(g.surface.get()), nullptr);
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, tight()));
    expect_valid(m, r);
    ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, r).size(), 1u);
    const T rr = w / 2., dc = rr - corner_centroid(rr);
    const T expected = volume(m, s) - (pi / 2.) * corner_area(rr) * ((R - dc) + (R + dc));
    MESSAGE("curved rib: volume gap " << volume(m, r) - expected);
    ASSERT_NEAR(volume(m, r), expected, 1e-9);
}

namespace
{
    /// The U of one face (a B-spline polyline of degree 1: two walls and a floor, w apart, h high) swept along x over L, closed by a flat top: the U, the top.
    /// `knot_on_cut`: the floor in two spans, a knot at u = 1/2 where the face is split.
    std::pair<SolidId, std::array<FaceId, 2>> one_face_u(Model<T> &m, T w, T h, T L, bool knot_on_cut = false)
    {
        const auto u = knot_on_cut ? std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{{0., -w / 2., h}, {0., -w / 2., 0.}, {0., 0., 0.}, {0., w / 2., 0.}, {0., w / 2., h}},
                                                                     std::vector<T>{0., 0., 0.25, 0.5, 0.75, 1., 1.}, 1)
                                   : std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{{0., -w / 2., h}, {0., -w / 2., 0.}, {0., w / 2., 0.}, {0., w / 2., h}},
                                                                     std::vector<T>{0., 0., 1. / 3., 2. / 3., 1., 1.}, 1);
        const auto a = unwrap(make_vertex(m, point<T, 3>{0., -w / 2., h})), b = unwrap(make_vertex(m, point<T, 3>{0., w / 2., h}));
        const std::vector<EdgeId> e{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{u}, 0., 1., a, b)), unwrap(make_edge(m, b, a))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, X, Y}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{L, 0., 0.}));
        return {s, {face_near(m, s, {L / 2., -w / 2., h / 2.}), face_near(m, s, {L / 2., 0., h})}};
    }
}

TEST(tests_brep_full_round, one_face_on_both_sides)
{
    // (with a knot of the U on the line where its face is split: the same solid)
    for (const bool knot : {false, true})
    {
    INFO("knot on the cut " << knot);
    // a U of one face (walls and floor of one B-spline of degree 1) closed by a flat top: the top
    // replaced by the full round between the two walls, the same face on both sides: split on a
    // copy between its edges with the top, a piece on each side, merged again. The result has
    // the faces of the solid given (the U, the fillet, the two ends) and the volume of the U
    // with a half cylinder of radius w / 2 (exact: the centres and the contacts on lines along
    // the guide, though the walls are flat pieces of a B-spline)
    Model<T> m;
    const T w = 0.5, h = 1., L = 2.;
    const auto [s, f] = one_face_u(m, w, h, L, knot);
    expect_valid(m, s);
    ASSERT_EQ(n_faces(m, s), 4u);
    const auto before = census(m);
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f[0]}, std::vector<FaceId>{f[1]}, std::vector<FaceId>{f[0]}, tight()));
    expect_valid(m, r);
    ASSERT_EQ(n_faces(m, r), 4u);
    // nothing left over in the model but the result
    const auto after = census(m), mine = std::array<std::size_t, 3>{explore<VertexId>(m, ShapeId{r}).size(), explore<EdgeId>(m, ShapeId{r}).size(), n_faces(m, r)};
    for (std::size_t i = 0; i < 3; ++i)
        ASSERT_EQ(after[i], before[i] + mine[i]);
    const T expected = volume(m, s) - L * 2. * corner_area(w / 2.);
    ASSERT_EQ(faces_on<CylindricalSurface<T>>(m, r).size(), 1u);
    MESSAGE("one face on both sides: volume gap " << volume(m, r) - expected);
    ASSERT_NEAR(volume(m, r), expected, 1e-9);
    }
}

namespace
{
    /// The edges of s at a point p (an end of each).
    std::size_t edges_at(const Model<T> &m, SolidId s, const point<T, 3> &p)
    {
        std::size_t n = 0;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
            if (const auto &ed = m.edge(e); norm(m.vertex(ed.v1).pnt - p) < 1e-9 || norm(m.vertex(ed.v2).pnt - p) < 1e-9)
                ++n;
        return n;
    }
}

TEST(tests_brep_full_round, one_face_joins_only_its_cut)
{
    // the curve of the U at an end split at a vertex of two edges (a vertex of the solid given,
    // away from the cut): kept in the result; the edges split by the cut joined back
    Model<T> m;
    const T w = 0.5, h = 1., L = 2.;
    const auto [s, f] = one_face_u(m, w, h, L);
    EdgeId end_curve{};
    for (auto e : explore<EdgeId>(m, ShapeId{s}))
        if (const auto &ed = m.edge(e); !ed.degenerate)
            if (const auto q = ed.curve->value((ed.u1 + ed.u2) / 2.); std::abs(q[0]) < 1e-12 && q[2] < 0.5 * h)
                end_curve = e;
    ASSERT_TRUE(end_curve.valid());
    const auto &ec = m.edge(end_curve);
    const T at = ec.u1 + 0.4 * (ec.u2 - ec.u1);
    const auto p = ec.curve->value(at);
    (void)unwrap(split_edge(m, end_curve, at));
    expect_valid(m, s);
    ASSERT_EQ(edges_at(m, s, p), 2u);
    const auto ne = explore<EdgeId>(m, ShapeId{s}).size();
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f[0]}, std::vector<FaceId>{f[1]}, std::vector<FaceId>{f[0]}, tight()));
    expect_valid(m, r);
    // the vertex given kept; the same edges as the solid given (the top and its four edges gone,
    // the fillet and its two contacts and two ends come), none left of the cut
    ASSERT_EQ(edges_at(m, r, p), 2u);
    ASSERT_EQ(explore<EdgeId>(m, ShapeId{r}).size(), ne);
}

TEST(tests_brep_full_round, one_face_cut_obliquely)
{
    // a smooth U of one B-spline (degree 3) cut obliquely at an end by a boolean: its edges with
    // the top stay isoparametric, but the face starts at v = 0.21 in the middle of the U where
    // its box starts at 0.175: the cut halfway runs from contour to contour, not over the box
    Model<T> m;
    const T w = 0.5, h = 1., L = 2.;
    const auto u = std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{{0., -w / 2., h}, {0., -w / 2., h - 0.5}, {0., -w / 2., 0.}, {0., w / 2., 0.}, {0., w / 2., h - 0.5}, {0., w / 2., h}},
                                                   std::vector<T>{0., 0., 0., 0., 1. / 3., 2. / 3., 1., 1., 1., 1.}, 3);
    const auto a = unwrap(make_vertex(m, point<T, 3>{0., -w / 2., h})), b = unwrap(make_vertex(m, point<T, 3>{0., w / 2., h}));
    const std::vector<EdgeId> e{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{u}, 0., 1., a, b)), unwrap(make_edge(m, b, a))};
    const auto pf = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, X, Y}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
    const auto s0 = solid_of(m, make_prism(m, pf, point<T, 3>{L, 0., 0.}));
    std::vector<EdgeId> k;
    const std::vector<std::array<T, 2>> xz{{-1., -1.}, {0.5, -1.}, {0.2, 3.}, {-1., 3.}};
    for (std::size_t i = 0; i < xz.size(); ++i)
        k.push_back(unwrap(make_edge(m, point<T, 3>{xz[i][0], -2., xz[i][1]}, point<T, 3>{xz[(i + 1) % 4][0], -2., xz[(i + 1) % 4][1]})));
    const auto kf = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., -2., 0.}, Y, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, k))));
    const auto knife = solid_of(m, make_prism(m, kf, point<T, 3>{0., 4., 0.}));
    const auto s = unwrap(cut(m, ShapeId{s0}, ShapeId{knife})).solids.front();
    expect_valid(m, s);
    auto p = u->value(0.05);
    p[0] = 1.;
    const auto side = face_near(m, s, p), top = face_near(m, s, {1., 0., h});
    ASSERT_TRUE(side.valid() && top.valid());
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{side}, std::vector<FaceId>{top}, std::vector<FaceId>{side}));
    expect_valid(m, r);
    ASSERT_EQ(n_faces(m, r), n_faces(m, s));
    ASSERT_GT(volume(m, s), volume(m, r));
}


TEST(tests_brep_full_round, refusals_of_ends)
{
    auto sides_of = [](Model<T> &m, SolidId s, T w, T h, T x) {
        return std::array<FaceId, 3>{face_near(m, s, {x, -w / 2., h / 2.}), face_near(m, s, {x, 0., h}), face_near(m, s, {x, w / 2., h / 2.})};
    };
    auto expect = [](Model<T> &m, SolidId s, const std::array<FaceId, 3> &f, const std::string &why) {
        for (const auto &g : f)
            ASSERT_TRUE(g.valid());
        const auto before = census(m);
        const auto r = fillet_full_round(m, s, std::vector<FaceId>{f[0]}, std::vector<FaceId>{f[1]}, std::vector<FaceId>{f[2]});
        expect_refused(r, BuildErrc::NonGeneric, why);
        ASSERT_EQ(census(m), before);
    };
    const T w = 0.5, h = 1., L = 2.;
    // a rib with a rounded end (a half cylinder tangent to both flanks): refused by PR 3, built
    // since PR 6 (a quarter of a sphere: `rounded_end_*`)
    {
        Model<T> m;
        const auto v0 = unwrap(make_vertex(m, point<T, 3>{0., -w / 2., 0.})), v1 = unwrap(make_vertex(m, point<T, 3>{L, -w / 2., 0.})),
                   v2 = unwrap(make_vertex(m, point<T, 3>{L, w / 2., 0.})), v3 = unwrap(make_vertex(m, point<T, 3>{0., w / 2., 0.}));
        const auto arc = std::make_shared<EllipseCurve<T>>(w / 2., w / 2., ax2<T, 3>{{{L, 0., 0.}, Z, X}}, -pi / 2., pi / 2.);
        const std::vector<EdgeId> e{unwrap(make_edge(m, v0, v1)), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{arc}, -pi / 2., pi / 2., v1, v2)),
                                    unwrap(make_edge(m, v2, v3)), unwrap(make_edge(m, v3, v0))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}));
        const auto f3 = sides_of(m, s, w, h, 1.);
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f3[0]}, std::vector<FaceId>{f3[1]}, std::vector<FaceId>{f3[2]}));
        expect_valid(m, r);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, r).size(), 1u);
    }
    // a top narrowing to 0.005: refused by PR 3 (the fillet did not meet the end face), built
    // since PR 4 (its march divided where the ball moves fast: a cone exact to the end)
    {
        Model<T> m;
        const T w0 = 0.6, w1 = 0.005;
        const auto s = tower(m, {{0., -w0 / 2.}, {L, -w1 / 2.}, {L, w1 / 2.}, {0., w0 / 2.}}, h);
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{face_near(m, s, {1., -(w0 + w1) / 4., h / 2.})}, std::vector<FaceId>{face_near(m, s, {1., 0., h})},
                                                std::vector<FaceId>{face_near(m, s, {1., (w0 + w1) / 4., h / 2.})}));
        expect_valid(m, r);
        ASSERT_EQ(n_faces(m, r), n_faces(m, s));
        ASSERT_EQ(faces_on<ConicalSurface<T>>(m, r).size(), 1u);
        // (the volume taken off in closed form, code review m-4)
        const T taken = volume(m, s) - volume(m, r);
        MESSAGE("top narrowing to 0.005: volume taken off " << taken << " (closed form " << tapered_taken(w0, w1, L) << ")");
        ASSERT_NEAR(taken, tapered_taken(w0, w1, L), 1e-9);
    }
    // a top with a hole through the rib
    {
        Model<T> m;
        std::vector<EdgeId> outer, inner;
        const std::vector<std::array<T, 2>> o{{0., -w / 2.}, {L, -w / 2.}, {L, w / 2.}, {0., w / 2.}}, i{{0.9, -0.1}, {0.9, 0.1}, {1.1, 0.1}, {1.1, -0.1}};
        for (std::size_t k = 0; k < 4; ++k)
        {
            outer.push_back(unwrap(make_edge(m, point<T, 3>{o[k][0], o[k][1], 0.}, point<T, 3>{o[(k + 1) % 4][0], o[(k + 1) % 4][1], 0.})));
            inner.push_back(unwrap(make_edge(m, point<T, 3>{i[k][0], i[k][1], 0.}, point<T, 3>{i[(k + 1) % 4][0], i[(k + 1) % 4][1], 0.})));
        }
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, outer)),
                                        std::vector<WireId>{unwrap(make_wire(m, inner))}));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}));
        expect(m, s, sides_of(m, s, w, h, 0.5), "a middle face with holes");
    }
    // a notch into the top from a flank at mid-length: the top meets that flank along two edges
    {
        Model<T> m;
        const auto rib0 = tower(m, {{0., -w / 2.}, {L, -w / 2.}, {L, w / 2.}, {0., w / 2.}}, h);
        // (from half the height up: the flank stays one face)
        std::vector<EdgeId> e;
        const std::vector<std::array<T, 2>> xy{{0.9, -w}, {1.1, -w}, {1.1, 0.}, {0.9, 0.}};
        for (std::size_t k = 0; k < 4; ++k)
            e.push_back(unwrap(make_edge(m, point<T, 3>{xy[k][0], xy[k][1], h / 2.}, point<T, 3>{xy[(k + 1) % 4][0], xy[(k + 1) % 4][1], h / 2.})));
        const auto nf = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., h / 2.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        const auto notch = solid_of(m, make_prism(m, nf, point<T, 3>{0., 0., h}));
        const auto s = unwrap(cut(m, ShapeId{rib0}, ShapeId{notch})).solids.front();
        expect(m, s, sides_of(m, s, w, h, 0.5), "meets a side along several edges");
    }
    // a top on a patch whose end at the tip of a wedge is a degenerate edge (refused as a top
    // narrowing to a point: an end of degenerate edges only)
    {
        Model<T> m;
        const point<T, 3> A{0., -w / 2., h}, B{0., w / 2., h}, C{L, 0., h}, A0{0., -w / 2., 0.}, B0{0., w / 2., 0.}, C0{L, 0., 0.};
        const auto top = std::make_shared<BSSurface<T, 3>>(points_vector<T, 3>{A, B, C, C}, std::vector<T>{0., 0., 1., 1.}, std::vector<T>{0., 0., 1., 1.}, 1, 1);
        auto quad = [&](const std::vector<point<T, 3>> &p) {
            std::vector<EdgeId> e;
            for (std::size_t k = 0; k < p.size(); ++k)
                e.push_back(unwrap(make_edge(m, p[k], p[(k + 1) % p.size()])));
            const auto n = cross(p[1] - p[0], p[2] - p[0]), x = p[1] - p[0];
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0], n / norm(n), x / norm(x)}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        };
        const std::vector<FaceId> faces{unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{top})), quad({A0, C0, B0}), quad({A0, A, C, C0}), quad({B0, C0, C, B}), quad({A0, B0, B, A})};
        SewOptions<T> so;
        so.tol = 1e-9;
        const auto sewn = unwrap(sew(m, faces, so));
        const auto s = unwrap(make_solid(m, sewn.shells.front()));
        expect_valid(m, s);
        expect(m, s, {face_near(m, s, {0.5, -w / 2. * 0.75, h / 2.}), face_near(m, s, {0.5, 0., h}), face_near(m, s, {0.5, w / 2. * 0.75, h / 2.})}, "narrowing to a point");
    }
}

namespace
{
    /// The blade of `blunt_blade` with its two sides in one patch (u from the trailing edge of the pressure side round the sharp leading edge, at u = 1/2, to that of the suction side): the solid, the sides, the face of the trailing edge.
    /// `smooth`: the leading edge rounded (the knots uniform, the patch C2 there), for a blade fused to a hub (a boolean marches poorly along a crease).
    std::tuple<SolidId, FaceId, FaceId> blunt_blade_one_patch(Model<T> &m, bool smooth = false)
    {
        constexpr std::size_t nv = 4;
        const std::array<T, nv> z{0., 0.5, 1., 1.5}, e{0.04, 0.035, 0.03, 0.022}, xte{1., 1.04, 1.1, 1.18}, twist{0., 0.06, 0.12, 0.2};
        const std::array<std::array<T, 2>, 4> up{{{0., 0.}, {0.05, 0.08}, {0.4, 0.16}, {0.8, 0.1}}}, down{{{0., 0.}, {0.05, -0.05}, {0.4, -0.04}, {0.8, -0.03}}};
        auto pole = [&](const std::array<T, 2> &p, std::size_t j) {
            const T c = std::cos(twist[j]), s = std::sin(twist[j]);
            return point<T, 3>{c * p[0] - s * p[1], s * p[0] + c * p[1], z[j]};
        };
        // a row: the pressure side reversed (from its trailing edge), then the suction side past the leading edge
        auto row = [&](std::size_t j) {
            points_vector<T, 3> r{pole({xte[j], -e[j]}, j)};
            for (std::size_t i = 4; i-- > 1;)
                r.push_back(pole(down[i], j));
            for (std::size_t i = 0; i < 4; ++i)
                r.push_back(pole(up[i], j));
            r.push_back(pole({xte[j], e[j]}, j));
            return r;
        };
        points_vector<T, 3> ps, pt;
        for (std::size_t j = 0; j < nv; ++j)
        {
            const auto r = row(j);
            ps.insert(ps.end(), r.begin(), r.end());
            pt.push_back(r.front()), pt.push_back(r.back());
        }
        const std::vector<T> ku = smooth ? std::vector<T>{0., 0., 0., 0., 1. / 6., 2. / 6., 3. / 6., 4. / 6., 5. / 6., 1., 1., 1., 1.}
                                         : std::vector<T>{0., 0., 0., 0., 0.25, 0.5, 0.5, 0.5, 0.75, 1., 1., 1., 1.};
        const std::vector<T> kv{0., 0., 0., 0., 1., 1., 1., 1.}, k1{0., 0., 1., 1.};
        const auto ss = std::make_shared<BSSurface<T, 3>>(ps, ku, kv, std::size_t{3}, std::size_t{3});
        const auto st = std::make_shared<BSSurface<T, 3>>(pt, k1, kv, std::size_t{1}, std::size_t{3});
        std::vector<FaceId> faces{unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{ss})), unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{st}))};
        for (const std::size_t j : {std::size_t{0}, nv - 1})
        {
            const auto c = std::make_shared<BSCurve<T, 3>>(row(j), ku, 3);
            const auto v0 = unwrap(make_vertex(m, c->value(0.))), v1 = unwrap(make_vertex(m, c->value(1.)));
            const std::vector<EdgeId> es{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c}, 0., 1., v0, v1)), unwrap(make_edge(m, v1, v0))};
            const auto plane = std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z[j]}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.});
            faces.push_back(unwrap(make_face(m, plane, unwrap(make_wire(m, es)))));
        }
        const auto sewn = unwrap(sew(m, faces));
        const auto s = unwrap(make_solid(m, sewn.shells.front()));
        return {s, face_near(m, s, ss->value(0.7, 0.5)), face_near(m, s, st->value(0.5, 0.5))};
    }
}

TEST(tests_brep_full_round, blade_of_one_patch)
{
    // the blade of blade_trailing_edge with its sides in one patch (as a loft of open sections):
    // the same face on both sides of the trailing edge; the result has the faces of the blade
    // given and the volume of the blade of three patches rounded the same way
    Model<T> m;
    const auto [s, sides, te] = blunt_blade_one_patch(m);
    expect_valid(m, s);
    ASSERT_EQ(n_faces(m, s), 4u);
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{sides}, std::vector<FaceId>{te}, std::vector<FaceId>{sides}));
    const auto dt = ms(t0);
    expect_valid(m, r);
    ASSERT_EQ(n_faces(m, r), 4u);
    const auto bl = blunt_blade(m);
    const auto r3 = unwrap(fillet_full_round(m, bl.solid, std::vector<FaceId>{bl.suction}, std::vector<FaceId>{bl.trailing}, std::vector<FaceId>{bl.pressure}));
    MESSAGE("blade of one patch: " << dt << " ms; volume " << volume(m, r) << ", of three patches " << volume(m, r3) << ", gap " << volume(m, r) - volume(m, r3));
    ASSERT_NEAR(volume(m, s), volume(m, bl.solid), 1e-12);
    ASSERT_NEAR(volume(m, r), volume(m, r3), 1e-8);
}

TEST(tests_brep_full_round, blade_of_one_patch_on_a_hub)
{
    // the blade of one patch fused to a hub whose top is a plane rising along the chord
    // (z = 0.15 + 0.1 x): its root on the hub is not an isoparametric line of the patch; the
    // trailing edge rounded down to the hub
    Model<T> m;
    const auto [b, sides0, te0] = blunt_blade_one_patch(m, true);
    std::vector<EdgeId> k;
    const std::vector<std::array<T, 2>> xz{{-0.5, -0.5}, {1.6, -0.5}, {1.6, 0.15 + 0.16}, {-0.5, 0.15 - 0.05}};
    for (std::size_t i = 0; i < xz.size(); ++i)
        k.push_back(unwrap(make_edge(m, point<T, 3>{xz[i][0], -0.6, xz[i][1]}, point<T, 3>{xz[(i + 1) % 4][0], -0.6, xz[(i + 1) % 4][1]})));
    const auto hf = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., -0.6, 0.}, Y, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, k))));
    const auto hub = solid_of(m, make_prism(m, hf, point<T, 3>{0., 1.2, 0.}));
    const auto s = unwrap(fuse(m, ShapeId{hub}, ShapeId{b})).solids.front();
    expect_valid(m, s);
    const auto sides = face_near(m, s, m.face(sides0).surface->value(0.7, 0.5)), te = face_near(m, s, m.face(te0).surface->value(0.5, 0.5));
    ASSERT_TRUE(sides.valid() && te.valid());
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{sides}, std::vector<FaceId>{te}, std::vector<FaceId>{sides}));
    MESSAGE("blade of one patch on a hub: " << ms(t0) << " ms, volume taken off " << volume(m, s) - volume(m, r));
    expect_valid(m, r);
    ASSERT_EQ(n_faces(m, r), n_faces(m, s));
    ASSERT_GT(volume(m, s), volume(m, r));
}

TEST(tests_brep_full_round, one_face_refusals)
{
    // the U of one face with a pocket cut into its floor where the face is to be split: the line
    // halfway crosses the contour of the face four times (its outer wire, the pocket): refused,
    // saying to split the face; the model as it was
    Model<T> m;
    const T w = 0.5, h = 1., L = 2.;
    const auto [s0, f0] = one_face_u(m, w, h, L);
    std::vector<EdgeId> k;
    const std::vector<std::array<T, 2>> xy{{0.9, -0.05}, {1.1, -0.05}, {1.1, 0.05}, {0.9, 0.05}};
    for (std::size_t i = 0; i < xy.size(); ++i)
        k.push_back(unwrap(make_edge(m, point<T, 3>{xy[i][0], xy[i][1], -0.5}, point<T, 3>{xy[(i + 1) % 4][0], xy[(i + 1) % 4][1], -0.5})));
    const auto kf = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., -0.5}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, k))));
    const auto pocket = solid_of(m, make_prism(m, kf, point<T, 3>{0., 0., 0.6}));
    const auto s = unwrap(cut(m, ShapeId{s0}, ShapeId{pocket})).solids.front();
    expect_valid(m, s);
    const auto side = face_near(m, s, {L / 2., -w / 2., h / 2.}), top = face_near(m, s, {L / 2., 0., h});
    ASSERT_TRUE(side.valid() && top.valid());
    const auto before = census(m);
    expect_refused(fillet_full_round(m, s, std::vector<FaceId>{side}, std::vector<FaceId>{top}, std::vector<FaceId>{side}), BuildErrc::NonGeneric,
                   "crosses its contour 4 times");
    ASSERT_EQ(census(m), before);
}

TEST(tests_brep_full_round, one_face_nearly_isoparametric)
{
    // the pcurve of an edge of the U with the top moved by a bump of d in u at its middle (the
    // solid still valid): within tol in space (d = 1e-8, some 3e-8 in space) the edge is taken
    // as isoparametric, the same solid as without the bump; far beyond tol (d = 1e-4) refused
    T v0{};
    for (const T d : {0., 1e-8, 1e-4})
    {
        INFO("d = " << d);
        Model<T> m;
        const T w = 0.5, h = 1., L = 2.;
        const auto [s, f] = one_face_u(m, w, h, L);
        if (d > 0.)
        {
            const blend_detail::SolidView<T> sv{m, s};
            bool done = false;
            for (auto wid : m.face(f[0]).wires)
                for (auto &ce : m.wire(wid).coedges)
                    if (!done && std::ranges::contains(sv.users(ce.edge), f[1]))
                    {
                        const auto &ed = m.edge(ce.edge);
                        const auto a = ce.pcurve->value(ed.u1), b = ce.pcurve->value(ed.u2), mid = (a + b) / 2.;
                        // (into the face: from u = 0 toward +u)
                        const T dir = a[0] < 0.5 ? 1. : -1.;
                        ce.pcurve = std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{a, {mid[0] + dir * 2. * d, mid[1]}, b}, std::vector<T>{ed.u1, ed.u1, ed.u1, ed.u2, ed.u2, ed.u2}, 2);
                        done = true;
                    }
            ASSERT_TRUE(done);
        }
        const auto r = fillet_full_round(m, s, std::vector<FaceId>{f[0]}, std::vector<FaceId>{f[1]}, std::vector<FaceId>{f[0]});
        if (d > 1e-6)
        {
            expect_refused(r, BuildErrc::NonGeneric, "not isoparametric in one direction");
            continue;
        }
        ASSERT_TRUE(r.has_value());
        expect_valid(m, *r);
        if (d == 0.)
            v0 = volume(m, *r);
        else
            ASSERT_NEAR(volume(m, *r), v0, 1e-9);
    }
}

TEST(tests_brep_full_round, against_fillet_faces)
{
    // the rib with a draft of +10 degrees: fillet_faces of its two flanks over the top at r is the
    // fillet of the virtual edge where the flanks meet; it swallows the top only past the radius
    // of the full round (refused as spilling over at that radius and below), and its volume then
    // tends to that of the full round, linearly in r - r_fr (-2.19 r_fr per unit of r / r_fr - 1)
    const T w = 0.6, h = 1., L = 2., a = 10. * pi / 180., d = h * std::tan(a) / 2.;
    const T rr = (w / 2.) * std::cos(a) / (1. - std::sin(a));
    auto flanks = [&](Model<T> &m, SolidId s) {
        return std::pair{face_near(m, s, {1., -w / 2. - d, 1. + h / 2.}), face_near(m, s, {1., w / 2. + d, 1. + h / 2.})};
    };
    T vfr{};
    {
        Model<T> m;
        const auto s = rib(m, w, h, a, L);
        const auto [f1, f2] = flanks(m, s);
        vfr = volume(m, unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{face_near(m, s, {1., 0., 1. + h})}, std::vector<FaceId>{f2})));
    }
    for (const T k : {1. - 1e-3, 1.})
    {
        Model<T> m;
        const auto s = rib(m, w, h, a, L);
        const auto [f1, f2] = flanks(m, s);
        const auto before = census(m);
        expect_refused(fillet_faces(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{f2}, k * rr), BuildErrc::NonGeneric, "spills over");
        ASSERT_EQ(census(m), before);
    }
    for (const T e : {1e-6, 1e-3})
    {
        Model<T> m;
        const auto s = rib(m, w, h, a, L);
        const auto [f1, f2] = flanks(m, s);
        const auto r = unwrap(fillet_faces(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{f2}, (1. + e) * rr));
        expect_valid(m, r);
        ASSERT_EQ(n_faces(m, r), n_faces(m, s));
        const T slope = (volume(m, r) - vfr) / e;
        MESSAGE("fillet_faces at r (1 + " << e << "): volume - full round = " << volume(m, r) - vfr << ", per unit of e " << slope);
        ASSERT_LT(volume(m, r), vfr);
        ASSERT_NEAR(slope, -2.187, 0.01);
    }
}


namespace
{
    /// The sector of a disc of radius R, opening `angle` from the x axis, thickness t (its rim a part of a cylinder, its ends planes through the axis).
    SolidId disc_sector(Model<T> &m, T R, T angle, T t)
    {
        const point<T, 3> o{0., 0., 0.}, a{R, 0., 0.}, b{R * std::cos(angle), R * std::sin(angle), 0.};
        const auto vo = unwrap(make_vertex(m, o)), va = unwrap(make_vertex(m, a)), vb = unwrap(make_vertex(m, b));
        const auto arc = std::make_shared<EllipseCurve<T>>(R, R, ax2<T, 3>{{o, Z, X}}, 0., angle);
        const std::vector<EdgeId> e{unwrap(make_edge(m, vo, va)), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{arc}, 0., angle, va, vb)), unwrap(make_edge(m, vb, vo))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{o, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        return solid_of(m, make_prism(m, f, point<T, 3>{0., 0., t}));
    }
}

TEST(tests_brep_full_round, curved_open_guide)
{
    // the rim of a sector of a disc (a third of a turn, R = 1, t = 0.3): an open guide whose edge
    // with the top is an arc of circle on a plane, its pcurve not straight in (u, v): the guide
    // put into the top in its place (PR 3 put the chord). The fillet is a part of a torus of
    // radii R - t / 2 and t / 2; the volume by Pappus over the angle
    for (const T angle : {5. * pi / 3., 2. * pi / 3.})
    {
    INFO("angle " << angle);
    Model<T> m;
    const T R = 1., t = 0.3, r = t / 2.;
    const auto s = disc_sector(m, R, angle, t);
    const T c = std::cos(angle / 2.), sn = std::sin(angle / 2.);
    FaceId rim{};
    for (auto g : explore<FaceId>(m, ShapeId{s}))
        if (dynamic_cast<const CylindricalSurface<T> *>(m.face(g).surface.get()))
            rim = g;
    const auto bottom = face_near(m, s, {0.5 * c, 0.5 * sn, 0.}), top = face_near(m, s, {0.5 * c, 0.5 * sn, t});
    ASSERT_TRUE(rim.valid() && bottom.valid() && top.valid());
    const auto f = fillet_full_round(m, s, std::vector<FaceId>{bottom}, std::vector<FaceId>{rim}, std::vector<FaceId>{top}, tight());
    if (!f)
        MESSAGE(f.error().message);
    ASSERT_TRUE(f.has_value());
    expect_valid(m, *f);
    ASSERT_EQ(n_faces(m, *f), n_faces(m, s));
    // (the volume of the sector given exactly: its rim on a cylinder integrates within 5e-8)
    const T expected = angle * R * R / 2. * t - angle * 2. * corner_area(r) * (R - r + corner_centroid(r));
    MESSAGE("sector of a disc: volume gap " << volume(m, *f) - expected);
    ASSERT_NEAR(volume(m, *f), expected, 1e-9);
    expect_same_swapped(m, s, bottom, rim, top, *f, 1e-9, tight(), "sector of a disc");
    }
}


// ---- PR 4: a middle face round a loop, exact surfaces from the stations, the march, folding

namespace
{
    /// The volume taken off (or added) by a full round round a loop of radius rc of the centres: two corners of area r^2 (1 - pi / 4) revolved, at rc + e1 dc and rc + e2 dc (e = +-1, the side of each corner).
    T pappus(T rc, T r, T e1, T e2)
    {
        return 2. * pi * corner_area(r) * ((rc + e1 * corner_centroid(r)) + (rc + e2 * corner_centroid(r)));
    }

    /// The solid of revolution about z of the polygon (radius, z) given (counter-clockwise in the plane y = 0 seen from -y), over a whole turn.
    SolidId revolved(Model<T> &m, const std::vector<std::array<T, 2>> &rz)
    {
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < rz.size(); ++i)
        {
            const auto &a = rz[i], &b = rz[(i + 1) % rz.size()];
            e.push_back(unwrap(make_edge(m, point<T, 3>{a[0], 0., a[1]}, point<T, 3>{b[0], 0., b[1]})));
        }
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, {0., -1., 0.}, X}}, std::array<T, 4>{-20., 20., -20., 20.}), unwrap(make_wire(m, e))));
        return explore<SolidId>(m, unwrap(make_revolution(m, ShapeId{f}, ax1<T, 3>{point<T, 3>{0., 0., 0.}, Z}, 2. * pi)).shape).front();
    }
}

TEST(tests_brep_full_round, disc_rim)
{
    // the rim of a disc (R = 1, thickness 0.3) between its two faces: the middle face round a
    // loop, no end face; the half of a torus of radii R - t / 2 and t / 2, exact; Pappus. Both
    // orders of the sides: the same solid (the top first was refused, "outer wire not direct")
    for (const bool top_first : {false, true})
    {
    Model<T> m;
    const T R = 1., t = 0.3, r = t / 2.;
    const ax2<T, 3> ax{{{0., 0., 0.}, Z, X}};
    const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(R, R, ax)));
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2., 2., -2., 2.}), unwrap(make_wire(m, std::vector<EdgeId>{e}))));
    const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., t}));
    const auto rim = faces_on<CylindricalSurface<T>>(m, s).front(), bottom = face_near(m, s, {0., 0., 0.}), top = face_near(m, s, {0., 0., t});
    const auto t0 = std::chrono::steady_clock::now();
    const auto xr = top_first ? fillet_full_round(m, s, std::vector<FaceId>{top}, std::vector<FaceId>{rim}, std::vector<FaceId>{bottom}, tight())
                              : fillet_full_round(m, s, std::vector<FaceId>{bottom}, std::vector<FaceId>{rim}, std::vector<FaceId>{top}, tight());
    INFO(std::string(top_first ? "top first: " : "bottom first: ") << (xr ? std::string("built") : xr.error().message));
    ASSERT_TRUE(xr.has_value());
    const auto x = *xr;
    const auto dt = ms(t0);
    expect_valid(m, x);
    ASSERT_EQ(n_faces(m, x), n_faces(m, s));
    const auto tor = faces_on<ToroidalSurface<T>>(m, x);
    ASSERT_EQ(tor.size(), 1u);
    const auto &ts = static_cast<const ToroidalSurface<T> &>(*m.face(tor.front()).surface);
    ASSERT_NEAR(ts.major_radius(), R - r, 1e-12);
    ASSERT_NEAR(ts.minor_radius(), r, 1e-12);
    // (the volume of the disc given exactly: its rim on a cylinder integrates within 5e-8)
    const T expected = pi * R * R * t - pappus(R - r, r, 1., 1.);
    MESSAGE("disc rim" << std::string(top_first ? ", top first" : "") << ": volume gap " << volume(m, x) - expected << ", " << dt << " ms");
    ASSERT_NEAR(volume(m, x), expected, 1e-9);
    }
}

TEST(tests_brep_full_round, tube_end)
{
    // the end of a tube (radii 0.7 and 1, a ring between its two cylinders): the middle face a
    // ring of two wires; the half of a torus of radii 0.85 and 0.15
    Model<T> m;
    const auto s = revolved(m, {{0.7, 0.}, {1., 0.}, {1., 1.}, {0.7, 1.}});
    FaceId top = face_near(m, s, {0., 0.85, 1.}), inner{}, outer{};
    for (auto g : faces_on<CylindricalSurface<T>>(m, s))
        (static_cast<const CylindricalSurface<T> &>(*m.face(g).surface).radius() < 0.8 ? inner : outer) = g;
    ASSERT_TRUE(top.valid() && inner.valid() && outer.valid());
    const auto x = unwrap(fillet_full_round(m, s, std::vector<FaceId>{inner}, std::vector<FaceId>{top}, std::vector<FaceId>{outer}, tight()));
    expect_valid(m, x);
    ASSERT_EQ(n_faces(m, x), n_faces(m, s));
    ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, x).size(), 1u);
    const T expected = pi * (1. - 0.49) * 1. - pappus(0.85, 0.15, 1., -1.);
    MESSAGE("tube end: volume gap " << volume(m, x) - expected);
    ASSERT_NEAR(volume(m, x), expected, 1e-9);
    expect_same_swapped(m, s, inner, top, outer, x, 1e-9, tight(), "tube end");
}

TEST(tests_brep_full_round, shaft_groove)
{
    // the bottom of a groove round a shaft (radius 1, the groove 0.4 wide, 0.3 deep): concave,
    // round a loop; the half of a torus of radii 0.9 and 0.2 adds the two corners at the bottom
    Model<T> m;
    const auto s = revolved(m, {{0., 0.}, {1., 0.}, {1., 0.8}, {0.7, 0.8}, {0.7, 1.2}, {1., 1.2}, {1., 2.}, {0., 2.}});
    const auto bottom = face_near(m, s, {0., 0.7, 1.}), w1 = face_near(m, s, {0., 0.85, 0.8}), w2 = face_near(m, s, {0., 0.85, 1.2});
    ASSERT_TRUE(bottom.valid() && w1.valid() && w2.valid());
    const auto x = unwrap(fillet_full_round(m, s, std::vector<FaceId>{w1}, std::vector<FaceId>{bottom}, std::vector<FaceId>{w2}, tight()));
    expect_valid(m, x);
    ASSERT_EQ(n_faces(m, x), n_faces(m, s));
    ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, x).size(), 1u);
    const T expected = pi * 2. - pi * (1. - 0.49) * 0.4 + pappus(0.9, 0.2, -1., -1.);
    MESSAGE("shaft groove: volume gap " << volume(m, x) - expected);
    ASSERT_NEAR(volume(m, x), expected, 1e-9);
    expect_same_swapped(m, s, w1, bottom, w2, x, 1e-9, tight(), "shaft groove");
}

namespace
{
    /// The path of a hairpin at the distance rho from the centre (L, 0) of its turn: y = -rho from x = 0 to L, a half circle, y = +rho back to 0 (a cubic interpolation of 401 points, at the height H).
    std::shared_ptr<BSCurve<T, 3>> hairpin(T rho, T L, T H)
    {
        points_vector<T, 3> p;
        const int n = 400;
        const T total = 2. * L + pi * rho;
        for (int i = 0; i <= n; ++i)
        {
            const T s = total * i / n;
            if (s <= L)
                p.push_back({s, -rho, H});
            else if (s <= L + pi * rho)
            {
                const T a = -pi / 2. + (s - L) / rho;
                p.push_back({L + rho * std::cos(a), rho * std::sin(a), H});
            }
            else
                p.push_back({L - (s - L - pi * rho), rho, H});
        }
        return std::make_shared<BSCurve<T, 3>>(interpolate<T, 3>(p, 3, KnotsCalcMode::CHORD_LENGTH));
    }
}

TEST(tests_brep_full_round, hairpin_wall)
{
    // the top of a thin wall (0.004) bent into a hairpin of inner radius a (the probe of the
    // review of the design of PR 4): the plane of a station across one branch near the turn
    // meets the other branch too, where another ball touches the three faces. PR 3 stepped over a
    // turn shorter than its step (a = 0.004: refused, "approx_tol"); the divided march of PR 4
    // does not. The volume taken off: two corners along the middle line (Pappus), within the
    // skin (approx_tol)
    for (const T a : {0.2, 0.02, 0.004})
    {
        INFO("a " << a);
        Model<T> m;
        const T w = 0.004, h = 0.1, L = 1.;
        const auto ci = hairpin(a, L, 0.), co = hairpin(a + w, L, 0.);
        const auto [i0, i1] = ci->bounds();
        const auto [o0, o1] = co->bounds();
        const auto vi0 = unwrap(make_vertex(m, ci->value(i0))), vi1 = unwrap(make_vertex(m, ci->value(i1))), vo0 = unwrap(make_vertex(m, co->value(o0))),
                   vo1 = unwrap(make_vertex(m, co->value(o1)));
        const std::vector<EdgeId> e{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{ci}, i0, i1, vi0, vi1)), unwrap(make_edge(m, vi1, vo1)),
                                    unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{co}, o0, o1, vo0, vo1)), unwrap(make_edge(m, vo0, vi0))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), unwrap(make_wire(m, e))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}));
        const auto top = face_near(m, s, {0.5, -a - w / 2., h}), f1 = face_near(m, s, {0.5, -a, h / 2.}), f2 = face_near(m, s, {0.5, -a - w, h / 2.});
        const auto t0 = std::chrono::steady_clock::now();
        const auto x = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}));
        const auto dt = ms(t0);
        expect_valid(m, x);
        const T rr = w / 2., mid = 2. * L + pi * (a + w / 2.);
        const T removed = volume(m, s) - volume(m, x), expected = 2. * corner_area(rr) * mid;
        MESSAGE("hairpin a = " << a << ": taken off " << removed << " for " << expected << " (relative gap " << removed / expected - 1. << "), " << dt << " ms");
        ASSERT_NEAR(removed / expected, 1., 1e-3);
    }
}

namespace
{
    /// The fin of thickness t: the closed profile of blade_fixture (a closed B-spline, not periodic, its seam at the trailing edge) extruded along z.
    std::tuple<SolidId, FaceId, FaceId, FaceId> fin(Model<T> &m, T t)
    {
        const auto c = blade_fixture::section(blade_fixture::foil(), 0., 0.);
        const auto [u1, u2] = c->bounds();
        const auto v = unwrap(make_vertex(m, c->value(u1)));
        const auto e = unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c}, u1, u2, v, v));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), unwrap(make_wire(m, std::vector<EdgeId>{e}))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., t}));
        FaceId rim{};
        for (auto g : explore<FaceId>(m, ShapeId{s}))
            if (!dynamic_cast<const Plane<T> *>(m.face(g).surface.get()))
                rim = g;
        return {s, face_near(m, s, {0.5, 0., 0.}), rim, face_near(m, s, {0.5, 0., t})};
    }
}

TEST(tests_brep_full_round, fin_rim)
{
    // the rim of a fin (the profile of blade_fixture extruded, thickness 0.004: r = 0.002, under
    // the radius of curvature of its trailing edge, 0.0035): a loop round a closed B-spline seen
    // past its seam, the march across the thin noses of its edges; a skin within approx_tol
    Model<T> m;
    const auto [s, bottom, rim, top] = fin(m, 0.004);
    ASSERT_TRUE(bottom.valid() && rim.valid() && top.valid());
    const auto t0 = std::chrono::steady_clock::now();
    const auto g = unwrap(full_round_geometry(m, s, bottom, rim, top));
    ASSERT_LE(g.deviation, 1e-5);
    // no crease: the profile is C3 in geometry, its knots break only the parameter (code review)
    ASSERT_TRUE(c0_knots(*g.surface)[1].empty());
    const auto x = unwrap(fillet_full_round(m, s, std::vector<FaceId>{bottom}, std::vector<FaceId>{rim}, std::vector<FaceId>{top}));
    const auto dt = ms(t0);
    expect_valid(m, x);
    ASSERT_EQ(n_faces(m, x), n_faces(m, s));
    // the radius all round: half the thickness
    for (int i = 0; i <= 16; ++i)
    {
        const T t = g.a + (g.b - g.a) * T(i) / 16.;
        ASSERT_NEAR(norm(g.spine->value(t) - g.contacts[0].curve->value(t)), 0.002, 1e-6);
    }
    MESSAGE("fin rim: " << dt << " ms, deviation " << g.deviation << ", volume taken off " << volume(m, s) - volume(m, x));
    ASSERT_GT(volume(m, s), volume(m, x));
    // (the skin within approx_tol in either order: the volumes within its deviation times the area)
    expect_same_swapped(m, s, bottom, rim, top, x, 1e-8, FilletOptions<T>{}, "fin rim");
}

TEST(tests_brep_full_round, folding_refused)
{
    // (b) along, refused when the march stops on it: the fin 0.01 thick (r = 0.005 beyond the radius of curvature of its trailing
    // edge, 0.0035): the centre line would fold back; refused, naming the middle face
    {
        Model<T> m;
        const auto [s, bottom, rim, top] = fin(m, 0.01);
        const auto before = census(m);
        expect_refused(fillet_full_round(m, s, std::vector<FaceId>{bottom}, std::vector<FaceId>{rim}, std::vector<FaceId>{top}), BuildErrc::NonGeneric,
                       "exceeds a radius of curvature of the middle face along the guide");
        ASSERT_EQ(census(m), before);
    }
    // not (a): a rib with parallel flanks 0.6 apart (r = 0.3) whose top is a B-spline with a narrow
    // ridge at its middle (radius of curvature 0.033 at its crest): the ball does not touch the
    // crest but the shoulders of the ridge, where the top is less curved than the ball; the crest
    // is out of the ball, taken off with the top. Built (a refusal across needs a contact where
    // the face is more curved than the ball: `bending`, tested on its own below)
    {
        Model<T> m;
        const T w = 0.6;
        auto pt = [](T y, T z) { return point<T, 3>{0., y, z}; };
        const std::vector<point<T, 3>> p{pt(-2., 0.), pt(2., 0.), pt(2., 1.), pt(w / 2., 1.), pt(w / 2., 2.), pt(-w / 2., 2.), pt(-w / 2., 1.), pt(-2., 1.)};
        std::vector<VertexId> v;
        for (const auto &q : p)
            v.push_back(unwrap(make_vertex(m, q)));
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < p.size(); ++i)
            if (i == 4)
            {
                const auto ridge = std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{pt(w / 2., 2.), pt(0.1, 2.), pt(0., 2.15), pt(-0.1, 2.), pt(-w / 2., 2.)},
                                                                   std::vector<T>{0., 0., 0., 1. / 3., 2. / 3., 1., 1., 1.}, 2);
                e.push_back(unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{ridge}, 0., 1., v[4], v[5])));
            }
            else
                e.push_back(unwrap(make_edge(m, v[i], v[(i + 1) % p.size()])));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, X, Y}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{2., 0., 0.}));
        expect_valid(m, s);
        const auto f1 = face_near(m, s, {1., -w / 2., 1.5}), f2 = face_near(m, s, {1., w / 2., 1.5});
        FaceId top{};
        for (auto g : explore<FaceId>(m, ShapeId{s}))
            if (!dynamic_cast<const Plane<T> *>(m.face(g).surface.get()))
                top = g;
        ASSERT_TRUE(f1.valid() && f2.valid() && top.valid());
        const auto x = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}));
        expect_valid(m, x);
        ASSERT_EQ(n_faces(m, x), n_faces(m, s));
        ASSERT_LT(volume(m, x), volume(m, s));
    }
}

TEST(tests_brep_full_round, bending)
{
    // the normal curvature behind the refusals of folding (question 18): a cylinder of radius
    // 0.2 along x, seen from inside (toward its axis) across it: 1 / 0.2; along it: 0; seen
    // from outside: -1 / 0.2
    const CylindricalSurface<T> c{0.2, Frame3<T>{ax2<T, 3>{{{0., 0., 0.}, X, Y}}}, std::array<T, 4>{-pi, pi, -1., 1.}};
    const point<T, 2> uv{0.3, 0.5};
    const auto p = c.value(uv[0], uv[1]);
    const auto inward = (point<T, 3>{p[0], 0., 0.} - p) / norm(point<T, 3>{p[0], 0., 0.} - p);
    const auto across = cross(X, inward);
    ASSERT_NEAR(full_round_detail::bending(c, uv, across, inward), 5., 1e-9);
    ASSERT_NEAR(full_round_detail::bending(c, uv, X, inward), 0., 1e-12);
    ASSERT_NEAR(full_round_detail::bending(c, uv, across, T(-1) * inward), -5., 1e-9);
    // the larger principal curvature (code review m-2): from inside, 1 / 0.2 across; from outside,
    // 0 along the axis (the other, -1 / 0.2, the smaller)
    const auto [k_in, d_in] = full_round_detail::most_bending(c, uv, inward);
    ASSERT_NEAR(k_in, 5., 1e-9);
    ASSERT_NEAR(std::abs(d_in * across), 1., 1e-9);
    const auto [k_out, d_out] = full_round_detail::most_bending(c, uv, T(-1) * inward);
    ASSERT_NEAR(k_out, 0., 1e-9);
    ASSERT_NEAR(std::abs(d_out * X), 1., 1e-9);
    // a direction in between: the normal curvature of the cylinder there, under the larger
    const auto oblique = (X + across) / std::sqrt(2.);
    ASSERT_NEAR(full_round_detail::bending(c, uv, oblique, inward), 2.5, 1e-9);
}


TEST(tests_brep_full_round, not_a_primitive)
{
    // a straight rib whose top is a B-spline with a bump of 2e-5 between two of the 17 stations
    // where the surface is recognized: the stations alone would read a cylinder; the checks
    // between them keep the skin
    Model<T> m;
    const T w = 0.6, L = 2., H = 2.;
    constexpr std::size_t nu = 80;
    points_vector<T, 3> poles;
    for (std::size_t j = 0; j < 2; ++j)
        for (std::size_t i = 0; i < nu; ++i)
        {
            const T x = L * T(i) / T(nu - 1);
            poles.push_back({x, j == 0 ? -w / 2. : w / 2., H + (std::abs(x - 1.08) < 0.02 ? 2e-5 : 0.)});
        }
    std::vector<T> ku{0., 0., 0., 0.};
    for (std::size_t i = 1; i + 3 < nu; ++i)
        ku.push_back(T(i) / T(nu - 3));
    for (int i = 0; i < 4; ++i)
        ku.push_back(1.);
    const auto top_s = std::make_shared<BSSurface<T, 3>>(poles, ku, std::vector<T>{0., 0., 1., 1.}, std::size_t{3}, std::size_t{1});
    const auto top = unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{top_s}));
    auto side = [&](T y) {
        // the flank y: the boundary of the top at y, the vertical lines and the bottom
        points_vector<T, 3> q;
        for (std::size_t i = 0; i < nu; ++i)
            q.push_back(poles[i + (y < 0. ? 0 : nu)]);
        const auto c = std::make_shared<BSCurve<T, 3>>(q, ku, 3);
        const auto a = unwrap(make_vertex(m, c->value(0.))), b = unwrap(make_vertex(m, c->value(1.)));
        const auto a0 = unwrap(make_vertex(m, point<T, 3>{0., y, 0.})), b0 = unwrap(make_vertex(m, point<T, 3>{L, y, 0.}));
        const std::vector<EdgeId> e{unwrap(make_edge(m, a0, b0)), unwrap(make_edge(m, b0, b)), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c}, 0., 1., a, b)),
                                    unwrap(make_edge(m, a, a0))};
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., y, 0.}, Y, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
    };
    auto quad = [&](const std::vector<point<T, 3>> &p) {
        std::vector<EdgeId> e;
        for (std::size_t k = 0; k < p.size(); ++k)
            e.push_back(unwrap(make_edge(m, p[k], p[(k + 1) % p.size()])));
        const auto n = cross(p[1] - p[0], p[2] - p[0]), x = p[1] - p[0];
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0], n / norm(n), x / norm(x)}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
    };
    const std::vector<FaceId> faces{top, side(-w / 2.), side(w / 2.), quad({{0., -w / 2., 0.}, {L, -w / 2., 0.}, {L, w / 2., 0.}, {0., w / 2., 0.}}),
                                    quad({{0., -w / 2., 0.}, {0., w / 2., 0.}, {0., w / 2., H}, {0., -w / 2., H}}), quad({{L, -w / 2., 0.}, {L, -w / 2., H}, {L, w / 2., H}, {L, w / 2., 0.}})};
    SewOptions<T> so;
    so.tol = 1e-9;
    const auto s = unwrap(make_solid(m, unwrap(sew(m, faces, so)).shells.front()));
    expect_valid(m, s);
    const auto f1 = face_near(m, s, {1., -w / 2., 1.}), f2 = face_near(m, s, {1., w / 2., 1.}), mid = face_near(m, s, {0.5, 0., H});
    ASSERT_TRUE(f1.valid() && f2.valid() && mid.valid());
    const auto g = unwrap(full_round_geometry(m, s, f1, mid, f2));
    MESSAGE("bumped top: exact " << g.exact << ", deviation " << g.deviation);
    ASSERT_FALSE(g.exact);
    const auto x = unwrap(fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{mid}, std::vector<FaceId>{f2}));
    expect_valid(m, x);
}

TEST(tests_brep_full_round, one_face_round_a_loop)
{
    // a trough round z (a U of one B-spline revolved, closed by a flat ring): the same face on
    // both sides of the ring, round a loop: refused, saying to split it
    Model<T> m;
    const T R = 2., w = 0.5, h = 1.;
    const auto u = std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{{R - w / 2., 0., h}, {R - w / 2., 0., 0.}, {R + w / 2., 0., 0.}, {R + w / 2., 0., h}},
                                                   std::vector<T>{0., 0., 1. / 3., 2. / 3., 1., 1.}, 1);
    const auto a = unwrap(make_vertex(m, point<T, 3>{R - w / 2., 0., h})), b = unwrap(make_vertex(m, point<T, 3>{R + w / 2., 0., h}));
    const std::vector<EdgeId> e{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{u}, 0., 1., a, b)), unwrap(make_edge(m, b, a))};
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, {0., -1., 0.}, X}}, std::array<T, 4>{-20., 20., -20., 20.}), unwrap(make_wire(m, e))));
    const auto s = explore<SolidId>(m, unwrap(make_revolution(m, ShapeId{f}, ax1<T, 3>{point<T, 3>{0., 0., 0.}, Z}, 2. * pi)).shape).front();
    expect_valid(m, s);
    const auto trough = face_near(m, s, {0., R, 0.}), ring = face_near(m, s, {0., R, h});
    ASSERT_TRUE(trough.valid() && ring.valid());
    const auto before = census(m);
    expect_refused(fillet_full_round(m, s, std::vector<FaceId>{trough}, std::vector<FaceId>{ring}, std::vector<FaceId>{trough}), BuildErrc::NonGeneric, "split it");
    ASSERT_EQ(census(m), before);
}



// ---- the code review of PR 4: tight corners, a guide G1 only, seams of the sides, folding of a side

namespace
{
    /// A square of half side h with corners rounded to rho (a circle where rho >= h), closed at z = 0, one rational B-spline from the middle of its bottom side (start 0) or of its right side (start 1).
    BSCurveRational<T, 3> rounded_square(T h, T rho, int start)
    {
        std::vector<BSCurveRational<T, 3>> pieces;
        auto line = [&](point<T, 3> a, point<T, 3> b) { pieces.emplace_back(points_vector<T, 3>{a, b}, std::vector<T>{0., 0., 1., 1.}, std::vector<T>{1., 1.}, 1); };
        auto arc = [&](point<T, 3> a, point<T, 3> c, point<T, 3> b) {
            pieces.emplace_back(points_vector<T, 3>{a, c, b}, std::vector<T>{0., 0., 0., 1., 1., 1.}, std::vector<T>{1., std::sqrt(0.5), 1.}, 2);
        };
        if (rho >= h)
        {
            const std::vector<std::array<point<T, 3>, 3>> q{{point<T, 3>{0., -h, 0.}, {h, -h, 0.}, {h, 0., 0.}}, {point<T, 3>{h, 0., 0.}, {h, h, 0.}, {0., h, 0.}},
                                                           {point<T, 3>{0., h, 0.}, {-h, h, 0.}, {-h, 0., 0.}}, {point<T, 3>{-h, 0., 0.}, {-h, -h, 0.}, {0., -h, 0.}}};
            for (std::size_t i = 0; i < 4; ++i)
            {
                const auto &x = q[(i + std::size_t(start)) % 4];
                arc(x[0], x[1], x[2]);
            }
        }
        else
        {
            const T k = h - rho;
            std::vector<std::function<void()>> seq{
                [&] { line({0., -h, 0.}, {k, -h, 0.}); },          [&] { arc({k, -h, 0.}, {h, -h, 0.}, {h, -k, 0.}); }, [&] { line({h, -k, 0.}, {h, 0., 0.}); },
                [&] { line({h, 0., 0.}, {h, k, 0.}); },            [&] { arc({h, k, 0.}, {h, h, 0.}, {k, h, 0.}); },    [&] { line({k, h, 0.}, {-k, h, 0.}); },
                [&] { arc({-k, h, 0.}, {-h, h, 0.}, {-h, k, 0.}); }, [&] { line({-h, k, 0.}, {-h, -k, 0.}); },       [&] { arc({-h, -k, 0.}, {-h, -h, 0.}, {-k, -h, 0.}); },
                [&] { line({-k, -h, 0.}, {0., -h, 0.}); }};
            const std::size_t s0 = start == 0 ? 0 : 3;
            for (std::size_t i = 0; i < seq.size(); ++i)
                seq[(s0 + i) % seq.size()]();
        }
        auto c = pieces.front();
        for (std::size_t i = 1; i < pieces.size(); ++i)
            c = join(c, pieces[i]);
        return c;
    }

    struct Tube
    {
        SolidId s;
        FaceId inner, top, outer;
    };

    /// The end of a tube (height 1) between a rounded square of half side 1, corners ro, and one of half side 0.7, corners ri (each side one closed B-spline face); `exact_inner`: the inner side a circle of radius 0.7 (a periodic cylinder).
    Tube square_tube(Model<T> &m, T ro, T ri, int start_out = 0, int start_in = 0, bool exact_inner = false)
    {
        auto loop = [&](std::shared_ptr<Curve<T, 3>> c) {
            const auto [a, b] = c->bounds();
            const auto v = unwrap(make_vertex(m, c->value(a)));
            return unwrap(make_wire(m, std::vector<EdgeId>{unwrap(make_edge(m, c, a, b, v, v))}));
        };
        const auto wo = loop(std::make_shared<BSCurveRational<T, 3>>(rounded_square(1., ro, start_out)));
        std::shared_ptr<Curve<T, 3>> ci;
        if (exact_inner)
            ci = std::make_shared<EllipseCurve<T>>(0.7, 0.7, ax2<T, 3>{{{0., 0., 0.}, {0., 0., -1.}, X}});
        else
        {
            auto c = std::make_shared<BSCurveRational<T, 3>>(rounded_square(0.7, ri, start_in));
            c->reverse();
            ci = c;
        }
        const auto wi = loop(ci);
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), wo, std::vector<WireId>{wi}));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        return {s, face_near(m, s, ri >= 0.7 || exact_inner ? point<T, 3>{-0.7 * std::cos(0.1), 0.7 * std::sin(0.1), 0.5} : point<T, 3>{-0.7, 0.1, 0.5}),
                face_near(m, s, {0., -0.85, 1.}), face_near(m, s, ro >= 1. ? point<T, 3>{-std::cos(0.1), std::sin(0.1), 0.5} : point<T, 3>{-1., 0.1, 0.5})};
    }

    /// The volume a full round of radius 0.15 takes off the end of a concentric tube (the corners ro and ri, ro - ri = 0.3): two corners along the middle line.
    T square_tube_taken(T ro, T ri)
    {
        const T rm = (ro + ri) / 2., L = 8. * (0.85 - rm) + 2. * pi * rm;
        return 2. * corner_area(0.15) * L;
    }
}

TEST(tests_brep_full_round, square_tube_corners)
{
    // I-1: the end of a square tube with round corners, r = 0.15; across the inner corner of a bend
    // tighter than the ball the contact moves much faster than the guide. Both faces as F1 (the
    // guide on the outer or on the inner edge). Concentric corners (0.4 and 0.1): the centres on
    // the middle line (half side 0.85, corners 0.25, at z = 0.85), r = 0.15. (The volume taken off
    // is only printed: `signed_volume` on 512 points per face is 4e-3 off on the skin, 5e-4 on 2048)
    for (const auto [ro, ri] : std::vector<std::pair<T, T>>{{0.4, 0.1}, {0.4, 0.02}, {0.2, 0.02}})
    {
        std::array<T, 2> taken{};
        for (const bool outer : {true, false})
        {
            Model<T> m;
            const auto tb = square_tube(m, ro, ri);
            if (std::abs(ro - ri - 0.3) < 1e-12)
            {
                const auto g = unwrap(outer ? full_round_geometry(m, tb.s, tb.outer, tb.top, tb.inner, tight()) : full_round_geometry(m, tb.s, tb.inner, tb.top, tb.outer, tight()));
                const T k = 1. - 0.15 - (ro + ri) / 2.; // (where the corners of the middle line start)
                for (int i = 0; i <= 1000; ++i)
                {
                    const T t = g.t1 + (g.t2 - g.t1) * T(i) / 1000.;
                    const auto c = g.spine->value(t);
                    const T x = std::abs(c[0]), y = std::abs(c[1]);
                    const T off = x <= k ? std::abs(y - 0.85) : y <= k ? std::abs(x - 0.85) : std::abs(std::hypot(x - k, y - k) - (ro + ri) / 2.);
                    ASSERT_LE(std::max(off, std::abs(c[2] - 0.85)), 1e-7);
                    for (const auto &ct : g.contacts)
                        ASSERT_NEAR(norm(c - ct.curve->value(t)), 0.15, 1e-7);
                }
            }
            const auto t0 = std::chrono::steady_clock::now();
            const auto r = outer ? fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight())
                                 : fillet_full_round(m, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer}, tight());
            const auto dt = ms(t0);
            INFO((r ? std::string{} : r.error().message));
            ASSERT_TRUE(r.has_value());
            expect_valid(m, *r);
            ASSERT_EQ(n_faces(m, *r), n_faces(m, tb.s));
            taken[outer ? 0 : 1] = volume(m, tb.s) - volume(m, *r);
            MESSAGE("square tube " << ro << " / " << ri << (outer ? ", outer guide: " : ", inner guide: ") << dt << " ms, taken " << taken[outer ? 0 : 1]
                                   << (std::abs(ro - ri - 0.3) < 1e-12 ? std::string(" (concentric, two corners along the middle line: ") + std::to_string(square_tube_taken(ro, ri)) + ")" : std::string{}));
        }
    }
}

TEST(tests_brep_full_round, square_tube_folding_on_a_side)
{
    // m-1 (b) on a side: outer corners of 0.05 and 0.14, under the ball (0.15): the centre line
    // would fold back at the corners of the outer face; refused naming it, as the first or the
    // second side
    for (const T ro : {0.05, 0.14})
        for (const bool outer : {true, false})
        {
            Model<T> m;
            const auto tb = square_tube(m, ro, 0.02);
            const auto before = census(m);
            expect_refused(outer ? fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight())
                                 : fillet_full_round(m, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer}, tight()),
                           BuildErrc::NonGeneric, std::string("exceeds a radius of curvature of ") + (outer ? "the first side" : "the second side") + " along the guide");
            ASSERT_EQ(census(m), before);
        }
}

namespace
{
    /// A path of one rational B-spline: a line from (0, -R) to (1, -R), then a quarter of a circle of centre (1, 0) to (1 + R, 0) (a jump of curvature, G1 only).
    BSCurveRational<T, 3> line_then_arc(T R)
    {
        const BSCurveRational<T, 3> l{points_vector<T, 3>{{0., -R, 0.}, {1., -R, 0.}}, std::vector<T>{0., 0., 1., 1.}, std::vector<T>{1., 1.}, 1};
        const BSCurveRational<T, 3> a{points_vector<T, 3>{{1., -R, 0.}, {1. + R, -R, 0.}, {1. + R, 0., 0.}}, std::vector<T>{0., 0., 0., 1., 1., 1.}, std::vector<T>{1., std::sqrt(0.5), 1.}, 2};
        return join(l, a);
    }
}

TEST(tests_brep_full_round, wall_along_a_g1_path)
{
    // I-2: the top of a wall 0.3 thick and 1 high along a line then a quarter of a circle (inner
    // radius 0.1, the middle line 0.25), each side one B-spline: the guide G1 only. The skin creases
    // there (one-sided derivatives); two corners of r = 0.15 along the middle line (Pappus on the arc)
    Model<T> m;
    const T w = 0.3, h = 1., R = 0.1;
    auto ci = std::make_shared<BSCurveRational<T, 3>>(line_then_arc(R)), co = std::make_shared<BSCurveRational<T, 3>>(line_then_arc(R + w));
    const auto [i0, i1] = ci->bounds();
    const auto [o0, o1] = co->bounds();
    const auto vi0 = unwrap(make_vertex(m, ci->value(i0))), vi1 = unwrap(make_vertex(m, ci->value(i1))), vo0 = unwrap(make_vertex(m, co->value(o0))), vo1 = unwrap(make_vertex(m, co->value(o1)));
    const std::vector<EdgeId> e{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{ci}, i0, i1, vi0, vi1)), unwrap(make_edge(m, vi1, vo1)),
                                unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{co}, o0, o1, vo0, vo1)), unwrap(make_edge(m, vo0, vi0))};
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), unwrap(make_wire(m, e))));
    const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}));
    const auto top = face_near(m, s, {0.5, -R - w / 2., h}), f1 = face_near(m, s, {0.5, -R, h / 2.}), f2 = face_near(m, s, {0.5, -R - w, h / 2.});
    const auto t0 = std::chrono::steady_clock::now();
    const auto r = fillet_full_round(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, tight());
    const auto dt = ms(t0);
    INFO((r ? std::string{} : r.error().message));
    ASSERT_TRUE(r.has_value());
    expect_valid(m, *r);
    ASSERT_EQ(n_faces(m, *r), n_faces(m, s));
    const T taken = volume(m, s) - volume(m, *r), expected = 2. * corner_area(0.15) * (1. + pi / 2. * (R + w / 2.));
    MESSAGE("wall along a G1 path: " << dt << " ms, taken " << taken << " (" << expected << ": signed_volume, not split at the knots of the skin)");
    ASSERT_NEAR(taken, expected, 2e-5);
    // the centres on the middle line (y = -0.25 to x = 1, then the arc of centre (1, 0)), r = 0.15;
    // one crease, where the line turns into the arc
    const auto g = unwrap(full_round_geometry(m, s, f1, top, f2, tight()));
    const auto c0 = c0_knots(*g.surface)[1];
    ASSERT_EQ(c0.size(), 1u);
    ASSERT_NEAR(c0[0], 1., 1e-12);
    MESSAGE("wall along a G1 path: the skin within " << g.deviation << " of the sections");
    for (int i = 0; i <= 1000; ++i)
    {
        const T t = g.t1 + (g.t2 - g.t1) * T(i) / 1000.;
        const auto c = g.spine->value(t);
        const T off = c[0] <= 1. ? std::abs(c[1] + R + w / 2.) : std::abs(std::hypot(c[0] - 1., c[1]) - (R + w / 2.));
        ASSERT_LE(std::max(off, std::abs(c[2] - (h - 0.15))), 1e-7);
        for (const auto &ct : g.contacts)
            ASSERT_NEAR(norm(c - ct.curve->value(t)), 0.15, 1e-7);
    }
}

TEST(tests_brep_full_round, tube_seams)
{
    // the end of a tube, its sides closed B-splines (a square of round corners 0.4 and 0.1; round,
    // 1 and 0.7) or the inner one a periodic cylinder (0.7). Every closed side has a seam edge from
    // the vertex of its edge with the top. The seams at the same station (both from x = 0 or both
    // from y = 0): built, as since PR 4; at different stations (refused by PR 4): built since PR 5,
    // the seam of the second side moved on the copy. Valid, the faces of the solid given, the same
    // volume taken off as with the seams aligned (round: Pappus, the two corners along the circle
    // of radius 0.85, within 1e-9); the pcurves of the moved side projected, within the tolerance
    // of the faces
    struct Case
    {
        T ro;
        int so, si;
        bool exact, moved;
    };
    const T round_taken = 2. * corner_area(0.15) * 2. * pi * 0.85;
    for (const auto &c : std::vector<Case>{{0.4, 0, 0, false, false},
                                           {1., 0, 0, false, false},
                                           {0.4, 1, 1, false, false},
                                           {1., 1, 1, false, false},
                                           {1., 1, 0, true, false},
                                           {0.4, 1, 0, false, true},
                                           {1., 0, 1, false, true},
                                           {1., 0, 0, true, true}})
        for (const bool outer : {true, false})
        {
            Model<T> m;
            const auto tb = square_tube(m, c.ro, c.exact || c.ro >= 1. ? 0.7 : 0.1, c.so, c.si, c.exact);
            const auto r = outer ? fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight())
                                 : fillet_full_round(m, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer}, tight());
            const std::string what = "tube " + std::to_string(c.ro) + ", seams " + std::to_string(c.so) + std::to_string(c.si) + (c.exact ? " (inner exact)" : "") +
                                     (c.moved ? " (moved)" : "") + (outer ? ", outer guide" : ", inner guide");
            INFO(what << ": " << (r ? std::string("built") : r.error().message));
            ASSERT_TRUE(r.has_value());
            expect_valid(m, *r);
            ASSERT_EQ(n_faces(m, *r), n_faces(m, tb.s));
            // (the edges and vertices of aligned seams: the edge with the top gone, the seam of the
            // fillet and its two contacts come; the other edge of a moved side restarted, not cut:
            // 6 -> 7 edges, 4 vertices)
            ASSERT_EQ(explore<EdgeId>(m, ShapeId{*r}).size(), explore<EdgeId>(m, ShapeId{tb.s}).size() + 1);
            ASSERT_EQ(explore<VertexId>(m, ShapeId{*r}).size(), explore<VertexId>(m, ShapeId{tb.s}).size());
            T edge_tol{}, gap{};
            for (auto e : explore<EdgeId>(m, ShapeId{*r}))
                edge_tol = std::max(edge_tol, m.edge(e).tol);
            // (the largest distance of a pcurve on its surface from its edge, 200 points each)
            for (auto f : explore<FaceId>(m, ShapeId{*r}))
                for (auto w : m.face(f).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (const auto &ed = m.edge(ce.edge); !ed.degenerate && ce.pcurve)
                            for (int i = 0; i <= 200; ++i)
                            {
                                const T t = ed.u1 + (ed.u2 - ed.u1) * T(i) / 200.;
                                const auto uv = ce.pcurve->value(t);
                                gap = std::max(gap, norm(m.face(f).surface->value(uv[0], uv[1]) - ed.curve->value(t)));
                            }
            const T taken = volume(m, tb.s) - volume(m, *r);
            MESSAGE(what << ": taken " << taken << ", largest edge tolerance " << edge_tol << ", largest pcurve gap " << gap);
            ASSERT_LE(gap, edge_tol);
            ASSERT_LE(edge_tol, 1e-5);
            // (the inner side a cylinder: its face integrates within 1e-7, seams aligned or not)
            if (c.ro >= 1.)
                ASSERT_NEAR(taken, round_taken, c.exact ? 2e-7 : 1e-8);
        }
}

TEST(tests_brep_full_round, tube_seam_not_moved)
{
    // the geometry alone does not move a seam (no copy to move it on): offset seams still refused
    {
        Model<T> m;
        const auto tb = square_tube(m, 0.4, 0.1, 1, 0, false);
        const auto g = full_round_geometry(m, tb.s, tb.outer, tb.top, tb.inner, tight());
        ASSERT_FALSE(g.has_value());
        ASSERT_NE(g.error().message.find("cross at different stations of the loop"), std::string::npos);
    }
    // a seam to move on a side that is not a band between two closed edges (its other edge split
    // in two): refused, saying so; the model unchanged
    Model<T> m;
    const auto tb = square_tube(m, 0.4, 0.1, 1, 0, false);
    EdgeId bottom{};
    for (auto e : explore<EdgeId>(m, ShapeId{tb.inner}))
        if (const auto &ed = m.edge(e); ed.v1 == ed.v2 && ed.curve->value(ed.u1)[2] < 0.5)
            bottom = e;
    ASSERT_TRUE(bottom.valid());
    const auto &eb = m.edge(bottom);
    (void)unwrap(split_edge(m, bottom, eb.u1 + 0.3 * (eb.u2 - eb.u1)));
    expect_valid(m, tb.s);
    const auto before = census(m);
    expect_refused(fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight()), BuildErrc::NonGeneric,
                   "is not a band between its edge with the middle face and one other closed edge");
    ASSERT_EQ(census(m), before);
}


namespace
{
    /// A circle of radius R at height z from the angle a0, interpolated (values and tangents) by a cubic B-spline through n + 1 points: closed, not periodic.
    BSCurve<T, 3> interpolated_circle(T R, T z, T a0, int n)
    {
        std::vector<constrType<T, 3, 2>> q;
        std::vector<T> u;
        for (int i = 0; i <= n; ++i)
        {
            const T s = T(i) / n, a = a0 + 2. * pi * s;
            q.push_back({point<T, 3>{R * std::cos(a), R * std::sin(a), z}, point<T, 3>{-2. * pi * R * std::sin(a), 2. * pi * R * std::cos(a), 0.}});
            u.push_back(s);
        }
        return interpolate<T, 3, 2>(q, u);
    }

    /// The cylinder of radius 1 from z = 0 to 1, its sections turned by twist z (its seam a helix): one closed B-spline, interpolated in v through 11 sections.
    std::shared_ptr<BSSurface<T, 3>> twisted_cylinder(T twist, int n)
    {
        std::vector<BSCurve<T, 3>> secs;
        std::vector<T> v;
        for (int j = 0; j <= 10; ++j)
            secs.push_back(interpolated_circle(1., j / 10., twist * j / 10., n)), v.push_back(j / 10.);
        const std::size_t nu = secs.front().poles().size();
        std::vector<points_vector<T, 3>> cols(nu);
        for (const auto &c : secs)
            for (std::size_t i = 0; i < nu; ++i)
                cols[i].push_back(c.poles()[i]);
        std::vector<BSCurve<T, 3>> ic;
        for (auto &c : cols)
            ic.push_back(interpolate<T, 3>(c, v, std::size_t{3}));
        points_vector<T, 3> p(nu * ic.front().poles().size());
        for (std::size_t i = 0; i < nu; ++i)
            for (std::size_t j = 0; j < ic[i].poles().size(); ++j)
                p[i + j * nu] = ic[i].poles()[j];
        return std::make_shared<BSSurface<T, 3>>(p, secs.front().knotsFlats(), ic.front().knotsFlats(), secs.front().degree(), std::size_t{3});
    }
}

TEST(tests_brep_full_round, start_at_a_slanted_seam)
{
    // question 14, from the code review: the chamfer at the top of a cylinder (from radius 1 at
    // z = 1 to 0.9 at z = 1.1) taken by a full round between the side and the top. The side is a
    // closed B-spline whose seam is a helix (turned by `twist` from z = 0 to 1): the contact on it
    // crosses the seam at another station than the vertex of the guide, and the loop starts
    // there. The section: the circle tangent to x = 1, z = 1.1 and x + z = 2; the volume taken off
    // by Pappus, within the error of the interpolated side
    for (const T twist : {0., 0.5, 1.5})
    {
        Model<T> m;
        const auto c0 = interpolated_circle(1., 0., 0., 256), c1 = interpolated_circle(1., 1., twist, 256), c2 = interpolated_circle(0.9, 1.1, twist, 256);
        // (the chamfer ruled between c1 and c2)
        points_vector<T, 3> pr = c1.poles();
        for (const auto &q : c2.poles())
            pr.push_back(q);
        const auto chamfer_srf = std::make_shared<BSSurface<T, 3>>(pr, c1.knotsFlats(), std::vector<T>{0., 0., 1., 1.}, c1.degree(), std::size_t{1});
        std::vector<FaceId> faces{unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{twisted_cylinder(twist, 256)})), unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{chamfer_srf}))};
        for (const auto *c : {&c0, &c2})
        {
            const auto cp = std::make_shared<BSCurve<T, 3>>(*c);
            const auto v = unwrap(make_vertex(m, cp->value(0.)));
            const auto e = unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{cp}, 0., 1., v, v));
            faces.push_back(unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., cp->value(0.)[2]}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}),
                                             unwrap(make_wire(m, std::vector<EdgeId>{e})))));
        }
        const auto s = unwrap(make_solid(m, unwrap(sew(m, faces)).shells.front()));
        expect_valid(m, s);
        auto near = [&](const point<T, 3> &p) {
            for (auto f : explore<FaceId>(m, ShapeId{s}))
            {
                const auto y = extrema_surf_pnt(*m.face(f).surface, p, 1e-12, std::array<std::size_t, 2>{20, 20});
                if (y[2] < 1e-4 && classify(m, f, point<T, 2>{y[0], y[1]}, 1e-4) == Location::In)
                    return f;
            }
            return FaceId{};
        };
        const auto side = near({-1., 0., 0.5}), chamfer = near({-0.95, 0., 1.05}), top = near({0., 0., 1.1});
        ASSERT_TRUE(side.valid() && chamfer.valid() && top.valid());
        // the start of the loop: at the vertex of the guide without a twist, past it with one
        const auto g = unwrap(full_round_geometry(m, s, side, chamfer, top, tight()));
        EdgeId ge{};
        for (auto e : explore<EdgeId>(m, ShapeId{side}))
            if (std::ranges::contains(explore<EdgeId>(m, ShapeId{chamfer}), e))
                ge = e;
        // (a copy: the fillet adds edges to the model, whose storage may move; a reference kept to
        // the edge was read after it, freed memory, and crashed on Windows)
        const T guide_u1 = m.edge(ge).u1;
        const bool moved = std::abs(g.t1 - guide_u1) > 1e-6;
        ASSERT_EQ(moved, twist > 0.);
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = unwrap(fillet_full_round(m, s, std::vector<FaceId>{side}, std::vector<FaceId>{chamfer}, std::vector<FaceId>{top}, tight()));
        const auto dt = ms(t0);
        expect_valid(m, r);
        ASSERT_EQ(n_faces(m, r), n_faces(m, s));
        // the contact on the side: a closed edge whose vertex is on the seam edge of the side (the
        // edge its wire uses twice), where the loop starts (follow-up of the code review)
        {
            FaceId sf{};
            for (auto f : explore<FaceId>(m, ShapeId{r}))
            {
                const auto y = extrema_surf_pnt(*m.face(f).surface, point<T, 3>{-1., 0., 0.5}, 1e-12, std::array<std::size_t, 2>{20, 20});
                if (y[2] < 1e-4 && classify(m, f, point<T, 2>{y[0], y[1]}, 1e-4) == Location::In)
                    sf = f;
            }
            ASSERT_TRUE(sf.valid());
            EdgeId seam{}, contact{};
            for (auto w : m.face(sf).wires)
            {
                const auto &cs = m.wire(w).coedges;
                for (const auto &ce : cs)
                {
                    if (std::ranges::count_if(cs, [&](const CoEdge<T> &x) { return x.edge == ce.edge; }) == 2)
                        seam = ce.edge;
                    else if (const auto &e = m.edge(ce.edge); e.v1 == e.v2 && e.curve->value(e.u1)[2] > 0.5)
                        contact = ce.edge;
                }
            }
            ASSERT_TRUE(seam.valid() && contact.valid());
            const auto &se = m.edge(seam);
            const auto p = m.vertex(m.edge(contact).v1).pnt;
            ASSERT_LE(extrema_curve_point(*se.curve, p, 1e-12)[1], 1e-7);
            ASSERT_TRUE(m.edge(contact).v1 == se.v1 || m.edge(contact).v1 == se.v2);
        }
        // Pappus: the section taken off, the polygon (1, cz), (1, 1), (0.9, 1.1), (cx, 1.1), (cx, cz)
        // less the quarter of disc of centre (cx, cz)
        const T rr = 0.1 / (2. - std::sqrt(2.)), cx = 1. - rr, cz = 1.1 - rr;
        const std::vector<std::array<T, 2>> P{{1., cz}, {1., 1.}, {0.9, 1.1}, {cx, 1.1}, {cx, cz}};
        T A = 0., Mx = 0.;
        for (std::size_t i = 0; i < P.size(); ++i)
        {
            const auto &p = P[i], &q = P[(i + 1) % P.size()];
            const T cr = p[0] * q[1] - q[0] * p[1];
            A += cr / 2., Mx += (p[0] + q[0]) * cr / 6.;
        }
        A = std::abs(A), Mx = std::abs(Mx);
        const T As = pi * rr * rr / 4., xs = cx + 4. * rr / (3. * pi), Ar = A - As, xr = (Mx - As * xs) / Ar;
        const T expected = 2. * pi * xr * Ar, taken = volume(m, s) - volume(m, r);
        // (the top first: the guide on the top, the loop from where the contact on the side, now
        // the second side, crosses its seam)
        expect_same_swapped(m, s, side, chamfer, top, r, 5e-6, tight(), "slanted seam, twist " + std::to_string(twist));
        MESSAGE("slanted seam, twist " << twist << ": start " << g.t1 << " (vertex " << guide_u1 << "), " << dt << " ms, taken " << taken << " (Pappus " << expected << ", gap "
                                       << taken - expected << ")");
        ASSERT_NEAR(taken, expected, 5e-6);
    }
}

namespace
{
    struct Wall
    {
        SolidId s;
        FaceId side1, top, side2;
    };

    /// A wall 0.3 wide and 1 high along path(0) (its side 1) and path(0.3) (its side 2, offset toward -y), each one curve; the faces found at the point p of the path.
    Wall wall_along(Model<T> &m, const std::function<std::shared_ptr<Curve<T, 3>>(T)> &path, const point<T, 3> &p)
    {
        const T w = 0.3, h = 1.;
        const auto ci = path(0.), co = path(w);
        const auto [i0, i1] = ci->bounds();
        const auto [o0, o1] = co->bounds();
        const auto vi0 = unwrap(make_vertex(m, ci->value(i0))), vi1 = unwrap(make_vertex(m, ci->value(i1))), vo0 = unwrap(make_vertex(m, co->value(o0))),
                   vo1 = unwrap(make_vertex(m, co->value(o1)));
        const std::vector<EdgeId> e{unwrap(make_edge(m, ci, i0, i1, vi0, vi1)), unwrap(make_edge(m, vi1, vo1)), unwrap(make_edge(m, co, o0, o1, vo0, vo1)), unwrap(make_edge(m, vo0, vi0))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-500., 500., -500., 500.}), unwrap(make_wire(m, e))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., h}));
        return {s, face_near(m, s, {p[0], p[1], h / 2.}), face_near(m, s, {p[0], p[1] - w / 2., h}), face_near(m, s, {p[0], p[1] - w, h / 2.})};
    }
}

TEST(tests_brep_full_round, wall_along_an_arc_of_another_speed)
{
    // follow-up of the code review: a line on [0, 1] then an arc of radius R (about 0.5 long)
    // parametrized by its angle, joined (`join` keeps the parameter of each piece: it runs up to
    // R times faster on the arc than on the line). The speed of the parameters of the sides
    // jumps there by a factor of about R. Built by master (PR 3); r / R from 1e-2 to 1e-5
    for (const T ratio : {1e-2, 1e-3, 1e-4, 1e-5})
    {
        const T R = 0.15 / ratio;
        Model<T> m;
        const auto wl = wall_along(
            m,
            [R](T off) -> std::shared_ptr<Curve<T, 3>> {
                const BSCurveRational<T, 3> l{points_vector<T, 3>{{0., -off, 0.}, {1., -off, 0.}}, std::vector<T>{0., 0., 1., 1.}, std::vector<T>{1., 1.}, 1};
                const auto a = build_circle_arc<T>(R + off, -pi / 2., -pi / 2. + 0.5 / R, ax2<T, 3>{{{1., R, 0.}, Z, X}});
                return std::make_shared<BSCurveRational<T, 3>>(join(l, a));
            },
            {0.5, 0., 0.});
        const auto r = fillet_full_round(m, wl.s, std::vector<FaceId>{wl.side1}, std::vector<FaceId>{wl.top}, std::vector<FaceId>{wl.side2}, tight());
        INFO("r / R = " << ratio << ": " << (r ? std::string("built") : r.error().message));
        ASSERT_TRUE(r.has_value());
        expect_valid(m, *r);
        ASSERT_EQ(n_faces(m, *r), n_faces(m, wl.s));
        const auto g = unwrap(full_round_geometry(m, wl.s, wl.side1, wl.top, wl.side2, tight()));
        T dr{}, tw{};
        for (int i = 0; i <= 4000; ++i)
        {
            const T t = g.t1 + (g.t2 - g.t1) * T(i) / 4000.;
            for (const auto &ct : g.contacts)
                if (const T d = std::abs(norm(g.spine->value(t) - ct.curve->value(t)) - 0.15); d > dr)
                    dr = d, tw = t;
        }
        MESSAGE("r / R = " << ratio << ": |r - 0.15| " << dr << " at " << tw << " (" << g.t1 << ", " << g.t2 << "), the skin within " << g.deviation);
        ASSERT_LE(dr, 1e-5); // (approx_tol: the skin)
    }
}

TEST(tests_brep_full_round, wall_with_a_kinked_guide)
{
    // follow-up of the code review: the path a polyline of degree 1 whose tangent turns by 2, 10
    // or 30 degrees: no ball at the kink; refused, saying that the guide kinks
    for (const T deg : {2., 10., 30.})
    {
        const T a = deg * pi / 180.;
        Model<T> m;
        const auto wl = wall_along(
            m,
            [a](T off) -> std::shared_ptr<Curve<T, 3>> {
                const point<T, 3> n1{0., -1., 0.}, n2{std::sin(a), -std::cos(a), 0.}, d2{std::cos(a), std::sin(a), 0.};
                const point<T, 3> c{1. + off * std::tan(a / 2.), -off, 0.};
                return std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{off * n1, c, point<T, 3>{1., 0., 0.} + d2 + off * n2}, std::vector<T>{0., 0., 0.5, 1., 1.}, 1);
            },
            {0.5, 0., 0.});
        const auto before = census(m);
        expect_refused(fillet_full_round(m, wl.s, std::vector<FaceId>{wl.side1}, std::vector<FaceId>{wl.top}, std::vector<FaceId>{wl.side2}, tight()), BuildErrc::NonGeneric,
                       "the guide kinks");
        ASSERT_EQ(census(m), before);
    }
}

TEST(tests_brep_full_round, fold_near_the_station)
{
    // where the march stops, the folding of a face is looked for around the station that failed
    // and at the radius of the ball there (follow-up of the code review of PR 4: along all the
    // edges at the radius of the first ball, a fillet of varying radius could name a face bent
    // far away in place of "no ball"). The end of a square tube, its outer corners 0.05
    Model<T> m;
    const auto tb = square_tube(m, 0.05, 0.02);
    const auto q = full_round_detail::setup(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight(), "test");
    const T sgn = q.convex ? -1. : 1.;
    std::array<T, 3> sign{};
    for (std::size_t k = 0; k < 3; ++k)
        sign[k] = sgn * (q.side[k].orient == Orientation::Forward ? 1. : -1.);
    // the middle of a side of the square, the corners 0.95 away: none within 4 radii
    ASSERT_FALSE(full_round_detail::fold_near(m, q, sign, point<T, 3>{0., -1., 1.}, 0.6, 0.15).has_value());
    // near a corner: the outer side (the first), bent at 0.05
    const auto f = full_round_detail::fold_near(m, q, sign, point<T, 3>{0.9, -1., 1.}, 0.6, 0.15);
    ASSERT_TRUE(f.has_value());
    ASSERT_EQ(f->first, 0u);
    ASSERT_NEAR(f->second, 0.05, 1e-6);
    // a ball of 0.04 there rolls round the corner
    ASSERT_FALSE(full_round_detail::fold_near(m, q, sign, point<T, 3>{0.9, -1., 1.}, 0.6, 0.04).has_value());
}

namespace
{
    /// The faces of the solid s, those of its voids too.
    std::vector<FaceId> all_faces(const Model<T> &m, SolidId s)
    {
        std::vector<FaceId> r;
        std::vector<ShellId> shells{m.solid(s).outer};
        shells.insert(shells.end(), m.solid(s).voids.begin(), m.solid(s).voids.end());
        for (auto sh : shells)
            for (const auto &fu : m.shell(sh).faces)
                r.push_back(fu.face);
        return r;
    }

    /// The face of s (voids included) through p, and its cylindrical face.
    FaceId any_face_near(const Model<T> &m, SolidId s, const point<T, 3> &p)
    {
        for (auto f : all_faces(m, s))
        {
            const auto y = extrema_surf_pnt(*m.face(f).surface, p, 1e-12, std::array<std::size_t, 2>{20, 20});
            if (y[2] < 1e-7 && classify(m, f, point<T, 2>{y[0], y[1]}, 1e-7) != Location::Out)
                return f;
        }
        return FaceId{};
    }

    FaceId cylinder_face(const Model<T> &m, SolidId s)
    {
        for (auto f : all_faces(m, s))
            if (dynamic_cast<const CylindricalSurface<T> *>(m.face(f).surface.get()))
                return f;
        return FaceId{};
    }

    /// The volume of s, its voids taken off.
    T volume_with_voids(const Model<T> &m, SolidId s)
    {
        T v = signed_volume(m, m.solid(s).outer, 512);
        for (auto sh : m.solid(s).voids)
            v += signed_volume(m, sh, 512);
        return v;
    }
}

TEST(tests_brep_full_round, sewn_disc_orientations)
{
    // (follow-up of the fix of the order of the sides: every loop of PR 4 came from `make_prism`
    // or `make_revolution`, its faces always oriented the same way in the shell.) A disc (R = 1,
    // t = 0.3) sewn face by face: its bottom and its top each with its plane reversed or not (the
    // face then reversed in the shell), sewn in both orders, its sides in both orders: the exact
    // torus, the same volume (Pappus)
    const T R = 1., t = 0.3, r = t / 2.;
    for (const unsigned flips : {0u, 1u, 2u, 3u}) // (bit 0: the bottom, bit 1: the top)
        for (const bool rev : {false, true})
            for (const bool top_first : {false, true})
            {
                Model<T> m;
                std::vector<FaceId> f;
                for (int k = 0; k < 2; ++k)
                {
                    const T z = k == 0 ? 0. : t;
                    const bool flip = (flips >> k) & 1u;
                    const T nz = (k == 0 ? -1. : 1.) * (flip ? -1. : 1.);
                    const ax2<T, 3> ax{{{0., 0., z}, {0., 0., nz}, X}};
                    const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(R, R, ax)));
                    f.push_back(unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2., 2., -2., 2.}), unwrap(make_wire(m, std::vector<EdgeId>{e})))));
                }
                f.push_back(unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{std::make_shared<CylindricalSurface<T>>(R, ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{0., 2. * pi, 0., t})})));
                if (rev)
                    std::ranges::reverse(f);
                const auto s = unwrap(make_solid(m, unwrap(sew(m, f)).shells.front()));
                expect_valid(m, s);
                const auto top = any_face_near(m, s, {0., 0., t}), bottom = any_face_near(m, s, {0., 0., 0.}), rim = cylinder_face(m, s);
                ASSERT_TRUE(top.valid() && bottom.valid() && rim.valid());
                const auto x = top_first ? fillet_full_round(m, s, std::vector<FaceId>{top}, std::vector<FaceId>{rim}, std::vector<FaceId>{bottom}, tight())
                                         : fillet_full_round(m, s, std::vector<FaceId>{bottom}, std::vector<FaceId>{rim}, std::vector<FaceId>{top}, tight());
                const std::string what = "bottom " + std::to_string(flips & 1u) + ", top " + std::to_string((flips >> 1) & 1u) + ", sewn " + (rev ? "reversed" : "in order") +
                                         (top_first ? ", top first" : ", bottom first");
                INFO(what << ": " << (x ? std::string("built") : x.error().message));
                ASSERT_TRUE(x.has_value());
                expect_valid(m, *x);
                ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, *x).size(), 1u);
                // (the disc given exactly: its rim on a cylinder integrates within 5e-8, as in disc_rim)
                const T gap = pi * R * R * t - volume(m, *x) - pappus(R - r, r, 1., 1.);
                MESSAGE("sewn disc, " << what << ": volume gap " << gap);
                ASSERT_NEAR(gap, 0., 1e-9);
            }
}

TEST(tests_brep_full_round, disc_cavity)
{
    // a cavity in the shape of a disc (R = 1, t = 0.3) in a block: a void shell, its rim a concave
    // loop; both orders of the sides: the torus adds the two corners (Pappus)
    const T R = 1., t = 0.3, r = t / 2.;
    for (const bool top_first : {false, true})
    {
        Model<T> m;
        std::vector<EdgeId> e;
        const std::vector<std::array<T, 2>> sq{{-2., -2.}, {2., -2.}, {2., 2.}, {-2., 2.}};
        for (std::size_t i = 0; i < 4; ++i)
            e.push_back(unwrap(make_edge(m, point<T, 3>{sq[i][0], sq[i][1], -1.}, point<T, 3>{sq[(i + 1) % 4][0], sq[(i + 1) % 4][1], -1.})));
        const auto fb = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., -1.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), unwrap(make_wire(m, e))));
        const auto block = solid_of(m, make_prism(m, fb, point<T, 3>{0., 0., 2.3}));
        const ax2<T, 3> ax{{{0., 0., 0.}, Z, X}};
        const auto ce = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(R, R, ax)));
        const auto fd = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2., 2., -2., 2.}), unwrap(make_wire(m, std::vector<EdgeId>{ce}))));
        const auto disc = solid_of(m, make_prism(m, fd, point<T, 3>{0., 0., t}));
        const auto s = unwrap(cut(m, ShapeId{block}, ShapeId{disc})).solids.front();
        expect_valid(m, s);
        ASSERT_EQ(m.solid(s).voids.size(), 1u);
        const auto top = any_face_near(m, s, {0., 0., t}), bottom = any_face_near(m, s, {0., 0., 0.}), rim = cylinder_face(m, s);
        ASSERT_TRUE(top.valid() && bottom.valid() && rim.valid());
        const auto x = top_first ? fillet_full_round(m, s, std::vector<FaceId>{top}, std::vector<FaceId>{rim}, std::vector<FaceId>{bottom}, tight())
                                 : fillet_full_round(m, s, std::vector<FaceId>{bottom}, std::vector<FaceId>{rim}, std::vector<FaceId>{top}, tight());
        INFO(std::string(top_first ? "top first: " : "bottom first: ") << (x ? std::string("built") : x.error().message));
        ASSERT_TRUE(x.has_value());
        expect_valid(m, *x);
        ASSERT_EQ(m.solid(*x).voids.size(), 1u);
        // (the block less the disc given exactly: the rim of the cavity integrates within 5e-8)
        const T added = volume_with_voids(m, *x) - (4. * 4. * 2.3 - pi * R * R * t), gap = added - pappus(R - r, r, 1., 1.);
        MESSAGE("disc cavity" << std::string(top_first ? ", top first" : ", bottom first") << ": material added " << added << ", gap " << gap);
        ASSERT_NEAR(gap, 0., 1e-9);
    }
}

namespace
{
    /// The end of a round tube (radii S and 0.7 S, height S), its walls rational circles extruded from the angles a_out and a_in.
    Tube round_tube(Model<T> &m, T a_out, T a_in, T S = 1.)
    {
        auto loop = [&](T R, T a0, bool reversed) {
            auto c = std::make_shared<BSCurveRational<T, 3>>(build_circle_arc<T>(R, a0, a0 + 2. * pi, ax2<T, 3>{{{0., 0., 0.}, Z, X}}));
            if (reversed)
                c->reverse();
            const auto [u1, u2] = c->bounds();
            const auto v = unwrap(make_vertex(m, c->value(u1)));
            return unwrap(make_wire(m, std::vector<EdgeId>{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c}, u1, u2, v, v))}));
        };
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-2. * S, 2. * S, -2. * S, 2. * S}), loop(S, a_out, false),
                                        std::vector<WireId>{loop(0.7 * S, a_in, true)}));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., S}));
        return {s, face_near(m, s, {-0.7 * S * std::cos(0.1), 0.7 * S * std::sin(0.1), 0.5 * S}, S), face_near(m, s, {0., -0.85 * S, S}, S),
                face_near(m, s, {-S * std::cos(0.1), S * std::sin(0.1), 0.5 * S}, S)};
    }

    T shortest_edge(const Model<T> &m, SolidId s)
    {
        T l = std::numeric_limits<T>::infinity();
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
            if (const auto &ed = m.edge(e); !ed.degenerate)
                l = std::min(l, norm(ed.curve->value(ed.u2) - ed.curve->value(ed.u1)) + norm(ed.curve->value(0.5 * (ed.u1 + ed.u2)) - ed.curve->value(ed.u1)));
        return l;
    }
}

TEST(tests_brep_full_round, tube_seams_within_tolerance)
{
    // code review of PR 5: the seams 1e-7 rad apart (a contact 7e-8 from the other seam, under
    // tol): the path of aligned seams, no edge 1e-7 long; the same edges and vertices as aligned
    for (const T da : {0., 1e-7})
    {
        Model<T> m;
        const auto tb = round_tube(m, 0., da);
        const auto r = unwrap(fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight()));
        expect_valid(m, r);
        MESSAGE("seams " << da << " rad apart: edges " << explore<EdgeId>(m, ShapeId{r}).size() << ", vertices " << explore<VertexId>(m, ShapeId{r}).size() << ", shortest edge "
                         << shortest_edge(m, r));
        ASSERT_EQ(explore<EdgeId>(m, ShapeId{r}).size(), 7u);
        ASSERT_EQ(explore<VertexId>(m, ShapeId{r}).size(), 4u);
        ASSERT_GT(shortest_edge(m, r), 0.1);
    }
}

TEST(tests_brep_full_round, tube_rounded_at_both_ends)
{
    // code review of PR 5: the seams apart; the top rounded (the seam of one wall moved), then the
    // bottom of the result, each end with either wall as F1: built, valid; the volume taken off
    // twice that of one end (round: Pappus). The seam moved onto a knot of the other wall (the
    // square, its seam at the joint of two lines; the round, a quarter of a turn apart, at the
    // joint of two arcs) or between two (the round, 0.3 rad apart)
    struct Case
    {
        bool square;
        T a_in;
    };
    for (const auto &c : std::vector<Case>{{true, 0.}, {false, 0.5 * pi}, {false, 0.3}})
        for (const bool outer1 : {true, false})
            for (const bool outer2 : {true, false})
            {
                Model<T> m;
                const auto tb = c.square ? square_tube(m, 0.4, 0.1, 1, 0, false) : round_tube(m, 0., c.a_in);
                auto round_end = [&](SolidId s, FaceId mid, FaceId out, FaceId in, bool outer) {
                    return outer ? fillet_full_round(m, s, std::vector<FaceId>{out}, std::vector<FaceId>{mid}, std::vector<FaceId>{in}, tight())
                                 : fillet_full_round(m, s, std::vector<FaceId>{in}, std::vector<FaceId>{mid}, std::vector<FaceId>{out}, tight());
                };
                const auto r1 = unwrap(round_end(tb.s, tb.top, tb.outer, tb.inner, outer1));
                expect_valid(m, r1);
                auto wall = [&](T rad) {
                    for (auto f : explore<FaceId>(m, ShapeId{r1}))
                    {
                        const auto y = extrema_surf_pnt(*m.face(f).surface, c.square ? point<T, 3>{-(rad < 0.85 ? 0.7 : 1.), 0.1, 0.3} : point<T, 3>{-rad * std::cos(0.1), rad * std::sin(0.1), 0.3},
                                                        1e-12, std::array<std::size_t, 2>{20, 20});
                        if (y[2] < 1e-7)
                            return f;
                    }
                    return FaceId{};
                };
                const auto bottom = face_near(m, r1, {0., -0.85, 0.}), outer = wall(1.), inner = wall(0.7);
                ASSERT_TRUE(bottom.valid() && outer.valid() && inner.valid());
                const auto r2 = round_end(r1, bottom, outer, inner, outer2);
                const std::string what = std::string(c.square ? "square" : "round") + (c.square ? std::string{} : ", inner seam at " + std::to_string(c.a_in)) +
                                         (outer1 ? ", top from the outer wall" : ", top from the inner wall") + (outer2 ? ", bottom from the outer wall" : ", bottom from the inner wall");
                INFO(what << ": " << (r2 ? std::string("built") : r2.error().message));
                ASSERT_TRUE(r2.has_value());
                expect_valid(m, *r2);
                ASSERT_EQ(n_faces(m, *r2), n_faces(m, tb.s));
                // (each end: the edge with the end face gone, the seam of the fillet and its two
                // contacts come; no edge cut)
                ASSERT_EQ(explore<EdgeId>(m, ShapeId{*r2}).size(), explore<EdgeId>(m, ShapeId{tb.s}).size() + 2);
                ASSERT_EQ(explore<VertexId>(m, ShapeId{*r2}).size(), explore<VertexId>(m, ShapeId{tb.s}).size());
                const T taken = volume(m, tb.s) - volume(m, *r2);
                MESSAGE(what << ": taken " << taken);
                if (!c.square)
                {
                    ASSERT_NEAR(taken, 2. * 2. * corner_area(0.15) * 2. * pi * 0.85, 1e-8);
                    ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, *r2).size(), 2u);
                }
            }
}

TEST(tests_brep_full_round, tube_seams_off_the_knots)
{
    // code review of PR 5: the round tube, its walls rational circles from angles whose joints do
    // not face each other (0 and 0.3, 1 and 2), or whose seams face each other across the tube
    // (0.3 and 0.3 + pi, the middle of the guide across the vertex of the other edge); either wall
    // as F1: built, valid, the torus kept (the seam of the other wall, a joint of its circle, where
    // the contact crosses it within the loop: a cut of its pcurve), Pappus within 1e-12
    const T taken0 = 2. * corner_area(0.15) * 2. * pi * 0.85;
    for (const auto &[a_out, a_in] : std::vector<std::pair<T, T>>{{0., 0.3}, {1., 2.}, {0.3, 0.3 + pi}})
        for (const bool outer : {true, false})
        {
            Model<T> m;
            const auto tb = round_tube(m, a_out, a_in);
            const auto r = outer ? fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight())
                                 : fillet_full_round(m, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer}, tight());
            const std::string what = "walls from " + std::to_string(a_out) + " and " + std::to_string(a_in) + (outer ? ", outer guide" : ", inner guide");
            INFO(what << ": " << (r ? std::string("built") : r.error().message));
            ASSERT_TRUE(r.has_value());
            expect_valid(m, *r);
            ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, *r).size(), 1u);
            const T taken = volume(m, tb.s) - volume(m, *r);
            MESSAGE(what << ": taken - Pappus " << taken - taken0);
            ASSERT_NEAR(taken, taken0, 1e-12);
        }
}

namespace
{
    /// The pcurve pc with its coordinates swapped (a B-spline, rational or not).
    std::shared_ptr<Curve<T, 2>> swapped(const std::shared_ptr<Curve<T, 2>> &pc)
    {
        if (const auto *b = dynamic_cast<const BSCurve<T, 2> *>(pc.get()))
        {
            auto p = b->poles();
            for (auto &x : p)
                std::swap(x[0], x[1]);
            return std::make_shared<BSCurve<T, 2>>(p, b->knotsFlats(), b->degree());
        }
        if (const auto *b = dynamic_cast<const BSCurveRational<T, 2> *>(pc.get()))
        {
            auto p = b->polesProjected();
            for (auto &x : p)
                std::swap(x[0], x[1]);
            return std::make_shared<BSCurveRational<T, 2>>(p, b->knotsFlats(), b->weights(), b->degree());
        }
        return nullptr;
    }
}

TEST(tests_brep_full_round, tube_seam_moved_in_v)
{
    // code review of PR 5: the inner wall of the round tube closing in v (its surface transposed,
    // its pcurves swapped), the seams a quarter of a turn apart: its seam moved in v; built,
    // valid, the volume of the wall closing in u (Pappus)
    Model<T> m;
    const auto tb = round_tube(m, 0., 0.5 * pi);
    {
        auto &f = m.face(tb.inner);
        const auto *bs = dynamic_cast<const BSSurfaceRational<T, 3> *>(f.surface.get());
        ASSERT_NE(bs, nullptr);
        const auto old = f.surface;
        f.surface = std::make_shared<BSSurfaceRational<T, 3>>(full_round_detail::transposed(*bs));
        // (its edges on curves on the old surface: on the new one, their 2D curves swapped)
        for (auto w : f.wires)
            for (const auto &ce : m.wire(w).coedges)
                if (const auto *cs = dynamic_cast<const CurveOnSurface<T, 3> *>(m.edge(ce.edge).curve.get()); cs && cs->p_basisSurface() == old)
                {
                    auto pc = swapped(cs->p_basisCurve());
                    ASSERT_TRUE(pc);
                    m.edge(ce.edge).curve = std::make_shared<CurveOnSurface<T, 3>>(pc, f.surface);
                }
        // (u and v swapped: the winding of its wires in its parameters and its normal turn over;
        // its wires reversed, its use in the shell too)
        for (auto w : f.wires)
        {
            auto &ces = m.wire(w).coedges;
            for (auto &ce : ces)
            {
                ce.pcurve = swapped(ce.pcurve);
                ASSERT_TRUE(ce.pcurve);
                ce.orient = ce.orient == Orientation::Forward ? Orientation::Reversed : Orientation::Forward;
            }
            std::ranges::reverse(ces);
        }
        for (auto &fu : m.shell(m.solid(tb.s).outer).faces)
            if (fu.face == tb.inner)
                fu.orient = fu.orient == Orientation::Forward ? Orientation::Reversed : Orientation::Forward;
    }
    expect_valid(m, tb.s);
    const auto b = m.face(tb.inner).surface->bounds();
    ASSERT_NEAR(b[3] - b[2], 2. * pi, 1e-12);
    for (const bool outer : {true, false})
    {
        Model<T> mc = m;
        const auto r = outer ? fillet_full_round(mc, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight())
                             : fillet_full_round(mc, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer}, tight());
        INFO(std::string(outer ? "outer guide: " : "inner guide: ") << (r ? std::string("built") : r.error().message));
        ASSERT_TRUE(r.has_value());
        expect_valid(mc, *r);
        ASSERT_EQ(n_faces(mc, *r), n_faces(mc, tb.s));
        const T taken = volume(mc, tb.s) - volume(mc, *r);
        MESSAGE("inner wall closing in v" << std::string(outer ? ", outer guide" : ", inner guide") << ": taken " << taken);
        ASSERT_NEAR(taken, 2. * corner_area(0.15) * 2. * pi * 0.85, 1e-8);
        // (the inner wall F2: its seam moved in v, a quarter of a turn on; F1, its seam kept)
        std::size_t moved = 0;
        for (auto f : explore<FaceId>(mc, ShapeId{*r}))
            if (const auto bf = mc.face(f).surface->bounds(); std::abs(bf[3] - bf[2] - 2. * pi) < 1e-9 && std::abs(bf[2] - b[2]) > 1e-6)
                ++moved;
        ASSERT_EQ(moved, outer ? 1u : 0u);
    }
}

TEST(tests_brep_full_round, tube_with_a_sharp_inner_wall)
{
    // code review of PR 5: the inner wall a square of sharp corners (its pcurve, the seam to move,
    // on an edge of the wall where its tangent turns), the seams aligned or apart: no ball rolls
    // round the corners of the wall (it would touch them at a point, not tangent to a face): refused
    // either way, the model unchanged
    for (const int si : {0, 1})
    {
        Model<T> m;
        auto loop = [&](std::shared_ptr<Curve<T, 3>> c) {
            const auto [a, b] = c->bounds();
            const auto v = unwrap(make_vertex(m, c->value(a)));
            return unwrap(make_wire(m, std::vector<EdgeId>{unwrap(make_edge(m, c, a, b, v, v))}));
        };
        const auto wo = loop(std::make_shared<BSCurveRational<T, 3>>(rounded_square(1., 0.4, 1)));
        // (the sharp square of half side 0.7: its sides joined, from the middle of the bottom side
        // or of the right one)
        const T h = 0.7;
        std::vector<point<T, 3>> q{{0., -h, 0.}, {h, -h, 0.}, {h, h, 0.}, {-h, h, 0.}, {-h, -h, 0.}, {0., -h, 0.}};
        if (si == 1)
            q = {{h, 0., 0.}, {h, h, 0.}, {-h, h, 0.}, {-h, -h, 0.}, {h, -h, 0.}, {h, 0., 0.}};
        auto sq = BSCurveRational<T, 3>(points_vector<T, 3>{q[0], q[1]}, std::vector<T>{0., 0., 1., 1.}, std::vector<T>{1., 1.}, 1);
        for (std::size_t i = 1; i + 1 < q.size(); ++i)
            sq = join(sq, BSCurveRational<T, 3>(points_vector<T, 3>{q[i], q[i + 1]}, std::vector<T>{0., 0., 1., 1.}, std::vector<T>{1., 1.}, 1));
        sq.reverse();
        const auto wi = loop(std::make_shared<BSCurveRational<T, 3>>(sq));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), wo, std::vector<WireId>{wi}));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        expect_valid(m, s);
        const auto top = face_near(m, s, {0., -0.85, 1.}), outer = face_near(m, s, {-1., 0.1, 0.5}), inner = face_near(m, s, {-0.7, 0.1, 0.5});
        ASSERT_TRUE(top.valid() && outer.valid() && inner.valid());
        const auto before = census(m);
        const auto r = fillet_full_round(m, s, std::vector<FaceId>{outer}, std::vector<FaceId>{top}, std::vector<FaceId>{inner}, tight());
        const std::string what = si == 0 ? "seams apart" : "seams aligned";
        INFO(what << ": " << (r ? std::string("built") : r.error().message));
        ASSERT_FALSE(r.has_value());
        MESSAGE("sharp inner wall, " << what << ": " << r.error().message);
        ASSERT_EQ(census(m), before);
    }
}

namespace
{
    /// A tube (radii 1 and 0.7, height 1) from z0, its walls cylinders from the angles a_out and a_in (edges on ellipses) or rational circles extruded (`bspline`).
    SolidId tube_band(Model<T> &m, T a_out, T a_in, bool bspline, T z0)
    {
        auto loop = [&](T R, T a0, bool reversed) {
            if (!bspline)
            {
                const ax2<T, 3> ax{{{0., 0., z0}, {0., 0., reversed ? -1. : 1.}, {std::cos(a0), std::sin(a0), 0.}}};
                return unwrap(make_wire(m, std::vector<EdgeId>{unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(R, R, ax)))}));
            }
            auto c = std::make_shared<BSCurveRational<T, 3>>(build_circle_arc<T>(R, a0, a0 + 2. * pi, ax2<T, 3>{{{0., 0., z0}, Z, X}}));
            if (reversed)
                c->reverse();
            const auto [u1, u2] = c->bounds();
            const auto v = unwrap(make_vertex(m, c->value(u1)));
            return unwrap(make_wire(m, std::vector<EdgeId>{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c}, u1, u2, v, v))}));
        };
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z0}, Z, X}}, std::array<T, 4>{-2., 2., -2., 2.}), loop(1., a_out, false),
                                        std::vector<WireId>{loop(0.7, a_in, true)}));
        return solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
    }
}

TEST(tests_brep_full_round, tube_in_two_bands)
{
    // code review of PR 5 (de8ebcc): a tube in two bands one on the other (fused), its outer wall
    // from pi/2 in both, the inner wall of the upper band from 0: rounding the top with the inner
    // wall as F1 moves the seam of the outer one, whose other closed edge, between the bands, ends
    // the seam of the lower band. That edge is split at the new seam (its vertex kept for the
    // lower band), not restarted. The lower band cylindrical or a B-spline, both orders of the
    // fuse; then the bottom rounded too. Valid, Pappus. The outer wall first moves the seam of the
    // inner wall of the upper band, whose edge between the bands the fuse cut in two (the
    // vertices of both bands): refused, not a band (§ 4 of the note), the model unchanged
    const T taken0 = 2. * corner_area(0.15) * 2. * pi * 0.85;
    for (const bool lower_bspline : {false, true})
        for (const bool fuse_order : {false, true})
            for (const bool inner_first : {true, false})
            {
                Model<T> m;
                const auto a = tube_band(m, 0.5 * pi, 0.5 * pi, lower_bspline, 0.), b = tube_band(m, 0.5 * pi, 0., true, 1.);
                const auto fu = unwrap(fuse_order ? fuse(m, ShapeId{b}, ShapeId{a}) : fuse(m, ShapeId{a}, ShapeId{b}));
                ASSERT_EQ(fu.solids.size(), 1u);
                const SolidId s = fu.solids.front();
                expect_valid(m, s);
                auto walls = [&](SolidId x, bool upper) {
                    std::array<FaceId, 3> r{}; // (the end face, the inner wall, the outer wall)
                    for (auto g : explore<FaceId>(m, ShapeId{x}))
                    {
                        const auto &srf = *m.face(g).surface;
                        if (dynamic_cast<const ToroidalSurface<T> *>(&srf))
                            continue;
                        const auto bx = classify_detail::face_uv_box(m, g);
                        const auto p = srf.value((bx[0] + bx[1]) / 2., (bx[2] + bx[3]) / 2.);
                        if (dynamic_cast<const Plane<T> *>(&srf))
                        {
                            if (upper ? p[2] > 1.5 : p[2] < 0.5)
                                r[0] = g;
                        }
                        else if (upper ? p[2] > 1. : p[2] < 1.)
                            r[std::hypot(p[0], p[1]) < 0.85 ? 1 : 2] = g;
                    }
                    return r;
                };
                const std::string what = std::string(lower_bspline ? "two B-spline bands" : "a cylindrical band under a B-spline one") + (fuse_order ? ", fused b, a" : ", fused a, b") +
                                         (inner_first ? ", inner wall first" : ", outer wall first");
                const auto [top, in1, out1] = walls(s, true);
                ASSERT_TRUE(top.valid() && in1.valid() && out1.valid());
                if (!inner_first)
                {
                    const auto before = census(m);
                    const auto r0 = fillet_full_round(m, s, std::vector<FaceId>{out1}, std::vector<FaceId>{top}, std::vector<FaceId>{in1}, tight());
                    expect_refused(r0, BuildErrc::NonGeneric,
                                   "is not a band between its edge with the middle face and one other closed edge (not handled): give this side first (the seam of the other is then "
                                   "the one moved), or align the seams of the sides");
                    // (the side named the one given second, in1: given first, it builds below; code review of a8861f9)
                    ASSERT_TRUE(std::ranges::contains(r0.error().shapes, ShapeId{in1}));
                    ASSERT_EQ(census(m), before);
                    continue;
                }
                const auto r1 = inner_first ? fillet_full_round(m, s, std::vector<FaceId>{in1}, std::vector<FaceId>{top}, std::vector<FaceId>{out1}, tight())
                                            : fillet_full_round(m, s, std::vector<FaceId>{out1}, std::vector<FaceId>{top}, std::vector<FaceId>{in1}, tight());
                INFO(what << ", top: " << (r1 ? std::string("built") : r1.error().message));
                ASSERT_TRUE(r1.has_value());
                expect_valid(m, *r1);
                ASSERT_NEAR(volume(m, s) - volume(m, *r1), taken0, lower_bspline ? 1e-8 : 1e-7);
                const auto [bot, in2, out2] = walls(*r1, false);
                ASSERT_TRUE(bot.valid() && in2.valid() && out2.valid());
                const auto r2 = inner_first ? fillet_full_round(m, *r1, std::vector<FaceId>{in2}, std::vector<FaceId>{bot}, std::vector<FaceId>{out2}, tight())
                                            : fillet_full_round(m, *r1, std::vector<FaceId>{out2}, std::vector<FaceId>{bot}, std::vector<FaceId>{in2}, tight());
                INFO(what << ", bottom: " << (r2 ? std::string("built") : r2.error().message));
                ASSERT_TRUE(r2.has_value());
                expect_valid(m, *r2);
                const T taken = volume(m, s) - volume(m, *r2);
                MESSAGE(what << ": both ends, taken - 2 Pappus " << taken - 2. * taken0);
                ASSERT_NEAR(taken, 2. * taken0, lower_bspline ? 1e-8 : 1e-7);
            }
}

TEST(tests_brep_full_round, tube_in_two_bands_neither_a_band)
{
    // code review of a8861f9: the tube in two bands, the outer wall of the lower band from pi
    // and of the upper one from pi / 2, both inner walls as in `tube_in_two_bands`: the edges of
    // both walls of the upper band between the bands cut by the fuse, neither side a band.
    // Refused in both orders, the message advising only to align the seams (not to give the
    // other side first, refused the same), the side given second named, the model unchanged
    for (const bool inner_first : {true, false})
    {
        Model<T> m;
        const auto a = tube_band(m, pi, 0.5 * pi, true, 0.), b = tube_band(m, 0.5 * pi, 0., true, 1.);
        const auto fu = unwrap(fuse(m, ShapeId{a}, ShapeId{b}));
        ASSERT_EQ(fu.solids.size(), 1u);
        const SolidId s = fu.solids.front();
        expect_valid(m, s);
        const auto in1 = face_near(m, s, {-0.7 * std::cos(0.1), 0.7 * std::sin(0.1), 1.5}), top = face_near(m, s, {0., -0.85, 2.}),
                   out1 = face_near(m, s, {-std::cos(0.1), std::sin(0.1), 1.5});
        ASSERT_TRUE(top.valid() && in1.valid() && out1.valid());
        const auto before = census(m);
        const auto r = inner_first ? fillet_full_round(m, s, std::vector<FaceId>{in1}, std::vector<FaceId>{top}, std::vector<FaceId>{out1}, tight())
                                   : fillet_full_round(m, s, std::vector<FaceId>{out1}, std::vector<FaceId>{top}, std::vector<FaceId>{in1}, tight());
        INFO((inner_first ? "inner wall first: " : "outer wall first: ") << (r ? std::string("built") : r.error().message));
        expect_refused(r, BuildErrc::NonGeneric, "is not a band between its edge with the middle face and one other closed edge (not handled): align the seams of the sides");
        ASSERT_EQ(r.error().message.find("first"), std::string::npos);
        ASSERT_TRUE(std::ranges::contains(r.error().shapes, ShapeId{inner_first ? out1 : in1}));
        ASSERT_EQ(census(m), before);
    }
}

TEST(tests_brep_full_round, tube_seam_near_a_knot)
{
    // code review of PR 5 (de8ebcc): the inner wall from pi/2 + delta, its joints a quarter of a
    // turn on: the seam to move falls delta away from a joint of the inner wall. Within 1e-8 of a
    // period (and tol / 2 in space) it is put on the joint, not leaving a span of delta at the
    // end of the moved surface (refused from 1e-13 to 5e-9 before). Both orders: built, valid,
    // the edges and vertices of aligned seams, Pappus
    const T taken0 = 2. * corner_area(0.15) * 2. * pi * 0.85;
    for (const T delta : {1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 2e-9, 5e-9, 1e-8, 1e-6, -1e-13, -1e-11, -2e-9, -1e-6})
        for (const bool outer : {true, false})
        {
            Model<T> m;
            const auto tb = round_tube(m, 0., 0.5 * pi + delta);
            const auto r = outer ? fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner}, tight())
                                 : fillet_full_round(m, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer}, tight());
            std::ostringstream what;
            what << "delta " << delta << (outer ? ", outer guide" : ", inner guide");
            INFO(what.str() << ": " << (r ? std::string("built") : r.error().message));
            ASSERT_TRUE(r.has_value());
            expect_valid(m, *r);
            ASSERT_EQ(explore<EdgeId>(m, ShapeId{*r}).size(), 7u);
            ASSERT_EQ(explore<VertexId>(m, ShapeId{*r}).size(), 4u);
            ASSERT_GT(shortest_edge(m, *r), 0.1);
            const T taken = volume(m, tb.s) - volume(m, *r);
            MESSAGE(what.str() << ": taken - Pappus " << taken - taken0 << ", tori " << faces_on<ToroidalSurface<T>>(m, *r).size());
            ASSERT_NEAR(taken, taken0, 1e-8);
        }
}

TEST(tests_brep_full_round, tube_seam_near_a_knot_at_large_scale)
{
    // code review of a8861f9: the tube of `tube_seam_near_a_knot` 1000 times larger (a tube of
    // 1 m in mm), at the default tol (1e-6): the contact crossing the seam of a wall 2e-9 or 5e-9
    // rad past its box (2e-6 or 5e-6 in space, beyond tol, within 1e-9 of a period) is on the
    // face across its seam, brought in (refused "a contact runs off its face" at a8861f9). Both
    // orders: built, valid, the edges and vertices of aligned seams, Pappus
    const T S = 1000., taken0 = 2. * corner_area(0.15) * 2. * pi * 0.85 * S * S * S;
    for (const T delta : {2e-9, 5e-9})
        for (const bool outer : {true, false})
        {
            Model<T> m;
            const auto tb = round_tube(m, 0., 0.5 * pi + delta, S);
            ASSERT_TRUE(tb.inner.valid() && tb.top.valid() && tb.outer.valid());
            const auto r = outer ? fillet_full_round(m, tb.s, std::vector<FaceId>{tb.outer}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.inner})
                                 : fillet_full_round(m, tb.s, std::vector<FaceId>{tb.inner}, std::vector<FaceId>{tb.top}, std::vector<FaceId>{tb.outer});
            std::ostringstream what;
            what << "S " << S << ", delta " << delta << (outer ? ", outer guide" : ", inner guide");
            INFO(what.str() << ": " << (r ? std::string("built") : r.error().message));
            ASSERT_TRUE(r.has_value());
            expect_valid(m, *r);
            ASSERT_EQ(explore<EdgeId>(m, ShapeId{*r}).size(), 7u);
            ASSERT_EQ(explore<VertexId>(m, ShapeId{*r}).size(), 4u);
            ASSERT_GT(shortest_edge(m, *r), 0.1 * S);
            const T taken = volume(m, tb.s) - volume(m, *r);
            MESSAGE(what.str() << ": (taken - Pappus) / Pappus " << (taken - taken0) / taken0);
            ASSERT_NEAR(taken / taken0, 1., 1e-10);
        }
}

TEST(tests_brep_full_round, into_face_on_a_partial_face_of_large_radius)
{
    // code review of PR 5 (a93783a): `into_face` brings a parameter a little past the box of a
    // face onto it only within tol in space: on a partial cylinder of radius R (an arc of length
    // 1 extruded), a point past its box by `over` radians stays out beyond tol (R = 1000 and
    // 10 000: 5e-6 and 5e-5 in space), comes on within it (5e-10)
    const T tol = 1e-6;
    struct Case
    {
        T R, over;
        bool on;
    };
    for (const auto &c : std::vector<Case>{{1., 5e-10, true}, {1000., 5e-13, true}, {1000., 5e-9, false}, {10000., 5e-9, false}})
    {
        Model<T> m;
        const T a = 1. / c.R;
        auto arc = std::make_shared<EllipseCurve<T>>(c.R, c.R, ax2<T, 3>{{{0., 0., 0.}, Z, X}}, 0., a);
        const auto p0 = arc->value(0.), p1 = arc->value(a);
        const auto v0 = unwrap(make_vertex(m, p0)), v1 = unwrap(make_vertex(m, p1));
        const auto e0 = unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{arc}, 0., a, v0, v1));
        const auto e1 = unwrap(make_edge(m, p1, point<T, 3>{0., 0., 0.})), e2 = unwrap(make_edge(m, point<T, 3>{0., 0., 0.}, p0));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-2. * c.R, 2. * c.R, -2. * c.R, 2. * c.R}),
                                        unwrap(make_wire(m, std::vector<EdgeId>{e0, e1, e2}))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        const auto walls = faces_on<CylindricalSurface<T>>(m, s);
        ASSERT_EQ(walls.size(), 1u);
        const auto g = walls.front();
        const auto &srf = *m.face(g).surface;
        const auto fbox = classify_detail::face_uv_box(m, g);
        const auto per = fillet_detail::periods_of(srf, tol);
        const point<T, 2> uv{fbox[1] + c.over, (fbox[2] + fbox[3]) / 2.};
        INFO("R " << c.R << ", " << c.over << " rad past the box (" << c.over * c.R << " in space)");
        ASSERT_EQ(classify(m, g, uv, tol), Location::Out);
        ASSERT_EQ(classify(m, g, fillet_detail::into_face(per, fbox, uv, &srf, tol), tol) == Location::Out, !c.on);
    }
    // a full cylinder (a disk of radius R extruded, its box the period): a point past either end
    // of its box by `over` radians, beyond tol in space (2e-6 to 5e-5) but within 1e-9 of a
    // period, is on the face across its seam, brought in, with or without the surface (code
    // review of a8861f9: out at a8861f9 from R = 1000)
    for (const auto &c : std::vector<std::array<T, 2>>{{1000., 2e-9}, {1000., 5e-9}, {10000., 5e-9}})
    {
        Model<T> m;
        const T R = c[0], over = c[1];
        const auto w = unwrap(make_wire(m, std::vector<EdgeId>{unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(R, R, ax2<T, 3>{{{0., 0., 0.}, Z, X}})))}));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-2. * R, 2. * R, -2. * R, 2. * R}), w));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        const auto walls = faces_on<CylindricalSurface<T>>(m, s);
        ASSERT_EQ(walls.size(), 1u);
        const auto g = walls.front();
        const auto &srf = *m.face(g).surface;
        const auto fbox = classify_detail::face_uv_box(m, g);
        const auto per = fillet_detail::periods_of(srf, tol);
        ASSERT_NEAR(fbox[1] - fbox[0], per[0], 1e-12);
        for (const T at : {fbox[0] - over, fbox[1] + over})
        {
            const point<T, 2> uv{at, (fbox[2] + fbox[3]) / 2.};
            INFO("full cylinder, R " << R << ", " << over << " rad past the " << std::string(at < fbox[0] ? "start" : "end") << " of its box (" << over * R << " in space)");
            ASSERT_EQ(classify(m, g, uv, tol), Location::Out);
            ASSERT_NE(classify(m, g, fillet_detail::into_face(per, fbox, uv, &srf, tol), tol), Location::Out);
            ASSERT_NE(classify(m, g, fillet_detail::into_face(per, fbox, uv), tol), Location::Out);
        }
    }
    // a full torus (a disk of radius r = 1000 revolved, 3000 from the axis): the same in u and in
    // v (its box the period in both)
    {
        Model<T> m;
        const T r = 1000., over = 2e-9;
        const ax2<T, 3> pl{{{3. * r, 0., 0.}, {0., -1., 0.}, X}};
        const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(r, r, pl)));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(pl, std::array<T, 4>{-2. * r, 2. * r, -2. * r, 2. * r}), unwrap(make_wire(m, std::vector<EdgeId>{e}))));
        const auto sh = unwrap(make_revolution(m, ShapeId{f}, ax1<T, 3>{point<T, 3>{0., 0., 0.}, Z}, 2. * pi)).shape;
        std::size_t n = 0;
        for (auto g : explore<FaceId>(m, sh))
        {
            const auto &srf = *m.face(g).surface;
            if (dynamic_cast<const Plane<T> *>(&srf))
                continue;
            ++n;
            const auto fbox = classify_detail::face_uv_box(m, g);
            const auto per = fillet_detail::periods_of(srf, tol);
            for (std::size_t k = 0; k < 2; ++k)
            {
                ASSERT_GT(per[k], 0.);
                ASSERT_NEAR(fbox[2 * k + 1] - fbox[2 * k], per[k], 1e-12);
                for (const T at : {fbox[2 * k] - over, fbox[2 * k + 1] + over})
                {
                    point<T, 2> uv{(fbox[0] + fbox[1]) / 2., (fbox[2] + fbox[3]) / 2.};
                    uv[k] = at;
                    INFO("full torus, " << (k == 0 ? "u" : "v") << ", " << over << " past the " << std::string(at < fbox[2 * k] ? "start" : "end") << " of its box");
                    ASSERT_EQ(classify(m, g, uv, tol), Location::Out);
                    ASSERT_NE(classify(m, g, fillet_detail::into_face(per, fbox, uv, &srf, tol), tol), Location::Out);
                    ASSERT_NE(classify(m, g, fillet_detail::into_face(per, fbox, uv), tol), Location::Out);
                }
            }
        }
        ASSERT_EQ(n, 1u);
    }
    // a cylinder all but a slit of `gap` radians (an arc of 2 pi - gap closed by its chord,
    // extruded): a slit narrower than 1e-9 of a period but wider than tol in space (3e-6 to
    // 3e-5) is a partial face, the point in the middle of the slit out (code review of aa0bc79:
    // in at aa0bc79; a slit within tol has no chord, its vertices confused)
    for (const auto &c : std::vector<std::array<T, 2>>{{1000., 3e-9}, {1000., 6e-9}, {10000., 3e-9}})
    {
        const T R = c[0], gap = c[1];
        Model<T> m;
        const ax2<T, 3> ax{{{0., 0., 0.}, Z, X}};
        const T a = 2. * pi - gap;
        auto arc = std::make_shared<EllipseCurve<T>>(R, R, ax, 0., a);
        const auto v0 = unwrap(make_vertex(m, arc->value(0.))), v1 = unwrap(make_vertex(m, arc->value(a)));
        const std::vector<EdgeId> edges{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{arc}, 0., a, v0, v1)), unwrap(make_edge(m, v1, v0))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2. * R, 2. * R, -2. * R, 2. * R}), unwrap(make_wire(m, edges))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        const auto walls = faces_on<CylindricalSurface<T>>(m, s);
        ASSERT_EQ(walls.size(), 1u);
        const auto g = walls.front();
        const auto &srf = *m.face(g).surface;
        const auto fbox = classify_detail::face_uv_box(m, g);
        const auto per = fillet_detail::periods_of(srf, tol);
        const T slit = per[0] - (fbox[1] - fbox[0]);
        ASSERT_NEAR(slit, gap, 1e-12);
        const point<T, 2> uv{fbox[0] - slit / 2., (fbox[2] + fbox[3]) / 2.};
        INFO("R " << R << ", a slit of " << gap << " rad (" << gap * R << " in space), the point in its middle");
        ASSERT_EQ(classify(m, g, uv, tol), Location::Out);
        ASSERT_EQ(classify(m, g, fillet_detail::into_face(per, fbox, uv, &srf, tol), tol), Location::Out);
    }
}

TEST(tests_brep_full_round, fillet_off_a_partial_face_of_large_radius)
{
    // code review of a8861f9: the effect of the limit in space of `into_face` on the whole path.
    // A block whose top is a partial cylinder of radius R = 1000 (its axis along z, 1000 below),
    // the edge between it and the right side rounded (r = 0.1, default tol): the contact on the
    // top a closed form (the ball 0.1 from the side, R - 0.1 from the axis). The top ending
    // `over` before that contact (3e-6 and 5e-6 in space: beyond tol, within 1e-9 of a period):
    // the contact off its face, refused "a contact runs off its face" (with the rule of a93783a,
    // brought onto the face, not refused so), the model unchanged
    const T R = 1000., r = 0.1;
    for (const T over : {3e-6, 5e-6})
    {
        Model<T> m;
        const T a0 = 0.5 * pi - 0.05 / R, x0 = R * std::cos(a0), xc = x0 - r;
        const T ac = std::acos(xc / (R - r)), a1 = ac - over / R;
        const ax2<T, 3> ax{{{0., -R, 0.}, Z, X}};
        auto arc = std::make_shared<EllipseCurve<T>>(R, R, ax, a0, a1);
        const auto p0 = arc->value(a0), p1 = arc->value(a1);
        const point<T, 3> q1{p1[0], -1., 0.}, q0{p0[0], -1., 0.};
        const auto v0 = unwrap(make_vertex(m, p0)), v1 = unwrap(make_vertex(m, p1)), w1 = unwrap(make_vertex(m, q1)), w0 = unwrap(make_vertex(m, q0));
        const std::vector<EdgeId> edges{unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{arc}, a0, a1, v0, v1)), unwrap(make_edge(m, v1, w1)), unwrap(make_edge(m, w1, w0)),
                                        unwrap(make_edge(m, w0, v0))};
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-2., 2., -2., 2.}), unwrap(make_wire(m, edges))));
        const auto s = solid_of(m, make_prism(m, f, point<T, 3>{0., 0., 1.}));
        expect_valid(m, s);
        std::optional<EdgeId> e;
        for (auto x : explore<EdgeId>(m, ShapeId{s}))
            if (const auto &ed = m.edge(x); ed.curve && norm(ed.curve->value(0.5 * (ed.u1 + ed.u2)) - point<T, 3>{p0[0], p0[1], 0.5}) < 1e-9)
                e = x;
        ASSERT_TRUE(e.has_value());
        const auto before = census(m);
        INFO("the top ending " << over << " before the contact");
        expect_refused(fillet(m, s, std::vector<EdgeId>{*e}, r), BuildErrc::NonGeneric, "a contact runs off its face");
        ASSERT_EQ(census(m), before);
    }
}


// ---- rounded ends (stage 8, PR 6, docs/sources/design/brep8_pr06_rounded_end.md): an end face
// tangent to both sides, the full round closed by the sphere of its last ball

namespace
{
    /// A line between two points as an edge.
    EdgeId line(Model<T> &m, const point<T, 3> &a, const point<T, 3> &b)
    {
        return unwrap(make_edge(m, a, b));
    }

    /// The arc of radius r round c (axis z) from the angle a1 to a2 as an edge.
    EdgeId arc_edge(Model<T> &m, T r, const point<T, 3> &c, T a1, T a2)
    {
        return unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{c, Z, X}}, a1, a2)}));
    }

    /// The prism along z from z0 by dz on the planar face bounded by the edges e (at z0).
    SolidId prism_z(Model<T> &m, const std::vector<EdgeId> &e, T z0, T dz)
    {
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z0}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        return solid_of(m, make_prism(m, f, point<T, 3>{0., 0., dz}));
    }

    /// The stadium of half width r at z0: flanks y = -+r from x = 0 to L, half circles round x = 0 and x = L (`round_left`, `round_right`; a flat end otherwise).
    std::vector<EdgeId> stadium(Model<T> &m, T L, T r, T z0, bool round_left = true, bool round_right = true)
    {
        std::vector<EdgeId> e{line(m, {0., -r, z0}, {L, -r, z0})};
        e.push_back(round_right ? arc_edge(m, r, {L, 0., z0}, -pi / 2., pi / 2.) : line(m, {L, -r, z0}, {L, r, z0}));
        e.push_back(line(m, {L, r, z0}, {0., r, z0}));
        e.push_back(round_left ? arc_edge(m, r, {0., 0., z0}, pi / 2., 3. * pi / 2.) : line(m, {0., r, z0}, {0., -r, z0}));
        return e;
    }

    /// The face of s whose vertices all satisfy keep.
    template <typename Keep>
    FaceId face_where(const Model<T> &m, SolidId s, Keep &&keep)
    {
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            if (std::ranges::all_of(explore<VertexId>(m, ShapeId{f}), [&](VertexId v) { return keep(m.vertex(v).pnt); }))
                return f;
        return FaceId{};
    }

    /// The flanks and the top of a rib of half width r whose top is at z = zt: {flank y = -r, top, flank y = r}.
    std::array<FaceId, 3> rib_faces(const Model<T> &m, SolidId s, T r, T zt)
    {
        return {face_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] + r) < 1e-12; }), face_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[2] - zt) < 1e-12; }),
                face_where(m, s, [&](const point<T, 3> &p) { return std::abs(p[1] - r) < 1e-12; })};
    }

    BuildResult<SolidId> full_round_of(Model<T> &m, SolidId s, const std::array<FaceId, 3> &f, const FilletOptions<T> &o = {})
    {
        return fillet_full_round(m, s, std::vector<FaceId>{f[0]}, std::vector<FaceId>{f[1]}, std::vector<FaceId>{f[2]}, o);
    }
}

TEST(tests_brep_full_round, rounded_end_stadium_rib)
{
    // a stadium rib alone: L = 2 between the centres of its ends, w = 0.5, h = 1; both ends
    // rounded: the half cylinder and a quarter of a sphere at each end, exact; each end face cut
    // along the circle at the height of the centre (z = h - r), its edges with the flanks there.
    // Volumes against closed forms (`signed_volume` of the rib given is 5.6e-9 off its closed
    // form: its half cylinders, not the fillet)
    const T L = 2., r = 0.25, h = 1.;
    Model<T> m;
    const auto s = prism_z(m, stadium(m, L, r, 0.), 0., h);
    const auto f = rib_faces(m, s, r, h);
    const auto t0 = std::chrono::steady_clock::now();
    const auto rs = unwrap(full_round_of(m, s, f, tight()));
    MESSAGE("stadium rib: " << ms(t0) << " ms");
    expect_valid(m, rs);
    ASSERT_EQ(n_faces(m, rs), n_faces(m, s) + 2);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
    ASSERT_EQ(faces_on<CylindricalSurface<T>>(m, rs).size(), 3u);
    const T closed = (2. * L * r + pi * r * r) * h - (2. * r * r * (1. - pi / 4.) * L + pi * r * r * r / 3.);
    MESSAGE(std::setprecision(17) << "stadium rib: volume " << volume(m, rs) << ", closed form " << closed);
    ASSERT_NEAR(volume(m, rs), closed, 1e-9);
    // the end faces cut at the height of the centres: no vertex of theirs above it
    for (auto v : explore<VertexId>(m, ShapeId{rs}))
        if (const auto &p = m.vertex(v).pnt; p[2] > 1e-9)
            ASSERT_NEAR(p[2], h - r, 1e-9);
    // the geometry alone: the two caps, their balls on the axes of the end faces, of radius r
    const auto g = unwrap(full_round_geometry(m, s, f[0], f[1], f[2], tight()));
    ASSERT_EQ(g.caps.size(), 2u);
    for (const auto &c : g.caps)
    {
        const auto centre = g.spine->value(c.t);
        ASSERT_NEAR(std::abs(centre[0] - L / 2.), L / 2., 1e-12);
        ASSERT_NEAR(centre[1], 0., 1e-12);
        ASSERT_NEAR(centre[2], h - r, 1e-12);
        ASSERT_NEAR(c.sphere->radius(), r, 1e-12);
        const auto [u1, u2] = c.arc->bounds();
        ASSERT_NEAR(norm(c.arc->value(0.5 * (u1 + u2)) - centre), r, 1e-12);
        ASSERT_TRUE(c.face.valid());
    }
}

TEST(tests_brep_full_round, rounded_end_on_a_plate)
{
    // the scenario of the note (§ 2): a stadium rib on a plate 4 x 2 x 0.5 (L = 2, w = 0.5, h = 1),
    // its top replaced by the full round: 13 faces (11 before), the fillet and both end faces on
    // cylinders, two spheres; the volume 5.196349540849362 - (2 r^2 (1 - pi/4) L + pi r^3 / 3).
    // `signed_volume` is 1.4e-9 off the closed form on the solid given and 7e-9 on the result (the
    // top of the plate, its hole made by the boolean: not the fillet); read by OCCT, the result is
    // within 1.2e-10 of it at tol = 1e-7, 2e-9 at the default tol (`tests_brep2_occt`,
    // `full_round_rounded_ends`)
    const T L = 2., r = 0.25, h = 1., z0 = 0.5;
    Model<T> m;
    const auto plate = prism_z(m, {line(m, {-1., -1., 0.}, {3., -1., 0.}), line(m, {3., -1., 0.}, {3., 1., 0.}), line(m, {3., 1., 0.}, {-1., 1., 0.}), line(m, {-1., 1., 0.}, {-1., -1., 0.})},
                               0., z0);
    const auto rib = prism_z(m, stadium(m, L, r, z0), z0, h);
    const auto s = unwrap(fuse(m, ShapeId{plate}, ShapeId{rib})).solids.front();
    ASSERT_EQ(n_faces(m, s), 11u);
    const auto f = rib_faces(m, s, r, z0 + h);
    for (const auto x : {FilletOptions<T>{}, tight()})
    {
        const auto rs = unwrap(full_round_of(m, s, f, x));
        expect_valid(m, rs);
        ASSERT_EQ(n_faces(m, rs), 13u);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
        ASSERT_EQ(faces_on<CylindricalSurface<T>>(m, rs).size(), 3u);
        const T closed = 5.196349540849362 - (2. * r * r * (1. - pi / 4.) * L + pi * r * r * r / 3.);
        MESSAGE(std::setprecision(17) << "stadium rib on a plate, tol " << x.tol << ": volume " << volume(m, rs) << ", closed form " << closed);
        ASSERT_NEAR(closed, 5.126336619961277, 1e-15);
        // (5e-8: `signed_volume` is not exact on the top of the plate, its hole made by the boolean
        // (7e-9 off here, about 5 times as much allowed for other platforms); the 1e-9 of the
        // fillet is checked through OCCT)
        ASSERT_NEAR(volume(m, rs), closed, 5e-8);
    }
}

TEST(tests_brep_full_round, rounded_end_on_one_end)
{
    // a rib rounded at one end, flat at the other (a free end there): one sphere
    const T L = 2., r = 0.25, h = 1.;
    Model<T> m;
    const auto s = prism_z(m, stadium(m, L, r, 0., false, true), 0., h);
    const auto rs = unwrap(full_round_of(m, s, rib_faces(m, s, r, h), tight()));
    expect_valid(m, rs);
    ASSERT_EQ(n_faces(m, rs), n_faces(m, s) + 1);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 1u);
    const T closed = (2. * L * r + pi * r * r / 2.) * h - (2. * r * r * (1. - pi / 4.) * L + pi * r * r * r / 6.);
    ASSERT_NEAR(volume(m, rs), closed, 1e-9);
}

TEST(tests_brep_full_round, rounded_end_keyway)
{
    // the scenario of the note (§ 2, variant C): a block 4 x 2 x 1, a stadium slot (L = 2, w = 0.5,
    // 0.4 deep) its bottom rounded (concave: material added, the same closed forms): 13 faces,
    // the volume 7.59147310454834. `signed_volume` is 1.06e-8 off the closed form on the block
    // given (its top, its hole made by the boolean), 1.4e-8 on the result; read by OCCT, the result
    // is within 8e-11 of it at tol = 1e-7 (`tests_brep2_occt`, `full_round_rounded_ends`)
    const T L = 2., r = 0.25, zf = 0.6;
    Model<T> m;
    const auto block = prism_z(m, {line(m, {-1., -1., 0.}, {3., -1., 0.}), line(m, {3., -1., 0.}, {3., 1., 0.}), line(m, {3., 1., 0.}, {-1., 1., 0.}), line(m, {-1., 1., 0.}, {-1., -1., 0.})},
                               0., 1.);
    const auto slot = prism_z(m, stadium(m, L, r, zf), zf, 1.);
    const auto s = unwrap(cut(m, ShapeId{block}, ShapeId{slot})).solids.front();
    ASSERT_EQ(n_faces(m, s), 11u);
    const auto f = rib_faces(m, s, r, zf);
    for (const auto &g : f)
        ASSERT_TRUE(g.valid());
    const auto rs = unwrap(full_round_of(m, s, f, tight()));
    expect_valid(m, rs);
    ASSERT_EQ(n_faces(m, rs), 13u);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
    const T closed = 8. - (2. * L * r + pi * r * r) * (1. - zf) + (2. * r * r * (1. - pi / 4.) * L + pi * r * r * r / 3.);
    MESSAGE(std::setprecision(17) << "keyway: volume " << volume(m, rs) << ", closed form " << closed);
    ASSERT_NEAR(closed, 7.59147310454834, 1e-13);
    // (1e-7: `signed_volume` 1.4e-8 off here, 1.06e-8 on the block given, its top made by the
    // boolean; about 5 times as much allowed for other platforms; the 1e-9 of the fillet is
    // checked through OCCT)
    ASSERT_NEAR(volume(m, rs), closed, 1e-7);
}

namespace
{
    /// The planar face bounded by the polygon p (counter-clockwise about its normal).
    FaceId polygon(Model<T> &m, const std::vector<point<T, 3>> &p)
    {
        std::vector<EdgeId> e;
        for (std::size_t k = 0; k < p.size(); ++k)
            e.push_back(line(m, p[k], p[(k + 1) % p.size()]));
        const auto n = cross(p[1] - p[0], p[2] - p[0]), x = p[1] - p[0];
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0], n / norm(n), x / norm(x)}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
    }

    /// The faces given sewn into a solid.
    SolidId sewn_solid(Model<T> &m, const std::vector<FaceId> &faces, T tol = 1e-9)
    {
        SewOptions<T> so;
        so.tol = tol;
        const auto sewn = unwrap(sew(m, faces, so));
        return unwrap(make_solid(m, sewn.shells.front()));
    }

    /// A stadium rib of draft a (its flanks and its half cones nearer at the top), half width yt at its top z = h, the
    /// centres of its ends at x = 0 and x = L; `cone`: the surface of an end (round x = L when `right`), its half
    /// widths yb at z = 0 and yt at z = h.
    SolidId drafted_stadium(Model<T> &m, T L, T yt, T h, T a, const std::function<std::shared_ptr<Surface<T, 3>>(bool right, T yb)> &cone = {})
    {
        const T yb = yt + h * std::tan(a);
        auto end = [&](bool right) -> std::shared_ptr<Surface<T, 3>> {
            if (cone)
                return cone(right, yb);
            return std::make_shared<ConicalSurface<T>>(yb, -a, ax2<T, 3>{{{right ? L : 0., 0., 0.}, Z, right ? X : T(-1) * X}}, std::array<T, 4>{-pi / 2., pi / 2., 0., h});
        };
        auto flat = [&](T y, T z) {
            const auto e = stadium(m, L, y, z);
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        };
        const std::vector<FaceId> faces{polygon(m, {{0., -yb, 0.}, {L, -yb, 0.}, {L, -yt, h}, {0., -yt, h}}), polygon(m, {{L, yb, 0.}, {0., yb, 0.}, {0., yt, h}, {L, yt, h}}),
                                        unwrap(make_face(m, end(true))), unwrap(make_face(m, end(false))), flat(yt, h), flat(yb, 0.)};
        return sewn_solid(m, faces);
    }
}

TEST(tests_brep_full_round, rounded_end_drafted)
{
    // a stadium rib with a draft of 8 degrees, its ends half cones (the same draft): the cylinder
    // of radius (w / 2) cos a / (1 - sin a) and two pieces of its sphere between a great circle and
    // the small circle where the ball touches the cone, r sin a above its centre; the volume taken
    // off L 2 r^2 (tan b - b) + 2 pi r^3 (1 - sin a)^2 / (6 (1 + sin a)), b = pi / 4 - a / 2
    const T L = 2., yt = 0.25, h = 1., a = 8. * pi / 180.;
    Model<T> m;
    const auto s = drafted_stadium(m, L, yt, h, a);
    expect_valid(m, s);
    const T yb = yt + h * std::tan(a);
    const T given = (yb + yt) * h * L + pi * h * (yb * yb + yb * yt + yt * yt) / 3.;
    MESSAGE(std::setprecision(17) << "drafted stadium: volume " << volume(m, s) << ", closed form " << given);
    const auto f = std::array<FaceId, 3>{face_near(m, s, {1., -(yt + yb) / 2., h / 2.}), face_near(m, s, {1., 0., h}), face_near(m, s, {1., (yt + yb) / 2., h / 2.})};
    const auto res = full_round_of(m, s, f, tight());
    if (!res)
        MESSAGE(res.error().message);
    const auto rs = unwrap(res);
    expect_valid(m, rs);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
    ASSERT_EQ(faces_on<CylindricalSurface<T>>(m, rs).size(), 1u);
    const T r = yt * std::cos(a) / (1. - std::sin(a)), b = pi / 4. - a / 2.;
    const T taken = L * 2. * r * r * (std::tan(b) - b) + 2. * pi * r * r * r * (1. - std::sin(a)) * (1. - std::sin(a)) / (6. * (1. + std::sin(a)));
    MESSAGE(std::setprecision(17) << "drafted stadium: volume " << volume(m, rs) << ", closed form " << given - taken << ", taken " << volume(m, s) - volume(m, rs) << " / " << taken);
    ASSERT_NEAR(volume(m, rs), given - taken, 1e-9);
}

namespace
{
    /// The drafted stadium rib of `drafted_stadium` scaled by k, each flank in two planes (cut at x = L / 2), its ends
    /// half cones of draft a.
    SolidId drafted_stadium_split(Model<T> &m, T L, T yt, T h, T a, T k)
    {
        L *= k, yt *= k, h *= k;
        const T yb = yt + h * std::tan(a), c = L / 2.;
        auto end = [&](bool right) -> std::shared_ptr<Surface<T, 3>> {
            return std::make_shared<ConicalSurface<T>>(yb, -a, ax2<T, 3>{{{right ? L : 0., 0., 0.}, Z, right ? X : T(-1) * X}}, std::array<T, 4>{-pi / 2., pi / 2., 0., h});
        };
        auto flat = [&](T y, T z) {
            const std::vector<EdgeId> e{line(m, {0., -y, z}, {c, -y, z}), line(m, {c, -y, z}, {L, -y, z}), arc_edge(m, y, {L, 0., z}, -pi / 2., pi / 2.),
                                        line(m, {L, y, z}, {c, y, z}),  line(m, {c, y, z}, {0., y, z}),  arc_edge(m, y, {0., 0., z}, pi / 2., 3. * pi / 2.)};
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z}, Z, X}}, std::array<T, 4>{-10. * k, 10. * k, -10. * k, 10. * k}), unwrap(make_wire(m, e))));
        };
        const std::vector<FaceId> faces{polygon(m, {{0., -yb, 0.}, {c, -yb, 0.}, {c, -yt, h}, {0., -yt, h}}), polygon(m, {{c, -yb, 0.}, {L, -yb, 0.}, {L, -yt, h}, {c, -yt, h}}),
                                        polygon(m, {{L, yb, 0.}, {c, yb, 0.}, {c, yt, h}, {L, yt, h}}),   polygon(m, {{c, yb, 0.}, {0., yb, 0.}, {0., yt, h}, {c, yt, h}}),
                                        unwrap(make_face(m, end(true))), unwrap(make_face(m, end(false))), flat(yt, h), flat(yb, 0.)};
        return sewn_solid(m, faces, 1e-9 * k);
    }
}

TEST(tests_brep_full_round, rounded_end_drafted_sides_in_part)
{
    // the drafted stadium rib, each flank in two planes, the first of each given with the top:
    // full_round_sets completes each flank up to its half cone, 2/1/2 (it gave 1/1/1 from a draft
    // of 1.43 degrees on, the normals of a half cone at the ends of its edge with the top 180 - 2 a
    // degrees apart; fillet_full_round then said "a rounded end in several faces" of an end of one
    // face, code review of PR 7b), and the sets returned build the volume of rounded_end_drafted
    struct Case
    {
        T deg, k;
    };
    for (const auto &[deg, k] : {Case{0.5, 1.}, Case{2., 1.}, Case{8., 1.}, Case{15., 1.}, Case{8., 1e-3}, Case{8., 1e3}})
    {
        INFO("draft " << deg << " degrees, scale " << k);
        const T L = 2., yt = 0.25, h = 1., a = deg * pi / 180., yb = yt + h * std::tan(a), ym = (yt + yb) / 2.;
        Model<T> m;
        const auto s = drafted_stadium_split(m, L, yt, h, a, k);
        expect_valid(m, s);
        const auto f1 = face_near(m, s, point<T, 3>{0.5, -ym, h / 2.} * k, k), f2 = face_near(m, s, point<T, 3>{0.5, ym, h / 2.} * k, k);
        const auto top = face_near(m, s, point<T, 3>{1., 0., h} * k, k);
        auto o = tight();
        o.tol *= k;
        const auto sets = full_round_sets(m, s, std::vector<FaceId>{f1}, std::vector<FaceId>{top}, std::vector<FaceId>{f2}, o);
        INFO((sets ? std::string("completed") : sets.error().message));
        REQUIRE(sets.has_value());
        const auto &[g1, gm, g2] = *sets;
        CHECK_EQ(g1.size(), 2u);
        CHECK_EQ(gm.size(), 1u);
        CHECK_EQ(g2.size(), 2u);
        const auto r = fillet_full_round(m, s, g1, gm, g2, o);
        INFO((r ? std::string("built") : r.error().message));
        REQUIRE(r.has_value());
        expect_valid(m, *r);
        const T given = ((yb + yt) * h * L + pi * h * (yb * yb + yb * yt + yt * yt) / 3.);
        const T rr = yt * std::cos(a) / (1. - std::sin(a)), b = pi / 4. - a / 2.;
        const T taken = L * 2. * rr * rr * (std::tan(b) - b) + 2. * pi * rr * rr * rr * (1. - std::sin(a)) * (1. - std::sin(a)) / (6. * (1. + std::sin(a)));
        MESSAGE(std::setprecision(17) << "draft " << deg << ", scale " << k << ": volume " << volume(m, *r) / (k * k * k) << ", closed form " << given - taken);
        CHECK_LT(std::abs(volume(m, *r) / (k * k * k) - (given - taken)), 1e-8);
    }
}

TEST(tests_brep_full_round, flat_end_with_rounded_edges)
{
    // a straight rib, each flank in two planes, one end a half cylinder, the other flat with its
    // upright edges rounded (two quarter cylinders of radius rc, tangent to the flanks and to the
    // flat end): not a rounded end, the quarter cylinders not read as one (normals 90 degrees
    // apart); refused naming what the merges show, and only that (it said "a rounded end in several
    // faces, the sides given in part up to it" whatever the end, and after unify_faces the same
    // advice again, third code review of PR 7b): a face at the end on a side while the flanks are in
    // pieces, then, merged, faces on different surfaces, the fillet of the edges advised: built
    const T L = 3., h = 0.4, H = 1.;
    for (T rc : {0.1, 0.3})
    {
        INFO("rc " << rc);
        Model<T> m;
        const auto s = prism_z(m, {line(m, {0., -h, 0.}, {L / 2., -h, 0.}), line(m, {L / 2., -h, 0.}, {L, -h, 0.}), arc_edge(m, rc, {L, -h + rc, 0.}, -pi / 2., 0.),
                                   line(m, {L + rc, -h + rc, 0.}, {L + rc, h - rc, 0.}), arc_edge(m, rc, {L, h - rc, 0.}, 0., pi / 2.), line(m, {L, h, 0.}, {L / 2., h, 0.}),
                                   line(m, {L / 2., h, 0.}, {0., h, 0.}), arc_edge(m, h, {0., 0., 0.}, pi / 2., 3. * pi / 2.)},
                               0., H);
        expect_valid(m, s);
        auto given = [&] {
            return std::array<std::vector<FaceId>, 3>{std::vector<FaceId>{face_near(m, s, {L / 4., -h, H / 2.})}, std::vector<FaceId>{face_near(m, s, {L / 2., 0., H})},
                                                      std::vector<FaceId>{face_near(m, s, {L / 4., h, H / 2.})}};
        };
        auto g = given();
        const auto sets = full_round_sets(m, s, g[0], g[1], g[2], tight());
        REQUIRE(sets.has_value());
        // (returned as given: the chain of each flank goes round the end to the other flank)
        CHECK_EQ((*sets)[0].size(), 1u);
        CHECK_EQ((*sets)[2].size(), 1u);
        const auto before = census(m);
        const auto res = fillet_full_round(m, s, g[0], g[1], g[2], tight());
        expect_refused(res, BuildErrc::NonGeneric, "that are not one rounded end");
        CHECK_NE(res.error().message.find("lying on the surface of a side"), std::string::npos);
        CHECK_NE(res.error().message.find("merge the faces of the end first"), std::string::npos);
        CHECK_EQ(res.error().message.find("a rounded end in several faces"), std::string::npos);
        CHECK_EQ(census(m), before);
        auto uses = m.shell(m.solid(s).outer).faces;
        REQUIRE_GT(unify_faces(m, uses, 1e-6).faces_merged, 0u);
        g = given();
        const auto merged = fillet_full_round(m, s, g[0], g[1], g[2], tight());
        expect_refused(merged, BuildErrc::NonGeneric, "on different surfaces, that unify_faces does not merge");
        CHECK_EQ(merged.error().message.find("merge the faces of the end first"), std::string::npos);
        CHECK_NE(merged.error().message.find("fillet the edges of the middle"), std::string::npos);
        CHECK_NE(merged.error().message.find("under the radii of curvature of the faces of the end"), std::string::npos);
        // (followed: under half the width and under rc; over rc, the fillet of the edges is refused
        // for it, "the radius exceeds a radius of curvature of a face")
        const auto filleted = fillet(m, s, explore<EdgeId>(m, ShapeId{g[1].front()}), 0.8 * std::min(h, rc));
        INFO((filleted ? std::string{"built"} : filleted.error().message));
        REQUIRE(filleted.has_value());
        expect_valid(m, *filleted);
    }
}

TEST(tests_brep_full_round, rounded_end_sloped_top)
{
    // a stadium rib whose top slopes along it (z = 1.2 - 0.1 x) before vertical half cylinders:
    // the last ball, centred on the axis of an end face, is not the station at the vertex of the
    // guide (t* past it at the high end, short of it at the low end); the cylinder and the
    // spheres exact
    const T L = 2., r = 0.25, s0 = 0.1;
    Model<T> m;
    const auto rib = prism_z(m, stadium(m, L, r, 0.), 0., 2.);
    auto z_at = [&](T x) { return 1.2 - s0 * x; };
    const auto pf = polygon(m, {{-1., -1., z_at(-1.)}, {L + 1., -1., z_at(L + 1.)}, {L + 1., -1., 5.}, {-1., -1., 5.}});
    const auto above = solid_of(m, make_prism(m, pf, point<T, 3>{0., 2., 0.}));
    const auto s = unwrap(cut(m, ShapeId{rib}, ShapeId{above})).solids.front();
    expect_valid(m, s);
    const auto f = std::array<FaceId, 3>{face_near(m, s, {1., -r, 0.5}), face_near(m, s, {1., 0., z_at(1.)}), face_near(m, s, {1., r, 0.5})};
    for (const auto &g : f)
        ASSERT_TRUE(g.valid());
    const auto g = unwrap(full_round_geometry(m, s, f[0], f[1], f[2], tight()));
    ASSERT_EQ(g.caps.size(), 2u);
    for (const auto &c : g.caps)
    {
        const auto centre = g.spine->value(c.t);
        MESSAGE("cap at t " << c.t << " (guide " << g.t1 << ", " << g.t2 << "): centre " << centre[0] << " " << centre[1] << " " << centre[2]);
        ASSERT_NEAR(std::abs(centre[0] - L / 2.), L / 2., 1e-9);
        ASSERT_GT(std::min(std::abs(c.t - g.t1), std::abs(c.t - g.t2)), 1e-3);
    }
    const auto res = full_round_of(m, s, f, tight());
    if (!res)
        MESSAGE(res.error().message);
    const auto rs = unwrap(res);
    expect_valid(m, rs);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
    ASSERT_EQ(n_faces(m, rs), n_faces(m, s) + 2);
    MESSAGE(std::setprecision(17) << "sloped top: taken " << volume(m, s) - volume(m, rs));
}

TEST(tests_brep_full_round, rounded_end_tapered_tip)
{
    // a rib narrowing from 0.6 wide at x = 0 to a tip rounded by a half cylinder of radius 0.15
    // round (2, 0), tangent to both flanks (171 degrees of the circle: the flanks touch it ahead
    // of its centre); a rib widening from 0.1 to a bulb of radius 0.3 round (1, 0) (209 degrees,
    // more than a half turn; code review of PR 6). The radius of the ball varies to the end, the
    // section of the last ball a small circle; the cone of the fillet and the sphere of the tip exact
    for (const auto &[L, w0, rho, turn] : {std::array<T, 4>{2., 0.6, 0.15, 171.4}, std::array<T, 4>{1., 0.1, 0.3, 209.1}})
    {
        INFO("tip of radius " << rho);
        const T h = 1.;
        Model<T> m;
        // the points where the flanks from (0, -+w0/2) touch the circle
        auto touch = [&](T sgn) {
            const point<T, 3> q{0., sgn * w0 / 2., 0.}, c{L, 0., 0.};
            const T d = norm(q - c), th = std::atan2(q[1] - c[1], q[0] - c[0]);
            return th - sgn * std::acos(rho / d);
        };
        const T p1 = touch(-1.), p2 = touch(1.) + (touch(1.) < p1 ? 2. * pi : 0.);
        MESSAGE("tip of radius " << rho << ": " << (p2 - p1) * 180. / pi << " degrees");
        ASSERT_NEAR((p2 - p1) * 180. / pi, turn, 0.1);
        const point<T, 3> c{L, 0., 0.};
        auto on = [&](T phi) { return c + rho * point<T, 3>{std::cos(phi), std::sin(phi), 0.}; };
        const auto s = prism_z(m, {line(m, {0., -w0 / 2., 0.}, on(p1)), arc_edge(m, rho, c, p1, p2), line(m, on(p2), {0., w0 / 2., 0.}), line(m, {0., w0 / 2., 0.}, {0., -w0 / 2., 0.})},
                               0., h);
        expect_valid(m, s);
        const auto mid = (point<T, 3>{0., -w0 / 2., 0.} + on(p1)) / 2.;
        const auto f = std::array<FaceId, 3>{face_near(m, s, {mid[0], mid[1], h / 2.}), face_near(m, s, {L / 2., 0., h}), face_near(m, s, {mid[0], -mid[1], h / 2.})};
        for (const auto &g : f)
            ASSERT_TRUE(g.valid());
        const auto g = unwrap(full_round_geometry(m, s, f[0], f[1], f[2], tight()));
        ASSERT_EQ(g.caps.size(), 1u);
        const auto centre = g.spine->value(g.caps.front().t);
        ASSERT_NEAR(norm(centre - point<T, 3>{L, 0., h - rho}), 0., 1e-9);
        ASSERT_NEAR(g.caps.front().sphere->radius(), rho, 1e-9);
        const auto res = full_round_of(m, s, f, tight());
        if (!res)
            MESSAGE(res.error().message);
        const auto rs = unwrap(res);
        expect_valid(m, rs);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 1u);
        ASSERT_EQ(faces_on<ConicalSurface<T>>(m, rs).size(), 1u);
        ASSERT_EQ(n_faces(m, rs), n_faces(m, s) + 1);
    }
}

TEST(tests_brep_full_round, rounded_end_curved_rib)
{
    // a rib along a quarter of a circle of radius 2 (flanks on coaxial cylinders, w = 0.4), its
    // ends half cylinders: the quarter of a torus and a quarter of a sphere at each end, exact;
    // the volume by Pappus and pi r^3 / 6 at each end
    Model<T> m;
    const T w = 0.4, h = 1., R = 2., r = w / 2.;
    const point<T, 3> O{0., 0., 0.};
    const auto s = prism_z(m, {arc_edge(m, R - r, O, 0., pi / 2.), arc_edge(m, r, {0., R, 0.}, pi / 2., 3. * pi / 2.), arc_edge(m, R + r, O, 0., pi / 2.),
                               arc_edge(m, r, {R, 0., 0.}, pi, 2. * pi)},
                           0., h);
    expect_valid(m, s);
    const T c = std::cos(pi / 4.), sn = std::sin(pi / 4.);
    const auto f = std::array<FaceId, 3>{face_near(m, s, {(R - r) * c, (R - r) * sn, h / 2.}), face_near(m, s, {R * c, R * sn, h}), face_near(m, s, {(R + r) * c, (R + r) * sn, h / 2.})};
    for (const auto &g : f)
        ASSERT_TRUE(g.valid());
    const auto res = full_round_of(m, s, f, tight());
    if (!res)
        MESSAGE(res.error().message);
    const auto rs = unwrap(res);
    expect_valid(m, rs);
    ASSERT_EQ(faces_on<ToroidalSurface<T>>(m, rs).size(), 1u);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
    const T given = (pi / 4. * ((R + r) * (R + r) - (R - r) * (R - r)) + pi * r * r) * h;
    const T expected = given - (pi / 2.) * corner_area(r) * 2. * R - pi * r * r * r / 3.;
    MESSAGE(std::setprecision(17) << "curved rib, rounded ends: volume " << volume(m, rs) << ", closed form " << expected);
    ASSERT_NEAR(volume(m, rs), expected, 1e-9);
}

TEST(tests_brep_full_round, rounded_end_of_a_bspline)
{
    // the drafted stadium rib with its ends rational B-splines (an import: a half cylinder, a
    // half cone of 8 degrees), the same as the primitives: built, the caps exact spheres, the
    // volumes of the primitive ends
    for (const T deg : {0., 8.})
    {
        INFO("draft " << deg);
        const T L = 2., yt = 0.25, h = 1., a = deg * pi / 180.;
        Model<T> m;
        auto ends = [&](bool right, T yb) -> std::shared_ptr<Surface<T, 3>> {
            return std::make_shared<BSSurfaceRational<T, 3>>(build_cone<T>(yb, -a, ax2<T, 3>{{{right ? L : 0., 0., 0.}, Z, right ? X : T(-1) * X}}, 0., h, -pi / 2., pi / 2.));
        };
        const auto s = drafted_stadium(m, L, yt, h, a, ends);
        expect_valid(m, s);
        ASSERT_EQ((faces_on<BSSurfaceRational<T, 3>>(m, s).size()), 2u);
        const T yb = yt + h * std::tan(a);
        const auto f = std::array<FaceId, 3>{face_near(m, s, {1., -(yt + yb) / 2., h / 2.}), face_near(m, s, {1., 0., h}), face_near(m, s, {1., (yt + yb) / 2., h / 2.})};
        const auto res = full_round_of(m, s, f, tight());
        if (!res)
            MESSAGE(res.error().message);
        const auto rs = unwrap(res);
        expect_valid(m, rs);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
        const T given = (yb + yt) * h * L + pi * h * (yb * yb + yb * yt + yt * yt) / 3.;
        const T r = yt * std::cos(a) / (1. - std::sin(a)), b = pi / 4. - a / 2.;
        const T taken = L * 2. * r * r * (std::tan(b) - b) + 2. * pi * r * r * r * (1. - std::sin(a)) * (1. - std::sin(a)) / (6. * (1. + std::sin(a)));
        MESSAGE(std::setprecision(17) << "B-spline ends, draft " << deg << ": volume " << volume(m, rs) << ", closed form " << given - taken);
        ASSERT_NEAR(volume(m, rs), given - taken, 1e-9);
    }
}

TEST(tests_brep_full_round, rounded_end_refusals)
{
    // refused, the model unchanged, the faces named; the advice followed (the edges of the
    // middle face filleted at a radius under half its width) builds
    const T L = 2., r = 0.25, h = 1.;
    auto refused = [&](Model<T> &m, SolidId s, const std::array<FaceId, 3> &f, const std::string &why, const std::vector<FaceId> &named, bool advice = true) {
        for (const auto &g : f)
            ASSERT_TRUE(g.valid());
        const auto before = census(m);
        const auto res = full_round_of(m, s, f);
        expect_refused(res, BuildErrc::NonGeneric, why);
        ASSERT_EQ(census(m), before);
        for (const auto &g : named)
            ASSERT_TRUE(std::ranges::contains(res.error().shapes, ShapeId{g}));
        if (!advice)
            return;
        ASSERT_NE(res.error().message.find("fillet the edges of the middle face instead"), std::string::npos);
        const auto edges = explore<EdgeId>(m, ShapeId{f[1]});
        const auto filleted = fillet(m, s, edges, 0.4 * r);
        INFO((filleted ? std::string{} : filleted.error().message));
        ASSERT_TRUE(filleted.has_value());
        expect_valid(m, *filleted);
    };
    // an end tangent to the first flank only (a D: an arc from the flank to the second flank,
    // sharp there)
    {
        Model<T> m;
        // (an arc of radius 0.4 from the first flank, meeting the second one at 0.25 rad from it)
        const T rho = 0.4, yc = -r + rho, a2 = std::asin((r - yc) / rho), x2 = L + rho * std::cos(a2);
        const auto d = std::make_shared<EllipseCurve<T>>(rho, rho, ax2<T, 3>{{{L, yc, 0.}, Z, X}}, -pi / 2., a2);
        const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{d})), line(m, {x2, r, 0.}, {0., r, 0.}),
                                   line(m, {0., r, 0.}, {0., -r, 0.})},
                               0., h);
        const auto f = rib_faces(m, s, r, h);
        const auto end = face_near(m, s, d->value(0.) + point<T, 3>{0., 0., h / 2.});
        refused(m, s, f, "an end face tangent to one side only", {f[1], end, f[0]});
    }
    // an end tangent to both flanks but skewed (a B-spline from (L, -r) to (L + 0.1, r)): not
    // coaxial with the last ball
    {
        Model<T> m;
        const auto d = std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{{L, -r, 0.}, {L + 0.3, -r, 0.}, {L + 0.4, r, 0.}, {L + 0.1, r, 0.}}, std::vector<T>{0., 0., 0., 0., 1., 1., 1., 1.}, 3);
        const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{d})), line(m, {L + 0.1, r, 0.}, {0., r, 0.}),
                                   line(m, {0., r, 0.}, {0., -r, 0.})},
                               0., h);
        const auto f = rib_faces(m, s, r, h);
        refused(m, s, f, "a rounded end not coaxial with the last ball", {f[1], f[2]});
    }
    // a half ellipse tangent to both flanks (0.4 or 0.3 along the rib): the ball does not touch it
    // along a circle, far off it (more than 5 % of its radius): the refusal says a rounded end does
    // not apply, without advising to raise tol (usage report of the guide: 0.05 for 0.3)
    for (const T ax : {0.4, 0.3})
    {
        INFO("half ellipse " << ax);
        Model<T> m;
        auto ends = [&](bool right, T) -> std::shared_ptr<Surface<T, 3>> {
            if (!right)
                return std::make_shared<CylindricalSurface<T>>(r, ax2<T, 3>{{{0., 0., 0.}, Z, T(-1) * X}}, std::array<T, 4>{-pi / 2., pi / 2., 0., h});
            return std::make_shared<BSSurfaceRational<T, 3>>(build_extrusion(build_ellipse_arc<T>(ax, r, -pi / 2., pi / 2., ax2<T, 3>{{{L, 0., 0.}, Z, X}}), point<T, 3>{0., 0., h}));
        };
        // (the top bounded by the half ellipse: sewn from the faces)
        const auto top_end = std::make_shared<EllipseCurve<T>>(ax, r, ax2<T, 3>{{{L, 0., h}, Z, X}}, -pi / 2., pi / 2.);
        const auto bottom_end = std::make_shared<EllipseCurve<T>>(ax, r, ax2<T, 3>{{{L, 0., 0.}, Z, X}}, -pi / 2., pi / 2.);
        auto flat = [&](T z, const std::shared_ptr<EllipseCurve<T>> &c) {
            const std::vector<EdgeId> e{line(m, {0., -r, z}, {L, -r, z}), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{c})), line(m, {L, r, z}, {0., r, z}),
                                        arc_edge(m, r, {0., 0., z}, pi / 2., 3. * pi / 2.)};
            return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, e))));
        };
        const auto s = sewn_solid(m, {polygon(m, {{0., -r, 0.}, {L, -r, 0.}, {L, -r, h}, {0., -r, h}}), polygon(m, {{L, r, 0.}, {0., r, 0.}, {0., r, h}, {L, r, h}}),
                                      unwrap(make_face(m, ends(true, r))), unwrap(make_face(m, ends(false, r))), flat(h, top_end), flat(0., bottom_end)});
        expect_valid(m, s);
        refused(m, s, rib_faces(m, s, r, h), "a rounded end the last ball does not touch along a circle", {});
        const auto res = full_round_of(m, s, rib_faces(m, s, r, h));
        ASSERT_NE(res.error().message.find("a rounded end does not apply"), std::string::npos);
        ASSERT_EQ(res.error().message.find("raise tol"), std::string::npos);
    }
    // the end face cut above the centre of the last ball (a pad under the end, up to z = 0.85):
    // the circle where the ball touches it would leave it
    {
        Model<T> m;
        const auto rib = prism_z(m, stadium(m, L, r, 0.), 0., h);
        const auto pad = prism_z(m, {line(m, {L, -1., 0.}, {L + 1., -1., 0.}), line(m, {L + 1., -1., 0.}, {L + 1., 1., 0.}), line(m, {L + 1., 1., 0.}, {L, 1., 0.}), line(m, {L, 1., 0.}, {L, -1., 0.})},
                                 0., 0.85);
        const auto s = unwrap(fuse(m, ShapeId{rib}, ShapeId{pad})).solids.front();
        expect_valid(m, s);
        refused(m, s, rib_faces(m, s, r, h), "the circle where the last ball touches the end face leaves it", {});
    }
    // a rounded end of two faces (the half cylinder in two quarters): built as it is (PR 7c; refused
    // before, saying to unify it first), and unified, the same volume
    {
        Model<T> m;
        const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), arc_edge(m, r, {L, 0., 0.}, -pi / 2., 0.), arc_edge(m, r, {L, 0., 0.}, 0., pi / 2.), line(m, {L, r, 0.}, {0., r, 0.}),
                                   arc_edge(m, r, {0., 0., 0.}, pi / 2., 3. * pi / 2.)},
                               0., h);
        const auto f = rib_faces(m, s, r, h);
        const auto quarters = unwrap(full_round_of(m, s, f, tight()));
        expect_valid(m, quarters);
        ASSERT_NEAR(volume(m, quarters), (2. * L * r + pi * r * r) * h - (2. * r * r * (1. - pi / 4.) * L + pi * r * r * r / 3.), 1e-8);
        auto uses = m.shell(m.solid(s).outer).faces;
        const auto rep = unify_faces(m, uses, 1e-6);
        MESSAGE("unify: " << n_faces(m, s) << " faces, merged " << rep.faces_merged << ", edges joined " << rep.edges_joined);
        expect_valid(m, s);
        const auto rs = unwrap(full_round_of(m, s, rib_faces(m, s, r, h), tight()));
        expect_valid(m, rs);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
        ASSERT_NEAR(volume(m, rs), (2. * L * r + pi * r * r) * h - (2. * r * r * (1. - pi / 4.) * L + pi * r * r * r / 3.), 1e-9);
    }
    // an end of two faces, one coplanar with the second flank (the D end, the flank drawn in two
    // edges): not a rounded end in pieces (unify_faces merges that face with the flank, not with
    // the arc: second code review of PR 7b, it said "a rounded end of several faces"), refused as
    // faces at an end that are not one rounded end, advising to merge first; unified, the end is
    // tangent to one side only, refused as such (usage report of the guide)
    {
        Model<T> m;
        const T rho = 0.4, yc = -r + rho, a2 = std::asin((r - yc) / rho), x2 = L + rho * std::cos(a2);
        const auto d = std::make_shared<EllipseCurve<T>>(rho, rho, ax2<T, 3>{{{L, yc, 0.}, Z, X}}, -pi / 2., a2);
        const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), unwrap(make_edge(m, std::shared_ptr<Curve<T, 3>>{d})), line(m, {x2, r, 0.}, {L, r, 0.}),
                                   line(m, {L, r, 0.}, {0., r, 0.}), arc_edge(m, r, {0., 0., 0.}, pi / 2., 3. * pi / 2.)},
                               0., h);
        auto sides = [&] {
            const auto f = rib_faces(m, s, r, h);
            // (the second flank: its face at x = 0)
            const auto f2 = face_near(m, s, {L / 2., r, h / 2.});
            return std::array<FaceId, 3>{f[0], f[1], f2};
        };
        const auto res = full_round_of(m, s, sides());
        expect_refused(res, BuildErrc::NonGeneric, "that are not one rounded end");
        ASSERT_NE(res.error().message.find("merge the faces of the end first"), std::string::npos);
        ASSERT_EQ(res.error().message.find("a rounded end of several faces"), std::string::npos);
        // (the cause given as one of two: it named only a rounded end in pieces with the sides
        // given in part, the sides of this end given whole, third code review of PR 7b)
        ASSERT_NE(res.error().message.find("a piece of the end on a side"), std::string::npos);
        ASSERT_EQ(res.error().message.find("a rounded end in several faces"), std::string::npos);
        auto uses = m.shell(m.solid(s).outer).faces;
        unify_faces(m, uses, 1e-6);
        expect_refused(full_round_of(m, s, sides()), BuildErrc::NonGeneric, "an end face tangent to one side only");
    }
}

TEST(tests_brep_full_round, end_face_met_along_two_edges)
{
    // a straight rib whose top meets its flat end face x = 0 along two edges (a vertex in the
    // middle of that edge, sewn so: refused by PR 3 as a prow, the end being one face): a free end
    // all the same (PR 6), the volume of the rib without that vertex
    const T L = 2., r = 0.25, h = 1.;
    Model<T> m;
    const auto s = sewn_solid(m, {polygon(m, {{0., -r, 0.}, {L, -r, 0.}, {L, -r, h}, {0., -r, h}}), polygon(m, {{L, r, 0.}, {0., r, 0.}, {0., r, h}, {L, r, h}}),
                                  polygon(m, {{0., -r, h}, {L, -r, h}, {L, r, h}, {0., r, h}, {0., 0., h}}), polygon(m, {{L, -r, 0.}, {L, r, 0.}, {L, r, h}, {L, -r, h}}),
                                  polygon(m, {{0., r, 0.}, {0., -r, 0.}, {0., -r, h}, {0., 0., h}, {0., r, h}}), polygon(m, {{0., -r, 0.}, {0., r, 0.}, {L, r, 0.}, {L, -r, 0.}})});
    expect_valid(m, s);
    const auto f = rib_faces(m, s, r, h);
    ASSERT_EQ(explore<EdgeId>(m, ShapeId{f[1]}).size(), 5u);
    const auto rs = unwrap(full_round_of(m, s, f, tight()));
    expect_valid(m, rs);
    ASSERT_EQ(n_faces(m, rs), n_faces(m, s));
    ASSERT_NEAR(volume(m, rs), 2. * r * L * h - 2. * r * r * (1. - pi / 4.) * L, 1e-9);
}

namespace
{
    /// The number after `key` in `text` (a refusal), or none.
    std::optional<T> number_after(const std::string &text, const std::string &key)
    {
        const auto at = text.find(key);
        if (at == std::string::npos)
            return std::nullopt;
        std::size_t used{};
        try
        {
            const T x = std::stod(text.substr(at + key.size()), &used);
            return used > 0 ? std::optional<T>{x} : std::nullopt;
        }
        catch (const std::exception &)
        {
            return std::nullopt;
        }
    }

    /**
     * The full round of f on s, the advice of its refusals followed to the letter: angular_tol and
     * tol raised by 5 % over the values they give ("raise angular_tol over X", "raise tol over
     * G", "raise angular_tol over A and tol over G"); the solid and the number of refusals followed, none if a refusal gives no value to
     * follow (after 4 at most).
     */
    std::optional<std::pair<SolidId, int>> follow_advice(Model<T> &m, SolidId s, const std::array<FaceId, 3> &f, FilletOptions<T> o)
    {
        for (int step = 0; step < 5; ++step)
        {
            const auto before = census(m);
            const auto res = full_round_of(m, s, f, o);
            if (res)
                return std::pair{*res, step};
            REQUIRE(census(m) == before);
            const auto &msg = res.error().message;
            MESSAGE("  refused (angular_tol " << o.angular_tol << ", tol " << o.tol << "): " << msg);
            const auto a = number_after(msg, "raise angular_tol over ");
            auto g = number_after(msg, "raise tol over ");
            if (!g)
                g = number_after(msg, " and tol over ");
            if (!a && !g)
                return std::nullopt;
            if (a)
                o.angular_tol = 1.05 * *a;
            if (g)
                o.tol = 1.05 * *g;
        }
        return std::nullopt;
    }

    /// The right end of a rib or of a keyway (x = L): an arc through (L, -+r) round (L - eps, 0), at the sine sn from the sides there; scaled by S.
    struct KinkedEnd
    {
        T eps, rho, a;
        KinkedEnd(T r, T sn) : eps{sn * r / std::sqrt(T(1) - sn * sn)}, rho{std::hypot(eps, r)}, a{std::atan2(r, eps)} {}
    };

    /// A rib (L = 2, r = 0.25, h = 1) with a flat left end and the kinked right end, scaled by S: the solid, its flanks and top.
    std::pair<SolidId, std::array<FaceId, 3>> kinked_rib(Model<T> &m, T S, T sn)
    {
        const T L = 2. * S, r = 0.25 * S, h = S;
        const KinkedEnd k{r, sn};
        const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), arc_edge(m, k.rho, {L - k.eps, 0., 0.}, -k.a, k.a), line(m, {L, r, 0.}, {0., r, 0.}),
                                   line(m, {0., r, 0.}, {0., -r, 0.})},
                               0., h);
        return {s, rib_faces(m, s, r, h)};
    }

    /// A keyway (a block 4 x 2 x 1, a stadium slot L = 2, r = 0.25, 0.4 deep), its right end kinked, scaled by S, sewn: the solid, the flanks and the bottom of the slot.
    std::pair<SolidId, std::array<FaceId, 3>> kinked_keyway(Model<T> &m, T S, T sn)
    {
        const T L = 2. * S, r = 0.25 * S, zf = 0.6 * S, zt = S, x0 = -S, x1 = 3. * S, y1 = S;
        const KinkedEnd k{r, sn};
        auto slot = [&](T z) {
            return std::vector<EdgeId>{line(m, {0., -r, z}, {L, -r, z}), arc_edge(m, k.rho, {L - k.eps, 0., z}, -k.a, k.a), line(m, {L, r, z}, {0., r, z}),
                                       arc_edge(m, r, {0., 0., z}, pi / 2., 3. * pi / 2.)};
        };
        const auto plane = [&](T z) { return std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., z}, Z, X}}, std::array<T, 4>{-10. * S, 10. * S, -10. * S, 10. * S}); };
        const std::vector<EdgeId> outer{line(m, {x0, -y1, zt}, {x1, -y1, zt}), line(m, {x1, -y1, zt}, {x1, y1, zt}), line(m, {x1, y1, zt}, {x0, y1, zt}),
                                        line(m, {x0, y1, zt}, {x0, -y1, zt})};
        const auto top = unwrap(make_face(m, plane(zt), unwrap(make_wire(m, outer)), std::vector<WireId>{unwrap(make_wire(m, slot(zt)))}));
        const auto floor = unwrap(make_face(m, plane(zf), unwrap(make_wire(m, slot(zf)))));
        const auto right = unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{std::make_shared<CylindricalSurface<T>>(
                                                   k.rho, ax2<T, 3>{{{L - k.eps, 0., 0.}, Z, X}}, std::array<T, 4>{-k.a, k.a, zf, zt})}));
        const auto left = unwrap(make_face(m, std::shared_ptr<Surface<T, 3>>{std::make_shared<CylindricalSurface<T>>(
                                                  r, ax2<T, 3>{{{0., 0., 0.}, Z, T(-1) * X}}, std::array<T, 4>{-pi / 2., pi / 2., zf, zt})}));
        const auto s = sewn_solid(m,
                                  {polygon(m, {{x0, -y1, 0.}, {x1, -y1, 0.}, {x1, -y1, zt}, {x0, -y1, zt}}), polygon(m, {{x1, -y1, 0.}, {x1, y1, 0.}, {x1, y1, zt}, {x1, -y1, zt}}),
                                   polygon(m, {{x1, y1, 0.}, {x0, y1, 0.}, {x0, y1, zt}, {x1, y1, zt}}), polygon(m, {{x0, y1, 0.}, {x0, -y1, 0.}, {x0, -y1, zt}, {x0, y1, zt}}),
                                   polygon(m, {{x0, -y1, 0.}, {x0, y1, 0.}, {x1, y1, 0.}, {x1, -y1, 0.}}), top, floor, right, left,
                                   polygon(m, {{0., -r, zf}, {L, -r, zf}, {L, -r, zt}, {0., -r, zt}}), polygon(m, {{L, r, zf}, {0., r, zf}, {0., r, zt}, {L, r, zt}})},
                                  1e-9 * S);
        return {s, rib_faces(m, s, r, zf)};
    }
}

TEST(tests_brep_full_round, rounded_end_nearly_tangent)
{
    // code review of PR 6: an end face tangent to the sides within angular_tol is a rounded end
    // (it was within 1e-6 only); one nearly tangent beyond it, whose free end is ill posed, is
    // refused naming it; one clearly oblique (3e-2) stays a free end. The advice of the refusals
    // followed to the letter (`follow_advice`: angular_tol, then tol, over the angle and the gap
    // they show; second code review: the largest gap over the arc, its ends too, shown with 3
    // significant digits, one step per refusal), on a rib and on a keyway (concave), at the scales
    // 1, 100 and 1000, angular_tol 1e-5 (the default) and 1e-7: built, the end rounded
    for (const T S : {1., 100., 1000.})
        for (const bool keyway : {false, true})
            for (const auto &[atol, sn] : {std::pair{1e-5, 3e-6}, std::pair{1e-5, 9e-6}, std::pair{1e-5, 3e-4}, std::pair{1e-5, 3e-3}, std::pair{1e-7, 3e-6}})
            {
                const std::string what = keyway ? "keyway" : "rib";
                INFO("scale " << S << ", " << what << ", angular_tol " << atol << ", sine " << sn);
                MESSAGE("scale " << S << ", " << what << ", angular_tol " << atol << ", sine " << sn);
                Model<T> m;
                const auto [s, f] = keyway ? kinked_keyway(m, S, sn) : kinked_rib(m, S, sn);
                expect_valid(m, s);
                for (const auto &g : f)
                    ASSERT_TRUE(g.valid());
                FilletOptions<T> o;
                o.angular_tol = atol;
                o.tol = 1e-6 * S;
                const auto first = full_round_of(m, s, f, o);
                if (sn > atol)
                {
                    // nearly tangent: refused naming the end, the model unchanged
                    ASSERT_FALSE(first.has_value());
                    // (first what the caller acts on, its values and the current angular_tol, then the free end)
                    ASSERT_TRUE(first.error().message.starts_with("fillet_full_round: an end face nearly tangent to both sides (the sine of its angle with them "));
                    ASSERT_NE(first.error().message.find(std::format("over angular_tol = {:.3g})", atol)), std::string::npos);
                    ASSERT_NE(first.error().message.find("(its free end: "), std::string::npos);
                    ASSERT_TRUE(std::ranges::contains(first.error().shapes, ShapeId{f[1]}));
                }
                const auto built = follow_advice(m, s, f, o);
                ASSERT_TRUE(built.has_value());
                expect_valid(m, built->first);
                // (the left end of the keyway rounded too, exactly)
                ASSERT_EQ(faces_on<SphericalSurface<T>>(m, built->first).size(), keyway ? 2u : 1u);
                // (one refusal at most: the angle and the gap given together, usage report of the guide)
                ASSERT_LE(built->second, 1);
            }
    // a few degrees or less from tangent, beyond the window of PR 6 (1e-2): a free end, which
    // fails there; its refusal names the end face nearly tangent (second code review of PR 6)
    for (const auto &[S, sn] : {std::pair{1., 1.01e-2}, std::pair{100., 3e-2}})
    {
        INFO("scale " << S << ", sine " << sn);
        Model<T> m;
        const auto [s, f] = kinked_rib(m, S, sn);
        // (the default tolerances: at the scale 100 the blend is large against approx_tol)
        const auto res = full_round_of(m, s, f);
        ASSERT_FALSE(res.has_value());
        MESSAGE(res.error().message);
        ASSERT_NE(res.error().message.find("nearly tangent to both sides"), std::string::npos);
        // (the advice followed: rounded, as loose as the end face is off the circle)
        const auto built = follow_advice(m, s, f, FilletOptions<T>{});
        ASSERT_TRUE(built.has_value());
        expect_valid(m, built->first);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, built->first).size(), 1u);
        ASSERT_EQ(built->second, 1);
    }
    // clearly oblique: a free end
    Model<T> m;
    const auto [s, f] = kinked_rib(m, 1., 3e-2);
    const auto rs = unwrap(full_round_of(m, s, f));
    expect_valid(m, rs);
    ASSERT_TRUE(faces_on<SphericalSurface<T>>(m, rs).empty());
}

TEST(tests_brep_full_round, rounded_end_vertex_off_the_end_face)
{
    // second code review of PR 6: an end face tangent to the first flank, within angular_tol of
    // the second, its vertex there delta = sn r past the station of the other (an arc of radius
    // rr, tangent to the first flank): a rounded end, its circle meeting the end face within tol
    // but its end P2 off the surface of the end face by about delta. The pcurve of the circle on
    // the end face fitted within its gap measured at its ends too (it was at its 9 inner points
    // only: refused "no pcurve on it"); valid, the sphere G1 with the end face
    const T L = 2., r = 0.25, h = 1.;
    for (const T sn : {5e-7, 9e-7, 2e-6, 3e-6})
    {
        INFO("sine " << sn);
        Model<T> m;
        T rr = r;
        for (int i = 0; i < 50; ++i)
            rr = r + (sn * rr) * (sn * rr) / (4. * r);
        const T dd = sn * rr, a2 = std::atan2(r - (-r + rr), dd);
        const point<T, 3> c{L, -r + rr, 0.};
        const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), arc_edge(m, rr, c, -pi / 2., a2), line(m, {L + dd, r, 0.}, {0., r, 0.}), line(m, {0., r, 0.}, {0., -r, 0.})},
                               0., h);
        const auto f = rib_faces(m, s, r, h);
        const auto res = full_round_of(m, s, f);
        if (!res)
            MESSAGE(res.error().message);
        ASSERT_TRUE(res.has_value());
        expect_valid(m, *res);
        ASSERT_EQ(faces_on<SphericalSurface<T>>(m, *res).size(), 1u);
        const auto g = unwrap(full_round_geometry(m, s, f[0], f[1], f[2]));
        ASSERT_EQ(g.caps.size(), 1u);
        const auto &cap = g.caps.front();
        const auto [u1, u2] = cap.arc->bounds();
        const auto C = g.spine->value(cap.t);
        const auto &srf = *m.face(cap.face).surface;
        for (int i = 1; i < 8; ++i)
        {
            const auto X = cap.arc->value(u1 + (u2 - u1) * T(i) / T(8));
            const auto y = extrema_surf_pnt(srf, X, 1e-12, std::array<std::size_t, 2>{10, 10});
            ASSERT_LE(norm(cross(normal_direction(srf, y[0], y[1]), (X - C) / norm(X - C))), 1e-5);
        }
    }
}

TEST(tests_brep_full_round, rounded_end_refusal_of_the_other_end)
{
    // second code review of PR 6: the left end rounded but its circle 2.25e-6 off the end face
    // (beyond tol), the right end nearly tangent (3e-3): the refusal is that of the left end, its
    // message and entities kept (the indication of a nearly tangent end added only to a refusal
    // naming that end)
    const T L = 2., r = 0.25, h = 1.;
    Model<T> m;
    const KinkedEnd left{r, 9e-6}, right{r, 3e-3};
    const auto s = prism_z(m, {line(m, {0., -r, 0.}, {L, -r, 0.}), arc_edge(m, right.rho, {L - right.eps, 0., 0.}, -right.a, right.a), line(m, {L, r, 0.}, {0., r, 0.}),
                               arc_edge(m, left.rho, {left.eps, 0., 0.}, pi - left.a, pi + left.a)},
                           0., h);
    const auto f = rib_faces(m, s, r, h);
    const auto left_face = face_near(m, s, {left.eps - left.rho, 0., h / 2.});
    ASSERT_TRUE(left_face.valid());
    const auto before = census(m);
    const auto res = full_round_of(m, s, f);
    expect_refused(res, BuildErrc::NonGeneric, "the circle is up to");
    ASSERT_EQ(res.error().message.find("nearly tangent"), std::string::npos);
    ASSERT_TRUE(std::ranges::contains(res.error().shapes, ShapeId{left_face}));
    ASSERT_EQ(census(m), before);
}

TEST(tests_brep_full_round, rounded_end_of_a_fitted_bspline)
{
    // code review of PR 6: the stadium rib with its ends non-rational B-splines interpolated
    // through 129 points of the half circles (an import: within 2.6e-9 of them, 2.65e-6 rad from
    // the flanks at their vertices): rounded ends (refused before, the end faces taken as free
    // ends), the volume of the exact ends
    const T L = 2., yt = 0.25, h = 1.;
    Model<T> m;
    auto ends = [&](bool right, T yb) -> std::shared_ptr<Surface<T, 3>> {
        points_vector<T, 3> p;
        const T c = right ? L : 0., a0 = right ? -pi / 2. : pi / 2.;
        for (std::size_t i = 0; i < 129; ++i)
        {
            const T a = a0 + pi * T(i) / T(128);
            p.push_back({c + yb * std::cos(a), yb * std::sin(a), 0.});
        }
        return std::make_shared<BSSurface<T, 3>>(build_extrusion(interpolate<T, 3>(p, 3, KnotsCalcMode::CHORD_LENGTH), point<T, 3>{0., 0., h}));
    };
    const auto s = drafted_stadium(m, L, yt, h, 0., ends);
    expect_valid(m, s);
    const auto f = std::array<FaceId, 3>{face_near(m, s, {1., -yt, h / 2.}), face_near(m, s, {1., 0., h}), face_near(m, s, {1., yt, h / 2.})};
    const auto res = full_round_of(m, s, f);
    if (!res)
        MESSAGE(res.error().message);
    const auto rs = unwrap(res);
    expect_valid(m, rs);
    ASSERT_EQ(faces_on<SphericalSurface<T>>(m, rs).size(), 2u);
    const T closed = (2. * L * yt + pi * yt * yt) * h - (2. * yt * yt * (1. - pi / 4.) * L + pi * yt * yt * yt / 3.);
    MESSAGE(std::setprecision(17) << "fitted B-spline ends: volume " << volume(m, rs) << ", closed form " << closed);
    ASSERT_NEAR(volume(m, rs), closed, 1e-8);
}
