// The support of a fillet: the surface of each face continued past the face, where the contacts
// are sought. A fold of its offset past the face no longer refuses; a fold on the face refuses
// with the limit of the face (docs/sources/design/brep_fillet_blade_root.md, PR 1).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-io/brep_json.h>
#include <gbs/bscinterp.h>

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

    /// The edge of the solid passing nearest p (17 points along each).
    EdgeId edge_near(const Model<T> &m, SolidId s, const point<T, 3> &p)
    {
        EdgeId best{};
        T gap = 1e300;
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto &ed = m.edge(e);
            if (ed.degenerate)
                continue;
            for (int i = 0; i <= 16; ++i)
                if (const T d = norm(ed.curve->value(ed.u1 + (ed.u2 - ed.u1) * T(i) / 16.) - p); d < gap)
                    gap = d, best = e;
        }
        return best;
    }

    /// Below the limit the fillet is built (the solid valid), above it refused for the curvature
    /// with that limit within 2 %.
    template <typename F>
    void sweep(F &&fillet_at, T limit)
    {
        for (const T x : {0.5, 0.9, 0.97})
        {
            INFO("r = " << x << " limit");
            const auto r = fillet_at(x * limit);
            INFO((r ? std::string("built") : r.error().message));
            CHECK(r.has_value());
        }
        for (const T x : {1.03, 1.1, 1.5})
        {
            INFO("r = " << x << " limit");
            const auto r = fillet_at(x * limit);
            REQUIRE_FALSE(r.has_value());
            INFO(r.error().message);
            CHECK_EQ(r.error().reason, RefusalReason::Curvature);
            CHECK_LT(std::abs(r.error().limit / limit - 1.), 0.02);
        }
    }
}

TEST(tests_brep_fillet_support, leading_edge_continued_below_its_root)
{
    // the root of a compressor blade on its hub, near the leading edge (a piece of the fluid
    // around it, its faces cut to that box): the face of the leading edge, 0.57 mm along the hub
    // and 0.09 mm in radius, lies on a surface that goes on below the hub; continued there, its
    // offset at 1 or 2 mm folds. That fold, off the face, refused the fillet of the root edge as a
    // radius beyond a radius of curvature, its limit NaN (the face is convex toward the ball). The
    // continuation is cut back where it folds: the refusal now is that of a ball wider than the
    // face of the leading edge, its contact running off it (stage of the corner pieces, PR 3)
    Model<T> m = unwrap(io::read_brep_file<T>(std::string(GBS_TESTS_IN_DIR) + "/blade_root_leading_edge.json"));
    const auto s = m.template ids<SolidId>().front();
    REQUIRE(check(m, ShapeId{s}).ok());
    EdgeId root{};
    for (auto e : explore<EdgeId>(m, ShapeId{s}))
    {
        std::vector<std::string> names;
        for (auto f : explore<FaceId>(m, ShapeId{s}))
            if (std::ranges::contains(explore<EdgeId>(m, ShapeId{f}), e))
                names.emplace_back(m.name(ShapeId{f}));
        std::ranges::sort(names);
        if (names == std::vector<std::string>{"blade_le", "hub"})
            root = e;
    }
    REQUIRE(m.alive(root));
    for (const T r : {0.002, 0.001})
    {
        INFO("r " << r);
        const auto g = fillet_geometry(m, s, root, r);
        REQUIRE_FALSE(g.has_value());
        INFO(g.error().message);
        CHECK_NE(g.error().reason, RefusalReason::Curvature);
        CHECK_EQ(g.error().reason, RefusalReason::TooLarge);
        CHECK_NE(g.error().message.find("a contact runs off its face"), std::string::npos);
        const auto f = fillet(m, s, std::vector<EdgeId>{root}, r);
        REQUIRE_FALSE(f.has_value());
        CHECK_NE(f.error().reason, RefusalReason::Curvature);
    }
}

TEST(tests_brep_fillet_support, limit_on_a_cylinder)
{
    // the top edge of a cylinder of radius 0.5: built under the radius of the cylinder, refused
    // above it with that limit
    Model<T> m;
    const ax2<T, 3> ax{{{0., 0., 0.}, Z, X}};
    const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(0.5, 0.5, ax)));
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-1., 1., -1., 1.}), unwrap(make_wire(m, std::vector<EdgeId>{e}))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 1.})).shape).front();
    const auto top = edge_near(m, s, {0.5 * std::cos(1.), 0.5 * std::sin(1.), 1.});
    sweep([&](T r) { return fillet(m, s, std::vector<EdgeId>{top}, r); }, 0.5);
}

TEST(tests_brep_fillet_support, limit_on_a_bspline_face)
{
    // the prism of half an ellipse (a = 1, b = 0.3, interpolated: a B-spline side face), its top
    // arc: the radius of curvature b^2 / a = 0.09 at the tips, on the face. The geometry of the
    // fillet made under it, refused above it with that limit
    Model<T> m;
    const T a = 1., b = 0.3;
    std::vector<constrType<T, 3, 1>> q;
    std::vector<T> t;
    for (int i = 0; i <= 64; ++i)
    {
        t.push_back(pi * T(i) / 64.);
        q.push_back({point<T, 3>{a * std::cos(t.back()), b * std::sin(t.back()), 0.}});
    }
    const auto half = std::make_shared<BSCurve<T, 3>>(interpolate<T, 3>(q, t, std::size_t{3}));
    const auto v0 = unwrap(make_vertex(m, point<T, 3>{a, 0., 0.})), v1 = unwrap(make_vertex(m, point<T, 3>{-a, 0., 0.}));
    const std::vector<EdgeId> w{unwrap(make_edge(m, half, 0., pi, v0, v1)), unwrap(make_edge(m, v1, v0))};
    const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(m, w))));
    const auto s = explore<SolidId>(m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 1.})).shape).front();
    const auto arc = edge_near(m, s, {0., b, 1.});
    sweep([&](T r) { return fillet_geometry(m, s, arc, r); }, b * b / a);
}
