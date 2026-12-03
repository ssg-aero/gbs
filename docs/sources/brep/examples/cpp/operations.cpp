// Booleans and sections (chapter 6), fillets and chamfers (chapter 8), a full
// round with rounded ends and one on sets of faces, and the cooperative stop of the long operations, in C++. Shown in docs/sources/brep/guide/12_cpp.md; built and run by the test
// target tests_doc_examples.

#include <gbs-brep/brep>
#include <gbs-brep/equal.h>

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <stop_token>
#include <thread>
#include <utility>
#include <vector>

namespace
{
    using namespace gbs;
    using namespace gbs::brep;
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;

    // [box]
    // The box [0, a] x [0, b] x [0, c]: a rectangle extruded along z.
    auto box(Model<T> &m, T a, T b, T c) -> SolidId
    {
        const std::array<point<T, 3>, 4> p{
            {{0., 0., 0.}, {a, 0., 0.}, {a, b, 0.}, {0., b, 0.}}};
        std::vector<EdgeId> edges;
        for (std::size_t i = 0; i < 4; ++i)
            edges.push_back(unwrap(make_edge(m, p[i], p[(i + 1) % 4])));
        const auto plane = std::make_shared<Plane<T>>(
            ax2<T, 3>{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}},
            std::array<T, 4>{-1., a + 1., -1., b + 1.});
        const auto face = unwrap(make_face(m, plane, unwrap(make_wire(m, edges))));
        const auto sweep = unwrap(make_prism(m, face, point<T, 3>{0., 0., c}));
        return explore<SolidId>(m, sweep.shape).front();
    }

    // The cylinder of axis z, of radius r and height h, standing on o.
    auto cylinder(Model<T> &m, const point<T, 3> &o, T r, T h) -> SolidId
    {
        const ax2<T, 3> frame{{o, {0., 0., 1.}, {1., 0., 0.}}};
        const auto e = unwrap(
            make_edge(m, std::make_shared<EllipseCurve<T>>(r, r, frame)));
        const auto plane = std::make_shared<Plane<T>>(
            frame, std::array<T, 4>{-2. * r, 2. * r, -2. * r, 2. * r});
        const auto disk =
            unwrap(make_face(m, plane, unwrap(make_wire(m, std::vector{e}))));
        const auto sweep = unwrap(make_prism(m, disk, point<T, 3>{0., 0., h}));
        return explore<SolidId>(m, sweep.shape).front();
    }
    // [/box]

    // The volume of a solid.
    auto volume_of(const Model<T> &m, SolidId s) -> T
    {
        return signed_volume(m, m.solid(s).outer, 128);
    }

    // The edge of `s` between the vertices at p and q.
    auto edge_between(const Model<T> &m, SolidId s, const point<T, 3> &p,
                      const point<T, 3> &q) -> EdgeId
    {
        for (auto e : explore<EdgeId>(m, s))
        {
            const auto &a = m.vertex(m.edge(e).v1).pnt;
            const auto &b = m.vertex(m.edge(e).v2).pnt;
            if ((a == p && b == q) || (a == q && b == p))
                return e;
        }
        return {};
    }

    // The face of `s` lying in the plane z = h.
    auto face_at_height(const Model<T> &m, SolidId s, T h) -> FaceId
    {
        for (auto f : explore<FaceId>(m, s))
            if (std::ranges::all_of(explore<VertexId>(m, f), [&](VertexId v) {
                    return m.vertex(v).pnt[2] == h;
                }))
                return f;
        return {};
    }

    // The number of live entities of each type: what a failed operation
    // leaves as it was (the tables keep the entries it erased, dead).
    auto counts(const Model<T> &m) -> std::array<std::size_t, 7>
    {
        std::array<std::size_t, 7> n{};
        for (std::size_t i = 0; i < n.size(); ++i)
            n[i] = m.count(static_cast<ShapeType>(i));
        return n;
    }

    // Whether `s` has a vertex at p.
    auto has_vertex(const Model<T> &m, SolidId s, const point<T, 3> &p) -> bool
    {
        return std::ranges::any_of(explore<VertexId>(m, s), [&](VertexId v) {
            return norm(m.vertex(v).pnt - p) < 1e-9;
        });
    }
}

TEST_CASE("booleans and sections in C++")
{
    // [boolean]
    Model<T> m;
    const auto block = box(m, 2., 2., 1.);
    // a peg through the top of the block
    const auto peg = cylinder(m, {1., 1., 0.5}, 0.5, 1.5);
    const auto fused = fuse(m, block, peg);         // also cut and common
    REQUIRE(fused.has_value());
    REQUIRE(fused->solids.size() == 1);
    const auto both = fused->solids.front();
    CHECK(check(m, both).ok());
    CHECK(volume_of(m, both) == doctest::Approx(4. + pi * 0.25));
    // the faces of the result and the operand of each
    CHECK(fused->faces.size() == explore<FaceId>(m, both).size());
    const auto inside = common(m, block, peg);
    REQUIRE(inside.has_value());
    CHECK(volume_of(m, inside->solids.front()) ==
          doctest::Approx(pi * 0.25 * 0.5));
    // [/boolean]
    // the volumes within 1e-7 of the exact ones
    CHECK(volume_of(m, both) == doctest::Approx(4. + pi * 0.25).epsilon(1e-7));
    CHECK(volume_of(m, inside->solids.front()) ==
          doctest::Approx(pi * 0.125).epsilon(1e-7));
    CHECK(explore<FaceId>(m, both).size() == 8);
    // six faces of the block, the top one with the hole of the peg; two of
    // the peg
    CHECK(std::ranges::count(fused->faces, FaceOrigin::A,
                             &std::pair<FaceId, FaceOrigin>::second) == 6);
    CHECK(std::ranges::count(fused->faces, FaceOrigin::B,
                             &std::pair<FaceId, FaceOrigin>::second) == 2);
    CHECK(m.face(face_at_height(m, both, 1.)).wires.size() == 2);

    // [section]
    // the section of the fused solid by the plane z = 1.5: a circle
    const auto plane = std::make_shared<Plane<T>>(
        ax2<T, 3>{{{0., 0., 1.5}, {0., 0., 1.}, {1., 0., 0.}}},
        std::array<T, 4>{-5., 5., -5., 5.});
    const auto cut_15 = section(m, both, plane);
    REQUIRE(cut_15.has_value());
    CHECK(cut_15->wires.size() == 1);
    CHECK(is_closed(m, cut_15->wires.front()));
    CHECK(cut_15->complete);                        // no intersection capped
    // [/section]
    CHECK(cut_15->edges.size() == 1);
    for (const auto &se : cut_15->edges)
    {
        const auto &e = m.edge(se.edge);
        for (int i = 0; i <= 8; ++i)
        {
            const auto p = e.curve->value(e.u1 + (e.u2 - e.u1) * i / 8.);
            CHECK(p[2] == doctest::Approx(1.5));
            CHECK(norm(p - point<T, 3>{1., 1., 1.5}) == doctest::Approx(0.5));
        }
    }
}

TEST_CASE("fillets and chamfers in C++")
{
    // [fillet]
    Model<T> m;
    const auto block = box(m, 2., 2., 1.);
    // the vertical edge at x = 2, y = 2
    const auto corner = edge_between(m, block, {2., 2., 0.}, {2., 2., 1.});
    const auto rounded = fillet(m, block, std::vector{corner}, 0.3);
    REQUIRE(rounded.has_value());                   // a new solid
    CHECK(check(m, *rounded).ok());
    CHECK(explore<FaceId>(m, *rounded).size() == 7);
    // the corner cut off: (1 - pi / 4) r^2 over the height
    CHECK(volume_of(m, *rounded) ==
          doctest::Approx(4. - (1. - pi / 4.) * 0.09));
    // [/fillet]
    CHECK(volume_of(m, *rounded) ==
          doctest::Approx(4. - (1. - pi / 4.) * 0.09).epsilon(1e-8));

    // [chamfer]
    // the top edge along x at y = 0
    const auto top = edge_between(m, block, {0., 0., 1.}, {2., 0., 1.});
    const auto bevelled = chamfer(m, block, std::vector{top}, 0.2);
    REQUIRE(bevelled.has_value());
    CHECK(check(m, *bevelled).ok());
    CHECK(volume_of(m, *bevelled) == doctest::Approx(4. - 0.5 * 0.04 * 2.));
    // two distances: 0.1 on the top face f, 0.3 on the other face
    const FaceId f = face_at_height(m, block, 1.);
    const auto uneven = chamfer(m, block, std::vector{top}, f, 0.1, 0.3);
    REQUIRE(uneven.has_value());
    CHECK(volume_of(m, *uneven) == doctest::Approx(4. - 0.5 * 0.03 * 2.));
    // one face of d1 per edge: the top for the top edge at y = 0, the
    // bottom for the bottom edge at y = 2 (no face in common)
    const auto low = edge_between(m, block, {0., 2., 0.}, {2., 2., 0.});
    const FaceId under = face_at_height(m, block, 0.);
    const auto both = chamfer(m, block, std::vector{top, low},
                              std::vector{f, under}, 0.1, 0.3);
    REQUIRE(both.has_value());
    CHECK(volume_of(m, *both) == doctest::Approx(4. - 2. * 0.5 * 0.03 * 2.));
    // [/chamfer]
    CHECK(check(m, *both).ok());
    CHECK(has_vertex(m, *both, {0., 1.9, 0.}));     // 0.1 on the bottom face
    CHECK(has_vertex(m, *both, {0., 2., 0.3}));     // 0.3 on the side face
    // a face that is not a face of its edge: the reason says so
    const auto wrong = chamfer(m, block, std::vector{top, low},
                               std::vector{under, f}, 0.1, 0.3);
    REQUIRE_FALSE(wrong.has_value());
    CHECK(wrong.error().code == BuildErrc::InvalidId);
    CHECK(wrong.error().reason == RefusalReason::FaceNotOfEdge);
    CHECK(volume_of(m, *bevelled) ==
          doctest::Approx(3.96).epsilon(1e-8));
    CHECK(volume_of(m, *uneven) == doctest::Approx(3.97).epsilon(1e-8));
    CHECK(has_vertex(m, *uneven, {0., 0.1, 1.}));   // 0.1 on the top face
    CHECK(has_vertex(m, *uneven, {0., 0., 0.7}));   // 0.3 on the side face
    CHECK(m.alive(block));          // the solid given is left as it was
    CHECK(volume_of(m, block) == doctest::Approx(4.).epsilon(1e-12));
}

TEST_CASE("full round with rounded ends in C++")
{
    // [full_round]
    Model<T> m;
    const auto plate = box(m, 4., 2., 0.5);       // [0, 4] x [0, 2] x [0, 0.5]
    // a stadium rib on it: the centres of its ends 2 apart, 0.5 wide, 1 high
    const T L = 2., r = 0.25, z = 0.5;
    const point<T, 3> Z{0., 0., 1.}, X{1., 0., 0.};
    auto arc = [&](const point<T, 3> &c, T a1, T a2) {
        return unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(
                                       r, r, ax2<T, 3>{{c, Z, X}}, a1, a2)));
    };
    auto line = [&](const point<T, 3> &a, const point<T, 3> &b) {
        return unwrap(make_edge(m, a, b));
    };
    const std::vector<EdgeId> stadium{
        line({1., 1. - r, z}, {1. + L, 1. - r, z}),
        arc({1. + L, 1., z}, -pi / 2., pi / 2.),
        line({1. + L, 1. + r, z}, {1., 1. + r, z}),
        arc({1., 1., z}, pi / 2., 3. * pi / 2.)};
    const auto base = std::make_shared<Plane<T>>(
        ax2<T, 3>{{{0., 0., z}, Z, X}}, std::array<T, 4>{-1., 5., -1., 3.});
    const auto profile =
        unwrap(make_face(m, base, unwrap(make_wire(m, stadium))));
    const auto rib = explore<SolidId>(
        m, unwrap(make_prism(m, profile, point<T, 3>{0., 0., 1.})).shape).front();
    const auto part = unwrap(fuse(m, plate, rib)).solids.front();

    // the flanks y = 1 -+ r and the top z = 1.5 of the rib
    auto face_where = [&](auto keep) {
        for (auto f : explore<FaceId>(m, part))
            if (std::ranges::all_of(explore<VertexId>(m, f), [&](VertexId v) {
                    return keep(m.vertex(v).pnt);
                }))
                return f;
        return FaceId{};
    };
    const auto flank1 = face_where([&](const auto &p) { return std::abs(p[1] - 1. + r) < 1e-12; });
    const auto top = face_where([](const auto &p) { return std::abs(p[2] - 1.5) < 1e-12; });
    const auto flank2 = face_where([&](const auto &p) { return std::abs(p[1] - 1. - r) < 1e-12; });

    const auto rounded = fillet_full_round(m, part, std::vector{flank1},
                                           std::vector{top}, std::vector{flank2});
    REQUIRE(rounded.has_value());
    CHECK(check(m, *rounded).ok());
    CHECK(explore<FaceId>(m, part).size() == 11);
    CHECK(explore<FaceId>(m, *rounded).size() == 13);  // 2 spheres
    // the closed form: two corners along the rib, pi r^3 / 6 at each end
    const T rib_volume = 2. * L * r + pi * r * r;
    CHECK(signed_volume(m, m.solid(*rounded).outer, 512) ==
          doctest::Approx(4. + rib_volume - 2. * (1. - pi / 4.) * r * r * L -
                          pi * r * r * r / 3.));

    // the geometry alone: the last ball at each rounded end
    const auto g = unwrap(full_round_geometry(m, part, flank1, top, flank2));
    REQUIRE(g.caps.size() == 2);
    for (const BlendCap<T> &cap : g.caps)
    {
        const auto centre = g.spine->value(cap.t);  // on the axis of cap.face
        CHECK(centre[2] == doctest::Approx(1.5 - r));
        CHECK(cap.sphere->radius() == doctest::Approx(r));
        CHECK(cap.deviation < 1e-12);               // cap.arc on cap.face
    }
    // [/full_round]
    CHECK(signed_volume(m, m.solid(*rounded).outer, 512) ==
          doctest::Approx(5.126336619961277).epsilon(1e-8));
    CHECK(std::ranges::count_if(explore<FaceId>(m, *rounded), [&](FaceId f) {
              return dynamic_cast<const SphericalSurface<T> *>(
                         m.face(f).surface.get()) != nullptr;
          }) == 2);
    for (const auto &cap : g.caps)
    {
        const auto centre = g.spine->value(cap.t);
        CHECK(std::abs(centre[0] - (1. + L / 2.)) == doctest::Approx(L / 2.));
        CHECK(centre[1] == doctest::Approx(1.));
    }

    // [full_round_stop]
    // fillet_full_round asks o.stop at the stop points of the fillet it
    // builds on: true there stops it, the model as it was
    const auto before = counts(m);
    FilletOptions<T> o;
    int calls = 0;
    o.stop = [&calls] { return ++calls == 1; };
    const auto stopped = fillet_full_round(m, part, std::vector{flank1},
                                           std::vector{top}, std::vector{flank2}, o);
    REQUIRE_FALSE(stopped.has_value());
    CHECK(stopped.error().code == BuildErrc::Cancelled);
    CHECK(stopped.error().message == "fillet_full_round: stopped on request");
    CHECK(counts(m) == before);
    // [/full_round_stop]
    CHECK(calls == 1);
}

TEST_CASE("full round on sets of faces in C++")
{
    // [full_round_sets]
    Model<T> m;
    // a wall bent in L, 0.5 thick and 1 high: legs of 2 along x and y, the
    // bend a quarter of a ring round the z axis between the radii 1 and 1.5
    const T L = 2., w = 0.5, rho = 1., ro = rho + w;
    const point<T, 3> Z{0., 0., 1.}, X{1., 0., 0.};
    auto line = [&](const point<T, 3> &a, const point<T, 3> &b) {
        return unwrap(make_edge(m, a, b));
    };
    auto quarter = [&](T r) {
        return unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(
                                       r, r, ax2<T, 3>{{{0., 0., 0.}, Z, X}}, -pi / 2., 0.)));
    };
    const std::vector<EdgeId> plan{
        line({-L, -ro, 0.}, {0., -ro, 0.}), quarter(ro), line({ro, 0., 0.}, {ro, L, 0.}),
        line({ro, L, 0.}, {rho, L, 0.}), line({rho, L, 0.}, {rho, 0., 0.}), quarter(rho),
        line({0., -rho, 0.}, {-L, -rho, 0.}), line({-L, -rho, 0.}, {-L, -ro, 0.})};
    const auto base = std::make_shared<Plane<T>>(
        ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.});
    const auto wall = explore<SolidId>(
        m, unwrap(make_prism(m, unwrap(make_face(m, base, unwrap(make_wire(m, plan)))),
                             point<T, 3>{0., 0., 1.})).shape).front();

    // the faces of a flank: those whose vertices are all at the distance r
    // from the bend (on a leg or on the arc)
    auto flank = [&](T r) {
        std::vector<FaceId> faces;
        for (auto f : explore<FaceId>(m, wall))
            if (std::ranges::all_of(explore<VertexId>(m, f), [&](VertexId v) {
                    const auto &p = m.vertex(v).pnt;
                    return (std::abs(p[1] + r) < 1e-9 && p[0] <= 1e-9) ||
                           (std::abs(p[0] - r) < 1e-9 && p[1] >= -1e-9) ||
                           std::abs(std::hypot(p[0], p[1]) - r) < 1e-9;
                }))
                faces.push_back(f);
        return faces;
    };
    const std::vector<FaceId> inner = flank(rho), outer = flank(ro);
    const FaceId top = face_at_height(m, wall, 1.);
    CHECK(inner.size() == 3);           // a plane, a quarter cylinder, a plane
    CHECK(outer.size() == 3);

    const auto rounded = fillet_full_round(m, wall, inner, std::vector{top}, outer);
    REQUIRE(rounded.has_value());
    CHECK(check(m, *rounded).ok());
    CHECK(explore<FaceId>(m, *rounded).size() == 12);   // 2 half cylinders, a torus
    // the section 2 r^2 (1 - pi/4), r = w/2, along the middle line of the wall
    const T r = w / 2., given = 2. * L * w + pi / 4. * (ro * ro - rho * rho);
    const T taken = 2. * r * r * (1. - pi / 4.) * (2. * L + (rho + r) * pi / 2.);
    CHECK(given - signed_volume(m, m.solid(*rounded).outer, 512) ==
          doctest::Approx(taken).epsilon(1e-8));

    // a set given in part: refused, the faces to add named, set by set
    const auto before = counts(m);
    const auto part = fillet_full_round(m, wall, std::vector{inner[0]},
                                        std::vector{top}, outer);
    REQUIRE_FALSE(part.has_value());
    CHECK(part.error().code == BuildErrc::NonGeneric);
    CHECK(part.error().message.find("add to faces1") != std::string::npos);
    CHECK(part.error().shapes.size() == 2);       // inner[1] and inner[2]
    CHECK(counts(m) == before);
    // [/full_round_sets]
    CHECK(std::abs(taken - 0.159972133404) < 1e-12);
    CHECK(std::ranges::count_if(explore<FaceId>(m, *rounded), [&](FaceId f) {
              return dynamic_cast<const ToroidalSurface<T> *>(
                         m.face(f).surface.get()) != nullptr;
          }) == 1);
    for (const ShapeId &f : part.error().shapes)
        CHECK(std::ranges::find(inner, std::get<FaceId>(f)) != inner.end());
}

TEST_CASE("full round round a loop in C++")
{
    // [full_round_loop]
    Model<T> m;
    // a wall 0.3 thick and 1 high whose edge is a stadium: runs of 2 between
    // half circles round (-+1, 0), its flanks at 0.6 and 0.9 from them
    const T L = 2., rho = 0.6, w = 0.3;
    const point<T, 3> Z{0., 0., 1.}, X{1., 0., 0.};
    auto stadium = [&](T r) {
        auto half = [&](T cx, T a1) {
            return unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(
                                           r, r, ax2<T, 3>{{{cx, 0., 0.}, Z, X}}, a1, a1 + pi)));
        };
        return unwrap(make_wire(m, std::vector{
            unwrap(make_edge(m, point<T, 3>{-L / 2., -r, 0.}, point<T, 3>{L / 2., -r, 0.})),
            half(L / 2., -pi / 2.),
            unwrap(make_edge(m, point<T, 3>{L / 2., r, 0.}, point<T, 3>{-L / 2., r, 0.})),
            half(-L / 2., pi / 2.)}));
    };
    const auto base = std::make_shared<Plane<T>>(
        ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.});
    const auto ring = unwrap(make_face(m, base, stadium(rho + w), std::vector{stadium(rho)}));
    const auto wall = explore<SolidId>(
        m, unwrap(make_prism(m, ring, point<T, 3>{0., 0., 1.})).shape).front();

    // one face of each set picked: a plane of each flank, the top
    auto plane_at = [&](T y) {
        for (auto f : explore<FaceId>(m, wall))
            if (std::ranges::all_of(explore<VertexId>(m, f), [&](VertexId v) {
                    return std::abs(m.vertex(v).pnt[1] - y) < 1e-9;
                }))
                return f;
        return FaceId{};
    };
    const FaceId top = face_at_height(m, wall, 1.);
    const auto sets = full_round_sets(m, wall, std::vector{plane_at(-rho)},
                                      std::vector{top}, std::vector{plane_at(-rho - w)});
    REQUIRE(sets.has_value());
    const auto &[inner, middle, outer] = *sets;   // the faces given first
    CHECK(inner.size() == 4);                     // two planes, two half cylinders
    CHECK(outer.size() == 4);

    const auto rounded = fillet_full_round(m, wall, inner, middle, outer);
    REQUIRE(rounded.has_value());
    CHECK(check(m, *rounded).ok());
    CHECK(explore<FaceId>(m, *rounded).size() == 13);  // 2 half cylinders, 2 half tori
    // the section r^2 (2 - pi/2), r = w/2, along the middle line of the wall
    const T r = w / 2., given = 2. * L * w + pi * ((rho + w) * (rho + w) - rho * rho);
    const T taken = r * r * (2. - pi / 2.) * (2. * L + 2. * pi * (rho + r));
    CHECK(std::abs(given - signed_volume(m, m.solid(*rounded).outer, 512) - taken) < 1e-9);

    // the geometry alone, one EdgeBlend per piece in the order of the chain
    const auto pieces = full_round_geometry(m, wall, inner, middle, outer);
    REQUIRE(pieces.has_value());
    CHECK(pieces->size() == 4);
    // [/full_round_loop]
    CHECK(std::abs(taken - 0.084136260437) < 1e-12);
    CHECK(inner.front() == plane_at(-rho));
    CHECK(std::ranges::count_if(*pieces, [](const EdgeBlend<T> &g) {
              return dynamic_cast<const ToroidalSurface<T> *>(g.surface.get()) != nullptr;
          }) == 2);
}

TEST_CASE("cooperative stop in C++")
{
    // [stop]
    Model<T> m;
    const auto block = box(m, 2., 2., 1.);
    const auto peg = cylinder(m, {1., 1., 0.5}, 0.5, 1.5);
    const auto before = counts(m);

    // what a Cancel button sets, from the thread of the interface
    std::stop_source cancel;
    BooleanOptions<T> opts;
    opts.stop = [t = cancel.get_token()] { return t.stop_requested(); };
    cancel.request_stop();
    const auto stopped = fuse(m, block, peg, opts);
    REQUIRE_FALSE(stopped.has_value());
    CHECK(stopped.error().code == BuildErrc::Cancelled);
    CHECK(stopped.error().message == "boolean: stopped on request");
    CHECK(counts(m) == before);                     // the model as it was
    // [/stop]

    // [stop_count]
    // the stop points of a fillet: asked a few times, the third time true
    const auto corner = edge_between(m, block, {2., 2., 0.}, {2., 2., 1.});
    const Model<T> taken_before = m;
    int calls = 0;
    FilletOptions<T> fo;
    fo.stop = [&calls] { return ++calls == 3; };
    const auto rounded = fillet(m, block, std::vector{corner}, 0.3, fo);
    REQUIRE_FALSE(rounded.has_value());
    CHECK(rounded.error().code == BuildErrc::Cancelled);
    CHECK(calls == 3);
    // a callback that throws counts as a request to stop
    fo.stop = []() -> bool { throw std::runtime_error{"lost"}; };
    CHECK(fillet(m, block, std::vector{corner}, 0.3, fo).error().code ==
          BuildErrc::Cancelled);
    CHECK(counts(m) == before);
    // the same live entities; the entries added then erased are kept, dead
    CHECK_FALSE(equal(m, taken_before));
    auto now = m, then = taken_before;
    (void)now.compact();
    (void)then.compact();
    CHECK(equal(now, then));
    // [/stop_count]

    // [stop_thread]
    // the operation in a worker thread, stopped by the thread that owns it
    std::jthread worker{[&m, block, peg](std::stop_token token) {
        BooleanOptions<T> o;
        o.stop = [token] { return token.stop_requested(); };
        const auto r = cut(m, block, peg, o);
        // done, or stopped with the model as it was
        CHECK((r.has_value() || r.error().code == BuildErrc::Cancelled));
    }};
    worker.request_stop();   // the destructor of a jthread asks it too
    worker.join();
    // [/stop_thread]
    CHECK(check(m, block).ok());
}
