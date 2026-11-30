// Booleans and sections (chapter 6), fillets and chamfers (chapter 8), and
// the cooperative stop of the long operations, in C++. Shown in docs/sources/brep/guide/12_cpp.md; built and run by the test
// target tests_doc_examples.

#include <gbs-brep/brep>

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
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
