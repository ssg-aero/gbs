// The model, its typed ids, the results of the builders and the exceptions,
// in C++. Shown in docs/sources/brep/guide/12_cpp.md; built and run by the
// test target tests_doc_examples.

#include <gbs-brep/brep>

#include <doctest/doctest.h>

#include <array>
#include <memory>
#include <string>
#include <type_traits>
#include <unordered_set>
#include <variant>
#include <vector>

namespace
{
    using namespace gbs;
    using namespace gbs::brep;
    using T = double;

    // [ids]
    // an id names an entity of one kind: the kinds do not mix
    static_assert(!std::is_convertible_v<EdgeId, FaceId>);
    // ShapeId holds an id of any kind, for the functions that take any shape
    static_assert(std::is_convertible_v<FaceId, ShapeId>);
    // ids are hashable: they key the unordered containers
    static_assert(std::is_default_constructible_v<std::hash<SolidId>>);
    // [/ids]

    // The square [0, a] x [0, a] of the plane z = 0, as a face.
    auto square(Model<T> &m, T a) -> FaceId
    {
        const std::vector<point<T, 3>> p{
            {0., 0., 0.}, {a, 0., 0.}, {a, a, 0.}, {0., a, 0.}};
        std::vector<EdgeId> edges;
        for (std::size_t i = 0; i < 4; ++i)
            edges.push_back(unwrap(make_edge(m, p[i], p[(i + 1) % 4])));
        const auto plane = std::make_shared<Plane<T>>(
            ax2<T, 3>{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}},
            std::array<T, 4>{-1., a + 1., -1., a + 1.});
        return unwrap(make_face(m, plane, unwrap(make_wire(m, edges))));
    }
}

TEST_CASE("model and ids in C++")
{
    // [model]
    Model<T> m;                       // T: the floating-point type
    const auto v1 = unwrap(make_vertex(m, {0., 0., 0.}));
    const auto v2 = unwrap(make_vertex(m, {1., 0., 0.}));
    const auto e = unwrap(make_edge(m, v1, v2));
    CHECK(m.edge(e).v1 == v1);        // the entity of an id: a reference
    CHECK(m.vertex(v2).pnt == point<T, 3>{1., 0., 0.});
    CHECK(m.count(ShapeType::Edge) == 1);
    const ShapeId any = e;            // an id of any kind
    CHECK(shape_type(any) == ShapeType::Edge);
    CHECK(std::get<EdgeId>(any) == e);
    std::unordered_set<VertexId> ends{m.edge(e).v1, m.edge(e).v2};
    CHECK(ends.size() == 2);
    // [/model]
}

TEST_CASE("results and errors in C++")
{
    Model<T> m;
    // [result]
    // two edges that do not meet: no wire
    const auto a = unwrap(make_edge(m, {0., 0., 0.}, {1., 0., 0.}));
    const auto b = unwrap(make_edge(m, {0., 1., 0.}, {1., 1., 0.}));
    const BuildResult<WireId> w = make_wire(m, std::vector<EdgeId>{a, b});
    REQUIRE_FALSE(w.has_value());
    const BuildError &error = w.error();
    CHECK(error.code == BuildErrc::Disconnected);
    CHECK(std::string(to_string(error.code)) == "disconnected");
    CHECK(m.count(ShapeType::Wire) == 0);   // the model is as it was
    // [/result]
    CHECK(!error.message.empty());

    // [and_then]
    // a chain of builders: the first error stops it and is the result
    const auto plane = std::make_shared<Plane<T>>(
        ax2<T, 3>{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}},
        std::array<T, 4>{-1., 2., -1., 2.});
    auto to_wire = [&](EdgeId x) { return make_wire(m, std::vector{x}); };
    auto to_face = [&](WireId x) { return make_face(m, plane, x); };
    const auto face = make_edge(m, {0., 0., 0.}, {1., 0., 0.})
                          .and_then(to_wire)   // an open wire
                          .and_then(to_face);  // refused
    CHECK(face.error().code == BuildErrc::WireNotClosed);
    // [/and_then]

    // [unwrap]
    try
    {
        const auto wire = unwrap(make_wire(m, std::vector{a, b}));
        FAIL("unwrap gave the wire " << wire.index);
    }
    catch (const BuildFailure &failure)   // a BRepError
    {
        CHECK(failure.error().code == BuildErrc::Disconnected);
        CHECK(std::string(failure.what()).starts_with("brep: disconnected"));
    }
    // [/unwrap]

    // [dead_id]
    m.erase(b);                                // b is dead
    CHECK_FALSE(m.alive(b));
    CHECK_THROWS_AS((void)m.edge(b), BuildFailure);   // InvalidId
    CHECK_THROWS_AS((void)m.face(FaceId{}), BRepError); // an invalid id
    // [/dead_id]
    try
    {
        (void)m.edge(b);
    }
    catch (const BuildFailure &failure)
    {
        CHECK(failure.error().code == BuildErrc::InvalidId);
    }
}

TEST_CASE("classification in C++")
{
    Model<T> m;
    const auto f = square(m, 2.);
    const auto s = explore<SolidId>(
        m, unwrap(make_prism(m, f, point<T, 3>{0., 0., 1.})).shape).front();
    // [classify]
    // a point against a solid, parameters (u, v) against a face
    CHECK(classify(m, s, point<T, 3>{1., 1., 0.5}) == Location::In);
    CHECK(classify(m, s, point<T, 3>{3., 1., 0.5}) == Location::Out);
    CHECK(classify(m, s, point<T, 3>{2., 1., 0.5}) == Location::On);
    CHECK(classify(m, f, point<T, 2>{1., 1.}) == Location::In);
    // [/classify]
}
