// The example of the chapter "Getting started" in C++: a plate, drilled, its
// corners rounded, checked, measured, meshed, written to STEP and STL, read
// back. Shown in docs/sources/brep/guide/12_cpp.md; built and run by the test
// target tests_doc_examples.

// [includes]
#include <gbs-brep/brep>        // the BREP kernel: Model, builders, operations
#include <gbs-io/mesh_writer.h> // STL and OBJ files of a mesh (gbs::io)
#include <gbs-io/step/reader.h> // STEP reading (gbs::step)
#include <gbs-io/step/writer.h> // STEP writing (gbs::step)
// [/includes]

#include <doctest/doctest.h>

#include <array>
#include <filesystem>
#include <memory>
#include <numbers>
#include <vector>

namespace
{
    // [aliases]
    using namespace gbs;       // points, curves, surfaces
    using namespace gbs::brep; // the model, its ids and operations
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    // [/aliases]

    // [plate]
    // The plate [0, l] x [0, w] x [0, h]: a rectangle of the plane z = 0,
    // extruded along z.
    auto plate(Model<T> &m, T l, T w, T h) -> SolidId
    {
        const std::array<point<T, 3>, 4> corners{
            {{0., 0., 0.}, {l, 0., 0.}, {l, w, 0.}, {0., w, 0.}}};
        std::vector<VertexId> v;
        for (const auto &p : corners)
            v.push_back(unwrap(make_vertex(m, p)));
        std::vector<EdgeId> edges;
        for (std::size_t i = 0; i < 4; ++i)
            edges.push_back(unwrap(make_edge(m, v[i], v[(i + 1) % 4])));
        const auto wire = unwrap(make_wire(m, edges));
        // the plane z = 0: its frame {origin, normal, x direction}, then
        // the bounds of its parameters (u, v)
        const auto plane = std::make_shared<Plane<T>>(
            ax2<T, 3>{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}},
            std::array<T, 4>{-1., l + 1., -1., w + 1.});
        const auto face = unwrap(make_face(m, plane, wire));
        // a face extruded: a solid
        const auto sweep = unwrap(make_prism(m, face, point<T, 3>{0., 0., h}));
        return explore<SolidId>(m, sweep.shape).front();
    }
    // [/plate]

    // [cylinder]
    // The cylinder of axis z standing on the point `base`: a disk extruded
    // along z.
    auto cylinder(Model<T> &m, const point<T, 3> &base, T radius, T height)
        -> SolidId
    {
        const ax2<T, 3> frame{{base, {0., 0., 1.}, {1., 0., 0.}}};
        const auto circle =
            std::make_shared<EllipseCurve<T>>(radius, radius, frame);
        // a closed edge: it starts and ends at the vertex v
        const auto v = unwrap(make_vertex(m, circle->value(0.)));
        const auto edge = unwrap(make_edge(m, circle, 0., 2. * pi, v, v));
        const T r = 2. * radius;
        const auto disk = unwrap(make_face(
            m, std::make_shared<Plane<T>>(frame, std::array<T, 4>{-r, r, -r, r}),
            unwrap(make_wire(m, std::vector<EdgeId>{edge}))));
        const auto sweep =
            unwrap(make_prism(m, disk, point<T, 3>{0., 0., height}));
        return explore<SolidId>(m, sweep.shape).front();
    }
    // [/cylinder]

    // [corner_edges]
    // The vertical edges of `solid` at the corners of [0, l] x [0, w].
    auto corner_edges(const Model<T> &m, SolidId solid, T l, T w)
        -> std::vector<EdgeId>
    {
        auto at_corner = [&](const point<T, 3> &p) {
            return (p[0] == 0. || p[0] == l) && (p[1] == 0. || p[1] == w);
        };
        std::vector<EdgeId> found;
        for (auto e : explore<EdgeId>(m, solid))
        {
            const auto &a = m.vertex(m.edge(e).v1).pnt;
            const auto &b = m.vertex(m.edge(e).v2).pnt;
            if (a[0] == b[0] && a[1] == b[1] && at_corner(a))
                found.push_back(e);
        }
        return found;
    }
    // [/corner_edges]

    // the volume of the part: the plate, minus the hole, minus the four
    // corners cut off by the fillets
    constexpr T exact_volume =
        (4. * 3. - pi * 0.6 * 0.6 - 4. * (1. - pi / 4.) * 0.4 * 0.4) * 0.5;
}

TEST_CASE("getting started in C++")
{
    namespace fs = std::filesystem;
    const auto dir = fs::temp_directory_path() / "gbs_doc_cpp_getting_started";
    fs::create_directories(dir);

    // [model]
    Model<T> m;
    const auto p = plate(m, 4., 3., 0.5);
    CHECK(check(m, p).ok());                   // a valid solid
    CHECK(signed_volume(m, m.solid(p).outer) == doctest::Approx(6.));
    // [/model]
    CHECK(signed_volume(m, m.solid(p).outer) ==
          doctest::Approx(6.).epsilon(1e-12));

    // [cut]
    // the tool is longer than the plate is thick
    const auto tool = cylinder(m, {2., 1.5, -0.5}, 0.6, 1.5);
    const auto drilling = cut(m, p, tool);   // p minus tool; both are kept
    REQUIRE(drilling.has_value());
    CHECK(drilling->solids.size() == 1);
    const auto drilled = drilling->solids.front();
    CHECK(explore<FaceId>(m, drilled).size() == 7);
    // [/cut]

    // [fillet]
    const auto edges = corner_edges(m, drilled, 4., 3.);
    const auto part = unwrap(fillet(m, drilled, edges, 0.4)); // a new solid
    CHECK(check(m, part).ok());
    CHECK(explore<FaceId>(m, part).size() == 11);
    const T volume_128 = signed_volume(m, m.solid(part).outer, 128);
    CHECK(volume_128 == doctest::Approx(5.365840734));
    // [/fillet]
    CHECK(edges.size() == 4);
    CHECK(volume_128 == doctest::Approx(exact_volume).epsilon(1e-8));

    // [error]
    const auto before = m.count(ShapeType::Face);
    const auto refused = fillet(m, drilled, edges, 1.6);
    REQUIRE_FALSE(refused.has_value());
    CHECK(refused.error().code == BuildErrc::NonGeneric);
    CHECK(m.count(ShapeType::Face) == before); // the model is as it was
    // [/error]
    CHECK(refused.error().message ==
          "fillet: a blend wider than a face at an end of its edge");
    // one corner alone takes that radius: nothing overlaps
    CHECK(fillet(m, drilled, std::vector{edges.front()}, 1.6).has_value());

    // [mesh]
    const auto meshed = mesh(m, part, MeshOptions<T>{.deflection = 0.005});
    REQUIRE(meshed.has_value());
    CHECK(open_sides(*meshed) == 0);              // a closed mesh
    CHECK(volume(*meshed) == doctest::Approx(5.36584).epsilon(1e-4));
    // [/mesh]
    CHECK(meshed->folded.empty());
    CHECK(volume(*meshed) == doctest::Approx(exact_volume).epsilon(1e-4));

    // [export]
    const auto step_path = dir / "plate.stp";
    const auto written = gbs::step::write_step_file(m, part, step_path);
    REQUIRE(written.has_value());                 // AP214 by default
    CHECK(written->solids == 1);
    CHECK(written->faces == 11);
    const auto stl = gbs::io::write_stl_file(*meshed, dir / "plate.stl");
    CHECK(stl.has_value());                       // binary STL
    // [/export]
    CHECK(fs::file_size(dir / "plate.stl") ==
          84 + 50 * meshed->triangles.size());

    // [read]
    Model<T> other;
    const auto read = gbs::step::read_step_file(other, step_path);
    REQUIRE(read.has_value());
    CHECK(read->report.solids == 1);
    CHECK(read->report.faces == 11);
    CHECK(read->report.check.ok());
    const auto copy = explore<SolidId>(other, read->root).front();
    const T read_volume = signed_volume(other, other.solid(copy).outer, 128);
    // [/read]
    CHECK(read_volume == doctest::Approx(exact_volume).epsilon(1e-8));

    std::error_code ignored;          // (a file still held, on Windows: left)
    fs::remove_all(dir, ignored);
}
