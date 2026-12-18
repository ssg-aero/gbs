// Meshing and STL (chapter 10), STEP reading and writing (chapter 11), in
// C++. Shown in docs/sources/brep/guide/12_cpp.md; built and run by the test
// target tests_doc_examples.

#include <gbs-brep/brep>
#include <gbs-io/mesh_writer.h>
#include <gbs-io/stl.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>

#include <doctest/doctest.h>

#include <filesystem>
#include <numbers>
#include <set>
#include <string>
#include <variant>
#include <vector>

namespace
{
    using namespace gbs;
    using namespace gbs::brep;
    using T = double;
    constexpr T pi = std::numbers::pi_v<T>;
    namespace fs = std::filesystem;

    // the STEP files of the tests (tests/in/step)
    const fs::path step_dir = fs::path(GBS_TESTS_IN_DIR) / "step";

    auto volume_of(const Model<T> &m, const ShapeId &shape) -> T
    {
        return signed_volume(m, m.solid(std::get<SolidId>(shape)).outer, 128);
    }
}

TEST_CASE("STEP files in C++")
{
    // [read]
    // a cylinder of radius 5 and height 10 mm
    Model<T> m;
    const auto read = gbs::step::read_step_file(m, step_dir / "cylinder.stp");
    REQUIRE(read.has_value());
    const auto &report = read->report;
    CHECK(report.length_unit == "MILLI METRE");
    CHECK(report.solids == 1);
    CHECK(report.faces == 3);                // two disks and the side
    CHECK(report.failed.empty());            // every entity read
    CHECK(report.check.ok());                // check() of what was read
    CHECK(std::holds_alternative<SolidId>(read->root));
    CHECK(volume_of(m, read->root) == doctest::Approx(pi * 25. * 10.));
    // [/read]

    // [write]
    // the solid written again, as text: AP242 instead of AP214
    gbs::step::StepWriteOptions options;
    options.schema = "AP242";
    const auto written = gbs::step::write_step(m, read->root, options);
    REQUIRE(written.has_value());
    const auto &[text, written_report] = *written;
    CHECK(written_report.faces == 3);
    CHECK(text.starts_with("ISO-10303-21;"));
    // and read back from the text
    Model<T> other;
    const auto again = gbs::step::read_step(other, text);
    REQUIRE(again.has_value());
    CHECK(again->report.faces == 3);
    CHECK(volume_of(other, again->root) ==
          doctest::Approx(volume_of(m, read->root)));
    // [/write]

    // [partial]
    // a box whose top face lies on a surface the reader does not support
    const auto file = step_dir / "box_unsupported_face.stp";
    Model<T> partial;
    const auto five = gbs::step::read_step_file(partial, file);
    REQUIRE(five.has_value());                       // read in part:
    CHECK(std::holds_alternative<ShellId>(five->root)); // a shell, no solid
    CHECK(five->report.faces == 5);
    CHECK(five->report.failed.size() == 2);          // the face, the solid
    // strict: the first failure fails the reading
    Model<T> strict;
    const auto none = gbs::step::read_step_file(strict, file, {.strict = true});
    REQUIRE_FALSE(none.has_value());
    CHECK(none.error().code == BuildErrc::UnsupportedEntity);
    CHECK(strict.empty());                           // the model unchanged
    // [/partial]

    // [missing]
    const auto missing =
        gbs::step::read_step_file(strict, step_dir / "no_such_file.stp");
    CHECK(missing.error().code == BuildErrc::InvalidFile);
    // [/missing]
}

TEST_CASE("meshes and STL in C++")
{
    const auto dir = fs::temp_directory_path() / "gbs_doc_cpp_mesh";
    fs::create_directories(dir);
    Model<T> m;
    const auto root = unwrap(
        gbs::step::read_step_file(m, step_dir / "cylinder.stp")).root;

    // [mesh]
    // at most 0.01 mm from the surfaces, sides turning by 0.2 rad at most
    const MeshOptions<T> options{.deflection = 0.01, .angle = 0.2};
    const auto meshed = mesh(m, root, options);
    REQUIRE(meshed.has_value());
    const Mesh<T> &tri = *meshed;
    CHECK(tri.faces.size() == 3);           // the triangles of each face
    CHECK(tri.incomplete.empty());          // no face left unrefined
    CHECK(tri.folded.empty());              // no triangle turned over
    CHECK(open_sides(tri) == 0);            // closed: the faces share
                                            // their points on the edges
    // the triangles inside the side: 0.2 % of the volume short
    CHECK(volume(tri) == doctest::Approx(pi * 250.).epsilon(2e-3));
    CHECK(volume(tri) < pi * 250.);
    // [/mesh]

    // [stl]
    // binary STL: an 84-byte header, then 50 bytes per triangle
    const auto stl = dir / "cylinder.stl";
    REQUIRE(gbs::io::write_stl_file(tri, stl).has_value());
    CHECK(fs::file_size(stl) == 84 + 50 * tri.triangles.size());
    // ASCII STL, as text
    const std::string ascii = gbs::io::write_stl(tri, false, "cylinder");
    CHECK(ascii.starts_with("solid cylinder"));
    // OBJ: the vertices once, the normals of the surfaces, a group per face
    REQUIRE(gbs::io::write_obj_file(tri, dir / "cylinder.obj").has_value());
    // [/stl]

    std::error_code ignored;          // (a file still held, on Windows: left)
    fs::remove_all(dir, ignored);
}

TEST_CASE("STL files in zones in C++")
{
    const auto dir = fs::temp_directory_path() / "gbs_doc_cpp_stl";
    fs::create_directories(dir);

    // [stl-zones]
    // a pipe elbow: a quarter of a torus closed by two discs
    Model<T> m;
    const auto duct = unwrap(
        gbs::step::read_step_file(m, step_dir / "torus_elbow.stp")).root;
    std::vector<FaceId> ends;
    for (const auto f : explore<FaceId>(m, duct))
        if (dynamic_cast<const Plane<T> *>(m.face(f).surface.get()))
            ends.push_back(f);
    REQUIRE(ends.size() == 2);
    m.setName(ends[0], "inlet");
    m.setName(ends[1], "outlet");              // the torus without a name
    const auto tri = unwrap(mesh(m, duct));
    // the triangles grouped by the names of their faces, the vertices unchanged
    const auto zoned = gbs::io::stl_zones(m, tri, "wall");
    CHECK(zoned.zones.size() == 3);
    CHECK(zoned.zones[0].name == "wall");       // the order of their first face

    // ASCII: a solid block per zone; throws on a fault
    const auto path = dir / "duct.stl";
    gbs::io::write_stl_file(zoned.mesh, path, zoned.zones, {.binary = false});
    const auto back = gbs::io::read_stl_file(path);
    CHECK(back.zones == zoned.zones);           // names, firsts and counts
    CHECK(back.report.open_sides == 0);         // closed: the zones meet
    CHECK(back.report.non_manifold == 0);       // node to node
    CHECK(back.report.borders ==                // 32 sides round each end
          std::vector<gbs::io::StlBorder>{{0, 1, 32}, {0, 2, 32}});
    // [/stl-zones]

    // [stl-binary]
    // binary: single precision; faithful while no vertex is merged
    std::size_t dropped{}, merged{};
    const auto bytes = gbs::io::write_stl(
        zoned.mesh, zoned.zones,
        {.attribute_zones = true, .dropped = &dropped, .merged = &merged});
    CHECK(dropped == 0);
    CHECK(merged == 0);
    const auto tagged = gbs::io::read_stl(bytes, {.attribute_zones = true});
    CHECK(tagged.zones[1].name == "zone1");     // the names are lost
    CHECK(tagged.report.borders == back.report.borders);
    // [/stl-binary]

    // [stl-error]
    try
    {
        (void)gbs::io::read_stl(std::string_view{bytes}.substr(0, 100));
        FAIL("read");
    }
    catch (const gbs::io::StlError &e)   // the line (ASCII) or the byte
    {
        CHECK(e.reason().starts_with("neither ASCII"));
    }
    // [/stl-error]

    std::error_code ignored;
    fs::remove_all(dir, ignored);
}
