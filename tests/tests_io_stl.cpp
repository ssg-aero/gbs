#include <gbs-io/stl.h> // first: it compiles alone

#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-io/mesh_writer.h>
#include <gbs-io/step/reader.h>

#include <array>
#include <bit>
#include <clocale>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <string>
#include <string_view>
#include <vector>

using namespace gbs;
using namespace gbs::io;
namespace fs = std::filesystem;

namespace
{
    /// The StlError of bytes, or a failure if they read.
    template <typename T = double>
    auto refusal(std::string_view bytes, StlReadOptions o = {}) -> StlError
    {
        try
        {
            (void)read_stl<T>(bytes, o, "test.stl");
        }
        catch (const StlError &e)
        {
            return e;
        }
        FAIL_CHECK("read, not refused");
        return StlError{"", 0, 0, ""};
    }

    /// The message of the std::invalid_argument of a write, empty if it writes.
    template <typename T>
    auto write_refusal(const PolygonMesh<T> &m, std::vector<StlZone> zones = {}, StlWriteOptions o = {}) -> std::string
    {
        try
        {
            (void)write_stl(m, zones, o);
        }
        catch (const std::invalid_argument &e)
        {
            return e.what();
        }
        return {};
    }

    /// The locale of the numbers of the process, put back on leaving.
    struct NumericLocale
    {
        std::string saved = std::setlocale(LC_NUMERIC, nullptr);
        ~NumericLocale() { std::setlocale(LC_NUMERIC, saved.c_str()); }
    };

    /// A temporary directory of its own, removed on leaving.
    struct TempDir
    {
        fs::path path;
        TempDir()
        {
            std::random_device r;
            path = fs::temp_directory_path() / ("gbs_tests_io_stl_" + std::to_string(r()) + std::to_string(r()));
            fs::create_directories(path);
        }
        ~TempDir()
        {
            std::error_code e;
            fs::remove_all(path, e);
        }
    };

    /// A tetrahedron facing outwards: A B C D at the origin and on the axes.
    template <typename T = double>
    auto tetrahedron() -> PolygonMesh<T>
    {
        PolygonMesh<T> m;
        m.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        m.faces = Polygons{{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};
        return m;
    }

    /// The bits of a point, for sets of nodes compared exactly.
    template <typename T>
    auto key(const point<T, 3> &p)
    {
        using U = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;
        return std::array<U, 3>{std::bit_cast<U>(p[0]), std::bit_cast<U>(p[1]), std::bit_cast<U>(p[2])};
    }

    /// For each two zones, the nodes of their common sides (exact) and the number of those sides.
    template <typename T>
    auto common_nodes(const PolygonMesh<T> &m, const std::vector<StlZone> &zones)
    {
        std::vector<std::uint32_t> zone_of(m.faces.size());
        for (std::uint32_t z = 0; z < zones.size(); ++z)
            for (std::uint32_t k = zones[z].first; k < zones[z].first + zones[z].count; ++k)
                zone_of[k] = z;
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::vector<std::uint32_t>> sides; // undirected side -> zones
        for (std::size_t k = 0; k < m.faces.size(); ++k)
        {
            const auto f = m.faces[k];
            for (std::size_t c = 0; c < 3; ++c)
                sides[{std::min(f[c], f[(c + 1) % 3]), std::max(f[c], f[(c + 1) % 3])}].push_back(zone_of[k]);
        }
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::pair<std::set<decltype(key(m.vertices[0]))>, std::size_t>> out;
        for (const auto &[s, z] : sides)
            if (z.size() == 2 && z[0] != z[1])
            {
                auto &[nodes, n] = out[{std::min(z[0], z[1]), std::max(z[0], z[1])}];
                nodes.insert(key(m.vertices[s.first]));
                nodes.insert(key(m.vertices[s.second]));
                ++n;
            }
        return out;
    }

    /// The same mesh, its vertices in single precision.
    auto as_float(const PolygonMesh<double> &m) -> PolygonMesh<float>
    {
        PolygonMesh<float> f;
        for (const auto &p : m.vertices)
            f.vertices.push_back({float(p[0]), float(p[1]), float(p[2])});
        f.faces = m.faces;
        return f;
    }

    /// A closed sphere of radius r about c, facing outwards: n around, m from pole to pole.
    auto sphere(point<double, 3> c, double r, std::uint32_t n, std::uint32_t m) -> PolygonMesh<double>
    {
        const double pi = std::acos(-1.);
        PolygonMesh<double> s;
        s.vertices.push_back({c[0], c[1], c[2] - r}); // south pole, 0
        for (std::uint32_t j = 1; j < m; ++j)
            for (std::uint32_t i = 0; i < n; ++i)
            {
                const double v = -pi / 2 + pi * j / m, u = 2 * pi * i / n;
                s.vertices.push_back({c[0] + r * std::cos(v) * std::cos(u), c[1] + r * std::cos(v) * std::sin(u), c[2] + r * std::sin(v)});
            }
        s.vertices.push_back({c[0], c[1], c[2] + r}); // north pole
        const auto north = static_cast<std::uint32_t>(s.vertices.size() - 1);
        const auto at = [&](std::uint32_t j, std::uint32_t i) { return 1 + (j - 1) * n + i % n; };
        for (std::uint32_t i = 0; i < n; ++i)
        {
            s.faces.push_back({0, at(1, i + 1), at(1, i)});
            for (std::uint32_t j = 1; j + 1 < m; ++j)
            {
                s.faces.push_back({at(j, i), at(j, i + 1), at(j + 1, i + 1)});
                s.faces.push_back({at(j, i), at(j + 1, i + 1), at(j + 1, i)});
            }
            s.faces.push_back({at(m - 1, i), at(m - 1, i + 1), north});
        }
        return s;
    }

    /// The corners of each face, in order: a mesh whatever the numbering of its vertices.
    template <typename T>
    auto soup(const PolygonMesh<T> &m)
    {
        std::vector<std::array<decltype(key(m.vertices[0])), 3>> s;
        for (const auto f : m.faces)
            s.push_back({key(m.vertices[f[0]]), key(m.vertices[f[1]]), key(m.vertices[f[2]])});
        return s;
    }
}

// The scenario of the design note: a cylinder, its two ends named, its side not, written in
// zones in ASCII and in binary with attributes, read back closed, the nodes along the edges
// common to two zones the same to the bit on either side.
TEST(io_stl, zones_meet_node_to_node)
{
    using T = double;
    brep::Model<T> m;
    const auto root = brep::unwrap(step::read_step_file(m, std::string(GBS_TESTS_IN_DIR) + "/step/cylinder.stp")).root;
    const auto mesh = brep::unwrap(brep::mesh(m, root, brep::MeshOptions<T>{.deflection = 1e-2}));
    ASSERT_EQ(mesh.faces.size(), 3u);
    ASSERT_EQ(brep::open_sides(mesh), 0u);
    m.setName(mesh.faces[0].face, "inlet");
    m.setName(mesh.faces[1].face, "outlet");
    const auto zoned = stl_zones(m, mesh, "wall");
    ASSERT_EQ(zoned.zones.size(), 3u);
    EXPECT_EQ(zoned.zones[0].name, "inlet");
    EXPECT_EQ(zoned.zones[1].name, "outlet");
    EXPECT_EQ(zoned.zones[2].name, "wall");
    EXPECT_EQ(zoned.mesh.vertices.size(), mesh.vertices.size());
    EXPECT_EQ(zoned.mesh.faces.size(), mesh.triangles.size());
    const auto before = common_nodes(zoned.mesh, zoned.zones);
    ASSERT_EQ(before.size(), 2u); // the side meets each end along a circle; the ends do not meet
    const auto check = [&](const auto &back, bool names) {
        ASSERT_EQ(back.zones.size(), 3u);
        for (std::size_t z = 0; z < 3; ++z)
        {
            EXPECT_EQ(back.zones[z].first, zoned.zones[z].first);
            EXPECT_EQ(back.zones[z].count, zoned.zones[z].count);
            if (names)
                EXPECT_EQ(back.zones[z].name, zoned.zones[z].name);
        }
        EXPECT_EQ(back.report.open_sides, 0u);
        EXPECT_EQ(back.report.non_manifold, 0u);
        EXPECT_EQ(back.report.degenerate, 0u);
        EXPECT_EQ(back.report.flipped, 0u);
        ASSERT_EQ(back.report.borders.size(), before.size());
        const auto after = common_nodes(back.mesh, back.zones);
        std::size_t k = 0;
        for (const auto &[ab, nodes] : before)
        {
            EXPECT_EQ(back.report.borders[k].a, ab.first);
            EXPECT_EQ(back.report.borders[k].b, ab.second);
            EXPECT_EQ(back.report.borders[k].sides, nodes.second);
            ++k;
        }
        return after;
    };
    // ASCII: the nodes exact
    {
        const auto text = write_stl(zoned.mesh, zoned.zones, {.binary = false});
        const auto back = read_stl(text);
        EXPECT_FALSE(back.report.binary);
        const auto after = check(back, true);
        EXPECT_EQ(after, before);
        EXPECT_EQ(back.mesh.vertices.size(), mesh.vertices.size());
    }
    // binary with the zones in the attributes: the nodes those of the mesh in single precision
    {
        const auto bytes = write_stl(zoned.mesh, zoned.zones, {.binary = true, .attribute_zones = true});
        const auto back = read_stl<float>(bytes, {.attribute_zones = true});
        EXPECT_TRUE(back.report.binary);
        EXPECT_EQ(back.zones[0].name, "zone0");
        EXPECT_EQ(back.zones[2].name, "zone2");
        const auto after = check(back, false);
        EXPECT_EQ(after, common_nodes(as_float(zoned.mesh), zoned.zones));
        // without the option, one zone; the attributes counted, not read
        const auto one = read_stl(bytes);
        ASSERT_EQ(one.zones.size(), 1u);
        EXPECT_EQ(one.zones[0].count, zoned.mesh.faces.size());
        EXPECT_EQ(one.report.attributes, zoned.zones[1].count + zoned.zones[2].count);
        EXPECT_EQ(one.report.open_sides, 0u);
    }
    // the BREP writer as before: one solid, the same triangles
    {
        const auto back = read_stl(write_stl(mesh, false, "cylinder"));
        ASSERT_EQ(back.zones.size(), 1u);
        EXPECT_EQ(back.zones[0].name, "cylinder");
        EXPECT_EQ(back.mesh.faces.size(), mesh.triangles.size());
        EXPECT_EQ(back.report.open_sides, 0u);
    }
}

TEST(io_stl, round_trip_exact)
{
    std::mt19937 rng{7};
    std::uniform_real_distribution<double> u{-1e3, 1e3};
    // a random triangle soup in single precision: binary and ASCII read back to the bit
    PolygonMesh<float> f;
    for (int i = 0; i < 300; ++i)
        f.vertices.push_back({float(u(rng)), float(u(rng)), float(u(rng))});
    std::uniform_int_distribution<std::uint32_t> pick{0, 299};
    for (int k = 0; k < 500; ++k)
    {
        std::uint32_t a = pick(rng), b = pick(rng), c = pick(rng);
        if (a == b || b == c || a == c)
            continue;
        f.faces.push_back({a, b, c});
    }
    for (const bool binary : {true, false})
    {
        const auto bytes = write_stl(f, {}, {.binary = binary, .name = "soup"});
        const auto back = read_stl<float>(bytes);
        EXPECT_EQ(back.report.binary, binary);
        EXPECT_EQ(back.report.facets, f.faces.size());
        EXPECT_EQ(soup(back.mesh), soup(f));
        EXPECT_EQ(write_stl(back.mesh, back.zones, {.binary = binary, .name = "soup"}), bytes);
    }
    // in double precision, ASCII
    PolygonMesh<double> d;
    for (int i = 0; i < 300; ++i)
        d.vertices.push_back({u(rng) / 3, u(rng) / 7, std::ldexp(u(rng), -40)});
    d.faces = f.faces;
    const auto text = write_stl(d, {}, {.binary = false, .name = "soup"});
    const auto back = read_stl(text);
    EXPECT_EQ(soup(back.mesh), soup(d));
    EXPECT_EQ(write_stl(back.mesh, back.zones, {.binary = false}), text);
}

// Two vertices of a shared edge half an ulp of a float apart: the two triangles between them
// squashed in single precision are dropped, the rest stays closed.
TEST(io_stl, single_precision_collapse)
{
    // the tetrahedron, its edge A B cut at M1 and M2 (= M1 in single precision)
    PolygonMesh<double> m;
    const double half_ulp = std::ldexp(1., -25); // of 0.5f: 2^-24 / 2
    m.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0.5, 0, 0}, {0.5 + half_ulp / 2, 0, 0}};
    ASSERT_EQ(float(m.vertices[4][0]), float(m.vertices[5][0]));
    ASSERT_NE(m.vertices[4][0], m.vertices[5][0]);
    // A 0, B 1, C 2, D 3, M1 4, M2 5
    m.faces = Polygons{{2, 1, 5}, {2, 5, 4}, {2, 4, 0}, {3, 0, 4}, {3, 4, 5}, {3, 5, 1}, {1, 2, 3}, {0, 3, 2}};
    std::size_t dropped = 99, merged = 99;
    const auto bytes = write_stl(m, {}, {.binary = true, .dropped = &dropped, .merged = &merged});
    EXPECT_EQ(dropped, 2u);
    EXPECT_EQ(merged, 1u); // M2 written at M1
    EXPECT_EQ(bytes.size(), 84u + 50u * 6u);
    const auto back = read_stl(bytes);
    EXPECT_EQ(back.mesh.faces.size(), 6u);
    EXPECT_EQ(back.mesh.vertices.size(), 5u);
    EXPECT_EQ(back.report.open_sides, 0u);
    EXPECT_EQ(back.report.degenerate, 0u);
    // in ASCII nothing is squashed
    const auto text = write_stl(m, {}, {.binary = false, .name = "t", .dropped = &dropped, .merged = &merged});
    EXPECT_EQ(dropped, 0u);
    EXPECT_EQ(merged, 0u);
    EXPECT_EQ(read_stl(text).mesh.faces.size(), 8u);
    // a small sphere far from the origin: no triangle squashed, but vertices that share none,
    // on either side of the plane x = x0, rounded to the same floats, so one node once read: the
    // binary file has sides of four triangles, still each used once in each sense; counted
    {
        const auto s = sphere({1e4, 0, 0}, 0.01, 40, 20);
        ASSERT_EQ(read_stl(write_stl(s, {}, {.binary = false, .name = "s"})).report.non_manifold, 0u);
        const std::vector<StlZone> halves{{"a", 0, 760}, {"b", 760, 760}};
        ASSERT_EQ(s.faces.size(), 1520u);
        const auto b = write_stl(s, halves, {.binary = true, .attribute_zones = true, .dropped = &dropped, .merged = &merged});
        EXPECT_EQ(dropped, 0u);
        EXPECT_GT(merged, 0u);
        const auto r = read_stl(b, {.attribute_zones = true});
        EXPECT_EQ(r.mesh.vertices.size(), s.vertices.size() - merged);
        EXPECT_EQ(r.mesh.faces.size(), s.faces.size());
        EXPECT_GT(r.report.non_manifold, 0u);
        EXPECT_EQ(r.report.open_sides, 0u);
        // a vertex of the mesh twice (the same point in T) is not counted: it is one node already
        auto twice = tetrahedron();
        twice.vertices.push_back(twice.vertices[0]);
        twice.faces = Polygons{{4, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};
        (void)write_stl(twice, {}, {.merged = &merged});
        EXPECT_EQ(merged, 0u);
    }
    // a degenerate triangle in a file is dropped at reading, and counted
    const auto deg = read_stl("solid d\nfacet normal 0 0 0\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 0 0\nendloop\nendfacet\nendsolid\n");
    EXPECT_EQ(deg.report.facets, 1u);
    EXPECT_EQ(deg.report.degenerate, 1u);
    EXPECT_TRUE(deg.mesh.faces.empty());
    ASSERT_EQ(deg.zones.size(), 1u);
    EXPECT_EQ(deg.zones[0].count, 0u);
}

TEST(io_stl, detects_the_form)
{
    const auto t = tetrahedron();
    // a binary file whose header starts with "solid": binary by its size
    auto bytes = write_stl(t);
    bytes.replace(0, 5, "solid");
    const auto b = read_stl(bytes);
    EXPECT_TRUE(b.report.binary);
    EXPECT_EQ(b.mesh.faces.size(), 4u);
    EXPECT_EQ(b.report.open_sides, 0u);
    // ASCII
    EXPECT_FALSE(read_stl(write_stl(t, {}, {.binary = false, .name = "t"})).report.binary);
    // a binary truncated (not "solid" first): refused with the size expected
    const auto cut = write_stl(t).substr(0, 84 + 50 * 4 - 1);
    const auto e = refusal(cut);
    EXPECT_NE(std::string{e.reason()}.find("asks for 284"), std::string::npos) << e.what();
    // too long
    EXPECT_NE(std::string{refusal(write_stl(t) + "x").reason()}.find("asks for 284"), std::string::npos);
    // a binary starting with "solid", a byte short or too long: not text, refused as a binary
    // of the wrong size, no trailing byte accepted
    auto solid_first = write_stl(t);
    solid_first.replace(0, 6, "solid ");
    ASSERT_TRUE(read_stl(solid_first).report.binary);
    for (const auto &wrong : {solid_first.substr(0, solid_first.size() - 1), solid_first + '\0'})
    {
        const auto w = refusal(wrong);
        EXPECT_NE(std::string{w.reason()}.find("asks for 284"), std::string::npos) << w.what();
        EXPECT_NE(std::string{w.reason()}.find("not ASCII"), std::string::npos) << w.what();
    }
    // an ASCII file at fault with a control byte past the first 84 (the end of a DOS file): its line
    {
        const std::string dos = "solid part\n" + std::string(100, ' ') + "\nfoo\n\x1A";
        const auto d = refusal(dos);
        EXPECT_EQ(d.line, 3u) << d.what(); // (the line of "foo")
    }
    // a word quoted in a message: its bytes not printable UTF-8 escaped
    EXPECT_NE(std::string{refusal("solid x\nf\xFFo\n").reason()}.find("\"f\\xFFo\""), std::string::npos);
    EXPECT_NE(std::string{refusal("solid x\nf\xC3\xA9\n").reason()}.find("\"f\xC3\xA9\""), std::string::npos); // (UTF-8 kept)
    // empty, any text, a short binary
    EXPECT_NE(std::string{refusal("").reason()}.find("empty"), std::string::npos);
    EXPECT_NE(std::string{refusal("hello world").reason()}.find("neither ASCII"), std::string::npos);
    // an empty binary: 84 bytes, no triangle
    const auto none = read_stl(write_stl(PolygonMesh<double>{}));
    EXPECT_TRUE(none.report.binary);
    EXPECT_TRUE(none.mesh.faces.empty());
}

TEST(io_stl, ascii_as_others_write_it)
{
    const std::string text = "\xEF\xBB\xBF"
                             "SOLID  first part \r\n"
                             "\tFacet Normal 0 0 -1\r\n\t\tOuter Loop\r\n\t\t\tVERTEX 0 0 0\r\n\t\t\tvertex 0 1 0\r\n\t\t\tvertex 1 0 0\r\n\t\tENDLOOP\r\n\tEndFacet\r\n"
                             "endsolid\r\n"
                             "solid second\n"
                             "facet normal 0 0 0 outer loop vertex 0 0 0 vertex 1 0 0 vertex 0 0 1 endloop endfacet\n"     // a zero normal
                             "facet normal -1 -1 -1\nouter loop\nvertex 1 0 0\nvertex 0 1 0\nvertex 0 0 1\nendloop\nendfacet\n" // contrary
                             "endsolid second\n"
                             "solid\rfacet normal -1 0 0\router loop\rvertex 0 0 0\rvertex 0 0 1\rvertex 0 1 0\rendloop\rendfacet\rendsolid\r";
    const auto r = read_stl(text);
    ASSERT_EQ(r.zones.size(), 3u);
    EXPECT_EQ(r.zones[0], (StlZone{"first part", 0, 1}));
    EXPECT_EQ(r.zones[1], (StlZone{"second", 1, 2}));
    EXPECT_EQ(r.zones[2], (StlZone{"", 3, 1}));
    EXPECT_EQ(r.report.facets, 4u);
    EXPECT_EQ(r.report.flipped, 1u);
    EXPECT_EQ(r.mesh.vertices.size(), 4u);
    EXPECT_EQ(r.report.open_sides, 0u);
    EXPECT_EQ(r.report.borders.size(), 3u);
    // two blocks of the same name stay two zones
    const auto two = read_stl("solid a\nendsolid a\nsolid a\nendsolid a\n");
    EXPECT_EQ(two.zones.size(), 2u);
    // -0 and 0 welded
    const auto z = read_stl("solid z\nfacet normal 0 0 0\nouter loop\nvertex -0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\n"
                            "facet normal 0 0 0\nouter loop\nvertex 0 0 -0.0\nvertex 0 1 0\nvertex 1 0 0\nendloop\nendfacet\nendsolid z\n");
    EXPECT_EQ(z.mesh.vertices.size(), 3u);
    EXPECT_EQ(z.report.open_sides, 0u);
}

TEST(io_stl, faults_named)
{
    const auto facet = [](std::string_view v) { return std::string{"facet normal 0 0 1\nouter loop\n"} + std::string{v} + "endloop\nendfacet\n"; };
    const std::string tri = "vertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n";
    EXPECT_EQ(refusal("solid x\nfacet normal 0 0 1\nouter loup\n").line, 3u);
    EXPECT_EQ(refusal("solid x\nfoo\n").line, 2u);
    EXPECT_EQ(refusal("solid x\n" + facet("vertex 0 0 0\nvertex 1 0 0\n") + "endsolid\n").line, 2u);
    EXPECT_NE(std::string{refusal("solid x\n" + facet(tri + "vertex 1 1 1\n") + "endsolid\n").reason()}.find("4 vertices"), std::string::npos);
    EXPECT_EQ(refusal("solid x\n" + facet("vertex 0 0 0\nvertex 1 0\nvertex 0 1 0\n") + "endsolid\n").line, 6u); // (y of the 2nd read "vertex")
    EXPECT_EQ(refusal("solid x\n" + facet("vertex 0 0 0\nvertex 1 0 0,5\nvertex 0 1 0\n") + "endsolid\n").line, 5u);
    EXPECT_EQ(refusal("solid x\n" + facet("vertex 0 0 nan\nvertex 1 0 0\nvertex 0 1 0\n") + "endsolid\n").line, 4u);
    EXPECT_EQ(refusal("solid x\n" + facet("vertex 0 0 inf\nvertex 1 0 0\nvertex 0 1 0\n") + "endsolid\n").line, 4u);
    EXPECT_EQ(refusal<float>("solid x\n" + facet("vertex 0 0 1e39\nvertex 1 0 0\nvertex 0 1 0\n") + "endsolid\n").line, 4u);
    EXPECT_EQ(refusal("solid x\n" + facet(tri)).line, 9u); // the end inside a solid (after the last line end)
    EXPECT_EQ(refusal("solid x\n" + facet(tri) + "endsolid\nfacet\n").line, 10u);
    EXPECT_EQ(refusal("solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\n").line, 5u);
    // binary: a number not finite, its byte
    auto bytes = write_stl(tetrahedron());
    const float nan = std::numeric_limits<float>::quiet_NaN();
    std::memcpy(bytes.data() + 84 + 50 + 20, &nan, 4);
    const auto e = refusal(bytes);
    EXPECT_EQ(e.offset, 84u + 50u + 20u);
    EXPECT_EQ(e.line, 0u);
    // writing
    auto m = tetrahedron();
    EXPECT_EQ(write_refusal(m), "");
    auto quad = m;
    quad.faces.push_back({0, 1, 2, 3});
    EXPECT_NE(write_refusal(quad).find("4 vertices"), std::string::npos);
    auto out = m;
    out.faces.push_back({0, 1, 9});
    EXPECT_NE(write_refusal(out).find("vertex 9"), std::string::npos);
    auto inf = m;
    inf.vertices[1][0] = std::numeric_limits<double>::infinity();
    EXPECT_NE(write_refusal(inf).find("not finite"), std::string::npos);
    auto big = m;
    big.vertices[1][0] = 1e300;
    EXPECT_NE(write_refusal(big).find("single precision"), std::string::npos);
    EXPECT_EQ(write_refusal(big, {}, {.binary = false}), "");
    auto lines = m;
    lines.lines.push_back({0, 1});
    EXPECT_NE(write_refusal(lines).find("lines or points"), std::string::npos);
    auto points = m;
    points.points.push_back(0);
    EXPECT_NE(write_refusal(points).find("lines or points"), std::string::npos);
    EXPECT_NE(write_refusal(m, {{"a", 0, 2}, {"b", 3, 1}}).find("starts at face 3"), std::string::npos);
    EXPECT_NE(write_refusal(m, {{"a", 0, 2}, {"b", 2, 1}}).find("cover 3"), std::string::npos);
    EXPECT_NE(write_refusal(m, {{"a", 0, 2}, {"", 2, 2}}, {.binary = false}).find("without a name"), std::string::npos);
    EXPECT_EQ(write_refusal(m, {{"a", 0, 2}, {"", 2, 2}}, {.binary = false, .name = "x"}), "");
    EXPECT_NE(write_refusal(m, {{"a\nb", 0, 4}}, {.binary = false}).find("line end"), std::string::npos);
    EXPECT_NE(write_refusal(m, {{" a", 0, 4}}, {.binary = false}).find("blank"), std::string::npos);
    // a zone that takes the solid name: the rule of a zone name
    EXPECT_NE(write_refusal(m, {{"a", 0, 2}, {"", 2, 2}}, {.binary = false, .name = " x"}).find("blank"), std::string::npos);
    EXPECT_EQ(write_refusal(m, {{"a", 0, 2}, {"b", 2, 2}}, {.binary = false, .name = " x"}), "");
    std::vector<StlZone> many(65537);
    many[0].count = 4;
    for (std::uint32_t z = 1; z < many.size(); ++z)
        many[z].first = 4;
    EXPECT_NE(write_refusal(m, many, {.attribute_zones = true}).find("65536"), std::string::npos);
}

// The zones of the attributes: one per value up to the largest, empty for a value no triangle
// has, so that the index of a zone, in borders too, is its value.
TEST(io_stl, attribute_zones_by_value)
{
    const auto m = tetrahedron();
    const std::vector<StlZone> zones{{"a", 0, 1}, {"b", 1, 0}, {"c", 1, 3}};
    const auto bytes = write_stl(m, zones, {.attribute_zones = true});
    const auto r = read_stl(bytes, {.attribute_zones = true});
    ASSERT_EQ(r.zones.size(), 3u);
    EXPECT_EQ(r.zones[0], (StlZone{"zone0", 0, 1}));
    EXPECT_EQ(r.zones[1], (StlZone{"zone1", 1, 0}));
    EXPECT_EQ(r.zones[2], (StlZone{"zone2", 1, 3}));
    ASSERT_EQ(r.report.borders.size(), 1u);
    EXPECT_EQ(r.report.borders[0], (StlBorder{0, 2, 3}));
    EXPECT_EQ(r.report.open_sides, 0u);
}

TEST(io_stl, open_and_non_manifold)
{
    auto m = tetrahedron();
    auto open = m;
    open.faces = Polygons{{0, 2, 1}, {0, 1, 3}, {1, 2, 3}};
    EXPECT_EQ(read_stl(write_stl(open)).report.open_sides, 3u);
    auto fin = m;
    fin.vertices.push_back({1, 1, -1});
    fin.faces.push_back({0, 1, 4});
    const auto r = read_stl(write_stl(fin)).report;
    EXPECT_EQ(r.non_manifold, 1u);
    EXPECT_EQ(r.open_sides, 3u); // the fin's sides, and A B used twice the same way
}

TEST(io_stl, whatever_the_locale)
{
    const NumericLocale saved;
    const bool comma = std::setlocale(LC_NUMERIC, "fr_FR.UTF-8") || std::setlocale(LC_NUMERIC, "de_DE.UTF-8") ||
                       std::setlocale(LC_NUMERIC, "French_France.1252");
    auto m = tetrahedron();
    for (auto &p : m.vertices)
        p = {p[0] / 2, p[1] / 3, p[2] + 0.25};
    const auto text = write_stl(m, {}, {.binary = false, .name = "t"});
    EXPECT_EQ(text.find(','), std::string::npos);
    EXPECT_EQ(soup(read_stl(text).mesh), soup(m));
    if (!comma)
        WARN_MESSAGE(false, "no locale with a decimal comma here: written and read in the C locale only, not checked");
}

TEST(io_stl, files)
{
    const TempDir dir;
    const auto m = tetrahedron();
    const std::vector<StlZone> zones{{"bottom", 0, 1}, {"", 1, 3}};
    const auto path = dir.path / "part.stl";
    write_stl_file(m, path, zones, {.binary = false});
    const auto back = read_stl_file(path);
    ASSERT_EQ(back.zones.size(), 2u);
    EXPECT_EQ(back.zones[0].name, "bottom");
    EXPECT_EQ(back.zones[1].name, "part"); // the name of the file
    EXPECT_EQ(soup(back.mesh), soup(m));
    // written over, whole
    write_stl_file(m, path);
    EXPECT_EQ(fs::file_size(path), 84u + 50u * 4u);
    EXPECT_TRUE(read_stl_file(path).report.binary);
    // a refusal writes nothing
    auto quad = m;
    quad.faces.push_back({0, 1, 2, 3});
    EXPECT_THROW(write_stl_file(quad, path, {}, {.binary = false}), std::invalid_argument);
    EXPECT_EQ(fs::file_size(path), 84u + 50u * 4u);
    // a missing file, a missing directory
    EXPECT_THROW((void)read_stl_file(dir.path / "none.stl"), fs::filesystem_error);
    EXPECT_THROW(write_stl_file(m, dir.path / "none" / "x.stl"), fs::filesystem_error);
    std::size_t left = 0;
    for ([[maybe_unused]] const auto &e : fs::directory_iterator(dir.path))
        ++left;
    EXPECT_EQ(left, 1u); // no temporary file left
    // the error of a file names it
    {
        const auto bad = dir.path / "bad.stl";
        write_text_atomic(bad, "solid x\nfoo\n");
        try
        {
            (void)read_stl_file(bad);
            FAIL_CHECK("read");
        }
        catch (const StlError &e)
        {
            EXPECT_NE(std::string{e.what()}.find("bad.stl: line 2"), std::string::npos) << e.what();
        }
    }
}
