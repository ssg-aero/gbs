// A constrained Delaunay triangulation, and curves written to and read from a
// JSON file, in C++: neither is bound in Python.
// Shown in docs/sources/geometry/guide/16_cpp.md; built and run by the test
// target tests_doc_geometry_examples. With the environment variable
// GBS_DOC_FIGURES set to a folder, the triangulation is also written there as
// text, for the figure of the chapter (docs/sources/geometry/examples/cpp_figures.py).

// [includes]
#include <gbs-mesh/cdt.h>   // ConstrainedDelaunay
#include <gbs-io/fromjson.h> // make_bscurve, make_curve, make_surface
#include <gbs-io/json.h>    // parse_file, write_js_doc
#include <gbs-io/tojson.h>  // make_json
// [/includes]

#include <doctest/doctest.h>

#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <vector>

namespace
{
    using namespace gbs;
    using T = double;
    using CDT = ConstrainedDelaunay<T>;
    using P = point<T, 2>;

    // The points of a regular polygon of n sides inscribed in the circle of the given radius.
    auto ring(CDT &cdt, T radius, int n) -> std::vector<CDT::index>
    {
        std::vector<CDT::index> id;
        for (int k = 0; k < n; ++k)
        {
            const T a = 2. * std::numbers::pi_v<T> * k / n;
            id.push_back(cdt.insert({radius * std::cos(a), radius * std::sin(a)}));
        }
        return id;
    }
} // namespace

TEST_CASE("a disc with a hole, triangulated")
{
    // [delaunay]
    CDT cdt{{-2., 2., -2., 2.}};              // the box {x1, x2, y1, y2} the points lie in

    // the two boundaries: a polygon of 24 sides, and a hole of 12 sides
    const auto outer = ring(cdt, 2., 24), hole = ring(cdt, 0.8, 12);
    // points inside
    for (int k = 0; k < 6; ++k)
        ring(cdt, 1.1 + 0.15 * k, 12 + 2 * k);

    // the sides of the boundaries must be edges of the triangulation
    for (const auto *loop : {&outer, &hole})
        for (std::size_t k = 0; k < loop->size(); ++k)
            cdt.constrain((*loop)[k], (*loop)[(k + 1) % loop->size()]);

    cdt.remove_outside();                     // keeps what lies between the two boundaries

    const auto points = cdt.points();         // in the order of their insertion
    const auto triangles = cdt.triangles();   // three indices each, counter-clockwise
    // [/delaunay]

    CHECK(cdt.valid());
    T area{};
    for (const auto &t : triangles)
    {
        const auto &a = points[t[0]], &b = points[t[1]], &c = points[t[2]];
        const T twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        CHECK(twice > 0.); // counter-clockwise
        area += twice / 2.;
    }
    // the area between the two polygons
    const auto polygon = [](T r, int n) { return 0.5 * n * r * r * std::sin(2. * std::numbers::pi_v<T> / n); };
    CHECK(area == doctest::Approx(polygon(2., 24) - polygon(0.8, 12)).epsilon(1e-12));
    for (std::size_t k = 0; k < hole.size(); ++k)
        CHECK(cdt.constrained(hole[k], hole[(k + 1) % hole.size()]));
    // no point can be inserted once the outside is removed
    CHECK_THROWS_AS(cdt.insert({1.5, 0.1}), std::logic_error);

    if (const char *folder = std::getenv("GBS_DOC_FIGURES"))
    {
        std::ofstream out{std::filesystem::path{folder} / "delaunay.txt"};
        out.precision(17);
        out << points.size() << ' ' << triangles.size() << '\n';
        for (const auto &p : points)
            out << p[0] << ' ' << p[1] << '\n';
        for (const auto &t : triangles)
            out << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';
    }
}

TEST_CASE("a curve written to a JSON file and read back")
{
    const auto file = std::filesystem::temp_directory_path() / "gbs_doc_geometry_curve.json";
    // [json]
    const BSCurve<T, 3> curve{points_vector<T, 3>{{0, 0, 0}, {1, 2, 0}, {3, 2, 1}, {4, 0, 1}},
                              std::vector<T>{0, 0, 0, 0, 1, 1, 1, 1}, 3};

    // write: a document with the description of the curve under a name
    rapidjson::Document document;
    document.SetObject();
    auto description = make_json(curve, document.GetAllocator());
    document.AddMember("guide", description, document.GetAllocator());
    write_js_doc(document, file);

    // read
    rapidjson::Document read;
    parse_file(file, read);
    const auto back = make_bscurve<T, 3>(read["guide"]);
    // [/json]
    CHECK(back.poles() == curve.poles()); // exact
    CHECK(back.knotsFlats() == curve.knotsFlats());
    CHECK(back.degree() == curve.degree());
    std::error_code ignored;          // (a file still held, on Windows: left)
    std::filesystem::remove(file, ignored);

    // a file that is not JSON says where and why
    CHECK_THROWS_AS(([&] {
        rapidjson::Document d;
        parse_json("{\"guide\": ", d, "a text");
    })(), JsonError);
}
