// The native IGES reader (gbs-io/iges/reader.h) against OpenCascade's IGESControl_Reader: the geometry read by
// gbs from the test files of tests/in/iges (and from files written by gbs) lies on the shapes OpenCascade reads.
// Point sets only: the parameterizations of the two readers are not compared.
#include <doctest_gtest.hpp>
#include <gbs-io/iges/reader.h>
#include <gbs-io/iges_brep.h>
#include <gbs/bscbuild.h>

#include <gbs/extrema.h>

#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_List.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <IGESControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>

#include <algorithm>
#include <filesystem>
#include <limits>
#include <string>

using namespace gbs;

namespace
{
    std::string in_file(const std::string &name) { return std::string(GBS_TESTS_IN_DIR) + "/iges/" + name; }

    TopoDS_Shape occt_read(const std::string &file)
    {
        IGESControl_Reader reader;
        REQUIRE(reader.ReadFile(file.c_str()) == IFSelect_RetDone);
        reader.TransferRoots();
        return reader.OneShape();
    }

    int count(const TopoDS_Shape &s, TopAbs_ShapeEnum type)
    {
        int n = 0;
        for (TopExp_Explorer ex(s, type); ex.More(); ex.Next())
            ++n;
        return n;
    }

    // distance of a point to the edges of a shape: projection on each edge curve within its range, and its ends
    // (BRepExtrema_DistShapeShape on the whole compound gave 1.8 for a point at the end of one of its edges)
    double distance_to_edges(const TopoDS_Shape &s, const point<double, 3> &p)
    {
        const gp_Pnt P(p[0], p[1], p[2]);
        double d = std::numeric_limits<double>::infinity();
        for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next())
        {
            double f, l;
            const auto crv = BRep_Tool::Curve(TopoDS::Edge(ex.Current()), f, l);
            if (crv.IsNull())
                continue;
            d = std::min({d, P.Distance(crv->Value(f)), P.Distance(crv->Value(l))});
            GeomAPI_ProjectPointOnCurve proj(P, crv, f, l);
            if (proj.NbPoints() > 0)
                d = std::min(d, proj.LowerDistance());
        }
        return d;
    }

    // distance of a point to the (untrimmed) surfaces of the faces of a shape
    double distance_to_surfaces(const TopoDS_Shape &s, const point<double, 3> &p)
    {
        const gp_Pnt P(p[0], p[1], p[2]);
        double d = std::numeric_limits<double>::infinity();
        for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next())
        {
            GeomAPI_ProjectPointOnSurf proj(P, BRep_Tool::Surface(TopoDS::Face(ex.Current())));
            if (proj.NbPoints() > 0)
                d = std::min(d, proj.LowerDistance());
        }
        return d;
    }

    template <typename C>
    void expect_on(const TopoDS_Shape &s, const C &c, double tol, point<double, 3> shift = {})
    {
        const auto [a, b] = c.bounds();
        for (int i = 0; i <= 6; ++i)
        {
            const auto p = c.value(a + (b - a) * i / 6.);
            INFO("point " << p[0] << " " << p[1] << " " << p[2]);
            EXPECT_LE(distance_to_edges(s, {p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]}), tol);
        }
    }

    void expect_surface_on(const TopoDS_Shape &s, const Surface<double, 3> &srf, double tol)
    {
        const auto [u1, u2, v1, v2] = srf.bounds();
        for (int i = 0; i <= 4; ++i)
            for (int j = 0; j <= 4; ++j)
                EXPECT_LE(distance_to_surfaces(s, srf.value(u1 + (u2 - u1) * i / 4., v1 + (v2 - v1) * j / 4.)), tol);
    }

    // the other way: every edge read by OpenCascade lies on the geometry read by gbs. A free edge on a curve of
    // gbs; an edge of a face on a boundary curve of gbs, or on a surface of gbs without boundaries (the
    // natural edges of an untrimmed surface). A curve or a boundary that gbs truncated is caught here.
    void expect_edges_on_gbs(const TopoDS_Shape &s, const iges::IgesReadResult &r, double tol)
    {
        std::vector<const Curve<double, 3> *> curves, boundaries;
        std::vector<const Surface<double, 3> *> natural;
        for (const auto &c : r.curves)
            curves.push_back(c.curve.get());
        for (const auto &x : r.surfaces)
            natural.push_back(x.surface.get());
        for (const auto &t : r.trimmed_surfaces)
        {
            if (!t.outer)
                natural.push_back(t.surface.get());
            else
                for (const auto &c : t.outer->model_space)
                    boundaries.push_back(c.get());
            for (const auto &h : t.holes)
                for (const auto &c : h.model_space)
                    boundaries.push_back(c.get());
        }
        auto to_curves = [](const std::vector<const Curve<double, 3> *> &cs, const point<double, 3> &p) {
            double d = std::numeric_limits<double>::infinity();
            for (const auto *c : cs)
                d = std::min(d, extrema_curve_point(*c, p, 1e-10)[1]);
            return d;
        };
        NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> faces_of;
        TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, faces_of);
        for (int i = 1; i <= faces_of.Extent(); ++i)
        {
            double f, l;
            const auto crv = BRep_Tool::Curve(TopoDS::Edge(faces_of.FindKey(i)), f, l);
            if (crv.IsNull())
                continue;
            const bool free = faces_of.FindFromIndex(i).IsEmpty();
            for (int k = 0; k <= 6; ++k)
            {
                const auto q = crv->Value(f + (l - f) * k / 6.);
                const point<double, 3> p{q.X(), q.Y(), q.Z()};
                INFO("OpenCascade edge " << i << (free ? " (free)" : " (of a face)") << ", point " << p[0] << " " << p[1] << " " << p[2]);
                double d = to_curves(free ? curves : boundaries, p);
                if (!free)
                    for (const auto *x : natural)
                        d = std::min(d, extrema_surf_pnt(*x, p, 1e-10)[2]);
                EXPECT_LE(d, tol);
            }
        }
    }

    // every curve, surface and boundary read by gbs lies on the shape read by OpenCascade, and the other way
    void compare(const std::string &file, double tol = 1e-7)
    {
        INFO(file);
        const auto r = iges::read_iges_file(file);
        REQUIRE(r.has_value());
        REQUIRE(r->report.failed.empty());
        const auto shape = occt_read(file);
        expect_edges_on_gbs(shape, *r, tol);
        EXPECT_EQ(count(shape, TopAbs_FACE), int(r->surfaces.size() + r->trimmed_surfaces.size()));
        for (const auto &c : r->curves)
        {
            INFO("curve DE " << c.source.de);
            expect_on(shape, *c.curve, tol);
        }
        for (const auto &s : r->surfaces)
        {
            INFO("surface DE " << s.source.de);
            expect_surface_on(shape, *s.surface, tol);
        }
        for (const auto &t : r->trimmed_surfaces)
        {
            INFO("trimmed surface DE " << t.source.de);
            if (!t.outer)
                expect_surface_on(shape, *t.surface, tol);
            else
                for (const auto &c : t.outer->model_space)
                    expect_on(shape, *c, tol);
            for (const auto &h : t.holes)
                for (const auto &c : h.model_space)
                    expect_on(shape, *c, tol);
        }
    }
}

TEST(tests_iges_read_occt, test_files)
{
    // transform.igs: tests_iges_read_occt.chained_matrices
    for (const auto *name : {"nurbs_curves.igs", "nurbs_surface.igs", "line_arc_composite.igs", "revolution_tabcyl.igs", "ruled.igs",
                             "spline112.igs", "trimmed.igs", "units_inch.igs", "units_named.igs", "custom_delims.igs"})
        compare(in_file(name));
}

TEST(tests_iges_read_occt, chained_matrices)
{
    // A divergence of OpenCascade 8, kept visible: the circle of transform.igs is under the matrix A (rotation
    // about z, translation (1, 0, 0)), and A itself has a matrix B in its DE (translation (0, 0, 5)). gbs applies
    // B after A: the composition of chained 124 (confidence about 80 %, the text of IGES 5.3 not being at hand).
    // OpenCascade's own contract says the same: IGESData_TransfEntity.hxx (lines 34-37), "if a TransfEntity has in
    // its Directory Part, a Transf, this means that it is Compound, Value must return the global result"; yet its
    // reader applies A only (Value() of A gives A alone): its circle is at z = 0, gbs's at z = 5.
    const auto file = in_file("transform.igs");
    const auto r = iges::read_iges_file(file);
    REQUIRE(r.has_value());
    REQUIRE(r->curves.size() == 1u);
    const auto shape = occt_read(file);
    expect_on(shape, *r->curves[0].curve, 1e-7, {0., 0., -5.});
}

TEST(tests_iges_read_occt, written_by_gbs)
{
    // a rational cylinder and a revolution written by libIGES (gbs-io/iges.h)
    auto circle = build_circle<double, 3>(1.);
    points_vector<double, 4> poles;
    for (double z : {0., 2.})
        for (auto p : circle.poles())
        {
            p[2] += p[3] * z;
            poles.push_back(p);
        }
    const BSSurfaceRational<double, 3> cyl{poles, circle.knotsFlats(), std::vector<double>{0., 0., 2., 2.}, circle.degree(), 1};
    auto profile = std::make_shared<BSCurve<double, 2>>(build_segment<double, 2>({1., 1.}, {2., 3.}));
    const SurfaceOfRevolution<double> rev{profile, ax2<double, 3>{{{0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}}}, 0., 2.};
    IgesWriter<double> w;
    w.add_geometry(cyl, "CYL");
    w.add_geometry(rev, "REV");
    const auto file = (std::filesystem::temp_directory_path() / "gbs_iges_read_occt.igs").string();
    w.write(file);
    compare(file, 1e-6);
    std::filesystem::remove(file);
}
