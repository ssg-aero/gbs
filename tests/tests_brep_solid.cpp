#include <doctest_gtest.hpp>
#ifdef GBS_USE_MODULES
    import vecop;
#endif
#include <gbs-brep/brep>
#include <gbs-io/brep_json.h>
#include <gbs-io/step/reader.h>
#include "tests_brep_geom.h"
#include "tests_brep_helpers.h"

#include <algorithm>
#include <limits>
#include <functional>
#include <ranges>
#include <sstream>
#include <string>

using namespace gbs;
using namespace gbs::brep;
using gbs::operator-;
using gbs::operator+;
using gbs::operator*;

namespace
{
    using namespace brep_tests;

    std::string dump(const CheckReport &r)
    {
        std::ostringstream os;
        for (const auto &e : r.entries)
            os << to_string(e.issue) << " on #" << shape_index(e.shape) << " " << e.detail << "\n";
        return os.str();
    }

    ShellId sewn_box(Model<T> &m, point<T, 3> origin = {}, T size = 1.)
    {
        auto r = unwrap(sew(m, box_faces(m, origin, size)));
        REQUIRE(r.shells.size() == 1);
        return r.shells.front();
    }

    std::shared_ptr<Surface<T, 3>> plane_z(T z)
    {
        return quad({-2., -2., z}, {2., -2., z}, {-2., 2., z}, {2., 2., z});
    }

    std::vector<Orientation> uses(const Model<T> &m, ShellId s)
    {
        std::vector<Orientation> o;
        for (const auto &fu : m.shell(s).faces)
            o.push_back(fu.orient);
        return o;
    }
}

TEST(tests_brep_solid, box_from_faces_to_solid)
{
    Model<T> m;
    auto sh = sewn_box(m);
    const T v0 = signed_volume(m, sh);
    ASSERT_NEAR(std::abs(v0), 1., 1e-12); // planar faces: the midpoint rule is exact

    auto so = unwrap(make_solid(m, sh));
    ASSERT_TRUE(m.solid(so).outer == sh);
    ASSERT_TRUE(m.solid(so).voids.empty());
    ASSERT_NEAR(signed_volume(m, sh), 1., 1e-12); // turned outwards when needed
    auto c = check(m, so);
    INFO(dump(c));
    ASSERT_TRUE(c.ok());

    // the hand-made box of the model tests is already outward
    auto b = brep_tests::make_box();
    ASSERT_NEAR(signed_volume(b.m, b.shell), 1., 1e-12);
}

TEST(tests_brep_solid, inward_shell_is_turned_and_checked)
{
    Model<T> m;
    auto sh = sewn_box(m);
    auto so = unwrap(make_solid(m, sh));
    // reverse every face use: still closed and orientable, but inward
    for (auto &fu : m.shell(sh).faces)
        fu.orient = reverse(fu.orient);
    ASSERT_NEAR(signed_volume(m, sh), -1., 1e-12);
    ASSERT_TRUE(check(m, so).has(Issue::SolidNotOutward, so));
    ASSERT_TRUE(check(m, so, CheckOptions{.geometry = false}).ok()); // a geometric issue

    auto so2 = unwrap(make_solid(m, sh)); // make_solid turns it back
    ASSERT_NEAR(signed_volume(m, sh), 1., 1e-12);
    ASSERT_TRUE(check(m, so2).ok());
    ASSERT_TRUE(check(m, so).ok()); // same shell
}

TEST(tests_brep_solid, curved_solids_volumes)
{
    // sphere and torus: closed by a single natural face
    {
        Model<T> m;
        auto sh = m.add(Shell{{FaceUse{unwrap(make_face(m, sphere(2.)))}}});
        auto so = unwrap(make_solid(m, sh));
        ASSERT_NEAR(signed_volume(m, sh), 4. / 3. * pi * 8., 1e-8 * 4. / 3. * pi * 8.);
        ASSERT_TRUE(check(m, so).ok());
    }
    {
        Model<T> m;
        auto sh = m.add(Shell{{FaceUse{unwrap(make_face(m, torus(3., 1.)))}}});
        auto so = unwrap(make_solid(m, sh));
        ASSERT_NEAR(signed_volume(m, sh), 2. * pi * pi * 3., 1e-8 * 2. * pi * pi * 3.);
        ASSERT_TRUE(check(m, so).ok());
    }
    // cylinder closed by two trimmed disks
    {
        Model<T> m;
        const T h = 2.;
        auto lateral = unwrap(make_face(m, cylinder(1., h)));
        auto disk = [&](T z) {
            auto c = std::make_shared<AnalyticCurve>([z](T t) { return point<T, 3>{std::cos(t), std::sin(t), z}; }, std::array<T, 2>{0., 2. * pi});
            return unwrap(make_face(m, plane_z(z), unwrap(make_wire(m, std::vector{unwrap(make_edge(m, c))}))));
        };
        auto r = unwrap(sew(m, std::vector{lateral, disk(0.), disk(h)}, {.tol = 1e-5}));
        auto so = unwrap(make_solid(m, r.shells.front()));
        ASSERT_NEAR(signed_volume(m, r.shells.front()), pi * h, 1e-6 * pi * h); // trimmed disks: as accurate as their pcurves, 6e-8
        auto c = check(m, so);
        INFO(dump(c));
        ASSERT_TRUE(c.ok());
    }
}

TEST(tests_brep_solid, hollow_box_with_a_cavity)
{
    Model<T> m;
    auto outer = sewn_box(m, {0., 0., 0.}, 3.);
    auto cavity = sewn_box(m, {1., 1., 1.}, 1.);
    auto so = unwrap(make_solid(m, outer, std::vector{cavity}));
    ASSERT_EQ(m.solid(so).voids.size(), 1);
    ASSERT_NEAR(signed_volume(m, outer), 27., 1e-9);
    ASSERT_NEAR(signed_volume(m, cavity), -1., 1e-12); // normals into the cavity
    ASSERT_NEAR(signed_volume(m, outer) + signed_volume(m, cavity), 26., 1e-9);
    ASSERT_TRUE(check(m, so).ok());

    for (auto &fu : m.shell(cavity).faces)
        fu.orient = reverse(fu.orient);
    ASSERT_TRUE(check(m, so).has(Issue::VoidNotInward, cavity));
}

TEST(tests_brep_solid, errors_leave_model_unchanged)
{
    Model<T> m;
    auto sh = sewn_box(m);
    const auto before = uses(m, sh);

    // open shell
    auto faces = box_faces(m, {5., 0., 0.});
    faces.pop_back();
    auto open = unwrap(sew(m, faces)).shells.front();
    ASSERT_TRUE(make_solid(m, open).error().code == BuildErrc::ShellNotClosed);

    // closed but one face use flipped: not orientable
    Shell bad = m.shell(sh);
    bad.faces[0].orient = reverse(bad.faces[0].orient);
    auto bad_id = m.add(bad);
    ASSERT_TRUE(make_solid(m, bad_id).error().code == BuildErrc::ShellNotOrientable);

    // dead shell, shell given twice, a good outer with a bad cavity
    ASSERT_TRUE(make_solid(m, ShellId{99}).error().code == BuildErrc::InvalidId);
    ASSERT_TRUE(make_solid(m, sh, std::vector{sh}).error().code == BuildErrc::InvalidId);
    ASSERT_TRUE(make_solid(m, sh, std::vector{open}).error().code == BuildErrc::ShellNotClosed);

    ASSERT_TRUE(uses(m, sh) == before); // the outer shell was not turned
    ASSERT_EQ(m.count<ShapeType::Solid>(), 0);
}

TEST(tests_brep_solid, compound)
{
    Model<T> m;
    auto so = unwrap(make_solid(m, sewn_box(m)));
    auto free_face = unwrap(make_face(m, plane_z(5.)));
    auto inner = unwrap(make_compound(m, std::vector<ShapeId>{so}));
    auto c = unwrap(make_compound(m, std::vector<ShapeId>{inner, free_face}));
    ASSERT_EQ(explore<FaceId>(m, c).size(), 7);
    ASSERT_EQ(explore<SolidId>(m, c).size(), 1);
    ASSERT_EQ(explore<CompoundId>(m, c).size(), 2);
    ASSERT_TRUE(check(m, c).ok());
    ASSERT_TRUE(make_compound(m, std::vector<ShapeId>{so, FaceId{999}}).error().code == BuildErrc::InvalidId);
    ASSERT_TRUE(make_compound(m, std::vector<ShapeId>{}).has_value()); // an empty compound is allowed
}

TEST(tests_brep_solid, cavity_outside_its_solid)
{
    // make_solid does not test that a cavity lies in the outer shell; check does
    Model<T> m;
    const auto inside = unwrap(make_solid(m, sewn_box(m, {0., 0., 0.}, 3.), std::vector{sewn_box(m, {1., 1., 1.}, 1.)}));
    ASSERT_FALSE(check(m, inside).has(Issue::VoidOutsideOuter, m.solid(inside).voids.front()));
    const auto away = sewn_box(m, {5., 1., 1.}, 1.);
    const auto outside = unwrap(make_solid(m, sewn_box(m, {0., 0., 0.}, 3.), std::vector{away}));
    ASSERT_TRUE(check(m, outside).has(Issue::VoidOutsideOuter, away));
    ASSERT_EQ(check(m, outside).count(Issue::VoidOutsideOuter), 1u);
}

TEST(tests_brep_solid, planar_face_with_holes)
{
    // a planar face at height z, normal +z, and two holes whose sides fall on no regular grid of its (u,v)
    // box: (1/3) z × area, to the rounding, at any n
    Model<T> m;
    const T z = 0.7;
    auto polygon = [&](std::vector<std::array<T, 2>> c) {
        std::vector<EdgeId> e;
        for (std::size_t i{}; i < c.size(); ++i)
        {
            const auto &a = c[i], &b = c[(i + 1) % c.size()];
            e.push_back(unwrap(make_edge(m, point<T, 3>{a[0], a[1], z}, point<T, 3>{b[0], b[1], z})));
        }
        return unwrap(make_wire(m, e));
    };
    auto outer = polygon({{-1.3, -0.9}, {1.7, -0.9}, {1.7, 1.1}, {-1.3, 1.1}});
    auto rect = polygon({{-0.77, -0.41}, {0.53, -0.41}, {0.53, 0.67}, {-0.77, 0.67}});
    auto tri = polygon({{0.9, 0.2}, {1.5, 0.3}, {1.1, 0.83}});
    auto f = unwrap(make_face(m, plane_z(z), outer, std::vector{rect, tri}));
    const T area = 6. - 1.3 * 1.08 - (0.6 * 0.63 - 0.1 * 0.2) / 2.;
    for (std::size_t n : {2u, 7u, 64u, 160u})
        ASSERT_NEAR(face_volume_integral(m, f, n), z * area / 3., 1e-12);
    // a circular hole: as accurate as its pcurve
    auto circle = std::make_shared<AnalyticCurve>([z](T t) { return point<T, 3>{-1. + 0.25 * std::cos(t), 0.75 + 0.25 * std::sin(t), z}; },
                                                  std::array<T, 2>{0., 2. * pi});
    auto disk = unwrap(make_wire(m, std::vector{unwrap(make_edge(m, circle))}));
    auto g = unwrap(make_face(m, plane_z(z), polygon({{-1.3, -0.9}, {1.7, -0.9}, {1.7, 1.1}, {-1.3, 1.1}}), std::vector{disk}));
    ASSERT_NEAR(face_volume_integral(m, g, 64), z * (6. - pi * 0.0625) / 3., 1e-7);
    // the wires in the wrong senses (the outer one clockwise, the holes counter-clockwise, as check reports them):
    // the same region, each wire taken with the sense expected of it
    const auto srf = m.face(f).surface;
    const auto wires = m.face(f).wires;
    std::vector<WireId> turned;
    for (auto w : wires)
    {
        auto ces = m.wire(w).coedges;
        std::ranges::reverse(ces);
        for (auto &ce : ces)
            ce.orient = reverse(ce.orient);
        turned.push_back(m.add(Wire<T>{ces, true}));
    }
    const auto ft = m.add(Face<T>{srf, turned});
    ASSERT_EQ(check(m, ShapeId{ft}).count(Issue::OuterWireNotDirect), 1u);
    for (std::size_t n : {7u, 64u})
        ASSERT_NEAR(face_volume_integral(m, ft, n), z * area / 3., 1e-12);
}

TEST(tests_brep_solid, volumes_of_boxes_with_holes)
{
    // the box [a, b]: the prism of a planar face
    auto block = [](Model<T> &m, const point<T, 3> &a, const point<T, 3> &b) {
        const auto f = unwrap(make_face(m, quad({a[0], a[1], a[2]}, {b[0], a[1], a[2]}, {a[0], b[1], a[2]}, {b[0], b[1], a[2]})));
        return explore<SolidId>(m, unwrap(make_prism(m, ShapeId{f}, point<T, 3>{0., 0., b[2] - a[2]})).shape).front();
    };
    auto volume = [](const Model<T> &m, const ShapeId &s, std::size_t n) {
        T v{};
        for (auto so : explore<SolidId>(m, s))
        {
            v += signed_volume(m, m.solid(so).outer, n);
            for (auto c : m.solid(so).voids)
                v += signed_volume(m, c, n);
        }
        return v;
    };
    // a box hollowed out to 0.1 and open at its top: its top is a ring, a face with a hole
    {
        Model<T> m;
        auto r = unwrap(cut(m, block(m, {0., 0., 0.}, {2., 1.5, 1.}), block(m, {0.1, 0.1, 0.1}, {1.9, 1.4, 1.})));
        ASSERT_EQ(explore<FaceId>(m, r.shape).size(), 11u);
        for (std::size_t n : {7u, 64u, 160u})
            ASSERT_NEAR(volume(m, r.shape, n), 3. - 1.8 * 1.3 * 0.9, 1e-12);
        ASSERT_NEAR(gbs::brep::volume(unwrap(mesh(m, r.shape))), 3. - 1.8 * 1.3 * 0.9, 1e-12);
    }
    // a box with a through hole: its top and bottom faces have a hole
    {
        Model<T> m;
        auto r = unwrap(cut(m, block(m, {0., 0., 0.}, {2., 1.5, 1.}), block(m, {0.3, 0.4, -0.5}, {1.1, 0.9, 1.5})));
        ASSERT_TRUE(check(m, r.shape).ok());
        ASSERT_EQ(explore<FaceId>(m, r.shape).size(), 10u);
        for (std::size_t n : {7u, 64u, 160u})
            ASSERT_NEAR(volume(m, r.shape, n), 3. - 0.8 * 0.5, 1e-12);
    }
}

TEST(tests_brep_solid, face_volume_converges)
{
    // the faces of a few files, curved and trimmed: the integral at the default n agrees with n = 512
    for (const char *name : {"plate_inch.stp", "band_with_hole.stp", "cylinder.stp", "sphere.stp"})
    {
        INFO(name);
        Model<T> m;
        auto r = step::read_step_file(m, std::string(GBS_TESTS_IN_DIR) + "/step/" + name);
        REQUIRE(r.has_value());
        for (auto f : explore<FaceId>(m, r->root))
        {
            const T fine = face_volume_integral(m, f, 512);
            ASSERT_NEAR(face_volume_integral(m, f, 64), fine, 1e-9 * std::max(T(1), std::abs(fine)));
        }
    }
}

TEST(tests_brep_solid, volumes_of_step_solids)
{
    // solids read from files, against their volumes in closed form; the cylinder closed by trimmed disks is as
    // accurate as the pcurves of its circles
    struct Case
    {
        const char *name;
        T volume, tol;
    };
    for (const auto &c : {Case{"box.stp", 24., 1e-14}, Case{"sphere.stp", 36. * pi, 1e-13}, Case{"cylinder.stp", 250. * pi, 1e-8},
                          Case{"torus_elbow.stp", 2.5 * pi * pi, 1e-13}, Case{"occt_partial_torus.stp", 12. * pi, 1e-13}})
    {
        INFO(c.name);
        Model<T> m;
        auto r = step::read_step_file(m, std::string(GBS_TESTS_IN_DIR) + "/step/" + c.name);
        REQUIRE(r.has_value());
        const auto solids = explore<SolidId>(m, r->root);
        ASSERT_EQ(solids.size(), 1u);
        ASSERT_NEAR(signed_volume(m, m.solid(solids.front()).outer), c.volume, c.tol * c.volume);
    }
}

namespace
{
    // flat knots of a B-spline of degree p with `spans` even spans on [0, 1]
    std::vector<T> even_knots(std::size_t spans, std::size_t p)
    {
        std::vector<T> k(p, 0.);
        for (std::size_t i{}; i <= spans; ++i)
            k.push_back(T(i) / T(spans));
        k.insert(k.end(), p, 1.);
        return k;
    }

    // a bicubic surface of spans x spans spans on [0, 1]^2, waving (its poles alternately up and down)
    std::shared_ptr<BSSurface<T, 3>> waving_patch(std::size_t spans_u, std::size_t spans_v)
    {
        const std::size_t nu = spans_u + 3, nv = spans_v + 3;
        std::vector<std::array<T, 3>> poles;
        for (std::size_t j{}; j < nv; ++j)
            for (std::size_t i{}; i < nu; ++i)
            {
                const T x = T(i) / T(nu - 1), y = T(j) / T(nv - 1);
                poles.push_back({x, y, 0.5 + 0.3 * std::sin(7. * x + 5. * y) + ((i + j) % 2 ? 0.05 : -0.05)});
            }
        return std::make_shared<BSSurface<T, 3>>(poles, even_knots(spans_u, 3), even_knots(spans_v, 3), 3, 3);
    }

    // a bicubic surface of spans x spans spans on [0, 1]^2, smooth across them (as a fitted surface)
    std::shared_ptr<BSSurface<T, 3>> smooth_patch(std::size_t spans_u, std::size_t spans_v)
    {
        const std::size_t nu = spans_u + 3, nv = spans_v + 3;
        std::vector<std::array<T, 3>> poles;
        for (std::size_t j{}; j < nv; ++j)
            for (std::size_t i{}; i < nu; ++i)
            {
                const T x = T(i) / T(nu - 1), y = T(j) / T(nv - 1);
                poles.push_back({x, y, 0.5 + 0.3 * std::sin(7. * x + 5. * y)});
            }
        return std::make_shared<BSSurface<T, 3>>(poles, even_knots(spans_u, 3), even_knots(spans_v, 3), 3, 3);
    }

    // a face on srf bounded by the polygon c of (u,v), its sides straight pcurves of degree 1 with `spans` even spans
    FaceId uv_polygon_face(Model<T> &m, const std::shared_ptr<Surface<T, 3>> &srf, const std::vector<std::array<T, 2>> &c, std::size_t spans = 1)
    {
        std::vector<CoEdge<T>> ces;
        for (std::size_t i{}; i < c.size(); ++i)
        {
            const auto a = c[i], b = c[(i + 1) % c.size()];
            points_vector<T, 2> poles;
            for (std::size_t q{}; q <= spans; ++q)
                poles.push_back({a[0] + (b[0] - a[0]) * T(q) / T(spans), a[1] + (b[1] - a[1]) * T(q) / T(spans)});
            const point<T, 3> pa{a[0], a[1], 0.}, pb{b[0], b[1], 0.};
            const auto e = m.add(Edge<T>{std::make_shared<BSCurve<T, 3>>(points_vector<T, 3>{pa, pb}, even_knots(1, 1), 1), 0., 1.,
                                         m.add(Vertex<T>{pa}), m.add(Vertex<T>{pb})});
            ces.push_back(CoEdge<T>{e, Orientation::Forward, std::make_shared<BSCurve<T, 2>>(poles, even_knots(spans, 1), 1)});
        }
        return m.add(Face<T>{srf, {m.add(Wire<T>{ces, true})}});
    }

    // a B-spline surface that counts its evaluations
    struct CountingSurface : BSSurface<T, 3>
    {
        explicit CountingSurface(const BSSurface<T, 3> &s) : BSSurface<T, 3>{s} {}
        mutable std::size_t count{};
        auto value(T u, T v, std::size_t du = 0, std::size_t dv = 0) const -> std::array<T, 3> override
        {
            ++count;
            return BSSurface<T, 3>::value(u, v, du, dv);
        }
    };
} // namespace

TEST(tests_brep_solid, face_volume_on_bspline_surfaces)
{
    const std::vector<std::array<T, 2>> diamond{{0.5, 0.05}, {0.95, 0.5}, {0.5, 0.95}, {0.05, 0.5}};
    // straight pcurves across the knots of a bicubic surface: cut where they cross them, the integral is exact to
    // the rounding at any n, as with pcurves of many spans
    for (std::size_t spans : {3u, 5u})
    {
        INFO(spans);
        Model<T> m;
        const auto srf = waving_patch(spans, spans);
        const auto f = uv_polygon_face(m, srf, diamond), g = uv_polygon_face(m, srf, diamond, 7);
        const T ref = face_volume_integral(m, f, 512);
        for (std::size_t n : {2u, 16u, 64u, 160u})
        {
            ASSERT_NEAR(face_volume_integral(m, f, n), ref, 1e-13 * std::abs(ref));
            ASSERT_NEAR(face_volume_integral(m, g, n), ref, 1e-13 * std::abs(ref));
        }
    }
    // pcurves beyond the bounds of the surface by 1e-9 (a B-spline refuses such parameters): the bounds are taken,
    // the region of the pcurves kept (the bilinear patch z = 0.5 + 0.1 u v: (1/3) (0.5 - 0.1 u v) over [0, 1]^2)
    {
        Model<T> m;
        const auto patch = std::make_shared<BSSurface<T, 3>>(std::vector<std::array<T, 3>>{{0., 0., 0.5}, {1., 0., 0.5}, {0., 1., 0.5}, {1., 1., 0.6}},
                                                             even_knots(1, 1), even_knots(1, 1), 1, 1);
        ASSERT_NEAR(face_volume_integral(m, uv_polygon_face(m, patch, {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}})), 0.475 / 3., 1e-15);
        ASSERT_NEAR(face_volume_integral(m, uv_polygon_face(m, patch, {{0., 0.}, {1., -1e-9}, {1., 1.}, {0., 1.}})), 0.475 / 3., 1e-9);
        ASSERT_NEAR(face_volume_integral(m, uv_polygon_face(m, patch, {{0., 0.}, {1., 0.}, {1. + 1e-9, 1.}, {0., 1.}})), 0.475 / 3., 1e-9);
        ASSERT_NEAR(face_volume_integral(m, uv_polygon_face(m, patch, {{-1e-9, -1e-9}, {1. + 1e-9, -1e-9}, {1. + 1e-9, 1. + 1e-9}, {-1e-9, 1. + 1e-9}})),
                    0.475 / 3., 1e-8);
    }
    // a surface of 100 spans in u, pcurves of 100 spans: the integrals along u tabulated in v, the cost is that of
    // the nodes and of the knot cells met, not their product (350 000 evaluations, 7.2 million without the tables)
    {
        Model<T> m;
        const auto srf = std::make_shared<CountingSurface>(*waving_patch(100, 1));
        const auto f = uv_polygon_face(m, srf, diamond, 100);
        const T ref = face_volume_integral(m, f, 512);
        srf->count = 0;
        ASSERT_NEAR(face_volume_integral(m, f, 64), ref, 1e-12 * std::abs(ref));
        ASSERT_LT(srf->count, 600'000u);
    }
}

TEST(tests_brep_solid, face_volume_bounded)
{
    const std::vector<std::array<T, 2>> diamond{{0.5, 0.05}, {0.95, 0.5}, {0.5, 0.95}, {0.05, 0.5}};
    // no more knots than k = n / 16 in any range: Bounded is the exact integral, to the bit
    {
        Model<T> m;
        const auto f = uv_polygon_face(m, waving_patch(3, 3), diamond, 3);
        for (std::size_t n : {64u, 160u})
            ASSERT_EQ(face_volume_integral(m, f, n, VolumeAccuracy::Bounded), face_volume_integral(m, f, n));
    }
    // a smooth surface of 100 x 100 and 200 x 200 spans (as a fitted one), pcurves of as many spans: Exact
    // pays the knots whatever n; Bounded is bounded by n (about the same work at 100 and 200 spans) and
    // converges to the exact integral. Poles alternately up and down (a relief at the scale of a span): finer
    // than a panel of 25 spans (n of 64), the knots are kept, the exact integral; on panels of 3 spans (n of
    // 512), the rule follows the relief (4e-6)
    std::array<std::size_t, 2> bounded_count{};
    for (std::size_t i{}; i < 2; ++i)
    {
        const std::size_t spans = i == 0 ? 100 : 200;
        INFO(spans);
        Model<T> m;
        const auto srf = std::make_shared<CountingSurface>(*smooth_patch(spans, spans));
        const auto f = uv_polygon_face(m, srf, diamond, spans);
        srf->count = 0;
        const T ref = face_volume_integral(m, f, 64);
        const auto exact_count = srf->count;
        srf->count = 0;
        const T coarse = face_volume_integral(m, f, 64, VolumeAccuracy::Bounded);
        bounded_count[i] = srf->count;
        ASSERT_LT(20 * bounded_count[i], exact_count);
        ASSERT_NEAR(coarse, ref, 1e-5 * std::abs(ref));
        ASSERT_NEAR(face_volume_integral(m, f, 256, VolumeAccuracy::Bounded), ref, 1e-7 * std::abs(ref));
    }
    ASSERT_LT(bounded_count[1], 2 * bounded_count[0]);
    {
        Model<T> m;
        const auto f = uv_polygon_face(m, waving_patch(100, 100), diamond, 100);
        const T ref = face_volume_integral(m, f, 64);
        ASSERT_NEAR(face_volume_integral(m, f, 64, VolumeAccuracy::Bounded), ref, 1e-12 * std::abs(ref));
        ASSERT_NEAR(face_volume_integral(m, f, 512, VolumeAccuracy::Bounded), ref, 1e-5 * std::abs(ref));
    }
}

TEST(tests_brep_solid, orientation_of_shells_with_many_knots)
{
    // a box of 1 far from the origin (at 1e3), its faces B-splines of 60 x 60 spans (knots inserted: the same
    // geometry), sewn inward: make_solid turns it outwards, check sees an outward solid (and an inward one when
    // turned back), and their work does not grow with the knots as the exact volume does
    Model<T> m;
    const auto sh = sewn_box(m, {1e3, -2e3, 5e2});
    std::vector<std::shared_ptr<CountingSurface>> srfs;
    for (const auto &fu : m.shell(sh).faces)
    {
        auto &face = m.face(fu.face);
        auto c = std::make_shared<CountingSurface>(*std::dynamic_pointer_cast<const BSSurface<T, 3>>(face.surface));
        const auto [u1, u2, v1, v2] = c->bounds();
        for (int i = 1; i < 60; ++i)
        {
            c->insertKnotU(u1 + (u2 - u1) * (i + 0.37) / 60.);
            c->insertKnotV(v1 + (v2 - v1) * (i + 0.41) / 60.);
        }
        face.surface = c;
        srfs.push_back(c);
    }
    auto evaluations = [&] {
        std::size_t c{};
        for (auto &s : srfs)
            c += std::exchange(s->count, 0);
        return c;
    };
    ASSERT_NEAR(signed_volume(m, sh), -1., 1e-9);
    const auto exact = evaluations();
    ASSERT_NEAR(signed_volume(m, sh, 64, VolumeAccuracy::Bounded), -1., 1e-9);
    ASSERT_LT(20 * evaluations(), exact);
    const auto so = unwrap(make_solid(m, sh));
    ASSERT_LT(20 * evaluations(), exact);
    ASSERT_NEAR(signed_volume(m, sh), 1., 1e-9);
    evaluations();
    ASSERT_TRUE(check(m, ShapeId{so}).ok());
    ASSERT_LT(20 * evaluations(), exact);
    for (auto &fu : m.shell(sh).faces)
        fu.orient = reverse(fu.orient);
    ASSERT_TRUE(check(m, ShapeId{so}).has(Issue::SolidNotOutward, so));
}

TEST(tests_brep_solid, volume_about_a_point_of_the_shell)
{
    // signed_volume integrates about the point of the box of the vertices nearest to the origin: on a shell
    // closed exactly the same volume as about the origin (the sum of face_volume_integral), to the rounding
    // of the faces summed about the origin
    for (const point<T, 3> at : {point<T, 3>{0., 0., 0.}, point<T, 3>{-0.5, -0.5, -0.5}, point<T, 3>{1e3, -2e3, 5e2}, point<T, 3>{1e5, 1e5, 1e5}})
    {
        Model<T> m;
        const auto sh = sewn_box(m, at);
        T about_origin{};
        for (const auto &fu : m.shell(sh).faces)
            about_origin += (fu.orient == Orientation::Forward ? 1. : -1.) * face_volume_integral(m, fu.face, 64);
        const T v = signed_volume(m, sh);
        const T scale = std::max(T(1), std::abs(at[0]) + std::abs(at[1]) + std::abs(at[2]));
        INFO("at " << at[0] << " " << at[1] << " " << at[2] << ": v + 1 = " << v + 1. << ", about_origin + 1 = " << about_origin + 1.);
        // The quadrature points of a face at `at` are rounded to an ulp of their coordinates, eps |at|: each of
        // the six unit faces may be off by about that, whatever the point integrated about. At 1e5 that is
        // 2e-11 a face; measured 1.9e-13 with FMA contraction (arm64), 1.05e-12 without (x86-64), against 3e-8
        // to 4e-8 about the origin, where the faces cancel less.
        const T max_at = std::max({std::abs(at[0]), std::abs(at[1]), std::abs(at[2])});
        ASSERT_NEAR(v, -1., 1e-12 + 6. * std::numeric_limits<T>::epsilon() * max_at);
        ASSERT_NEAR(v, about_origin, 1e-12 * scale);
        ASSERT_LE(std::abs(v + 1.), std::abs(about_origin + 1.) + 1e-15);
        if (at[0] == 0. || at[0] == -0.5) // the box holds the origin: integrated about the origin itself
            ASSERT_EQ(v, about_origin);
    }
}

namespace
{
    // a plate of 1 x 1 x h: below the plane z = 0, above a bicubic B-spline of spans x spans spans at z = h plus
    // relief(i, j) at its pole (i, j), four ruled sides; sewn (outwards)
    ShellId relief_plate(Model<T> &m, std::size_t spans, T h, const std::function<T(std::size_t, std::size_t)> &relief)
    {
        const std::size_t np = spans + 3;
        const auto kn = even_knots(spans, 3), k1 = even_knots(1, 1);
        std::vector<T> g(np); // the Greville abscissae: the poles of the plane z = 0
        for (std::size_t i{}; i < np; ++i)
            g[i] = (kn[i + 1] + kn[i + 2] + kn[i + 3]) / 3.;
        auto top = [&](std::size_t i, std::size_t j) { return point<T, 3>{g[i], g[j], h + relief(i, j)}; };
        points_vector<T, 3> net;
        for (std::size_t j{}; j < np; ++j)
            for (std::size_t i{}; i < np; ++i)
                net.push_back(top(i, j));
        // a side along u (at the row j) or along v (at the column i): from z = 0 up to the top
        auto side = [&](bool along_u, std::size_t at) {
            points_vector<T, 3> p;
            for (std::size_t q{}; q < np; ++q)
                p.push_back(along_u ? point<T, 3>{g[q], g[at], 0.} : point<T, 3>{g[at], g[q], 0.});
            for (std::size_t q{}; q < np; ++q)
                p.push_back(along_u ? top(q, at) : top(at, q));
            return std::make_shared<BSSurface<T, 3>>(p, kn, k1, 3, 1);
        };
        std::vector<FaceId> faces;
        for (const auto &s : std::vector<std::shared_ptr<Surface<T, 3>>>{std::make_shared<BSSurface<T, 3>>(net, kn, kn, 3, 3), side(true, 0), side(true, np - 1),
                                                                        side(false, 0), side(false, np - 1),
                                                                        quad({0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {1., 1., 0.})})
            faces.push_back(unwrap(make_face(m, s)));
        auto r = unwrap(sew(m, faces));
        REQUIRE(r.shells.size() == 1);
        return r.shells.front();
    }
}

TEST(tests_brep_solid, orientation_of_thin_plates_with_a_fine_relief)
{
    // a thin plate (h = 1e-2) whose top waves from pole to pole by 1.5 h: a relief at the scale of a span, much
    // finer than a panel of Bounded. Its knots are kept (the exact integral there), the sign is right: make_solid
    // keeps the plate outwards, check sees it outward, and a fuse with a box apart from it makes two solids
    const T h = 1e-2, a = 1.5 * h;
    {
        Model<T> m;
        const auto sh = relief_plate(m, 160, h, [a](std::size_t i, std::size_t) { return i % 2 ? a : -a; });
        const T v = signed_volume(m, sh);
        ASSERT_NEAR(v, h, 1e-6);
        ASSERT_NEAR(signed_volume(m, sh, 64, VolumeAccuracy::Bounded), v, 1e-12);
        ASSERT_EQ(detail::volume_sign(m, sh, 64), 1);
        const auto so = unwrap(make_solid(m, sh));
        ASSERT_GT(signed_volume(m, m.solid(so).outer), 0.);
        ASSERT_TRUE(check(m, ShapeId{so}).ok()) << dump(check(m, ShapeId{so}));
        const auto far = unwrap(make_solid(m, sewn_box(m, {2., 0., 0.})));
        const auto f = unwrap(fuse(m, ShapeId{so}, ShapeId{far}));
        ASSERT_EQ(f.solids.size(), 2u);
        ASSERT_TRUE(check(m, f.shape).ok()) << dump(check(m, f.shape));
        for (auto &fu : m.shell(m.solid(so).outer).faces)
            fu.orient = reverse(fu.orient);
        ASSERT_TRUE(check(m, ShapeId{so}).has(Issue::SolidNotOutward, so));
    }
    // a small n (k of 2): the second estimate is on 3 panels, not the same 2
    {
        Model<T> m;
        const auto sh = relief_plate(m, 58, h, [a](std::size_t i, std::size_t) { return i % 2 ? a : -a; });
        const auto so = unwrap(make_solid(m, sh, std::span<const ShellId>{}, std::size_t{32}));
        ASSERT_GT(signed_volume(m, m.solid(so).outer), 0.);
    }
    // a thinner plate (h = 1e-3) and a relief of 0.1 h: the slope missed is small (the knots are left out), but its
    // size over the plate is more than an eighth of the volume, and the sign is that of the exact integral
    {
        Model<T> m;
        const auto sh = relief_plate(m, 40, 1e-3, [](std::size_t i, std::size_t) { return i % 2 ? 1e-4 : -1e-4; });
        detail::LeftOut<T> left;
        (void)detail::face_volume_integral(m, m.shell(sh).faces.front().face, 64, VolumeAccuracy::Bounded, &left);
        ASSERT_TRUE(left.any);
        ASSERT_GT(left.volume, 2e-3 / 8.);
        ASSERT_EQ(detail::volume_sign(m, sh, 64), 1);
    }
    // reliefs of other periods and directions, at n from 16 to 128: no wrong sign
    const std::vector<std::function<T(std::size_t, std::size_t, T)>> reliefs{
        [](std::size_t i, std::size_t, T r) { return i % 2 ? r : -r; },
        [](std::size_t, std::size_t j, T r) { return j % 2 ? r : -r; },
        [](std::size_t i, std::size_t, T r) { return i % 3 == 0 ? 2. * r : -r; },
        [](std::size_t i, std::size_t, T r) { return (i / 2) % 2 ? r : -r; },
        [](std::size_t i, std::size_t j, T r) { return (i + j) % 2 ? r : -r; },
        [](std::size_t i, std::size_t j, T r) { return r * std::sin(1.7 * T(i)) * std::cos(2.3 * T(j)); }};
    for (std::size_t p{}; p < reliefs.size(); ++p)
        for (std::size_t spans : {20u, 58u})
            for (const T ratio : {0.3, 2.5})
            {
                INFO(p, " ", spans, " ", ratio);
                Model<T> m;
                const auto sh = relief_plate(m, spans, h, [&](std::size_t i, std::size_t j) { return reliefs[p](i, j, ratio * h); });
                for (std::size_t n : {16u, 32u, 64u, 128u})
                    ASSERT_EQ(detail::volume_sign(m, sh, n), 1);
            }
}

namespace
{
    // knots inserted at the middle of the widest span until s has as many spans each way: the same surface
    template <typename S>
    void refine_knots(S &s, std::size_t spans)
    {
        auto distinct = [](std::vector<T> k) {
            k.erase(std::unique(k.begin(), k.end()), k.end());
            return k;
        };
        for (bool along_v : {false, true})
            for (auto k = distinct(along_v ? s.knotsFlatsV() : s.knotsFlatsU()); k.size() <= spans; k = distinct(along_v ? s.knotsFlatsV() : s.knotsFlatsU()))
            {
                std::size_t w{};
                for (std::size_t i = 1; i + 1 < k.size(); ++i)
                    if (k[i + 1] - k[i] > k[w + 1] - k[w])
                        w = i;
                const T x = (k[w] + k[w + 1]) / 2.;
                along_v ? s.insertKnotV(x) : s.insertKnotU(x);
            }
    }
}

TEST(tests_brep_solid, relief_does_not_depend_on_the_knots)
{
    // two blade roots, their B-spline faces as they are and with knots inserted (60 spans each way): the slope a
    // panel misses is that of the shape, the same up to the points it is taken at, and the knots of the refined
    // faces are left out, those of the rational one (a second derivative uneven from span to span) too
    for (const std::string name : {"trailing", "leading"})
    {
        INFO(name);
        auto m = unwrap(io::read_brep_file<T>(std::string(GBS_TESTS_IN_DIR) + "/blade_root_" + name + "_edge.json"));
        const auto sid = m.solid(m.ids<SolidId>().front()).outer;
        const int sign = signed_volume(m, sid) > 0. ? 1 : -1;
        int refined{};
        for (auto f : m.ids<FaceId>())
        {
            auto &face = m.face(f);
            const auto [u1, u2, v1, v2] = face.surface->bounds();
            auto missed = [&](const Surface<T, 3> &s) {
                const auto shape = detail::surface_shape(s, point<T, 2>{u1, v1}, point<T, 2>{u2, v2}, std::size_t{4});
                REQUIRE(shape.has_value());
                return shape->missed;
            };
            auto refine = [&]<typename S>(const S &s) {
                auto fine = std::make_shared<S>(s);
                refine_knots(*fine, 60);
                const T a = missed(s), b = missed(*fine);
                ASSERT_LE(a, b * 1.01 + 1e-10);
                ASSERT_LE(b, a * 2. + 1e-10);
                face.surface = fine;
                detail::LeftOut<T> left;
                const T v = detail::face_volume_integral(m, f, 64, VolumeAccuracy::Bounded, &left);
                ASSERT_TRUE(left.any);
                ASSERT_LE(std::abs(v - face_volume_integral(m, f, 64)), left.volume);
                ++refined;
            };
            if (const auto b = std::dynamic_pointer_cast<BSSurface<T, 3>>(face.surface))
                refine(*b);
            else if (const auto b = std::dynamic_pointer_cast<BSSurfaceRational<T, 3>>(face.surface))
                refine(*b);
        }
        ASSERT_EQ(refined, 4);
        ASSERT_EQ(detail::volume_sign(m, sid, 64), sign);
    }
}

namespace
{
    // a thin plate (1 x 1 x h, tilted) whose two faces are rational bicubics of n x n spans, its top waving from pole
    // to pole (relief(i, j)), the weights weight(u, v) at the Greville abscissae; x sheared by shear y. Its four sides
    // are rational too
    template <typename Relief, typename Weight>
    auto rational_plate(Model<T> &m, std::size_t n, T h, T shear, const Relief &relief, const Weight &weight) -> ShellId
    {
        const std::size_t np = n + 3;
        const T ct = std::cos(0.896), st = std::sin(0.896);
        std::vector<T> kn{0., 0., 0., 0.}, k1{0., 0., 1., 1.}, g(np);
        for (std::size_t i = 1; i < n; ++i)
            kn.push_back(T(i) / T(n));
        for (int i{}; i < 4; ++i)
            kn.push_back(1.);
        for (std::size_t i{}; i < np; ++i)
            g[i] = (kn[i + 1] + kn[i + 2] + kn[i + 3]) / 3.;
        auto pole = [&](bool top, std::size_t i, std::size_t j) -> point<T, 4> {
            const T x = g[i] + shear * g[j], d = top ? h + relief(i, j) : 0., w = weight(g[i], g[j]);
            return {(x * ct - d * st) * w, g[j] * w, (x * st + d * ct) * w, w};
        };
        std::vector<std::shared_ptr<Surface<T, 3>>> s;
        for (bool top : {true, false})
        {
            points_vector<T, 4> q;
            for (std::size_t j{}; j < np; ++j)
                for (std::size_t i{}; i < np; ++i)
                    q.push_back(pole(top, i, j));
            s.push_back(std::make_shared<BSSurfaceRational<T, 3>>(q, kn, kn, 3, 3));
        }
        for (std::size_t k{}; k < 4; ++k)
        {
            points_vector<T, 4> q;
            const std::size_t at = k % 2 ? np - 1 : 0;
            for (bool top : {false, true})
                for (std::size_t t{}; t < np; ++t)
                    q.push_back(k < 2 ? pole(top, t, at) : pole(top, at, t));
            s.push_back(std::make_shared<BSSurfaceRational<T, 3>>(q, kn, k1, 3, 1));
        }
        std::vector<FaceId> faces;
        for (const auto &x : s)
            faces.push_back(unwrap(make_face(m, x)));
        auto r = unwrap(sew(m, faces));
        REQUIRE(r.shells.size() == 1);
        return r.shells.front();
    }
}

TEST(tests_brep_solid, orientation_of_thin_rational_plates)
{
    // the relief of a rational surface is measured on its geometry: weights from 1 to 46 along u (constant along v)
    // shrank the relief of the homogeneous control points where they are small, and a plate of 5.12e-3 under a relief
    // of 4.86e-3 lost its knots, its bounded volume of the wrong sign. Its knots are kept now: make_solid keeps it
    // outwards, check sees it outward
    const auto wave = [](std::size_t i, std::size_t) {
        const T a = 4.86e-3, b = -0.07389579655;
        return a * ((1. - std::abs(b)) * std::sin(2.114575758 * T(i) + 0.4653166586) + b * std::sin(1.093417701 * T(i) + 1.478260826));
    };
    {
        Model<T> m;
        const auto sh = rational_plate(m, 72, 5.12e-3, 0., wave, [](T u, T) { return std::pow(10., 1.66 * u); });
        const T v = signed_volume(m, sh);
        ASSERT_GT(v, 0.);
        const auto &top = dynamic_cast<const BSSurfaceRational<T, 3> &>(*m.face(m.shell(sh).faces.front().face).surface);
        ASSERT_FALSE(detail::surface_shape(top, point<T, 2>{0., 0.}, point<T, 2>{1., 1.}, std::size_t{4}).has_value());
        const auto so = unwrap(make_solid(m, sh));
        ASSERT_NEAR(signed_volume(m, m.solid(so).outer), v, 1e-12);
        ASSERT_TRUE(check(m, ShapeId{so}).ok()) << dump(check(m, ShapeId{so}));
    }
    // the measure does not change when the weights are all scaled, and a polynomial surface written as a rational
    // one of weights 1 misses the same slope
    {
        const std::size_t n = 40, np = n + 3;
        std::vector<T> kn{0., 0., 0., 0.};
        for (std::size_t i = 1; i < n; ++i)
            kn.push_back(T(i) / T(n));
        for (int i{}; i < 4; ++i)
            kn.push_back(1.);
        points_vector<T, 3> p;
        for (std::size_t j{}; j < np; ++j)
            for (std::size_t i{}; i < np; ++i)
                p.push_back({T(i) / T(np - 1), T(j) / T(np - 1), 0.3 * std::sin(0.4 * T(i)) * std::cos(0.3 * T(j))});
        auto rational = [&](T scale) {
            points_vector<T, 4> q;
            for (const auto &x : p)
                q.push_back({x[0] * scale, x[1] * scale, x[2] * scale, scale});
            return BSSurfaceRational<T, 3>{q, kn, kn, 3, 3};
        };
        auto missed = [](const Surface<T, 3> &s) {
            const auto shape = detail::surface_shape(s, point<T, 2>{0., 0.}, point<T, 2>{1., 1.}, std::size_t{4});
            REQUIRE(shape.has_value());
            return shape->missed;
        };
        const T a = missed(BSSurface<T, 3>{p, kn, kn, 3, 3});
        ASSERT_GT(a, 0.);
        ASSERT_NEAR(missed(rational(1.)), a, 1e-12);
        ASSERT_NEAR(missed(rational(7.)), a, 1e-12);
    }
    // weights up to 100 each way (rising, a dip, a narrow bump), parametrizations straight and sheared, reliefs of
    // 0.3 and 2.5 times the thickness, n from 16 to 128: no wrong sign
    const std::vector<std::function<T(T, T)>> weights{
        [](T u, T v) { return std::pow(100., u) * std::pow(100., 1. - v); },
        [](T u, T v) { return std::pow(46., -std::abs(2. * u - 1.)) * std::pow(10., v); },
        [](T u, T) { return 1. + 99. * std::exp(-std::pow((u - 0.37) / 0.05, 2)); }};
    const std::vector<std::function<T(std::size_t, std::size_t, T)>> reliefs{
        [](std::size_t i, std::size_t, T r) { return i % 2 ? r : -r; },
        [](std::size_t i, std::size_t j, T r) { return r * std::sin(1.7 * T(i)) * std::cos(2.3 * T(j)); }};
    for (std::size_t w{}; w < weights.size(); ++w)
        for (std::size_t p{}; p < reliefs.size(); ++p)
            for (const T shear : {0., 0.9})
                for (const T ratio : {0.3, 2.5})
                {
                    INFO(w, " ", p, " ", shear, " ", ratio);
                    const T h = 5e-3;
                    Model<T> m;
                    const auto sh = rational_plate(m, 16, h, shear, [&](std::size_t i, std::size_t j) { return reliefs[p](i, j, ratio * h); }, weights[w]);
                    const int sign = signed_volume(m, sh) > 0. ? 1 : -1;
                    for (std::size_t n : {16u, 32u, 64u, 128u})
                        ASSERT_EQ(detail::volume_sign(m, sh, n), sign);
                }
}
