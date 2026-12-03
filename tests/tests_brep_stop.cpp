// Cooperative stop of the long operations (`StopRequested`, `BuildErrc::Cancelled`): asked
// before, during and after each of them, the model left as it was; the delay of a stop asked
// from another thread measured on heavy cases built by program.
#include <doctest_gtest.hpp>
#include <gbs-brep/blend.h>
#include <gbs-brep/boolean.h>
#include <gbs-brep/equal.h>
#include <gbs-brep/full_round.h>
#include <gbs-brep/mesh.h>
#include <gbs-brep/pipe.h>
#include <gbs-brep/section.h>
#include <gbs-brep/split.h>
#include <gbs-brep/sweep.h>
#include <gbs-io/step/reader.h>
#include <gbs-io/step/writer.h>
#include <blade_fixture.h>

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <ostream>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

#ifdef GBS_USE_MODULES
    import vecop;
#endif

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
    using Clock = std::chrono::steady_clock;
    constexpr T pi = std::numbers::pi_v<T>;
    const point<T, 3> X{1., 0., 0.}, Y{0., 1., 0.}, Z{0., 0., 1.};

    // ---- shapes

    /// A planar face on the polygon p (its plane through p[0], normal along (p1 - p0) x (p2 - p0)).
    FaceId polygon(Model<T> &m, const std::vector<point<T, 3>> &p)
    {
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < p.size(); ++i)
            e.push_back(unwrap(make_edge(m, p[i], p[(i + 1) % p.size()])));
        auto x = p[1] - p[0];
        x = x / norm(x);
        auto n = cross(p[1] - p[0], p[2] - p[0]);
        n = n / norm(n);
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0], n, x}}, std::array<T, 4>{-100., 100., -100., 100.}),
                                unwrap(make_wire(m, e))));
    }

    /// The disk of radius r centred at o, normal z.
    FaceId disk(Model<T> &m, T r, const point<T, 3> &o, const point<T, 3> &z = Z, const point<T, 3> &x = X)
    {
        const ax2<T, 3> ax{{o, z, x}};
        const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(r, r, ax)));
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2 * r, 2 * r, -2 * r, 2 * r}),
                                unwrap(make_wire(m, std::vector<EdgeId>{e}))));
    }

    SolidId solid_of(Model<T> &m, const BuildResult<SweepResult<T>> &r) { return explore<SolidId>(m, unwrap(r).shape).front(); }

    /// The box [o, o + (a, b, c)].
    SolidId box(Model<T> &m, T a, T b, T c, const point<T, 3> &o = {})
    {
        return solid_of(m, make_prism(m, polygon(m, {o, o + point<T, 3>{a, 0., 0.}, o + point<T, 3>{a, b, 0.}, o + point<T, 3>{0., b, 0.}}),
                                      point<T, 3>{0., 0., c}));
    }

    /// The cylinder of radius r and height h on the disk centred at o.
    SolidId cylinder(Model<T> &m, T r, T h, const point<T, 3> &o = {})
    {
        return solid_of(m, make_prism(m, disk(m, r, o), point<T, 3>{0., 0., h}));
    }

    /// The sphere of radius r centred at o: a half disk turned round the axis through o along z.
    SolidId sphere(Model<T> &m, T r, const point<T, 3> &o)
    {
        const ax2<T, 3> ax{{o, -1. * Y, X}};
        const auto arc = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(r, r, ax, -pi / 2, pi / 2)));
        const auto diameter = unwrap(make_edge(m, o + point<T, 3>{0., 0., r}, o - point<T, 3>{0., 0., r}));
        const auto f = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2 * r, 2 * r, -2 * r, 2 * r}),
                                        unwrap(make_wire(m, std::vector<EdgeId>{arc, diameter}))));
        return solid_of(m, make_revolution(m, f, ax1<T, 3>{{o, Z}}));
    }

    /// The edge of the solid whose middle is nearest p.
    EdgeId edge_near(const Model<T> &m, SolidId s, const point<T, 3> &p)
    {
        EdgeId best{};
        T d = std::numeric_limits<T>::max();
        for (auto e : explore<EdgeId>(m, ShapeId{s}))
        {
            const auto &ed = m.edge(e);
            if (ed.degenerate)
                continue;
            const T x = norm(ed.curve->value((ed.u1 + ed.u2) / 2.) - p);
            if (x < d)
                d = x, best = e;
        }
        return best;
    }

    /// The heavy case: a plate of n x n cells pierced by a pin in each cell (cylinders through it) and
    /// spheres half sunk in it between them; `tool` is the compound of the pins and of the spheres.
    struct Plate
    {
        SolidId plate;
        ShapeId tool;
    };
    Plate pierced_plate(Model<T> &m, int n)
    {
        Plate p;
        p.plate = box(m, T(n), T(n), 1.);
        std::vector<ShapeId> tools;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
            {
                tools.push_back(cylinder(m, 0.2, 2., {i + 0.5, j + 0.5, -0.5}));
                if (i + 1 < n && j + 1 < n)
                    tools.push_back(sphere(m, 0.3, {i + 1., j + 1., 1.}));
            }
        p.tool = unwrap(make_compound(m, tools));
        return p;
    }

    // ---- checks

    /// The model `after` has the same entities alive as `before`, equal (`brep::equal`) once the
    /// dead ones (those an operation added and erased) are compacted away.
    void expect_intact(const Model<T> &before, const Model<T> &after)
    {
        auto a = before, b = after;
        a.compact();
        b.compact();
        const auto d = first_difference(a, b);
        INFO((d ? *d : std::string{}));
        REQUIRE_FALSE(d.has_value());
    }

    /// The result of the operation `op` stopped: `Cancelled`, without entities, "<op>: stopped on request".
    template <typename R>
    void expect_cancelled(const R &r, std::string_view op)
    {
        REQUIRE_FALSE(r.has_value());
        INFO(r.error().message);
        REQUIRE(r.error().code == BuildErrc::Cancelled);
        REQUIRE(r.error().shapes.empty());
        REQUIRE(r.error().message == std::string{op} + ": stopped on request");
    }

    /**
     * The stop asked of the operation `op(m, stop)`, named `name`, before it starts, at each of its
     * stop points (all of them up to 100, a sample of 50 beyond), and after it ends: the operation
     * fails with `Cancelled` ("<name>: stopped on request"), the model as it was, until the stop is
     * not asked; then it succeeds, as without stop. Returns the number of stop points of a complete run.
     */
    template <typename Op>
    std::size_t expect_stops(Model<T> &m, std::string_view name, Op op)
    {
        const auto before = m;
        // before it starts
        expect_cancelled(op(m, [] { return true; }), name);
        expect_intact(before, m);
        // a complete run, its stop points counted
        std::size_t calls{};
        {
            auto r = op(m, [&] {
                ++calls;
                return false;
            });
            REQUIRE(r.has_value());
        }
        REQUIRE(calls > 0);
        m = before;
        // during: from the k-th stop point on
        std::vector<std::size_t> ks;
        const std::size_t step = calls <= 100 ? 1 : calls / 50;
        for (std::size_t k = 1; k <= calls; k += step)
            ks.push_back(k);
        ks.push_back(calls);
        for (auto k : ks)
        {
            INFO("stop from the stop point " << k << " of " << calls);
            std::size_t c{};
            expect_cancelled(op(m, [&] { return ++c >= k; }), name);
            expect_intact(before, m);
        }
        // a callback that throws, halfway: a request to stop
        {
            std::size_t c{};
            expect_cancelled(op(m, [&]() -> bool {
                if (++c >= (calls + 1) / 2)
                    throw std::runtime_error("callback failed");
                return false;
            }), name);
            expect_intact(before, m);
        }
        // after it ends (never asked during the run), then without stop: the operation succeeds
        bool done = false;
        {
            auto r = op(m, [&] { return done; });
            REQUIRE(r.has_value());
            done = true;
        }
        m = before;
        REQUIRE(op(m, {}).has_value());
        return calls;
    }

    /**
     * The operation `op(stop)` run in a thread, the stop asked from this one at the `at`-th stop point
     * of the operation: the delay from the request to the end of the operation (cancelled) in seconds.
     * The operation waits in that stop point until the stop is asked, then goes on as if the request
     * had come just after it: it sees it at the next one, the whole time between the two in the delay.
     * The place of the request thus depends neither on the speed of the machine nor on its load (asked
     * after a fixed time, it could come after the last stop point, the operation then succeeding).
     */
    template <typename Op>
    double stop_delay(Op op, std::size_t at)
    {
        std::atomic<bool> reached{false}, asked{false}, ended{false};
        std::size_t points{};
        StopRequested stop = [&] {
            if (++points != at)
                return asked.load();
            reached.store(true);
            while (!asked.load())
                std::this_thread::yield();
            return false;
        };
        BuildErrc code{};
        bool failed = false;
        Clock::time_point end;
        std::thread worker{[&] {
            const auto r = op(stop);
            end = Clock::now();
            failed = !r.has_value();
            if (failed)
                code = r.error().code;
            ended.store(true);
        }};
        while (!reached.load() && !ended.load())
            std::this_thread::yield();
        const auto t0 = Clock::now();
        asked.store(true);
        worker.join();
        INFO("stop asked at the stop point " << at << ", " << points << " reached");
        REQUIRE(reached.load()); // (else the operation has fewer stop points)
        REQUIRE(failed);         // (else none after it)
        REQUIRE(code == BuildErrc::Cancelled);
        return std::chrono::duration<double>(end - t0).count();
    }

    /// A complete run of an operation: its time, its stop points, the longest time between two of them
    /// (from its start to the first and from the last to its end included: the delay of a stop at worst).
    struct Run
    {
        double time{}, gap{};
        std::size_t points{};
    };
    std::ostream &operator<<(std::ostream &os, const Run &r)
    {
        return os << r.time << " s, " << r.points << " stop points, the longest time between two " << r.gap << " s";
    }

    template <typename Op>
    Run longest_gap(Op op)
    {
        auto last = Clock::now();
        const auto start = last;
        double gap{};
        std::size_t points{};
        StopRequested stop = [&] {
            ++points;
            const auto now = Clock::now();
            gap = std::max(gap, std::chrono::duration<double>(now - last).count());
            last = now;
            return false;
        };
        REQUIRE(op(stop).has_value());
        const auto end = Clock::now();
        gap = std::max(gap, std::chrono::duration<double>(end - last).count());
        return {std::chrono::duration<double>(end - start).count(), gap, points};
    }

    /// The largest delay of a stop the test accepts: the second of the requirement on a workstation,
    /// 5 s on the shared machines of a continuous integration (`CI` set), slower and loaded.
    double delay_limit() { return std::getenv("CI") ? 5. : 1.; }

    /// The two blades of the B-spline cases: one skinned through n twisted sections, cut by a copy of it
    /// twisted and moved a little (their faces close over their whole extent).
    std::pair<ShapeId, ShapeId> close_blades(Model<T> &m, int n)
    {
        std::vector<T> zs, twists, twists2;
        for (int i = 0; i < n; ++i)
        {
            zs.push_back(2. * i / (n - 1));
            twists.push_back(-0.4 + 0.8 * i / (n - 1) + 0.05 * std::sin(3. * i));
            twists2.push_back(twists.back() + 0.02);
        }
        const auto a = ShapeId{blade_fixture::blade(m, zs, twists)};
        return {a, copy_shape(m, ShapeId{blade_fixture::blade(m, zs, twists2)}, Placement<T>{.t = {0.01, 0.005, 0.3}})};
    }

    // ---- geometry that throws: an internal step of an operation that fails with an exception other
    //      than a BRepError (the `catch (...)` of the operations)

    /// The evaluations of the faulty geometry counted, the `fault`-th and all the following ones
    /// throwing `std::runtime_error` (none when `fault` is 0).
    struct Faults
    {
        std::atomic<std::size_t> calls{}, fault{};
        void hit()
        {
            const auto c = ++calls;
            if (const auto f = fault.load(); f != 0 && c >= f)
                throw std::runtime_error("faulty geometry");
        }
    };

    /// The surface `basis`, its evaluations counted by `faults`: neither an elementary surface nor a
    /// B-spline, the copies of the operations share it as it is (an identity placement) or move it
    /// (`MovedSurface`), which evaluates it.
    class FaultySurface : public Surface<T, 3>
    {
        std::shared_ptr<Surface<T, 3>> s_;
        std::shared_ptr<Faults> f_;

    public:
        FaultySurface(std::shared_ptr<Surface<T, 3>> s, std::shared_ptr<Faults> f) : s_{std::move(s)}, f_{std::move(f)} {}
        auto value(T u, T v, size_t du = 0, size_t dv = 0) const -> point<T, 3> override
        {
            f_->hit();
            return s_->value(u, v, du, dv);
        }
        auto bounds() const -> std::array<T, 4> override { return s_->bounds(); }
    };

    /// The curve `basis`, its evaluations counted by `faults`, as `FaultySurface`.
    class FaultyCurve : public Curve<T, 3>
    {
        std::shared_ptr<Curve<T, 3>> c_;
        std::shared_ptr<Faults> f_;

    public:
        FaultyCurve(std::shared_ptr<Curve<T, 3>> c, std::shared_ptr<Faults> f) : c_{std::move(c)}, f_{std::move(f)} {}
        auto value(T u, size_t d = 0) const -> std::array<T, 3> override
        {
            f_->hit();
            return c_->value(u, d);
        }
        auto bounds() const -> std::array<T, 2> override { return c_->bounds(); }
    };

    /// The square [o, o + (a, a, 0)] on a faulty plane, its first side on a faulty segment.
    FaceId faulty_square(Model<T> &m, T a, const point<T, 3> &o, const std::shared_ptr<Faults> &f)
    {
        const std::vector<point<T, 3>> p{o, o + point<T, 3>{a, 0., 0.}, o + point<T, 3>{a, a, 0.}, o + point<T, 3>{0., a, 0.}};
        std::vector<EdgeId> e;
        const auto side = std::make_shared<FaultyCurve>(std::make_shared<BSCurve<T, 3>>(build_segment(p[0], p[1])), f);
        e.push_back(unwrap(make_edge(m, side, side->bounds()[0], side->bounds()[1])));
        for (std::size_t i = 1; i < p.size(); ++i)
            e.push_back(unwrap(make_edge(m, p[i], p[(i + 1) % p.size()])));
        const auto plane = std::make_shared<Plane<T>>(ax2<T, 3>{{o, Z, X}}, std::array<T, 4>{-100., 100., -100., 100.});
        return unwrap(make_face(m, std::make_shared<FaultySurface>(plane, f), unwrap(make_wire(m, e))));
    }

    /**
     * The geometry of `faults` throwing from its k-th evaluation during the operation `op(m)`, for k
     * sampled over a complete run (all up to 60, a sample of 40 beyond): when the exception goes out
     * of the operation, it is the one thrown, and the model is as it was; a failure returned leaves it
     * as it was too. Returns the number of runs the exception went through.
     */
    template <typename Op>
    std::size_t expect_rolled_back_on_throw(Model<T> &m, Faults &faults, Op op)
    {
        const auto before = m;
        faults.fault = 0;
        faults.calls = 0;
        REQUIRE(op(m).has_value());
        const std::size_t calls = faults.calls;
        REQUIRE(calls > 0);
        m = before;
        const std::size_t step = calls <= 60 ? 1 : calls / 40;
        std::size_t thrown{};
        for (std::size_t k = 1; k <= calls; k += step)
        {
            INFO("throw from the evaluation " << k << " of " << calls);
            faults.calls = 0;
            faults.fault = k;
            bool succeeded = false;
            try
            {
                succeeded = op(m).has_value();
            }
            catch (const std::runtime_error &e)
            {
                REQUIRE(std::string{e.what()} == "faulty geometry");
                ++thrown;
            }
            faults.fault = 0;
            if (succeeded) // (an evaluation that throws, caught inside and done otherwise)
                m = before;
            else
                expect_intact(before, m);
        }
        return thrown;
    }

    /// The text of a STEP file of the shapes.
    std::string step_text(const Model<T> &m, const std::vector<ShapeId> &shapes)
    {
        return unwrap(step::write_step(m, std::span<const ShapeId>{shapes})).first;
    }
}

TEST(tests_brep_stop, no_stop_asked)
{
    // an empty stop is never called; a stop never asked changes nothing to the result
    Model<T> m;
    const auto a = box(m, 2., 2., 2.);
    const auto b = cylinder(m, 0.5, 4., {1., 1., -1.});
    auto m1 = m, m2 = m;
    const auto r1 = unwrap(cut(m1, a, b));
    BooleanOptions<T> o;
    o.stop = [] { return false; };
    const auto r2 = unwrap(cut(m2, a, b, o));
    ASSERT_EQ(r1.shape, r2.shape);
    expect_intact(m1, m2);
    ASSERT_EQ(std::string{to_string(BuildErrc::Cancelled)}, "cancelled");
}

TEST(tests_brep_stop, boolean)
{
    Model<T> m;
    const auto a = box(m, 2., 2., 2.);
    const auto b = cylinder(m, 0.5, 4., {1., 1., -1.});
    const auto c = sphere(m, 0.8, {2., 2., 2.});
    for (auto op : {BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Common})
        for (const auto &tool : {ShapeId{b}, ShapeId{c}})
        {
            const auto n = expect_stops(m, "boolean", [&](Model<T> &x, StopRequested stop) {
                BooleanOptions<T> o;
                o.stop = std::move(stop);
                return boolean(x, op, a, tool, o);
            });
            MESSAGE("boolean: " << n << " stop points");
        }
}

TEST(tests_brep_stop, section_and_split)
{
    Model<T> m;
    const auto a = box(m, 2., 2., 2.);
    const auto b = sphere(m, 0.8, {2., 2., 2.});
    expect_stops(m, "section", [&](Model<T> &x, StopRequested stop) {
        SectionOptions<T> o;
        o.stop = std::move(stop);
        return section(x, a, b, o);
    });
    const auto plane = std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 1.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.});
    expect_stops(m, "section", [&](Model<T> &x, StopRequested stop) {
        SectionOptions<T> o;
        o.stop = std::move(stop);
        return section(x, a, plane, std::optional<std::array<T, 4>>{}, o);
    });
    expect_stops(m, "split", [&](Model<T> &x, StopRequested stop) {
        SectionOptions<T> o;
        o.stop = std::move(stop);
        return split(x, a, b, o);
    });
}

TEST(tests_brep_stop, mesh)
{
    Model<T> m;
    const auto a = box(m, 2., 2., 2.);
    const auto b = sphere(m, 0.8, {2., 2., 2.});
    const auto s = unwrap(fuse(m, a, b)).shape;
    const auto n = expect_stops(m, "mesh", [&](Model<T> &x, StopRequested stop) {
        MeshOptions<T> o;
        o.stop = std::move(stop);
        return mesh(x, s, o);
    });
    MESSAGE("mesh: " << n << " stop points");
    // a stop inside the refinement of a face: the builder gives Cancelled for that face, and meshes
    // it afterwards
    MeshOptions<T> o;
    bool stop = true;
    o.stop = [&] { return stop; };
    MeshBuilder<T> mb{m, s, o};
    const auto faces = explore<FaceId>(m, s);
    const auto f = *std::ranges::find_if(faces, [&](FaceId x) { return dynamic_cast<const SphericalSurface<T> *>(m.face(x).surface.get()); });
    expect_cancelled(mb.face(f), "mesh");
    stop = false;
    ASSERT_TRUE(mb.face(f).has_value());
}

TEST(tests_brep_stop, read_step)
{
    // read into a model that already holds shapes: they stay as they were
    Model<T> src;
    const auto a = box(src, 2., 2., 2.);
    const auto b = sphere(src, 0.8, {2., 2., 2.});
    const auto c = cylinder(src, 0.5, 3., {5., 0., 0.});
    const auto text = step_text(src, {unwrap(fuse(src, a, b)).shape, ShapeId{c}});
    Model<T> m;
    box(m, 1., 1., 1., {-3., 0., 0.});
    const auto n = expect_stops(m, "read_step", [&](Model<T> &x, StopRequested stop) {
        step::StepReadOptions o;
        o.stop = std::move(stop);
        return step::read_step(x, text, o);
    });
    MESSAGE("read_step: " << n << " stop points");
    // stop points all along the reading: while the text is parsed (no face read yet) and along the
    // final check (all of them read; each face checked, then integrated)
    {
        auto x = m;
        std::vector<std::size_t> faces;
        step::StepReadOptions o;
        o.stop = [&] {
            faces.push_back(x.ids<FaceId>().size());
            return false;
        };
        const auto before = x.ids<FaceId>().size();
        REQUIRE(step::read_step(x, text, o).has_value());
        const auto after = x.ids<FaceId>().size();
        CHECK(std::ranges::count(faces, before) >= 4); // (three of the parsing, then the first face)
        CHECK(std::size_t(std::ranges::count(faces, after)) >= 2 * (after - before));
    }
    // strict or not
    expect_stops(m, "read_step", [&](Model<T> &x, StopRequested stop) {
        step::StepReadOptions o;
        o.strict = true;
        o.stop = std::move(stop);
        return step::read_step(x, text, o);
    });
}

TEST(tests_brep_stop, sweeps)
{
    Model<T> m;
    const auto square = polygon(m, {{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}});
    expect_stops(m, "make_prism", [&](Model<T> &x, StopRequested stop) {
        SweepOptions<T> o;
        o.stop = std::move(stop);
        return make_prism(x, square, point<T, 3>{0., 0., 2.}, o);
    });
    const auto rect = polygon(m, {{2., 0., 0.}, {3., 0., 0.}, {3., 0., 1.}, {2., 0., 1.}});
    for (const T angle : {pi, 2 * pi})
        expect_stops(m, "make_revolution", [&](Model<T> &x, StopRequested stop) {
            SweepOptions<T> o;
            o.stop = std::move(stop);
            return make_revolution(x, rect, ax1<T, 3>{{{0., 0., 0.}, Z}}, angle, o);
        });
    // a disk along an elbow: segment, quarter of circle, segment
    const auto d = disk(m, 0.5, {0., 0., 0.});
    const auto e1 = unwrap(make_edge(m, point<T, 3>{0., 0., 0.}, point<T, 3>{0., 0., 3.}));
    const auto arc = std::make_shared<EllipseCurve<T>>(2., 2., ax2<T, 3>{{{2., 0., 3.}, {0., 1., 0.}, {-1., 0., 0.}}}, 0., pi / 2);
    const auto e2 = unwrap(make_edge(m, arc));
    const auto e3 = unwrap(make_edge(m, arc->value(pi / 2), point<T, 3>{6., 0., 5.}));
    const auto elbow = unwrap(make_wire(m, std::vector<EdgeId>{e1, e2, e3}));
    expect_stops(m, "make_pipe", [&](Model<T> &x, StopRequested stop) {
        PipeOptions<T> o;
        o.stop = std::move(stop);
        return make_pipe(x, d, elbow, o);
    });
}

TEST(tests_brep_stop, blends)
{
    Model<T> m;
    const auto s = box(m, 2., 1., 1.5);
    const std::vector<EdgeId> edges{edge_near(m, s, {1., 0., 1.5}), edge_near(m, s, {2., 0., 0.75}), edge_near(m, s, {2., 0.5, 1.5})};
    const auto n = expect_stops(m, "fillet", [&](Model<T> &x, StopRequested stop) {
        FilletOptions<T> o;
        o.stop = std::move(stop);
        return fillet(x, s, edges, 0.2, o);
    });
    MESSAGE("fillet: " << n << " stop points");
    // a full round (stage 8, PR 6): the stop points of the blend it is built on (not in the march of
    // its geometry); a stadium rib, its rounded ends
    {
        Model<T> mr;
        const T L = 2., r = 0.25;
        const point<T, 3> X{1., 0., 0.};
        auto arc = [&](const point<T, 3> &c, T a1, T a2) {
            return unwrap(make_edge(mr, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(r, r, ax2<T, 3>{{c, Z, X}}, a1, a2)}));
        };
        const std::vector<EdgeId> e{unwrap(make_edge(mr, point<T, 3>{0., -r, 0.}, point<T, 3>{L, -r, 0.})), arc({L, 0., 0.}, -pi / 2., pi / 2.),
                                    unwrap(make_edge(mr, point<T, 3>{L, r, 0.}, point<T, 3>{0., r, 0.})), arc({0., 0., 0.}, pi / 2., 3. * pi / 2.)};
        const auto f = unwrap(make_face(mr, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(mr, e))));
        const auto rib = explore<SolidId>(mr, unwrap(make_prism(mr, f, point<T, 3>{0., 0., 1.})).shape).front();
        auto face_where = [&](auto &&keep) {
            for (auto g : explore<FaceId>(mr, ShapeId{rib}))
                if (std::ranges::all_of(explore<VertexId>(mr, ShapeId{g}), [&](VertexId v) { return keep(mr.vertex(v).pnt); }))
                    return g;
            return FaceId{};
        };
        const std::vector<FaceId> f1{face_where([&](const point<T, 3> &p) { return std::abs(p[1] + r) < 1e-12; })},
            top{face_where([&](const point<T, 3> &p) { return std::abs(p[2] - 1.) < 1e-12; })}, f2{face_where([&](const point<T, 3> &p) { return std::abs(p[1] - r) < 1e-12; })};
        const auto nr = expect_stops(mr, "fillet_full_round", [&](Model<T> &x, StopRequested stop) {
            FilletOptions<T> o;
            o.stop = std::move(stop);
            return fillet_full_round(x, rib, f1, top, f2, o);
        });
        MESSAGE("fillet_full_round: " << nr << " stop points");
    }
    // a full round on sets of faces (stage 8, PR 7): a wall bent in L, each flank a plane, a
    // cylinder and a plane; the stop points of its pieces and of the chain of blends
    {
        Model<T> mw;
        const T L = 2., rho = 1., W = 0.5;
        const point<T, 3> X{1., 0., 0.};
        auto line = [&](const point<T, 3> &a, const point<T, 3> &b) { return unwrap(make_edge(mw, a, b)); };
        auto arc = [&](const point<T, 3> &c, T rad, T a1, T a2, const point<T, 3> &n) {
            return unwrap(make_edge(mw, std::shared_ptr<Curve<T, 3>>{std::make_shared<EllipseCurve<T>>(rad, rad, ax2<T, 3>{{c, n, X}}, a1, a2)}));
        };
        const std::vector<EdgeId> e{line({-L, 0., 0.}, {0., 0., 0.}), arc({0., rho, 0.}, rho, -pi / 2., 0., Z), line({rho, rho, 0.}, {rho, rho + L, 0.}),
                                    line({rho, rho + L, 0.}, {rho + W, rho + L, 0.}), line({rho + W, rho + L, 0.}, {rho + W, rho, 0.}),
                                    arc({0., rho, 0.}, rho + W, 0., pi / 2., {0., 0., -1.}), line({0., -W, 0.}, {-L, -W, 0.}), line({-L, -W, 0.}, {-L, 0., 0.})};
        const auto f = unwrap(make_face(mw, std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 0.}, Z, X}}, std::array<T, 4>{-10., 10., -10., 10.}), unwrap(make_wire(mw, e))));
        const auto wall = explore<SolidId>(mw, unwrap(make_prism(mw, f, point<T, 3>{0., 0., 1.})).shape).front();
        std::vector<FaceId> f1, top, f2;
        for (auto g : explore<FaceId>(mw, ShapeId{wall}))
        {
            std::vector<point<T, 3>> p;
            for (auto v : explore<VertexId>(mw, ShapeId{g}))
                p.push_back(mw.vertex(v).pnt);
            const bool upright = std::ranges::any_of(p, [](const auto &q) { return q[2] < 1e-12; }) && std::ranges::any_of(p, [](const auto &q) { return q[2] > 1. - 1e-12; });
            if (std::ranges::all_of(p, [](const auto &q) { return q[2] > 1. - 1e-12; }))
                top.push_back(g);
            else if (upright && std::ranges::all_of(p, [&](const auto &q) { return std::abs(q[1]) < 1e-9 || std::abs(q[0] - rho) < 1e-9; }))
                f1.push_back(g);
            else if (upright && std::ranges::all_of(p, [&](const auto &q) { return std::abs(q[1] + W) < 1e-9 || std::abs(q[0] - rho - W) < 1e-9; }))
                f2.push_back(g);
        }
        REQUIRE(f1.size() == 3u);
        REQUIRE(f2.size() == 3u);
        const auto nw = expect_stops(mw, "fillet_full_round", [&](Model<T> &x, StopRequested stop) {
            FilletOptions<T> o;
            o.stop = std::move(stop);
            return fillet_full_round(x, wall, f1, top, f2, o);
        });
        MESSAGE("fillet_full_round on sets of faces: " << nw << " stop points");
    }
    expect_stops(m, "chamfer", [&](Model<T> &x, StopRequested stop) {
        FilletOptions<T> o;
        o.stop = std::move(stop);
        return chamfer(x, s, edges, 0.1, o);
    });
}

TEST(tests_brep_stop, delays)
{
    // heavy cases: a plate of 6 x 6 cells, its pins and spheres (a boolean of 62 solids, a mesh of its
    // result, the reading of a file of the operands and of five copies of the result); a stop asked from another
    // thread ends the operation in less than a second (`delay_limit`), the model as it was, and the operation goes
    // through afterwards. The longest time between two stop points is the delay of a stop at worst.
    Model<T> m;
    const auto p = pierced_plate(m, 6);
    const auto before = m;
    BooleanOptions<T> bo;
    const double db = stop_delay([&](StopRequested stop) {
        bo.stop = std::move(stop);
        return cut(m, p.plate, p.tool, bo);
    }, 100); // (of 7034)
    expect_intact(before, m);
    std::optional<BooleanResult<T>> r;
    const auto run_b = longest_gap([&](StopRequested stop) {
        bo.stop = std::move(stop);
        auto x = cut(m, p.plate, p.tool, bo);
        r = x ? std::optional{*x} : std::nullopt;
        return x;
    });
    MESSAGE("boolean: " << run_b << "; stopped in " << db << " s");
    CHECK(db < delay_limit());
    CHECK(run_b.gap < delay_limit());

    MeshOptions<T> mo;
    mo.deflection = 1e-4;
    const auto run_m = longest_gap([&](StopRequested stop) {
        mo.stop = std::move(stop);
        return mesh(m, r->shape, mo);
    });
    const double dm = stop_delay([&](StopRequested stop) {
        mo.stop = std::move(stop);
        return mesh(m, r->shape, mo);
    }, 20); // (of 2187)
    MESSAGE("mesh: " << run_m << "; stopped in " << dm << " s");
    CHECK(dm < delay_limit());
    CHECK(run_m.gap < delay_limit());

    std::vector<ShapeId> shapes{ShapeId{p.plate}, p.tool, r->shape};
    for (int k = 1; k <= 4; ++k) // (copies of the result, for a long reading)
        shapes.push_back(copy_shape(m, r->shape, Placement<T>{.t = {0., 0., 2. * k}}));
    const auto text = step_text(m, shapes);
    Model<T> target;
    box(target, 1., 1., 1., {-3., 0., 0.});
    const auto target_before = target;
    step::StepReadOptions so;
    const double ds = stop_delay([&](StopRequested stop) {
        so.stop = std::move(stop);
        return step::read_step(target, text, so);
    }, 200); // (of 1529)
    expect_intact(target_before, target);
    const auto run_s = longest_gap([&](StopRequested stop) {
        so.stop = std::move(stop);
        return step::read_step(target, text, so);
    });
    MESSAGE("read_step: " << text.size() / 1024 << " kB, " << run_s << "; stopped in " << ds << " s");
    CHECK(ds < delay_limit());
    CHECK(run_s.gap < delay_limit());
}

TEST(tests_brep_stop, delays_bspline)
{
    // a blade skinned through 24 twisted sections (one B-spline face of many patches) cut by a copy of
    // it twisted and moved a little: the faces lie close over their whole extent, and the search of the
    // partial coincidences (the first step of the boolean, `split_partial_coincidences`) examines
    // every patch of each against the other
    Model<T> m;
    const auto [a, b] = close_blades(m, 24);
    const auto before = m;
    BooleanOptions<T> bo;
    // the stop points of the first step alone, on copies of the operands as the boolean makes them
    std::size_t first_step{};
    {
        auto x = m;
        const auto ca = copy_shape(x, a, Placement<T>{}), cb = copy_shape(x, b, Placement<T>{});
        REQUIRE(split_partial_coincidences(x, ca, cb, bo.tol, [&] {
                    ++first_step;
                    return false;
                }).has_value());
    }
    const double db = stop_delay([&](StopRequested stop) {
        bo.stop = std::move(stop);
        return cut(m, a, b, bo);
    }, first_step / 2);
    expect_intact(before, m);
    const auto run_b = longest_gap([&](StopRequested stop) {
        bo.stop = std::move(stop);
        return cut(m, a, b, bo);
    });
    MESSAGE("boolean of B-spline faces: " << run_b << "; stopped in " << db << " s; its first step: " << first_step << " stop points");
    CHECK(db < delay_limit());
    CHECK(run_b.gap < delay_limit());
    // independent of the machine: the first step has many stop points on this case (it is half of
    // the boolean), and the boolean asks them all
    CHECK(first_step >= 50);
    CHECK(run_b.points > first_step);
}

TEST(tests_brep_stop, partial_coincidences)
{
    // `split_partial_coincidences` stopped at each of its stop points (before a carrier, a pair of
    // faces, a row of patches): `Cancelled` returned, never thrown; the boolean of the same blades
    // stopped at each of its stop points
    Model<T> m;
    const auto [a, b] = close_blades(m, 8);
    const T tol = BooleanOptions<T>{}.tol;
    const auto before = m;
    std::size_t calls{};
    REQUIRE(split_partial_coincidences(m, a, b, tol, [&] {
                ++calls;
                return false;
            }).has_value());
    REQUIRE(calls > 0);
    for (std::size_t k = 1; k <= calls; ++k)
    {
        INFO("stop from the stop point " << k << " of " << calls);
        m = before;
        std::size_t c{};
        expect_cancelled(split_partial_coincidences(m, a, b, tol, [&] { return ++c >= k; }), "boolean");
    }
    m = before;
    const auto n = expect_stops(m, "boolean", [&](Model<T> &x, StopRequested stop) {
        BooleanOptions<T> o;
        o.stop = std::move(stop);
        return cut(x, a, b, o);
    });
    MESSAGE("split_partial_coincidences: " << calls << " stop points; the boolean: " << n);
}

TEST(tests_brep_stop, exception_of_a_step)
{
    // an internal step that throws something else than a BRepError (here the evaluation of a surface
    // or of a curve of an operand): the exception goes through the boolean, the section and the
    // sweeps, the model as it was
    const auto faults = std::make_shared<Faults>();
    Model<T> m;
    const auto square = faulty_square(m, 2., {0., 0., 0.}, faults);
    const auto a = solid_of(m, make_prism(m, square, point<T, 3>{0., 0., 2.})); // (its caps and a side faulty)
    const auto b = cylinder(m, 0.5, 4., {1., 1., -1.});
    const auto c = sphere(m, 0.8, {2., 2., 2.});
    std::size_t thrown{};
    for (const auto &tool : {ShapeId{b}, ShapeId{c}})
    {
        thrown = expect_rolled_back_on_throw(m, *faults, [&](Model<T> &x) { return cut(x, a, tool); });
        MESSAGE("boolean: the exception through it " << thrown << " times");
        CHECK(thrown > 0);
        thrown = expect_rolled_back_on_throw(m, *faults, [&](Model<T> &x) { return section(x, a, tool); });
        MESSAGE("section: the exception through it " << thrown << " times");
        CHECK(thrown > 0);
    }
    const auto plane = std::make_shared<FaultySurface>(
        std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 1.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.}), faults);
    thrown = expect_rolled_back_on_throw(m, *faults, [&](Model<T> &x) { return section(x, ShapeId{b}, plane); });
    MESSAGE("section by a surface: the exception through it " << thrown << " times");
    CHECK(thrown > 0);
    thrown = expect_rolled_back_on_throw(m, *faults, [&](Model<T> &x) { return make_prism(x, square, point<T, 3>{0., 0., 1.}); });
    MESSAGE("make_prism: the exception through it " << thrown << " times");
    CHECK(thrown > 0);
    thrown = expect_rolled_back_on_throw(m, *faults, [&](Model<T> &x) { return make_revolution(x, square, ax1<T, 3>{{{-1., 0., 0.}, Y}}, pi); });
    MESSAGE("make_revolution: the exception through it " << thrown << " times");
    CHECK(thrown > 0);
}
