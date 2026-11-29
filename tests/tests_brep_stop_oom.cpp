// The rollback of an operation that fails out of memory: the memory stays exhausted from an
// allocation on (every later one fails too), the rollback still leaves the model as it was and lets
// the exception thrown go on. A test executable of its own: it replaces the global `operator new`.
#include <doctest_gtest.hpp>
#include <gbs-brep/boolean.h>
#include <gbs-brep/equal.h>
#include <gbs-brep/section.h>
#include <gbs-brep/sweep.h>

#include <array>
#include <cstddef>
#include <cstdlib>
#include <memory>
#include <new>
#include <optional>
#include <string>
#include <vector>

#ifdef GBS_USE_MODULES
    import vecop;
#endif

using namespace gbs;
using namespace gbs::brep;

namespace
{
    /// The failure of an allocation injected by the test, numbered from 1 in each run.
    struct InjectedOutOfMemory : std::bad_alloc
    {
        long long serial{};
    };

    // (per thread: only the thread of the test is out of memory)
    thread_local bool armed = false;
    thread_local long long allocations = 0, exhausted_from = 0, thrown = 0;
}

void *operator new(std::size_t n)
{
    if (armed)
    {
        ++allocations;
        if (exhausted_from > 0 && allocations >= exhausted_from)
        {
            InjectedOutOfMemory e;
            e.serial = ++thrown;
            throw e;
        }
    }
    if (void *p = std::malloc(n ? n : 1))
        return p;
    throw std::bad_alloc{};
}
void *operator new[](std::size_t n) { return ::operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
void operator delete[](void *p, std::size_t) noexcept { std::free(p); }

namespace
{
    using T = double;
    const point<T, 3> X{1., 0., 0.}, Z{0., 0., 1.};

    /// A planar face on the polygon p, normal z.
    FaceId polygon(Model<T> &m, const std::vector<point<T, 3>> &p)
    {
        std::vector<EdgeId> e;
        for (std::size_t i = 0; i < p.size(); ++i)
            e.push_back(unwrap(make_edge(m, p[i], p[(i + 1) % p.size()])));
        return unwrap(make_face(m, std::make_shared<Plane<T>>(ax2<T, 3>{{p[0], Z, X}}, std::array<T, 4>{-100., 100., -100., 100.}),
                                unwrap(make_wire(m, e))));
    }

    SolidId solid_of(Model<T> &m, const BuildResult<SweepResult<T>> &r) { return explore<SolidId>(m, unwrap(r).shape).front(); }

    /// The cylinder of radius r and height h on the disk centred at o.
    SolidId cylinder(Model<T> &m, T r, T h, const point<T, 3> &o)
    {
        const ax2<T, 3> ax{{o, Z, X}};
        const auto e = unwrap(make_edge(m, std::make_shared<EllipseCurve<T>>(r, r, ax)));
        const auto d = unwrap(make_face(m, std::make_shared<Plane<T>>(ax, std::array<T, 4>{-2 * r, 2 * r, -2 * r, 2 * r}),
                                        unwrap(make_wire(m, std::vector<EdgeId>{e}))));
        return solid_of(m, make_prism(m, d, point<T, 3>{0., 0., h}));
    }

    /// The outcome of a run out of memory.
    struct Outcome
    {
        bool succeeded{}, threw{};
        long long serial{}, throws{}; // (of the exception that went out; how many were thrown)
    };

    /// `op(m)` run with the memory exhausted from its k-th allocation on.
    template <typename Op>
    Outcome out_of_memory_from(Model<T> &m, long long k, Op op)
    {
        Outcome r;
        allocations = 0;
        thrown = 0;
        exhausted_from = k;
        armed = true;
        try
        {
            r.succeeded = op(m).has_value();
        }
        catch (const InjectedOutOfMemory &e)
        {
            r.threw = true;
            r.serial = e.serial;
        }
        armed = false;
        exhausted_from = 0;
        r.throws = thrown;
        return r;
    }

    /**
     * The memory exhausted from the k-th allocation of `op(m)` on, for k sampled over a complete run
     * (60 samples): the operation fails (unless the run needs no allocation from k on), the model as
     * it was; the exception that goes out is the first one thrown (the rollback does not throw another). Returns the number of runs it went through.
     */
    template <typename Op>
    std::size_t expect_rolled_back_out_of_memory(Model<T> &m, Op op)
    {
        const auto before = m;
        allocations = 0;
        armed = true;
        const bool ok = op(m).has_value();
        armed = false;
        const auto total = allocations;
        REQUIRE(ok);
        REQUIRE(total > 0);
        m = before;
        std::size_t through{};
        const long long step = std::max(1LL, total / 60);
        for (long long k = 1; k <= total; k += step)
        {
            const auto r = out_of_memory_from(m, k, op);
            INFO("out of memory from the allocation " << k << " of " << total << ": " << r.throws << " thrown");
            if (r.succeeded) // (the memory exhausted after the last allocation of this run)
            {
                m = before;
                continue;
            }
            if (r.threw)
            {
                ++through;
                CHECK(r.serial == 1);
            }
            auto a = before, b = m;
            a.compact();
            b.compact();
            const auto d = first_difference(a, b);
            INFO((d ? *d : std::string{}));
            REQUIRE_FALSE(d.has_value());
            m = before;
        }
        return through;
    }
}

TEST(tests_brep_stop_oom, rollback_out_of_memory)
{
    Model<T> m;
    const auto a = solid_of(m, make_prism(m, polygon(m, {{0., 0., 0.}, {2., 0., 0.}, {2., 2., 0.}, {0., 2., 0.}}), point<T, 3>{0., 0., 2.}));
    const auto b = cylinder(m, 0.5, 4., {1., 1., -1.});
    const auto square = polygon(m, {{3., 0., 0.}, {4., 0., 0.}, {4., 1., 0.}, {3., 1., 0.}});
    const auto plane = std::make_shared<Plane<T>>(ax2<T, 3>{{{0., 0., 1.}, Z, X}}, std::array<T, 4>{-5., 5., -5., 5.});
    std::size_t n = expect_rolled_back_out_of_memory(m, [&](Model<T> &x) { return cut(x, a, b); });
    MESSAGE("boolean: the exception through it " << n << " times");
    CHECK(n > 0);
    n = expect_rolled_back_out_of_memory(m, [&](Model<T> &x) { return section(x, a, b); });
    MESSAGE("section: the exception through it " << n << " times");
    CHECK(n > 0);
    n = expect_rolled_back_out_of_memory(m, [&](Model<T> &x) { return section(x, ShapeId{a}, plane); });
    MESSAGE("section by a surface: the exception through it " << n << " times");
    CHECK(n > 0);
    n = expect_rolled_back_out_of_memory(m, [&](Model<T> &x) { return make_prism(x, square, point<T, 3>{0., 0., 1.}); });
    MESSAGE("make_prism: the exception through it " << n << " times");
    CHECK(n > 0);
}
