// A curve of gbs, evaluated: GBS::gbs alone.
#include <gbs/bscurve.h>

#include <cmath>
#include <cstdio>
#include <vector>

int main()
{
    using namespace gbs;
    const BSCurve<double, 2> c{points_vector<double, 2>{{0, 0}, {1, 2}, {3, 2.5}, {4, 0.5}},
                               std::vector<double>{0, 0, 0, 0, 1, 1, 1, 1}, 3};
    const auto p0 = c(0.), p1 = c(1.);
    if (std::abs(p0[0]) > 1e-12 || std::abs(p1[0] - 4.) > 1e-12 || std::abs(p1[1] - 0.5) > 1e-12)
    {
        std::puts("wrong value");
        return 1;
    }
    std::printf("GBS::gbs: c(1) = (%g, %g)\n", p1[0], p1[1]);
    return 0;
}
