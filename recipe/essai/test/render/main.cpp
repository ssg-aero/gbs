// The actor of a polyline, made by gbs-render (no window is opened).
#include <gbs/bscurve.h>
#include <gbs-render/vtkcurvesrender.h>

#include <array>
#include <cstdio>
#include <vector>

int main()
{
    using namespace gbs;
    const points_vector<double, 3> pts{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}};
    std::array<double, 3> color{1., 0., 0.};
    auto actor = make_polyline(pts, color);
    if (!actor || actor->GetMapper() == nullptr)
    {
        std::puts("no actor");
        return 1;
    }
    std::puts("GBS::render: polyline actor made");
    return 0;
}
