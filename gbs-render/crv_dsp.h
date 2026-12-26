#pragma once
// The display options of a curve, for make_actor (vtkcurvesrender.h). Without VTK: the tests
// that build without the rendering module use it too (testing/plot.h).
#include <gbs/bscurve.h>

#include <array>
#include <concepts>
#include <cstddef>

namespace gbs
{
    template <std::floating_point T, size_t dim,bool rational>
    struct crv_dsp
    {
        const BSCurveGeneral<T,dim,rational> *c;
        std::array<T,3> col_crv   = {1.,0.,0.};
        bool poles_on = false;
        std::array<T,3> col_poles = {0.,1.,0.};
        std::array<T,3> col_ctrl  = {0.,0.,0.};
        float line_width = 3.f;
        bool show_curvature=false;
    };
} // namespace gbs
