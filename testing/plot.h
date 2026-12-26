#pragma once

// The plots of the tests. They are off (PLOT_ON is false unless TEST_PLOT_ON is defined) but
// compiled, so a test that plots must compile without the rendering module too:
// - with it (GBS_TESTS_RENDER, defined by CMake when GBS_USE_RENDER is ON): the functions of
//   gbs-render;
// - without it: functions of the same names that do nothing, and an actor that is nothing.
//
// A test that uses VTK itself, beyond these names, keeps that code under #ifdef GBS_TESTS_RENDER.

#ifdef GBS_TESTS_RENDER

#include <gbs-render/vtkGbsRender.h>
#include <gbs-render/vtkfunctionrender.h>
#include <gbs-render/vtkgridrender.h>

#else

// the headers of gbs that gbs-render includes, so that a test sees the same with and without it
#include <gbs/bscanalysis.h>
#include <gbs/bssanalysis.h>
#include <gbs/bssinterp.h>
#include <topology/tessellations.h>
#include <topology/halfEdgeMeshQuality.h>

#include <array>
#include <concepts>
#include <cstddef>

namespace gbs
{
    namespace tests_no_render
    {
        /// What make_actor gives without the rendering module.
        struct actor
        {
        };
    } // namespace tests_no_render

    /// The display options of a curve, as in gbs-render (vtkcurvesrender.h).
    template <std::floating_point T, size_t dim, bool rational>
    struct crv_dsp
    {
        const BSCurveGeneral<T, dim, rational> *c;
        std::array<T, 3> col_crv = {1., 0., 0.};
        bool poles_on = false;
        std::array<T, 3> col_poles = {0., 1., 0.};
        std::array<T, 3> col_ctrl = {0., 0., 0.};
        float line_width = 3.f;
        bool show_curvature = false;
    };

    template <typename... Args>
    void plot(const Args &...)
    {
    }

    template <typename Geom>
    auto make_actor(const Geom &) -> tests_no_render::actor
    {
        return {};
    }

    /// The color as a braced list, `make_actor(crv, {1., 0., 0.})`.
    template <typename Geom, typename... Args>
    auto make_actor(const Geom &, const std::array<double, 3> &, const Args &...) -> tests_no_render::actor
    {
        return {};
    }

    template <typename Geom, typename Arg, typename... Args>
    auto make_actor(const Geom &, const Arg &, const Args &...) -> tests_no_render::actor
    {
        return {};
    }

    template <typename... Args>
    auto make_structuredgrid_actor(const Args &...) -> tests_no_render::actor
    {
        return {};
    }

    template <typename... Args>
    auto make_curvature(const Args &...) -> tests_no_render::actor
    {
        return {};
    }

    template <typename... Args>
    void StippledLine(const Args &...)
    {
    }

    template <typename... Args>
    void plot_basis_funcs(const Args &...)
    {
    }
} // namespace gbs

#endif
