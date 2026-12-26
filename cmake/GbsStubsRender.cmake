# The stubs of pygbs.gbs (gbs.pyi) get the names that pygbs.gbs gives back from pygbs._render, so
# that completion and type checkers still find them there: `cmake -DGBS_PYI=<gbs.pyi> -P` this file,
# after pybind11-stubgen. The names are those of pygbs.render.VTK_NAMES (python/render/__init__.py).
if(NOT EXISTS "${GBS_PYI}")
    message(FATAL_ERROR "GbsStubsRender.cmake: no stubs of pygbs.gbs at ${GBS_PYI}")
endif()
set(_names
    make_actor
    make_curve3d_actor
    make_structuredgrid
    make_surf3d_actor
    plot_curves
    plot_curves_2d
    plot_surfaces
)
file(READ "${GBS_PYI}" _pyi)
if(NOT _pyi MATCHES "from pygbs\\._render import")
    set(_lines "\n# the rendering functions, given back by pygbs.gbs from pygbs._render (pygbs.render.vtk)\n")
    foreach(_name IN LISTS _names)
        string(APPEND _lines "from pygbs._render import ${_name} as ${_name}\n")
    endforeach()
    file(APPEND "${GBS_PYI}" "${_lines}")
endif()
