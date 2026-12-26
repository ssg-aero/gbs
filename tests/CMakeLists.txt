project(gbslib_tests LANGUAGES CXX)

# doctest fournit son module de decouverte de tests a cote de sa config.
include(${doctest_DIR}/doctest.cmake)

# add_definitions(-DTEST_PLOT_ON) # Remvove comments to activate plots

# Populate tests list
file(GLOB SRC_LIST "tests_*.cpp")
# the tests of gbs-render, only with the rendering module; the others plot through testing/plot.h,
# which does nothing without it
if(NOT GBS_USE_RENDER)
        list(REMOVE_ITEM SRC_LIST ${CMAKE_CURRENT_SOURCE_DIR}/tests_render.cpp)
endif()

find_package(libIGES REQUIRED)

foreach(file_name ${SRC_LIST})
        get_filename_component(test_exe_name ${file_name} NAME_WE  )
        add_executable(${test_exe_name} ${file_name})
#        if(${USE_PROFILE})
#            SET_TARGET_PROPERTIES(${exe_name} PROPERTIES LINK_FLAGS "/PROFILE")
#        endif(${USE_PROFILE})
        
        target_link_libraries(${test_exe_name}
                PRIVATE
                        gbs
                        gbs_testing
                        Eigen3::Eigen
                        libIGES::iges
                        TBB::tbb
                        ${GBS_MODULES}
        )
        if(GBS_USE_RENDER)
                target_link_libraries(${test_exe_name} PRIVATE ${VTK_LIBRARIES} gbs-render)
                target_compile_definitions(${test_exe_name} PRIVATE GBS_TESTS_RENDER)
                vtk_module_autoinit(
                        TARGETS ${test_exe_name}
                        MODULES ${VTK_LIBRARIES}
                )
        endif()

        # input data of the tests, independent of the working directory
        target_compile_definitions(${test_exe_name} PRIVATE GBS_TESTS_IN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/in")

        if(GBS_USE_PCH)
            target_precompile_headers(${test_exe_name} REUSE_FROM gbs_pch_base)
        endif()

        # the tests of the BREP kernel: 3 to 4 GB each to compile (GBS_HEAVY_COMPILE_JOBS)
        if(GBS_HEAVY_COMPILE_JOBS GREATER 0)
            file(STRINGS ${file_name} brep_includes REGEX "#include <gbs-brep/")
            if(brep_includes)
                set_property(TARGET ${test_exe_name} PROPERTY JOB_POOL_COMPILE gbs_heavy)
            endif()
        endif()

        doctest_discover_tests(${test_exe_name})
        if ( MSVC )
                SET_OUT_DIR(${test_exe_name} ${CMAKE_BINARY_DIR})
        endif ( MSVC )
        if ( MSVC )
                set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /bigobj")
        endif ( MSVC )

endforeach()

# the examples of the C++ guide (docs/sources/brep/guide/12_cpp.md): one test executable, linked
# like a project using gbs, to the header-only target gbs (GBS::gbs once installed)
file(GLOB DOC_EXAMPLES_SRC "${gbs_SOURCE_DIR}/docs/sources/brep/examples/cpp/*.cpp")
add_executable(tests_doc_examples ${DOC_EXAMPLES_SRC})
target_link_libraries(tests_doc_examples PRIVATE gbs gbs_testing ${GBS_MODULES})
target_compile_definitions(tests_doc_examples PRIVATE GBS_TESTS_IN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/in")
doctest_discover_tests(tests_doc_examples TEST_PREFIX "doc_examples.")
if ( MSVC )
        SET_OUT_DIR(tests_doc_examples ${CMAKE_BINARY_DIR})
endif ( MSVC )

# the examples of the C++ chapter of the geometry guide (docs/sources/geometry/guide/16_cpp.md),
# built the same way
file(GLOB DOC_GEOMETRY_EXAMPLES_SRC "${gbs_SOURCE_DIR}/docs/sources/geometry/examples/cpp/*.cpp")
add_executable(tests_doc_geometry_examples ${DOC_GEOMETRY_EXAMPLES_SRC})
target_link_libraries(tests_doc_geometry_examples PRIVATE gbs gbs_testing ${GBS_MODULES})
doctest_discover_tests(tests_doc_geometry_examples TEST_PREFIX "doc_geometry_examples.")
if ( MSVC )
        SET_OUT_DIR(tests_doc_geometry_examples ${CMAKE_BINARY_DIR})
endif ( MSVC )

# the bounds of the evaluation of a parameter, also with fast floating point: a refusal must not rest on a
# NaN or an infinity that the optimizer may fold away (tests_parameter_bounds.cpp; GBS_TEST_FAST_MATH
# leaves out the assertions that make or test a NaN or an infinity, which that build may assume away)
add_executable(tests_parameter_bounds_fast_math tests_parameter_bounds.cpp)
target_link_libraries(tests_parameter_bounds_fast_math PRIVATE gbs_testing Eigen3::Eigen TBB::tbb ${GBS_MODULES})
target_compile_definitions(tests_parameter_bounds_fast_math PRIVATE GBS_TESTS_IN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/in" GBS_TEST_FAST_MATH)
if(MSVC)
        target_compile_options(tests_parameter_bounds_fast_math PRIVATE /fp:fast)
        SET_OUT_DIR(tests_parameter_bounds_fast_math ${CMAKE_BINARY_DIR})
else()
        target_compile_options(tests_parameter_bounds_fast_math PRIVATE -ffast-math)
endif()
doctest_discover_tests(tests_parameter_bounds_fast_math TEST_SUFFIX " (fast math)")

# the macros it defines must come before every header, the precompiled ones too
set_source_files_properties(tests_system_macros.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)

# Source-based coverage target (only meaningful when configured with
# -DGBS_COVERAGE=ON). Runs the priority-perimeter test executables and
# aggregates an llvm-cov report under ${CMAKE_BINARY_DIR}/coverage/.
# Reproduce from scratch with scripts/coverage.sh.
if(GBS_COVERAGE)
        set(GBS_COVERAGE_TESTS
                tests_basisfunctions
                tests_bscurve
                tests_bssurf
                tests_curve_derivatives
                tests_surface_derivatives
                tests_curves
                tests_surfaces
                tests_bsinterp
                tests_knotsfunctions
                tests_bssbuild
                tests_bsctools
        )
        add_custom_target(coverage
                COMMAND ${CMAKE_COMMAND} -E env bash
                        ${CMAKE_SOURCE_DIR}/scripts/coverage_report.sh
                        ${CMAKE_BINARY_DIR} ${GBS_COVERAGE_TESTS}
                DEPENDS ${GBS_COVERAGE_TESTS}
                WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
                COMMENT "Running instrumented tests and aggregating llvm-cov report"
                USES_TERMINAL
        )
endif()
