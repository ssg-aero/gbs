cmake_minimum_required(VERSION 3.28) # For Modules

project(gbs VERSION 0.8.1 LANGUAGES C CXX)

# c++ conf
set(CMAKE_CXX_STANDARD 23)

set(CMAKE_CXX_STANDARD_REQUIRED ON)
# if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    # set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -stdlib=libstdc++")
    # set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -stdlib=libc++")
    # include_directories(/usr/include/clang/18)
# endif()
# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} --fmodules-ts")
set(CMAKE_CXX_EXTENSIONS ON)
set(CMAKE_INCLUDE_CURRENT_DIR ON)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF) # Disable module scanning by default; enabled only when GBS_USE_MODULES=ON
# set(CMAKE_EXPORT_COMPILE_COMMANDS ON) # Usefull for debug
# MSVC keeps its defaults (/fp:precise, SSE2) unless explicitly asked:
# - /fp:fast reassociates and contracts to FMA, which breaks the error-free
#   transformations of the robust geometric predicates (orient2d/incircle used
#   by the Delaunay mesher) and the bit-exact serial/parallel guarantees;
# - /arch:AVX2 makes the binaries (python module, gbs-render) crash on CPUs
#   without AVX2, which is not acceptable for distributed packages.
option(GBS_MSVC_FAST_MATH "MSVC only: build with /fp:fast /arch:AVX2 (local builds on AVX2 machines; breaks robust predicates)" OFF)
if ( MSVC AND GBS_MSVC_FAST_MATH )
    set(CMAKE_CXX_FLAGS     "${CMAKE_CXX_FLAGS} /fp:fast /arch:AVX2")
endif()

# Set installation directories (CMAKE_INSTALL_INCLUDEDIR, CMAKE_INSTALL_BINDIR, CMAKE_INSTALL_LIBDIR)
include(GNUInstallDirs)

message("-- CMake install prefix: " ${CMAKE_INSTALL_PREFIX})
message("  -> binaries: " ${CMAKE_INSTALL_BINDIR})
message("  -> libs: " ${CMAKE_INSTALL_LIBDIR})
message("  -> includes: " ${CMAKE_INSTALL_INCLUDEDIR})
link_directories(${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR})
link_directories(${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR})
include_directories(${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_INCLUDEDIR})

function(INSTALL_HEADERS DIR_PATH)
    # copy headers keeping file structure
    string(TOLOWER ${DIR_PATH} inc_sub_dir)
    install(
            DIRECTORY "${CMAKE_SOURCE_DIR}/${inc_sub_dir}"
            DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/gbs"
            FILES_MATCHING 
            PATTERN "*.h"
            PATTERN "*.hpp"
            PATTERN "*.ixx"
            PATTERN "*.cppm"
            PATTERN "curves"
            PATTERN "surfaces"
            PATTERN "brep"
            PATTERN "cmake" EXCLUDE
            PATTERN "tests" EXCLUDE
            # build directories only: "build*" also dropped gbs-brep/builders.h
            PATTERN "build" EXCLUDE
            PATTERN "build-*" EXCLUDE
            PATTERN "build_*" EXCLUDE
            PATTERN "python" EXCLUDE
            PATTERN "xml" EXCLUDE
            PATTERN "doc" EXCLUDE
            PATTERN "recipe" EXCLUDE
            PATTERN ".*" EXCLUDE
            ${ARGN}
    )
endfunction()

#
# set output dirs (vs is a pain)
#
function(SET_OUT_DIR TARGET_NAME OUT_DIR)
    foreach(OUTPUTCONFIG IN LISTS CMAKE_CONFIGURATION_TYPES)
        string(TOUPPER ${OUTPUTCONFIG} OUTPUTCONFIG)
        set_property(TARGET ${TARGET_NAME} PROPERTY RUNTIME_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${OUT_DIR})
        set_property(TARGET ${TARGET_NAME} PROPERTY LIBRARY_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${OUT_DIR})
        set_property(TARGET ${TARGET_NAME} PROPERTY ARCHIVE_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${OUT_DIR})
    endforeach()
endfunction()

include_directories(${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/inc)

# Boost: its own BoostConfig.cmake (CMake >= 3.30 drops the FindBoost module)
if(POLICY CMP0167)
    cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost REQUIRED)

# Eigen
find_package(Eigen3 REQUIRED NO_MODULE)

# TBB
if(UNIX)
    find_package(TBB REQUIRED)
    # the headers use std::thread: before glibc 2.34, libpthread is a library of its own, which
    # every executable that links gbs must get
    find_package(Threads REQUIRED)
endif()

# Python Dev
find_package (Python3 COMPONENTS Interpreter Development)

# The rendering module (gbs-render, VTK). ON by default: a build with no option is the same as
# before (the tests and the Python bindings forced it). OFF: gbs without VTK, which is then
# neither looked for nor needed.
set(_gbs_render_help "Enable rendering module (gbs-render, needs VTK)")
# A build directory configured by gbs 0.8.1 or earlier has GBS_USE_RENDER=OFF in its cache (the
# old default, which the tests and the Python bindings overrode), and the cache would win over the
# new default: the rendering module would be lost without a word. The old entry is known by its
# help text, which an explicit -DGBS_USE_RENDER=... replaces ("No help, variable specified on the
# command line."): an old entry still OFF is turned back ON, with a warning, and an explicit
# -DGBS_USE_RENDER=OFF, in that configuration or a later one, is honoured.
if(DEFINED CACHE{GBS_USE_RENDER})
    get_property(_gbs_render_old_help CACHE GBS_USE_RENDER PROPERTY HELPSTRING)
    if(_gbs_render_old_help STREQUAL "Enable rendering module")
        if(NOT GBS_USE_RENDER)
            message(WARNING "GBS_USE_RENDER was OFF in the cache of this build directory, the default of the "
                "version of gbs that configured it, where the tests and the Python bindings built the rendering "
                "module anyway. GBS_USE_RENDER is now honoured, and ON by default: it is set back to ON. To build "
                "gbs without the rendering module (no VTK), configure with -DGBS_USE_RENDER=OFF.")
        endif()
        set(GBS_USE_RENDER ON CACHE BOOL "${_gbs_render_help}" FORCE)
    endif()
    unset(_gbs_render_old_help)
endif()
option(GBS_USE_RENDER "${_gbs_render_help}" ON)
if(GBS_USE_RENDER)
    message(STATUS "Rendering module (gbs-render, VTK): built (GBS_USE_RENDER=ON).")
else()
    message(STATUS "Rendering module (gbs-render, VTK): not built (GBS_USE_RENDER=OFF).")
endif()

# VTK
if(GBS_USE_RENDER)
    find_package(VTK COMPONENTS
        CommonCore
        CommonColor
        CommonDataModel
        FiltersSources
        FiltersGeneral
        InteractionStyle
        InteractionWidgets
        RenderingCore
        RenderingFreeType
        RenderingOpenGL2
        RenderingAnnotation
        ChartsCore
        RenderingContext2D
        RenderingContextOpenGL2
        ViewsContext2D
        RenderingGL2PSOpenGL2
        IOXML
        PythonInterpreter
        WrappingPythonCore
    )
    if(NOT VTK_FOUND)
        message(FATAL_ERROR "VTK not found: the rendering module (gbs-render) needs it. Install VTK, "
            "or configure with -DGBS_USE_RENDER=OFF to build gbs without the rendering module.")
    endif()

    # -utf-8 of VTK::fmt for MSVC only (installed too, for the projects using gbs-render)
    include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/GbsVtkFmt.cmake)
endif()

if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    # ill detected
    # https://stackoverflow.com/questions/71565682/returning-a-rapidjsongenericvalue-from-a-function
    if(CMAKE_CXX_COMPILER_VERSION VERSION_LESS "17.0")
        message(FATAL_ERROR "Insufficient clang version")
    endif()
    add_definitions(-DRAPIDJSON_HAS_CXX11_RVALUE_REFS)
    set(USING_CLANG ON)
endif()


INSTALL_HEADERS(${PROJECT_NAME})
if(GBS_USE_RENDER)
    INSTALL_HEADERS("inc")
else()
    # the VTK polydata of a half-edge mesh, a header of the rendering module (vtkSurfaceRender.h)
    INSTALL_HEADERS("inc" PATTERN "halfEdgeMeshRender.h" EXCLUDE)
endif()

#Define defaults
option(GBS_USE_PYTHON_BINDINGS "Enable Python binding" ON)
option(GBS_USE_CUDA "Enable CUDA implementation" OFF)
option(GBS_BUILD_TESTS "Build tests" ON)
option(GBS_BUILD_EXAMPLES "Build interactive VTK examples (gbs-render)" OFF)
option(GBS_USE_MODULES "Use C++20 modules" OFF)
option(GBS_USE_PCH "Precompile core gbs headers (vecop/math/basisfunctions/knotsfunctions) to speed up test TU compilation" OFF)
option(GBS_USE_OCCT_UTILS "Enable OpenCASCADE utilities" OFF)
option(GBS_BUILD_STUBS "Automatically build python hints" ON)
option(GBS_BUILD_DOC "Build documentation" OFF)
option(GBS_COVERAGE "Instrument the test suite for source-based code coverage (Clang)" OFF)
# A compilation that includes the BREP kernel (the tests of gbs-brep, the Python bindings) takes
# 3 to 4 GB: on a machine short of memory, several at once swap (the 7 GB macOS runner of the CI,
# five at once: a build of 7 min took up to an hour). 0: no limit; n: at most n of them at once
# (a Ninja job pool; other generators ignore it).
set(GBS_HEAVY_COMPILE_JOBS 0 CACHE STRING "At most this many compilations including the BREP kernel at once (Ninja; 0: no limit)")
if(GBS_HEAVY_COMPILE_JOBS GREATER 0)
    set_property(GLOBAL APPEND PROPERTY JOB_POOLS gbs_heavy=${GBS_HEAVY_COMPILE_JOBS})
endif()

# Source-based coverage (clang `-fprofile-instr-generate -fcoverage-mapping`).
# Off by default; flipping it on only adds instrumentation to the test
# executables (see the gbs_testing target below) so a normal build is untouched.
# Reproduce a report with scripts/coverage.sh (see bench/COVERAGE_AUDIT.md).
if(GBS_COVERAGE)
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        message(FATAL_ERROR "GBS_COVERAGE requires a Clang toolchain (source-based coverage).")
    endif()
    message(STATUS "GBS coverage instrumentation enabled (test executables only).")
endif()

    
# Core header-only interface target
add_library(gbs INTERFACE)
target_include_directories(gbs INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/inc>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/gbs>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/gbs/inc>
)
target_link_libraries(gbs INTERFACE
    Eigen3::Eigen
    Boost::boost
)
if(UNIX)
    target_link_libraries(gbs INTERFACE TBB::tbb Threads::Threads)
endif()

install(TARGETS gbs EXPORT GbsTargets)

if(APPLE)
    # clang-scan-deps is unavailable on Apple; disable C++20 module scanning globally.
    # CMAKE_CXX_SCAN_FOR_MODULES sets the default for every target created afterwards.
    if(GBS_USE_MODULES)
        message(WARNING "C++20 modules are not supported on Apple Clang. Disabling GBS_USE_MODULES.")
        set(GBS_USE_MODULES OFF)
    endif()
    set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
endif()
    
if(GBS_USE_MODULES)
    
    message(STATUS "C++20 modules enabled for GBS.")
    add_definitions(-DGBS_USE_MODULES)
    set(CMAKE_CXX_SCAN_FOR_MODULES ON)
    include(GBSCoreModulesConfig.cmake)
    
    # Include the separate script for module configuration
    install( FILES GBSModuleConfigFunction.cmake GBSCoreModulesConfig.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GBSCoreModules
    )


    # link_directories(${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/gbs)
    # Generate and install the GBSConfig.cmake file
    # install(EXPORT GBSModules
    #     FILE GBSConfig.cmake
    #     NAMESPACE GBS::
    #     DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GBS
    # )

    message(STATUS "GBS_MODULES:")
    foreach(module IN LISTS GBS_MODULES)
        message(STATUS " * ${module}")
    endforeach()

endif()

# Tests
if(GBS_BUILD_TESTS)
    message(STATUS "Configurig tests.")

    # Framework de test : doctest (header-only). Plus de GoogleTest ni de
    # submodule a trainer. La lib INTERFACE gbs_testing porte :
    #   - le repertoire d'include du shim de compat (testing/doctest_gtest.hpp)
    #   - le main doctest (gbs_testing_main, compile une seule fois)
    #   - le lien vers doctest::doctest
    find_package(doctest REQUIRED)

    # The doctest main, compiled once for every test executable (it was compiled
    # again for each of them, a tenth of the compilation time of the tests). A
    # static library: the linker takes its object for the undefined `main`.
    add_library(gbs_testing_main STATIC ${CMAKE_CURRENT_SOURCE_DIR}/testing/doctest_main.cpp)
    target_link_libraries(gbs_testing_main PUBLIC doctest::doctest)

    add_library(gbs_testing INTERFACE)
    target_include_directories(gbs_testing INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/testing)
    target_link_libraries(gbs_testing INTERFACE gbs_testing_main doctest::doctest)

    # Coverage instrumentation rides on gbs_testing so every test executable that
    # links it gets `-fprofile-instr-generate -fcoverage-mapping` (compile + link),
    # while non-test targets (python bindings, render, ...) stay uninstrumented.
    if(GBS_COVERAGE)
        target_compile_options(gbs_testing INTERFACE -fprofile-instr-generate -fcoverage-mapping)
        target_link_options(gbs_testing INTERFACE -fprofile-instr-generate -fcoverage-mapping)
        target_compile_options(gbs_testing_main PRIVATE -fprofile-instr-generate -fcoverage-mapping)
    endif()

    # PCH spike (#75): one shared precompiled header for the four core gbs headers.
    # Applied via target_precompile_headers(REUSE_FROM) in tests/CMakeLists.txt.
    if(GBS_USE_PCH)
        add_library(gbs_pch_base OBJECT ${CMAKE_CURRENT_SOURCE_DIR}/testing/doctest_main.cpp)
        target_include_directories(gbs_pch_base PUBLIC
            ${CMAKE_CURRENT_SOURCE_DIR}
            ${CMAKE_CURRENT_SOURCE_DIR}/inc
            ${CMAKE_INSTALL_PREFIX}/include
        )
        target_link_libraries(gbs_pch_base PUBLIC Eigen3::Eigen Boost::boost)
        if(UNIX)
            target_link_libraries(gbs_pch_base PUBLIC TBB::tbb)
        endif()
        target_precompile_headers(gbs_pch_base PRIVATE
            <vector>
            <array>
            <algorithm>
            <cmath>
            <numbers>
            <stdexcept>
            <utility>
            <cassert>
            <list>
            <Eigen/Dense>
            "gbs/vecop.ixx"
            "gbs/math.ixx"
            "gbs/basisfunctions.ixx"
            "gbs/knotsfunctions.ixx"
        )
    endif()

    enable_testing()

    add_subdirectory(tests)
    if(${GBS_BUILD_TESTS_3RDLIBS})
        if(NOT GBS_USE_RENDER)
            message(FATAL_ERROR "GBS_BUILD_TESTS_3RDLIBS links gbs-render: it needs GBS_USE_RENDER=ON.")
        endif()
        add_subdirectory(tests_3rdlibs)
    endif(${GBS_BUILD_TESTS_3RDLIBS})
    

endif()



if(GBS_USE_CUDA)
    find_package(CUDA REQUIRED)
    include_directories(${CUDA_INCLUDE_DIRS})
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 20)
    if(%{CUDA_ARCHITECTURES})
        set(CMAKE_CUDA_ARCHITECTURES %{CUDA_ARCHITECTURES})
    else()
        set(CMAKE_CUDA_ARCHITECTURES 61) # Max 61 for SB2
    endif()
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
endif()

# Rendering module
if(GBS_USE_RENDER)
    message("Configure rendering lib " ${GBS_USE_RENDER})
    add_subdirectory(gbs-render)
else()
    if(GBS_BUILD_EXAMPLES)
        message(FATAL_ERROR "GBS_BUILD_EXAMPLES builds the examples of gbs-render: it needs GBS_USE_RENDER=ON.")
    endif()
endif()

if(GBS_USE_CUDA)
    message("Configure CUDA implemetation " ${GBS_USE_CUDA})
    add_subdirectory(gbs-cuda)
endif()

add_subdirectory(gbs-io)
add_subdirectory(gbs-mesh)
add_subdirectory(gbs-brep)
add_subdirectory(tools)

# occt
if(GBS_USE_OCCT_UTILS)
    message("Configure occt bridge " ${GBS_USE_OCCT_UTILS})
    find_package(OpenCASCADE REQUIRED)
    link_directories(${OpenCASCADE_LIBRARY_DIR})
    include_directories(${OpenCASCADE_INCLUDE_DIR})
    add_compile_definitions(_SILENCE_CXX17_ITERATOR_BASE_CLASS_DEPRECATION_WARNING) # occt interators seems to be old
    add_subdirectory(gbs-occt)
endif()

# Python bindings
if(GBS_USE_PYTHON_BINDINGS)
    message("Configure python binding " ${GBS_USE_PYTHON_BINDINGS})
    add_subdirectory(python)
endif()

# the stubs need the Python bindings (the target pygbs)
if(GBS_BUILD_STUBS AND GBS_USE_PYTHON_BINDINGS)

    find_package(Python3 REQUIRED COMPONENTS Interpreter)

    # Où se trouve ton package python "gbs"
    set(GBS_PYTHON_SRC_DIR ${PROJECT_SOURCE_DIR}/python)

    # Où écrire les stubs (dans le build tree)
    set(GBS_STUB_OUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/stubs)

    # Fichier "sentinelle" attendu en sortie (ajuste selon ton module)
    set(GBS_STUB_SENTINEL ${GBS_STUB_OUT_DIR}/pygbs/__init__.pyi)

    # pybind11-stubgen imports pygbs from a copy of the package made in the build tree (the Python
    # files and the compiled modules just built), not from an installed pygbs. With the rendering
    # module, pygbs._render comes first: stubgen walks the dictionary of pygbs, and reading the
    # rendering names of pygbs.gbs (its __all__) imports pygbs._render, which adds it to that
    # dictionary while it is walked. The stubs of pygbs.gbs then re-export these names from
    # pygbs._render, for completion and type checkers; without the rendering module, they keep
    # them, as functions of pygbs.gbs that raise when called.
    set(GBS_STUB_PKG_DIR ${CMAKE_CURRENT_BINARY_DIR}/stubs-pkg)
    file(GLOB GBS_STUB_PY_FILES "${GBS_PYTHON_SRC_DIR}/*.py")
    file(GLOB GBS_STUB_PY_RENDER_FILES "${GBS_PYTHON_SRC_DIR}/render/*.py")
    if(GBS_USE_RENDER)
        set(GBS_STUB_MODULES pygbs._render pygbs)
        set(GBS_STUB_DEPENDS pygbs pygbs_render)
        set(GBS_STUB_COPY_RENDER
            COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:pygbs_render>" "${GBS_STUB_PKG_DIR}/pygbs")
    else()
        set(GBS_STUB_MODULES pygbs)
        set(GBS_STUB_DEPENDS pygbs)
        set(GBS_STUB_COPY_RENDER)
    endif()

    add_custom_command(
        OUTPUT "${GBS_STUB_SENTINEL}"
        COMMAND "${CMAKE_COMMAND}" -E rm -rf "${GBS_STUB_PKG_DIR}" "${GBS_STUB_OUT_DIR}"
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${GBS_STUB_PKG_DIR}/pygbs/render"
        COMMAND "${CMAKE_COMMAND}" -E copy ${GBS_STUB_PY_FILES} "${GBS_STUB_PKG_DIR}/pygbs"
        COMMAND "${CMAKE_COMMAND}" -E copy ${GBS_STUB_PY_RENDER_FILES} "${GBS_STUB_PKG_DIR}/pygbs/render"
        COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:pygbs>" "${GBS_STUB_PKG_DIR}/pygbs"
        ${GBS_STUB_COPY_RENDER}
        COMMAND "${CMAKE_COMMAND}" -E env "PYTHONPATH=${GBS_STUB_PKG_DIR}"
            "${Python3_EXECUTABLE}" -m pybind11_stubgen ${GBS_STUB_MODULES} -o "${GBS_STUB_OUT_DIR}"
        DEPENDS ${GBS_STUB_DEPENDS} ${GBS_STUB_PY_FILES} ${GBS_STUB_PY_RENDER_FILES}
        COMMENT "Generating .pyi stubs for pygbs (pybind11-stubgen)"
        VERBATIM
    )

    add_custom_target(pygbs_stubs
        DEPENDS "${GBS_STUB_SENTINEL}"
    )

    # beside the package pygbs, where python/CMakeLists.txt installs it (SP_DIR in a conda build);
    # OPTIONAL: nothing is written if the target pygbs_stubs was not built
    file(TO_CMAKE_PATH "${PYGBS_INSTALL_DIR}" GBS_STUB_INSTALL_DIR)

    install(
    DIRECTORY ${GBS_STUB_OUT_DIR}/pygbs/
    DESTINATION ${GBS_STUB_INSTALL_DIR}
    OPTIONAL
    FILES_MATCHING
        PATTERN "*.py"
        PATTERN "*.pyi"
        PATTERN "py.typed"
    )
endif()

if(GBS_BUILD_DOC)
    add_subdirectory(docs)
endif()

include(CMakePackageConfigHelpers)

set(GBS_CMAKE_INSTALL_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/GBS)

install(EXPORT GbsTargets
    FILE GBSTargets.cmake
    NAMESPACE GBS::
    DESTINATION ${GBS_CMAKE_INSTALL_DIR}
)

# The rendering module in an export set of its own: GBSConfig.cmake looks for VTK and includes
# GBSRenderTargets.cmake only if this file is installed, so an installation without the files of
# the rendering module (gbs-render, its headers, these files) still gives GBS::gbs.
if(GBS_USE_RENDER)
    install(EXPORT GbsRenderTargets
        FILE GBSRenderTargets.cmake
        NAMESPACE GBS::
        DESTINATION ${GBS_CMAKE_INSTALL_DIR}
    )
    install(FILES
        ${CMAKE_CURRENT_SOURCE_DIR}/cmake/GbsVtkFmt.cmake
        DESTINATION ${GBS_CMAKE_INSTALL_DIR}
    )
endif()

configure_package_config_file(
    cmake/GbsConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/GBSConfig.cmake
    INSTALL_DESTINATION ${GBS_CMAKE_INSTALL_DIR}
)

configure_file(
    cmake/GbsConfigVersion.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/GBSConfigVersion.cmake
    @ONLY
)

install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/GBSConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/GBSConfigVersion.cmake
    DESTINATION ${GBS_CMAKE_INSTALL_DIR}
)