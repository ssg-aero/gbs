cmake_minimum_required(VERSION 3.28)
project(gbs_bench LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Eigen3 REQUIRED)
find_package(TBB REQUIRED)

# gbs core is header-only: just point at the repo root + inc/.
# Every bench links TBB: the headers call the parallel execution policies, which libstdc++
# implements with it (without it the link fails on Linux).
get_filename_component(GBS_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)

add_executable(bench_arc_length_derivatives bench_arc_length_derivatives.cpp)
target_include_directories(bench_arc_length_derivatives PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_arc_length_derivatives PRIVATE Eigen3::Eigen TBB::tbb)



add_executable(bench_eval_compare bench_eval_compare.cpp)
target_include_directories(bench_eval_compare PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_eval_compare PRIVATE Eigen3::Eigen TBB::tbb)

add_executable(bench_interp bench_interp.cpp)
target_include_directories(bench_interp PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_interp PRIVATE Eigen3::Eigen TBB::tbb)

add_executable(bench_loft bench_loft.cpp)
target_include_directories(bench_loft PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_loft PRIVATE Eigen3::Eigen TBB::tbb)

add_executable(bench_approx bench_approx.cpp)
target_include_directories(bench_approx PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_approx PRIVATE Eigen3::Eigen TBB::tbb)

# Parallelization audit (#84): needs TBB for libstdc++ std::execution::par.
add_executable(bench_parallel bench_parallel.cpp)
target_include_directories(bench_parallel PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_parallel PRIVATE Eigen3::Eigen TBB::tbb)

# Extrema (removal of NLopt, docs/sources/design/nlopt_removal.md): compile the same source
# against the headers of two versions and compare with python/compare_extrema.py (a version
# before the removal of NLopt also needs -lnlopt).
add_executable(bench_extrema bench_extrema.cpp)
target_include_directories(bench_extrema PRIVATE ${GBS_ROOT} ${GBS_ROOT}/inc)
target_link_libraries(bench_extrema PRIVATE Eigen3::Eigen TBB::tbb)

# Competitive comparison bench (#86) — OPT-IN, OFF by default so normal bench
# builds/CI aren't burdened by the OCCT dependency. Reuses the same OCCT path as
# the main build's GBS_USE_OCCT_UTILS (find_package(OpenCASCADE)).
# Configure with: -DGBS_BUILD_COMPARE_BENCH=ON inside the gbs-occt8 env.
option(GBS_BUILD_COMPARE_BENCH "Build the gbs-vs-peers competitive benches (needs OpenCASCADE)" OFF)
if(GBS_BUILD_COMPARE_BENCH)
    # Only the geometry modules the bench needs — avoids pulling the
    # Visualization toolkit (which would require VTK at configure time).
    find_package(OpenCASCADE REQUIRED
        COMPONENTS FoundationClasses ModelingData ModelingAlgorithms)
    message(STATUS "COMPARE bench: OpenCASCADE ${OpenCASCADE_VERSION} at ${OpenCASCADE_INCLUDE_DIR}")
    add_executable(bench_compare_occt bench_compare_occt.cpp)
    target_include_directories(bench_compare_occt PRIVATE
        ${GBS_ROOT} ${GBS_ROOT}/inc ${OpenCASCADE_INCLUDE_DIR})
    target_link_directories(bench_compare_occt PRIVATE ${OpenCASCADE_LIBRARY_DIR})
    target_link_libraries(bench_compare_occt PRIVATE
        Eigen3::Eigen TBB::tbb ${OpenCASCADE_LIBRARIES})
endif()
