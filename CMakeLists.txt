cmake_minimum_required(VERSION 3.16)
project(polygon_engine VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(MSVC)
  add_compile_options(/W4)
else()
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

include(FetchContent)
FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG v1.14.0
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  benchmark
  GIT_REPOSITORY https://github.com/google/benchmark.git
  GIT_TAG v1.8.3
)
FetchContent_MakeAvailable(benchmark)

add_library(polygon_engine
  src/geometry.cpp
  src/sutherland_hodgman.cpp
  src/weiler_atherton.cpp
  src/quadtree.cpp
  src/delaunay.cpp
  src/voronoi.cpp
  src/boolean.cpp
)
target_include_directories(polygon_engine PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)

enable_testing()
add_executable(polygon_engine_tests
  tests/test_clipping.cpp
  tests/test_voronoi.cpp
  tests/test_delaunay.cpp
  tests/test_boolean.cpp
  tests/test_spatial_index.cpp
)
target_link_libraries(polygon_engine_tests PRIVATE polygon_engine GTest::gtest_main)
include(GoogleTest)
gtest_discover_tests(polygon_engine_tests)

add_executable(polygon_engine_benchmarks
  benchmarks/bench_main.cpp
  benchmarks/perf_clipping.cpp
  benchmarks/perf_spatial_queries.cpp
)
target_link_libraries(polygon_engine_benchmarks PRIVATE polygon_engine benchmark::benchmark_main)
