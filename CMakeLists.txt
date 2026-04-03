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

add_library(polygon_engine src/geometry.cpp)
target_include_directories(polygon_engine PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)
