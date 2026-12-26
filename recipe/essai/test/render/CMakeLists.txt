# A C++ application that uses GBS::render from the package gbs.
cmake_minimum_required(VERSION 3.28)
project(consumer_render LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
find_package(GBS 0.8 CONFIG REQUIRED)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE GBS::render)
