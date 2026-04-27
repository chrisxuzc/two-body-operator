cmake_minimum_required(VERSION 3.10)

project(util)

file(GLOB SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)

set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -march=native")

add_library(util STATIC ${SOURCES})
target_include_directories(util PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(util PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../deps)
target_compile_features(util PUBLIC cxx_std_17)
