cmake_minimum_required(VERSION 3.10)

project(ghf3b)

set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -march=native")

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/../util)

file(GLOB_RECURSE SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
add_library(ghf3b STATIC ${SOURCES})
target_include_directories(ghf3b PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(ghf3b PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../deps)
target_compile_features(ghf3b PRIVATE cxx_std_17)

target_link_libraries(ghf3b PRIVATE util)

find_package(OpenMP REQUIRED)
target_link_libraries(ghf3b PRIVATE OpenMP::OpenMP_CXX)

find_package(Boost REQUIRED COMPONENTS serialization)
target_link_libraries(ghf3b PRIVATE Boost::serialization)
