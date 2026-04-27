cmake_minimum_required(VERSION 3.10)

project(me3j)

set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -march=native")

file(GLOB ME3J_SRC ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
add_library(me3j STATIC ${ME3J_SRC})
target_include_directories(me3j PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(me3j PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/armadillo)
target_compile_features(me3j PRIVATE cxx_std_17)

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/../util)
target_link_libraries(me3j PRIVATE util)

find_package(OpenMP REQUIRED)
target_link_libraries(me3j PRIVATE OpenMP::OpenMP_CXX)

find_package(GSL REQUIRED)
target_link_libraries(me3j PRIVATE GSL::gsl GSL::gslcblas)

find_package(Boost REQUIRED COMPONENTS iostreams)
target_link_libraries(me3j PRIVATE Boost::iostreams)