cmake_minimum_required(VERSION 3.10)

project(libnucleus)

# 基础设置

set(CMAKE_CXX_STANDARD "17")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_CXX_FLAGS_DEBUG "-g")
# set(CMAKE_CXX_FLAGS_DEBUG "-g -Wa,-mbig-obj")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -march=native")

# 引入 util 库
add_subdirectory(util)

# 编译 libnucleus 和 libgamow
file(GLOB LIBNUCLEUS_SRC "src/libnucleus/*.cpp")
file(GLOB LIBGAMOW_SRC "src/libgamow/*.cpp")

add_library(nucleus STATIC ${LIBNUCLEUS_SRC})
target_link_libraries(nucleus PUBLIC util)

# 调用外部库读取三体力
option(TBME "use tbme extension" "ALL")
if(TBME STREQUAL "ALL")
    add_definitions(-DGHF_THREEBODY -DME3J_THREEBODY)
    add_subdirectory(ghf3b)
    add_subdirectory(me3j)
    target_link_libraries(nucleus PRIVATE ghf3b me3j)
elseif(TBME STREQUAL "GHF")
    add_definitions(-DGHF_THREEBODY)
    add_subdirectory(ghf3b)
    target_link_libraries(nucleus PRIVATE ghf3b)
elseif(TBME STREQUAL "ME3J")
    add_definitions(-DME3J_THREEBODY)
    add_subdirectory(me3j)
    target_link_libraries(nucleus PRIVATE me3j)
endif()

target_include_directories(nucleus
    PUBLIC
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/deps
)

add_library(gamow STATIC ${LIBGAMOW_SRC})
target_include_directories(gamow
    PUBLIC
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/deps
)
target_link_libraries(gamow PUBLIC nucleus)

find_package(OpenMP REQUIRED)
target_link_libraries(nucleus PUBLIC OpenMP::OpenMP_CXX)

find_package(Boost REQUIRED COMPONENTS iostreams)
target_link_libraries(nucleus PUBLIC Boost::boost Boost::iostreams)

find_package(GSL REQUIRED)
target_link_libraries(nucleus PUBLIC GSL::gsl)




# 编译应用程序 `ghf`, `mbpt`, `gmbpt` 和 `fci`

add_executable(ghf src/hartreefock/ghf_main.cpp)
target_link_libraries(ghf PRIVATE gamow)

add_executable(mbpt src/mbpt/mbpt_main.cpp)
target_link_libraries(mbpt PRIVATE nucleus)

add_executable(mbpt_argp src/mbpt/mbpt_main_argp.cpp)
target_link_libraries(mbpt_argp PRIVATE nucleus)

add_executable(gmbpt src/gmbpt/gmbpt_main.cpp)
target_link_libraries(gmbpt PRIVATE gamow)

add_executable(gmbpt_argp src/gmbpt/gmbpt_main_argp.cpp)
target_link_libraries(gmbpt_argp PRIVATE gamow)

add_executable(fci src/fci/fci_main.cpp)
target_link_libraries(fci PRIVATE nucleus)

# some tools
set(tools
    oslopack
    ktransit
    pack3b
)

foreach(tool ${tools})
    add_executable(${tool} tools/${tool}.cpp)
    target_link_libraries(${tool} PRIVATE gamow)
endforeach()
