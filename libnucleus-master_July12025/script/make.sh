#!/bin/bash
# 由于找不到GSL的环境变量 这里的脚本直接指定了，如果使用不同的机器，请注意这点
export CC=$(which gcc)
export CPPC=$(which g++)
#export GSL_INCLUDE_DIR=/home/ubuntu/apps/GSL-2.7.1/include
#export GSL_LIBRARY=/home/ubuntu/apps/GSL-2.7.1/lib/libgsl.so
#export GSL_CBLAS_LIBRARY=/home/ubuntu/apps/GSL-2.7.1/lib/libgslcblas.so

build_dir=build
binary_dir=${PWD}/${build_dir}
# GHF, ME3j, ALL
ThreeBodyExtension=ALL
BUILD_TYPE=Release

cmake \
    --no-warn-unused-cli \
    -DCMAKE_BUILD_TYPE=${BUILD_TYPE} \
    -DCMAKE_EXPORT_COMPILE_COMMANDS=TRUE \
    -DTBME=${ThreeBodyExtension} \
    -DGSL_INCLUDE_DIR=${GSL_INCLUDE_DIR} \
    -DGSL_LIBRARY=${GSL_LIBRARY} \
    -DGSL_CBLAS_LIBRARY=${GSL_CBLAS_LIBRARY} \
    -H${PWD} \
    -B${binary_dir} \
    -G "Unix Makefiles"

cmake --build ${binary_dir} --config Release --target all -j 4
