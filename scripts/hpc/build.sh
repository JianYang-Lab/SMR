#!/usr/bin/env bash

set -euo pipefail

CWD=$(pwd)

BUILD_TYPE=${BUILD_TYPE:-Release}
SMR_BLAS_BACKEND=${SMR_BLAS_BACKEND:-mkl}

fresh_build=""
cmake_gen=0

function usage {
    echo "usage: build.sh [-f] [-g] [-h]"
    echo "   ";
    echo "  -f | --fresh             : Fresh build";
    echo "  -g | --generate          : Build with cmake generation";
    echo "  -h | --help              : This message";
    echo "   ";
    echo "  Environment: BUILD_TYPE (Release), SMR_BLAS_BACKEND (mkl|openblas|none)";
}

function parse_args {
    # positional args
    args=()

    # named args
    while [ $# -gt 0 ]; do
        case "$1" in
            -f | --fresh )     fresh_build="--fresh";;
            -g | --generate )  cmake_gen=1;;
            -h | --help )      usage;                   exit;; # quit and show usage
            * )                args+=("$1")             # if no match, add it to the positional args
        esac
        shift # move to next kv pair
    done

    set -- ${args[@]+"${args[@]}"}

    if [ ${#args[@]} -ne 0 ]; then
        echo "not support args: ${args[@]}"
        exit;
    fi
}


function run {
    parse_args "$@"

    echo "Current working directory: ${CWD}"

    # Some modulefiles are not 'set -u' clean; relax strict mode around module
    set +u
    module load gcc/11.2.0 cmake intelmkl
    set -u

    if [[ $cmake_gen == 1 ]]; then
        # Generate cmake
        cmake ${fresh_build} -DCMAKE_BUILD_TYPE=${BUILD_TYPE} \
            -DCMAKE_TOOLCHAIN_FILE=cmake/hpc-toolchain.cmake \
            -DCMAKE_INSTALL_PREFIX=${CWD}/build/${BUILD_TYPE}/installed/usr \
            -DSMR_BLAS_BACKEND=${SMR_BLAS_BACKEND} \
            -B build/${BUILD_TYPE} -S .
    fi

    cmake --build build/${BUILD_TYPE}
}

run "$@"
