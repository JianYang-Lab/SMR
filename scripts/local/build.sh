#!/usr/bin/env bash

set -euo pipefail

CWD=$(pwd)
BUILD_TYPE=${BUILD_TYPE:-RelWithDebInfo}
SMR_BLAS_BACKEND=${SMR_BLAS_BACKEND:-mkl}
MKL_DIR=${MKL_DIR:-/opt/intel/oneapi/mkl/latest/lib/cmake/mkl}
fresh_build=""
cmake_gen=0

function usage {
    echo "usage: build.sh [-f] [-g] [-h]"
    echo "   ";
    echo "  -f | --fresh             : Fresh build";
    echo "  -g | --generate          : Build with cmake generation";
    echo "  -h | --help              : This message";
    echo "   ";
    echo "  Environment: BUILD_TYPE (RelWithDebInfo), SMR_BLAS_BACKEND (mkl|openblas|none), MKL_DIR, GCTA_LINALG_VERSION (2.0.0), GCTA_LINALG_DIR (optional local override)";
}

function parse_args {
    # positional args
    args=()

    # named args
    while [ $# -gt 0 ]; do
        case "$1" in
            -f | --fresh )                fresh_build="--fresh";;
            -g | --generate )             cmake_gen=1;;
            -h | --help )                 usage;                   exit;; # quit and show usage
            * )                           args+=("$1")             # if no match, add it to the positional args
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

    # Set OpenMP root for macOS (Homebrew libomp)
    if [[ "$(uname)" == "Darwin" ]]; then
        export OpenMP_ROOT=/opt/homebrew/opt/libomp
    fi
    
    build_dir="${CWD}/build/${BUILD_TYPE}"

    if [[ $cmake_gen == 1 || ! -d "$build_dir" ]]; then
    cmake ${fresh_build} \
        -DCMAKE_BUILD_TYPE="${BUILD_TYPE}" \
        -DCMAKE_INSTALL_PREFIX="${build_dir}/installed/usr" \
        -DSMR_BLAS_BACKEND="${SMR_BLAS_BACKEND}" \
        -DMKL_DIR="${MKL_DIR}" \
        -B "$build_dir" \
        -S . \
        -G Ninja
    fi

    cmake --build "$build_dir"
}


run "$@";
