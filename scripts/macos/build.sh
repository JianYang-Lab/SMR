#!/usr/bin/env bash

set -euo pipefail

CWD=$(pwd)
APP_NAME=smr

BUILD_TYPE=${BUILD_TYPE:-Release}
SMR_BLAS_BACKEND=${SMR_BLAS_BACKEND:-none}
OpenMP_ROOT=${OpenMP_ROOT:-/opt/homebrew/opt/libomp}

fresh_build=""
cmake_gen=0
package_app=0

function usage {
    echo "usage: build.sh [-f] [-g] [-p] [-h]"
    echo "   ";
    echo "  -f | --fresh             : Fresh build";
    echo "  -g | --generate          : Build with cmake generation";
    echo "  -p | --package           : Package a portable binary with dylibbundler";
    echo "  -h | --help              : This message";
    echo "   ";
    echo "  Environment: BUILD_TYPE (Release), SMR_BLAS_BACKEND (none|openblas), OpenMP_ROOT (/opt/homebrew/opt/libomp), GCTA_LINALG_VERSION (2.0.0), GCTA_LINALG_DIR (optional local override)";
}

function parse_args {
    # positional args
    args=()

    # named args
    while [ $# -gt 0 ]; do
        case "$1" in
            -f | --fresh )     fresh_build="--fresh";;
            -g | --generate )  cmake_gen=1;;
            -p | --package )   package_app=1;;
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

    build_dir="${CWD}/build/${BUILD_TYPE}"

    export OpenMP_ROOT

    if [[ $cmake_gen == 1 || ! -d "$build_dir" ]]; then
        cmake ${fresh_build} \
            -DCMAKE_BUILD_TYPE="${BUILD_TYPE}" \
            -DSMR_BLAS_BACKEND="${SMR_BLAS_BACKEND}" \
            -B "$build_dir" \
            -S .
    fi

    cmake --build "$build_dir"

    if [[ $package_app == 1 ]]; then
        # Package: bundle non-system dylibs (libz, libomp) next to the binary
        package_dir="${build_dir}/package"
        rm -rf "${package_dir}"
        mkdir -p "${package_dir}/libs"
        cp "${build_dir}/${APP_NAME}" "${package_dir}/"

        dylibbundler -od -b \
            -x "${package_dir}/${APP_NAME}" \
            -d "${package_dir}/libs" \
            -s "${build_dir}/_deps/zlib-build" \
            -s /opt/homebrew/lib \
            -i /usr/lib \
            -p @executable_path/libs/

        echo "Portable package: ${package_dir}"

        # Zip: wrap in a top-level directory so unzip doesn't scatter files
        version=$(sed -n 's/.*#define SMR_VERSION "\(.*\)".*/\1/p' src/config.h)
        arch=$(uname -m)
        zip_name="${APP_NAME}-${version}-macOS-${arch}"
        zip_dir=$(mktemp -d)
        rm -rf "${zip_dir}/${zip_name}"
        mv "${package_dir}" "${zip_dir}/${zip_name}"
        rm -f "${build_dir}/${zip_name}.zip"
        (cd "${zip_dir}" && zip -r "${build_dir}/${zip_name}.zip" "${zip_name}")
        mv "${zip_dir}/${zip_name}" "${package_dir}"
        rm -rf "${zip_dir}"

        echo "Zip archive: ${build_dir}/${zip_name}.zip"
    fi
}

run "$@";
