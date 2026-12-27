#!/usr/bin/env bash

set -euo pipefail

# Installs an existing HPC build of smr and packages it as an AppImage with
# bundled oneMKL kernel libraries, linuxdeploy and appimagetool.
#
# Environment:
#   BUILD_TYPE             Build directory name under build/ (default: Release)
#   MKL_LIBDIR             Directory of oneMKL kernel .so.2 libraries
#   LINUX_DEPLOY_BIN       Path to linuxdeploy
#   APP_IMAGE_TOOL_BIN     Path to appimagetool
#   APP_IMAGE_RUNTIME_FILE Path to the AppImage runtime file

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP_NAME=smr
BUILD_TYPE=${BUILD_TYPE:-Release}
# MKL shared libraries to bundle into the AppImage; defaults to the module's
# MKLROOT, falling back to the site oneAPI path.
MKL_LIBDIR=${MKL_LIBDIR:-${MKLROOT:-/soft/compiler/intel/oneapi-2022.2/mkl/2022.1.0}/lib/intel64}

die() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}

usage() {
    cat <<EOF
Usage: $(basename "$0") [-h]

Install an existing HPC SMR build and build an AppImage from it.
Run scripts/hpc/build.sh -g first to configure and build with the install prefix.

Environment:
  BUILD_TYPE             (Release)
  MKL_LIBDIR             (from MKLROOT or site default)
  LINUX_DEPLOY_BIN       Path to linuxdeploy
  APP_IMAGE_TOOL_BIN     Path to appimagetool
  APP_IMAGE_RUNTIME_FILE Path to the AppImage runtime file
EOF
}

if [ "$#" -gt 0 ]; then
    case "$1" in
        -h|--help) usage; exit 0 ;;
        *) usage >&2; die "unexpected argument: $1" ;;
    esac
fi

cd "${PROJECT_ROOT}"
[ -x "build/${BUILD_TYPE}/${APP_NAME}" ] || die "executable not found: build/${BUILD_TYPE}/${APP_NAME} (run scripts/hpc/build.sh -g first)"

# Some modulefiles are not 'set -u' clean; relax strict mode around module
set +u
module load gcc/11.2.0 cmake intelmkl
set -u

cmake --install build/${BUILD_TYPE}

installed_lib=build/${BUILD_TYPE}/installed/usr/lib
if [[ ! -d ${installed_lib} ]]; then
    mkdir -p ${installed_lib}
fi

cp ${MKL_LIBDIR}/libmkl_avx512.so.2 ${installed_lib}/
cp ${MKL_LIBDIR}/libmkl_avx2.so.2 ${installed_lib}/
cp ${MKL_LIBDIR}/libmkl_def.so.2 ${installed_lib}/
strip ${installed_lib}/libmkl_avx512.so.2
strip ${installed_lib}/libmkl_avx2.so.2
strip ${installed_lib}/libmkl_def.so.2

# You should set the linuxdeploy and appimagetool path.
echo "Path of linuxdeploy: ${LINUX_DEPLOY_BIN}"
echo "Path of appimagetool: ${APP_IMAGE_TOOL_BIN}"
echo "Path of appimagetool: ${APP_IMAGE_RUNTIME_FILE}"
# Packaging
${LINUX_DEPLOY_BIN} --appdir build/${BUILD_TYPE}/installed \
    --executable build/${BUILD_TYPE}/installed/usr/bin/${APP_NAME} \
    --library $(gcc -print-file-name=libstdc++.so.6) \
    --library $(gcc -print-file-name=libgcc_s.so.1) \
    --desktop-file build/${BUILD_TYPE}/installed/usr/share/applications/${APP_NAME}.desktop \
    --icon-file build/${BUILD_TYPE}/installed/usr/share/icons/hicolor/256x256/apps/${APP_NAME}.png

${APP_IMAGE_TOOL_BIN} build/${BUILD_TYPE}/installed --runtime-file ${APP_IMAGE_RUNTIME_FILE}
