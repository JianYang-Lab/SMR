#!/usr/bin/env bash

set -euo pipefail

# Packages an existing macOS build of smr into a self-contained zip archive:
#   build/<BUILD_TYPE>/smr-<version>-macOS-<arch>.zip
#
# The archive holds one top-level directory, smr-<version>-macOS-<arch>, with
# the smr binary and its non-system dylibs in libs/.
#
# Environment:
#   BUILD_TYPE  Build directory name under build/ (default: Release)

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP_NAME=smr
BUILD_TYPE=${BUILD_TYPE:-Release}

step() {
    printf '\n==> %s\n' "$*"
}

die() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}

usage() {
    cat <<EOF
Usage: $(basename "$0") [-h]

Package an existing macOS SMR build into:
  ${PROJECT_ROOT}/build/${BUILD_TYPE}/smr-<version>-macOS-<arch>.zip

Run scripts/macos/build.sh first to build smr.

Environment:
  BUILD_TYPE  Build directory name under build/ (default: Release)
EOF
}

if [ "$#" -gt 0 ]; then
    case "$1" in
        -h|--help) usage; exit 0 ;;
        *) usage >&2; die "unexpected argument: $1" ;;
    esac
fi

[ "$(uname -s)" = "Darwin" ] || die "scripts/macos/package.sh runs on macOS only"

for tool in dylibbundler zip codesign otool; do
    command -v "${tool}" >/dev/null 2>&1 || die "required tool not found: ${tool}"
done

cd "${PROJECT_ROOT}"
build_dir="${PROJECT_ROOT}/build/${BUILD_TYPE}"
[ -x "${build_dir}/${APP_NAME}" ] || die "executable not found: ${build_dir}/${APP_NAME} (run scripts/macos/build.sh first)"

step "Bundle dylibs and package ${APP_NAME}"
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

# Rewriting Mach-O load commands invalidates the ad-hoc signature, so
# Apple Silicon would kill the binary at startup; re-sign and verify.
while IFS= read -r lib; do
    codesign --force --sign - "${lib}"
    codesign --verify --strict "${lib}"
done < <(find "${package_dir}/libs" -name '*.dylib' | sort)
codesign --force --sign - "${package_dir}/${APP_NAME}"
codesign --verify --strict "${package_dir}/${APP_NAME}"

# Every dependency must come from libs/ next to smr or from macOS itself.
outside=$(otool -L "${package_dir}/${APP_NAME}" | tail -n +2 | awk '{print $1}' \
    | grep -v -E '^(@executable_path/|/usr/lib/|/System/Library/)' || true)
if [[ -n "${outside}" ]]; then
    echo "Package binary still depends on libraries outside it and the system:" >&2
    echo "${outside}" >&2
    exit 1
fi

echo "Portable package: ${package_dir}"

# Zip: wrap in a top-level directory so unzip doesn't scatter files
version=$(sed -n 's/.*#define SMR_VERSION "\(.*\)".*/\1/p' src/config.h)
arch=$(uname -m)
zip_name="${APP_NAME}-${version}-macOS-${arch}"
zip_dir=$(mktemp -d)
rm -rf "${zip_dir}/${zip_name}"
mv "${package_dir}" "${zip_dir}/${zip_name}"
rm -f "${build_dir}/${zip_name}.zip"
(cd "${zip_dir}" && COPYFILE_DISABLE=1 zip -r -X "${build_dir}/${zip_name}.zip" "${zip_name}")
mv "${zip_dir}/${zip_name}" "${package_dir}"
rm -rf "${zip_dir}"

echo "Zip archive: ${build_dir}/${zip_name}.zip"
