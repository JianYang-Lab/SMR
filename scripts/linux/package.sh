#!/usr/bin/env bash

set -euo pipefail

# Packages an existing Linux release build as a self-contained tarball:
#   ${OUTPUT_DIR}/smr-<version>-Linux-<arch>.tar.gz
#
# The tarball has one top-level directory, smr-<version>-Linux-<arch>, holding
# only the smr executable. It must be built with -DSMR_STATIC_LINK=ON so that
# oneMKL (when the mkl backend is used), libstdc++, libgcc, libgomp and zlib are
# linked statically and only glibc base libraries remain in DT_NEEDED.
# The archive is extracted and smoke-tested before it is published.
#
# Environment:
#   BUILD_DIR    build tree containing smr (default: <repo>/build/Release)
#   OUTPUT_DIR   artifact directory (default: <repo>/build)
#   KEEP_STAGE=1 keep the staging directory after success

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

BUILD_DIR="${BUILD_DIR:-build/Release}"
case "${BUILD_DIR}" in
    /*) ;;
    *) BUILD_DIR="${PROJECT_ROOT}/${BUILD_DIR}" ;;
esac

OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_ROOT}/build}"
case "${OUTPUT_DIR}" in
    /*) ;;
    *) OUTPUT_DIR="${PROJECT_ROOT}/${OUTPUT_DIR}" ;;
esac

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

Package an existing Linux SMR build as:
  ${OUTPUT_DIR}/smr-<version>-Linux-<arch>.tar.gz

The tar contains one top-level directory, smr-<version>-Linux-<arch>, with only
the smr executable. BUILD_DIR must be configured with -DSMR_STATIC_LINK=ON and
built; on a oneMKL build only glibc base libraries remain dynamically linked.

Environment:
  BUILD_DIR    Build tree containing smr (default: <repo>/build/Release)
  OUTPUT_DIR   Artifact directory (default: <repo>/build)
  KEEP_STAGE=1 Keep the staging directory after success

The archive is extracted into a clean directory and checked with readelf and
ldd, a banner/flag-list run and, when python3 and tests/generate_synthetic.py
are available, --make-besd and an SMR analysis run before publishing.
EOF
}

if [ "$#" -gt 0 ]; then
    case "$1" in
        -h|--help) usage; exit 0 ;;
        *) usage >&2; die "unexpected argument: $1" ;;
    esac
fi

[ "$(uname -s)" = "Linux" ] || die "scripts/linux/package.sh runs on Linux only"

for tool in tar readelf ldd sha256sum install; do
    command -v "${tool}" >/dev/null 2>&1 || die "required tool not found: ${tool}"
done

[ -d "${BUILD_DIR}" ] || die "build directory not found: ${BUILD_DIR} (build first)"
[ -x "${BUILD_DIR}/smr" ] || die "executable not found: ${BUILD_DIR}/smr (build first)"
grep -q '^SMR_STATIC_LINK:BOOL=ON$' "${BUILD_DIR}/CMakeCache.txt" \
    || die "${BUILD_DIR} was not configured with -DSMR_STATIC_LINK=ON"

VERSION="$(sed -n 's/^#define SMR_VERSION "\([^"]*\)"$/\1/p' "${PROJECT_ROOT}/src/config.h")"
[ -n "${VERSION}" ] || die "cannot read SMR_VERSION from src/config.h"
MACHINE="$(uname -m)"
PACKAGE_NAME="smr-${VERSION}-Linux-${MACHINE}"
TAR_NAME="${PACKAGE_NAME}.tar.gz"

mkdir -p "${OUTPUT_DIR}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/smr-linux-package.XXXXXX")"

cleanup() {
    local status=$?
    if [ "${status}" -ne 0 ] || [ "${KEEP_STAGE:-0}" = "1" ]; then
        printf 'staging retained: %s\n' "${WORK}" >&2
    else
        rm -rf "${WORK}"
    fi
}
trap cleanup EXIT

STAGE_ROOT="${WORK}/stage"
STAGE_DIR="${STAGE_ROOT}/${PACKAGE_NAME}"
mkdir -p "${STAGE_DIR}"

step "Stage smr ${VERSION} (${PACKAGE_NAME})"
install -m 0755 "${BUILD_DIR}/smr" "${STAGE_DIR}/smr"

# Only glibc ABI libraries may remain dynamically linked; libstdc++, libgcc_s,
# libgomp, zlib and oneMKL must all have been linked statically.
is_glibc_library() {
    case "$1" in
        linux-vdso.so.*|ld-linux*.so.*|libc.so.*|libm.so.*|libdl.so.*|\
        libpthread.so.*|librt.so.*|libmvec.so.*)
            return 0
            ;;
    esac
    return 1
}

check_dependencies() {
    local binary="$1" soname output ldd_out
    while IFS= read -r soname; do
        [ -n "${soname}" ] || continue
        is_glibc_library "${soname}" \
            || die "${binary} has non-glibc DT_NEEDED entry ${soname}; rebuild with -DSMR_STATIC_LINK=ON"
    done < <(readelf -d "${binary}" | awk '/\(NEEDED\)/ { sub(/^.*\[/, ""); sub(/\].*$/, ""); print }')

    if ! ldd_out="$(env -u LD_PRELOAD -u LD_LIBRARY_PATH LC_ALL=C ldd "${binary}" 2>&1)"; then
        printf '%s\n' "${ldd_out}" >&2
        die "ldd failed for ${binary}"
    fi
    case "${ldd_out}" in
        *"not found"*)
            printf '%s\n' "${ldd_out}" >&2
            die "${binary} has unresolved shared libraries"
            ;;
    esac
}

check_glibc_baseline() {
    local binary="$1" max
    max="$(readelf -V "${binary}" 2>/dev/null \
        | grep -oE 'GLIBC_[0-9]+(\.[0-9]+)+' \
        | sed 's/^GLIBC_//' | LC_ALL=C sort -Vu | tail -n1 || true)"
    if [ -n "${max}" ] && [ "${max}" != "2.35" ] \
        && [ "$(printf '2.35\n%s\n' "${max}" | LC_ALL=C sort -V | tail -n1)" = "${max}" ]; then
        printf 'warning: %s requires GLIBC_%s, newer than the Ubuntu 22.04 release baseline 2.35\n' \
            "${binary}" "${max}" >&2
    fi
}

run_smoke() {
    local exe="$1" work="$2" data status
    mkdir -p "${work}"
    data="${work}/data"

    set +e
    (cd "${work}" && env -u LD_PRELOAD -u LD_LIBRARY_PATH \
        "${exe}" >"${work}/usage.out" 2>"${work}/usage.err")
    status=$?
    set -e
    [ "${status}" -eq 1 ] || die "${exe}: no-argument run exited ${status}, expected 1 (usage flag list)"
    grep -Fq "* Version ${VERSION} Linux" "${work}/usage.out" \
        || die "${exe}: usage output lacks the expected version banner"
    grep -Fq "flags include:" "${work}/usage.out" \
        || die "${exe}: usage output lacks the flag list"

    if ! command -v python3 >/dev/null 2>&1 || [ ! -f "${PROJECT_ROOT}/tests/generate_synthetic.py" ]; then
        printf 'warning: python3 or tests/generate_synthetic.py not found; skipping functional smoke\n' >&2
        return 0
    fi

    python3 "${PROJECT_ROOT}/tests/generate_synthetic.py" --output-dir "${data}" \
        >"${work}/generate.log" 2>&1 || { cat "${work}/generate.log" >&2; die "synthetic data generation failed"; }

    if ! (cd "${work}" && env -u LD_PRELOAD -u LD_LIBRARY_PATH \
        "${exe}" --eqtl-flist "${data}/my.flist" --make-besd --out "${work}/eqtl" \
        >"${work}/make-besd.log" 2>&1); then
        cat "${work}/make-besd.log" >&2
        die "${exe}: --make-besd smoke run failed"
    fi
    grep -Fq "Analysis finished" "${work}/make-besd.log" \
        || die "${exe}: --make-besd did not finish cleanly"
    for ext in besd esi epi; do
        [ -s "${work}/eqtl.${ext}" ] || die "${exe}: --make-besd did not produce eqtl.${ext}"
    done

    if ! (cd "${work}" && env -u LD_PRELOAD -u LD_LIBRARY_PATH \
        "${exe}" --bfile "${data}/reference" --gwas-summary "${data}/gwas.ma" \
        --beqtl-summary "${work}/eqtl" --out "${work}/smr" >"${work}/smr.log" 2>&1); then
        cat "${work}/smr.log" >&2
        die "${exe}: SMR analysis smoke run failed"
    fi
    grep -Fq "Analysis finished" "${work}/smr.log" \
        || die "${exe}: SMR analysis did not finish cleanly"
    [ -s "${work}/smr.smr" ] || die "${exe}: SMR analysis did not produce a non-empty smr.smr"
}

check_dependencies "${STAGE_DIR}/smr"
check_glibc_baseline "${STAGE_DIR}/smr"

TMP_TAR="${WORK}/${TAR_NAME}"
step "Create tarball ${TAR_NAME}"
COPYFILE_DISABLE=1 tar -czf "${TMP_TAR}" -C "${STAGE_ROOT}" -- "${PACKAGE_NAME}"

step "Validate extracted tarball"
EXTRACT_DIR="${WORK}/extract"
mkdir -p "${EXTRACT_DIR}"
tar -xzf "${TMP_TAR}" -C "${EXTRACT_DIR}"

EXPECTED_ENTRIES="$(printf '%s\n' "${PACKAGE_NAME}/" "${PACKAGE_NAME}/smr")"
ACTUAL_ENTRIES="$(tar -tzf "${TMP_TAR}" | LC_ALL=C sort)"
[ "${ACTUAL_ENTRIES}" = "${EXPECTED_ENTRIES}" ] \
    || die "unexpected tar entries: ${ACTUAL_ENTRIES}"

EXTRACTED_EXE="${EXTRACT_DIR}/${PACKAGE_NAME}/smr"
[ -x "${EXTRACTED_EXE}" ] || die "extracted smr is not executable"
check_dependencies "${EXTRACTED_EXE}"
run_smoke "${EXTRACTED_EXE}" "${WORK}/smoke"

step "Publish artifact"
mv -f "${TMP_TAR}" "${OUTPUT_DIR}/${TAR_NAME}"

printf '\nCreated:\n  %s\n' "${OUTPUT_DIR}/${TAR_NAME}"
sha256sum "${OUTPUT_DIR}/${TAR_NAME}"
