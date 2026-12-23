#!/usr/bin/env bash

set -euo pipefail

repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
build_dir=${1:-"${repo_dir}/build/Coverage"}
jobs=${TEST_JOBS:-8}
min_line=${SMR_COVERAGE_MIN_LINE:-95}
min_total=${SMR_COVERAGE_MIN_TOTAL:-98}
min_file=${SMR_COVERAGE_MIN_FILE_LINE:-95}
min_branch=${SMR_COVERAGE_MIN_BRANCH:-0}
report_only=${SMR_COVERAGE_REPORT_ONLY:-0}
clean=${SMR_COVERAGE_CLEAN:-1}

if ! command -v gcovr >/dev/null 2>&1; then
    echo "gcovr is required to measure SMR coverage" >&2
    exit 1
fi

if [[ -z "${GCTA_LINALG_DIR:-}" ]]; then
    echo "GCTA_LINALG_DIR must name the extracted gcta_linalg package (GCTA's scripts/package_linalg.sh)" >&2
    exit 1
fi

if [[ "${clean}" == "1" && -d "${build_dir}" ]]; then
    cmake -E remove_directory "${build_dir}"
fi

cmake -S "${repo_dir}" -B "${build_dir}" -G Ninja \
    -DCMAKE_BUILD_TYPE=Debug \
    -DGCTA_LINALG_DIR="${GCTA_LINALG_DIR}" \
    -DSMR_BLAS_BACKEND=mkl \
    -DBUILD_WITH_MIMALLOC=OFF \
    -DBUILD_TESTING=ON \
    -DCMAKE_C_FLAGS="--coverage -O0 -g" \
    -DCMAKE_CXX_FLAGS="--coverage -O0 -g" \
    -DCMAKE_EXE_LINKER_FLAGS="--coverage"
cmake --build "${build_dir}" --parallel "${jobs}"
find "${build_dir}" -type f -name '*.gcda' -delete
SMR_REFERENCE_BINARY= ctest --test-dir "${build_dir}" --output-on-failure

mkdir -p "${build_dir}/coverage"
gcovr_args=(
    --root "${repo_dir}"
    --object-directory "${build_dir}"
    --filter "${repo_dir}/src/"
    --print-summary
    --txt "${build_dir}/coverage/coverage.txt"
    --json-summary-pretty
    --json-summary "${build_dir}/coverage/coverage.json"
)
if [[ "${report_only}" != "1" ]]; then
    gcovr_args+=(--fail-under-line "${min_line}" --fail-under-branch "${min_branch}")
fi
gcovr "${gcovr_args[@]}"

# Per-file floors and the effective total: tests/audit_coverage.py removes only
# documented unreachable/gcov-artifact lines from the denominators and reports
# both raw and effective percentages.
coverage_audit_args=(
    --summary "${build_dir}/coverage/coverage.json"
    --min-line "${min_total}"
    --min-file-line "${min_file}"
)
if [[ "${report_only}" != "1" ]]; then
    coverage_audit_args+=(--enforce)
fi
python3 "${repo_dir}/tests/audit_coverage.py" "${coverage_audit_args[@]}"

echo "Coverage report: ${build_dir}/coverage/coverage.txt"
if [[ "${report_only}" == "1" ]]; then
    echo "Report-only mode: raw line target ${min_line}%, effective total ${min_total}%, per-file ${min_file}%, branch target ${min_branch}% not enforced"
fi
