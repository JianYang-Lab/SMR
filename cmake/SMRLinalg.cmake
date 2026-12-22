# Resolve and attach the standalone gcta::linalg subproject from GCTA.
#
# Discovery order:
#   1. Explicit -DGCTA_LINALG_SOURCE_DIR=/path/to/GCTA/linalg (or GCTA root)
#   2. Sibling checkout ${CMAKE_CURRENT_SOURCE_DIR}/../GCTA/linalg
#
# Math backend mapping:
#   - SMR_BLAS_BACKEND=mkl (when MKL was found) -> GCTA_LINALG_MATH_BACKEND=mkl
#   - SMR_BLAS_BACKEND=openblas or none (or MKL unavailable) -> GCTA_LINALG_MATH_BACKEND=eigen
#     (on macOS with Accelerate, GCTA_LINALG_MATH_BACKEND=accelerate when SMR_BLAS_BACKEND=mkl)

include_guard(GLOBAL)

set(GCTA_LINALG_SOURCE_DIR "" CACHE PATH "Path to GCTA/linalg (or GCTA repository root)")

function(smr_configure_gcta_linalg blas_ok)
    set(_gcta_linalg_dir "${GCTA_LINALG_SOURCE_DIR}")
    if(NOT _gcta_linalg_dir)
        get_filename_component(_sibling_gcta "${CMAKE_SOURCE_DIR}/../GCTA/linalg" ABSOLUTE)
        if(EXISTS "${_sibling_gcta}/CMakeLists.txt")
            set(_gcta_linalg_dir "${_sibling_gcta}")
        endif()
    elseif(EXISTS "${_gcta_linalg_dir}/linalg/CMakeLists.txt")
        set(_gcta_linalg_dir "${_gcta_linalg_dir}/linalg")
    endif()

    if(NOT _gcta_linalg_dir OR NOT EXISTS "${_gcta_linalg_dir}/CMakeLists.txt")
        message(FATAL_ERROR
            "Could not find GCTA standalone linalg subproject. "
            "Set -DGCTA_LINALG_SOURCE_DIR=/path/to/GCTA/linalg (checked '${_gcta_linalg_dir}').")
    endif()

    if(SMR_BLAS_BACKEND STREQUAL "mkl" AND blas_ok AND NOT APPLE)
        set(_linalg_math "mkl")
    elseif(APPLE AND SMR_BLAS_BACKEND STREQUAL "mkl")
        set(_linalg_math "accelerate")
    else()
        set(_linalg_math "eigen")
    endif()
    set(GCTA_LINALG_MATH_BACKEND "${_linalg_math}" CACHE STRING
        "Math backend for standalone gcta_linalg: auto, mkl, accelerate, eigen" FORCE)

    # Keep GCTA's generated headers and objects neatly isolated under build/_deps/gcta_linalg.
    add_subdirectory("${_gcta_linalg_dir}" "${CMAKE_BINARY_DIR}/_deps/gcta_linalg" EXCLUDE_FROM_ALL)
    message(STATUS "gcta::linalg: attached from ${_gcta_linalg_dir} (backend=${GCTA_LINALG_MATH_BACKEND})")
endfunction()
