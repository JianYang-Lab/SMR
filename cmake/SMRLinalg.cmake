# Resolve the gcta::linalg package for SMR.
#
# SMR links GCTA's linear algebra operator library from the gcta_linalg CMake
# package of a GCTA GitHub release instead of building it. When GCTA_LINALG_DIR
# (cache or environment variable) is not set, GCTA_LINALG_VERSION's prebuilt
# package is downloaded from GCTA's GitHub release into <build>/_deps/ and
# cached there for later configures of the same build tree. Set GCTA_LINALG_DIR
# to override with a local package: the extracted gcta_linalg-<os>-<arch>
# directory with its mkl/ and eigen/ install trees, one of those trees, or the
# directory of gcta_linalgConfig.cmake.
#
# The package carries the -march flag through gcta::math_abi (and Eigen
# definitions plus oneMKL for its mkl/ tree); with SMR_BLAS_BACKEND=openblas
# SMR adds EIGEN_USE_BLAS and OpenBLAS itself. The tree follows the BLAS backend
# of this build: SMR_BLAS_BACKEND=mkl links mkl/ when oneMKL was found, every
# other configuration links eigen/, which needs no math library.

include_guard(GLOBAL)

set(GCTA_LINALG_DIR "" CACHE PATH
    "Local gcta_linalg package override (package root, one install tree or directory of gcta_linalgConfig.cmake)")
set(GCTA_LINALG_VERSION "" CACHE STRING
    "GCTA release version of gcta_linalg to download when GCTA_LINALG_DIR is not set (default: 2.0.0; environment variable also read)")

function(_smr_fetch_gcta_linalg_package out_dir out_version)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64)$")
        set(_smr_platform linux-x86_64)
    elseif(CMAKE_SYSTEM_NAME STREQUAL "Darwin" AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64)$")
        set(_smr_platform macos-arm64)
    else()
        message(FATAL_ERROR
            "No prebuilt gcta_linalg package is published for ${CMAKE_SYSTEM_NAME} "
            "${CMAKE_SYSTEM_PROCESSOR}. Build one in a GCTA checkout with scripts/package_linalg.sh "
            "and set GCTA_LINALG_DIR to its path.")
    endif()

    set(_smr_version "${GCTA_LINALG_VERSION}")
    if(NOT _smr_version)
        set(_smr_version "$ENV{GCTA_LINALG_VERSION}")
    endif()
    if(NOT _smr_version)
        set(_smr_version "2.0.0")
    endif()

    # SHA256 values come from the release's SHA256SUMS asset; add new versions
    # only together with hashes checked against that release.
    if(_smr_version STREQUAL "2.0.0" AND _smr_platform STREQUAL "linux-x86_64")
        set(_smr_sha256 "80addc81d756faa6ba7f456f3680e81e1384393ae10de15048d68f51a1294493")
    elseif(_smr_version STREQUAL "2.0.0" AND _smr_platform STREQUAL "macos-arm64")
        set(_smr_sha256 "2de7b047cf935d791abe7701abbfb2ed2bc06130a693454977322700fb5f7225")
    else()
        message(FATAL_ERROR
            "gcta_linalg ${_smr_version} has no pinned prebuilt hash for ${_smr_platform}. "
            "Use a pinned GCTA_LINALG_VERSION or set GCTA_LINALG_DIR to a local package.")
    endif()

    set(_smr_cache_root "${CMAKE_BINARY_DIR}/_deps/gcta_linalg-${_smr_version}")
    set(_smr_package_dir "${_smr_cache_root}/gcta_linalg-${_smr_platform}")
    set(_smr_stamp "${_smr_cache_root}/.extracted-sha256")
    set(_smr_cached FALSE)
    if(EXISTS "${_smr_stamp}" AND IS_DIRECTORY "${_smr_package_dir}")
        file(READ "${_smr_stamp}" _smr_stamp_value)
        string(STRIP "${_smr_stamp_value}" _smr_stamp_value)
        if(_smr_stamp_value STREQUAL _smr_sha256)
            set(_smr_cached TRUE)
        endif()
    endif()

    if(NOT _smr_cached)
        set(_smr_archive_name "gcta_linalg-${_smr_platform}.tar.gz")
        set(_smr_url "https://github.com/JianYang-Lab/GCTA/releases/download/v${_smr_version}/${_smr_archive_name}")
        message(STATUS "Downloading gcta_linalg ${_smr_version} (${_smr_platform}): ${_smr_url}")
        file(REMOVE_RECURSE "${_smr_cache_root}")
        file(MAKE_DIRECTORY "${_smr_cache_root}")
        set(_smr_tarball "${_smr_cache_root}/${_smr_archive_name}")
        file(DOWNLOAD "${_smr_url}" "${_smr_tarball}"
            EXPECTED_HASH "SHA256=${_smr_sha256}" TLS_VERIFY ON
            TIMEOUT 120 INACTIVITY_TIMEOUT 30 STATUS _smr_dl_status)
        list(GET _smr_dl_status 0 _smr_dl_code)
        list(GET _smr_dl_status 1 _smr_dl_message)
        if(NOT _smr_dl_code EQUAL 0)
            file(REMOVE_RECURSE "${_smr_cache_root}")
            message(FATAL_ERROR "Failed to download gcta_linalg from ${_smr_url}: ${_smr_dl_message}")
        endif()
        file(ARCHIVE_EXTRACT INPUT "${_smr_tarball}" DESTINATION "${_smr_cache_root}")
        file(REMOVE "${_smr_tarball}")
        if(NOT IS_DIRECTORY "${_smr_package_dir}")
            file(REMOVE_RECURSE "${_smr_cache_root}")
            message(FATAL_ERROR "Package ${_smr_archive_name} does not contain top-level directory gcta_linalg-${_smr_platform}/")
        endif()
        file(WRITE "${_smr_stamp}" "${_smr_sha256}\n")
    else()
        message(STATUS "Using cached gcta_linalg ${_smr_version} package: ${_smr_package_dir}")
    endif()

    set("${out_dir}" "${_smr_package_dir}" PARENT_SCOPE)
    set("${out_version}" "${_smr_version}" PARENT_SCOPE)
endfunction()

function(smr_configure_gcta_linalg blas_ok)
    set(_smr_linalg_root "${GCTA_LINALG_DIR}")
    if(NOT _smr_linalg_root)
        set(_smr_linalg_root "$ENV{GCTA_LINALG_DIR}")
    endif()
    set(_smr_version_args)
    if(NOT _smr_linalg_root)
        _smr_fetch_gcta_linalg_package(_smr_linalg_root _smr_download_version)
        set(_smr_version_args "${_smr_download_version}" EXACT)
    endif()
    get_filename_component(_smr_linalg_root "${_smr_linalg_root}" ABSOLUTE)

    if(SMR_BLAS_BACKEND STREQUAL "mkl" AND blas_ok AND NOT APPLE)
        set(_smr_linalg_variant mkl)
    else()
        set(_smr_linalg_variant eigen)
    endif()

    # A package directory holds both install trees; a tree directory holds one.
    set(_smr_linalg_dir "${_smr_linalg_root}")
    if(IS_DIRECTORY "${_smr_linalg_dir}/${_smr_linalg_variant}")
        set(_smr_linalg_dir "${_smr_linalg_dir}/${_smr_linalg_variant}")
    endif()
    if(EXISTS "${_smr_linalg_dir}/gcta_linalgConfig.cmake")
        set(_smr_linalg_config_dirs "${_smr_linalg_dir}")
    else()
        file(GLOB _smr_linalg_config_dirs "${_smr_linalg_dir}/lib*/cmake/gcta_linalg")
    endif()
    list(LENGTH _smr_linalg_config_dirs _smr_linalg_config_count)
    if(NOT _smr_linalg_config_count EQUAL 1)
        message(FATAL_ERROR
            "gcta_linalg path '${_smr_linalg_root}' does not contain the ${_smr_linalg_variant} install tree of "
            "the gcta_linalg package (one lib/cmake/gcta_linalg directory expected).")
    endif()

    # find_package remembers the directory of the configuration it found, and
    # that cached directory comes before every search path: drop it so that
    # GCTA_LINALG_DIR or the downloaded cache alone selects the tree.
    unset(gcta_linalg_DIR CACHE)
    find_package(gcta_linalg ${_smr_version_args} CONFIG REQUIRED HINTS "${_smr_linalg_config_dirs}" NO_DEFAULT_PATH)

    if(NOT gcta_linalg_MATH_BACKEND STREQUAL _smr_linalg_variant)
        message(FATAL_ERROR
            "gcta_linalg package ${gcta_linalg_DIR} has math backend ${gcta_linalg_MATH_BACKEND}, but this build "
            "(SMR_BLAS_BACKEND=${SMR_BLAS_BACKEND}) links the ${_smr_linalg_variant} tree.")
    endif()
    # The -march flag of the package reaches every SMR target through
    # gcta::math_abi; the configure summary reports it.
    if(gcta_linalg_ARCH)
        set(SMR_ARCH_FLAG "${gcta_linalg_ARCH}" PARENT_SCOPE)
    else()
        set(SMR_ARCH_FLAG "none" PARENT_SCOPE)
    endif()

    set(_smr_linalg_description "gcta_linalg ${gcta_linalg_VERSION}, ${_smr_linalg_variant} package")
    set(SMR_GCTA_LINALG_DESCRIPTION "${_smr_linalg_description}" PARENT_SCOPE)
    message(STATUS "gcta::linalg: ${_smr_linalg_description} from ${_smr_linalg_config_dirs}")
endfunction()
