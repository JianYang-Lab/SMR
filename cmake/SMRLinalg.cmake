# Resolve the gcta::linalg package for SMR.
#
# SMR links GCTA's linear algebra operator library from the package that
# GCTA's scripts/linux/package_linalg.sh produces instead of building it from
# a GCTA source checkout. The package carries the Eigen definitions, the
# target architecture flag and the math library through gcta::math_abi, so
# every SMR translation unit that links gcta::linalg compiles against the
# same interface as the library.
#
# GCTA_LINALG_DIR names the package: the extracted gcta_linalg-<os>-<arch>
# directory with its mkl/ and eigen/ install trees, one of those trees, or
# the directory of gcta_linalgConfig.cmake. The tree follows the BLAS backend
# of this build: SMR_BLAS_BACKEND=mkl links mkl/ when oneMKL was found, every
# other configuration links eigen/, which needs no math library.

include_guard(GLOBAL)

set(GCTA_LINALG_DIR "" CACHE PATH
    "The gcta_linalg package: the extracted gcta_linalg-<os>-<arch> directory, one of its install trees, or the directory of gcta_linalgConfig.cmake")

function(smr_configure_gcta_linalg blas_ok)
    set(_smr_linalg_dir "${GCTA_LINALG_DIR}")
    if(NOT _smr_linalg_dir)
        set(_smr_linalg_dir "$ENV{GCTA_LINALG_DIR}")
    endif()
    if(NOT _smr_linalg_dir)
        message(FATAL_ERROR
            "GCTA_LINALG_DIR is not set. Build the gcta::linalg package with scripts/linux/package_linalg.sh in "
            "the GCTA checkout, extract gcta_linalg-<os>-<arch>.tar.gz and configure with "
            "-DGCTA_LINALG_DIR=<the extracted directory>.")
    endif()
    get_filename_component(_smr_linalg_dir "${_smr_linalg_dir}" ABSOLUTE)

    if(SMR_BLAS_BACKEND STREQUAL "mkl" AND blas_ok AND NOT APPLE)
        set(_smr_linalg_variant mkl)
    else()
        set(_smr_linalg_variant eigen)
    endif()

    # The extracted tarball directory holds both install trees.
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
            "GCTA_LINALG_DIR '${GCTA_LINALG_DIR}' does not contain the ${_smr_linalg_variant} install tree of "
            "the gcta_linalg package (one lib/cmake/gcta_linalg directory expected).")
    endif()

    # find_package remembers the directory of the configuration it found, and
    # that cached directory comes before every search path: drop it so that
    # GCTA_LINALG_DIR alone selects the tree.
    unset(gcta_linalg_DIR CACHE)
    find_package(gcta_linalg CONFIG REQUIRED HINTS "${_smr_linalg_config_dirs}" NO_DEFAULT_PATH)

    if(NOT gcta_linalg_MATH_BACKEND STREQUAL _smr_linalg_variant)
        message(FATAL_ERROR
            "GCTA_LINALG_DIR holds the ${gcta_linalg_MATH_BACKEND} install tree of gcta_linalg, but this build "
            "(SMR_BLAS_BACKEND=${SMR_BLAS_BACKEND}) links the ${_smr_linalg_variant} tree.")
    endif()
    # Eigen types cross the library boundary, so SMR and the package have to
    # be compiled for the same architecture. The package interface carries its
    # flag, and a different one would silently replace SMR's own.
    if(SMR_ARCH_FLAG STREQUAL "none")
        set(_smr_arch_flag "")
    else()
        set(_smr_arch_flag "${SMR_ARCH_FLAG}")
    endif()
    if(NOT gcta_linalg_ARCH STREQUAL _smr_arch_flag)
        message(FATAL_ERROR
            "The gcta_linalg package was built with '${gcta_linalg_ARCH}' and SMR with '${SMR_ARCH_FLAG}'; "
            "rebuild the package with GCTA_LINALG_ARCH set accordingly.")
    endif()

    set(_smr_linalg_description "gcta_linalg ${gcta_linalg_VERSION}, ${_smr_linalg_variant} package")
    set(SMR_GCTA_LINALG_DESCRIPTION "${_smr_linalg_description}" PARENT_SCOPE)
    message(STATUS "gcta::linalg: ${_smr_linalg_description} from ${_smr_linalg_config_dirs}")
endfunction()
