# SMR CMakeLists.txt

cmake_minimum_required(VERSION 3.18...3.28)

# Version: src/config.h is the single source of truth
file(STRINGS "${CMAKE_SOURCE_DIR}/src/config.h" SMR_VERSION_LINE REGEX "#define SMR_VERSION")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" SMR_VERSION "${SMR_VERSION_LINE}")
project(smr VERSION ${SMR_VERSION} LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD_REQUIRED TRUE)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build." FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo" "MinSizeRel")
endif()

option(BUILD_WITH_MIMALLOC "Use mimalloc for improved memory allocation performance" ON)
option(SMR_STATIC_LINK "Statically link C++ runtime, GNU OpenMP, zlib and oneMKL into smr (Linux only)" OFF)
if(SMR_STATIC_LINK AND (APPLE OR NOT UNIX))
    message(FATAL_ERROR "SMR_STATIC_LINK is only supported on Linux")
endif()

# ---- Dependencies ----
include(cmake/CPM.cmake)
set(FETCHCONTENT_QUIET ON)
set(FETCHCONTENT_UPDATES_DISCONNECTED ON)

# Silence deprecation warnings from third-party projects with old
# cmake_minimum_required (e.g. Eigen 3.4.0). Only effective on CMake >= 4.0.
set(CMAKE_POLICY_VERSION_MINIMUM 3.10)

include(cmake/SMRBlas.cmake)
smr_configure_blas(smr_blas_ok)
set(SMR_BLAS_ENABLED "${smr_blas_ok}")

find_package(OpenMP REQUIRED)

CPMAddPackage(NAME eigen GITHUB_REPOSITORY eigen-mirror/eigen GIT_TAG 3.4.0
              EXCLUDE_FROM_ALL YES SYSTEM YES OPTIONS "BUILD_TESTING OFF" "EIGEN_BUILD_DOC OFF")
include(cmake/SMRModule.cmake)
include(cmake/SMRLinalg.cmake)
smr_configure_gcta_linalg(${smr_blas_ok})
# Fetch zlib as a release tarball (not git): zlib's CMakeLists renames
# zconf.h inside its own source tree, which permanently dirties CPM's
# git cache and triggers a 'cache is dirty' warning on every configure.
CPMAddPackage(NAME zlib
              URL https://github.com/madler/zlib/archive/refs/tags/v1.3.1.tar.gz
              URL_HASH SHA256=17e88863f3600672ab49182f217281b6fc4d3c762bde361935e436a95214d05c
              EXCLUDE_FROM_ALL YES SYSTEM YES OPTIONS "ZLIB_BUILD_EXAMPLES OFF")
if(SMR_STATIC_LINK)
    set(SMR_ZLIB_TARGET zlibstatic)
else()
    set(SMR_ZLIB_TARGET zlib)
endif()
CPMAddPackage(NAME fmt GITHUB_REPOSITORY fmtlib/fmt GIT_TAG 12.1.0
              EXCLUDE_FROM_ALL YES SYSTEM YES OPTIONS "FMT_DOC OFF" "FMT_TEST OFF")
CPMAddPackage(NAME spdlog GITHUB_REPOSITORY gabime/spdlog VERSION 1.15.3
              EXCLUDE_FROM_ALL YES SYSTEM YES OPTIONS "SPDLOG_BUILD_EXAMPLE OFF" "SPDLOG_FMT_EXTERNAL ON")
CPMAddPackage(NAME CLI11 GITHUB_REPOSITORY CLIUtils/CLI11 GIT_TAG v2.7.2
              EXCLUDE_FROM_ALL YES SYSTEM YES
              OPTIONS "CLI11_BUILD_EXAMPLES OFF" "CLI11_BUILD_TESTS OFF" "CLI11_BUILD_DOCS OFF" "CLI11_INSTALL OFF")
if(BUILD_WITH_MIMALLOC)
    # On macOS static override needs mimalloc's single object file: in the
    # mimalloc-static archive alloc-override-zone.c.o exports no symbols, so the
    # linker drops the malloc zone hook and only the executable's malloc/new are
    # overridden while dylibs keep libmalloc, causing cross-allocator frees.
    if(APPLE)
        set(SMR_MIMALLOC_OVERRIDE_OPTIONS "MI_BUILD_OBJECT ON" "MI_BUILD_STATIC OFF")
    else()
        set(SMR_MIMALLOC_OVERRIDE_OPTIONS "MI_BUILD_OBJECT OFF" "MI_BUILD_STATIC ON")
    endif()
    CPMAddPackage(NAME mimalloc GITHUB_REPOSITORY microsoft/mimalloc VERSION 2.2.7
                  EXCLUDE_FROM_ALL YES SYSTEM YES
                  OPTIONS "MI_OVERRIDE ON" "MI_BUILD_SHARED OFF" ${SMR_MIMALLOC_OVERRIDE_OPTIONS} "MI_BUILD_TESTS OFF")
endif()

# ---- Layered Static Libraries (GCTA architecture: CLI -> Workflow -> Analysis -> Data -> Infra -> Linalg) ----
set(DCDFLIB_SRCS third_party/dcdflib/dcdflib.c third_party/dcdflib/ipmpar.c)
add_library(smr_dcdflib STATIC ${DCDFLIB_SRCS})
target_include_directories(smr_dcdflib PUBLIC "${CMAKE_SOURCE_DIR}/third_party/dcdflib")

smr_add_module(smr_infra SOURCES
    src/infra/comm_func.cpp
    src/infra/distributions.cpp
    src/infra/string_utils.cpp
    src/infra/mmap_read.cpp
    src/infra/perf_timer.cpp)
target_link_libraries(smr_infra PUBLIC smr_dcdflib spdlog::spdlog fmt::fmt)

smr_add_module(smr_plink SOURCES
    src/data/genotype/bed_file.cpp
    src/data/genotype/ld_matrix.cpp)
target_link_libraries(smr_plink PUBLIC smr_infra gcta::linalg)

smr_add_module(smr_data_summary SOURCES
    src/data/besd/format.cpp
    src/data/besd/reader.cpp
    src/data/summary/annotation.cpp
    src/data/summary/epi_esi_reader.cpp
    src/data/summary/gwas_reader.cpp
    src/data/summary/qc_filter.cpp)
target_link_libraries(smr_data_summary PUBLIC smr_plink smr_infra spdlog::spdlog fmt::fmt)

smr_add_module(smr_analysis_meta SOURCES
    src/analysis/meta_analysis.cpp)
target_link_libraries(smr_analysis_meta PUBLIC smr_infra gcta::linalg)

smr_add_module(smr_besd SOURCES
    src/data/besd/import.cpp
    src/data/besd/meta.cpp
    src/data/besd/query.cpp
    src/data/besd/transform.cpp
    src/data/besd/update.cpp)
target_link_libraries(smr_besd PUBLIC smr_analysis_meta smr_data_summary smr_plink smr_infra gcta::linalg ${SMR_ZLIB_TARGET})

smr_add_module(smr_analysis_smr SOURCES
    src/analysis/heidi/heidi_test.cpp
    src/analysis/heidi/ld_covariance.cpp
    src/analysis/smr/smr_analysis.cpp
    src/analysis/smr/smr_workspace.cpp)
target_link_libraries(smr_analysis_smr PUBLIC smr_data_summary smr_plink smr_infra gcta::linalg spdlog::spdlog fmt::fmt)

smr_add_module(smr_analysis_multi SOURCES
    src/analysis/multi_smr.cpp)
target_link_libraries(smr_analysis_multi PUBLIC smr_analysis_smr smr_data_summary smr_plink smr_infra gcta::linalg spdlog::spdlog)

smr_add_module(smr_workflows SOURCES
    src/workflows/e2e.cpp
    src/workflows/meta.cpp
    src/workflows/multi_smr.cpp
    src/workflows/plot.cpp
    src/workflows/smr.cpp)
target_link_libraries(smr_workflows PUBLIC smr_analysis_meta smr_analysis_multi smr_analysis_smr smr_besd smr_data_summary smr_plink smr_infra gcta::linalg)

smr_add_module(smr_cli SOURCES src/cli/option_parser.cpp)
target_link_libraries(smr_cli PUBLIC
    smr_workflows
    smr_besd
    smr_data_summary
    smr_plink
    smr_infra
    gcta::linalg
    gcta::math_abi
    OpenMP::OpenMP_CXX
    Eigen3::Eigen
    ${SMR_ZLIB_TARGET}
    spdlog::spdlog
    fmt::fmt)
target_link_libraries(smr_cli PRIVATE CLI11::CLI11)

add_executable(${PROJECT_NAME} src/main.cpp)
target_include_directories(${PROJECT_NAME} PRIVATE ${CMAKE_SOURCE_DIR}/src third_party/dcdflib)
if(SMR_STATIC_LINK)
    # Static GNU OpenMP and libgcc must define all of their symbols before later
    # archives (MKL, fmt, libstdc++) and the driver's trailing -lgomp and shared
    # libgcc entries are scanned, or the shared libgomp.so.1 and
    # libgcc_s.so.1 win inside the linker group. Whole-archiving them first with
    # --as-needed leaves no unresolved symbol for the shared copies to provide.
    get_filename_component(_smr_gomp_dir "${OpenMP_gomp_LIBRARY}" DIRECTORY)
    foreach(_smr_static_archive libgomp.a libgcc.a libgcc_eh.a)
        find_file(SMR_STATIC_${_smr_static_archive} NAMES "${_smr_static_archive}"
                  HINTS "${_smr_gomp_dir}" PATHS "${CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES}" NO_CACHE)
        if(NOT SMR_STATIC_${_smr_static_archive})
            message(FATAL_ERROR "SMR_STATIC_LINK requires ${_smr_static_archive} (install the GCC static runtime archives)")
        endif()
    endforeach()
    target_link_libraries(${PROJECT_NAME}
        "-Wl,--as-needed"
        "-Wl,--whole-archive"
        "${SMR_STATIC_libgomp.a}" "${SMR_STATIC_libgcc.a}" "${SMR_STATIC_libgcc_eh.a}"
        "-Wl,--no-whole-archive")
    target_link_options(${PROJECT_NAME} PRIVATE -static-libstdc++ -static-libgcc)
endif()
target_link_libraries(${PROJECT_NAME} smr_cli)

if(SMR_BLAS_BACKEND STREQUAL "openblas" AND smr_blas_ok)
    smr_target_enable_openblas(${PROJECT_NAME})
elseif(SMR_BLAS_BACKEND STREQUAL "mkl" AND smr_blas_ok)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        target_compile_options(${PROJECT_NAME} PRIVATE -fpermissive)
    endif()
endif()
if(BUILD_WITH_MIMALLOC)
    if(APPLE)
        target_link_libraries(${PROJECT_NAME} mimalloc-obj)  # global malloc override via single object file
    else()
        target_link_libraries(${PROJECT_NAME} mimalloc-static)  # global malloc override at link time
    endif()
endif()

# Keep compile_commands.json in the source root for clangd
if(EXISTS "${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json")
    execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json" "${CMAKE_CURRENT_SOURCE_DIR}/compile_commands.json")
endif()

# ---- Tests ----
include(CTest)
if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_subdirectory(tests)
    else()
        message(WARNING "Python 3 not found; SMR regression tests are disabled")
    endif()
endif()

# ---- Install ----
include(GNUInstallDirs)
install(TARGETS ${PROJECT_NAME} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# Required by AppImage packaging (scripts/hpc/package.sh, linuxdeploy)
install(FILES resources/smr.desktop DESTINATION share/applications)
install(FILES resources/smr.png DESTINATION share/icons/hicolor/256x256/apps)
install(FILES resources/smr.svg DESTINATION share/icons/hicolor/scalable/apps)

# ---- Summary ----
message(STATUS "smr ${PROJECT_VERSION} | ${CMAKE_BUILD_TYPE} | BLAS: ${SMR_BLAS_BACKEND} | linalg: ${SMR_GCTA_LINALG_DESCRIPTION} | mimalloc: ${BUILD_WITH_MIMALLOC} | arch: ${SMR_ARCH_FLAG}")
