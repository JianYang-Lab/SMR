# Shared static-library module helper following GCTA's cmake/GCTAModule.cmake.
#
# Every project-owned SMR library target uses smr_add_module so include roots,
# C++17 standard, Eigen/gcta::math_abi ABI consistency, OpenMP, and arch flags
# stay uniform across every translation unit.

include_guard(GLOBAL)

add_library(smr_arch_options INTERFACE)
include(CheckCXXCompilerFlag)
set(SMR_ARCH_FLAG "none")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
    check_cxx_compiler_flag("-march=x86-64-v3" SMR_HAS_MARCH_X86_64_V3)
    if(SMR_HAS_MARCH_X86_64_V3)
        target_compile_options(smr_arch_options INTERFACE -march=x86-64-v3)
        set(SMR_ARCH_FLAG "-march=x86-64-v3")
    endif()
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64|ARM64")
    check_cxx_compiler_flag("-march=armv8.5-a" SMR_HAS_MARCH_ARMV85A)
    if(SMR_HAS_MARCH_ARMV85A)
        target_compile_options(smr_arch_options INTERFACE -march=armv8.5-a)
        set(SMR_ARCH_FLAG "-march=armv8.5-a")
    endif()
endif()

function(smr_add_module target)
    cmake_parse_arguments(ARG "" "" "SOURCES" ${ARGN})
    add_library(${target} STATIC ${ARG_SOURCES})
    target_include_directories(${target} PUBLIC
        "${CMAKE_SOURCE_DIR}/src"
        "${CMAKE_SOURCE_DIR}/third_party/dcdflib")
    target_link_libraries(${target} PUBLIC
        Eigen3::Eigen
        gcta::math_abi
        OpenMP::OpenMP_CXX
        smr_arch_options)
    if(SMR_BLAS_BACKEND STREQUAL "openblas" AND SMR_BLAS_ENABLED)
        smr_target_enable_openblas(${target})
    elseif(SMR_BLAS_BACKEND STREQUAL "mkl" AND SMR_BLAS_ENABLED)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
            target_compile_options(${target} PRIVATE -fpermissive)
        endif()
    endif()
endfunction()
