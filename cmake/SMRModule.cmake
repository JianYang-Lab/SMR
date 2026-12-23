# Shared static-library module helper following GCTA's cmake/GCTAModule.cmake.
#
# Every project-owned SMR library target uses smr_add_module so include roots,
# the C++17 standard, the Eigen definitions, the math library and the target
# architecture flag of gcta::math_abi, and OpenMP stay uniform across every
# translation unit.

include_guard(GLOBAL)

function(smr_add_module target)
    cmake_parse_arguments(ARG "" "" "SOURCES" ${ARGN})
    add_library(${target} STATIC ${ARG_SOURCES})
    target_include_directories(${target} PUBLIC
        "${CMAKE_SOURCE_DIR}/src"
        "${CMAKE_SOURCE_DIR}/third_party/dcdflib")
    target_link_libraries(${target} PUBLIC
        Eigen3::Eigen
        gcta::math_abi
        OpenMP::OpenMP_CXX)
    if(SMR_BLAS_BACKEND STREQUAL "openblas" AND SMR_BLAS_ENABLED)
        smr_target_enable_openblas(${target})
    elseif(SMR_BLAS_BACKEND STREQUAL "mkl" AND SMR_BLAS_ENABLED)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
            target_compile_options(${target} PRIVATE -fpermissive)
        endif()
    endif()
endfunction()
