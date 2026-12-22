add_test(
    NAME regression.synthetic
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.synthetic
)
set_tests_properties(regression.synthetic PROPERTIES RUN_SERIAL TRUE)

foreach(sample_count IN ITEMS 63 65)
    add_test(
        NAME regression.synthetic_n${sample_count}
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_regression.py
                --smr $<TARGET_FILE:smr>
                --individuals ${sample_count}
                --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.synthetic_n${sample_count}
    )
    set_tests_properties(regression.synthetic_n${sample_count} PROPERTIES RUN_SERIAL TRUE)
endforeach()

add_test(
    NAME regression.mmap_dense
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_mmap_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.mmap_dense
)
set_tests_properties(regression.mmap_dense PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.analysis_workflows
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_analysis_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.analysis_workflows
)
set_tests_properties(regression.analysis_workflows PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.cli_contract
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_cli_contract_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.cli_contract
)
set_tests_properties(regression.cli_contract PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.formats
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_format_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.formats
)
set_tests_properties(regression.formats PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.data_management
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_data_management_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.data_management
)
set_tests_properties(regression.data_management PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.filters
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_filter_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.filters
)
set_tests_properties(regression.filters PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.e2e
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_e2e_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.e2e
)
set_tests_properties(regression.e2e PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.remaining
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_remaining_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.remaining
)
set_tests_properties(regression.remaining PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.combine
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_combine_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.combine
)
set_tests_properties(regression.combine PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.mcp
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_mcp_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.mcp
)
set_tests_properties(regression.mcp PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.multi_backend
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_multi_backend_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.multi_backend
)
set_tests_properties(regression.multi_backend PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.multi_v2
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_multi_v2_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.multi_v2
)
set_tests_properties(regression.multi_v2 PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.readers
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_reader_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.readers
)
set_tests_properties(regression.readers PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.imports
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_import_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.imports
)
set_tests_properties(regression.imports PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.bfile_options
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_bfile_option_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.bfile_options
)
set_tests_properties(regression.bfile_options PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.qfile_output
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_qfile_output_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.qfile_output
)
set_tests_properties(regression.qfile_output PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.optional_workflows
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_optional_workflow_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.optional_workflows
)
set_tests_properties(regression.optional_workflows PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.besd_ops
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_besd_ops_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.besd_ops
)
set_tests_properties(regression.besd_ops PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.import_transform_edge
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_import_transform_edge_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.import_transform_edge
)
set_tests_properties(regression.import_transform_edge PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.bld_e2e_multi
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_bld_e2e_multi_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.bld_e2e_multi
)
set_tests_properties(regression.bld_e2e_multi PROPERTIES RUN_SERIAL TRUE)

add_test(
    NAME regression.plot_edge
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_plot_edge_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.plot_edge
)
set_tests_properties(regression.plot_edge PROPERTIES RUN_SERIAL TRUE)

add_executable(
    ld_layout_test
    ld_layout_test.cpp
    ${CMAKE_SOURCE_DIR}/src/bfile.cpp
    ${CMAKE_SOURCE_DIR}/src/CommFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/StrFunc.cpp
)
target_include_directories(ld_layout_test PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(ld_layout_test PRIVATE Eigen3::Eigen fmt::fmt OpenMP::OpenMP_CXX)
add_test(NAME unit.ld_layout COMMAND ld_layout_test)

add_executable(
    smr_numeric_test
    smr_numeric_test.cpp
    ${CMAKE_SOURCE_DIR}/src/SMR_data.cpp
    ${CMAKE_SOURCE_DIR}/src/bfile.cpp
    ${CMAKE_SOURCE_DIR}/src/CommFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/StrFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/StatFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/mmap_read.cpp
    ${CMAKE_SOURCE_DIR}/src/perf_timer.cpp
    ${CMAKE_SOURCE_DIR}/src/analysis/multi_smr.cpp
    ${CMAKE_SOURCE_DIR}/third_party/dcdflib/dcdflib.c
    ${CMAKE_SOURCE_DIR}/third_party/dcdflib/ipmpar.c
)
target_include_directories(smr_numeric_test PRIVATE ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/third_party/dcdflib)
target_link_libraries(smr_numeric_test PRIVATE Eigen3::Eigen fmt::fmt spdlog::spdlog OpenMP::OpenMP_CXX)
add_test(NAME unit.smr_numeric COMMAND smr_numeric_test)

add_executable(
    utility_test
    utility_test.cpp
    ${CMAKE_SOURCE_DIR}/src/CommFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/StatFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/StrFunc.cpp
    ${CMAKE_SOURCE_DIR}/src/mmap_read.cpp
    ${CMAKE_SOURCE_DIR}/src/perf_timer.cpp
    ${CMAKE_SOURCE_DIR}/third_party/dcdflib/dcdflib.c
    ${CMAKE_SOURCE_DIR}/third_party/dcdflib/ipmpar.c
)
target_include_directories(utility_test PRIVATE ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/third_party/dcdflib)
target_link_libraries(utility_test PRIVATE Eigen3::Eigen fmt::fmt spdlog::spdlog OpenMP::OpenMP_CXX)
add_test(NAME unit.utilities COMMAND utility_test)

add_test(
    NAME cli.capability_ledger.audit
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/audit_cli_ledger.py
)
