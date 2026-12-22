add_test(
    NAME regression.synthetic
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/run_regression.py
            --smr $<TARGET_FILE:smr>
            --work-dir ${CMAKE_CURRENT_BINARY_DIR}/output/regression.synthetic
)
set_tests_properties(regression.synthetic PROPERTIES RUN_SERIAL TRUE)
