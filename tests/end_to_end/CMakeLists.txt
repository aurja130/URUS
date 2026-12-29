# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

find_package(GTest 1.17 REQUIRED CONFIG)
find_program(NTS_PYTHON_EXECUTABLE python3 REQUIRED)
find_program(NTS_SHA256SUM sha256sum REQUIRED)

add_executable(nts_end_to_end_tests
    ${PROJECT_SOURCE_DIR}/tests/unit/main.cpp
    ${PROJECT_SOURCE_DIR}/tests/unit/io/library_fixture.cpp
    present_library_test.cpp
    beavrs_test.cpp
    urus_test.cpp
    second_core_test.cpp
)
target_include_directories(nts_end_to_end_tests PRIVATE "${PROJECT_SOURCE_DIR}/tests/unit/io")
target_compile_definitions(nts_end_to_end_tests PRIVATE
    NTS_PRESENT_LIBRARY="${PROJECT_SOURCE_DIR}/external/BEAVRS_minimal/beavrs_kinetics_library.hdf5"
    NTS_URUS_EXECUTABLE="$<TARGET_FILE:urus>"
    NTS_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
    NTS_PYTHON_EXECUTABLE="${NTS_PYTHON_EXECUTABLE}"
    NTS_SHA256SUM="${NTS_SHA256SUM}"
    NTS_SECOND_CORE_LIBRARY="${PROJECT_SOURCE_DIR}/external/BEAVRS_minimal/second_core_library.hdf5"
    NTS_TEST_THREADS=${NTS_TEST_THREADS})
target_link_libraries(nts_end_to_end_tests
    PRIVATE nts_core GTest::gtest nts_warnings hdf5::hdf5_cpp hdf5::hdf5)
add_dependencies(nts_end_to_end_tests urus)

# The development library read as format version 2. The executable is always built, so that
# every preset compiles and clang-tidy checks it; its tests run only when
# -DNTS_DEVELOPMENT_LIBRARY=/path/to/development_library.hdf5 names the library's file.
set(NTS_DEVELOPMENT_LIBRARY "" CACHE FILEPATH "Development nodal library (format version 2)")
add_executable(nts_development_library_tests
    ${PROJECT_SOURCE_DIR}/tests/unit/main.cpp
    development_library_test.cpp
)
target_compile_definitions(nts_development_library_tests PRIVATE
    NTS_DEVELOPMENT_LIBRARY="${NTS_DEVELOPMENT_LIBRARY}")
target_link_libraries(nts_development_library_tests
    PRIVATE nts_core GTest::gtest nts_warnings)
if(NTS_DEVELOPMENT_LIBRARY)
    nts_discover_tests(nts_development_library_tests)
endif()

# The thread-count sweeps; every other urus run uses NTS_TEST_THREADS threads, or urus's
# default on a problem of at most two work blocks.
# Physics tests (plan §9, 2026-12-07): the full-core solves of BEAVRS and the second core. The
# rest are code tests.
nts_discover_tests(nts_end_to_end_tests
    PHYSICS ${NTS_TEST_THREADS}
            "BeavrsEndToEnd.*:SecondCoreEndToEnd.ConvergesAtProductionTolerances:SecondCoreEndToEnd.EigenvalueFallsAsAbsorberIsInsertedAndCuspingNoteFollowsPartlyRodded:SecondCoreEndToEnd.CriticalBoronSearchFindsTheBoronOfTheSecondCore:SecondCoreEndToEnd.CriticalBoronSearchAtVerificationTolerances:SecondCoreEndToEnd.EquilibriumXenonAgreesWithTheInputDensitiesItProduces"
    THREADS ${NTS_THREAD_SWEEP_THREADS} "*ThreadCount*"
            ${NTS_TEST_THREADS} "UrusEndToEnd.*:SecondCoreEndToEnd.*")
