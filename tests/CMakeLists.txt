# Test configuration for ADS VSO Implementation

find_package(GTest QUIET)

if(NOT GTest_FOUND)
    message(STATUS "GoogleTest not found. Tests will be built without GTest framework.")
    set(USE_GTEST OFF)
else()
    message(STATUS "GoogleTest found. Building tests with GTest framework.")
    set(USE_GTEST ON)
    include_directories(${GTEST_INCLUDE_DIRS})
endif()

# Helper function to create tests
function(add_vso_test test_name test_source)
    add_executable(${test_name} ${test_source})
    target_link_libraries(${test_name} vso)

    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${test_name} PRIVATE -UNDEBUG)
    endif()

    if(USE_GTEST)
        target_link_libraries(${test_name} GTest::GTest GTest::Main)
    endif()

    add_test(NAME ${test_name} COMMAND ${test_name})
endfunction()

# Core layer tests
add_vso_test(test_polynomial test_polynomial.cpp)
add_vso_test(test_pairing test_pairing.cpp)
add_vso_test(test_accumulator test_accumulator.cpp)
add_vso_test(test_benchmark_profile test_benchmark_profile.cpp)
target_include_directories(test_benchmark_profile PRIVATE
    "${CMAKE_SOURCE_DIR}/benchmarks")
target_compile_definitions(test_benchmark_profile PRIVATE
    ADS_VSO_BENCHMARK_PROFILE_PATH=\"${CMAKE_SOURCE_DIR}/benchmarks/params/paper_type_a_160_512.param\")

# ADS layer tests
add_vso_test(test_merkle_tree test_merkle_tree.cpp)

# PTT protocol tests
add_vso_test(test_ptt_aic test_ptt_aic.cpp)
add_vso_test(test_ptt_acc_intersection test_ptt_acc_intersection.cpp)
add_vso_test(test_ptt_acc_union test_ptt_acc_union.cpp)
add_vso_test(test_pairing_count_verification test_pairing_count_verification.cpp)
add_vso_test(test_ptt_union test_ptt_union.cpp)

# VSO protocol tests
add_vso_test(test_vso_aic test_vso_aic.cpp)
add_vso_test(test_vso_acc_intersection test_vso_acc_intersection.cpp)
add_vso_test(test_vso_acc_union test_vso_acc_union.cpp)
add_vso_test(test_vso_verify_timing test_vso_verify_timing.cpp)
add_vso_test(test_vso_randomized_intverify test_vso_randomized_intverify.cpp)
add_vso_test(test_vso_intverify_fold test_vso_intverify_fold.cpp)
target_include_directories(test_vso_intverify_fold PRIVATE "${CMAKE_SOURCE_DIR}/src")

# Full protocol tests (AIC + ACC combined)
add_vso_test(test_full_intersection test_full_intersection.cpp)
add_vso_test(test_vso_union test_vso_union.cpp)

message(STATUS "Configured all 18 tests")
