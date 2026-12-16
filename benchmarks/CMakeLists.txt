# Benchmark executables for ADS VSO Implementation

set(PAPER_TYPE_A_PROFILE_PATH
    "${CMAKE_CURRENT_SOURCE_DIR}/params/paper_type_a_160_512.param")

# Helper function to create benchmarks
function(add_vso_benchmark benchmark_name benchmark_source)
    add_executable(${benchmark_name} ${benchmark_source})
    target_link_libraries(${benchmark_name} vso)
    target_compile_definitions(${benchmark_name} PRIVATE
        ADS_VSO_BENCHMARK_PROFILE_PATH=\"${PAPER_TYPE_A_PROFILE_PATH}\")
endfunction()

# AIC only: Authentication witness comparison
add_vso_benchmark(aic_comparison aic_comparison.cpp)

# ACC Intersection only: Accumulator-based intersection verification
add_vso_benchmark(acc_intersection_comparison acc_intersection_comparison.cpp)

# ACC Union only: Accumulator-based union verification
add_vso_benchmark(acc_union_comparison acc_union_comparison.cpp)

# Full Intersection: Complete protocol (AIC + ACC Intersection)
add_vso_benchmark(full_intersection_comparison full_intersection_comparison.cpp)

# Full Union: Complete protocol (AIC + ACC Union)
add_vso_benchmark(full_union_comparison full_union_comparison.cpp)

# VSI Verify Breakdown: randomized IntVerify component breakdown (T4)
add_vso_benchmark(vsi_verify_breakdown vsi_verify_breakdown.cpp)

# VSU Verify Breakdown: deterministic Y-direct union verifier (M3)
add_vso_benchmark(vsu_verify_breakdown vsu_verify_breakdown.cpp)

# G1-G3 pre-grid smoke gate
add_vso_benchmark(smoke_gate smoke_gate.cpp)

# Production proof-size export for the campaign CSV
add_vso_benchmark(proof_sizes_export proof_sizes_export.cpp)

message(STATUS "Configured benchmarks:")
message(STATUS "  - aic_comparison                (AIC only)")
message(STATUS "  - acc_intersection_comparison   (ACC Intersection only)")
message(STATUS "  - acc_union_comparison          (ACC Union only)")
message(STATUS "  - full_intersection_comparison  (Full Intersection: AIC + ACC)")
message(STATUS "  - full_union_comparison         (Full Union: AIC + ACC)")
message(STATUS "  - vsi_verify_breakdown          (VSI verifier component breakdown)")
message(STATUS "  - vsu_verify_breakdown          (VSU verifier component breakdown)")
message(STATUS "  - smoke_gate                    (G1-G3 pre-grid smoke gate)")
message(STATUS "  - proof_sizes_export            (production proof-size CSV export)")

# Placeholders - more benchmarks will be added later:
# - proof_size_analysis.cpp
# - memory_analysis.cpp
# - full_parameter_sweep.cpp
