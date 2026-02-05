# Benchmark executables for ADS VSO Implementation

# Helper function to create benchmarks
function(add_vso_benchmark benchmark_name benchmark_source)
    add_executable(${benchmark_name} ${benchmark_source})
    target_link_libraries(${benchmark_name} vso)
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

message(STATUS "Configured benchmarks:")
message(STATUS "  - aic_comparison                (AIC only)")
message(STATUS "  - acc_intersection_comparison   (ACC Intersection only)")
message(STATUS "  - acc_union_comparison          (ACC Union only)")
message(STATUS "  - full_intersection_comparison  (Full Intersection: AIC + ACC)")
message(STATUS "  - full_union_comparison         (Full Union: AIC + ACC)")

# Placeholders - more benchmarks will be added later:
# - proof_size_analysis.cpp
# - memory_analysis.cpp
# - full_parameter_sweep.cpp
