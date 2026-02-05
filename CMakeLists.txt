cmake_minimum_required(VERSION 3.15)
project(ads_vso_implementation CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Build options
option(BUILD_TESTS "Build unit tests" ON)
option(BUILD_BENCHMARKS "Build benchmark executables" ON)

# Find dependencies
find_library(GMP_LIBRARY gmp REQUIRED)
find_library(GMPXX_LIBRARY gmpxx REQUIRED)
find_library(PBC_LIBRARY pbc REQUIRED)
find_package(OpenSSL REQUIRED)
find_package(OpenMP)

# Include directories
include_directories(${CMAKE_SOURCE_DIR}/include)
include_directories(/opt/homebrew/include)

# Link directories
link_directories(/opt/homebrew/lib)

# Source files - only include implemented files
set(VSO_SOURCES
    src/core/polynomial.cpp
    src/core/pairing.cpp
    src/core/accumulator.cpp
    # Week 1: Core layer - COMPLETE
    # Week 2: ADS layer
    src/ads/merkle_tree.cpp
    # Week 2: PTT protocols
    src/ptt/ptt_aic.cpp
    src/ptt/ptt_acc_intersection.cpp
    src/ptt/ptt_acc_union.cpp
    src/ptt/ptt_intersection.cpp
    src/ptt/ptt_union.cpp
    # src/ptt/ptt_keygen.cpp
    # src/ptt/ptt_setup.cpp
    # Week 3: VSO protocols (to be added)
    # src/vso/vso_types.cpp
    # src/vso/vso_keygen.cpp
    # src/vso/vso_setup.cpp
    src/vso/vso_aic.cpp
    src/vso/vso_acc_intersection.cpp
    src/vso/vso_intersection.cpp
    src/vso/vso_acc_union.cpp
    src/vso/vso_union.cpp
    # Week 4: Benchmarking (to be added)
    # src/benchmarks/operation_counters.cpp
    # src/benchmarks/benchmark_utils.cpp
    # src/benchmarks/memory_tracker.cpp
)

# Main library: libvso.a
add_library(vso STATIC ${VSO_SOURCES})

target_link_libraries(vso
    ${GMP_LIBRARY}
    ${GMPXX_LIBRARY}
    ${PBC_LIBRARY}
    OpenSSL::Crypto
)

if(OpenMP_CXX_FOUND)
    target_link_libraries(vso OpenMP::OpenMP_CXX)
endif()

# Tests
if(BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Benchmarks
if(BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

# Compiler warnings
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" OR CMAKE_CXX_COMPILER_ID MATCHES "GNU")
    target_compile_options(vso PRIVATE
        -Wall
        -Wextra
        -Wpedantic
        -Wno-unused-parameter
    )
endif()

# OpenMP Configuration for macOS (Apple Clang)
if(CMAKE_CXX_COMPILER_ID MATCHES "AppleClang")
    # Check if OpenMP was found by find_package
    if(NOT OpenMP_CXX_FOUND)
        message(STATUS "Standard FindOpenMP failed. Attempting manual detection for Homebrew libomp...")
        
        # Try to find it manually via Homebrew prefixes
        # Note: 'libomp' is the package name in Homebrew
        find_library(LIBOMP_LIBRARY 
            NAMES omp libomp
            PATHS 
                /opt/homebrew/opt/libomp/lib
                /opt/homebrew/lib
                /usr/local/opt/libomp/lib
                /usr/local/lib
        )
        
        find_path(LIBOMP_INCLUDE_DIR 
            NAMES omp.h
            PATHS 
                /opt/homebrew/opt/libomp/include
                /opt/homebrew/include
                /usr/local/opt/libomp/include
                /usr/local/include
        )
        
        if(LIBOMP_LIBRARY AND LIBOMP_INCLUDE_DIR)
            message(STATUS "Found OpenMP manually at: ${LIBOMP_INCLUDE_DIR}")
            message(STATUS "Linking OpenMP library: ${LIBOMP_LIBRARY}")
            
            # Set compiler flags
            target_compile_options(vso PRIVATE -Xpreprocessor -fopenmp)
            target_include_directories(vso PRIVATE ${LIBOMP_INCLUDE_DIR})
            target_link_libraries(vso ${LIBOMP_LIBRARY})
            
            # Global flags for tests/benchmarks
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Xpreprocessor -fopenmp -I${LIBOMP_INCLUDE_DIR}")
            set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -L/opt/homebrew/opt/libomp/lib -lomp")
            
            # Mock the variable so the summary print looks correct
            set(OpenMP_CXX_FOUND TRUE)
        else()
            message(WARNING "OpenMP not found even after manual search. Parallelization disabled.")
        endif()
    endif()
endif()

# Print configuration summary
message(STATUS "")
message(STATUS "═══════════════════════════════════════════════════════════")
message(STATUS "ADS-Based Verifiable Set Operations - Build Configuration")
message(STATUS "═══════════════════════════════════════════════════════════")
message(STATUS "Build type:        ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ Standard:      C++${CMAKE_CXX_STANDARD}")
message(STATUS "Compiler:          ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
message(STATUS "Build tests:       ${BUILD_TESTS}")
message(STATUS "Build benchmarks:  ${BUILD_BENCHMARKS}")
message(STATUS "OpenMP support:    ${OpenMP_CXX_FOUND}")
message(STATUS "═══════════════════════════════════════════════════════════")
message(STATUS "")
