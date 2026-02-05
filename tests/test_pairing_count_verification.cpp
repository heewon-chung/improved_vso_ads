#include "ptt/ptt_acc_intersection.h"
#include "ptt/ptt_acc_union.h"
#include <iostream>
#include <cassert>
#include <vector>

using namespace ads_vso::core;
using namespace ads_vso::ptt;

#define ASSERT_EQ(a, b) assert((a) == (b))

void testIntersectionPairingCount() {
    std::cout << "=== PTT Intersection ACC Pairing Count Verification ===" << std::endl;
    std::cout << "Expected formula: 3m + 1" << std::endl;
    std::cout << std::endl;
    std::cout << "m\tActual\tExpected\tMatch?" << std::endl;
    std::cout << "---\t------\t--------\t------" << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test various values of m
    for (size_t m = 2; m <= 10; ++m) {
        // Create m sets with intersection {1, 2}
        std::vector<std::vector<int>> sets;
        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set = {1, 2};
            set.push_back(10 + i);  // Add unique element
            sets.push_back(set);
        }
        std::vector<int> intersection = {1, 2};

        PTT_ACC_IntersectionProof proof = PTT_ACC_Intersection::prove(params, sets, intersection);

        size_t actual_pairings = proof.pairingCount();
        size_t expected_pairings = 3 * m + 1;

        std::cout << m << "\t" << actual_pairings << "\t" << expected_pairings << "\t\t";
        if (actual_pairings == expected_pairings) {
            std::cout << "✓" << std::endl;
            ASSERT_EQ(actual_pairings, expected_pairings);
        } else {
            std::cout << "✗ MISMATCH!" << std::endl;
            assert(false);
        }
    }
    std::cout << std::endl;
}

void testUnionPairingCount() {
    std::cout << "=== PTT Union ACC Pairing Count Verification ===" << std::endl;
    std::cout << "Expected formula: N + 3m + 2" << std::endl;
    std::cout << std::endl;
    std::cout << "m\tN\tActual\tExpected\tMatch?" << std::endl;
    std::cout << "---\t---\t------\t--------\t------" << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test various combinations of m and N
    std::vector<std::pair<size_t, size_t>> test_cases = {
        {2, 3},   // m=2, N=3
        {2, 5},   // m=2, N=5
        {3, 4},   // m=3, N=4
        {3, 6},   // m=3, N=6
        {4, 5},   // m=4, N=5
        {4, 8},   // m=4, N=8
        {5, 7},   // m=5, N=7
        {5, 10},  // m=5, N=10
        {6, 8},   // m=6, N=8
        {6, 12},  // m=6, N=12
        {8, 11},  // m=8, N=11
        {8, 15},  // m=8, N=15
        {10, 13}, // m=10, N=13
        {10, 18}  // m=10, N=18
    };

    for (auto [m, N] : test_cases) {
        // Create m sets with union of size N
        std::vector<std::vector<int>> sets;
        std::vector<int> union_set;

        // Create union elements
        for (size_t i = 0; i < N; ++i) {
            union_set.push_back(i + 1);
        }

        // Distribute union elements across m sets
        // Each set gets approximately N/m elements, with some overlap
        size_t elements_per_set = std::max<size_t>(2, N / m + 1);
        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set;
            // Start from different offsets to ensure coverage
            size_t start = (i * N) / m;
            for (size_t j = 0; j < elements_per_set && set.size() < N; ++j) {
                size_t idx = (start + j) % N;
                set.push_back(union_set[idx]);
            }
            sets.push_back(set);
        }

        PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

        size_t actual_pairings = proof.pairingCount();
        size_t expected_pairings = N + 3 * m + 2;

        std::cout << m << "\t" << N << "\t" << actual_pairings << "\t" << expected_pairings << "\t\t";
        if (actual_pairings == expected_pairings) {
            std::cout << "✓" << std::endl;
            ASSERT_EQ(actual_pairings, expected_pairings);
        } else {
            std::cout << "✗ MISMATCH!" << std::endl;
            assert(false);
        }
    }
    std::cout << std::endl;
}

void testScalingBehavior() {
    std::cout << "=== Pairing Count Scaling Analysis ===" << std::endl;
    std::cout << std::endl;

    std::cout << "Intersection (3m+1):" << std::endl;
    std::cout << "m\tPairings\tGrowth" << std::endl;
    std::cout << "---\t--------\t------" << std::endl;

    size_t prev = 0;
    for (size_t m = 2; m <= 10; m += 2) {
        size_t pairings = 3 * m + 1;
        std::cout << m << "\t" << pairings << "\t\t";
        if (prev > 0) {
            std::cout << "+" << (pairings - prev);
        } else {
            std::cout << "-";
        }
        std::cout << std::endl;
        prev = pairings;
    }
    std::cout << std::endl;

    std::cout << "Union (N+3m+2) with varying N/m ratio:" << std::endl;
    std::cout << "m\tN\tN/m\tPairings\tN term\t3m+2 term" << std::endl;
    std::cout << "---\t---\t----\t--------\t------\t---------" << std::endl;

    std::vector<std::tuple<size_t, size_t>> union_cases = {
        {2, 4},   // N/m = 2
        {2, 6},   // N/m = 3
        {4, 8},   // N/m = 2
        {4, 12},  // N/m = 3
        {4, 16},  // N/m = 4
        {6, 12},  // N/m = 2
        {6, 18},  // N/m = 3
        {6, 24},  // N/m = 4
        {8, 16},  // N/m = 2
        {8, 24},  // N/m = 3
        {8, 32}   // N/m = 4
    };

    for (auto [m, N] : union_cases) {
        size_t pairings = N + 3 * m + 2;
        float ratio = (float)N / (float)m;
        std::cout << m << "\t" << N << "\t" << ratio << "\t" << pairings;
        std::cout << "\t\t" << N << "\t" << 3*m+2 << std::endl;
    }
    std::cout << std::endl;

    std::cout << "Key Observations:" << std::endl;
    std::cout << "  - Intersection: Linear in m with slope 3" << std::endl;
    std::cout << "  - Union: Linear in both N and m (with +2 constant)" << std::endl;
    std::cout << "  - When N/m is small: 3m+2 term dominates" << std::endl;
    std::cout << "  - When N/m is large: N term dominates" << std::endl;
    std::cout << std::endl;
}

int main() {
    testIntersectionPairingCount();
    testUnionPairingCount();
    testScalingBehavior();

    std::cout << "=== All Pairing Count Verifications Passed ===" << std::endl;
    return 0;
}
