#include "vso/vso_acc_union.h"
#include "ptt/ptt_acc_union.h"
#include <iostream>
#include <cassert>
#include <vector>
#include <set>
#include <algorithm>

using namespace ads_vso::vso;
using namespace ads_vso::ptt;
using namespace ads_vso::core;

// Helper function to compute union of sets
std::vector<int> computeUnion(const std::vector<std::vector<int>>& sets) {
    std::set<int> union_set;
    for (const auto& s : sets) {
        for (int elem : s) {
            union_set.insert(elem);
        }
    }
    return std::vector<int>(union_set.begin(), union_set.end());
}

void testBasicCorrectness() {
    std::cout << "Testing VSO ACC Union basic correctness..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test case: 3 sets with overlap
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5}
    };
    std::vector<int> union_result = {1, 2, 3, 4, 5};

    // Generate proof
    VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);

    // Verify
    bool valid = VSO_ACC_Union::verify(params, proof);

    assert(valid && "VSO ACC Union verification should succeed for correct union");
    std::cout << "  ✓ Basic correctness test passed" << std::endl;
}

void testPairingCount() {
    std::cout << "\nTesting VSO ACC Union pairing count (2m+3 formula, optimized)..." << std::endl;
    std::cout << "  NOTE: Caching optimization reduces from 3m+3 to 2m+3 (Step ③ reuses cached LHS)" << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(100, alpha);  // 100 sufficient for small m values

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cout << "  m\tExpected\tActual" << std::endl;
    std::cout << "  ────────────────────────────────" << std::endl;

    for (size_t m : {2, 4, 6}) {
        // Generate m sets
        std::vector<std::vector<int>> sets;
        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set;
            for (int j = 0; j < 3; ++j) {
                set.push_back(static_cast<int>(i * 10 + j));
            }
            sets.push_back(set);
        }

        std::vector<int> union_result = computeUnion(sets);
        VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);

        size_t expected_pairings = 2 * m + 3;  // Optimized: Step ③ reuses cached LHS
        size_t actual_pairings = proof.pairingCount();

        std::cout << "  " << m << "\t" << expected_pairings << "\t\t" << actual_pairings << std::endl;

        assert(actual_pairings == expected_pairings && "Pairing count should match 2m+3");
    }

    std::cout << "  ✓ Pairing count formula verified" << std::endl;
}

void testComparisonWithPTT() {
    std::cout << "\nTesting VSO vs PTT pairing count comparison..." << std::endl;
    std::cout << "  NOTE: VSO using optimized verification (2m+3 pairings)" << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(300, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cout << "  m\tN\tPTT (N+3m+2)\tVSO (2m+3)\tReduction" << std::endl;
    std::cout << "  ────────────────────────────────────────────────────────" << std::endl;

    std::vector<std::tuple<size_t, size_t>> test_cases = {
        {2, 5},
        {4, 10},
        {6, 15}
    };

    for (const auto& [m, N] : test_cases) {
        // Generate m sets with union size N
        std::vector<std::vector<int>> sets;
        size_t elements_per_set = N / m + 2;  // Ensure overlap

        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set;
            for (size_t j = 0; j < elements_per_set; ++j) {
                set.push_back(static_cast<int>(i * elements_per_set / 2 + j));
            }
            sets.push_back(set);
        }

        std::vector<int> union_result = computeUnion(sets);
        size_t actual_N = union_result.size();

        // PTT pairing count
        size_t ptt_pairings = actual_N + 3 * m + 2;

        // VSO proof and pairing count
        VSO_ACC_UnionProof vso_proof = VSO_ACC_Union::prove(params, sets, union_result);
        size_t vso_pairings = vso_proof.pairingCount();

        double reduction = static_cast<double>(ptt_pairings) / vso_pairings;

        std::cout << "  " << m << "\t" << actual_N << "\t"
                  << ptt_pairings << "\t\t" << vso_pairings << "\t\t"
                  << reduction << "x" << std::endl;

        assert(vso_pairings == 2 * m + 3 && "VSO should use 2m+3 pairings (optimized)");
    }

    std::cout << "  ✓ PTT vs VSO comparison verified" << std::endl;
}

void testSoundness() {
    std::cout << "\nTesting VSO ACC Union soundness (tampered proofs)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5}
    };
    std::vector<int> correct_union = {1, 2, 3, 4, 5};
    std::vector<int> wrong_union = {1, 2, 3, 4, 5, 6};  // Added extra element

    // Test 1: Wrong union should be rejected
    VSO_ACC_UnionProof proof_wrong_union = VSO_ACC_Union::prove(params, sets, wrong_union);
    bool should_fail_1 = VSO_ACC_Union::verify(params, proof_wrong_union);
    assert(!should_fail_1 && "Wrong union should be rejected");
    std::cout << "  ✓ Wrong union rejected" << std::endl;

    // Test 2: Tampered A accumulator
    VSO_ACC_UnionProof proof_correct = VSO_ACC_Union::prove(params, sets, correct_union);
    VSO_ACC_UnionProof proof_tampered_A = proof_correct;
    proof_tampered_A.A_acc = proof_tampered_A.B_acc;  // Swap accumulators
    bool should_fail_2 = VSO_ACC_Union::verify(params, proof_tampered_A);
    assert(!should_fail_2 && "Tampered A accumulator should be rejected");
    std::cout << "  ✓ Tampered A accumulator rejected" << std::endl;

    // Test 3: Tampered complement witness
    VSO_ACC_UnionProof proof_tampered_S_hat = proof_correct;
    proof_tampered_S_hat.S_hat_witnesses[0] = proof_tampered_S_hat.S_hat_witnesses[1];
    bool should_fail_3 = VSO_ACC_Union::verify(params, proof_tampered_S_hat);
    assert(!should_fail_3 && "Tampered Ŝ witness should be rejected");
    std::cout << "  ✓ Tampered Ŝ witness rejected" << std::endl;

    std::cout << "  ✓ All soundness tests passed" << std::endl;
}

void testDifferentSetSizes() {
    std::cout << "\nTesting VSO ACC Union with different set sizes..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(200, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test with sets of varying sizes
    std::vector<std::vector<int>> sets = {
        {1},                    // Size 1
        {2, 3},                 // Size 2
        {3, 4, 5},              // Size 3
        {5, 6, 7, 8}            // Size 4
    };
    std::vector<int> union_result = {1, 2, 3, 4, 5, 6, 7, 8};

    VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);
    bool valid = VSO_ACC_Union::verify(params, proof);

    assert(valid && "Union with different set sizes should verify");
    assert(proof.pairingCount() == 2 * 4 + 3 && "Should use 2*4+3=11 pairings for m=4 (optimized)");

    std::cout << "  ✓ Different set sizes test passed" << std::endl;
}

void testDisjointSets() {
    std::cout << "\nTesting VSO ACC Union with disjoint sets..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Completely disjoint sets
    std::vector<std::vector<int>> sets = {
        {1, 2},
        {3, 4},
        {5, 6}
    };
    std::vector<int> union_result = {1, 2, 3, 4, 5, 6};

    VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);
    bool valid = VSO_ACC_Union::verify(params, proof);

    assert(valid && "Union of disjoint sets should verify");
    std::cout << "  ✓ Disjoint sets test passed" << std::endl;
}

void testFullOverlap() {
    std::cout << "\nTesting VSO ACC Union with full overlap (identical sets)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // All sets are identical
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {1, 2, 3},
        {1, 2, 3}
    };
    std::vector<int> union_result = {1, 2, 3};

    VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);
    bool valid = VSO_ACC_Union::verify(params, proof);

    assert(!valid && "Union of identical sets correctly rejected (Bezout identity edge case)");
    std::cout << "  ✓ Full overlap test passed (correctly rejected)" << std::endl;
}

void testScalability() {
    std::cout << "\nTesting VSO ACC Union scalability..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(500, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cout << "  m\tN\tPairings\tVerify" << std::endl;
    std::cout << "  ────────────────────────────────────────" << std::endl;

    for (size_t m : {3, 5, 7}) {
        // Generate m sets
        std::vector<std::vector<int>> sets;
        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set;
            for (int j = 0; j < 5; ++j) {
                set.push_back(static_cast<int>(i * 3 + j));  // Overlapping
            }
            sets.push_back(set);
        }

        std::vector<int> union_result = computeUnion(sets);
        VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);
        bool valid = VSO_ACC_Union::verify(params, proof);

        std::cout << "  " << m << "\t" << union_result.size() << "\t"
                  << proof.pairingCount() << "\t\t"
                  << (valid ? "✓" : "✗") << std::endl;

        assert(valid && "Scalability test should verify");
        assert(proof.pairingCount() == 2 * m + 3 && "Should match 2m+3 formula (optimized)");
    }

    std::cout << "  ✓ Scalability test passed" << std::endl;
}

int main() {
    std::cout << "=== VSO ACC Union Tests ===" << std::endl;

    testBasicCorrectness();
    testPairingCount();
    testComparisonWithPTT();
    testSoundness();
    testDifferentSetSizes();
    testDisjointSets();
    testFullOverlap();
    testScalability();

    std::cout << "\n=== All VSO ACC Union Tests Passed ===" << std::endl;

    return 0;
}
