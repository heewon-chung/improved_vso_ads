#include "vso/vso_acc_intersection.h"
#include "ptt/ptt_acc_intersection.h"
#include <iostream>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;

#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_FALSE(x) assert(!(x))
#define ASSERT_THROW(expr, exception_type) \
    do { \
        bool caught = false; \
        try { expr; } \
        catch (const exception_type&) { caught = true; } \
        assert(caught); \
    } while(0)

// Test basic correctness
TEST_CASE(testBasicCorrectness) {
    std::cout << "Testing VSO ACC Intersection - basic correctness..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Three sets with intersection {1, 2}
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {1, 2, 4},
        {1, 2, 5}
    };
    std::vector<int> intersection = {1, 2};

    // Prove
    VSO_ACC_IntersectionProof proof = VSO_ACC_Intersection::prove(params, sets, intersection);

    // Verify proof structure
    ASSERT_EQ(proof.m, 3);
    ASSERT_EQ(proof.S_dot_witnesses.size(), 3);
    ASSERT_EQ(proof.acc_values.size(), 3);
    ASSERT_EQ(proof.intersection.size(), 2);

     // Verify correctness
     ASSERT_TRUE(VSO_ACC_Intersection::verify(params, proof));

    std::cout << "  ✓ Basic correctness test passed" << std::endl;
}

// Test pairing count (should be 2)
TEST_CASE(testPairingCount) {
    std::cout << "Testing VSO ACC Intersection - pairing count..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test with different number of sets
    for (size_t m = 2; m <= 10; ++m) {
        std::vector<std::vector<int>> sets;
        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set = {1, 2};
            set.push_back(10 + i);  // Add unique element
            sets.push_back(set);
        }
        std::vector<int> intersection = {1, 2};

        VSO_ACC_IntersectionProof proof = VSO_ACC_Intersection::prove(params, sets, intersection);

        // VSO should ALWAYS use 2 pairings regardless of m
        ASSERT_EQ(proof.pairingCount(), 2);
    }

    std::cout << "  VSO Intersection ACC pairing count:" << std::endl;
    std::cout << "    ALWAYS 2 pairings (independent of m)" << std::endl;
    std::cout << "    Formula: 2 (constant)" << std::endl;
    std::cout << "  ✓ Pairing count test passed" << std::endl;
}

// Test comparison with PTT
TEST_CASE(testComparisonWithPTT) {
    std::cout << "Testing VSO ACC Intersection - comparison with PTT..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cout << "\n  m\tPTT\tVSO\tImprovement" << std::endl;
    std::cout << "  ─────────────────────────────────" << std::endl;

    for (size_t m = 2; m <= 10; m += 2) {
        std::vector<std::vector<int>> sets;
        for (size_t i = 0; i < m; ++i) {
            std::vector<int> set = {1, 2};
            set.push_back(10 + i);
            sets.push_back(set);
        }
        std::vector<int> intersection = {1, 2};

        // Generate both proofs
        PTT_ACC_IntersectionProof ptt_proof = PTT_ACC_Intersection::prove(params, sets, intersection);
        VSO_ACC_IntersectionProof vso_proof = VSO_ACC_Intersection::prove(params, sets, intersection);

         // Verify both
         ASSERT_TRUE(PTT_ACC_Intersection::verify(params, ptt_proof));
         ASSERT_TRUE(VSO_ACC_Intersection::verify(params, vso_proof));

        size_t ptt_pairings = ptt_proof.pairingCount();
        size_t vso_pairings = vso_proof.pairingCount();

        float improvement = (float)ptt_pairings / (float)vso_pairings;

        std::cout << "  " << m << "\t" << ptt_pairings << "\t" << vso_pairings << "\t"
                  << improvement << "x" << std::endl;

        // VSO should always be better
        ASSERT_TRUE(vso_pairings < ptt_pairings);
    }

    std::cout << "\n  ✓ Comparison test passed" << std::endl;
}

// Test wrong intersection (too large)
TEST_CASE(testWrongIntersectionTooLarge) {
    std::cout << "Testing VSO ACC Intersection - wrong intersection (too large)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Actual intersection is {1, 2}, but claim {1, 2, 3}
    std::vector<std::vector<int>> sets = {
        {1, 2, 4},
        {1, 2, 5}
    };
    std::vector<int> claimed_intersection = {1, 2, 3};  // 3 is not in both sets

    // Should fail - 3 is not in all sets
    ASSERT_THROW(
        VSO_ACC_Intersection::prove(params, sets, claimed_intersection),
        std::runtime_error
    );

    std::cout << "  ✓ Wrong intersection (too large) test passed" << std::endl;
}

// Test wrong intersection (too small)
TEST_CASE(testWrongIntersectionTooSmall) {
    std::cout << "Testing VSO ACC Intersection - wrong intersection (too small)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Actual intersection is {1, 2}, but claim {1}
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {1, 2, 4}
    };
    std::vector<int> claimed_intersection = {1};  // Missing 2

    // Should fail - not maximal (gcd ≠ 1)
    ASSERT_THROW(
        VSO_ACC_Intersection::prove(params, sets, claimed_intersection),
        std::runtime_error
    );

    std::cout << "  ✓ Wrong intersection (too small) test passed" << std::endl;
}

// Test tampered proof
TEST_CASE(testTamperedProof) {
    std::cout << "Testing VSO ACC Intersection - tampered proof..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Valid proof
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {1, 2, 4}
    };
    std::vector<int> intersection = {1, 2};

    VSO_ACC_IntersectionProof proof = VSO_ACC_Intersection::prove(params, sets, intersection);

    // Tamper with witness
    GroupElement g = pairing_params.getG1Generator();
    mpz_class random_exp("999999");
    proof.S_dot_witnesses[0] = g.pow(random_exp);

     // Verification should fail
     ASSERT_FALSE(VSO_ACC_Intersection::verify(params, proof));

    std::cout << "  ✓ Tampered proof test passed" << std::endl;
}

// Test scalability
TEST_CASE(testScalability) {
    std::cout << "Testing VSO ACC Intersection - scalability..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test with large number of sets
    size_t m = 20;
    std::vector<std::vector<int>> sets;
    for (size_t i = 0; i < m; ++i) {
        std::vector<int> set = {1, 2, 3};  // Common intersection
        set.push_back(10 + i);  // Unique element
        sets.push_back(set);
    }
    std::vector<int> intersection = {1, 2, 3};

    // Prove
    VSO_ACC_IntersectionProof proof = VSO_ACC_Intersection::prove(params, sets, intersection);

     // Verify
     ASSERT_TRUE(VSO_ACC_Intersection::verify(params, proof));

    // Check pairing count
    size_t vso_pairings = proof.pairingCount();
    size_t ptt_pairings = 3 * m + 1;

    std::cout << "  Scalability test (m=" << m << "):" << std::endl;
    std::cout << "    VSO pairings: " << vso_pairings << std::endl;
    std::cout << "    PTT pairings: " << ptt_pairings << std::endl;
    std::cout << "    Improvement: " << (float)ptt_pairings / (float)vso_pairings << "x" << std::endl;

    ASSERT_EQ(vso_pairings, 2);  // Always 2 for VSO

    std::cout << "  ✓ Scalability test passed" << std::endl;
}

// Test disjoint sets (empty intersection)
TEST_CASE(testEmptyIntersectionFails) {
    std::cout << "Testing VSO ACC Intersection - empty intersection rejection..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {4, 5, 6}
    };
    std::vector<int> intersection = {};  // Empty

    // Should throw - empty intersection not allowed
    ASSERT_THROW(
        VSO_ACC_Intersection::prove(params, sets, intersection),
        std::invalid_argument
    );

    std::cout << "  ✓ Empty intersection rejection test passed" << std::endl;
}

int main() {
    std::cout << "=== VSO ACC Intersection Tests ===" << std::endl;
    std::cout << std::endl;

    testBasicCorrectness();
    testPairingCount();
    testComparisonWithPTT();
    testWrongIntersectionTooLarge();
    testWrongIntersectionTooSmall();
    testTamperedProof();
    testScalability();
    testEmptyIntersectionFails();

    std::cout << std::endl;
    std::cout << "=== All VSO ACC Intersection Tests Passed ===" << std::endl;
    return 0;
}
