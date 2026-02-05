#include "ptt/ptt_acc_union.h"
#include <iostream>
#include <cassert>
#include <algorithm>

using namespace ads_vso::core;
using namespace ads_vso::ptt;

// Simple test framework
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
    std::cout << "Testing PTT ACC Union - basic correctness..." << std::endl;

    // Setup pairing and accumulator
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Three sets with union {1, 2, 3, 4, 5, 6}
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {4, 5, 6}
    };
    std::vector<int> union_set = {1, 2, 3, 4, 5, 6};

    // Prove
    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    // Verify proof structure
    ASSERT_EQ(proof.m, 3);
    ASSERT_EQ(proof.element_set_indices.size(), 6);  // N = 6 union elements
    ASSERT_EQ(proof.membership_witnesses.size(), 6);
    ASSERT_EQ(proof.omega_dot.size(), 3);  // m = 3 sets
    ASSERT_EQ(proof.omega_ddot.size(), 3);
    ASSERT_EQ(proof.acc_values.size(), 3);

    // Verify correctness
    ASSERT_TRUE(PTT_ACC_Union::verify(params, proof));

    std::cout << "  ✓ Basic correctness test passed" << std::endl;
}

// Test pairing count
TEST_CASE(testPairingCount) {
    std::cout << "Testing PTT ACC Union - pairing count..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test pairing count scaling with m
    std::vector<std::vector<int>> sets = {
        {1, 2},
        {2, 3},
        {3, 4},
        {4, 5}
    };
    std::vector<int> union_set = {1, 2, 3, 4, 5};

    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    size_t m = sets.size();
    size_t N = union_set.size();
    size_t expected_pairings = proof.pairingCount();

    /**
     * Actual pairing count in implementation (from PTT principles):
     * - Condition #1': N + m pairings (m cached LHS + N RHS)
     * - Condition #2' Part 1: m + 1 pairings (1 cached LHS + m RHS)
     * - Condition #2' Part 2: m + 1 pairings (Bézout verification)
     * - Total: N + 3m + 2
     *
     * For m=4, N=5: 5 + 3*4 + 2 = 19 pairings
     */
    ASSERT_EQ(expected_pairings, N + 3 * m + 2);

    std::cout << "  PTT Union ACC pairing count:" << std::endl;
    std::cout << "    m = " << m << ", N = " << N << std::endl;
    std::cout << "    Actual pairings: " << expected_pairings << std::endl;
    std::cout << "    Formula: N + 3m + 2" << std::endl;

    // Verify
    ASSERT_TRUE(PTT_ACC_Union::verify(params, proof));

    std::cout << "  ✓ Pairing count test passed" << std::endl;
}

// Test empty union rejection
TEST_CASE(testEmptyUnionFails) {
    std::cout << "Testing PTT ACC Union - empty union rejection..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {4, 5, 6}
    };
    std::vector<int> union_set = {};  // Empty union

    // Should throw - empty union not allowed
    ASSERT_THROW(
        PTT_ACC_Union::prove(params, sets, union_set),
        std::invalid_argument
    );

    std::cout << "  ✓ Empty union rejection test passed" << std::endl;
}

// Test wrong union (missing elements)
TEST_CASE(testWrongUnionMissingElements) {
    std::cout << "Testing PTT ACC Union - wrong union (missing elements)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Actual union is {1, 2, 3, 4}, but claim {1, 2, 3}
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4}
    };
    std::vector<int> claimed_union = {1, 2, 3};  // Missing 4

    // Should fail - 4 is not in claimed union
    ASSERT_THROW(
        PTT_ACC_Union::prove(params, sets, claimed_union),
        std::runtime_error
    );

    std::cout << "  ✓ Wrong union (missing elements) test passed" << std::endl;
}

// Test wrong union (extra elements)
TEST_CASE(testWrongUnionExtraElements) {
    std::cout << "Testing PTT ACC Union - wrong union (extra elements)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Actual union is {1, 2, 3, 4}, but claim {1, 2, 3, 4, 5}
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4}
    };
    std::vector<int> claimed_union = {1, 2, 3, 4, 5};  // Extra element 5

    // Should fail - degree mismatch with LCM
    ASSERT_THROW(
        PTT_ACC_Union::prove(params, sets, claimed_union),
        std::runtime_error
    );

    std::cout << "  ✓ Wrong union (extra elements) test passed" << std::endl;
}

// Test tampered membership witness
TEST_CASE(testTamperedMembershipWitness) {
    std::cout << "Testing PTT ACC Union - tampered membership witness..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Valid proof
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4}
    };
    std::vector<int> union_set = {1, 2, 3, 4};

    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    // Tamper with first membership witness
    GroupElement g = pairing_params.getG1Generator();
    mpz_class random_exp("999999");
    proof.membership_witnesses[0] = g.pow(random_exp);

    // Verification should fail (Condition #1' fails)
    ASSERT_FALSE(PTT_ACC_Union::verify(params, proof));

    std::cout << "  ✓ Tampered membership witness test passed" << std::endl;
}

// Test tampered omega_dot commitment
TEST_CASE(testTamperedOmegaDot) {
    std::cout << "Testing PTT ACC Union - tampered omega_dot commitment..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Valid proof
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {2, 3, 4}
    };
    std::vector<int> union_set = {1, 2, 3, 4};

    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    // Tamper with omega_dot commitment
    GroupElement g = pairing_params.getG1Generator();
    mpz_class random_exp("999999");
    proof.omega_dot[0] = g.pow(random_exp);

    // Verification should fail (Condition #2' fails)
    ASSERT_FALSE(PTT_ACC_Union::verify(params, proof));

    std::cout << "  ✓ Tampered omega_dot commitment test passed" << std::endl;
}

// Test scalability
TEST_CASE(testScalability) {
    std::cout << "Testing PTT ACC Union - scalability..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(60, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Test with larger number of sets
    size_t num_sets = 8;
    std::vector<std::vector<int>> sets;
    std::vector<int> union_set;

    // Create sets with some overlap
    for (size_t i = 0; i < num_sets; ++i) {
        std::vector<int> set;
        // Each set has elements: i, i+1, ..., i+3
        for (size_t j = 0; j < 4; ++j) {
            set.push_back(i + j);
            // Add to union (will deduplicate later)
            union_set.push_back(i + j);
        }
        sets.push_back(set);
    }

    // Deduplicate union
    std::sort(union_set.begin(), union_set.end());
    union_set.erase(std::unique(union_set.begin(), union_set.end()), union_set.end());

    // Prove
    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    // Verify
    ASSERT_TRUE(PTT_ACC_Union::verify(params, proof));

    // Check pairing count
    size_t m = sets.size();
    size_t N = union_set.size();
    size_t expected_pairings = proof.pairingCount();
    size_t vso_pairings = m + 5;

    std::cout << "  Scalability test (m=" << m << ", N=" << N << "):" << std::endl;
    std::cout << "    Union size: " << N << std::endl;
    std::cout << "    Expected pairings: " << expected_pairings << std::endl;
    std::cout << "    PTT baseline: N + 3m + 2 = " << N << " + " << 3*m << " + 2 = " << expected_pairings << std::endl;
    std::cout << "    VSO improved: m + 5 = " << vso_pairings << " pairings" << std::endl;
    std::cout << "    For m=" << m << ", N=" << N << ": PTT=" << expected_pairings << " vs VSO=" << vso_pairings << std::endl;
    std::cout << "    Improvement: " << (float)expected_pairings / (float)vso_pairings << "x reduction" << std::endl;

    std::cout << "  ✓ Scalability test passed" << std::endl;
}

// Test single set union
TEST_CASE(testSingleSetUnion) {
    std::cout << "Testing PTT ACC Union - single set..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Single set - union equals the set
    std::vector<std::vector<int>> sets = {
        {1, 2, 3, 4, 5}
    };
    std::vector<int> union_set = {1, 2, 3, 4, 5};

    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    // Verify
    ASSERT_TRUE(PTT_ACC_Union::verify(params, proof));

    std::cout << "  ✓ Single set union test passed" << std::endl;
}

// Test disjoint sets union
TEST_CASE(testDisjointSetsUnion) {
    std::cout << "Testing PTT ACC Union - disjoint sets..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();

    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Completely disjoint sets
    std::vector<std::vector<int>> sets = {
        {1, 2, 3},
        {4, 5, 6},
        {7, 8, 9}
    };
    std::vector<int> union_set = {1, 2, 3, 4, 5, 6, 7, 8, 9};

    PTT_ACC_UnionProof proof = PTT_ACC_Union::prove(params, sets, union_set);

    // Verify
    ASSERT_TRUE(PTT_ACC_Union::verify(params, proof));

    std::cout << "  ✓ Disjoint sets union test passed" << std::endl;
}

// Main function to run all tests
int main() {
    std::cout << "=== PTT ACC Union Tests ===" << std::endl;
    std::cout << std::endl;

    testBasicCorrectness();
    testPairingCount();
    testEmptyUnionFails();
    testWrongUnionMissingElements();
    testWrongUnionExtraElements();
    testTamperedMembershipWitness();
    testTamperedOmegaDot();
    testScalability();
    testSingleSetUnion();
    testDisjointSetsUnion();

    std::cout << std::endl;
    std::cout << "=== All PTT ACC Union Tests Passed ===" << std::endl;
    return 0;
}
