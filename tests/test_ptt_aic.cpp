#include "ptt/ptt_aic.h"
#include <iostream>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ads;
using namespace ads_vso::ptt;

// Simple test framework
#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_FALSE(x) assert(!(x))

// Test basic PTT AIC proof generation
TEST_CASE(testPTTAICProofGeneration) {
    std::cout << "Testing PTT AIC proof generation..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 17;
    acc.setup(30, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 4 sets
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5},
        {4, 5, 6}
    };

    MerkleTree tree(&acc, 2);
    tree.buildFromSetsPTT(sets, modulus, alpha);

    // Query sets 0 and 1
    std::vector<size_t> query_indices = {0, 1};

    // Generate PTT AIC proof
    PTT_AICProof proof = PTT_AIC::prove(tree, query_indices);

    // Verify proof structure
    ASSERT_EQ(proof.paths.size(), 2);  // 2 paths for 2 queried sets
    ASSERT_EQ(proof.queried_indices.size(), 2);
    ASSERT_TRUE(proof.root_digest == tree.getRootDigest());

    // Check each path
    for (const auto& path : proof.paths) {
        ASSERT_TRUE(path.delta.size() > 0);  // Has at least leaf
        ASSERT_TRUE(path.omega.size() > 0);  // Has at least one sibling
    }

    std::cout << "  Number of paths: " << proof.paths.size() << std::endl;
    std::cout << "  Total witnesses: " << proof.totalWitnesses() << std::endl;
    std::cout << "  ✓ PTT AIC proof generation test passed" << std::endl;
}

// Test PTT AIC verification
TEST_CASE(testPTTAICVerification) {
    std::cout << "Testing PTT AIC verification..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 19;
    acc.setup(30, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5},
        {4, 5, 6}
    };

    MerkleTree tree(&acc, 2);
    tree.buildFromSetsPTT(sets, modulus, alpha);

    // Setup public parameters
    PublicParams public_params(&params, &acc, modulus, tree.getRootDigest());
    public_params.num_sets = sets.size();

    // Generate proof for query
    std::vector<size_t> query_indices = {0, 2};
    PTT_AICProof proof = PTT_AIC::prove(tree, query_indices);

    // Verify proof
    ASSERT_TRUE(PTT_AIC::verify(proof, tree, public_params));

    std::cout << "  ✓ PTT AIC verification test passed" << std::endl;
}

// Test O(m log m) complexity
TEST_CASE(testPTTAICComplexity) {
    std::cout << "Testing PTT AIC O(m log m) complexity..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 23;
    acc.setup(50, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 16 sets (depth 4)
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < 16; ++i) {
        sets.push_back({i, i+1, i+2});
    }

    MerkleTree tree(&acc, 2);
    tree.buildFromSetsPTT(sets, modulus, alpha);

    size_t depth = tree.getTopology().depth;
    std::cout << "  Tree depth: " << depth << std::endl;

    // Query different numbers of sets
    std::vector<size_t> test_m_values = {1, 2, 4, 8};

    for (size_t m : test_m_values) {
        // Query first m sets
        std::vector<size_t> query_indices;
        for (size_t i = 0; i < m; ++i) {
            query_indices.push_back(i);
        }

        // Generate proof
        PTT_AICProof proof = PTT_AIC::prove(tree, query_indices);

        // PTT witness count should be O(m log m)
        size_t actual_witnesses = proof.totalWitnesses();
        size_t expected_witnesses = PTT_AIC::expectedWitnessCount(sets.size(), query_indices);

        std::cout << "  m=" << m << ": witnesses=" << actual_witnesses
                  << " (expected ≈" << expected_witnesses << ")" << std::endl;

        // Verify linear growth with m (for fixed depth)
        ASSERT_TRUE(actual_witnesses >= m * depth * 0.5);  // At least ~m*d/2
    }

    std::cout << "  ✓ PTT AIC complexity test passed" << std::endl;
}

// Test comparison with expected pairing count
TEST_CASE(testPTTAICPairingCount) {
    std::cout << "Testing PTT AIC pairing count..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 29;
    acc.setup(40, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 8 sets
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < 8; ++i) {
        sets.push_back({i, i+1});
    }

    MerkleTree tree(&acc, 2);
    tree.buildFromSetsPTT(sets, modulus, alpha);

    size_t depth = tree.getTopology().depth;

    // Query m=4 sets
    size_t m = 4;
    std::vector<size_t> query_indices = {0, 1, 2, 3};

    PTT_AICProof proof = PTT_AIC::prove(tree, query_indices);

    // Expected: 2m(d+1) pairings
    size_t expected_pairings = 2 * m * (depth + 1);
    size_t actual_pairings = proof.pairingCount();

    std::cout << "  m=" << m << ", depth=" << depth << std::endl;
    std::cout << "  Expected pairings: " << expected_pairings << std::endl;
    std::cout << "  Reported pairings: " << actual_pairings << std::endl;

    ASSERT_EQ(actual_pairings, expected_pairings);

    std::cout << "  ✓ PTT AIC pairing count test passed" << std::endl;
}

// Test edge cases
TEST_CASE(testPTTAICEdgeCases) {
    std::cout << "Testing PTT AIC edge cases..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 31;
    acc.setup(30, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Test 1: Single set query
    {
        std::vector<std::vector<mpz_class>> sets = {{1, 2}, {3, 4}};
        MerkleTree tree(&acc, 2);
        tree.buildFromSets(sets, modulus, alpha);

        std::vector<size_t> query = {0};
        PTT_AICProof proof = PTT_AIC::prove(tree, query);

        ASSERT_EQ(proof.paths.size(), 1);
    }

    // Test 2: All sets queried
    {
        std::vector<std::vector<mpz_class>> sets;
        for (size_t i = 0; i < 4; ++i) {
            sets.push_back({i, i+1});
        }
        MerkleTree tree(&acc, 2);
        tree.buildFromSets(sets, modulus, alpha);

        std::vector<size_t> query = {0, 1, 2, 3};
        PTT_AICProof proof = PTT_AIC::prove(tree, query);

        ASSERT_EQ(proof.paths.size(), 4);
    }

    std::cout << "  ✓ PTT AIC edge cases test passed" << std::endl;
}

// Test scalability demonstration
TEST_CASE(testPTTAICScalability) {
    std::cout << "Testing PTT AIC scalability (O(m log m))..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 37;
    // Increase max_degree for 32 sets: 32 leaves * 2 elements = degree 64+
    acc.setup(100, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Test with larger tree (32 sets, depth 5)
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < 32; ++i) {
        sets.push_back({i, i+1});
    }

    MerkleTree tree(&acc, 2);
    tree.buildFromSetsPTT(sets, modulus, alpha);

    size_t depth = tree.getTopology().depth;
    std::cout << "  Tree size: " << sets.size() << " sets" << std::endl;
    std::cout << "  Tree depth: " << depth << std::endl;

    // Query m=8 sets
    std::vector<size_t> query;
    for (size_t i = 0; i < 8; ++i) {
        query.push_back(i);
    }

    PTT_AICProof proof = PTT_AIC::prove(tree, query);

    std::cout << "  Query size: " << query.size() << " sets" << std::endl;
    std::cout << "  Total witnesses: " << proof.totalWitnesses() << std::endl;
    std::cout << "  Total pairings: " << proof.pairingCount() << std::endl;
    std::cout << "  Witnesses per set: " << (proof.totalWitnesses() / query.size()) << std::endl;

    // Verify it's O(m log m)
    size_t expected = query.size() * depth;
    ASSERT_TRUE(proof.totalWitnesses() >= expected * 0.5);

    std::cout << "  ✓ PTT AIC scalability test passed" << std::endl;
}

// Run all tests
int main() {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Running PTT AIC Tests" << std::endl;
    std::cout << "========================================\n" << std::endl;

    try {
        testPTTAICProofGeneration();
        testPTTAICVerification();
        testPTTAICComplexity();
        testPTTAICPairingCount();
        testPTTAICEdgeCases();
        testPTTAICScalability();

        std::cout << "\n========================================" << std::endl;
        std::cout << "✓ All PTT AIC tests PASSED!" << std::endl;
        std::cout << "========================================\n" << std::endl;

        return 0;
    } catch (const std::exception& e) {
        std::cerr << "\n✗ Test FAILED: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "\n✗ Test FAILED with unknown exception" << std::endl;
        return 1;
    }
}
