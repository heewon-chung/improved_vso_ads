#include "vso/vso_aic.h"
#include "ptt/ptt_aic.h"
#include <iostream>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;
using namespace ads_vso::ads;

#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_LT(a, b) assert((a) < (b))

// Test basic correctness
TEST_CASE(testBasicCorrectness) {
    std::cout << "Testing VSO AIC - basic correctness..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Create Merkle tree from 8 sets
    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> sets;
    for (int i = 0; i < 8; ++i) {
        std::vector<mpz_class> set;
        for (int j = 0; j < 5; ++j) {
            set.push_back(mpz_class(i * 10 + j + 1));
        }
        sets.push_back(set);
    }
    tree.buildFromSets(sets, modulus, alpha);

    // Query 4 sets
    std::vector<size_t> queried = {0, 2, 4, 6};

    // Generate VSO AIC proof
    VSO_AICProof proof = VSO_AIC::prove(tree, queried);

    // Verify proof structure
    ASSERT_EQ(proof.queried_indices.size(), 4);
    ASSERT_TRUE(proof.cover.getCoverSize() > 0);
    ASSERT_TRUE(proof.root_digest == tree.getRootDigest());

    // Verify proof
    ASSERT_TRUE(VSO_AIC::verify(proof, tree, params));

    std::cout << "  ✓ Basic correctness test passed" << std::endl;
}

// Test witness count comparison (PTT vs VSO)
TEST_CASE(testWitnessCountComparison) {
    std::cout << "Testing VSO AIC - witness count comparison..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(400, alpha);  // Increased for larger trees (128 sets * 5 elements = 640)

    mpz_class modulus = pairing_params.getGroupOrder();

    // Test with different tree sizes
    std::vector<size_t> tree_sizes = {8, 16, 32, 64};

    std::cout << "\n  n\tm\tPTT\tVSO\tImprovement" << std::endl;
    std::cout << "  ─────────────────────────────────────────────" << std::endl;

    for (size_t n : tree_sizes) {
        // Create tree with n sets
        MerkleTree tree(&accumulator);
        std::vector<std::vector<mpz_class>> sets;
        for (size_t i = 0; i < n; ++i) {
            std::vector<mpz_class> set;
            for (int j = 0; j < 5; ++j) {
                set.push_back(mpz_class(i * 10 + j + 1));
            }
            sets.push_back(set);
        }
        tree.buildFromSets(sets, modulus, alpha);

        // Query m = n/2 sets
        size_t m = n / 2;
        std::vector<size_t> queried;
        for (size_t i = 0; i < m; ++i) {
            queried.push_back(i * 2);  // Every other set
        }

        // Generate PTT proof
        PTT_AICProof ptt_proof = PTT_AIC::prove(tree, queried);
        size_t ptt_witnesses = ptt_proof.totalWitnesses();

        // Generate VSO proof
        VSO_AICProof vso_proof = VSO_AIC::prove(tree, queried);
        size_t vso_witnesses = vso_proof.totalWitnesses();

        // VSO should have fewer witnesses
        ASSERT_LT(vso_witnesses, ptt_witnesses);

        float improvement = (float)ptt_witnesses / (float)vso_witnesses;

        std::cout << "  " << n << "\t" << m << "\t"
                  << ptt_witnesses << "\t" << vso_witnesses << "\t"
                  << improvement << "x" << std::endl;
    }

    std::cout << "\n  ✓ Witness count comparison test passed" << std::endl;
}

// Test O(m) complexity for VSO
TEST_CASE(testLinearComplexity) {
    std::cout << "Testing VSO AIC - O(m) complexity..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(400, alpha);  // Support 64 sets * 5 elements = 320

    mpz_class modulus = pairing_params.getGroupOrder();

    // Fixed tree size n = 64
    size_t n = 64;
    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < n; ++i) {
        std::vector<mpz_class> set;
        for (int j = 0; j < 5; ++j) {
            set.push_back(mpz_class(i * 10 + j + 1));
        }
        sets.push_back(set);
    }
    tree.buildFromSets(sets, modulus, alpha);

    // Vary m from 4 to 32
    std::vector<size_t> m_values = {4, 8, 16, 32};

    std::cout << "\n  m\tVSO Witnesses\tWitnesses/m" << std::endl;
    std::cout << "  ───────────────────────────────────" << std::endl;

    for (size_t m : m_values) {
        // Query m sets
        std::vector<size_t> queried;
        for (size_t i = 0; i < m; ++i) {
            queried.push_back(i * (n / m));
        }

        // Generate VSO proof
        VSO_AICProof vso_proof = VSO_AIC::prove(tree, queried);
        size_t vso_witnesses = vso_proof.totalWitnesses();

        float ratio = (float)vso_witnesses / (float)m;

        std::cout << "  " << m << "\t" << vso_witnesses << "\t\t"
                  << ratio << std::endl;

        // Ratio should be roughly constant (O(m) complexity)
        // Allow some variation due to tree structure
        ASSERT_LT(ratio, 6.0);  // Should be around 2-5 for binary tree (higher for small m)
    }

    std::cout << "\n  ✓ O(m) complexity test passed" << std::endl;
}

// Test edge cases
TEST_CASE(testEdgeCases) {
    std::cout << "Testing VSO AIC - edge cases..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();

    // Setup PublicParams for verification
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Single set query
    // Note: This edge case (tree with only 1 set) is not realistic for AIC
    // since AIC is used for batch queries. Testing it anyway for completeness.
    {
        MerkleTree tree(&accumulator);
        std::vector<std::vector<mpz_class>> sets = {
            {mpz_class(1), mpz_class(2), mpz_class(3)}
        };
        tree.buildFromSets(sets, modulus, alpha);

        std::vector<size_t> queried = {0};
        VSO_AICProof proof = VSO_AIC::prove(tree, queried);

        ASSERT_EQ(proof.queried_indices.size(), 1);
        ASSERT_TRUE(proof.cover.getCoverSize() > 0);
        
        // Verify proof
        bool result = VSO_AIC::verify(proof, tree, params);
        ASSERT_TRUE(result);
    }

    // Query all sets
    // Note: This edge case (querying all sets) validates that the minimal path
    // cover algorithm handles the case where all leaves are queried.
    {
        size_t n = 8;
        MerkleTree tree(&accumulator);
        std::vector<std::vector<mpz_class>> sets;
        for (size_t i = 0; i < n; ++i) {
            std::vector<mpz_class> set = {mpz_class(i + 1)};
            sets.push_back(set);
        }
        tree.buildFromSets(sets, modulus, alpha);

        std::vector<size_t> queried;
        for (size_t i = 0; i < n; ++i) {
            queried.push_back(i);
        }

        VSO_AICProof proof = VSO_AIC::prove(tree, queried);

        ASSERT_EQ(proof.queried_indices.size(), n);
        ASSERT_TRUE(proof.cover.getCoverSize() > 0);
        
        // Verify proof
        bool result = VSO_AIC::verify(proof, tree, params);
        ASSERT_TRUE(result);
    }

    std::cout << "  ✓ Edge cases test passed" << std::endl;
}

// Test expected witness count utility
TEST_CASE(testExpectedWitnessCount) {
    std::cout << "Testing VSO AIC - expected witness count utility..." << std::endl;

    size_t n = 64;
    std::vector<size_t> queried_4 = {0, 1, 2, 3};
    std::vector<size_t> queried_8 = {0, 1, 2, 3, 4, 5, 6, 7};

    size_t expected_4 = VSO_AIC::expectedWitnessCount(n, queried_4);
    size_t expected_8 = VSO_AIC::expectedWitnessCount(n, queried_8);

    // Should be roughly O(m)
    ASSERT_EQ(expected_4, 2 * 4);  // 2m
    ASSERT_EQ(expected_8, 2 * 8);  // 2m

    // Larger m should have proportionally more witnesses
    ASSERT_EQ(expected_8, 2 * expected_4);

    std::cout << "  ✓ Expected witness count utility test passed" << std::endl;
}

// Test Protocol 5.3: Hash-based tree construction
TEST_CASE(testProtocol53HashBasedTree) {
    std::cout << "Testing Protocol 5.3 - hash-based tree construction..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();

    // Create tree with Protocol 5.3 (hash-based)
    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},
        {4, 5, 6},
        {7, 8, 9},
        {10, 11, 12}
    };

    // Use new buildFromSets with alpha parameter
    tree.buildFromSets(sets, modulus, alpha);

    // Verify tree is built with Protocol 5.3
    ASSERT_TRUE(tree.isBuilt());
    ASSERT_TRUE(tree.isHashBased());

    // Verify leaf structure
    for (size_t i = 0; i < sets.size(); ++i) {
        auto leaf = tree.getLeaf(i);
        ASSERT_TRUE(leaf->is_leaf);
        ASSERT_EQ(leaf->set_index, i);

        // Verify accumulator is set (g^{Si(α)})
        ASSERT_TRUE(leaf->accumulator.isInitialized());
        ASSERT_TRUE(!leaf->accumulator.isIdentity());

        // Verify digest_hash is computed
        ASSERT_TRUE(leaf->digest_hash > 0);
    }

    std::cout << "  Tree depth: " << tree.getTopology().depth << std::endl;
    std::cout << "  Total nodes: " << tree.getTopology().total_nodes << std::endl;
    std::cout << "  ✓ Protocol 5.3 hash-based tree construction passed" << std::endl;
}

// Test Protocol 5.3: Full pairing verification
TEST_CASE(testProtocol53PairingVerification) {
    std::cout << "Testing Protocol 5.3 - full pairing verification..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Create tree with Protocol 5.3
    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},
        {4, 5, 6},
        {7, 8, 9},
        {10, 11, 12}
    };
    tree.buildFromSets(sets, modulus, alpha);

    // Query sets {0, 2}
    std::vector<size_t> queried = {0, 2};

    // Generate proof
    VSO_AICProof proof = VSO_AIC::prove(tree, queried);

    // Verify proof includes accumulator values
    ASSERT_EQ(proof.accumulators.size(), queried.size());

    // Verify with full pairing verification (Protocol 5.3)
    bool result = VSO_AIC::verify(proof, tree, params);
    ASSERT_TRUE(result);

    std::cout << "  Queried sets: " << queried.size() << std::endl;
    std::cout << "  Proof witnesses: " << proof.totalWitnesses() << std::endl;
    std::cout << "  ✓ Protocol 5.3 full pairing verification passed" << std::endl;
}

// Test Protocol 5.3: Leaf verification equation
TEST_CASE(testProtocol53LeafVerification) {
    std::cout << "Testing Protocol 5.3 - leaf verification equation..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    mpz_class group_order = pairing_params.getGroupOrder();
    GroupElement g = pairing_params.getG1Generator();

    // Create tree with Protocol 5.3
    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2},
        {3, 4}
    };
    tree.buildFromSets(sets, modulus, alpha);

    // Manually verify leaf equation: e(δi,0, g) ?= e(ai, g^{α+i})
    for (size_t i = 0; i < sets.size(); ++i) {
        auto leaf = tree.getLeaf(i);

        // LHS: e(δi,0, g)
        GroupElement lhs = GroupElement::pairing(leaf->digest, g);

        // RHS: e(ai, g^{α+i})
        mpz_class alpha_plus_i = (alpha + mpz_class(i)) % group_order;
        GroupElement g_alpha_plus_i = g.pow(alpha_plus_i);
        GroupElement rhs = GroupElement::pairing(leaf->accumulator, g_alpha_plus_i);

        // Verify: e(δi,0, g) = e(ai, g^{α+i})
        ASSERT_TRUE(lhs == rhs);
    }

    std::cout << "  ✓ Protocol 5.3 leaf verification equation passed" << std::endl;
}

// Test Protocol 5.3: Internal node verification
TEST_CASE(testProtocol53InternalNodeVerification) {
    std::cout << "Testing Protocol 5.3 - internal node verification..." << std::endl;

    // Setup
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("12345");
    accumulator.setup(50, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    mpz_class group_order = pairing_params.getGroupOrder();
    GroupElement g = pairing_params.getG1Generator();

    // Create tree with Protocol 5.3
    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2},
        {3, 4},
        {5, 6},
        {7, 8}
    };
    tree.buildFromSets(sets, modulus, alpha);

    // Verify internal node construction: δ(parent) = g^{∏(α + H(δ_child))}
    auto root = tree.getRoot();

    // Root should have children
    ASSERT_TRUE(root->children.size() > 0);

    // Verify root digest matches expected value
    mpz_class exponent = 1;
    for (const auto& child : root->children) {
        mpz_class term = (alpha + child->digest_hash) % group_order;
        exponent = (exponent * term) % group_order;
    }
    GroupElement expected_root = g.pow(exponent);

    ASSERT_TRUE(root->digest == expected_root);

    std::cout << "  Root children: " << root->children.size() << std::endl;
    std::cout << "  ✓ Protocol 5.3 internal node verification passed" << std::endl;
}

int main() {
    std::cout << "=== VSO AIC Tests ===" << std::endl;
    std::cout << std::endl;

    testBasicCorrectness();
    testWitnessCountComparison();
    testLinearComplexity();
    testEdgeCases();
    testExpectedWitnessCount();

    std::cout << "\n=== Protocol 5.3 Tests ===" << std::endl;
    std::cout << std::endl;

    testProtocol53HashBasedTree();
    testProtocol53PairingVerification();
    testProtocol53LeafVerification();
    testProtocol53InternalNodeVerification();

    std::cout << std::endl;
    std::cout << "=== All VSO AIC Tests Passed ===" << std::endl;
    return 0;
}
