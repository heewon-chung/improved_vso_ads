#include "ads/merkle_tree.h"
#include <iostream>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ads;

// Simple test framework
#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_FALSE(x) assert(!(x))

// Test basic tree construction
TEST_CASE(testTreeConstruction) {
    std::cout << "Testing tree construction..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 17;
    acc.setup(20, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 4 sets
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5},
        {4, 5, 6}
    };

    MerkleTree tree(&acc, 2);  // Binary tree
    tree.buildFromSets(sets, modulus);

    // Verify tree structure
    ASSERT_TRUE(tree.isBuilt());
    ASSERT_EQ(tree.getTopology().num_leaves, 4);
    ASSERT_EQ(tree.getTopology().depth, 2);  // log₂(4) = 2
    ASSERT_EQ(tree.getTopology().branching_factor, 2);

    // Verify leaves
    ASSERT_EQ(tree.getLeaves().size(), 4);
    for (size_t i = 0; i < 4; ++i) {
        auto leaf = tree.getLeaf(i);
        ASSERT_TRUE(leaf->is_leaf);
        ASSERT_EQ(leaf->set_index, i);
        ASSERT_EQ(leaf->level, 0);
    }

    // Verify root exists
    auto root = tree.getRoot();
    ASSERT_TRUE(root != nullptr);
    ASSERT_FALSE(root->is_leaf);
    ASSERT_TRUE(root->isRoot());

    std::cout << "  ✓ Tree construction test passed" << std::endl;
}

// Test leaf digests
TEST_CASE(testLeafDigests) {
    std::cout << "Testing leaf digests..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 11;
    acc.setup(20, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with simple sets
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2},
        {3, 4}
    };

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    // Manually compute digest for first set
    // S₁(x) = (x-1)(x-2) = x² - 3x + 2
    Polynomial poly1 = Polynomial::fromSet({1, 2}, modulus);
    GroupElement expected_digest1 = acc.accumulate(poly1);

    auto leaf1 = tree.getLeaf(0);
    ASSERT_TRUE(leaf1->digest == expected_digest1);

    std::cout << "  ✓ Leaf digest test passed" << std::endl;
}

// Test internal node digests
TEST_CASE(testInternalNodeDigests) {
    std::cout << "Testing internal node digests..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 13;
    acc.setup(20, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 2 sets
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2},
        {3, 4}
    };

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    // Get root and children
    auto root = tree.getRoot();
    ASSERT_EQ(root->children.size(), 2);

    auto child1 = root->children[0];
    auto child2 = root->children[1];

    // Root polynomial should be product of child polynomials
    // H(x) = H1(x) · H2(x)
    Polynomial expected_poly = child1->poly * child2->poly;

    // Root digest should be g^{H(α)}
    GroupElement expected_digest = acc.accumulate(expected_poly);
    ASSERT_TRUE(root->digest == expected_digest);

    // Also verify root polynomial is stored correctly
    ASSERT_TRUE(root->poly == expected_poly);

    std::cout << "  ✓ Internal node digest test passed" << std::endl;
}

// Test single path cover
TEST_CASE(testSinglePathCover) {
    std::cout << "Testing single path cover..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 19;
    acc.setup(30, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 4 sets (binary tree, depth 2)
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5},
        {4, 5, 6}
    };

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    // Get cover for first leaf
    MinimalPathCover cover = tree.getSingleCover(0);

    // For binary tree of depth 2:
    // Path: leaf → parent → root (3 nodes)
    // Siblings at each level: 1 at leaf level, 1 at parent level
    // Cover nodes (unmarked siblings): 2
    // Total cover size (path + siblings): 3 + 2 = 5
    ASSERT_EQ(cover.getPathNodes().size(), 3);
    ASSERT_EQ(cover.getCoverNodes().size(), 2);
    ASSERT_EQ(cover.getCoverSize(), 5);  // path_nodes + cover_nodes

    std::cout << "  ✓ Single path cover test passed" << std::endl;
}

// Test Algorithm 5.1 - Batch cover optimization
TEST_CASE(testBatchCoverOptimization) {
    std::cout << "Testing Algorithm 5.1 (batch cover optimization)..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 23;
    acc.setup(40, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 8 sets (binary tree, depth 3)
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < 8; ++i) {
        sets.push_back({i, i+1, i+2});
    }

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    // Query 2 adjacent leaves (indices 0, 1)
    // They share parent, so siblings should be deduplicated
    std::vector<size_t> leaf_indices = {0, 1};
    MinimalPathCover batch_cover = tree.getBatchCover(leaf_indices);

    // Compare with individual covers
    MinimalPathCover cover0 = tree.getSingleCover(0);
    MinimalPathCover cover1 = tree.getSingleCover(1);

    size_t individual_total = cover0.getCoverSize() + cover1.getCoverSize();

    // Batch cover should be smaller due to deduplication
    ASSERT_TRUE(batch_cover.getCoverSize() < individual_total);

    std::cout << "  Individual covers: " << individual_total << " witnesses" << std::endl;
    std::cout << "  Batch cover: " << batch_cover.getCoverSize() << " witnesses" << std::endl;
    std::cout << "  Savings: " << (individual_total - batch_cover.getCoverSize()) << " witnesses" << std::endl;

    std::cout << "  ✓ Algorithm 5.1 optimization test passed" << std::endl;
}

// Test Algorithm 5.1 complexity: O(m) vs O(m log m)
TEST_CASE(testAlgorithm51Complexity) {
    std::cout << "Testing Algorithm 5.1 complexity (O(m) vs O(m log m))..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 29;
    acc.setup(50, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create tree with 16 sets (depth 4)
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < 16; ++i) {
        sets.push_back({i, i+1});
    }

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    size_t m = 4;  // Query 4 leaves
    std::vector<size_t> leaf_indices = {0, 1, 2, 3};

    MinimalPathCover batch_cover = tree.getBatchCover(leaf_indices);

    size_t depth = tree.getTopology().depth;

    // PTT approach: m paths × depth = m × log(n)
    size_t ptt_witnesses = m * depth;

    // VSO (Algorithm 5.1): Should be O(m)
    size_t vso_witnesses = batch_cover.getCoverSize();

    std::cout << "  Tree depth: " << depth << std::endl;
    std::cout << "  Query size (m): " << m << std::endl;
    std::cout << "  PTT witnesses (m × depth): " << ptt_witnesses << std::endl;
    std::cout << "  VSO witnesses (Algorithm 5.1): " << vso_witnesses << std::endl;

    // VSO should be significantly better
    ASSERT_TRUE(vso_witnesses < ptt_witnesses);

    std::cout << "  ✓ Algorithm 5.1 complexity test passed" << std::endl;
}

// Test path verification
TEST_CASE(testPathVerification) {
    std::cout << "Testing path verification..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 31;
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
    tree.buildFromSets(sets, modulus);

    // Get cover for leaf 0
    auto leaf = tree.getLeaf(0);
    MinimalPathCover cover = tree.getSingleCover(0);

    // Verify path is valid
    ASSERT_TRUE(tree.verifyPath(leaf, cover));

    std::cout << "  ✓ Path verification test passed" << std::endl;
}

// Test VSO protocol simulation
TEST_CASE(testVSOProtocolSimulation) {
    std::cout << "Testing VSO protocol simulation..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 37;
    acc.setup(50, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Simulate VSO AIC protocol:
    // Prover commits to 4 sets, verifier queries intersection of first 2

    std::vector<std::vector<mpz_class>> sets = {
        {1, 2, 3},      // S₁
        {2, 3, 4},      // S₂
        {5, 6, 7},      // S₃
        {6, 7, 8}       // S₄
    };

    // Prover builds tree
    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    // Prover sends root digest to verifier
    GroupElement root_digest = tree.getRootDigest();

    // Verifier requests proof for S₁ ∩ S₂
    std::vector<size_t> query_indices = {0, 1};
    MinimalPathCover cover = tree.getBatchCover(query_indices);

    // Verify each queried leaf
    for (size_t idx : query_indices) {
        auto leaf = tree.getLeaf(idx);
        ASSERT_TRUE(tree.verifyPath(leaf, cover));
    }

    // Verify cover size is O(m) not O(m log m)
    // For m=2, depth=2:
    // - path_nodes: 4 (leaf0, leaf1, parent01, root)
    // - cover_nodes: 1 (parent23, unmarked sibling)
    // - getCoverSize(): path_nodes + cover_nodes = 5
    ASSERT_TRUE(cover.getCoverNodes().size() <= 2);  // Unmarked siblings only
    ASSERT_TRUE(cover.getCoverSize() <= 6);  // Total including path nodes

    std::cout << "  Root digest computed" << std::endl;
    std::cout << "  Query: leaves {0, 1}" << std::endl;
    std::cout << "  Cover size: " << cover.getCoverSize() << " witnesses" << std::endl;

    std::cout << "  ✓ VSO protocol simulation test passed" << std::endl;
}

// Test tree with non-power-of-2 leaves
TEST_CASE(testNonPowerOf2Leaves) {
    std::cout << "Testing tree with non-power-of-2 leaves..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 41;
    acc.setup(40, alpha);

    mpz_class modulus = params.getGroupOrder();

    // 5 sets (not a power of 2)
    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < 5; ++i) {
        sets.push_back({i, i+1});
    }

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    ASSERT_TRUE(tree.isBuilt());
    ASSERT_EQ(tree.getTopology().num_leaves, 5);

    // Should still be able to query
    MinimalPathCover cover = tree.getSingleCover(0);
    ASSERT_TRUE(cover.getCoverSize() > 0);

    std::cout << "  ✓ Non-power-of-2 tree test passed" << std::endl;
}

// Test sibling retrieval
TEST_CASE(testSiblingRetrieval) {
    std::cout << "Testing sibling retrieval..." << std::endl;

    PairingParams params(512, 512);
    PolyAccumulator acc(&params);
    mpz_class alpha = 43;
    acc.setup(30, alpha);

    mpz_class modulus = params.getGroupOrder();

    // Create simple binary tree
    std::vector<std::vector<mpz_class>> sets = {
        {1, 2},
        {3, 4}
    };

    MerkleTree tree(&acc, 2);
    tree.buildFromSets(sets, modulus);

    // Get leaves
    auto leaf0 = tree.getLeaf(0);
    auto leaf1 = tree.getLeaf(1);

    // Leaves should be siblings
    auto siblings0 = leaf0->getSiblings();
    ASSERT_EQ(siblings0.size(), 1);
    ASSERT_TRUE(siblings0[0] == leaf1);

    auto siblings1 = leaf1->getSiblings();
    ASSERT_EQ(siblings1.size(), 1);
    ASSERT_TRUE(siblings1[0] == leaf0);

    // Root should have no siblings
    auto root = tree.getRoot();
    auto root_siblings = root->getSiblings();
    ASSERT_EQ(root_siblings.size(), 0);

    std::cout << "  ✓ Sibling retrieval test passed" << std::endl;
}

// Run all tests
int main() {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Running Merkle Tree Tests" << std::endl;
    std::cout << "========================================\n" << std::endl;

    try {
        testTreeConstruction();
        testLeafDigests();
        testInternalNodeDigests();
        testSinglePathCover();
        testBatchCoverOptimization();
        testAlgorithm51Complexity();
        testPathVerification();
        testVSOProtocolSimulation();
        testNonPowerOf2Leaves();
        testSiblingRetrieval();

        std::cout << "\n========================================" << std::endl;
        std::cout << "✓ All Merkle Tree tests PASSED!" << std::endl;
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
