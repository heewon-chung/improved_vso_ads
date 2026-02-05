#ifndef ADS_VSO_MERKLE_TREE_H
#define ADS_VSO_MERKLE_TREE_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include <vector>
#include <memory>
#include <set>

namespace ads_vso {
namespace ads {

// Forward declarations
class MerkleTree;
class MinimalPathCover;

/**
 * @struct TreeNode
 * @brief Node in the Merkle tree (Protocol 5.3)
 *
 * Construction per Section 4.1:
 * - Leaf: δ(v) = acc(Si)^{α+i} = g^{Si(α)·(α+i)}
 * - Internal: δ(v) = g^{∏_{child}(α + H(δ(child)))}
 *
 * For AIC verification, we need:
 * - digest: The node digest as described above
 * - digest_hash: H(digest) ∈ Zp* for internal node construction
 * - accumulator: For leaves only, g^{Si(α)} (used in verification)
 */
struct TreeNode {
    size_t id;                          // Unique node identifier
    size_t level;                       // Level in tree (0 = leaf)
    core::GroupElement digest;          // δ(v) - node digest per Section 4.1
    mpz_class digest_hash;              // H(digest) ∈ Zp* - cached for efficiency
    std::vector<std::shared_ptr<TreeNode>> children;
    std::weak_ptr<TreeNode> parent;
    bool is_leaf;

    // Leaf-specific data
    size_t set_index;                   // Index i in original set array
    std::vector<mpz_class> set_elements; // Original set elements
    core::GroupElement accumulator;     // g^{Si(α)} - for leaf verification

    // Polynomial representation (for ACC protocols)
    core::Polynomial poly;              // Si(x) = ∏(x - s) for leaves

    /**
     * @brief Constructor for leaf node (Protocol 5.3)
     *
     * @param node_id Unique identifier
     * @param node_level Level in tree (0 for leaves)
     * @param idx Set index i (used in α+i factor)
     * @param elements Original set elements
     * @param polynomial Si(x) = ∏(x - s)
     * @param node_digest δ(v) = g^{Si(α)·(α+i)}
     * @param node_digest_hash H(δ(v)) ∈ Zp*
     * @param acc_value g^{Si(α)} - accumulator value for verification
     */
    TreeNode(size_t node_id, size_t node_level, size_t idx,
             const std::vector<mpz_class>& elements,
             const core::Polynomial& polynomial,
             const core::GroupElement& node_digest,
             const mpz_class& node_digest_hash,
             const core::GroupElement& acc_value);

    /**
     * @brief Constructor for internal node (Protocol 5.3)
     *
     * @param node_id Unique identifier
     * @param node_level Level in tree
     * @param node_digest δ(v) = g^{∏(α + H(δ(child)))}
     * @param node_digest_hash H(δ(v)) ∈ Zp*
     */
    TreeNode(size_t node_id, size_t node_level,
             const core::GroupElement& node_digest,
             const mpz_class& node_digest_hash);

    /**
     * @brief Legacy constructor for leaf node (backward compatibility)
     * @deprecated Use new constructor with digest_hash and accumulator
     */
    TreeNode(size_t node_id, size_t node_level, size_t idx,
             const std::vector<mpz_class>& elements,
             const core::Polynomial& polynomial,
             const core::GroupElement& node_digest);

    /**
     * @brief Legacy constructor for internal node (backward compatibility)
     * @deprecated Use new constructor with digest_hash
     */
    TreeNode(size_t node_id, size_t node_level,
             const core::Polynomial& polynomial,
             const core::GroupElement& node_digest);

    /**
     * @brief Check if this is the root node
     */
    bool isRoot() const {
        return parent.expired();
    }

    /**
     * @brief Get sibling nodes (other children of parent)
     */
    std::vector<std::shared_ptr<TreeNode>> getSiblings() const;
};

/**
 * @struct TreeTopology
 * @brief Metadata about tree structure
 */
struct TreeTopology {
    size_t num_leaves;          // Number of leaf nodes (m)
    size_t depth;               // Tree depth (log m for binary tree)
    size_t branching_factor;    // Children per node (typically 2)
    size_t total_nodes;         // Total nodes in tree
};

/**
 * @class MinimalPathCover
 * @brief Algorithm 5.1 - Minimal Path Cover for batch queries
 *
 * KEY OPTIMIZATION for VSO protocols:
 * - PTT: m paths × d siblings = O(m log m) witnesses
 * - VSO (FindMpc): Deduplicate common ancestors → O(m) witnesses
 *
 * The minimal path cover contains:
 * - All nodes on paths from queried leaves to root
 * - Siblings of nodes on these paths
 * - Deduplicates nodes that appear in multiple paths
 *
 * COMPLEXITY: O(m) witnesses vs O(m log m) for naive approach
 */
class MinimalPathCover {
private:
    std::vector<std::shared_ptr<TreeNode>> cover_nodes;  // O(m) witnesses
    std::vector<std::shared_ptr<TreeNode>> path_nodes;   // Nodes on paths to root

public:
    /**
     * @brief Default constructor
     */
    MinimalPathCover() = default;

    /**
     * @brief Find minimal path cover for single leaf
     *
     * Returns all siblings on path from leaf to root.
     *
     * @param root Root of the tree
     * @param leaf Leaf node to query
     * @return Minimal path cover
     */
    static MinimalPathCover findCover(
        std::shared_ptr<TreeNode> root,
        std::shared_ptr<TreeNode> leaf
    );

    /**
     * @brief Find minimal path cover for batch of leaves (Algorithm 5.1)
     *
     * This is the KEY optimization for VSO protocols.
     * Deduplicates siblings that appear in multiple paths.
     *
     * ALGORITHM:
     * 1. Find all paths from leaves to root
     * 2. Mark all nodes on these paths
     * 3. For each marked node, include its siblings (if not marked)
     * 4. Result: O(m) witnesses instead of O(m log m)
     *
     * @param root Root of the tree
     * @param leaves Vector of leaf nodes to query
     * @return Minimal path cover with O(m) witnesses
     */
    static MinimalPathCover findBatchCover(
        std::shared_ptr<TreeNode> root,
        const std::vector<std::shared_ptr<TreeNode>>& leaves
    );

    /**
     * @brief Get cover nodes (witnesses for verification)
     */
    const std::vector<std::shared_ptr<TreeNode>>& getCoverNodes() const {
        return cover_nodes;
    }

    /**
     * @brief Get path nodes (nodes on paths to root)
     */
    const std::vector<std::shared_ptr<TreeNode>>& getPathNodes() const {
        return path_nodes;
    }

    /**
     * @brief Get cover size (should be O(m) for batch queries)
     *
     * Total witnesses = cover_nodes (unmarked siblings) + path_nodes (marked paths)
     */
    size_t getCoverSize() const {
        return cover_nodes.size() + path_nodes.size();
    }

    /**
     * @brief Add a cover node
     */
    void addCoverNode(std::shared_ptr<TreeNode> node) {
        cover_nodes.push_back(node);
    }

    /**
     * @brief Add a path node
     */
    void addPathNode(std::shared_ptr<TreeNode> node) {
        path_nodes.push_back(node);
    }
};

/**
 * @class MerkleTree
 * @brief Authenticated Merkle tree for VSO protocols
 *
 * The tree authenticates a collection of sets S₁, ..., Sₘ:
 * - Each leaf stores set Sᵢ and digest g^{Sᵢ(α)}
 * - Internal nodes store product digests
 * - Root digest commits to all sets
 *
 * USAGE in VSO protocols:
 * 1. Prover builds tree from sets
 * 2. Prover sends root digest to verifier
 * 3. For query (intersection/union of subset):
 *    - Prover finds minimal path cover (Algorithm 5.1)
 *    - Prover sends O(m) witnesses instead of O(m log m)
 *    - Verifier checks path consistency
 *
 * SECURITY: Binding property of polynomial commitment ensures
 * prover cannot change sets after committing to root digest.
 */
class MerkleTree {
private:
    std::shared_ptr<TreeNode> root;
    std::vector<std::shared_ptr<TreeNode>> leaves;
    core::PolyAccumulator* accumulator;
    TreeTopology topology;
    mpz_class modulus;
    mpz_class alpha;            // Secret trapdoor for Protocol 5.3
    bool use_hash_based;        // True = Protocol 5.3 (hash-based), False = legacy

    size_t next_node_id;

    /**
     * @brief Build tree recursively from leaf nodes (legacy polynomial-product)
     */
    std::vector<std::shared_ptr<TreeNode>> buildTreeRecursive(
        std::vector<std::shared_ptr<TreeNode>>& nodes,
        size_t level
    );

    /**
     * @brief Build tree recursively (Protocol 5.3 hash-based)
     */
    std::vector<std::shared_ptr<TreeNode>> buildTreeRecursiveHashBased(
        std::vector<std::shared_ptr<TreeNode>>& nodes,
        size_t level
    );

    /**
     * @brief Compute internal node polynomial and digest (legacy)
     */
    void computeInternalNodeDigest(
        std::shared_ptr<TreeNode> node,
        const std::vector<std::shared_ptr<TreeNode>>& children
    );

    /**
     * @brief Compute internal node digest (Protocol 5.3)
     *
     * δ(parent) = g^{∏(α + H(δ_child))}
     */
    void computeInternalNodeDigestHashBased(
        std::shared_ptr<TreeNode> node,
        const std::vector<std::shared_ptr<TreeNode>>& children
    );

public:
    /**
     * @brief Constructor
     * @param acc Polynomial accumulator (must outlive this tree)
     * @param branching_factor Number of children per node (default: 2)
     */
    explicit MerkleTree(core::PolyAccumulator* acc, size_t branching_factor = 2);

    /**
     * @brief Destructor
     */
    ~MerkleTree() = default;

    // Non-copyable
    MerkleTree(const MerkleTree&) = delete;
    MerkleTree& operator=(const MerkleTree&) = delete;

    // Move semantics
    MerkleTree(MerkleTree&& other) noexcept;
    MerkleTree& operator=(MerkleTree&& other) noexcept;

    // ========== Tree Construction ==========

    /**
     * @brief Build tree from collection of sets (Protocol 5.3)
     *
     * Construction per Section 4.1 and 5.2:
     *
     * For each set Sᵢ at index i:
     * 1. Convert to polynomial: Sᵢ(x) = ∏(x - s)
     * 2. Compute accumulator: acc(Sᵢ) = g^{Sᵢ(α)}
     * 3. Compute leaf digest: δ(leaf_i) = g^{Sᵢ(α)·(α+i)}
     * 4. Cache digest_hash: H(δ) ∈ Zp*
     *
     * For internal nodes:
     * 5. Compute digest: δ(parent) = g^{∏(α + H(δ_child))}
     * 6. Cache digest_hash: H(δ) ∈ Zp*
     *
     * @param sets Vector of sets (each set is vector of elements)
     * @param mod Field modulus for polynomial arithmetic
     * @param alpha Secret trapdoor value (needed for leaf digest construction)
     */
    void buildFromSets(
        const std::vector<std::vector<mpz_class>>& sets,
        const mpz_class& mod,
        const mpz_class& alpha
    );

    /**
     * @brief Build tree using PTT baseline accumulator formula
     *
     * PTT FORMULA (from paper Section 4):
     * - acc(Si) = g^{∏_{s∈Si}(α+s)} (direct product, NOT polynomial)
     * - Leaf: δ(leaf_i) = acc(Si)^{α+i}
     * - Internal: δ(v) = g^{∏_{w∈C(v)}(α+H(δ(w)))} (hash-based)
     *
     * DIFFERENCE from VSO:
     * - VSO: Si(x) = ∏(x-s), then acc(Si) = g^{Si(α)}
     * - PTT: acc(Si) = g^{∏(α+s)} (no polynomial evaluation)
     *
     * @param sets Vector of sets (each set is vector of elements)
     * @param mod Field modulus for polynomial arithmetic
     * @param alpha Secret trapdoor value
     */
    void buildFromSetsPTT(
        const std::vector<std::vector<mpz_class>>& sets,
        const mpz_class& mod,
        const mpz_class& alpha
    );

    /**
     * @brief Build tree from collection of sets (legacy, no hash-based AIC)
     *
     * @deprecated Use buildFromSets with alpha parameter for Protocol 5.3 compliance
     *
     * @param sets Vector of sets (each set is vector of elements)
     * @param mod Field modulus for polynomial arithmetic
     */
    void buildFromSets(
        const std::vector<std::vector<mpz_class>>& sets,
        const mpz_class& mod
    );

    // ========== Query Operations ==========

    /**
     * @brief Get minimal path cover for batch query
     *
     * This is the key operation for VSO AIC (Authenticated
     * Intersection/Union Check).
     *
     * @param leaf_indices Indices of leaves to query
     * @return Minimal path cover with O(m) witnesses
     */
    MinimalPathCover getBatchCover(const std::vector<size_t>& leaf_indices) const;

    /**
     * @brief Get cover for single leaf
     */
    MinimalPathCover getSingleCover(size_t leaf_index) const;

    // ========== Accessors ==========

    /**
     * @brief Get root digest (commitment to all sets)
     */
    const core::GroupElement& getRootDigest() const;

    /**
     * @brief Get root node
     */
    std::shared_ptr<TreeNode> getRoot() const {
        return root;
    }

    /**
     * @brief Get leaf node by index
     */
    std::shared_ptr<TreeNode> getLeaf(size_t index) const;

    /**
     * @brief Get all leaves
     */
    const std::vector<std::shared_ptr<TreeNode>>& getLeaves() const {
        return leaves;
    }

    /**
     * @brief Get tree topology
     */
    TreeTopology getTopology() const {
        return topology;
    }

    /**
     * @brief Get field modulus
     */
    const mpz_class& getModulus() const {
        return modulus;
    }

    /**
     * @brief Check if tree is built
     */
    bool isBuilt() const {
        return root != nullptr;
    }

    /**
     * @brief Check if tree uses Protocol 5.3 hash-based construction
     */
    bool isHashBased() const {
        return use_hash_based;
    }

    /**
     * @brief Get alpha (secret trapdoor) - for AIC verification
     *
     * WARNING: In production, alpha should be secret and only used
     * during setup. For testing/verification purposes only.
     */
    const mpz_class& getAlpha() const {
        return alpha;
    }

    // ========== Verification Helpers ==========

    /**
     * @brief Verify path from leaf to root
     *
     * Checks that:
     * 1. Each parent digest = product of child digests
     * 2. Path ends at root
     *
     * Used in VSO AIC verification.
     *
     * @param leaf Leaf node
     * @param cover Minimal path cover (contains siblings)
     * @return true if path is valid
     */
    bool verifyPath(
        std::shared_ptr<TreeNode> leaf,
        const MinimalPathCover& cover
    ) const;
};

} // namespace ads
} // namespace ads_vso

#endif // ADS_VSO_MERKLE_TREE_H
