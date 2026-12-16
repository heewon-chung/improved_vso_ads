#ifndef ADS_VSO_MERKLE_TREE_H
#define ADS_VSO_MERKLE_TREE_H

#include "core/accumulator.h"
#include "core/pairing.h"
#include "core/polynomial.h"

#include <memory>
#include <vector>

namespace ads_vso {
namespace ads {

/** Trusted, complete binary topology for a full collection. */
struct TreeTopology {
    size_t num_sets = 0;        // real collection size m
    size_t num_leaves = 0;      // padded leaf count M
    size_t depth = 0;           // log2(M)
    size_t branching_factor = 2;
    size_t total_nodes = 0;     // 2M-1

    static TreeTopology fromNumSets(size_t m);
};

/** Owner-side tree storage. Proofs never contain TreeNode pointers. */
struct TreeNode {
    size_t id;
    size_t level;               // height above the leaves
    core::GroupElement digest;
    mpz_class digest_hash;
    std::vector<std::shared_ptr<TreeNode>> children;
    std::weak_ptr<TreeNode> parent;
    bool is_leaf;

    size_t set_index;           // zero-based padded leaf index
    std::vector<mpz_class> set_elements; // original application values
    core::GroupElement accumulator;
    core::Polynomial poly;

    TreeNode(size_t node_id,
             size_t node_level,
             bool leaf,
             size_t index,
             const std::vector<mpz_class>& elements,
             const core::Polynomial& polynomial,
             const core::GroupElement& node_digest,
             const mpz_class& node_digest_hash,
             const core::GroupElement& acc_value);

    bool isRoot() const { return parent.expired(); }
};

/**
 * Complete padded binary ADS tree. The setup trapdoor is accepted only by
 * buildFromSets and is never retained by the tree after construction.
 */
class MerkleTree {
private:
    std::shared_ptr<TreeNode> root;
    std::vector<std::shared_ptr<TreeNode>> nodes;
    std::vector<std::shared_ptr<TreeNode>> leaves;
    const core::PolyAccumulator* accumulator;
    TreeTopology topology;
    mpz_class modulus;

public:
    explicit MerkleTree(const core::PolyAccumulator* acc, size_t branching_factor = 2);
    ~MerkleTree() = default;

    MerkleTree(const MerkleTree&) = delete;
    MerkleTree& operator=(const MerkleTree&) = delete;
    MerkleTree(MerkleTree&& other) noexcept;
    MerkleTree& operator=(MerkleTree&& other) noexcept;

    /** Build a padded binary tree from m>=2 real sets using scalar modulus r. */
    void buildFromSets(const std::vector<std::vector<mpz_class>>& sets,
                       const mpz_class& mod,
                       const mpz_class& alpha);

    const core::GroupElement& getRootDigest() const;
    std::shared_ptr<TreeNode> getRoot() const { return root; }
    std::shared_ptr<TreeNode> getNode(size_t id) const;
    std::shared_ptr<TreeNode> getLeaf(size_t index) const;
    const std::vector<std::shared_ptr<TreeNode>>& getLeaves() const { return leaves; }
    TreeTopology getTopology() const { return topology; }
    const mpz_class& getModulus() const { return modulus; }
    size_t getNumSets() const { return topology.num_sets; }
    bool isBuilt() const { return static_cast<bool>(root); }
};

/**
 * Return sibling node ids while walking from `leaf_id` to `subtree_root`.
 * Inputs are trusted-topology ids only; no owner tree is accessed.
 */
std::vector<size_t> findMpc(const TreeTopology& topology,
                            size_t subtree_root,
                            size_t leaf_id);

/** Extract exactly the real application-int sets, excluding padded leaves. */
std::vector<std::vector<int>> extractAllSets(const MerkleTree& tree);

} // namespace ads
} // namespace ads_vso

#endif // ADS_VSO_MERKLE_TREE_H
