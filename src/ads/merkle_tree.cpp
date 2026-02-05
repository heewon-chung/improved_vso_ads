#include "ads/merkle_tree.h"
#include <stdexcept>
#include <algorithm>
#include <queue>
#include <unordered_set>
#include <cmath>

namespace ads_vso {
namespace ads {

// ========== TreeNode Implementation ==========

// New constructor for leaf node (Protocol 5.3)
TreeNode::TreeNode(size_t node_id, size_t node_level, size_t idx,
                   const std::vector<mpz_class>& elements,
                   const core::Polynomial& polynomial,
                   const core::GroupElement& node_digest,
                   const mpz_class& node_digest_hash,
                   const core::GroupElement& acc_value)
    : id(node_id), level(node_level), digest(node_digest),
      digest_hash(node_digest_hash), is_leaf(true), set_index(idx),
      set_elements(elements), accumulator(acc_value), poly(polynomial) {
}

// New constructor for internal node (Protocol 5.3)
TreeNode::TreeNode(size_t node_id, size_t node_level,
                   const core::GroupElement& node_digest,
                   const mpz_class& node_digest_hash)
    : id(node_id), level(node_level), digest(node_digest),
      digest_hash(node_digest_hash), is_leaf(false), set_index(0),
      accumulator(node_digest), poly() {
    // Note: accumulator is set to digest (placeholder) for internal nodes
    // Internal nodes don't have a meaningful accumulator value
}

// Legacy constructor for leaf node (backward compatibility)
TreeNode::TreeNode(size_t node_id, size_t node_level, size_t idx,
                   const std::vector<mpz_class>& elements,
                   const core::Polynomial& polynomial,
                   const core::GroupElement& node_digest)
    : id(node_id), level(node_level), digest(node_digest),
      digest_hash(0), is_leaf(true), set_index(idx), set_elements(elements),
      accumulator(node_digest), poly(polynomial) {
    // Legacy: digest_hash not computed, accumulator = digest (old behavior)
}

// Legacy constructor for internal node (backward compatibility)
TreeNode::TreeNode(size_t node_id, size_t node_level,
                   const core::Polynomial& polynomial,
                   const core::GroupElement& node_digest)
    : id(node_id), level(node_level), digest(node_digest),
      digest_hash(0), is_leaf(false), set_index(0),
      accumulator(node_digest), poly(polynomial) {
    // Legacy: digest_hash not computed
}

std::vector<std::shared_ptr<TreeNode>> TreeNode::getSiblings() const {
    std::vector<std::shared_ptr<TreeNode>> siblings;

    auto parent_ptr = parent.lock();
    if (!parent_ptr) {
        // Root has no siblings
        return siblings;
    }

    // Get all children of parent, excluding this node
    for (const auto& child : parent_ptr->children) {
        if (child.get() != this) {
            siblings.push_back(child);
        }
    }

    return siblings;
}

// ========== MinimalPathCover Implementation ==========

MinimalPathCover MinimalPathCover::findCover(
    std::shared_ptr<TreeNode> root,
    std::shared_ptr<TreeNode> leaf
) {
    MinimalPathCover cover;

    // Traverse from leaf to root, collecting siblings
    std::shared_ptr<TreeNode> current = leaf;

    while (current) {
        // Add current node to path
        cover.addPathNode(current);

        // Add siblings to cover (witnesses)
        auto siblings = current->getSiblings();
        for (const auto& sibling : siblings) {
            cover.addCoverNode(sibling);
        }

        // Move to parent
        auto parent_ptr = current->parent.lock();
        if (!parent_ptr) {
            break;  // Reached root
        }
        current = parent_ptr;
    }

    return cover;
}

MinimalPathCover MinimalPathCover::findBatchCover(
    std::shared_ptr<TreeNode> root,
    const std::vector<std::shared_ptr<TreeNode>>& leaves
) {
    MinimalPathCover cover;

    if (leaves.empty()) {
        return cover;
    }

    // Algorithm 5.1: Minimal Path Cover
    //
    // Step 1: Mark all nodes on paths from leaves to root
    std::unordered_set<TreeNode*> marked_nodes;

    for (const auto& leaf : leaves) {
        std::shared_ptr<TreeNode> current = leaf;

        while (current) {
            marked_nodes.insert(current.get());

            auto parent_ptr = current->parent.lock();
            if (!parent_ptr) {
                break;  // Reached root
            }
            current = parent_ptr;
        }
    }

    // Step 2: For each marked node, include unmarked siblings
    // Also collect all marked nodes as path nodes
    std::unordered_set<TreeNode*> added_to_cover;

    for (const auto& leaf : leaves) {
        std::shared_ptr<TreeNode> current = leaf;

        while (current) {
            // Add to path nodes (only once)
            if (marked_nodes.count(current.get()) &&
                !added_to_cover.count(current.get())) {
                cover.addPathNode(current);
                added_to_cover.insert(current.get());
            }

            // Get siblings
            auto siblings = current->getSiblings();
            for (const auto& sibling : siblings) {
                // Add sibling to cover if not already on a path
                if (!marked_nodes.count(sibling.get()) &&
                    !added_to_cover.count(sibling.get())) {
                    cover.addCoverNode(sibling);
                    added_to_cover.insert(sibling.get());
                }
            }

            // Move to parent
            auto parent_ptr = current->parent.lock();
            if (!parent_ptr) {
                break;
            }
            current = parent_ptr;
        }
    }

    return cover;
}

// ========== MerkleTree Implementation ==========

MerkleTree::MerkleTree(core::PolyAccumulator* acc, size_t branching_factor)
    : accumulator(acc), alpha(0), use_hash_based(false), next_node_id(0) {

    if (!accumulator || !accumulator->isSetup()) {
        throw std::invalid_argument("Accumulator must be set up");
    }

    topology.branching_factor = branching_factor;
    topology.num_leaves = 0;
    topology.depth = 0;
    topology.total_nodes = 0;
}

MerkleTree::MerkleTree(MerkleTree&& other) noexcept
    : root(std::move(other.root)),
      leaves(std::move(other.leaves)),
      accumulator(other.accumulator),
      topology(other.topology),
      modulus(std::move(other.modulus)),
      alpha(std::move(other.alpha)),
      use_hash_based(other.use_hash_based),
      next_node_id(other.next_node_id) {
    other.accumulator = nullptr;
}

MerkleTree& MerkleTree::operator=(MerkleTree&& other) noexcept {
    if (this != &other) {
        root = std::move(other.root);
        leaves = std::move(other.leaves);
        accumulator = other.accumulator;
        topology = other.topology;
        modulus = std::move(other.modulus);
        alpha = std::move(other.alpha);
        use_hash_based = other.use_hash_based;
        next_node_id = other.next_node_id;
        other.accumulator = nullptr;
    }
    return *this;
}

// ========== Tree Construction ==========

// Protocol 5.3: Hash-based tree construction
void MerkleTree::buildFromSets(
    const std::vector<std::vector<mpz_class>>& sets,
    const mpz_class& mod,
    const mpz_class& alpha_value
) {
    if (sets.empty()) {
        throw std::invalid_argument("Cannot build tree from empty set collection");
    }

    modulus = mod;
    alpha = alpha_value;
    use_hash_based = true;
    topology.num_leaves = sets.size();
    next_node_id = 0;

    // Get group order for exponent arithmetic
    mpz_class group_order = accumulator->getParams()->getGroupOrder();
    core::GroupElement g = accumulator->getParams()->getG1Generator();

    // Create leaf nodes per Section 4.1
    leaves.clear();
    leaves.resize(sets.size()); // Resize for parallel access

    // Phase 1 (parallel): Build polynomials from sets — pure GMP math, fully thread-safe
    std::vector<core::Polynomial> polys(sets.size(), core::Polynomial::zero(modulus));

    #pragma omp parallel for
    for (size_t i = 0; i < sets.size(); ++i) {
        polys[i] = core::Polynomial::fromSet(sets[i], modulus);
    }

    // Phase 2 (serial): Accumulate, compute digests and hashes — PBC ops on shared pairing_t
    for (size_t i = 0; i < sets.size(); ++i) {
        core::GroupElement acc_value = accumulator->accumulate(polys[i]);

        mpz_class alpha_plus_i = (alpha + mpz_class(i)) % group_order;
        core::GroupElement leaf_digest = acc_value.pow(alpha_plus_i);

        mpz_class leaf_hash = core::hashToField(leaf_digest, group_order);

        auto leaf = std::make_shared<TreeNode>(
            next_node_id + i, 0, i, sets[i], polys[i], leaf_digest, leaf_hash, acc_value
        );

        leaves[i] = leaf;
    }
    
    // Update next_node_id
    next_node_id += sets.size();

    // Build tree from leaves using hash-based construction
    std::vector<std::shared_ptr<TreeNode>> current_level = leaves;
    size_t level = 1;

    while (current_level.size() > 1) {
        current_level = buildTreeRecursiveHashBased(current_level, level);
        ++level;
    }

    // Root is the last remaining node
    root = current_level[0];
    topology.depth = level - 1;

    // Count total nodes
    topology.total_nodes = 0;
    std::queue<std::shared_ptr<TreeNode>> q;
    q.push(root);
    while (!q.empty()) {
        auto node = q.front();
        q.pop();
        ++topology.total_nodes;
        for (const auto& child : node->children) {
            q.push(child);
        }
    }
}

// PTT baseline: Hash-based tree with PTT accumulator formula
void MerkleTree::buildFromSetsPTT(
    const std::vector<std::vector<mpz_class>>& sets,
    const mpz_class& mod,
    const mpz_class& alpha_value
) {
    if (sets.empty()) {
        throw std::invalid_argument("Cannot build tree from empty set collection");
    }

    modulus = mod;
    alpha = alpha_value;
    use_hash_based = true;  // PTT uses hash-based construction
    topology.num_leaves = sets.size();
    next_node_id = 0;

    // Get group order for exponent arithmetic
    mpz_class group_order = accumulator->getParams()->getGroupOrder();
    core::GroupElement g = accumulator->getParams()->getG1Generator();

    // Create leaf nodes using PTT accumulator formula
    leaves.clear();
    leaves.reserve(sets.size());

    for (size_t i = 0; i < sets.size(); ++i) {
        // PTT FORMULA: acc(Si) = g^{∏(α+s)} for s ∈ Si
        // This is DIFFERENT from VSO which uses polynomial evaluation

        // Step 1: Compute exponent = ∏(α+s) mod group_order
        mpz_class acc_exponent = 1;
        for (const auto& s : sets[i]) {
            mpz_class alpha_plus_s = (alpha + s) % group_order;
            acc_exponent = (acc_exponent * alpha_plus_s) % group_order;
        }

        // Step 2: Compute accumulator value: acc(Si) = g^{∏(α+s)}
        core::GroupElement acc_value = g.pow(acc_exponent);

        // Step 3: Compute leaf digest: δ(leaf_i) = acc(Si)^{α+i}
        mpz_class alpha_plus_i = (alpha + mpz_class(i)) % group_order;
        core::GroupElement leaf_digest = acc_value.pow(alpha_plus_i);

        // Step 4: Cache digest_hash: H(δ) ∈ Zp*
        mpz_class leaf_hash = core::hashToField(leaf_digest, group_order);

        // Create leaf node (no polynomial for PTT)
        core::Polynomial dummy_poly;  // PTT doesn't use polynomial representation
        auto leaf = std::make_shared<TreeNode>(
            next_node_id++, 0, i, sets[i], dummy_poly, leaf_digest, leaf_hash, acc_value
        );

        leaves.push_back(leaf);
    }

    // Build tree from leaves using hash-based construction (same as VSO)
    std::vector<std::shared_ptr<TreeNode>> current_level = leaves;
    size_t level = 1;

    while (current_level.size() > 1) {
        current_level = buildTreeRecursiveHashBased(current_level, level);
        ++level;
    }

    // Root is the last remaining node
    root = current_level[0];
    topology.depth = level - 1;

    // Count total nodes
    topology.total_nodes = 0;
    std::queue<std::shared_ptr<TreeNode>> q;
    q.push(root);
    while (!q.empty()) {
        auto node = q.front();
        q.pop();
        ++topology.total_nodes;
        for (const auto& child : node->children) {
            q.push(child);
        }
    }
}

// Legacy: Polynomial-product tree construction (backward compatibility)
void MerkleTree::buildFromSets(
    const std::vector<std::vector<mpz_class>>& sets,
    const mpz_class& mod
) {
    if (sets.empty()) {
        throw std::invalid_argument("Cannot build tree from empty set collection");
    }

    modulus = mod;
    use_hash_based = false;
    topology.num_leaves = sets.size();
    next_node_id = 0;

    // Create leaf nodes
    leaves.clear();
    leaves.reserve(sets.size());

    for (size_t i = 0; i < sets.size(); ++i) {
        // Convert set to polynomial: S(x) = ∏(x - s)
        core::Polynomial poly = core::Polynomial::fromSet(sets[i], modulus);

        // Compute digest: g^{S(α)}
        core::GroupElement digest = accumulator->accumulate(poly);

        // Create leaf node (legacy constructor)
        auto leaf = std::make_shared<TreeNode>(
            next_node_id++, 0, i, sets[i], poly, digest
        );

        leaves.push_back(leaf);
    }

    // Build tree from leaves
    std::vector<std::shared_ptr<TreeNode>> current_level = leaves;
    size_t level = 1;

    while (current_level.size() > 1) {
        current_level = buildTreeRecursive(current_level, level);
        ++level;
    }

    // Root is the last remaining node
    root = current_level[0];
    topology.depth = level - 1;

    // Count total nodes
    topology.total_nodes = 0;
    std::queue<std::shared_ptr<TreeNode>> q;
    q.push(root);
    while (!q.empty()) {
        auto node = q.front();
        q.pop();
        ++topology.total_nodes;
        for (const auto& child : node->children) {
            q.push(child);
        }
    }
}

// Legacy: Polynomial-product recursive construction
std::vector<std::shared_ptr<TreeNode>> MerkleTree::buildTreeRecursive(
    std::vector<std::shared_ptr<TreeNode>>& nodes,
    size_t level
) {
    std::vector<std::shared_ptr<TreeNode>> next_level;
    size_t branching = topology.branching_factor;

    // Group nodes into parents
    for (size_t i = 0; i < nodes.size(); i += branching) {
        // Get children for this parent
        std::vector<std::shared_ptr<TreeNode>> children;
        for (size_t j = i; j < std::min(i + branching, nodes.size()); ++j) {
            children.push_back(nodes[j]);
        }

        // Compute parent polynomial: H(x) = ∏ H_child(x)
        core::Polynomial parent_poly = children[0]->poly;
        for (size_t j = 1; j < children.size(); ++j) {
            parent_poly = parent_poly * children[j]->poly;
        }

        // Compute parent digest
        core::GroupElement parent_digest = accumulator->accumulate(parent_poly);

        // Create parent node
        auto parent = std::make_shared<TreeNode>(
            next_node_id++, level, parent_poly, parent_digest
        );

        // Link children to parent
        parent->children = children;
        for (auto& child : children) {
            child->parent = parent;
        }

        next_level.push_back(parent);
    }

    return next_level;
}

// Protocol 5.3: Hash-based recursive construction
std::vector<std::shared_ptr<TreeNode>> MerkleTree::buildTreeRecursiveHashBased(
    std::vector<std::shared_ptr<TreeNode>>& nodes,
    size_t level
) {
    std::vector<std::shared_ptr<TreeNode>> next_level;
    size_t branching = topology.branching_factor;

    // Get group order and generator
    mpz_class group_order = accumulator->getParams()->getGroupOrder();
    core::GroupElement g = accumulator->getParams()->getG1Generator();

    // Group nodes into parents
    for (size_t i = 0; i < nodes.size(); i += branching) {
        // Get children for this parent
        std::vector<std::shared_ptr<TreeNode>> children;
        for (size_t j = i; j < std::min(i + branching, nodes.size()); ++j) {
            children.push_back(nodes[j]);
        }

        // Compute parent digest per Section 4.1:
        // δ(parent) = g^{∏(α + H(δ_child))}
        mpz_class exponent = 1;
        for (const auto& child : children) {
            mpz_class term = (alpha + child->digest_hash) % group_order;
            exponent = (exponent * term) % group_order;
        }
        core::GroupElement parent_digest = g.pow(exponent);

        // Cache digest_hash for this parent
        mpz_class parent_hash = core::hashToField(parent_digest, group_order);

        // Create parent node (new constructor without polynomial)
        auto parent = std::make_shared<TreeNode>(
            next_node_id++, level, parent_digest, parent_hash
        );

        // Link children to parent
        parent->children = children;
        for (auto& child : children) {
            child->parent = parent;
        }

        next_level.push_back(parent);
    }

    return next_level;
}

// ========== Query Operations ==========

MinimalPathCover MerkleTree::getBatchCover(const std::vector<size_t>& leaf_indices) const {
    if (!root) {
        throw std::runtime_error("Tree not built");
    }

    // Convert indices to leaf pointers
    std::vector<std::shared_ptr<TreeNode>> query_leaves;
    for (size_t idx : leaf_indices) {
        if (idx >= leaves.size()) {
            throw std::out_of_range("Leaf index out of range");
        }
        query_leaves.push_back(leaves[idx]);
    }

    // Use Algorithm 5.1
    return MinimalPathCover::findBatchCover(root, query_leaves);
}

MinimalPathCover MerkleTree::getSingleCover(size_t leaf_index) const {
    if (!root) {
        throw std::runtime_error("Tree not built");
    }
    if (leaf_index >= leaves.size()) {
        throw std::out_of_range("Leaf index out of range");
    }

    return MinimalPathCover::findCover(root, leaves[leaf_index]);
}

// ========== Accessors ==========

const core::GroupElement& MerkleTree::getRootDigest() const {
    if (!root) {
        throw std::runtime_error("Tree not built");
    }
    return root->digest;
}

std::shared_ptr<TreeNode> MerkleTree::getLeaf(size_t index) const {
    if (index >= leaves.size()) {
        throw std::out_of_range("Leaf index out of range");
    }
    return leaves[index];
}

// ========== Verification Helpers ==========

bool MerkleTree::verifyPath(
    std::shared_ptr<TreeNode> leaf,
    const MinimalPathCover& cover
) const {
    if (!root) {
        return false;
    }

    // Build map of available nodes from cover
    std::unordered_set<TreeNode*> available_nodes;
    for (const auto& node : cover.getCoverNodes()) {
        available_nodes.insert(node.get());
    }
    for (const auto& node : cover.getPathNodes()) {
        available_nodes.insert(node.get());
    }

    // Traverse from leaf to root
    std::shared_ptr<TreeNode> current = leaf;

    while (current) {
        // Check that current node is available
        if (!available_nodes.count(current.get())) {
            return false;
        }

        // If not root, check that parent is available
        auto parent_ptr = current->parent.lock();
        if (parent_ptr) {
            // Check that all siblings are available (in cover)
            for (const auto& sibling : current->getSiblings()) {
                if (!available_nodes.count(sibling.get())) {
                    return false;
                }
            }

            // Check that parent is available
            if (!available_nodes.count(parent_ptr.get())) {
                return false;
            }

            // Note: In VSO protocols, digest verification uses pairing equations
            // in the ACC protocol, not by reconstructing parent digests here.
            // The cover provides witnesses for pairing-based verification.
        }

        // Move to parent
        if (!parent_ptr) {
            // Reached root - verify it's the correct root
            return current == root;
        }
        current = parent_ptr;
    }

    return true;
}

} // namespace ads
} // namespace ads_vso
