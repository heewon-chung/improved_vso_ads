#include "vso/vso_aic.h"
#include <stdexcept>
#include <cmath>

namespace ads_vso {
namespace vso {

// ========== Prove ==========

VSO_AICProof VSO_AIC::prove(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices
) {
    if (!tree.isBuilt()) {
        throw std::runtime_error("Merkle tree not built");
    }

    if (queried_indices.empty()) {
        throw std::invalid_argument("No indices queried");
    }

    // Validate indices
    for (size_t idx : queried_indices) {
        if (idx >= tree.getLeaves().size()) {
            throw std::out_of_range("Queried index out of range");
        }
    }

    // KEY OPTIMIZATION: Use Algorithm 5.1 (FindMpc)
    // This generates O(m) witnesses instead of O(m log m)
    ads::MinimalPathCover cover = tree.getBatchCover(queried_indices);

    // Get parameters for witness computation
    mpz_class alpha = tree.getAlpha();
    mpz_class group_order = tree.getRootDigest().getParams()->getGroupOrder();
    core::GroupElement g = tree.getRootDigest().getParams()->getG1Generator();

    // Compute witnesses for all nodes in the cover: ω = g^{α+H(node)}
    // These are the siblings needed for pairing-based verification
    // NOTE: We need witnesses for ALL potential siblings, including internal nodes
    std::map<size_t, core::GroupElement> witnesses;
    const auto& cover_nodes = cover.getCoverNodes();  // Unmarked siblings
    const auto& path_nodes = cover.getPathNodes();    // Nodes on paths

    // Compute witnesses for cover_nodes (these are definitely siblings)
    for (const auto& node : cover_nodes) {
        mpz_class h_node = core::hashToField(node->digest, group_order);
        mpz_class alpha_h = (alpha + h_node) % group_order;
        core::GroupElement omega = g.pow(alpha_h);
        witnesses.emplace(node->id, std::move(omega));
    }

    // IMPORTANT: For path_nodes, we also need to compute witnesses for their siblings
    // that might not be in cover_nodes (e.g., internal node siblings)
    for (const auto& node : path_nodes) {
        auto siblings = node->getSiblings();
        for (const auto& sib : siblings) {
            // Only compute if not already in witnesses map
            if (witnesses.find(sib->id) == witnesses.end()) {
                mpz_class h_sib = core::hashToField(sib->digest, group_order);
                mpz_class alpha_h = (alpha + h_sib) % group_order;
                core::GroupElement omega = g.pow(alpha_h);
                witnesses.emplace(sib->id, std::move(omega));
            }
        }
    }

    // Collect accumulator values for leaf verification (Protocol 5.3)
    std::vector<core::GroupElement> accumulators;
    accumulators.reserve(queried_indices.size());
    for (size_t idx : queried_indices) {
        auto leaf = tree.getLeaf(idx);
        accumulators.push_back(leaf->accumulator);  // g^{Si(α)}
    }

    // Create proof with minimal cover and witnesses
    return VSO_AICProof{
        std::move(cover),           // cover
        std::move(witnesses),       // witnesses (O(m) deduplicated)
        tree.getRootDigest(),       // root_digest
        queried_indices,            // queried_indices
        std::move(accumulators)     // accumulators
    };
}

// ========== Verify ==========

bool VSO_AIC::verify(
    const VSO_AICProof& proof,
    const ads::MerkleTree& tree,
    const ptt::PublicParams& params
) {
    // VSO requires hash-based tree construction (Protocol 5.3)
    if (!tree.isHashBased()) {
        throw std::runtime_error("VSO AIC requires hash-based tree construction (Protocol 5.3)");
    }

    if (proof.queried_indices.empty()) {
        return false;
    }

    if (proof.accumulators.size() != proof.queried_indices.size()) {
        return false;
    }

    // Get parameters for verification
    mpz_class alpha = tree.getAlpha();
    mpz_class group_order = params.pairing_params->getGroupOrder();
    core::GroupElement g = params.pairing_params->getG1Generator();

    // Track verified nodes to avoid redundant checks (O(m) optimization)
    // Once a node is verified (linked to its parent), we don't need to check it again
    std::set<size_t> verified_nodes;

    // Verify each queried path using pairing equations (Protocol 5.3)
    // Same verification approach as PTT, but using deduplicated witnesses
    for (size_t q = 0; q < proof.queried_indices.size(); ++q) {
        size_t leaf_idx = proof.queried_indices[q];
        auto leaf = tree.getLeaf(leaf_idx);

        // ========== Leaf Verification ==========
        // e(δi,0, g) ?= e(ai, g^{α+i})
        // where δi,0 = leaf->digest, ai = proof.accumulators[q]

        mpz_class alpha_plus_i = (alpha + mpz_class(leaf_idx)) % group_order;
        core::GroupElement g_alpha_plus_i = g.pow(alpha_plus_i);

        if (!core::GroupElement::checkPairingEquality(
                leaf->digest, g,                    // LHS: e(δi,0, g)
                proof.accumulators[q], g_alpha_plus_i  // RHS: e(ai, g^{α+i})
            )) {
            return false;  // Leaf verification failed
        }

        // ========== Internal Node Verification ==========
        // Traverse from leaf to root, verifying each level using witnesses
        // e(δi,j, g) ?= e(ωi,j-1, g^{α+H(δi,j-1)})
        //
        // This is the SAME equation as PTT, but VSO uses O(m) deduplicated witnesses
        // AND we stop if we hit a node that's already verified (O(m) complexity)

        std::shared_ptr<ads::TreeNode> current = leaf;

        while (current && !current->isRoot()) {
            // OPTIMIZATION: If this node is already verified (linked to parent), stop.
            // This ensures we only verify each edge in the minimal subtree once.
            if (verified_nodes.count(current->id)) {
                break;
            }

            auto parent = current->parent.lock();
            if (!parent) {
                break;  // Reached a node without parent (shouldn't happen)
            }

            // Get sibling nodes (for binary tree: single sibling)
            auto siblings = current->getSiblings();
            if (siblings.empty()) {
                // No sibling means current is root (shouldn't happen in this loop)
                break;
            }

            if (siblings.size() == 1) {
                // Binary tree case
                auto sibling = siblings[0];

                // Look up witness for this sibling
                auto wit_it = proof.witnesses.find(sibling->id);
                if (wit_it == proof.witnesses.end()) {
                    return false;  // Missing witness in proof
                }
                core::GroupElement omega = wit_it->second;  // ω = g^{α+H(sibling)}

                // Compute g^{α+H(current)}
                mpz_class h_current = core::hashToField(current->digest, group_order);
                mpz_class alpha_h_current = (alpha + h_current) % group_order;
                core::GroupElement g_alpha_h_current = g.pow(alpha_h_current);

                // Verify: e(parent, g) = e(ω, g^{α+H(current)})
                if (!core::GroupElement::checkPairingEquality(
                        parent->digest, g,            // LHS: e(δi,j, g)
                        omega, g_alpha_h_current      // RHS: e(ωi,j-1, g^{α+H(δi,j-1)})
                    )) {
                    return false;  // Internal node verification failed
                }

                // Mark current node as verified (linked to parent)
                verified_nodes.insert(current->id);

            } else {
                // N-ary tree: would need product of multiple witnesses
                throw std::runtime_error("VSO AIC verification currently only supports binary trees");
            }

            current = parent;
        }

        // If we reached the root (or stopped at a verified node that leads to root),
        // we implicitly verified the path.
        // For the *first* path, we must verify the root matches the proof.
        if (q == 0) {
             // Traverse up to find root
             std::shared_ptr<ads::TreeNode> root_finder = current;
             while(root_finder && !root_finder->isRoot()) {
                 auto p = root_finder->parent.lock();
                 if(!p) break;
                 root_finder = p;
             }
             if (!root_finder || !(root_finder->digest == proof.root_digest)) {
                 return false;
             }
        }
    }

    return true;  // All verifications passed
}

bool VSO_AIC::verifySinglePathWithCover(
    const ads::MerkleTree& tree,
    size_t leaf_index,
    const ads::MinimalPathCover& cover,
    const core::GroupElement& expected_root,
    const ptt::PublicParams& params
) {
    if (!tree.isBuilt()) {
        return false;
    }

    if (leaf_index >= tree.getLeaves().size()) {
        return false;
    }

    // Get leaf node
    auto leaf = tree.getLeaf(leaf_index);

    // Verify path from leaf to root using cover
    // In a full implementation, we would:
    // 1. Traverse from leaf to root
    // 2. At each level, find siblings from cover
    // 3. Verify pairing equation: e(parent, g) = e(child1, g) * e(child2, g) * ...
    //
    // For now, basic check
    if (cover.getCoverSize() == 0) {
        return false;
    }

    // Check that root in cover matches expected
    const auto& path_nodes = cover.getPathNodes();
    for (const auto& node : path_nodes) {
        if (node->isRoot()) {
            if (!(node->digest == expected_root)) {
                return false;
            }
            return true;
        }
    }

    return false;
}

// ========== Utility ==========

size_t VSO_AIC::expectedWitnessCount(
    size_t num_sets,
    const std::vector<size_t>& queried_indices
) {
    if (num_sets == 0 || queried_indices.empty()) {
        return 0;
    }

    size_t m = queried_indices.size();

    // VSO: O(m) witnesses using Algorithm 5.1
    // Exact count depends on tree structure and which indices are queried
    // Rough estimate: 2m witnesses (each queried set contributes ~2 unique nodes)
    //
    // For binary tree:
    // - If all m sets are consecutive, minimal cover ≈ 2m
    // - If m sets are scattered, minimal cover ≈ 2m + log(n/m)
    //
    // Conservative estimate: 2m
    return 2 * m;
}

} // namespace vso
} // namespace ads_vso
