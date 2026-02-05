#include "ptt/ptt_aic.h"
#include <stdexcept>
#include <cmath>

namespace ads_vso {
namespace ptt {

// ========== Prove ==========

PTT_AICProof PTT_AIC::prove(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices
) {
    if (!tree.isBuilt()) {
        throw std::runtime_error("Merkle tree not built");
    }

    // Get parameters needed for witness computation
    mpz_class alpha = tree.getAlpha();
    mpz_class group_order = tree.getRootDigest().getParams()->getGroupOrder();
    core::GroupElement g = tree.getRootDigest().getParams()->getG1Generator();

    // Create proof with root digest
    PTT_AICProof proof{
        {},  // paths (will be populated below)
        tree.getRootDigest(),  // root_digest
        queried_indices,  // queried_indices
        {}   // accumulators (will be populated below)
    };
    proof.paths.reserve(queried_indices.size());
    proof.accumulators.reserve(queried_indices.size());

    // Generate authentication path for each queried set
    // PTT: m separate paths, NO deduplication
    for (size_t idx : queried_indices) {
        if (idx >= tree.getLeaves().size()) {
            throw std::out_of_range("Queried index out of range");
        }

        AuthenticationPath path;
        path.leaf_index = idx;

        // Get leaf node
        auto current = tree.getLeaf(idx);

        // Collect accumulator value for leaf verification (Protocol 5.3)
        proof.accumulators.push_back(current->accumulator);  // g^{Si(α)}

        // Traverse from leaf to root, collecting digests and witnesses
        while (current) {
            // Add current node's digest to path
            path.delta.push_back(current->digest);

            // Get siblings and compute witness ω_{i,j-1} (per paper)
            // ω_{i,j-1} = g^{∏_{w∈siblings}(α+H(δ(w)))}
            // For binary tree: ω = g^{α+H(sibling)}
            auto siblings = current->getSiblings();

            if (!siblings.empty()) {
                // Compute witness ω_{i,j-1} = g^{∏_{w∈siblings}(α+H(δ(w)))}
                // For binary tree: single sibling
                if (siblings.size() == 1) {
                    mpz_class h_sibling = core::hashToField(siblings[0]->digest, group_order);
                    mpz_class alpha_h = (alpha + h_sibling) % group_order;
                    core::GroupElement omega = g.pow(alpha_h);
                    path.omega.push_back(omega);
                } else {
                    // N-ary tree: product of all siblings
                    mpz_class product_exp = 1;
                    for (const auto& sibling : siblings) {
                        mpz_class h_sib = core::hashToField(sibling->digest, group_order);
                        mpz_class term = (alpha + h_sib) % group_order;
                        product_exp = (product_exp * term) % group_order;
                    }
                    core::GroupElement omega = g.pow(product_exp);
                    path.omega.push_back(omega);
                }
            }

            // Move to parent
            auto parent_ptr = current->parent.lock();
            if (!parent_ptr) {
                break;  // Reached root
            }
            current = parent_ptr;
        }

        proof.paths.push_back(std::move(path));
    }

    return proof;
}

// ========== Verify ==========

bool PTT_AIC::verify(
    const PTT_AICProof& proof,
    const ads::MerkleTree& tree,
    const PublicParams& params
) {
    // PTT uses hash-based tree construction (Section 4)
    if (!tree.isHashBased()) {
        throw std::runtime_error("PTT AIC requires hash-based tree construction (Section 4)");
    }

    if (proof.paths.empty()) {
        return false;
    }

    if (proof.accumulators.size() != proof.queried_indices.size()) {
        return false;
    }

    // Get parameters for verification
    mpz_class alpha = tree.getAlpha();
    mpz_class group_order = params.pairing_params->getGroupOrder();
    core::GroupElement g = params.pairing_params->getG1Generator();

    // PTT: Verify each path INDEPENDENTLY with pairings at ALL levels (Section 4)
    // Total cost: m × (d+1) pairings where d = tree depth

    for (size_t q = 0; q < proof.paths.size(); ++q) {
        const auto& path = proof.paths[q];
        size_t leaf_idx = proof.queried_indices[q];

        // ========== 1. Leaf Verification (j=1) ==========
        // e(β_{i,1}, g) ?= e(a_i, g^{α+i})
        // where β_{i,1} = path.delta[0], a_i = proof.accumulators[q]

        mpz_class alpha_plus_i = (alpha + mpz_class(leaf_idx)) % group_order;
        core::GroupElement g_alpha_i = g.pow(alpha_plus_i);

        if (!core::GroupElement::checkPairingEquality(
                path.delta[0], g,
                proof.accumulators[q], g_alpha_i
            )) {
            return false;  // Leaf verification failed
        }

        // ========== 2. Internal Node Verification (j ∈ [2..d]) ==========
        // e(β_{i,j}, g) ?= e(ν_{i,j-1}, g^{α+H(β_{i,j-1})})
        //
        // For binary tree: β_{i,j} = g^{(α+H(β_{i,j-1}))·(α+H(ν_{i,j-1}))}
        // This pairing equation verifies the parent-child relationship
        //
        // NOTE: Verifier computes g^{α+H} using public parameter g^α:
        //       g^{α+H(β)} = g^α · g^{H(β)}

        size_t d = path.delta.size() - 1;  // Tree depth (excluding leaf)

        for (size_t j = 1; j < d; ++j) {
            // β_{i,j} = current node at level j
            // β_{i,j-1} = previous node (child in path)
            // ν_{i,j-1} = previous sibling
            core::GroupElement beta_j = path.delta[j];
            core::GroupElement beta_j_minus_1 = path.delta[j - 1];
            core::GroupElement nu_j_minus_1 = path.omega[j - 1];

            // Compute g^{α+H(β_{i,j-1})}
            mpz_class h_beta = core::hashToField(beta_j_minus_1, group_order);
            mpz_class alpha_plus_h = (alpha + h_beta) % group_order;
            core::GroupElement g_alpha_h = g.pow(alpha_plus_h);

            // Verify pairing equation
            if (!core::GroupElement::checkPairingEquality(
                    beta_j, g,
                    nu_j_minus_1, g_alpha_h
                )) {
                return false;  // Internal node verification failed
            }
        }

        // ========== 3. Root Verification ==========
        // e(δ, g) ?= e(ν_{i,d}, g^{α+H(β_{i,d})})
        // where δ = proof.root_digest

        if (d > 0) {  // Only verify root if tree has depth
            core::GroupElement beta_d = path.delta[d - 1];  // Last non-root node
            core::GroupElement nu_d = path.omega[d - 1];    // Last sibling

            mpz_class h_beta_d = core::hashToField(beta_d, group_order);
            mpz_class alpha_plus_h_d = (alpha + h_beta_d) % group_order;
            core::GroupElement g_alpha_h_d = g.pow(alpha_plus_h_d);

            if (!core::GroupElement::checkPairingEquality(
                    proof.root_digest, g,
                    nu_d, g_alpha_h_d
                )) {
                return false;  // Root verification failed
            }
        }
    }

    return true;  // All verifications passed
}

// ========== Utility ==========

size_t PTT_AIC::expectedWitnessCount(
    size_t num_sets,
    const std::vector<size_t>& queried_indices
) {
    if (num_sets == 0 || queried_indices.empty()) {
        return 0;
    }

    size_t m = queried_indices.size();

    // Binary tree depth: ceil(log2(n))
    size_t depth = static_cast<size_t>(std::ceil(std::log2(num_sets)));

    // PTT: m paths × depth siblings per path
    // (Simplification: assumes full binary tree)
    return m * depth;
}

} // namespace ptt
} // namespace ads_vso
