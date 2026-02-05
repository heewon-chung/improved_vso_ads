#include "ptt/ptt_union.h"
#include <stdexcept>

namespace ads_vso {
namespace ptt {

// ============================================================================
// Helper Functions
// ============================================================================

std::vector<std::vector<int>> PTT_Union::extractQueriedSets(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices
) {
    std::vector<std::vector<int>> queried_sets;
    queried_sets.reserve(queried_indices.size());

    for (size_t idx : queried_indices) {
        // Get the leaf from the tree
        auto leaf = tree.getLeaf(idx);

        // Convert mpz_class to int
        std::vector<int> set;
        for (const auto& elem : leaf->set_elements) {
            set.push_back(mpz_get_si(elem.get_mpz_t()));
        }

        queried_sets.push_back(set);
    }

    return queried_sets;
}

// ============================================================================
// Prove
// ============================================================================

PTT_UnionProof PTT_Union::prove(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices,
    const std::vector<int>& union_result,
    const PublicParams& params
) {
    // Step 1: Generate AIC proof (authenticate queried sets)
    PTT_AICProof aic_proof = PTT_AIC::prove(tree, queried_indices);

    // Step 2: Extract queried sets
    std::vector<std::vector<int>> queried_sets = extractQueriedSets(tree, queried_indices);

    // Step 3: Generate ACC union proof
    PTT_ACC_UnionProof acc_proof = PTT_ACC_Union::prove(
        params,
        queried_sets,
        union_result
    );

    // Construct and return proof
    return PTT_UnionProof{
        std::move(aic_proof),
        std::move(acc_proof)
    };
}

// ============================================================================
// Verify
// ============================================================================

bool PTT_Union::verify(
    const PTT_UnionProof& proof,
    const ads::MerkleTree& tree,
    const PublicParams& params
) {
    // Step 1: Verify AIC proof (authenticate queried sets)
    bool aic_valid = PTT_AIC::verify(proof.aic_proof, tree, params);
    if (!aic_valid) {
        #ifdef DEBUG_PTT_UNION
        std::cerr << "PTT Union verification failed: AIC proof invalid" << std::endl;
        #endif
        return false;
    }

    // Step 2: Verify ACC proof
    bool acc_valid = PTT_ACC_Union::verify(params, proof.acc_proof);
    if (!acc_valid) {
        #ifdef DEBUG_PTT_UNION
        std::cerr << "PTT Union verification failed: ACC proof invalid" << std::endl;
        #endif
        return false;
    }

    // Both AIC and ACC must pass
    return aic_valid && acc_valid;
}

} // namespace ptt
} // namespace ads_vso
