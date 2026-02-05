#include "ptt/ptt_intersection.h"
#include <stdexcept>

namespace ads_vso {
namespace ptt {

PTT_IntersectionProof PTT_Intersection::prove(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices,
    const std::vector<int>& intersection,
    const PublicParams& params
) {
    if (!tree.isBuilt()) {
        throw std::runtime_error("Merkle tree not built");
    }

    if (queried_indices.empty()) {
        throw std::invalid_argument("No indices queried");
    }

    if (intersection.empty()) {
        throw std::invalid_argument("Intersection cannot be empty");
    }

    // Step 1: Generate AIC proof (authenticate queried sets)
    PTT_AICProof aic_proof = PTT_AIC::prove(tree, queried_indices);

    // Step 2: Extract queried sets from tree
    std::vector<std::vector<int>> queried_sets;
    queried_sets.reserve(queried_indices.size());

    for (size_t idx : queried_indices) {
        auto leaf = tree.getLeaf(idx);
        std::vector<int> set;
        for (const auto& elem : leaf->set_elements) {
            set.push_back(mpz_get_si(elem.get_mpz_t()));
        }
        queried_sets.push_back(set);
    }

    // Step 3: Generate ACC proof (verify intersection correctness)
    PTT_ACC_IntersectionProof acc_proof = PTT_ACC_Intersection::prove(
        params,
        queried_sets,
        intersection
    );

    return PTT_IntersectionProof{
        std::move(aic_proof),
        std::move(acc_proof)
    };
}

bool PTT_Intersection::verify(
    const PTT_IntersectionProof& proof,
    const ads::MerkleTree& tree,
    const PublicParams& params
) {
    // Step 1: Verify AIC proof with full pairing verification
    // This performs O(m) leaf pairing operations
    if (!PTT_AIC::verify(proof.aic_proof, tree, params)) {
        return false;
    }

    // Step 2: Verify ACC proof (correctness) with pairings
    // This performs 3m+1 pairing operations
    if (!PTT_ACC_Intersection::verify(params, proof.acc_proof)) {
        return false;
    }

    return true;
}

} // namespace ptt
} // namespace ads_vso
