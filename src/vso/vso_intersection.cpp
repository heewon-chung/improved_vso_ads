#include "vso/vso_intersection.h"
#include <stdexcept>

namespace ads_vso {
namespace vso {

VSO_IntersectionProof VSO_Intersection::prove(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices,
    const std::vector<int>& intersection,
    const ptt::PublicParams& params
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

    // Step 1: Generate VSO AIC proof (authenticate queried sets with O(m) witnesses)
    VSO_AICProof aic_proof = VSO_AIC::prove(tree, queried_indices);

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

    // Step 3: Generate VSO ACC proof (verify intersection with 2 pairings)
    VSO_ACC_IntersectionProof acc_proof = VSO_ACC_Intersection::prove(
        params,
        queried_sets,
        intersection
    );

    return VSO_IntersectionProof{
        std::move(aic_proof),
        std::move(acc_proof)
    };
}

bool VSO_Intersection::verify(
    const VSO_IntersectionProof& proof,
    const ads::MerkleTree& tree,
    const ptt::PublicParams& params
) {
    // Step 1: Verify VSO AIC proof with full pairing verification (Protocol 5.3)
    if (!VSO_AIC::verify(proof.aic_proof, tree, params)) {
        return false;
    }

     // Step 2: Verify VSO ACC proof (Relation R1 with 2 pairings)
     if (!VSO_ACC_Intersection::verify(params, proof.acc_proof)) {
         return false;
     }

    return true;
}

} // namespace vso
} // namespace ads_vso
