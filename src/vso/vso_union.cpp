#include "vso/vso_union.h"
#include <stdexcept>
#include <iostream>

namespace ads_vso {
namespace vso {

std::vector<std::vector<int>> VSO_Union::extractQueriedSets(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices
) {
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

    return queried_sets;
}

VSO_UnionProof VSO_Union::prove(
    const ads::MerkleTree& tree,
    const std::vector<size_t>& queried_indices,
    const std::vector<int>& union_result,
    const ptt::PublicParams& params
) {
    VSO_AICProof aic_proof = VSO_AIC::prove(tree, queried_indices);

    std::vector<std::vector<int>> queried_sets = extractQueriedSets(tree, queried_indices);

    VSO_ACC_UnionProof acc_proof = VSO_ACC_Union::prove(
        params,
        queried_sets,
        union_result
    );

    return VSO_UnionProof{
        std::move(aic_proof),
        std::move(acc_proof)
    };
}

bool VSO_Union::verify(
    const VSO_UnionProof& proof,
    const ads::MerkleTree& tree,
    const ptt::PublicParams& params
) {
    bool aic_valid = VSO_AIC::verify(proof.aic_proof, tree, params);
    if (!aic_valid) {
        std::cerr << "VSO Union verification failed: AIC pairing verification invalid" << std::endl;
        return false;
    }

    bool acc_valid = VSO_ACC_Union::verify(params, proof.acc_proof);

    #ifdef DEBUG_VSO_UNION
    if (!acc_valid) {
        std::cerr << "VSO Union verification failed: ACC proof invalid" << std::endl;
    }
    #endif

    return aic_valid && acc_valid;
}

} // namespace vso
} // namespace ads_vso
