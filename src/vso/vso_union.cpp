#include "vso/vso_union.h"

#include <stdexcept>

namespace ads_vso {
namespace vso {

VSO_UnionProof VSO_Union::prove(const ads::MerkleTree& tree,
                                const std::vector<int>& answer,
                                const ptt::PublicParams& params) {
    if (!tree.isBuilt() || params.num_sets < 2 || tree.getNumSets() != params.num_sets ||
        tree.getRootDigest() != params.root_digest) {
        throw std::invalid_argument("Full VSO union requires a matching m>=2 tree and PublicParams");
    }
    VSO_AICProof aic_proof = VSO_AIC::prove(tree, params);
    const std::vector<std::vector<int>> sets = ads::extractAllSets(tree);
    VSO_ACC_UnionProof acc_proof = VSO_ACC_Union::prove(
        params, sets, answer, aic_proof.accumulators);
    return VSO_UnionProof{std::move(aic_proof), std::move(acc_proof)};
}

bool VSO_Union::verify(const VSO_UnionProof& proof,
                       const ptt::PublicParams& params) {
    if (params.num_sets < 2 ||
        !VSO_ACC_Union::preflight(params, proof.acc_proof)) {
        return false;
    }
    if (!VSO_AIC::verify(proof.aic_proof, params) ||
        !VSO_AIC::matchesAccumulators(
            proof.aic_proof.accumulators, proof.acc_proof.acc_values, params.num_sets)) {
        return false;
    }
    return VSO_ACC_Union::verify(params, proof.acc_proof);
}

} // namespace vso
} // namespace ads_vso
