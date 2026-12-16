#include "vso/vso_intersection.h"

#include <stdexcept>

namespace ads_vso {
namespace vso {

VSO_IntersectionProof VSO_Intersection::prove(const ads::MerkleTree& tree,
                                               const std::vector<int>& answer,
                                               const ptt::PublicParams& params) {
    if (!tree.isBuilt() || params.num_sets < 2 || tree.getNumSets() != params.num_sets ||
        tree.getRootDigest() != params.root_digest) {
        throw std::invalid_argument("Full VSO intersection requires a matching m>=2 tree and PublicParams");
    }
    VSO_AICProof aic_proof = VSO_AIC::prove(tree, params);
    const std::vector<std::vector<int>> sets = ads::extractAllSets(tree);
    VSO_ACC_IntersectionProof acc_proof = VSO_ACC_Intersection::prove(
        params, sets, answer, aic_proof.accumulators);
    return VSO_IntersectionProof{std::move(aic_proof), std::move(acc_proof)};
}

bool VSO_Intersection::verify(const VSO_IntersectionProof& proof,
                              const ptt::PublicParams& params) {
    if (params.num_sets < 2 || proof.acc_proof.m != params.num_sets) {
        return false;
    }
    if (!VSO_AIC::verify(proof.aic_proof, params)) {
        return false;
    }
    if (!VSO_AIC::matchesAccumulators(
            proof.aic_proof.accumulators, proof.acc_proof.acc_values, params.num_sets)) {
        return false;
    }
    return VSO_ACC_Intersection::verify(params, proof.acc_proof);
}

} // namespace vso
} // namespace ads_vso
