#include "ptt/ptt_intersection.h"

#include "vso/vso_aic.h"

#include <stdexcept>

namespace ads_vso {
namespace ptt {

PTT_IntersectionProof PTT_Intersection::prove(const ads::MerkleTree& tree,
                                               const std::vector<int>& answer,
                                               const PublicParams& params) {
    if (!tree.isBuilt() || params.num_sets < 2 || tree.getNumSets() != params.num_sets ||
        tree.getRootDigest() != params.root_digest) {
        throw std::invalid_argument("Full PTT intersection requires a matching m>=2 tree and PublicParams");
    }
    PTT_AICProof aic_proof = PTT_AIC::prove(tree, params);
    const std::vector<std::vector<int>> sets = ads::extractAllSets(tree);
    PTT_ACC_IntersectionProof acc_proof = PTT_ACC_Intersection::prove(
        params, sets, answer, aic_proof.accumulators);
    return PTT_IntersectionProof{std::move(aic_proof), std::move(acc_proof)};
}

bool PTT_Intersection::verify(const PTT_IntersectionProof& proof,
                              const PublicParams& params) {
    if (params.num_sets < 2 || proof.acc_proof.m != params.num_sets) {
        return false;
    }
    if (!PTT_AIC::verify(proof.aic_proof, params)) {
        return false;
    }
    if (!vso::VSO_AIC::matchesAccumulators(
            proof.aic_proof.accumulators, proof.acc_proof.acc_values, params.num_sets)) {
        return false;
    }
    return PTT_ACC_Intersection::verify(params, proof.acc_proof);
}

} // namespace ptt
} // namespace ads_vso
