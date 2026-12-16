#include "ptt/ptt_union.h"

#include "vso/vso_aic.h"

#include <set>
#include <stdexcept>

namespace ads_vso {
namespace ptt {

namespace {

mpz_class normalize(const mpz_class& value, const mpz_class& r) {
    mpz_class result = value % r;
    if (result < 0) {
        result += r;
    }
    return result;
}

bool validElement(const core::GroupElement& element, const PublicParams& params) {
    return element.isInitialized() && element.getParams() == params.pairing_params;
}

bool preflightUnion(const PublicParams& params, const PTT_ACC_UnionProof& proof) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params ||
        params.modulus != params.pairing_params->getGroupOrder() || params.num_sets < 2 ||
        !validElement(params.root_digest, params) || proof.m != params.num_sets ||
        proof.omega_dot.size() != proof.m || proof.omega_ddot.size() != proof.m ||
        proof.acc_values.size() != proof.m ||
        proof.union_set.size() > params.accumulator->getMaxDegree() ||
        proof.element_set_indices.size() != proof.union_set.size() ||
        proof.membership_witnesses.size() != proof.union_set.size() ||
        !validElement(proof.gcd_acc, params)) {
        return false;
    }

    std::set<mpz_class> seen;
    for (size_t i = 0; i < proof.union_set.size(); ++i) {
        if (!seen.insert(normalize(proof.union_set[i], params.modulus)).second ||
            proof.element_set_indices[i] >= proof.m ||
            !validElement(proof.membership_witnesses[i], params)) {
            return false;
        }
    }
    for (size_t i = 0; i < proof.m; ++i) {
        if (!validElement(proof.omega_dot[i], params) ||
            !validElement(proof.omega_ddot[i], params) ||
            !validElement(proof.acc_values[i], params)) {
            return false;
        }
    }
    return true;
}

} // namespace

PTT_UnionProof PTT_Union::prove(const ads::MerkleTree& tree,
                                const std::vector<int>& answer,
                                const PublicParams& params) {
    if (!tree.isBuilt() || params.num_sets < 2 || tree.getNumSets() != params.num_sets ||
        tree.getRootDigest() != params.root_digest) {
        throw std::invalid_argument("Full PTT union requires a matching m>=2 tree and PublicParams");
    }
    PTT_AICProof aic_proof = PTT_AIC::prove(tree, params);
    const std::vector<std::vector<int>> sets = ads::extractAllSets(tree);
    PTT_ACC_UnionProof acc_proof = PTT_ACC_Union::prove(
        params, sets, answer, aic_proof.accumulators);
    return PTT_UnionProof{std::move(aic_proof), std::move(acc_proof)};
}

bool PTT_Union::verify(const PTT_UnionProof& proof,
                       const PublicParams& params) {
    if (!preflightUnion(params, proof.acc_proof)) {
        return false;
    }
    if (!PTT_AIC::verify(proof.aic_proof, params)) {
        return false;
    }
    if (!vso::VSO_AIC::matchesAccumulators(
            proof.aic_proof.accumulators, proof.acc_proof.acc_values, params.num_sets)) {
        return false;
    }
    return PTT_ACC_Union::verify(params, proof.acc_proof);
}

} // namespace ptt
} // namespace ads_vso
