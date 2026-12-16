#include "ptt/ptt_aic.h"

#include <stdexcept>

namespace ads_vso {
namespace ptt {

namespace {

bool isOwnedBy(const core::GroupElement& element, const core::PairingParams* params) {
    return element.isInitialized() && element.getParams() == params;
}

core::GroupElement publicFactor(const core::GroupElement& g_alpha,
                                const core::GroupElement& g,
                                const mpz_class& scalar) {
    return g_alpha * g.pow(scalar);
}

} // namespace

PTT_AICProof PTT_AIC::prove(const ads::MerkleTree& tree,
                            const PublicParams& params) {
    if (!tree.isBuilt() || params.num_sets < 2 ||
        tree.getNumSets() != params.num_sets || tree.getModulus() != params.modulus ||
        tree.getRootDigest() != params.root_digest ||
        tree.getRootDigest().getParams() != params.pairing_params) {
        throw std::invalid_argument("Tree and trusted PublicParams do not describe the same full collection");
    }

    const ads::TreeTopology topology = tree.getTopology();
    const auto& powers = params.accumulator->getPublicParams();
    if (powers.size() < 2) {
        throw std::invalid_argument("AIC requires public powers g and g_alpha");
    }
    const core::GroupElement& g = powers[0];
    const core::GroupElement& g_alpha = powers[1];

    PTT_AICProof proof;
    proof.paths.reserve(params.num_sets);
    proof.accumulators.reserve(params.num_sets);
    std::vector<core::GroupElement> witness_cache(topology.total_nodes);
    for (size_t k = 0; k < params.num_sets; ++k) {
        const size_t leaf_id = topology.num_leaves - 1 + k;
        AuthenticationPath path;
        path.leaf_index = k;
        path.delta.reserve(topology.depth);
        path.omega.reserve(topology.depth);

        for (size_t current = leaf_id; current != 0; current = (current - 1) / 2) {
            path.delta.push_back(tree.getNode(current)->digest);
            const size_t sibling = current % 2 == 0 ? current - 1 : current + 1;
            if (!witness_cache[current].isInitialized()) {
                witness_cache[current] = publicFactor(
                    g_alpha, g,
                    core::hashToField(tree.getNode(sibling)->digest, params.modulus));
            }
            path.omega.push_back(witness_cache[current]);
        }
        proof.paths.push_back(std::move(path));
        proof.accumulators.push_back(tree.getLeaf(k)->accumulator);
    }
    return proof;
}

bool PTT_AIC::verify(const PTT_AICProof& proof,
                     const PublicParams& params) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params ||
        params.num_sets < 2 || !isOwnedBy(params.root_digest, params.pairing_params)) {
        return false;
    }
    ads::TreeTopology topology;
    try {
        topology = ads::TreeTopology::fromNumSets(params.num_sets);
    } catch (const std::invalid_argument&) {
        return false;
    }
    if (proof.paths.size() != params.num_sets ||
        proof.accumulators.size() != params.num_sets) {
        return false;
    }
    for (size_t k = 0; k < params.num_sets; ++k) {
        const auto& path = proof.paths[k];
        if (path.leaf_index != k || path.delta.size() != topology.depth ||
            path.omega.size() != topology.depth ||
            !isOwnedBy(proof.accumulators[k], params.pairing_params)) {
            return false;
        }
        for (const auto& delta : path.delta) {
            if (!isOwnedBy(delta, params.pairing_params)) {
                return false;
            }
        }
        for (const auto& omega : path.omega) {
            if (!isOwnedBy(omega, params.pairing_params)) {
                return false;
            }
        }
    }

    const auto& powers = params.accumulator->getPublicParams();
    if (powers.size() < 2 || !isOwnedBy(powers[0], params.pairing_params) ||
        !isOwnedBy(powers[1], params.pairing_params)) {
        return false;
    }
    const core::GroupElement& g = powers[0];
    const core::GroupElement& g_alpha = powers[1];

    for (size_t k = 0; k < params.num_sets; ++k) {
        const auto& path = proof.paths[k];
        const mpz_class position = mpz_class(static_cast<unsigned long>(k + 1));
        if (!core::GroupElement::checkPairingEquality(
                path.delta[0], g, proof.accumulators[k],
                publicFactor(g_alpha, g, position))) {
            return false;
        }
        for (size_t j = 0; j < topology.depth; ++j) {
            const core::GroupElement& parent_digest =
                j + 1 < topology.depth ? path.delta[j + 1] : params.root_digest;
            if (!core::GroupElement::checkPairingEquality(
                    parent_digest, g, path.omega[j],
                    publicFactor(g_alpha, g,
                        core::hashToField(path.delta[j], params.modulus)))) {
                return false;
            }
        }
    }
    return true;
}

} // namespace ptt
} // namespace ads_vso
