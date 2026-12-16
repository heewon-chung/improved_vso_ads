#include "vso/vso_aic.h"

#include <functional>
#include <stdexcept>

namespace ads_vso {
namespace vso {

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

VSO_AICProof VSO_AIC::prove(const ads::MerkleTree& tree,
                             const ptt::PublicParams& params) {
    if (!tree.isBuilt()) {
        throw std::invalid_argument("Cannot prove AIC from an unbuilt tree");
    }
    if (params.num_sets < 2 || tree.getNumSets() != params.num_sets ||
        tree.getModulus() != params.modulus ||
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

    VSO_AICProof proof;
    proof.node_digests.reserve(topology.total_nodes - 1);
    proof.witnesses.reserve(topology.total_nodes - 1);
    proof.accumulators.reserve(params.num_sets);

    for (size_t node_id = 1; node_id < topology.total_nodes; ++node_id) {
        proof.node_digests.push_back(tree.getNode(node_id)->digest);
    }
    for (size_t child_id = 1; child_id < topology.total_nodes; ++child_id) {
        const size_t sibling_id = child_id % 2 == 0 ? child_id - 1 : child_id + 1;
        const mpz_class sibling_hash = core::hashToField(
            tree.getNode(sibling_id)->digest, params.modulus);
        proof.witnesses.push_back(publicFactor(g_alpha, g, sibling_hash));
    }
    for (size_t k = 0; k < params.num_sets; ++k) {
        proof.accumulators.push_back(tree.getLeaf(k)->accumulator);
    }
    return proof;
}

bool VSO_AIC::verify(const VSO_AICProof& proof,
                     const ptt::PublicParams& params) {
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
    const size_t non_root_nodes = topology.total_nodes - 1;
    if (proof.node_digests.size() != non_root_nodes ||
        proof.witnesses.size() != non_root_nodes ||
        proof.accumulators.size() != params.num_sets) {
        return false;
    }
    for (const auto& digest : proof.node_digests) {
        if (!isOwnedBy(digest, params.pairing_params)) {
            return false;
        }
    }
    for (const auto& witness : proof.witnesses) {
        if (!isOwnedBy(witness, params.pairing_params)) {
            return false;
        }
    }
    for (const auto& accumulator : proof.accumulators) {
        if (!isOwnedBy(accumulator, params.pairing_params)) {
            return false;
        }
    }

    const auto& powers = params.accumulator->getPublicParams();
    if (powers.size() < 2 || !isOwnedBy(powers[0], params.pairing_params) ||
        !isOwnedBy(powers[1], params.pairing_params)) {
        return false;
    }
    const core::GroupElement& g = powers[0];
    const core::GroupElement& g_alpha = powers[1];

    const auto digestAt = [&](size_t node_id) -> const core::GroupElement& {
        return proof.node_digests[node_id - 1];
    };
    const auto witnessAt = [&](size_t child_id) -> const core::GroupElement& {
        return proof.witnesses[child_id - 1];
    };
    const auto accumulatorAt = [&](size_t leaf_index) -> const core::GroupElement& {
        return leaf_index < params.num_sets ? proof.accumulators[leaf_index] : g;
    };

    std::function<bool(size_t, const core::GroupElement&)> verifySubtree;
    verifySubtree = [&](size_t subtree_root,
                         const core::GroupElement& trusted_digest) -> bool {
        size_t leaf_id = subtree_root;
        while (leaf_id < topology.num_leaves - 1) {
            leaf_id = 2 * leaf_id + 1;
        }
        const size_t leaf_index = leaf_id - (topology.num_leaves - 1);
        const mpz_class position = mpz_class(static_cast<unsigned long>(leaf_index + 1));
        const core::GroupElement leaf_factor = publicFactor(g_alpha, g, position);

        if (leaf_id == subtree_root) {
            return core::GroupElement::checkPairingEquality(
                trusted_digest, g, accumulatorAt(leaf_index), leaf_factor);
        }

        if (!core::GroupElement::checkPairingEquality(
                digestAt(leaf_id), g, accumulatorAt(leaf_index), leaf_factor)) {
            return false;
        }

        std::vector<size_t> path;
        for (size_t child = leaf_id; child != subtree_root; child = (child - 1) / 2) {
            path.push_back(child);
        }
        const std::vector<size_t> cover = ads::findMpc(topology, subtree_root, leaf_id);
        if (cover.size() != path.size()) {
            return false;
        }

        for (size_t child : path) {
            const size_t parent = (child - 1) / 2;
            const core::GroupElement& parent_digest =
                parent == subtree_root ? trusted_digest : digestAt(parent);
            const core::GroupElement child_factor = publicFactor(
                g_alpha, g, core::hashToField(digestAt(child), params.modulus));
            if (!core::GroupElement::checkPairingEquality(
                    parent_digest, g, witnessAt(child), child_factor)) {
                return false;
            }
        }

        for (size_t index = 0; index < path.size(); ++index) {
            const size_t child = path[index];
            const size_t sibling = cover[index];
            const core::GroupElement expected_witness = publicFactor(
                g_alpha, g, core::hashToField(digestAt(sibling), params.modulus));
            if (witnessAt(child) != expected_witness ||
                !verifySubtree(sibling, digestAt(sibling))) {
                return false;
            }
        }
        return true;
    };

    return verifySubtree(0, params.root_digest);
}

bool VSO_AIC::matchesAccumulators(
    const std::vector<core::GroupElement>& authenticated,
    const std::vector<core::GroupElement>& claimed,
    size_t expected_m) {
    if (authenticated.size() != expected_m || claimed.size() != expected_m) {
        return false;
    }
    for (size_t i = 0; i < expected_m; ++i) {
        if (!authenticated[i].isInitialized() || !claimed[i].isInitialized() ||
            authenticated[i].getParams() != claimed[i].getParams() ||
            authenticated[i] != claimed[i]) {
            return false;
        }
    }
    return true;
}

} // namespace vso
} // namespace ads_vso
