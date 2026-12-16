#ifndef ADS_VSO_TEST_SUPPORT_H
#define ADS_VSO_TEST_SUPPORT_H

#include "ads/merkle_tree.h"
#include "ptt/ptt_types.h"

#include <vector>

namespace ads_vso_test {

struct Fixture {
    ads_vso::core::PairingParams pairing;
    ads_vso::core::PolyAccumulator accumulator;
    mpz_class alpha;

    explicit Fixture(size_t max_degree = 64, const mpz_class& setup_alpha = 17)
        : pairing(160, 512), accumulator(&pairing), alpha(setup_alpha) {
        accumulator.setup(max_degree, alpha);
    }

    std::vector<std::vector<mpz_class>> asMpz(
        const std::vector<std::vector<int>>& sets) const {
        std::vector<std::vector<mpz_class>> result;
        result.reserve(sets.size());
        for (const auto& set : sets) {
            std::vector<mpz_class> values;
            values.reserve(set.size());
            for (int value : set) {
                values.emplace_back(value);
            }
            result.push_back(std::move(values));
        }
        return result;
    }

    ads_vso::ads::MerkleTree makeTree(const std::vector<std::vector<int>>& sets) {
        ads_vso::ads::MerkleTree tree(&accumulator);
        tree.buildFromSets(asMpz(sets), pairing.getGroupOrder(), alpha);
        return tree;
    }

    ads_vso::ptt::PublicParams fullParams(const ads_vso::ads::MerkleTree& tree) {
        return ads_vso::ptt::PublicParams(
            &pairing, &accumulator, tree.getRootDigest(), tree.getNumSets());
    }

    ads_vso::ptt::PublicParams accParams(size_t m) {
        const ads_vso::core::GroupElement root =
            ads_vso::core::GroupElement::identity(&pairing);
        return ads_vso::ptt::PublicParams(&pairing, &accumulator, root, m);
    }
};

} // namespace ads_vso_test

#endif // ADS_VSO_TEST_SUPPORT_H
