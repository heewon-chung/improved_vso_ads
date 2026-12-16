#include "test_support.h"
#include "ptt/ptt_aic.h"

#include <cassert>
#include <iostream>
#include <optional>
#include <set>
#include <utility>

using namespace ads_vso;

namespace {

std::vector<std::vector<int>> setsFor(size_t m) {
    std::vector<std::vector<int>> sets;
    for (size_t k = 0; k < m; ++k) {
        sets.push_back({static_cast<int>(20 + 3 * k), static_cast<int>(21 + 3 * k)});
    }
    return sets;
}

void assertCounter(size_t expected) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == expected);
    assert(counters.pairing_apply_calls == expected);
    assert(counters.product_pairing_calls == 0);
}

void testHonestCountsAndPaths() {
    for (const auto [m, expected] : {std::pair<size_t, size_t>{2, 8}, {3, 18},
                                     {4, 24}, {5, 40}}) {
        ads_vso_test::Fixture fixture;
        ads::MerkleTree tree = fixture.makeTree(setsFor(m));
        ptt::PublicParams params = fixture.fullParams(tree);
        const ptt::PTT_AICProof proof = ptt::PTT_AIC::prove(tree, params);
        assert(proof.paths.size() == m && proof.accumulators.size() == m);
        for (size_t k = 0; k < m; ++k) {
            assert(proof.paths[k].leaf_index == k);
            assert(proof.paths[k].delta.size() == tree.getTopology().depth);
            assert(proof.paths[k].omega.size() == tree.getTopology().depth);
        }
        core::resetPairingCounters();
        assert(ptt::PTT_AIC::verify(proof, params));
        assertCounter(expected);
    }
}

void assertExactPaths(const ads::MerkleTree& tree,
                      const ptt::PublicParams& params,
                      const ptt::PTT_AICProof& proof) {
    const std::vector<std::vector<size_t>> child_ids = {
        {3, 1}, {4, 1}, {5, 2}, {6, 2}};
    const std::vector<std::vector<size_t>> sibling_ids = {
        {4, 2}, {3, 2}, {6, 1}, {5, 1}};
    const auto& powers = params.accumulator->getPublicParams();
    size_t total_omega = 0;
    std::set<size_t> distinct_children;
    for (size_t k = 0; k < child_ids.size(); ++k) {
        assert(proof.paths[k].leaf_index == k);
        assert(proof.paths[k].delta.size() == child_ids[k].size());
        assert(proof.paths[k].omega.size() == sibling_ids[k].size());
        total_omega += proof.paths[k].omega.size();
        for (size_t j = 0; j < child_ids[k].size(); ++j) {
            distinct_children.insert(child_ids[k][j]);
            assert(proof.paths[k].delta[j] == tree.getNode(child_ids[k][j])->digest);
            const core::GroupElement expected = powers[1] * powers[0].pow(
                core::hashToField(tree.getNode(sibling_ids[k][j])->digest,
                                  params.modulus));
            assert(proof.paths[k].omega[j] == expected);
        }
        assert(proof.accumulators[k] == tree.getLeaf(k)->accumulator);
    }
    assert(distinct_children.size() == 6);
    assert(total_omega == 8);
}

void testExactPathsAndPerInvocationCache() {
    ads_vso_test::Fixture fixture;
    const std::vector<std::vector<int>> first_sets = setsFor(4);
    std::vector<std::vector<int>> second_sets = first_sets;
    for (auto& set : second_sets) {
        for (int& value : set) {
            value += 100;
        }
    }

    ads::MerkleTree first_tree = fixture.makeTree(first_sets);
    ptt::PublicParams first_params = fixture.fullParams(first_tree);
    ptt::PTT_AICProof first_proof = ptt::PTT_AIC::prove(first_tree, first_params);
    assertExactPaths(first_tree, first_params, first_proof);

    ads::MerkleTree second_tree = fixture.makeTree(second_sets);
    ptt::PublicParams second_params = fixture.fullParams(second_tree);
    const ptt::PTT_AICProof second_proof = ptt::PTT_AIC::prove(second_tree, second_params);
    assertExactPaths(second_tree, second_params, second_proof);
    assert(first_tree.getRootDigest() != second_tree.getRootDigest());

    core::resetPairingCounters();
    assert(ptt::PTT_AIC::verify(second_proof, second_params));
    assertCounter(24);
    core::resetPairingCounters();
    assert(ptt::PTT_AIC::verify(first_proof, first_params));
    assertCounter(24);

    const core::GroupElement first_repeated_other = first_proof.paths[1].omega[1];
    const core::GroupElement second_saved = second_proof.paths[0].omega[1];
    first_proof.paths[0].omega[1] *= fixture.pairing.getG1Generator();
    assert(first_proof.paths[1].omega[1] == first_repeated_other);
    assert(second_proof.paths[0].omega[1] == second_saved);
}

void testMalformedPathsAndTreeDestruction() {
    ads_vso_test::Fixture fixture;
    ads::MerkleTree tree = fixture.makeTree(setsFor(3));
    ptt::PublicParams params = fixture.fullParams(tree);
    const ptt::PTT_AICProof honest = ptt::PTT_AIC::prove(tree, params);
    const core::GroupElement g = fixture.pairing.getG1Generator();
    core::PairingParams foreign_pairing(160, 512);
    const core::GroupElement foreign_element = foreign_pairing.getG1Generator();

    const auto reject = [&](const ptt::PTT_AICProof& candidate) {
        core::resetPairingCounters();
        assert(!ptt::PTT_AIC::verify(candidate, params));
        assertCounter(0);
    };

    auto reordered = honest;
    reordered.paths[0].leaf_index = 1;
    reject(reordered);

    auto duplicate_index = honest;
    duplicate_index.paths[1].leaf_index = duplicate_index.paths[0].leaf_index;
    reject(duplicate_index);

    auto out_of_range_index = honest;
    out_of_range_index.paths[0].leaf_index = 3;
    reject(out_of_range_index);

    auto swapped_paths = honest;
    std::swap(swapped_paths.paths[0], swapped_paths.paths[1]);
    reject(swapped_paths);

    for (size_t k = 0; k < honest.paths.size(); ++k) {
        auto short_delta = honest;
        short_delta.paths[k].delta.pop_back();
        reject(short_delta);

        auto long_delta = honest;
        long_delta.paths[k].delta.push_back(honest.paths[k].delta.back());
        reject(long_delta);

        auto short_omega = honest;
        short_omega.paths[k].omega.pop_back();
        reject(short_omega);

        auto long_omega = honest;
        long_omega.paths[k].omega.push_back(honest.paths[k].omega.back());
        reject(long_omega);
    }

    auto truncated = honest;
    truncated.paths.pop_back();
    reject(truncated);

    auto extra_path = honest;
    extra_path.paths.push_back(honest.paths.back());
    reject(extra_path);

    auto missing_accumulator = honest;
    missing_accumulator.accumulators.pop_back();
    reject(missing_accumulator);

    auto extra_accumulator = honest;
    extra_accumulator.accumulators.push_back(honest.accumulators.back());
    reject(extra_accumulator);

    for (size_t k = 0; k < honest.accumulators.size(); ++k) {
        auto uninitialized = honest;
        uninitialized.accumulators[k] = core::GroupElement{};
        reject(uninitialized);

        auto foreign = honest;
        foreign.accumulators[k] = foreign_element;
        reject(foreign);
    }
    for (size_t k = 0; k < honest.paths.size(); ++k) {
        for (size_t j = 0; j < honest.paths[k].delta.size(); ++j) {
            auto uninitialized = honest;
            uninitialized.paths[k].delta[j] = core::GroupElement{};
            reject(uninitialized);

            auto foreign = honest;
            foreign.paths[k].delta[j] = foreign_element;
            reject(foreign);
        }
        for (size_t j = 0; j < honest.paths[k].omega.size(); ++j) {
            auto uninitialized = honest;
            uninitialized.paths[k].omega[j] = core::GroupElement{};
            reject(uninitialized);

            auto foreign = honest;
            foreign.paths[k].omega[j] = foreign_element;
            reject(foreign);
        }
    }

    auto changed = honest;
    changed.paths[0].omega[0] *= g;
    core::resetPairingCounters();
    assert(!ptt::PTT_AIC::verify(changed, params));

    auto changed_last_accumulator = honest;
    changed_last_accumulator.accumulators.back() *= g;
    core::resetPairingCounters();
    assert(!ptt::PTT_AIC::verify(changed_last_accumulator, params));

    auto changed_last_delta = honest;
    changed_last_delta.paths.back().delta[0] *= g;
    core::resetPairingCounters();
    assert(!ptt::PTT_AIC::verify(changed_last_delta, params));

    std::optional<ptt::PTT_AICProof> copied;
    std::optional<ptt::PublicParams> copied_params;
    {
        ads::MerkleTree temporary = fixture.makeTree(setsFor(3));
        copied_params.emplace(fixture.fullParams(temporary));
        copied.emplace(ptt::PTT_AIC::prove(temporary, *copied_params));
    }
    core::resetPairingCounters();
    assert(ptt::PTT_AIC::verify(*copied, *copied_params));
    assertCounter(18);

    const ptt::PublicParams different_root(
        &fixture.pairing, &fixture.accumulator,
        params.root_digest * fixture.pairing.getG1Generator(), params.num_sets);
    assert(!ptt::PTT_AIC::verify(honest, different_root));
}

} // namespace

int main() {
    testHonestCountsAndPaths();
    testExactPathsAndPerInvocationCache();
    testMalformedPathsAndTreeDestruction();
    std::cout << "PTT AIC Group A tests passed\n";
    return 0;
}
