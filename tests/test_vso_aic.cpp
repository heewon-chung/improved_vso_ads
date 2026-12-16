#include "test_support.h"
#include "vso/vso_aic.h"

#include <cassert>
#include <iostream>
#include <optional>

using namespace ads_vso;

namespace {

std::vector<std::vector<int>> setsFor(size_t m) {
    std::vector<std::vector<int>> sets;
    for (size_t k = 0; k < m; ++k) {
        sets.push_back({static_cast<int>(10 + 3 * k), static_cast<int>(11 + 3 * k)});
    }
    return sets;
}

void assertCounter(size_t expected) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == expected);
    assert(counters.pairing_apply_calls == expected);
    assert(counters.product_pairing_calls == 0);
}

void testHonestCounts() {
    for (const auto [m, expected] : {std::pair<size_t, size_t>{2, 6}, {3, 14},
                                     {4, 14}, {5, 30}}) {
        ads_vso_test::Fixture fixture;
        ads::MerkleTree tree = fixture.makeTree(setsFor(m));
        ptt::PublicParams params = fixture.fullParams(tree);
        const vso::VSO_AICProof proof = vso::VSO_AIC::prove(tree, params);
        assert(proof.node_digests.size() == 2 * tree.getTopology().num_leaves - 2);
        assert(proof.witnesses.size() == 2 * tree.getTopology().num_leaves - 2);
        assert(proof.accumulators.size() == m);
        const auto& powers = params.accumulator->getPublicParams();
        for (size_t node_id = 1; node_id < tree.getTopology().total_nodes; ++node_id) {
            assert(proof.node_digests[node_id - 1] == tree.getNode(node_id)->digest);
            const size_t sibling_id = node_id % 2 == 0 ? node_id - 1 : node_id + 1;
            const core::GroupElement expected = powers[1] * powers[0].pow(
                core::hashToField(tree.getNode(sibling_id)->digest, params.modulus));
            assert(proof.witnesses[node_id - 1] == expected);
        }
        for (size_t k = 0; k < m; ++k) {
            assert(proof.accumulators[k] == tree.getLeaf(k)->accumulator);
        }
        core::resetPairingCounters();
        assert(vso::VSO_AIC::verify(proof, params));
        assertCounter(expected);
    }
}

void testRecursionAndTampering() {
    ads_vso_test::Fixture fixture;
    ads::MerkleTree tree = fixture.makeTree(setsFor(3));
    ptt::PublicParams params = fixture.fullParams(tree);
    const vso::VSO_AICProof honest = vso::VSO_AIC::prove(tree, params);
    const core::GroupElement g = fixture.pairing.getG1Generator();
    core::PairingParams foreign_pairing(160, 512);
    const core::GroupElement foreign_element = foreign_pairing.getG1Generator();

    const auto reject = [&](const vso::VSO_AICProof& candidate) {
        core::resetPairingCounters();
        assert(!vso::VSO_AIC::verify(candidate, params));
        assertCounter(0);
    };

    auto changed_accumulator = honest;
    changed_accumulator.accumulators.back() *= g;
    core::resetPairingCounters();
    assert(!vso::VSO_AIC::verify(changed_accumulator, params));

    auto changed_internal = honest;
    changed_internal.node_digests[0] *= g;  // heap node 1
    core::resetPairingCounters();
    assert(!vso::VSO_AIC::verify(changed_internal, params));

    auto changed_late_subtree = honest;
    changed_late_subtree.node_digests[1] *= g;  // heap node 2
    core::resetPairingCounters();
    assert(!vso::VSO_AIC::verify(changed_late_subtree, params));

    auto changed_real_leaf = honest;
    changed_real_leaf.node_digests[4] *= g;  // heap node 5
    core::resetPairingCounters();
    assert(!vso::VSO_AIC::verify(changed_real_leaf, params));

    auto changed_padding_leaf = honest;
    changed_padding_leaf.node_digests[5] *= g;  // heap node 6
    core::resetPairingCounters();
    assert(!vso::VSO_AIC::verify(changed_padding_leaf, params));

    for (const size_t child_id : {size_t{1}, size_t{3}, size_t{5}}) {
        auto changed_witness = honest;
        changed_witness.witnesses[child_id - 1] *= g;
        core::resetPairingCounters();
        assert(!vso::VSO_AIC::verify(changed_witness, params));
    }

    auto short_node_digests = honest;
    short_node_digests.node_digests.pop_back();
    reject(short_node_digests);
    auto long_node_digests = honest;
    long_node_digests.node_digests.push_back(honest.node_digests.back());
    reject(long_node_digests);

    auto short_witnesses = honest;
    short_witnesses.witnesses.pop_back();
    reject(short_witnesses);
    auto long_witnesses = honest;
    long_witnesses.witnesses.push_back(honest.witnesses.back());
    reject(long_witnesses);

    auto missing_accumulator = honest;
    missing_accumulator.accumulators.pop_back();
    reject(missing_accumulator);
    auto extra_accumulator = honest;
    extra_accumulator.accumulators.push_back(honest.accumulators.back());
    reject(extra_accumulator);

    for (size_t i = 0; i < honest.node_digests.size(); ++i) {
        auto uninitialized = honest;
        uninitialized.node_digests[i] = core::GroupElement{};
        reject(uninitialized);

        auto foreign = honest;
        foreign.node_digests[i] = foreign_element;
        reject(foreign);
    }
    for (size_t i = 0; i < honest.witnesses.size(); ++i) {
        auto uninitialized = honest;
        uninitialized.witnesses[i] = core::GroupElement{};
        reject(uninitialized);

        auto foreign = honest;
        foreign.witnesses[i] = foreign_element;
        reject(foreign);
    }
    for (size_t i = 0; i < honest.accumulators.size(); ++i) {
        auto uninitialized = honest;
        uninitialized.accumulators[i] = core::GroupElement{};
        reject(uninitialized);

        auto foreign = honest;
        foreign.accumulators[i] = foreign_element;
        reject(foreign);
    }

    const ptt::PublicParams different_root(
        &fixture.pairing, &fixture.accumulator, params.root_digest * g, params.num_sets);
    assert(!vso::VSO_AIC::verify(honest, different_root));
}

void testTreeDestructionDoesNotAffectVerification() {
    ads_vso_test::Fixture fixture;
    std::optional<vso::VSO_AICProof> proof;
    std::optional<ptt::PublicParams> params;
    {
        ads::MerkleTree tree = fixture.makeTree(setsFor(3));
        params.emplace(fixture.fullParams(tree));
        proof.emplace(vso::VSO_AIC::prove(tree, *params));
    }
    core::resetPairingCounters();
    assert(vso::VSO_AIC::verify(*proof, *params));
    assertCounter(14);
}

} // namespace

int main() {
    testHonestCounts();
    testRecursionAndTampering();
    testTreeDestructionDoesNotAffectVerification();
    std::cout << "VSO AIC Group A tests passed\n";
    return 0;
}
