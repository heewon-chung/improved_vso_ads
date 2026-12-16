#include "test_support.h"
#include "ptt/ptt_union.h"

#include <cassert>
#include <functional>
#include <iostream>
#include <optional>
#include <stdexcept>

using namespace ads_vso;

namespace {

void expectInvalid(const std::function<void()>& action) {
    bool rejected = false;
    try {
        action();
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    assert(rejected);
}

void assertCounters(size_t terms) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == terms);
    assert(counters.pairing_apply_calls == terms);
    assert(counters.product_pairing_calls == 0);
}

void assertShapeRejected(const ptt::PublicParams& params,
                         const ptt::PTT_UnionProof& proof) {
    core::resetPairingCounters();
    assert(!ptt::PTT_Union::verify(proof, params));
    assertCounters(0);
}

void testFullPttUnionUsesPublicOnlyVerification() {
    ads_vso_test::Fixture fixture(4);
    const std::vector<std::vector<int>> sets = {{1, 2}, {2, 3}, {2, 4}};
    ads::MerkleTree tree = fixture.makeTree(sets);
    assert(tree.getTopology().num_leaves == 4);
    const ptt::PublicParams params = fixture.fullParams(tree);
    const ptt::PTT_UnionProof proof = ptt::PTT_Union::prove(
        tree, {1, 2, 3, 4}, params);
    core::resetPairingCounters();
    assert(ptt::PTT_Union::verify(proof, params));
    assertCounters(33);

    auto malformed = proof;
    malformed.acc_proof.acc_values.pop_back();
    assertShapeRejected(params, malformed);
    auto malformed_membership = proof;
    malformed_membership.acc_proof.membership_witnesses[0] = core::GroupElement{};
    assertShapeRejected(params, malformed_membership);

    std::optional<ptt::PTT_UnionProof> copied_proof;
    std::optional<ptt::PublicParams> copied_params;
    {
        ads::MerkleTree temporary = fixture.makeTree(sets);
        copied_params.emplace(fixture.fullParams(temporary));
        copied_proof.emplace(ptt::PTT_Union::prove(
            temporary, {1, 2, 3, 4}, *copied_params));
    }
    core::resetPairingCounters();
    assert(ptt::PTT_Union::verify(*copied_proof, *copied_params));
    assertCounters(33);

    const core::GroupElement g = fixture.pairing.getG1Generator();
    const ptt::PublicParams wrong_root(
        &fixture.pairing, &fixture.accumulator, params.root_digest * g, params.num_sets);
    core::resetPairingCounters();
    assert(!ptt::PTT_Union::verify(proof, wrong_root));

    const ptt::PublicParams wrong_m_four(
        &fixture.pairing, &fixture.accumulator, params.root_digest, 4);
    assertShapeRejected(wrong_m_four, proof);
    const ptt::PublicParams wrong_m_one(
        &fixture.pairing, &fixture.accumulator, params.root_digest, 1);
    assertShapeRejected(wrong_m_one, proof);
    auto zero_sets = params;
    zero_sets.num_sets = 0;
    assertShapeRejected(zero_sets, proof);

    auto truncated_aic = proof;
    truncated_aic.aic_proof.paths.back().delta.pop_back();
    assertShapeRejected(params, truncated_aic);
    auto uninitialized_aic_accumulator = proof;
    uninitialized_aic_accumulator.aic_proof.accumulators[0] = core::GroupElement{};
    assertShapeRejected(params, uninitialized_aic_accumulator);

    ads::MerkleTree other_tree = fixture.makeTree({{5, 6}, {6, 7}, {6, 8}});
    const ptt::PublicParams other_params = fixture.fullParams(other_tree);
    const ptt::PTT_UnionProof other = ptt::PTT_Union::prove(
        other_tree, {5, 6, 7, 8}, other_params);
    core::resetPairingCounters();
    assert(ptt::PTT_Union::verify(other, other_params));
    assertCounters(33);
    auto spliced = proof;
    spliced.acc_proof = other.acc_proof;
    core::resetPairingCounters();
    assert(!ptt::PTT_Union::verify(spliced, params));
    assertCounters(18);

    const ptt::PublicParams single(&fixture.pairing, &fixture.accumulator,
                                   tree.getRootDigest(), 1);
    expectInvalid([&] { (void)ptt::PTT_Union::prove(tree, {1, 2, 3, 4}, single); });
}

void testFiveSingletonFullCounter() {
    ads_vso_test::Fixture fixture(5);
    const std::vector<std::vector<int>> sets = {{1}, {2}, {3}, {4}, {5}};
    ads::MerkleTree tree = fixture.makeTree(sets);
    assert(tree.getTopology().num_leaves == 8);
    const ptt::PublicParams params = fixture.fullParams(tree);
    const auto proof = ptt::PTT_Union::prove(tree, {1, 2, 3, 4, 5}, params);
    core::resetPairingCounters();
    assert(ptt::PTT_Union::verify(proof, params));
    assertCounters(62);
}

} // namespace

int main() {
    testFullPttUnionUsesPublicOnlyVerification();
    testFiveSingletonFullCounter();
    std::cout << "Full PTT union tests passed\n";
    return 0;
}
