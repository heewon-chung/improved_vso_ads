#include "test_support.h"
#include "vso/vso_union.h"

#include <cassert>
#include <functional>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>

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
                         const vso::VSO_UnionProof& proof) {
    core::resetPairingCounters();
    assert(!vso::VSO_Union::verify(proof, params));
    assertCounters(0);
}

void testFullVsoUnionBindingAndLifetime() {
    ads_vso_test::Fixture fixture(4);
    const std::vector<std::vector<int>> sets = {{1, 2}, {2, 3}, {2, 4}};
    ads::MerkleTree tree = fixture.makeTree(sets);
    assert(tree.getTopology().num_leaves == 4);
    const ptt::PublicParams params = fixture.fullParams(tree);
    const vso::VSO_UnionProof proof = vso::VSO_Union::prove(tree, {1, 2, 3, 4}, params);
    core::resetPairingCounters();
    assert(vso::VSO_Union::verify(proof, params));
    assertCounters(21);

    auto short_q = proof;
    short_q.acc_proof.Q_hat_witnesses.pop_back();
    assertShapeRejected(params, short_q);
    auto long_q = proof;
    long_q.acc_proof.Q_hat_witnesses.push_back(proof.acc_proof.Q_hat_witnesses.back());
    assertShapeRejected(params, long_q);
    auto short_t = proof;
    short_t.acc_proof.T_hat_witnesses.pop_back();
    assertShapeRejected(params, short_t);
    auto long_t = proof;
    long_t.acc_proof.T_hat_witnesses.push_back(proof.acc_proof.T_hat_witnesses.back());
    assertShapeRejected(params, long_t);
    auto short_a = proof;
    short_a.acc_proof.acc_values.pop_back();
    assertShapeRejected(params, short_a);
    auto long_a = proof;
    long_a.acc_proof.acc_values.push_back(proof.acc_proof.acc_values.back());
    assertShapeRejected(params, long_a);

    core::PairingParams foreign_pairing(160, 512);
    const core::GroupElement foreign_element = foreign_pairing.getG1Generator();
    for (size_t i = 0; i < proof.acc_proof.Q_hat_witnesses.size(); ++i) {
        auto uninitialized = proof;
        uninitialized.acc_proof.Q_hat_witnesses[i] = core::GroupElement{};
        assertShapeRejected(params, uninitialized);
        auto foreign = proof;
        foreign.acc_proof.Q_hat_witnesses[i] = foreign_element;
        assertShapeRejected(params, foreign);
    }
    for (size_t i = 0; i < proof.acc_proof.T_hat_witnesses.size(); ++i) {
        auto uninitialized = proof;
        uninitialized.acc_proof.T_hat_witnesses[i] = core::GroupElement{};
        assertShapeRejected(params, uninitialized);
        auto foreign = proof;
        foreign.acc_proof.T_hat_witnesses[i] = foreign_element;
        assertShapeRejected(params, foreign);
    }
    for (size_t i = 0; i < proof.acc_proof.acc_values.size(); ++i) {
        auto uninitialized = proof;
        uninitialized.acc_proof.acc_values[i] = core::GroupElement{};
        assertShapeRejected(params, uninitialized);
        auto foreign = proof;
        foreign.acc_proof.acc_values[i] = foreign_element;
        assertShapeRejected(params, foreign);
    }

    auto proof_m_two = proof;
    proof_m_two.acc_proof.m = 2;
    assertShapeRejected(params, proof_m_two);
    auto proof_m_four = proof;
    proof_m_four.acc_proof.m = 4;
    assertShapeRejected(params, proof_m_four);

    auto null_pairing = params;
    null_pairing.pairing_params = nullptr;
    assertShapeRejected(null_pairing, proof);
    auto null_accumulator = params;
    null_accumulator.accumulator = nullptr;
    assertShapeRejected(null_accumulator, proof);

    core::PolyAccumulator foreign_accumulator(&foreign_pairing);
    foreign_accumulator.setup(4, 17);
    auto foreign_accumulator_params = params;
    foreign_accumulator_params.accumulator = &foreign_accumulator;
    assertShapeRejected(foreign_accumulator_params, proof);

    auto mismatched_modulus = params;
    mismatched_modulus.modulus += 1;
    assertShapeRejected(mismatched_modulus, proof);

    core::PairingParams moved_from_pairing(160, 512);
    core::PairingParams initialized_pairing(std::move(moved_from_pairing));
    auto uninitialized_pairing = params;
    uninitialized_pairing.pairing_params = &moved_from_pairing;
    assertShapeRejected(uninitialized_pairing, proof);

    auto changed_a = proof;
    changed_a.acc_proof.acc_values[0] *= fixture.pairing.getG1Generator();
    core::resetPairingCounters();
    assert(!vso::VSO_Union::verify(changed_a, params));
    assertCounters(14);

    const core::GroupElement g = fixture.pairing.getG1Generator();
    const ptt::PublicParams wrong_root(
        &fixture.pairing, &fixture.accumulator, params.root_digest * g, params.num_sets);
    core::resetPairingCounters();
    assert(!vso::VSO_Union::verify(proof, wrong_root));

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
    truncated_aic.aic_proof.node_digests.pop_back();
    assertShapeRejected(params, truncated_aic);
    auto uninitialized_aic_accumulator = proof;
    uninitialized_aic_accumulator.aic_proof.accumulators[0] = core::GroupElement{};
    assertShapeRejected(params, uninitialized_aic_accumulator);

    ads::MerkleTree other_tree = fixture.makeTree({{5, 6}, {6, 7}, {6, 8}});
    const ptt::PublicParams other_params = fixture.fullParams(other_tree);
    const vso::VSO_UnionProof other = vso::VSO_Union::prove(
        other_tree, {5, 6, 7, 8}, other_params);
    core::resetPairingCounters();
    assert(vso::VSO_Union::verify(other, other_params));
    assertCounters(21);
    auto valid_splice = proof;
    valid_splice.acc_proof = other.acc_proof;
    core::resetPairingCounters();
    assert(!vso::VSO_Union::verify(valid_splice, params));
    assertCounters(14);

    std::optional<vso::VSO_UnionProof> copied_proof;
    std::optional<ptt::PublicParams> copied_params;
    {
        ads::MerkleTree temporary = fixture.makeTree(sets);
        copied_params.emplace(fixture.fullParams(temporary));
        copied_proof.emplace(vso::VSO_Union::prove(
            temporary, {1, 2, 3, 4}, *copied_params));
    }
    core::resetPairingCounters();
    assert(vso::VSO_Union::verify(*copied_proof, *copied_params));
    assertCounters(21);

    const ptt::PublicParams single(&fixture.pairing, &fixture.accumulator,
                                   tree.getRootDigest(), 1);
    expectInvalid([&] { (void)vso::VSO_Union::prove(tree, {1, 2, 3, 4}, single); });
}

void testFiveSingletonFullCounter() {
    ads_vso_test::Fixture fixture(5);
    const std::vector<std::vector<int>> sets = {{1}, {2}, {3}, {4}, {5}};
    ads::MerkleTree tree = fixture.makeTree(sets);
    assert(tree.getTopology().num_leaves == 8);
    const ptt::PublicParams params = fixture.fullParams(tree);
    const auto proof = vso::VSO_Union::prove(tree, {1, 2, 3, 4, 5}, params);
    core::resetPairingCounters();
    assert(vso::VSO_Union::verify(proof, params));
    assertCounters(41);
}

} // namespace

int main() {
    testFullVsoUnionBindingAndLifetime();
    testFiveSingletonFullCounter();
    std::cout << "Full VSO Y-direct union tests passed\n";
    return 0;
}
