#include "test_support.h"
#include "ptt/ptt_intersection.h"
#include "vso/vso_intersection.h"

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

void assertCounters(size_t terms, size_t applies, size_t products) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == terms);
    assert(counters.pairing_apply_calls == applies);
    assert(counters.product_pairing_calls == products);
}

void testFullIntersectionAndBinding() {
    ads_vso_test::Fixture fixture;
    const std::vector<std::vector<int>> sets = {{1, 2}, {2, 3}, {2, 4}};
    ads::MerkleTree tree = fixture.makeTree(sets);
    const ptt::PublicParams params = fixture.fullParams(tree);

    const ptt::PTT_IntersectionProof ptt_proof = ptt::PTT_Intersection::prove(tree, {2}, params);
    core::resetPairingCounters();
    assert(ptt::PTT_Intersection::verify(ptt_proof, params));
    assertCounters(28, 28, 0); // 18 AIC + 10 ACC

    const vso::VSO_IntersectionProof vso_proof = vso::VSO_Intersection::prove(tree, {2}, params);
    assert(vso_proof.aic_proof.accumulators.size() == vso_proof.acc_proof.acc_values.size());
    for (size_t i = 0; i < vso_proof.acc_proof.acc_values.size(); ++i) {
        assert(vso_proof.aic_proof.accumulators[i] == vso_proof.acc_proof.acc_values[i]);
    }
    core::resetPairingCounters();
    assert(vso::VSO_Intersection::verify(vso_proof, params));
    assertCounters(16, 16, 0); // 14 AIC + 2 ACC

    const core::GroupElement g = fixture.pairing.getG1Generator();
    const auto reject_ptt_zero = [&](const ptt::PTT_IntersectionProof& candidate,
                                     const ptt::PublicParams& context) {
        core::resetPairingCounters();
        assert(!ptt::PTT_Intersection::verify(candidate, context));
        assertCounters(0, 0, 0);
    };
    const auto reject_vso_zero = [&](const vso::VSO_IntersectionProof& candidate,
                                     const ptt::PublicParams& context) {
        core::resetPairingCounters();
        assert(!vso::VSO_Intersection::verify(candidate, context));
        assertCounters(0, 0, 0);
    };

    std::optional<ptt::PTT_IntersectionProof> copied_ptt_proof;
    std::optional<ptt::PublicParams> copied_ptt_params;
    {
        ads::MerkleTree temporary = fixture.makeTree(sets);
        copied_ptt_params.emplace(fixture.fullParams(temporary));
        copied_ptt_proof.emplace(ptt::PTT_Intersection::prove(
            temporary, {2}, *copied_ptt_params));
    }
    core::resetPairingCounters();
    assert(ptt::PTT_Intersection::verify(*copied_ptt_proof, *copied_ptt_params));
    assertCounters(28, 28, 0);

    std::optional<vso::VSO_IntersectionProof> copied_vso_proof;
    std::optional<ptt::PublicParams> copied_vso_params;
    {
        ads::MerkleTree temporary = fixture.makeTree(sets);
        copied_vso_params.emplace(fixture.fullParams(temporary));
        copied_vso_proof.emplace(vso::VSO_Intersection::prove(
            temporary, {2}, *copied_vso_params));
    }
    core::resetPairingCounters();
    assert(vso::VSO_Intersection::verify(*copied_vso_proof, *copied_vso_params));
    assertCounters(16, 16, 0);

    const ptt::PublicParams ptt_wrong_root(
        &fixture.pairing, &fixture.accumulator, params.root_digest * g, params.num_sets);
    core::resetPairingCounters();
    assert(!ptt::PTT_Intersection::verify(ptt_proof, ptt_wrong_root));
    const ptt::PublicParams vso_wrong_root(
        &fixture.pairing, &fixture.accumulator, params.root_digest * g, params.num_sets);
    core::resetPairingCounters();
    assert(!vso::VSO_Intersection::verify(vso_proof, vso_wrong_root));

    const ptt::PublicParams wrong_m_four(
        &fixture.pairing, &fixture.accumulator, params.root_digest, 4);
    reject_ptt_zero(ptt_proof, wrong_m_four);
    reject_vso_zero(vso_proof, wrong_m_four);
    const ptt::PublicParams wrong_m_one(
        &fixture.pairing, &fixture.accumulator, params.root_digest, 1);
    reject_ptt_zero(ptt_proof, wrong_m_one);
    reject_vso_zero(vso_proof, wrong_m_one);
    auto zero_sets = params;
    zero_sets.num_sets = 0;
    reject_ptt_zero(ptt_proof, zero_sets);
    reject_vso_zero(vso_proof, zero_sets);

    auto truncated_ptt_aic = ptt_proof;
    truncated_ptt_aic.aic_proof.paths.back().delta.pop_back();
    reject_ptt_zero(truncated_ptt_aic, params);
    auto uninitialized_ptt_aic = ptt_proof;
    uninitialized_ptt_aic.aic_proof.accumulators[0] = core::GroupElement{};
    reject_ptt_zero(uninitialized_ptt_aic, params);

    auto truncated_vso_aic = vso_proof;
    truncated_vso_aic.aic_proof.node_digests.pop_back();
    reject_vso_zero(truncated_vso_aic, params);
    auto uninitialized_vso_aic = vso_proof;
    uninitialized_vso_aic.aic_proof.accumulators[0] = core::GroupElement{};
    reject_vso_zero(uninitialized_vso_aic, params);

    ads::MerkleTree other_tree = fixture.makeTree({{5, 6}, {6, 7}, {6, 8}});
    const ptt::PublicParams other_params = fixture.fullParams(other_tree);
    const ptt::PTT_IntersectionProof other = ptt::PTT_Intersection::prove(other_tree, {6}, other_params);
    core::resetPairingCounters();
    assert(ptt::PTT_Intersection::verify(other, other_params));
    assertCounters(28, 28, 0);
    auto spliced = ptt_proof;
    spliced.acc_proof = other.acc_proof;
    core::resetPairingCounters();
    assert(!ptt::PTT_Intersection::verify(spliced, params));
    assertCounters(18, 18, 0);

    const vso::VSO_IntersectionProof other_vso =
        vso::VSO_Intersection::prove(other_tree, {6}, other_params);
    core::resetPairingCounters();
    assert(vso::VSO_Intersection::verify(other_vso, other_params));
    assertCounters(16, 16, 0);
    auto vso_spliced = vso_proof;
    vso_spliced.acc_proof = other_vso.acc_proof;
    core::resetPairingCounters();
    assert(!vso::VSO_Intersection::verify(vso_spliced, params));
    assertCounters(14, 14, 0);

    const ptt::PublicParams wrong_m(&fixture.pairing, &fixture.accumulator,
                                    tree.getRootDigest(), 1);
    expectInvalid([&] { (void)ptt::PTT_Intersection::prove(tree, {2}, wrong_m); });
    expectInvalid([&] { (void)vso::VSO_Intersection::prove(tree, {2}, wrong_m); });
}

void testValidAccSpliceRejectsAfterAic() {
    ads_vso_test::Fixture fixture;
    const std::vector<std::vector<int>> authenticated_sets = {{1, 2}, {2, 3}, {2, 4}};
    ads::MerkleTree tree = fixture.makeTree(authenticated_sets);
    const ptt::PublicParams params = fixture.fullParams(tree);

    const ptt::PTT_IntersectionProof ptt_full = ptt::PTT_Intersection::prove(tree, {2}, params);
    const vso::VSO_IntersectionProof vso_full = vso::VSO_Intersection::prove(tree, {2}, params);
    const std::vector<std::vector<int>> other_sets = {{5, 6}, {6, 7}, {6, 8}};

    // These ACC proofs are valid under the same trusted public context, but
    // authenticate a different collection. Full verification must first
    // complete AIC, then reject their accumulator binding before ACC pairings.
    const ptt::PTT_ACC_IntersectionProof valid_other_ptt =
        ptt::PTT_ACC_Intersection::prove(params, other_sets, {6});
    assert(ptt::PTT_ACC_Intersection::verify(params, valid_other_ptt));
    auto ptt_spliced = ptt_full;
    ptt_spliced.acc_proof = valid_other_ptt;
    core::resetPairingCounters();
    assert(!ptt::PTT_Intersection::verify(ptt_spliced, params));
    assertCounters(18, 18, 0);

    const vso::VSO_ACC_IntersectionProof valid_other_vso =
        vso::VSO_ACC_Intersection::prove(params, other_sets, {6});
    assert(vso::VSO_ACC_Intersection::verify(params, valid_other_vso));
    auto vso_spliced = vso_full;
    vso_spliced.acc_proof = valid_other_vso;
    core::resetPairingCounters();
    assert(!vso::VSO_Intersection::verify(vso_spliced, params));
    assertCounters(14, 14, 0);
}

} // namespace

int main() {
    testFullIntersectionAndBinding();
    testValidAccSpliceRejectsAfterAic();
    std::cout << "Full intersection Group A tests passed\n";
    return 0;
}
