#include "test_support.h"
#include "ptt/ptt_acc_intersection.h"
#include "ptt/ptt_intersection.h"

#include <cassert>
#include <functional>
#include <iostream>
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

void assertCounter(size_t m) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == 3 * m + 1);
    assert(counters.pairing_apply_calls == 3 * m + 1);
    assert(counters.product_pairing_calls == 0);
}

void assertValid(const ptt::PublicParams& params,
                 const ptt::PTT_ACC_IntersectionProof& proof) {
    core::resetPairingCounters();
    assert(ptt::PTT_ACC_Intersection::verify(params, proof));
    assertCounter(proof.m);
}

std::vector<std::vector<int>> complementSets() {
    std::vector<std::vector<int>> sets;
    sets.reserve(5);
    for (int omitted = 1; omitted <= 5; ++omitted) {
        std::vector<int> set;
        for (int value = 1; value <= 5; ++value) {
            if (value != omitted) {
                set.push_back(value);
            }
        }
        sets.push_back(std::move(set));
    }
    return sets;
}

void testHonestAndEmptyCases() {
    ads_vso_test::Fixture fixture(16);
    const ptt::PublicParams params = fixture.accParams(2);
    for (const auto& test : std::vector<std::pair<std::vector<std::vector<int>>, std::vector<int>>>{
             {{{1, 2}, {2, 3}}, {2}},
             {{{1}, {2}}, {}},
             {{{1, 2}, {1, 2}}, {1, 2}},
             {{{}, {}}, {}}}) {
        assertValid(params, ptt::PTT_ACC_Intersection::prove(params, test.first, test.second));
    }
    expectInvalid([&] {
        (void)ptt::PTT_ACC_Intersection::prove(params, {{1, 2}, {2, 3}}, {});
    });
}

void testBoundedComplementRegressionAndFullWrapper() {
    ads_vso_test::Fixture fixture(5);
    const std::vector<std::vector<int>> sets = complementSets();
    const ptt::PublicParams acc_params = fixture.accParams(5);
    const mpz_class r = fixture.pairing.getGroupOrder();
    const auto proof = ptt::PTT_ACC_Intersection::prove(acc_params, sets, {});

    std::vector<core::Polynomial> differences;
    differences.reserve(sets.size());
    for (const auto& set : sets) {
        std::vector<mpz_class> values;
        values.reserve(set.size());
        for (int value : set) values.emplace_back(value);
        differences.push_back(core::Polynomial::fromSet(values, r));
    }
    core::Polynomial gcd;
    std::vector<core::Polynomial> bounded;
    core::Polynomial::multiBezoutBoundedToOne(differences, gcd, bounded);
    assert(gcd == core::Polynomial::constant(1, r));
    for (size_t i = 0; i < bounded.size(); ++i) {
        assert(differences[i].degree() <= acc_params.accumulator->getMaxDegree());
        assert(bounded[i].isZero() ||
               bounded[i].degree() <= acc_params.accumulator->getMaxDegree());
        assert(proof.omega_dot[i] == acc_params.accumulator->accumulate(differences[i]));
        assert(proof.omega_ddot[i] == acc_params.accumulator->accumulate(bounded[i]));
    }
    assertValid(acc_params, proof);
    assertCounter(5);

    ads::MerkleTree tree = fixture.makeTree(sets);
    assert(tree.getTopology().num_leaves == 8);
    const ptt::PublicParams full_params = fixture.fullParams(tree);
    const auto full_proof = ptt::PTT_Intersection::prove(tree, {}, full_params);
    core::resetPairingCounters();
    assert(ptt::PTT_Intersection::verify(full_proof, full_params));
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == 56);
    assert(counters.pairing_apply_calls == 56);
    assert(counters.product_pairing_calls == 0);
}

void testPreflightDoesNotDispatchPairings() {
    ads_vso_test::Fixture fixture;
    const ptt::PublicParams params = fixture.accParams(2);
    auto proof = ptt::PTT_ACC_Intersection::prove(params, {{1, 2}, {2, 3}}, {2});
    proof.omega_dot.pop_back();
    core::resetPairingCounters();
    assert(!ptt::PTT_ACC_Intersection::verify(params, proof));
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == 0 && counters.pairing_apply_calls == 0);
}

} // namespace

int main() {
    testHonestAndEmptyCases();
    testBoundedComplementRegressionAndFullWrapper();
    testPreflightDoesNotDispatchPairings();
    std::cout << "PTT intersection ACC bounded-Bézout tests passed\n";
    return 0;
}
