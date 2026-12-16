#include "test_support.h"
#include "ptt/ptt_acc_union.h"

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

void assertCounter(size_t n, size_t m) {
    const core::PairingCounters counters = core::getPairingCounters();
    const size_t expected = n + 3 * m + 2;
    assert(counters.pairing_terms == expected);
    assert(counters.pairing_apply_calls == expected);
    assert(counters.product_pairing_calls == 0);
}

void assertValid(const ptt::PublicParams& params,
                 const ptt::PTT_ACC_UnionProof& proof) {
    core::resetPairingCounters();
    assert(ptt::PTT_ACC_Union::verify(params, proof));
    assertCounter(proof.union_set.size(), proof.m);
}

void testHonestAndPreauthenticatedCases() {
    ads_vso_test::Fixture fixture(16);
    const ptt::PublicParams params = fixture.accParams(2);
    const std::vector<std::vector<int>> sets = {{1, 2}, {2, 3}};
    const auto ordinary = ptt::PTT_ACC_Union::prove(params, sets, {1, 2, 3});
    assert(ordinary.gcd_acc == fixture.pairing.getG1Generator());
    assertValid(params, ordinary);

    const mpz_class r = fixture.pairing.getGroupOrder();
    std::vector<core::GroupElement> supplied;
    for (const auto& set : sets) {
        std::vector<mpz_class> normalized;
        for (int value : set) normalized.emplace_back(value);
        supplied.push_back(params.accumulator->accumulate(
            core::Polynomial::fromSet(normalized, r)));
    }
    const auto preauthenticated = ptt::PTT_ACC_Union::prove(
        params, sets, {1, 2, 3}, supplied);
    assert(preauthenticated.acc_values == supplied);
    assertValid(params, preauthenticated);

    const auto all_empty = ptt::PTT_ACC_Union::prove(params, {{}, {}}, {});
    assertValid(params, all_empty);
    expectInvalid([&] {
        (void)ptt::PTT_ACC_Union::prove(params, {{1}, {2}}, {1});
    });
}

void testBoundedFiveSingletonRegression() {
    ads_vso_test::Fixture fixture(5);
    const ptt::PublicParams params = fixture.accParams(5);
    const mpz_class r = fixture.pairing.getGroupOrder();
    const std::vector<std::vector<int>> sets = {{1}, {2}, {3}, {4}, {5}};
    const std::vector<int> union_set = {1, 2, 3, 4, 5};
    const auto proof = ptt::PTT_ACC_Union::prove(params, sets, union_set);

    const core::Polynomial y = core::Polynomial::fromSet(
        {mpz_class(1), mpz_class(2), mpz_class(3), mpz_class(4), mpz_class(5)}, r);
    std::vector<core::Polynomial> quotients;
    quotients.reserve(sets.size());
    for (int value = 1; value <= 5; ++value) {
        core::Polynomial quotient = core::Polynomial::zero(r);
        core::Polynomial remainder = core::Polynomial::zero(r);
        core::Polynomial::divide(
            y, core::Polynomial::fromSet({mpz_class(value)}, r), quotient, remainder);
        assert(remainder.isZero());
        quotients.push_back(std::move(quotient));
    }
    core::Polynomial gcd;
    std::vector<core::Polynomial> bounded;
    core::Polynomial::multiBezoutBoundedToOne(quotients, gcd, bounded);
    assert(gcd == core::Polynomial::constant(1, r));
    for (size_t i = 0; i < bounded.size(); ++i) {
        assert(quotients[i].degree() <= params.accumulator->getMaxDegree());
        assert(bounded[i].isZero() || bounded[i].degree() <= params.accumulator->getMaxDegree());
        assert(proof.omega_dot[i] == params.accumulator->accumulate(quotients[i]));
        assert(proof.omega_ddot[i] == params.accumulator->accumulate(bounded[i]));
    }
    assertValid(params, proof);
    assertCounter(5, 5);
}

void testMalformedProofDoesNotDispatchPairings() {
    ads_vso_test::Fixture fixture;
    const ptt::PublicParams params = fixture.accParams(2);
    auto proof = ptt::PTT_ACC_Union::prove(params, {{1}, {2}}, {1, 2});
    proof.element_set_indices[0] = proof.m;
    core::resetPairingCounters();
    assert(!ptt::PTT_ACC_Union::verify(params, proof));
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == 0 && counters.pairing_apply_calls == 0);
}

} // namespace

int main() {
    testHonestAndPreauthenticatedCases();
    testBoundedFiveSingletonRegression();
    testMalformedProofDoesNotDispatchPairings();
    std::cout << "PTT union ACC bounded-Bézout tests passed\n";
    return 0;
}
