#include "test_support.h"
#include "vso/vso_acc_union.h"

#include <cassert>
#include <functional>
#include <iostream>
#include <set>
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

void assertValid(const ptt::PublicParams& params,
                 const vso::VSO_ACC_UnionProof& proof) {
    core::resetPairingCounters();
    assert(vso::VSO_ACC_Union::verify(params, proof));
    assertCounters(2 * proof.m + 1);
}

void assertShapeRejected(const ptt::PublicParams& params,
                         const vso::VSO_ACC_UnionProof& proof) {
    core::resetPairingCounters();
    assert(!vso::VSO_ACC_Union::verify(params, proof));
    assertCounters(0);
}

void testYDirectExampleAndHonestCases() {
    ads_vso_test::Fixture fixture(16);
    const ptt::PublicParams params = fixture.accParams(2);
    const mpz_class r = fixture.pairing.getGroupOrder();
    const core::GroupElement g = fixture.pairing.getG1Generator();

    const auto proof = vso::VSO_ACC_Union::prove(
        params, {{1, 2}, {2, 3}}, {1, 2, 3});
    assert(proof.m == 2);
    // pairingCount() is the protocol formula; measured deltas are checked separately.
    assert(proof.pairingCount() == 5);
    assert(proof.totalWitnesses() == 4);

    const core::Polynomial q0 = core::Polynomial::fromSet({mpz_class(3)}, r);
    const core::Polynomial q1 = core::Polynomial::fromSet({mpz_class(1)}, r);
    assert(proof.Q_hat_witnesses[0] == params.accumulator->accumulate(q0));
    assert(proof.Q_hat_witnesses[1] == params.accumulator->accumulate(q1));
    std::vector<core::Polynomial> quotients = {q0, q1};
    core::Polynomial gcd;
    std::vector<core::Polynomial> coefficients;
    core::Polynomial::multiBezoutBoundedToOne(quotients, gcd, coefficients);
    assert(gcd == core::Polynomial::constant(1, r));
    assert(quotients[0] * coefficients[0] + quotients[1] * coefficients[1] ==
           core::Polynomial::constant(1, r));
    assert(proof.T_hat_witnesses[0] == params.accumulator->accumulate(coefficients[0]));
    assert(proof.T_hat_witnesses[1] == params.accumulator->accumulate(coefficients[1]));
    assertValid(params, proof);

    const auto preauthenticated = vso::VSO_ACC_Union::prove(
        params, {{1, 2}, {2, 3}}, {1, 2, 3}, proof.acc_values);
    assert(preauthenticated.acc_values == proof.acc_values);
    assertValid(params, preauthenticated);

    const auto identical = vso::VSO_ACC_Union::prove(
        params, {{1, 2}, {1, 2}}, {1, 2});
    assert(identical.Q_hat_witnesses[0] == g);
    assert(identical.Q_hat_witnesses[1] == g);
    assert(identical.T_hat_witnesses[0] == g);
    assert(identical.T_hat_witnesses[1].isIdentity());
    assertValid(params, identical);

    for (const auto& test : std::vector<std::pair<std::vector<std::vector<int>>, std::vector<int>>>{
             {{{1}, {2}}, {1, 2}},
             {{{1, 2}, {1, 2, 3}}, {1, 2, 3}},
             {{{1}, {2, 3, 4}}, {1, 2, 3, 4}},
             {{{}, {2, 3}}, {2, 3}},
             {{{}, {}}, {}}}) {
        assertValid(params, vso::VSO_ACC_Union::prove(params, test.first, test.second));
    }

    const ptt::PublicParams singleton_params = fixture.accParams(1);
    const auto singleton = vso::VSO_ACC_Union::prove(
        singleton_params, {{1, 2}}, {1, 2});
    assertValid(singleton_params, singleton);

    expectInvalid([&] {
        (void)vso::VSO_ACC_Union::prove(params, {{1}, {2}}, {1});
    });
    expectInvalid([&] {
        (void)vso::VSO_ACC_Union::prove(params, {{1, 1}, {2}}, {1, 2});
    });
    expectInvalid([&] {
        (void)vso::VSO_ACC_Union::prove(params, {{1}, {2}}, {1, 1, 2});
    });

    ads_vso_test::Fixture small_fixture(2);
    const ptt::PublicParams small_params = small_fixture.accParams(3);
    expectInvalid([&] {
        (void)vso::VSO_ACC_Union::prove(small_params, {{1}, {2}, {3}}, {1, 2, 3});
    });
}

void testBoundedFiveSingletonRegression() {
    ads_vso_test::Fixture fixture(5);
    const ptt::PublicParams params = fixture.accParams(5);
    const mpz_class r = fixture.pairing.getGroupOrder();
    const std::vector<std::vector<int>> sets = {{1}, {2}, {3}, {4}, {5}};
    const std::vector<int> union_set = {1, 2, 3, 4, 5};

    const auto proof = vso::VSO_ACC_Union::prove(params, sets, union_set);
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
        assert(proof.Q_hat_witnesses[i] == params.accumulator->accumulate(quotients[i]));
        assert(proof.T_hat_witnesses[i] == params.accumulator->accumulate(bounded[i]));
    }
    assertValid(params, proof);
    assertCounters(11);
}

void testMalformedAndMathematicalRejections() {
    ads_vso_test::Fixture fixture(16);
    const ptt::PublicParams params = fixture.accParams(2);
    const auto proof = vso::VSO_ACC_Union::prove(params, {{1, 2}, {2, 3}}, {1, 2, 3});

    auto short_q = proof;
    short_q.Q_hat_witnesses.pop_back();
    assertShapeRejected(params, short_q);
    auto long_t = proof;
    long_t.T_hat_witnesses.push_back(proof.T_hat_witnesses.back());
    assertShapeRejected(params, long_t);
    auto short_a = proof;
    short_a.acc_values.pop_back();
    assertShapeRejected(params, short_a);
    auto wrong_m = proof;
    wrong_m.m = 3;
    assertShapeRejected(params, wrong_m);
    auto duplicate_answer = proof;
    duplicate_answer.union_set.push_back(duplicate_answer.union_set.front());
    assertShapeRejected(params, duplicate_answer);
    auto capacity_answer = proof;
    for (int value = 1000; value < 1014; ++value) {
        capacity_answer.union_set.emplace_back(value);
    }
    assertShapeRejected(params, capacity_answer);
    auto uninitialized_q = proof;
    uninitialized_q.Q_hat_witnesses[0] = core::GroupElement{};
    assertShapeRejected(params, uninitialized_q);

    core::PairingParams foreign_pairing(160, 512);
    const core::GroupElement foreign = foreign_pairing.getG1Generator();
    auto foreign_t = proof;
    foreign_t.T_hat_witnesses[0] = foreign;
    assertShapeRejected(params, foreign_t);
    auto foreign_a = proof;
    foreign_a.acc_values[0] = foreign;
    assertShapeRejected(params, foreign_a);

    auto changed_answer = proof;
    changed_answer.union_set[0] += 100;
    assert(!vso::VSO_ACC_Union::verify(params, changed_answer));
    auto missing_answer = proof;
    missing_answer.union_set.erase(missing_answer.union_set.begin());
    assert(!vso::VSO_ACC_Union::verify(params, missing_answer));
    auto inserted_answer = proof;
    inserted_answer.union_set.emplace_back(99);
    assert(!vso::VSO_ACC_Union::verify(params, inserted_answer));
    auto changed_q = proof;
    changed_q.Q_hat_witnesses[0] *= fixture.pairing.getG1Generator();
    assert(!vso::VSO_ACC_Union::verify(params, changed_q));
    auto changed_t = proof;
    changed_t.T_hat_witnesses[0] *= fixture.pairing.getG1Generator();
    assert(!vso::VSO_ACC_Union::verify(params, changed_t));
    auto changed_a = proof;
    changed_a.acc_values[0] *= fixture.pairing.getG1Generator();
    assert(!vso::VSO_ACC_Union::verify(params, changed_a));

    auto null_pairing = params;
    null_pairing.pairing_params = nullptr;
    assertShapeRejected(null_pairing, proof);
}

} // namespace

int main() {
    testYDirectExampleAndHonestCases();
    testBoundedFiveSingletonRegression();
    testMalformedAndMathematicalRejections();
    std::cout << "VSO Y-direct union ACC tests passed\n";
    return 0;
}
