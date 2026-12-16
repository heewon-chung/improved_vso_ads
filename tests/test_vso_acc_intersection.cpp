#include "test_support.h"
#include "vso/vso_acc_intersection.h"

#include <cassert>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <vector>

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

void assertCounters(size_t terms, size_t applies = 0, size_t products = 0) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == terms);
    assert(counters.pairing_apply_calls == applies);
    assert(counters.product_pairing_calls == products);
}

void assertAcceptsWithTwoPairings(const ptt::PublicParams& params,
                                  const vso::VSO_ACC_IntersectionProof& proof) {
    core::resetPairingCounters();
    assert(vso::VSO_ACC_Intersection::verify(params, proof));
    assertCounters(2, 2, 0);
}

void assertRejectsBeforePairing(const ptt::PublicParams& params,
                                const vso::VSO_ACC_IntersectionProof& proof) {
    core::resetPairingCounters();
    assert(!vso::VSO_ACC_Intersection::verify(params, proof));
    assertCounters(0, 0, 0);
}

void testHonestIntersectionShapes() {
    ads_vso_test::Fixture fixture;
    const mpz_class r = fixture.pairing.getGroupOrder();
    const ptt::PublicParams params = fixture.accParams(2);

    const auto overlap = vso::VSO_ACC_Intersection::prove(
        params, {{1, 2}, {2, 3}}, {2});
    assert(overlap.m == 2);
    assert(overlap.S_dot_coeffs.size() == 2);
    assert((overlap.S_dot_coeffs[0] == std::vector<mpz_class>{r - 1, 1}));
    assert((overlap.S_dot_coeffs[1] == std::vector<mpz_class>{r - 3, 1}));
    assert(overlap.coeffCount() == 4);
    assertAcceptsWithTwoPairings(params, overlap);

    const auto preauthenticated_overlap = vso::VSO_ACC_Intersection::prove(
        params, {{1, 2}, {2, 3}}, {2}, overlap.acc_values);
    assert(preauthenticated_overlap.S_dot_coeffs == overlap.S_dot_coeffs);
    assert(preauthenticated_overlap.intersection == overlap.intersection);
    assert(preauthenticated_overlap.acc_values == overlap.acc_values);
    assertAcceptsWithTwoPairings(params, preauthenticated_overlap);

    const auto disjoint = vso::VSO_ACC_Intersection::prove(params, {{1}, {2}}, {});
    assert(disjoint.intersection.empty());
    assertAcceptsWithTwoPairings(params, disjoint);

    const auto one_empty = vso::VSO_ACC_Intersection::prove(params, {{}, {7}}, {});
    assert(one_empty.intersection.empty());
    assertAcceptsWithTwoPairings(params, one_empty);

    const auto all_empty = vso::VSO_ACC_Intersection::prove(params, {{}, {}}, {});
    assert(all_empty.intersection.empty());
    assertAcceptsWithTwoPairings(params, all_empty);

    const auto identical = vso::VSO_ACC_Intersection::prove(
        params, {{4, 5}, {4, 5}}, {4, 5});
    assert((identical.S_dot_coeffs[0] == std::vector<mpz_class>{1}));
    assert((identical.S_dot_coeffs[1] == std::vector<mpz_class>{1}));
    assertAcceptsWithTwoPairings(params, identical);

    std::vector<int> degree_q_left;
    std::vector<int> degree_q_right;
    for (size_t i = 0; i < fixture.accumulator.getMaxDegree(); ++i) {
        degree_q_left.push_back(static_cast<int>(i));
        degree_q_right.push_back(static_cast<int>(1000 + i));
    }
    const auto degree_q = vso::VSO_ACC_Intersection::prove(
        params, {degree_q_left, degree_q_right}, {});
    assert(degree_q.S_dot_coeffs[0].size() - 1 == fixture.accumulator.getMaxDegree());
    assert(degree_q.S_dot_coeffs[1].size() - 1 == fixture.accumulator.getMaxDegree());
    assertAcceptsWithTwoPairings(params, degree_q);

    const ptt::PublicParams one_set_params = fixture.accParams(1);
    const auto one_set = vso::VSO_ACC_Intersection::prove(
        one_set_params, {{9, 10}}, {9, 10});
    assert(one_set.m == 1);
    assert((one_set.S_dot_coeffs[0] == std::vector<mpz_class>{1}));
    assertAcceptsWithTwoPairings(one_set_params, one_set);
}

void testProverValidation() {
    ads_vso_test::Fixture fixture;
    const ptt::PublicParams params = fixture.accParams(2);

    expectInvalid([&] {
        (void)vso::VSO_ACC_Intersection::prove(params, {{1}, {2}}, {1});
    });
    expectInvalid([&] {
        (void)vso::VSO_ACC_Intersection::prove(params, {{1, 1}, {1}}, {1});
    });
    expectInvalid([&] {
        (void)vso::VSO_ACC_Intersection::prove(params, {{1}, {1}}, {1, 1});
    });
    expectInvalid([&] {
        (void)vso::VSO_ACC_Intersection::prove(params, {{1}}, {1});
    });
}

void testVerifierShapeAndMathPreflight() {
    ads_vso_test::Fixture fixture;
    const mpz_class r = fixture.pairing.getGroupOrder();
    const size_t q = fixture.accumulator.getMaxDegree();
    const ptt::PublicParams params = fixture.accParams(2);
    const auto honest = vso::VSO_ACC_Intersection::prove(
        params, {{1, 2}, {2, 3}}, {2});

    auto wrong_m = honest;
    wrong_m.m = 3;
    assertRejectsBeforePairing(params, wrong_m);

    auto short_accumulators = honest;
    short_accumulators.acc_values.pop_back();
    assertRejectsBeforePairing(params, short_accumulators);

    auto short_coefficients = honest;
    short_coefficients.S_dot_coeffs.pop_back();
    assertRejectsBeforePairing(params, short_coefficients);

    auto duplicate_residue = honest;
    duplicate_residue.intersection = {2, 2 + r};
    assertRejectsBeforePairing(params, duplicate_residue);

    auto too_many_answer_values = honest;
    too_many_answer_values.intersection.clear();
    for (size_t i = 0; i <= q; ++i) {
        too_many_answer_values.intersection.emplace_back(static_cast<unsigned long>(i));
    }
    assertRejectsBeforePairing(params, too_many_answer_values);

    auto excessive_encoded_degree = honest;
    excessive_encoded_degree.S_dot_coeffs[0].assign(q + 2, 0);
    excessive_encoded_degree.S_dot_coeffs[0][0] = r - 1;
    excessive_encoded_degree.S_dot_coeffs[0][1] = 1;
    assertRejectsBeforePairing(params, excessive_encoded_degree);

    auto empty_coefficients = honest;
    empty_coefficients.S_dot_coeffs[0].clear();
    assertRejectsBeforePairing(params, empty_coefficients);

    auto zero_coefficients = honest;
    zero_coefficients.S_dot_coeffs[0] = {0, r};
    assertRejectsBeforePairing(params, zero_coefficients);

    auto nonconstant_gcd = honest;
    nonconstant_gcd.S_dot_coeffs[1] = nonconstant_gcd.S_dot_coeffs[0];
    assertRejectsBeforePairing(params, nonconstant_gcd);

    auto uninitialized_accumulator = honest;
    uninitialized_accumulator.acc_values[0] = core::GroupElement{};
    assertRejectsBeforePairing(params, uninitialized_accumulator);

    // A nonmonic, nonzero quotient is allowed to reach the mathematical
    // pairing equation. It must not be rejected by an invented monicity rule.
    auto nonmonic = honest;
    for (auto& coefficient : nonmonic.S_dot_coeffs[0]) {
        coefficient = (2 * coefficient) % r;
    }
    core::resetPairingCounters();
    assert(!vso::VSO_ACC_Intersection::verify(params, nonmonic));
    assertCounters(2, 2, 0);
}

void testNaiveWeightedProductReference() {
    // Test-only naive reference for the pre-FoldFix weighted-product LHS.
    // The production verifier now commits the folded vector; T-F1 owns the
    // group-element equality assertion between that result and this oracle.
    ads_vso_test::Fixture fixture;
    const mpz_class r = fixture.pairing.getGroupOrder();
    const ptt::PublicParams params = fixture.accParams(3);
    const auto proof = vso::VSO_ACC_Intersection::prove(
        params, {{1, 2, 10}, {2, 3, 11}, {2, 4, 12}}, {2});

    const std::vector<mpz_class> weights =
        vso::VSO_ACC_Intersection::deriveWeights(params, proof);
    assert(weights.size() == proof.m);

    std::vector<core::GroupElement> weighted_commitments;
    weighted_commitments.reserve(proof.m);
    for (size_t k = 0; k < proof.m; ++k) {
        std::vector<mpz_class> weighted;
        weighted.reserve(proof.S_dot_coeffs[k].size());
        for (const auto& coefficient : proof.S_dot_coeffs[k]) {
            mpz_class value = (weights[k] * coefficient) % r;
            if (value < 0) {
                value += r;
            }
            weighted.push_back(value);
        }
        weighted_commitments.push_back(
            params.accumulator->accumulate(core::Polynomial(weighted, r)));
    }
    assert(weighted_commitments.size() == proof.m);

    core::GroupElement product = weighted_commitments.front();
    for (size_t k = 1; k < weighted_commitments.size(); ++k) {
        product *= weighted_commitments[k];
    }
    const core::GroupElement rhs = core::GroupElement::multiExp(
        proof.acc_values, weights, params.pairing_params);
    const core::GroupElement g_acc = params.accumulator->accumulate(
        core::Polynomial::fromSet(proof.intersection, r));
    const core::GroupElement g = params.pairing_params->getG1Generator();
    assert(core::GroupElement::pairing(g_acc, product) ==
           core::GroupElement::pairing(rhs, g));
    assertAcceptsWithTwoPairings(params, proof);
}

void testTimedAndUntimedVerificationParity() {
    ads_vso_test::Fixture fixture;
    const ptt::PublicParams params = fixture.accParams(2);
    const auto proof = vso::VSO_ACC_Intersection::prove(
        params, {{1, 2}, {2, 3}}, {2});

    core::resetPairingCounters();
    const bool untimed = vso::VSO_ACC_Intersection::verify(params, proof);
    const core::PairingCounters untimed_counts = core::getPairingCounters();

    vso::VSO_ACC_Intersection::VerifyTimings timings;
    core::resetPairingCounters();
    const bool timed = vso::VSO_ACC_Intersection::verify(params, proof, &timings);
    const core::PairingCounters timed_counts = core::getPairingCounters();

    assert(untimed && timed);
    assert(untimed_counts.pairing_terms == timed_counts.pairing_terms);
    assert(untimed_counts.pairing_apply_calls == timed_counts.pairing_apply_calls);
    assert(untimed_counts.product_pairing_calls == timed_counts.product_pairing_calls);
    const std::vector<double> laps = {
        timings.sanity_ms,
        timings.gcd_ms,
        timings.weights_ms,
        timings.weight_coefficients_ms,
        timings.fold_sum_ms,
        timings.fold_multiexp_ms,
        timings.rhs_multiexp_ms,
        timings.g_acc_ms,
        timings.pairing_ms,
        timings.total_ms,
    };
    for (double value : laps) {
        assert(std::isfinite(value));
        assert(value >= 0.0);
    }
}

} // namespace

int main() {
    testHonestIntersectionShapes();
    testProverValidation();
    testVerifierShapeAndMathPreflight();
    testNaiveWeightedProductReference();
    testTimedAndUntimedVerificationParity();
    std::cout << "VSO ACC intersection paper regressions passed\n";
    return 0;
}
