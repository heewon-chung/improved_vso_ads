/*
 * T-F1 covers the FoldFix coefficient-fold path. Its red phase is deliberately
 * a compile failure: before the production change, the private shared helper
 * and the two fold timing members do not exist. An acceptance-only test cannot
 * distinguish the old and new paths because they are algebraically identical.
 * The source audits and independent review establish that verify() calls this
 * shared helper and performs the required two accumulations without a loop.
 */

#include "test_support.h"
#include "vso/vsi_fold_internal.h"
#include "vso/vso_acc_intersection.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <functional>
#include <iostream>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

using namespace ads_vso;

namespace {

mpz_class normalize(const mpz_class& value, const mpz_class& r) {
    mpz_class result = value % r;
    if (result < 0) {
        result += r;
    }
    return result;
}

void expectInvalidArgument(const std::function<void()>& action) {
    bool rejected = false;
    try {
        action();
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    assert(rejected);
}

std::vector<std::vector<mpz_class>> weightedCoefficients(
    const ptt::PublicParams& params,
    const vso::VSO_ACC_IntersectionProof& proof) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const std::vector<mpz_class> weights =
        vso::VSO_ACC_Intersection::deriveWeights(params, proof);
    assert(weights.size() == proof.S_dot_coeffs.size());

    std::vector<std::vector<mpz_class>> weighted;
    weighted.reserve(proof.S_dot_coeffs.size());
    for (size_t i = 0; i < proof.S_dot_coeffs.size(); ++i) {
        std::vector<mpz_class> coefficients;
        coefficients.reserve(proof.S_dot_coeffs[i].size());
        for (const mpz_class& coefficient : proof.S_dot_coeffs[i]) {
            coefficients.push_back((weights[i] * normalize(coefficient, r)) % r);
        }
        weighted.push_back(std::move(coefficients));
    }
    return weighted;
}

core::GroupElement naiveWeightedProduct(
    const ptt::PublicParams& params,
    const std::vector<std::vector<mpz_class>>& weighted) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    core::GroupElement product = core::GroupElement::identity(params.pairing_params);
    for (const auto& coefficients : weighted) {
        product *= params.accumulator->accumulate(core::Polynomial(coefficients, r));
    }
    return product;
}

core::GroupElement assertFoldMatchesNaive(
    const ptt::PublicParams& params,
    const std::vector<std::vector<mpz_class>>& weighted) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const core::GroupElement naive_lhs = naiveWeightedProduct(params, weighted);
    const std::vector<mpz_class> folded =
        vso::detail::foldWeightedCoefficients(weighted, r);
    const core::GroupElement fold_lhs =
        params.accumulator->accumulate(core::Polynomial(folded, r));
    assert(fold_lhs == naive_lhs);
    return fold_lhs;
}

void assertTwoPairings() {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == 2);
    assert(counters.pairing_apply_calls == 2);
    assert(counters.product_pairing_calls == 0);
}

void assertFiniteTimings(const vso::VSO_ACC_Intersection::VerifyTimings& timings) {
    const std::array<double, 10> laps = {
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

void assertFoldEquivalenceForProof(
    const ptt::PublicParams& params,
    const vso::VSO_ACC_IntersectionProof& proof,
    std::set<size_t>* observed_lengths = nullptr) {
    if (observed_lengths != nullptr) {
        for (const auto& coefficients : proof.S_dot_coeffs) {
            observed_lengths->insert(coefficients.size());
        }
    }

    const std::vector<std::vector<mpz_class>> weighted =
        weightedCoefficients(params, proof);
    (void)assertFoldMatchesNaive(params, weighted);

    core::resetPairingCounters();
    assert(vso::VSO_ACC_Intersection::verify(params, proof));
    assertTwoPairings();

    const mpz_class r = params.pairing_params->getGroupOrder();
    auto tampered = proof;
    assert(!tampered.S_dot_coeffs.empty());
    assert(!tampered.S_dot_coeffs[0].empty());
    tampered.S_dot_coeffs[0][0] =
        (normalize(tampered.S_dot_coeffs[0][0], r) + 1) % r;
    assert(!vso::VSO_ACC_Intersection::verify(params, tampered));
}

struct RandomCase {
    std::vector<std::vector<int>> sets;
    std::vector<int> intersection;
};

int randomDistinctValue(std::mt19937& generator, std::set<int>& used) {
    std::uniform_int_distribution<int> distribution(20, 5000);
    int value = 0;
    do {
        value = distribution(generator);
    } while (!used.insert(value).second);
    return value;
}

RandomCase makeRandomCase(std::mt19937& generator,
                          size_t m,
                          size_t case_index,
                          bool nonempty_intersection) {
    assert(m >= 1);
    assert(m != 1 || nonempty_intersection);

    std::set<int> used;
    const int shared = nonempty_intersection
        ? randomDistinctValue(generator, used)
        : 0;
    std::vector<std::vector<int>> sets;
    sets.reserve(m);
    for (size_t i = 0; i < m; ++i) {
        const size_t cardinality = 2 + ((case_index + i) % 4);
        std::vector<int> set;
        set.reserve(cardinality);
        if (nonempty_intersection) {
            set.push_back(shared);
        }
        while (set.size() < cardinality) {
            set.push_back(randomDistinctValue(generator, used));
        }
        std::shuffle(set.begin(), set.end(), generator);
        sets.push_back(std::move(set));
    }

    RandomCase result;
    if (m == 1) {
        result.intersection = sets.front();
    } else if (nonempty_intersection) {
        result.intersection = {shared};
    }
    result.sets = std::move(sets);
    return result;
}

void testRandomizedFoldEquivalence() {
    ads_vso_test::Fixture fixture;
    std::mt19937 generator(20260910);
    std::array<size_t, 5> m_values = {1, 2, 3, 5, 8};
    std::shuffle(m_values.begin(), m_values.end(), generator);

    bool saw_nonempty_intersection = false;
    bool saw_empty_intersection = false;
    std::set<size_t> observed_lengths;
    for (size_t case_index = 0; case_index < m_values.size(); ++case_index) {
        const size_t m = m_values[case_index];
        const bool nonempty_intersection = (case_index % 2 == 0) || m == 1;
        const RandomCase random_case = makeRandomCase(
            generator, m, case_index, nonempty_intersection);
        const ptt::PublicParams params = fixture.accParams(m);
        const auto proof = vso::VSO_ACC_Intersection::prove(
            params, random_case.sets, random_case.intersection);
        assertFoldEquivalenceForProof(params, proof, &observed_lengths);
        saw_nonempty_intersection = saw_nonempty_intersection ||
            !random_case.intersection.empty();
        saw_empty_intersection = saw_empty_intersection ||
            random_case.intersection.empty();
    }

    assert(saw_nonempty_intersection);
    assert(saw_empty_intersection);
    assert(observed_lengths.size() > 1);
}

void testCraftedFoldEquivalence() {
    ads_vso_test::Fixture fixture;

    const ptt::PublicParams identical_params = fixture.accParams(3);
    const auto identical = vso::VSO_ACC_Intersection::prove(
        identical_params, {{101, 202, 303}, {101, 202, 303}, {101, 202, 303}},
        {101, 202, 303});
    for (const auto& coefficients : identical.S_dot_coeffs) {
        assert((coefficients == std::vector<mpz_class>{1}));
    }
    assertFoldEquivalenceForProof(identical_params, identical);

    const ptt::PublicParams empty_params = fixture.accParams(3);
    const auto empty_input = vso::VSO_ACC_Intersection::prove(
        empty_params, {{}, {211, 212}, {212, 213}}, {});
    assert(empty_input.intersection.empty());
    assertFoldEquivalenceForProof(empty_params, empty_input);

    const ptt::PublicParams handpicked_params = fixture.accParams(3);
    const auto handpicked = vso::VSO_ACC_Intersection::prove(
        handpicked_params, {{31, 41, 51}, {41, 61, 71}, {41, 81}}, {41});
    assertFoldEquivalenceForProof(handpicked_params, handpicked);
}

void testFoldHelperUnitCases() {
    ads_vso_test::Fixture fixture;
    const mpz_class r = fixture.pairing.getGroupOrder();
    const ptt::PublicParams params = fixture.accParams(2);

    const std::vector<std::vector<mpz_class>> unequal_lengths = {{1, 2, 3}, {5}};
    assert((vso::detail::foldWeightedCoefficients(unequal_lengths, r) ==
            std::vector<mpz_class>{6, 2, 3}));
    (void)assertFoldMatchesNaive(params, unequal_lengths);

    const std::vector<std::vector<mpz_class>> full_cancellation = {
        {11, 29}, {r - 11, r - 29}};
    assert((vso::detail::foldWeightedCoefficients(full_cancellation, r) ==
            std::vector<mpz_class>{0, 0}));
    const core::GroupElement cancellation_commitment =
        assertFoldMatchesNaive(params, full_cancellation);
    assert(cancellation_commitment.isIdentity());

    const std::vector<std::vector<mpz_class>> single_vector = {{7, 0, 13}};
    assert((vso::detail::foldWeightedCoefficients(single_vector, r) ==
            std::vector<mpz_class>{7, 0, 13}));
    (void)assertFoldMatchesNaive(params, single_vector);

    const std::vector<std::vector<mpz_class>> constants_only = {
        {4}, {9}, {r - 7}};
    assert((vso::detail::foldWeightedCoefficients(constants_only, r) ==
            std::vector<mpz_class>{6}));
    (void)assertFoldMatchesNaive(params, constants_only);

    const std::vector<std::vector<mpz_class>> leading_cancellation = {
        {4, 7, 11}, {r - 1, r - 7, r - 11}};
    assert((vso::detail::foldWeightedCoefficients(leading_cancellation, r) ==
            std::vector<mpz_class>{3, 0, 0}));
    (void)assertFoldMatchesNaive(params, leading_cancellation);

    expectInvalidArgument([&] {
        (void)vso::detail::foldWeightedCoefficients({}, r);
    });
    expectInvalidArgument([&] {
        (void)vso::detail::foldWeightedCoefficients({{1}}, 1);
    });
}

void testTimingContract() {
    ads_vso_test::Fixture fixture;
    const ptt::PublicParams params = fixture.accParams(2);
    const auto proof = vso::VSO_ACC_Intersection::prove(
        params, {{101, 202}, {202, 303}}, {202});

    vso::VSO_ACC_Intersection::VerifyTimings timings;
    core::resetPairingCounters();
    assert(vso::VSO_ACC_Intersection::verify(params, proof, &timings));
    assertTwoPairings();
    assertFiniteTimings(timings);
}

} // namespace

int main() {
    testRandomizedFoldEquivalence();
    testCraftedFoldEquivalence();
    testFoldHelperUnitCases();
    testTimingContract();
    std::cout << "VSI FoldFix T-F1 regressions passed\n";
    return 0;
}
