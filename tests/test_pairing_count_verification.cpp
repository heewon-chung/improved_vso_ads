#include "test_support.h"
#include "ptt/ptt_acc_intersection.h"
#include "ptt/ptt_acc_union.h"
#include "ptt/ptt_aic.h"
#include "ptt/ptt_intersection.h"
#include "ptt/ptt_union.h"
#include "vso/vso_acc_intersection.h"
#include "vso/vso_acc_union.h"
#include "vso/vso_aic.h"
#include "vso/vso_intersection.h"
#include "vso/vso_union.h"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <optional>
#include <set>
#include <stdexcept>
#include <vector>

using namespace ads_vso;

namespace {

void appendU64(std::vector<unsigned char>& bytes, uint64_t value) {
    for (int shift = 56; shift >= 0; shift -= 8) {
        bytes.push_back(static_cast<unsigned char>((value >> shift) & 0xffU));
    }
}

void appendElementBytes(std::vector<unsigned char>& bytes,
                        const core::GroupElement& element) {
    assert(element.isInitialized());
    const size_t width = element.sizeInBytes();
    std::vector<unsigned char> encoded(width, 0);
    assert(element.toBytes(encoded.data()) == width);
    bytes.insert(bytes.end(), encoded.begin(), encoded.end());
}

mpz_class canonical(const mpz_class& value, const mpz_class& modulus) {
    mpz_class result = value % modulus;
    if (result < 0) {
        result += modulus;
    }
    return result;
}

size_t scalarWidth(const mpz_class& modulus) {
    assert(modulus > 0);
    return (mpz_sizeinbase(modulus.get_mpz_t(), 2) + 7) / 8;
}

void appendScalarBytes(std::vector<unsigned char>& bytes,
                       const mpz_class& value,
                       const mpz_class& modulus,
                       size_t width) {
    const mpz_class normalized = canonical(value, modulus);
    const size_t start = bytes.size();
    bytes.resize(start + width, 0);
    if (normalized == 0) {
        return;
    }

    const size_t encoded_width =
        (mpz_sizeinbase(normalized.get_mpz_t(), 2) + 7) / 8;
    assert(encoded_width <= width);
    std::vector<unsigned char> encoded(encoded_width, 0);
    size_t written = 0;
    mpz_export(encoded.data(), &written, 1, 1, 1, 0, normalized.get_mpz_t());
    assert(written == encoded_width);
    std::memcpy(bytes.data() + start + width - written,
                encoded.data(), written);
}

std::vector<unsigned char> rawPttAicProof(const ptt::PTT_AICProof& proof) {
    std::vector<unsigned char> bytes;
    for (const auto& path : proof.paths) {
        for (const auto& delta : path.delta) {
            appendElementBytes(bytes, delta);
        }
        for (const auto& omega : path.omega) {
            appendElementBytes(bytes, omega);
        }
    }
    return bytes;
}

std::vector<unsigned char> rawVsoAicProof(const vso::VSO_AICProof& proof) {
    std::vector<unsigned char> bytes;
    for (const auto& digest : proof.node_digests) {
        appendElementBytes(bytes, digest);
    }
    for (const auto& witness : proof.witnesses) {
        appendElementBytes(bytes, witness);
    }
    return bytes;
}

std::vector<unsigned char> rawPttAicAnswer(const ptt::PTT_AICProof& proof) {
    std::vector<unsigned char> bytes;
    for (const auto& accumulator : proof.accumulators) {
        appendElementBytes(bytes, accumulator);
    }
    return bytes;
}

std::vector<unsigned char> rawVsoAicAnswer(const vso::VSO_AICProof& proof) {
    std::vector<unsigned char> bytes;
    for (const auto& accumulator : proof.accumulators) {
        appendElementBytes(bytes, accumulator);
    }
    return bytes;
}

std::vector<unsigned char> rawPttIntersectionProof(
    const ptt::PTT_ACC_IntersectionProof& proof) {
    std::vector<unsigned char> bytes;
    for (const auto& element : proof.omega_dot) {
        appendElementBytes(bytes, element);
    }
    for (const auto& element : proof.omega_ddot) {
        appendElementBytes(bytes, element);
    }
    return bytes;
}

std::vector<unsigned char> rawVsoIntersectionProof(
    const vso::VSO_ACC_IntersectionProof& proof,
    const mpz_class& r,
    size_t width) {
    std::vector<unsigned char> bytes;
    for (const auto& coefficients : proof.S_dot_coeffs) {
        for (const auto& coefficient : coefficients) {
            appendScalarBytes(bytes, coefficient, r, width);
        }
    }
    return bytes;
}

std::vector<unsigned char> rawIntersectionAnswer(
    const std::vector<core::GroupElement>& accumulators,
    const std::vector<mpz_class>& answer,
    const mpz_class& r,
    size_t width) {
    std::vector<unsigned char> bytes;
    for (const auto& accumulator : accumulators) {
        appendElementBytes(bytes, accumulator);
    }
    for (const auto& value : answer) {
        appendScalarBytes(bytes, value, r, width);
    }
    return bytes;
}

std::vector<unsigned char> rawPttUnionProof(const ptt::PTT_ACC_UnionProof& proof) {
    std::vector<unsigned char> bytes;
    for (size_t index : proof.element_set_indices) {
        appendU64(bytes, static_cast<uint64_t>(index));
    }
    for (const auto& element : proof.membership_witnesses) {
        appendElementBytes(bytes, element);
    }
    for (const auto& element : proof.omega_dot) {
        appendElementBytes(bytes, element);
    }
    for (const auto& element : proof.omega_ddot) {
        appendElementBytes(bytes, element);
    }
    appendElementBytes(bytes, proof.gcd_acc);
    return bytes;
}

std::vector<unsigned char> rawVsoUnionProof(const vso::VSO_ACC_UnionProof& proof) {
    std::vector<unsigned char> bytes;
    for (const auto& element : proof.Q_hat_witnesses) {
        appendElementBytes(bytes, element);
    }
    for (const auto& element : proof.T_hat_witnesses) {
        appendElementBytes(bytes, element);
    }
    return bytes;
}

std::vector<unsigned char> rawUnionAnswer(
    const std::vector<core::GroupElement>& accumulators,
    const std::vector<mpz_class>& answer,
    const mpz_class& r,
    size_t width) {
    return rawIntersectionAnswer(accumulators, answer, r, width);
}

void assertCounters(size_t expected_terms) {
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == expected_terms);
    assert(counters.pairing_apply_calls == expected_terms);
    assert(counters.product_pairing_calls == 0);
}

template <typename Verify>
void verifyAndAssert(Verify&& verify, size_t expected_terms) {
    core::resetPairingCounters();
    const core::PairingCounters before = core::getPairingCounters();
    assert(verify());
    const core::PairingCounters after = core::getPairingCounters();
    const core::PairingCounters delta{
        after.pairing_terms - before.pairing_terms,
        after.pairing_apply_calls - before.pairing_apply_calls,
        after.product_pairing_calls - before.product_pairing_calls};
    assert(delta.pairing_terms == expected_terms);
    assert(delta.pairing_apply_calls == expected_terms);
    assert(delta.product_pairing_calls == 0);
}

std::vector<std::vector<int>> singletonSets(size_t m) {
    std::vector<std::vector<int>> sets;
    sets.reserve(m);
    for (size_t i = 0; i < m; ++i) {
        sets.push_back({static_cast<int>(i + 1)});
    }
    return sets;
}

std::vector<int> singletonUnion(size_t m) {
    std::vector<int> answer;
    answer.reserve(m);
    for (size_t i = 0; i < m; ++i) {
        answer.push_back(static_cast<int>(i + 1));
    }
    return answer;
}

void testCountsForM(size_t m) {
    ads_vso_test::Fixture fixture(std::max<size_t>(2, m));
    const std::vector<std::vector<int>> sets = singletonSets(m);
    const std::vector<int> empty_intersection;
    const std::vector<int> union_answer = singletonUnion(m);
    ads::MerkleTree tree = fixture.makeTree(sets);
    const ptt::PublicParams full_params = fixture.fullParams(tree);
    const ptt::PublicParams acc_params = fixture.accParams(m);
    const ads::TreeTopology topology = tree.getTopology();

    const ptt::PTT_AICProof ptt_aic = ptt::PTT_AIC::prove(tree, full_params);
    verifyAndAssert([&] { return ptt::PTT_AIC::verify(ptt_aic, full_params); },
                    2 * m * (topology.depth + 1));
    const vso::VSO_AICProof vso_aic = vso::VSO_AIC::prove(tree, full_params);
    verifyAndAssert([&] { return vso::VSO_AIC::verify(vso_aic, full_params); },
                    4 * topology.num_leaves - 2);

    const ptt::PTT_ACC_IntersectionProof ptt_intersection =
        ptt::PTT_ACC_Intersection::prove(acc_params, sets, empty_intersection);
    verifyAndAssert(
        [&] { return ptt::PTT_ACC_Intersection::verify(acc_params, ptt_intersection); },
        3 * m + 1);
    const vso::VSO_ACC_IntersectionProof vso_intersection =
        vso::VSO_ACC_Intersection::prove(acc_params, sets, empty_intersection);
    verifyAndAssert(
        [&] { return vso::VSO_ACC_Intersection::verify(acc_params, vso_intersection); },
        2);

    const ptt::PTT_ACC_UnionProof ptt_union =
        ptt::PTT_ACC_Union::prove(acc_params, sets, union_answer);
    verifyAndAssert([&] { return ptt::PTT_ACC_Union::verify(acc_params, ptt_union); },
                    m + 3 * m + 2);
    const vso::VSO_ACC_UnionProof vso_union =
        vso::VSO_ACC_Union::prove(acc_params, sets, union_answer);
    verifyAndAssert([&] { return vso::VSO_ACC_Union::verify(acc_params, vso_union); },
                    2 * m + 1);

    const ptt::PTT_IntersectionProof ptt_full_intersection =
        ptt::PTT_Intersection::prove(tree, empty_intersection, full_params);
    verifyAndAssert(
        [&] { return ptt::PTT_Intersection::verify(ptt_full_intersection, full_params); },
        2 * m * (topology.depth + 1) + 3 * m + 1);
    const vso::VSO_IntersectionProof vso_full_intersection =
        vso::VSO_Intersection::prove(tree, empty_intersection, full_params);
    verifyAndAssert(
        [&] { return vso::VSO_Intersection::verify(vso_full_intersection, full_params); },
        4 * topology.num_leaves);

    const ptt::PTT_UnionProof ptt_full_union =
        ptt::PTT_Union::prove(tree, union_answer, full_params);
    verifyAndAssert(
        [&] { return ptt::PTT_Union::verify(ptt_full_union, full_params); },
        2 * m * (topology.depth + 1) + m + 3 * m + 2);
    const vso::VSO_UnionProof vso_full_union =
        vso::VSO_Union::prove(tree, union_answer, full_params);
    verifyAndAssert(
        [&] { return vso::VSO_Union::verify(vso_full_union, full_params); },
        4 * topology.num_leaves + 2 * m - 1);
}

void testNoTreeAfterProof() {
    ads_vso_test::Fixture fixture(7);
    const std::vector<std::vector<int>> sets = {{1, 2, 10}, {2, 3, 11}, {2, 4, 12}};
    std::optional<ptt::PublicParams> ptt_params;
    std::optional<ptt::PublicParams> vso_params;
    std::optional<ptt::PTT_IntersectionProof> ptt_proof;
    std::optional<vso::VSO_IntersectionProof> vso_proof;
    {
        ads::MerkleTree tree = fixture.makeTree(sets);
        ptt_params.emplace(fixture.fullParams(tree));
        vso_params.emplace(fixture.fullParams(tree));
        ptt_proof.emplace(ptt::PTT_Intersection::prove(tree, {2}, *ptt_params));
        vso_proof.emplace(vso::VSO_Intersection::prove(tree, {2}, *vso_params));
    }
    verifyAndAssert(
        [&] { return ptt::PTT_Intersection::verify(*ptt_proof, *ptt_params); }, 28);
    verifyAndAssert(
        [&] { return vso::VSO_Intersection::verify(*vso_proof, *vso_params); }, 16);
}

void testQuickPayloads() {
    const std::vector<std::vector<int>> sets = {{1, 2, 10}, {2, 3, 11}, {2, 4, 12}};
    const std::vector<int> intersection = {2};
    const std::vector<int> union_answer = {1, 2, 3, 4, 10, 11, 12};

    ads_vso_test::Fixture intersection_fixture(4);
    ads::MerkleTree intersection_tree = intersection_fixture.makeTree(sets);
    const ptt::PublicParams intersection_full_params =
        intersection_fixture.fullParams(intersection_tree);
    const ptt::PublicParams intersection_acc_params =
        intersection_fixture.accParams(3);
    const mpz_class intersection_r = intersection_fixture.pairing.getGroupOrder();
    const size_t intersection_w = scalarWidth(intersection_r);
    const size_t intersection_b =
        intersection_fixture.pairing.getG1Generator().sizeInBytes();

    const ptt::PTT_AICProof ptt_aic =
        ptt::PTT_AIC::prove(intersection_tree, intersection_full_params);
    const vso::VSO_AICProof vso_aic =
        vso::VSO_AIC::prove(intersection_tree, intersection_full_params);
    const auto raw_ptt_aic = rawPttAicProof(ptt_aic);
    const auto raw_vso_aic = rawVsoAicProof(vso_aic);
    assert(raw_ptt_aic.size() == ptt_aic.proofBytes());
    assert(raw_vso_aic.size() == vso_aic.proofBytes());
    assert(raw_ptt_aic.size() == 12 * intersection_b);
    assert(raw_vso_aic.size() == 12 * intersection_b);
    assert(rawPttAicAnswer(ptt_aic).size() == ptt_aic.answerBytes());
    assert(rawVsoAicAnswer(vso_aic).size() == vso_aic.answerBytes());
    assert(ptt_aic.answerBytes() == 3 * intersection_b);
    assert(vso_aic.answerBytes() == 3 * intersection_b);

    const ptt::PTT_ACC_IntersectionProof ptt_acc =
        ptt::PTT_ACC_Intersection::prove(intersection_acc_params, sets, intersection);
    const vso::VSO_ACC_IntersectionProof vso_acc =
        vso::VSO_ACC_Intersection::prove(intersection_acc_params, sets, intersection);
    assert(rawPttIntersectionProof(ptt_acc).size() == ptt_acc.proofBytes(intersection_w));
    assert(rawVsoIntersectionProof(vso_acc, intersection_r, intersection_w).size() ==
           vso_acc.proofBytes(intersection_w));
    assert(rawIntersectionAnswer(ptt_acc.acc_values, ptt_acc.intersection,
                                 intersection_r, intersection_w).size() ==
           ptt_acc.answerBytes(intersection_w));
    assert(rawIntersectionAnswer(vso_acc.acc_values, vso_acc.intersection,
                                 intersection_r, intersection_w).size() ==
           vso_acc.answerBytes(intersection_w));
    assert(ptt_acc.proofBytes(intersection_w) == 6 * intersection_b);
    assert(vso_acc.proofBytes(intersection_w) == 9 * intersection_w);
    assert(ptt_acc.answerBytes(intersection_w) == 3 * intersection_b + intersection_w);
    assert(vso_acc.answerBytes(intersection_w) == 3 * intersection_b + intersection_w);

    const ptt::PTT_IntersectionProof ptt_full =
        ptt::PTT_Intersection::prove(intersection_tree, intersection,
                                      intersection_full_params);
    const vso::VSO_IntersectionProof vso_full =
        vso::VSO_Intersection::prove(intersection_tree, intersection,
                                      intersection_full_params);
    std::vector<unsigned char> raw_ptt_full = rawPttAicProof(ptt_full.aic_proof);
    const auto raw_ptt_acc = rawPttIntersectionProof(ptt_full.acc_proof);
    raw_ptt_full.insert(raw_ptt_full.end(), raw_ptt_acc.begin(), raw_ptt_acc.end());
    std::vector<unsigned char> raw_vso_full = rawVsoAicProof(vso_full.aic_proof);
    const auto raw_vso_acc = rawVsoIntersectionProof(
        vso_full.acc_proof, intersection_r, intersection_w);
    raw_vso_full.insert(raw_vso_full.end(), raw_vso_acc.begin(), raw_vso_acc.end());
    assert(raw_ptt_full.size() == ptt_full.proofBytes(intersection_w));
    assert(raw_vso_full.size() == vso_full.proofBytes(intersection_w));
    assert(ptt_full.proofBytes(intersection_w) == 18 * intersection_b);
    assert(vso_full.proofBytes(intersection_w) ==
           12 * intersection_b + 9 * intersection_w);
    assert(ptt_full.answerBytes(intersection_w) ==
           ptt_full.acc_proof.answerBytes(intersection_w));
    assert(vso_full.answerBytes(intersection_w) ==
           vso_full.acc_proof.answerBytes(intersection_w));
    assert(ptt_full.responseBytes(intersection_w) ==
           21 * intersection_b + intersection_w);
    assert(vso_full.responseBytes(intersection_w) ==
           15 * intersection_b + 10 * intersection_w);

    ads_vso_test::Fixture union_fixture(7);
    ads::MerkleTree union_tree = union_fixture.makeTree(sets);
    const ptt::PublicParams union_full_params = union_fixture.fullParams(union_tree);
    const ptt::PublicParams union_acc_params = union_fixture.accParams(3);
    const mpz_class union_r = union_fixture.pairing.getGroupOrder();
    const size_t union_w = scalarWidth(union_r);
    const size_t union_b = union_fixture.pairing.getG1Generator().sizeInBytes();

    const ptt::PTT_ACC_UnionProof ptt_union =
        ptt::PTT_ACC_Union::prove(union_acc_params, sets, union_answer);
    const vso::VSO_ACC_UnionProof vso_union =
        vso::VSO_ACC_Union::prove(union_acc_params, sets, union_answer);
    assert(rawPttUnionProof(ptt_union).size() == ptt_union.proofBytes(union_w));
    assert(rawVsoUnionProof(vso_union).size() == vso_union.proofBytes(union_w));
    assert(rawUnionAnswer(ptt_union.acc_values, ptt_union.union_set,
                          union_r, union_w).size() == ptt_union.answerBytes(union_w));
    assert(rawUnionAnswer(vso_union.acc_values, vso_union.union_set,
                          union_r, union_w).size() == vso_union.answerBytes(union_w));
    assert(ptt_union.proofBytes(union_w) == 14 * union_b + 56);
    assert(vso_union.proofBytes(union_w) == 6 * union_b);
    assert(ptt_union.answerBytes(union_w) == 3 * union_b + 7 * union_w);
    assert(vso_union.answerBytes(union_w) == 3 * union_b + 7 * union_w);

    const ptt::PTT_UnionProof ptt_full_union =
        ptt::PTT_Union::prove(union_tree, union_answer, union_full_params);
    const vso::VSO_UnionProof vso_full_union =
        vso::VSO_Union::prove(union_tree, union_answer, union_full_params);
    std::vector<unsigned char> raw_ptt_union_full = rawPttAicProof(ptt_full_union.aic_proof);
    const auto raw_ptt_union_acc = rawPttUnionProof(ptt_full_union.acc_proof);
    raw_ptt_union_full.insert(raw_ptt_union_full.end(), raw_ptt_union_acc.begin(),
                              raw_ptt_union_acc.end());
    std::vector<unsigned char> raw_vso_union_full = rawVsoAicProof(vso_full_union.aic_proof);
    const auto raw_vso_union_acc = rawVsoUnionProof(vso_full_union.acc_proof);
    raw_vso_union_full.insert(raw_vso_union_full.end(), raw_vso_union_acc.begin(),
                              raw_vso_union_acc.end());
    assert(raw_ptt_union_full.size() == ptt_full_union.proofBytes(union_w));
    assert(raw_vso_union_full.size() == vso_full_union.proofBytes(union_w));
    assert(ptt_full_union.proofBytes(union_w) == 26 * union_b + 56);
    assert(vso_full_union.proofBytes(union_w) == 18 * union_b);
    assert(ptt_full_union.answerBytes(union_w) ==
           3 * union_b + 7 * union_w);
    assert(vso_full_union.answerBytes(union_w) ==
           3 * union_b + 7 * union_w);
    assert(ptt_full_union.responseBytes(union_w) ==
           29 * union_b + 56 + 7 * union_w);
    assert(vso_full_union.responseBytes(union_w) ==
           21 * union_b + 7 * union_w);

    verifyAndAssert([&] { return ptt_full_union.aic_proof.accumulators.size() == 3 &&
                                  ptt::PTT_Union::verify(ptt_full_union, union_full_params); },
                    36);
    verifyAndAssert([&] { return vso::VSO_Union::verify(vso_full_union, union_full_params); },
                    21);

    // Identical sets force the bounded tuple to contain zero coefficients.  The
    // corresponding identity group elements are still full-width payload items.
    ads_vso_test::Fixture identical_fixture(2);
    const std::vector<std::vector<int>> identical_sets = {{1, 2}, {1, 2}, {1, 2}};
    const std::vector<int> identical_answer = {1, 2};
    const ptt::PublicParams identical_params = identical_fixture.accParams(3);
    const vso::VSO_ACC_UnionProof identical_proof =
        vso::VSO_ACC_Union::prove(identical_params, identical_sets, identical_answer);
    assert(vso::VSO_ACC_Union::verify(identical_params, identical_proof));
    assert(identical_proof.T_hat_witnesses.size() == 3);
    assert(identical_proof.T_hat_witnesses[1].isIdentity());
    assert(identical_proof.T_hat_witnesses[2].isIdentity());
    const size_t identity_b = identical_fixture.pairing.getG1Generator().sizeInBytes();
    const size_t identity_w = scalarWidth(identical_fixture.pairing.getGroupOrder());
    assert(rawVsoUnionProof(identical_proof).size() ==
           identical_proof.proofBytes(identity_w));
    assert(identical_proof.proofBytes(identity_w) == 6 * identity_b);
}

} // namespace

int main() {
    for (const size_t m : {size_t(2), size_t(3), size_t(4), size_t(5), size_t(8)}) {
        testCountsForM(m);
    }
    testNoTreeAfterProof();
    testQuickPayloads();
    std::cout << "Actual pairing counts and independent payload serialization passed\n";
    return 0;
}
