#include "test_support.h"
#include "vso/vso_acc_intersection.h"

#include <openssl/evp.h>

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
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

std::vector<mpz_class> toMpz(const std::vector<int>& values) {
    std::vector<mpz_class> result;
    result.reserve(values.size());
    for (int value : values) {
        result.emplace_back(value);
    }
    return result;
}

void appendU64(std::vector<unsigned char>& out, uint64_t value) {
    for (int shift = 56; shift >= 0; shift -= 8) {
        out.push_back(static_cast<unsigned char>((value >> shift) & 0xffU));
    }
}

void appendBytes(std::vector<unsigned char>& out, const unsigned char* bytes, size_t size) {
    appendU64(out, static_cast<uint64_t>(size));
    out.insert(out.end(), bytes, bytes + size);
}

void appendLiteral(std::vector<unsigned char>& out, const char* value) {
    const size_t size = std::strlen(value);
    appendBytes(out, reinterpret_cast<const unsigned char*>(value), size);
}

void appendElement(std::vector<unsigned char>& out, const core::GroupElement& value) {
    std::vector<unsigned char> bytes(value.sizeInBytes());
    const size_t written = value.toBytes(bytes.data());
    assert(written == bytes.size());
    appendBytes(out, bytes.data(), bytes.size());
}

std::vector<unsigned char> elementBytes(const core::GroupElement& value) {
    std::vector<unsigned char> bytes(value.sizeInBytes());
    const size_t written = value.toBytes(bytes.data());
    assert(written == bytes.size());
    return bytes;
}

void appendMinimalUnsigned(std::vector<unsigned char>& out, const mpz_class& value) {
    assert(value >= 0);
    const size_t width = (mpz_sizeinbase(value.get_mpz_t(), 2) + 7) / 8;
    std::vector<unsigned char> bytes(std::max<size_t>(width, 1), 0);
    size_t written = 0;
    mpz_export(bytes.data(), &written, 1, 1, 1, 0, value.get_mpz_t());
    assert(written <= bytes.size());
    if (written == 0) {
        appendBytes(out, bytes.data(), 1);
    } else {
        appendBytes(out, bytes.data() + bytes.size() - written, written);
    }
}

std::vector<unsigned char> independentlyEncodedPublicKey(
    const ptt::PublicParams& params) {
    const size_t q = params.accumulator->getMaxDegree();
    const auto& powers = params.accumulator->getPublicParams();
    assert(powers.size() == q + 1);

    std::vector<unsigned char> public_key;
    appendLiteral(public_key, "IVSO-PK-v1");
    appendLiteral(public_key, "PBC-Type-A-symmetric");
    const std::string exported = params.pairing_params->exportParams();
    appendBytes(public_key,
                reinterpret_cast<const unsigned char*>(exported.data()),
                exported.size());
    appendMinimalUnsigned(public_key, params.modulus);
    appendU64(public_key, static_cast<uint64_t>(q));
    appendLiteral(public_key, "ADS:SHA256-PBC-mod-r-zero-to-one");
    appendLiteral(public_key, "VSI:SHA256-mod-(r-1)-plus-one");
    appendElement(public_key, powers[0]);
    appendU64(public_key, static_cast<uint64_t>(q + 1));
    for (const auto& power : powers) {
        appendElement(public_key, power);
    }
    return public_key;
}

void appendZr(std::vector<unsigned char>& out, const mpz_class& value,
              const mpz_class& r, size_t width) {
    const mpz_class canonical = normalize(value, r);
    const size_t start = out.size();
    out.resize(start + width, 0);
    if (canonical == 0) {
        return;
    }

    std::vector<unsigned char> bytes(width, 0);
    size_t written = 0;
    mpz_export(bytes.data(), &written, 1, 1, 1, 0, canonical.get_mpz_t());
    assert(written <= width);
    std::memcpy(out.data() + start + width - written, bytes.data(), written);
}

std::vector<unsigned char> independentlyEncodedTranscript(
    const ptt::PublicParams& params,
    const vso::VSO_ACC_IntersectionProof& proof,
    size_t* intersection_bytes_offset = nullptr) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const size_t width = (mpz_sizeinbase(r.get_mpz_t(), 2) + 7) / 8;
    std::vector<unsigned char> transcript;

    appendLiteral(transcript, "IVSO-VSI-FS-v2");
    const std::vector<unsigned char> public_key = independentlyEncodedPublicKey(params);
    appendBytes(transcript, public_key.data(), public_key.size());
    appendElement(transcript, params.root_digest);
    appendLiteral(transcript, "IntersectionAll");
    appendU64(transcript, static_cast<uint64_t>(params.num_sets));
    appendU64(transcript, static_cast<uint64_t>(params.num_sets));
    for (size_t index = 1; index <= params.num_sets; ++index) {
        appendU64(transcript, static_cast<uint64_t>(index));
    }
    appendU64(transcript, static_cast<uint64_t>(proof.acc_values.size()));
    for (const auto& value : proof.acc_values) {
        appendElement(transcript, value);
    }
    appendU64(transcript, static_cast<uint64_t>(proof.intersection.size()));
    if (intersection_bytes_offset != nullptr) {
        *intersection_bytes_offset = transcript.size();
    }
    for (const auto& value : proof.intersection) {
        appendZr(transcript, value, r, width);
    }
    appendU64(transcript, static_cast<uint64_t>(proof.S_dot_coeffs.size()));
    for (const auto& coefficients : proof.S_dot_coeffs) {
        appendU64(transcript, static_cast<uint64_t>(coefficients.size()));
        for (const auto& coefficient : coefficients) {
            appendZr(transcript, coefficient, r, width);
        }
    }
    return transcript;
}

mpz_class independentlyDerivedWeight(const std::vector<unsigned char>& transcript,
                                     size_t index,
                                     const mpz_class& r) {
    std::vector<unsigned char> input = transcript;
    appendU64(input, static_cast<uint64_t>(index));
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int digest_size = 0;
    assert(EVP_Digest(input.data(), input.size(), digest, &digest_size,
                      EVP_sha256(), nullptr) == 1);
    mpz_class value;
    mpz_import(value.get_mpz_t(), digest_size, 1, 1, 1, 0, digest);
    return (value % (r - 1)) + 1;
}

std::vector<mpz_class> independentlyDerivedWeights(
    const ptt::PublicParams& params,
    const vso::VSO_ACC_IntersectionProof& proof) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const std::vector<unsigned char> transcript = independentlyEncodedTranscript(params, proof);
    std::vector<mpz_class> weights;
    weights.reserve(params.num_sets);
    for (size_t index = 1; index <= params.num_sets; ++index) {
        weights.push_back(independentlyDerivedWeight(transcript, index, r));
    }
    return weights;
}

std::vector<mpz_class> assertIndependentOracle(
    const ptt::PublicParams& params,
    const vso::VSO_ACC_IntersectionProof& proof) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const std::vector<unsigned char> expected_pk = independentlyEncodedPublicKey(params);
    assert(expected_pk == ptt::encodePublicKey(
                              params.pairing_params, params.accumulator, params.modulus));
    assert(expected_pk == params.pk_encoding);

    const std::vector<unsigned char> expected_transcript =
        independentlyEncodedTranscript(params, proof);
    assert(expected_transcript == vso::VSO_ACC_Intersection::buildTranscript(params, proof));

    const std::vector<mpz_class> expected_weights =
        independentlyDerivedWeights(params, proof);
    assert(expected_weights == vso::VSO_ACC_Intersection::deriveWeights(params, proof));
    for (const auto& weight : expected_weights) {
        assert(weight >= 1 && weight < r);
    }
    return expected_weights;
}

uint64_t readU64(const std::vector<unsigned char>& bytes, size_t offset) {
    assert(offset + sizeof(uint64_t) <= bytes.size());
    uint64_t value = 0;
    for (size_t index = 0; index < sizeof(uint64_t); ++index) {
        value = (value << 8) | bytes[offset + index];
    }
    return value;
}

void assertPublicKeyFieldBoundaries(const ptt::PublicParams& params,
                                    const std::string& exported,
                                    const std::vector<unsigned char>& generator_bytes) {
    const std::vector<unsigned char> public_key = independentlyEncodedPublicKey(params);
    const std::vector<unsigned char> exported_bytes(exported.begin(), exported.end());

    std::vector<unsigned char> parameter_prefix;
    appendLiteral(parameter_prefix, "IVSO-PK-v1");
    appendLiteral(parameter_prefix, "PBC-Type-A-symmetric");
    const size_t parameter_offset = parameter_prefix.size();
    assert(readU64(public_key, parameter_offset) == exported_bytes.size());
    assert(parameter_offset + sizeof(uint64_t) + exported_bytes.size() <= public_key.size());
    assert(std::equal(exported_bytes.begin(), exported_bytes.end(),
                      public_key.begin() + parameter_offset + sizeof(uint64_t)));

    std::vector<unsigned char> generator_prefix = parameter_prefix;
    appendBytes(generator_prefix, exported_bytes.data(), exported_bytes.size());
    appendMinimalUnsigned(generator_prefix, params.modulus);
    appendU64(generator_prefix, static_cast<uint64_t>(params.accumulator->getMaxDegree()));
    appendLiteral(generator_prefix, "ADS:SHA256-PBC-mod-r-zero-to-one");
    appendLiteral(generator_prefix, "VSI:SHA256-mod-(r-1)-plus-one");
    const size_t generator_offset = generator_prefix.size();
    assert(readU64(public_key, generator_offset) == generator_bytes.size());
    assert(generator_offset + sizeof(uint64_t) + generator_bytes.size() <= public_key.size());
    assert(std::equal(generator_bytes.begin(), generator_bytes.end(),
                      public_key.begin() + generator_offset + sizeof(uint64_t)));
}

vso::VSO_ACC_IntersectionProof makeMaliciousProof(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& answer,
    const std::vector<std::vector<mpz_class>>& coefficients) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    std::vector<core::GroupElement> accumulators;
    accumulators.reserve(sets.size());
    for (const auto& set : sets) {
        accumulators.push_back(params.accumulator->accumulate(
            core::Polynomial::fromSet(toMpz(set), r)));
    }
    return vso::VSO_ACC_IntersectionProof{
        coefficients, std::move(accumulators), toMpz(answer), sets.size()};
}

bool oldUnweightedCheckPasses(const ptt::PublicParams& params,
                              const vso::VSO_ACC_IntersectionProof& proof) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    core::GroupElement quotient_product = params.accumulator->accumulate(
        core::Polynomial(proof.S_dot_coeffs.front(), r));
    for (size_t i = 1; i < proof.S_dot_coeffs.size(); ++i) {
        quotient_product *= params.accumulator->accumulate(
            core::Polynomial(proof.S_dot_coeffs[i], r));
    }
    core::GroupElement accumulator_product = proof.acc_values.front();
    for (size_t i = 1; i < proof.acc_values.size(); ++i) {
        accumulator_product *= proof.acc_values[i];
    }
    const core::GroupElement answer_acc = params.accumulator->accumulate(
        core::Polynomial::fromSet(proof.intersection, r));
    const core::GroupElement g = params.pairing_params->getG1Generator();
    return core::GroupElement::pairing(answer_acc, quotient_product) ==
           core::GroupElement::pairing(accumulator_product, g);
}

void assertRejects(const ptt::PublicParams& params,
                   const vso::VSO_ACC_IntersectionProof& proof) {
    assert(!vso::VSO_ACC_Intersection::verify(params, proof));
}

void assertAcceptsWithTwoPairings(
    const ptt::PublicParams& params,
    const vso::VSO_ACC_IntersectionProof& proof) {
    core::resetPairingCounters();
    assert(vso::VSO_ACC_Intersection::verify(params, proof));
    const core::PairingCounters counters = core::getPairingCounters();
    assert(counters.pairing_terms == 2);
    assert(counters.pairing_apply_calls == 2);
    assert(counters.product_pairing_calls == 0);
}

void testT1ThroughT7() {
    ads_vso_test::Fixture fixture;
    const mpz_class r = fixture.pairing.getGroupOrder();
    const ptt::PublicParams two_params = fixture.accParams(2);
    const auto honest = vso::VSO_ACC_Intersection::prove(
        two_params, {{1, 2}, {2, 3}}, {2});

    // T1: honest answer and direct set-difference coefficients.
    assert(vso::VSO_ACC_Intersection::verify(two_params, honest));
    assert((honest.S_dot_coeffs[0] == std::vector<mpz_class>{r - 1, 1}));
    assert((honest.S_dot_coeffs[1] == std::vector<mpz_class>{r - 3, 1}));

    // T2/T3: the prior unweighted equation accepts these forgeries, whereas
    // the full Fiat--Shamir per-polynomial check rejects them.
    const auto extraneous = makeMaliciousProof(
        two_params, {{0}, {2}}, {1}, {{1}, {1}});
    assert(oldUnweightedCheckPasses(two_params, extraneous));
    const auto extraneous_weights =
        vso::VSO_ACC_Intersection::deriveWeights(two_params, extraneous);
    assert(extraneous_weights[0] != extraneous_weights[1]);
    assertRejects(two_params, extraneous);

    const auto omitted = makeMaliciousProof(
        two_params, {{0, 1}, {0, 1}}, {0}, {{0, 1}, {r - 2, 1}});
    assert(oldUnweightedCheckPasses(two_params, omitted));
    const auto omitted_weights =
        vso::VSO_ACC_Intersection::deriveWeights(two_params, omitted);
    assert(omitted_weights[0] != omitted_weights[1]);
    assertRejects(two_params, omitted);

    // T4/T5: canonical-residue duplication and invalid quotient shapes fail
    // before any pairing equation.
    auto duplicate_answer = honest;
    duplicate_answer.intersection = {2, 2 + r};
    assertRejects(two_params, duplicate_answer);
    auto zero_quotient = honest;
    zero_quotient.S_dot_coeffs[0] = {0, 0};
    assertRejects(two_params, zero_quotient);
    auto empty_quotient = honest;
    empty_quotient.S_dot_coeffs[0].clear();
    assertRejects(two_params, empty_quotient);
    auto modulo_zero_quotient = honest;
    modulo_zero_quotient.S_dot_coeffs[0] = {0, r};
    assertRejects(two_params, modulo_zero_quotient);

    // T6: derivation is deterministic and transcript-sensitive.
    const auto weights_a = vso::VSO_ACC_Intersection::deriveWeights(two_params, honest);
    const auto weights_b = vso::VSO_ACC_Intersection::deriveWeights(two_params, honest);
    assert(weights_a == weights_b);
    for (const auto& weight : weights_a) {
        assert(weight >= 1 && weight < r);
    }
    assert(vso::VSO_ACC_Intersection::verify(two_params, honest));
    assert(vso::VSO_ACC_Intersection::verify(two_params, honest));
    auto changed_coeff = honest;
    changed_coeff.S_dot_coeffs[0][0] += 1;
    assert(vso::VSO_ACC_Intersection::buildTranscript(two_params, honest) !=
           vso::VSO_ACC_Intersection::buildTranscript(two_params, changed_coeff));

    // T7: proving preserves the original accumulator values and answer order.
    const ptt::PublicParams three_params = fixture.accParams(3);
    const std::vector<std::vector<int>> three_sets = {
        {1, 2, 3}, {1, 2, 4}, {1, 2, 5}};
    const auto three_proof = vso::VSO_ACC_Intersection::prove(
        three_params, three_sets, {1, 2});
    assert((three_proof.intersection == std::vector<mpz_class>{1, 2}));
    for (size_t i = 0; i < three_sets.size(); ++i) {
        assert(three_proof.acc_values[i] == three_params.accumulator->accumulate(
            core::Polynomial::fromSet(toMpz(three_sets[i]), r)));
    }
    assert(vso::VSO_ACC_Intersection::verify(three_params, three_proof));

    auto reordered_answer = three_proof;
    std::swap(reordered_answer.intersection[0], reordered_answer.intersection[1]);
    assert(vso::VSO_ACC_Intersection::verify(three_params, reordered_answer));
    assert(vso::VSO_ACC_Intersection::buildTranscript(three_params, three_proof) !=
           vso::VSO_ACC_Intersection::buildTranscript(three_params, reordered_answer));

    // The direct paper IntQuery must produce honest empty intersections.
    const auto empty = vso::VSO_ACC_Intersection::prove(
        three_params, {{1}, {2}, {3}}, {});
    assert(empty.intersection.empty());
    assert(vso::VSO_ACC_Intersection::verify(three_params, empty));
}

void testBoundaryAndPerturbationRegressions() {
    ads_vso_test::Fixture fixture;
    const mpz_class r = fixture.pairing.getGroupOrder();
    const size_t q = fixture.accumulator.getMaxDegree();
    const ptt::PublicParams params = fixture.accParams(2);
    const auto honest = vso::VSO_ACC_Intersection::prove(
        params, {{1, 2}, {2, 3}}, {2});

    auto zero_m = honest;
    zero_m.m = 0;
    zero_m.acc_values.clear();
    zero_m.S_dot_coeffs.clear();
    assertRejects(params, zero_m);
    auto short_acc = honest;
    short_acc.acc_values.pop_back();
    assertRejects(params, short_acc);
    auto short_coefficients = honest;
    short_coefficients.S_dot_coeffs.pop_back();
    assertRejects(params, short_coefficients);
    auto large_answer = honest;
    large_answer.intersection.clear();
    for (size_t i = 0; i <= q; ++i) {
        large_answer.intersection.emplace_back(static_cast<unsigned long>(i));
    }
    assertRejects(params, large_answer);
    auto large_encoding = honest;
    large_encoding.S_dot_coeffs[0].assign(q + 2, 0);
    large_encoding.S_dot_coeffs[0][0] = r - 1;
    large_encoding.S_dot_coeffs[0][1] = 1;
    assertRejects(params, large_encoding);

    std::mt19937 generator(42);
    for (size_t attempt = 0; attempt < 10; ++attempt) {
        auto perturbed = honest;
        const size_t polynomial_index = generator() % perturbed.S_dot_coeffs.size();
        const size_t coefficient_index = generator() % perturbed.S_dot_coeffs[polynomial_index].size();
        perturbed.S_dot_coeffs[polynomial_index][coefficient_index] +=
            static_cast<unsigned long>((generator() % 17) + 1);
        assertRejects(params, perturbed);
    }
}

void testIndependentTranscriptAndHashReconstruction() {
    ads_vso_test::Fixture fixture(8, 17);
    const mpz_class r = fixture.pairing.getGroupOrder();
    const ptt::PublicParams params = fixture.accParams(3);
    const std::vector<std::vector<int>> sets = {
        {1, 2, 10}, {1, 2, 11}, {1, 2, 12}};
    const std::vector<int> answer = {1, 2};
    assert(!params.pk_encoding.empty());
    assert(params.modulus == r);
    const auto proof = vso::VSO_ACC_Intersection::prove(params, sets, answer);

    const std::vector<unsigned char> baseline_pk = independentlyEncodedPublicKey(params);
    const std::vector<unsigned char> baseline_transcript =
        independentlyEncodedTranscript(params, proof);
    const std::vector<mpz_class> baseline_weights =
        assertIndependentOracle(params, proof);
    assert(baseline_weights.front() ==
           independentlyDerivedWeight(baseline_transcript, 1, r));
    assert(baseline_weights.front() !=
           independentlyDerivedWeight(baseline_transcript, 0, r));
    assertAcceptsWithTwoPairings(params, proof);

    auto changed_root = params;
    changed_root.root_digest = fixture.pairing.getG1Generator();
    const auto changed_root_weights = assertIndependentOracle(changed_root, proof);
    const auto changed_root_pk = independentlyEncodedPublicKey(changed_root);
    const auto changed_root_transcript =
        independentlyEncodedTranscript(changed_root, proof);
    assert(changed_root_weights.size() == changed_root.num_sets);
    assert(changed_root_pk == baseline_pk);
    assert(changed_root_transcript != baseline_transcript);

    auto changed_m = params;
    changed_m.num_sets = 4;
    const auto changed_m_weights = assertIndependentOracle(changed_m, proof);
    const auto changed_m_pk = independentlyEncodedPublicKey(changed_m);
    const auto changed_m_transcript = independentlyEncodedTranscript(changed_m, proof);
    assert(changed_m_weights.size() == changed_m.num_sets);
    assert(changed_m_pk == baseline_pk);
    assert(changed_m_transcript != baseline_transcript);

    auto changed_accumulator_order = proof;
    std::swap(changed_accumulator_order.acc_values[0], changed_accumulator_order.acc_values[1]);
    const auto changed_accumulator_order_weights =
        assertIndependentOracle(params, changed_accumulator_order);
    const auto changed_accumulator_order_transcript =
        independentlyEncodedTranscript(params, changed_accumulator_order);
    assert(changed_accumulator_order_weights.size() == params.num_sets);
    assert(independentlyEncodedPublicKey(params) == baseline_pk);
    assert(changed_accumulator_order_transcript != baseline_transcript);

    auto changed_answer_order = proof;
    std::swap(changed_answer_order.intersection[0], changed_answer_order.intersection[1]);
    const auto changed_answer_order_weights =
        assertIndependentOracle(params, changed_answer_order);
    const auto changed_answer_order_transcript =
        independentlyEncodedTranscript(params, changed_answer_order);
    assert(changed_answer_order_weights.size() == params.num_sets);
    assert(independentlyEncodedPublicKey(params) == baseline_pk);
    assert(changed_answer_order_transcript != baseline_transcript);
    assertAcceptsWithTwoPairings(params, changed_answer_order);

    auto changed_value = proof;
    changed_value.S_dot_coeffs[0][0] += 1;
    const auto changed_value_weights = assertIndependentOracle(params, changed_value);
    const auto changed_value_transcript = independentlyEncodedTranscript(params, changed_value);
    assert(changed_value_weights.size() == params.num_sets);
    assert(independentlyEncodedPublicKey(params) == baseline_pk);
    assert(changed_value_transcript != baseline_transcript);

    auto changed_length = proof;
    changed_length.S_dot_coeffs[0].push_back(0);
    const auto changed_length_weights = assertIndependentOracle(params, changed_length);
    const auto changed_length_transcript =
        independentlyEncodedTranscript(params, changed_length);
    assert(changed_length_weights.size() == params.num_sets);
    assert(independentlyEncodedPublicKey(params) == baseline_pk);
    assert(changed_length_transcript != baseline_transcript);

    core::PolyAccumulator q_changed_accumulator(&fixture.pairing);
    q_changed_accumulator.setup(fixture.accumulator.getMaxDegree() + 1, fixture.alpha);
    const core::GroupElement q_changed_root = core::GroupElement::identity(&fixture.pairing);
    const ptt::PublicParams q_changed_params(
        &fixture.pairing, &q_changed_accumulator, q_changed_root, params.num_sets);
    const auto q_changed_weights = assertIndependentOracle(q_changed_params, proof);
    const auto q_changed_pk = independentlyEncodedPublicKey(q_changed_params);
    const auto q_changed_transcript = independentlyEncodedTranscript(q_changed_params, proof);
    assert(q_changed_weights.size() == q_changed_params.num_sets);
    assert(q_changed_pk != baseline_pk);
    assert(q_changed_transcript != baseline_transcript);

    core::PolyAccumulator power_changed_accumulator(&fixture.pairing);
    power_changed_accumulator.setup(fixture.accumulator.getMaxDegree(), fixture.alpha + 1);
    const core::GroupElement power_changed_root = core::GroupElement::identity(&fixture.pairing);
    const ptt::PublicParams power_changed_params(
        &fixture.pairing, &power_changed_accumulator, power_changed_root, params.num_sets);
    const auto power_changed_weights = assertIndependentOracle(power_changed_params, proof);
    const auto power_changed_pk = independentlyEncodedPublicKey(power_changed_params);
    const auto power_changed_transcript =
        independentlyEncodedTranscript(power_changed_params, proof);
    assert(power_changed_weights.size() == power_changed_params.num_sets);
    assert(power_changed_pk != baseline_pk);
    assert(power_changed_transcript != baseline_transcript);
    assert(elementBytes(power_changed_accumulator.getPublicParams()[0]) ==
           elementBytes(fixture.accumulator.getPublicParams()[0]));
    assert(elementBytes(power_changed_accumulator.getPublicParams()[1]) !=
           elementBytes(fixture.accumulator.getPublicParams()[1]));

    const std::string exported = fixture.pairing.exportParams();
    core::PairingParams imported_pairing(exported);
    core::PolyAccumulator imported_accumulator(&imported_pairing);
    imported_accumulator.setup(8, 17);
    const core::GroupElement imported_root = core::GroupElement::identity(&imported_pairing);
    const ptt::PublicParams imported_params(
        &imported_pairing, &imported_accumulator, imported_root, 3);
    const auto imported_proof =
        vso::VSO_ACC_Intersection::prove(imported_params, sets, answer);
    const auto imported_weights = assertIndependentOracle(imported_params, imported_proof);
    const auto imported_pk = independentlyEncodedPublicKey(imported_params);
    const auto imported_transcript =
        independentlyEncodedTranscript(imported_params, imported_proof);
    assert(imported_weights.size() == imported_params.num_sets);
    assert(imported_pairing.exportParams() == exported);
    assert(imported_pairing.getGroupOrder() == r);
    const auto baseline_generator_bytes =
        elementBytes(fixture.accumulator.getPublicParams()[0]);
    const auto imported_generator_bytes =
        elementBytes(imported_accumulator.getPublicParams()[0]);
    assert(imported_generator_bytes != baseline_generator_bytes);
    assertPublicKeyFieldBoundaries(imported_params, exported, imported_generator_bytes);
    assert(imported_pk != baseline_pk);
    assert(imported_transcript != baseline_transcript);

    const std::string imported_text_value = exported + "\n";
    core::PairingParams imported_text_pairing(imported_text_value);
    core::PolyAccumulator imported_text_accumulator(&imported_text_pairing);
    imported_text_accumulator.setup(8, 17);
    const core::GroupElement imported_text_root =
        core::GroupElement::identity(&imported_text_pairing);
    const ptt::PublicParams imported_text_params(
        &imported_text_pairing, &imported_text_accumulator, imported_text_root, 3);
    const auto imported_text_proof =
        vso::VSO_ACC_Intersection::prove(imported_text_params, sets, answer);
    const auto imported_text_weights =
        assertIndependentOracle(imported_text_params, imported_text_proof);
    const auto imported_text_pk = independentlyEncodedPublicKey(imported_text_params);
    const auto imported_text_transcript =
        independentlyEncodedTranscript(imported_text_params, imported_text_proof);
    assert(imported_text_weights.size() == imported_text_params.num_sets);
    assert(imported_text_pairing.exportParams() == imported_text_value);
    assert(imported_text_pairing.getGroupOrder() == r);
    const auto imported_text_generator_bytes =
        elementBytes(imported_text_accumulator.getPublicParams()[0]);
    assertPublicKeyFieldBoundaries(
        imported_text_params, imported_text_value, imported_text_generator_bytes);
    assert(imported_text_pk != baseline_pk);
    assert(imported_text_transcript != baseline_transcript);
}

void testNegativeCanonicalRepresentatives() {
    ads_vso_test::Fixture fixture(8, 17);
    const mpz_class r = fixture.pairing.getGroupOrder();
    const ptt::PublicParams params = fixture.accParams(2);
    const std::vector<std::vector<int>> sets = {{-8, 1}, {-8, 3}};
    const auto honest = vso::VSO_ACC_Intersection::prove(params, sets, {-8});

    assert((honest.intersection == std::vector<mpz_class>{r - 8}));
    assert((honest.S_dot_coeffs[0] == std::vector<mpz_class>{r - 1, 1}));
    assert((honest.S_dot_coeffs[1] == std::vector<mpz_class>{r - 3, 1}));
    const auto honest_weights = assertIndependentOracle(params, honest);
    size_t answer_bytes_offset = 0;
    const auto honest_transcript =
        independentlyEncodedTranscript(params, honest, &answer_bytes_offset);
    assert(honest_transcript == vso::VSO_ACC_Intersection::buildTranscript(params, honest));
    const size_t width = (mpz_sizeinbase(r.get_mpz_t(), 2) + 7) / 8;
    const mpz_class positive_answer = r - 8;
    std::vector<unsigned char> exported_answer(width, 0);
    size_t written = 0;
    mpz_export(exported_answer.data(), &written, 1, 1, 1, 0,
               positive_answer.get_mpz_t());
    assert(written > 0 && written <= width);
    std::vector<unsigned char> expected_answer(width, 0);
    std::memcpy(expected_answer.data() + width - written,
                exported_answer.data(), written);
    assert(answer_bytes_offset + width <= honest_transcript.size());
    assert(std::equal(expected_answer.begin(), expected_answer.end(),
                      honest_transcript.begin() + answer_bytes_offset));
    assertAcceptsWithTwoPairings(params, honest);

    auto negative_answer = honest;
    negative_answer.intersection[0] = -8;
    const auto negative_answer_weights =
        assertIndependentOracle(params, negative_answer);
    const auto negative_answer_transcript =
        independentlyEncodedTranscript(params, negative_answer);
    assert(negative_answer_transcript == honest_transcript);
    assert(negative_answer_weights == honest_weights);
    assertAcceptsWithTwoPairings(params, negative_answer);

    auto negative_coefficients = honest;
    const auto original_coefficients = honest.S_dot_coeffs;
    for (size_t i = 0; i < negative_coefficients.S_dot_coeffs.size(); ++i) {
        for (size_t k = 0; k < negative_coefficients.S_dot_coeffs[i].size(); ++k) {
            negative_coefficients.S_dot_coeffs[i][k] -= r;
            assert(negative_coefficients.S_dot_coeffs[i][k] < 0);
            assert(normalize(negative_coefficients.S_dot_coeffs[i][k], r) ==
                   normalize(original_coefficients[i][k], r));
        }
    }
    assert((negative_coefficients.S_dot_coeffs[0] ==
            std::vector<mpz_class>{-1, 1 - r}));
    assert((negative_coefficients.S_dot_coeffs[1] ==
            std::vector<mpz_class>{-3, 1 - r}));
    const auto negative_coefficients_weights =
        assertIndependentOracle(params, negative_coefficients);
    const auto negative_coefficients_transcript =
        independentlyEncodedTranscript(params, negative_coefficients);
    assert(negative_coefficients_transcript == honest_transcript);
    assert(negative_coefficients_weights == honest_weights);
    assertAcceptsWithTwoPairings(params, negative_coefficients);

    auto combined = negative_answer;
    for (size_t i = 0; i < combined.S_dot_coeffs.size(); ++i) {
        for (size_t k = 0; k < combined.S_dot_coeffs[i].size(); ++k) {
            combined.S_dot_coeffs[i][k] -= r;
            assert(combined.S_dot_coeffs[i][k] < 0);
            assert(normalize(combined.S_dot_coeffs[i][k], r) ==
                   normalize(original_coefficients[i][k], r));
        }
    }
    const auto combined_weights = assertIndependentOracle(params, combined);
    const auto combined_transcript = independentlyEncodedTranscript(params, combined);
    assert(combined_transcript == honest_transcript);
    assert(combined_weights == honest_weights);
    assertAcceptsWithTwoPairings(params, combined);
}

} // namespace

int main() {
    testT1ThroughT7();
    testBoundaryAndPerturbationRegressions();
    testIndependentTranscriptAndHashReconstruction();
    testNegativeCanonicalRepresentatives();
    std::cout << "Randomized VSI paper regressions passed\n";
    return 0;
}
