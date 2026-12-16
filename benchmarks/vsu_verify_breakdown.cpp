#include "benchmark_common.h"
#include "vso/vso_acc_union.h"

#include <chrono>
#include <iostream>
#include <string>
#include <vector>

using namespace ads_vso;
using ads_vso_benchmark::Dataset;

namespace {

std::vector<ads_vso_benchmark::UnionCase> breakdownCases(bool quick) {
    if (quick) {
        return {{3, 7, 2}};
    }
    // M3 is a seven-point union micro-benchmark.  The duplicate {32,1507,47}
    // row from the 22-configuration grid is intentionally not repeated here.
    return {{8, 379, 47},
            {16, 755, 47},
            {32, 1507, 47},
            {64, 3011, 47},
            {32, 707, 22},
            {32, 2307, 72},
            {32, 3107, 97}};
}

void addTimings(vso::VSO_ACC_Union::VerifyTimings& total,
                const vso::VSO_ACC_Union::VerifyTimings& value) {
    total.sanity_ms += value.sanity_ms;
    total.y_expansion_ms += value.y_expansion_ms;
    total.y_commitment_ms += value.y_commitment_ms;
    total.divisibility_ms += value.divisibility_ms;
    total.bezout_ms += value.bezout_ms;
    total.total_ms += value.total_ms;
}

void requireTimingFields(const vso::VSO_ACC_Union::VerifyTimings& timings) {
    ads_vso_benchmark::requireDuration(timings.sanity_ms,
                                       "VSU sanity time");
    ads_vso_benchmark::requireDuration(timings.y_expansion_ms,
                                       "VSU Y expansion time");
    ads_vso_benchmark::requireDuration(timings.y_commitment_ms,
                                       "VSU Y multi-exponentiation time");
    ads_vso_benchmark::requireDuration(timings.divisibility_ms,
                                       "VSU divisibility pairing time");
    ads_vso_benchmark::requireDuration(timings.bezout_ms,
                                       "VSU Bezout pairing time");
    ads_vso_benchmark::requireDuration(timings.total_ms,
                                       "VSU total time");
}

Dataset makeCaseDataset(bool quick,
                        const ads_vso_benchmark::UnionCase& row) {
    return quick ? ads_vso_benchmark::makeQuickDataset()
                 : ads_vso_benchmark::makeUnionDataset(
                       row.m, row.expected_union, row.unique);
}

void runCase(bool quick, const ads_vso_benchmark::UnionCase& row) {
    core::PairingParams pairing = ads_vso_benchmark::loadPaperTypeAProfile();
    ads_vso_benchmark::emitParameterMetadata(pairing,
                                              "vsu_verify_breakdown");
    const mpz_class alpha = ads_vso_benchmark::setupAlpha();
    const Dataset dataset = makeCaseDataset(quick, row);
    ads_vso_benchmark::require(dataset.sets.size() == row.m,
                               "VSU breakdown row has the wrong m");
    ads_vso_benchmark::require(dataset.N == row.expected_union,
                               "VSU breakdown row has the wrong union size");
    const size_t q = std::max({size_t(2), dataset.n + 1, dataset.N});
    ads_vso_benchmark::requireSetupPreconditions(pairing, dataset, alpha);

    core::PolyAccumulator accumulator(&pairing);
    accumulator.setup(q, alpha);
    const core::GroupElement root = core::GroupElement::identity(&pairing);
    const ptt::PublicParams params(&pairing, &accumulator, root, row.m);
    const size_t zr_bytes =
        (mpz_sizeinbase(pairing.getGroupOrder().get_mpz_t(), 2) + 7) / 8;

    // M3 isolates VSU verification: proving with the bounded Bezout witnesses
    // is expensive, so the proof is generated once and reused for all samples.
    const auto prove_start = std::chrono::steady_clock::now();
    const vso::VSO_ACC_UnionProof proof =
        vso::VSO_ACC_Union::prove(params, dataset.sets, dataset.union_answer);
    const auto prove_stop = std::chrono::steady_clock::now();
    const double prove_ms = std::chrono::duration<double, std::milli>(
        prove_stop - prove_start).count();
    ads_vso_benchmark::requireDuration(prove_ms, "VSU breakdown prove time");

    {
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const bool verified = vso::VSO_ACC_Union::verify(params, proof);
        const core::PairingCounters after = core::getPairingCounters();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        ads_vso_benchmark::require(verified,
                                   "VSU breakdown warmup verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedVsoUnionPairings(row.m),
            "VSU breakdown warmup");
    }

    const size_t repetitions = ads_vso_benchmark::measuredRepetitions(quick);
    vso::VSO_ACC_Union::VerifyTimings timing_total{};
    core::PairingCounters measured_counts{};
    bool have_measured_counts = false;
    for (size_t repetition = 0; repetition < repetitions; ++repetition) {
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        vso::VSO_ACC_Union::VerifyTimings timings;
        const bool verified = vso::VSO_ACC_Union::verify(params, proof, &timings);
        const core::PairingCounters after = core::getPairingCounters();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        ads_vso_benchmark::require(verified,
                                   "VSU breakdown measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedVsoUnionPairings(row.m),
            "VSU breakdown measured");
        requireTimingFields(timings);
        if (!have_measured_counts) {
            measured_counts = delta;
            have_measured_counts = true;
        } else {
            ads_vso_benchmark::require(
                delta.pairing_terms == measured_counts.pairing_terms &&
                    delta.pairing_apply_calls ==
                        measured_counts.pairing_apply_calls &&
                    delta.product_pairing_calls ==
                        measured_counts.product_pairing_calls,
                "VSU breakdown measured counter delta changed");
        }
        addTimings(timing_total, timings);
    }

    const auto average = [repetitions](double value) {
        return value / static_cast<double>(repetitions);
    };
    const size_t proof_bytes = proof.proofBytes(zr_bytes);
    const size_t answer_bytes = proof.answerBytes(zr_bytes);
    std::cout << "benchmark=vsu_verify_breakdown"
              << ",candidate=VSO,m=" << row.m
              << ",n=" << dataset.n
              << ",N=" << dataset.N
              << ",q=" << q
              << ",repetitions=" << repetitions
              << ",warmup_repetitions="
              << ads_vso_benchmark::kWarmupRepetitions
              << ",prove_ms=" << prove_ms
              << ",sanity_ms=" << average(timing_total.sanity_ms)
              << ",y_expand_ms=" << average(timing_total.y_expansion_ms)
              << ",y_multiexp_ms=" << average(timing_total.y_commitment_ms)
              << ",div_pairings_ms=" << average(timing_total.divisibility_ms)
              << ",bezout_pairings_ms=" << average(timing_total.bezout_ms)
              << ",total_ms=" << average(timing_total.total_ms)
              << ",paper_pairings=" << 2 * row.m + 1
              << ",expected_online_pairings="
              << ads_vso_benchmark::expectedVsoUnionPairings(row.m)
              << ",measured_pairing_terms=" << measured_counts.pairing_terms
              << ",pairing_apply_calls="
              << measured_counts.pairing_apply_calls
              << ",product_pairing_calls="
              << measured_counts.product_pairing_calls
              << ",proof_payload_bytes=" << proof_bytes
              << ",answer_payload_bytes=" << answer_bytes
              << ",response_payload_bytes=" << proof_bytes + answer_bytes
              << ",zr_bytes=" << zr_bytes << '\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool quick = ads_vso_benchmark::parseQuick(argc, argv);
        for (const auto& row : breakdownCases(quick)) {
            runCase(quick, row);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_failed=" << error.what() << '\n';
        return 1;
    }
}
