#include "benchmark_common.h"
#include "ptt/ptt_acc_intersection.h"
#include "vso/vso_acc_intersection.h"
#include "vso/vso_acc_union.h"

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace ads_vso;

namespace {

class UsageError final : public std::runtime_error {
public:
    UsageError() : std::runtime_error("Usage: smoke_gate [--enforce]") {}
};

bool parseEnforce(int argc, char** argv) {
    if (argc == 1) {
        return false;
    }
    if (argc == 2 && std::string(argv[1]) == "--enforce") {
        return true;
    }
    throw UsageError();
}

struct CandidateMeasurement {
    double verify_avg_ms = 0;
    core::PairingCounters counters;
};

struct PointMeasurement {
    size_t m = 0;
    CandidateMeasurement ptt;
    CandidateMeasurement vso;
};

void emitCounters(const std::string& operation,
                  const std::string& candidate,
                  size_t m,
                  const std::string& phase,
                  size_t repetition,
                  const core::PairingCounters& counters) {
    std::cerr << "counters=" << operation
              << ",candidate=" << candidate
              << ",m=" << m
              << ",phase=" << phase
              << ",repetition=" << repetition
              << ",pairing_terms=" << counters.pairing_terms
              << ",pairing_apply_calls=" << counters.pairing_apply_calls
              << ",product_pairing_calls="
              << counters.product_pairing_calls << '\n';
}

void requirePositiveFinite(double value, const std::string& label) {
    ads_vso_benchmark::requireDuration(value, label);
    ads_vso_benchmark::require(std::isfinite(value) && value > 0,
                               label + " must be finite and positive");
}

CandidateMeasurement measurePtt(const ptt::PublicParams& params,
                                const ads_vso_benchmark::Dataset& dataset,
                                size_t m) {
    const auto prove_start = std::chrono::steady_clock::now();
    const ptt::PTT_ACC_IntersectionProof proof =
        ptt::PTT_ACC_Intersection::prove(params, dataset.sets,
                                         dataset.intersection_answer);
    const auto prove_stop = std::chrono::steady_clock::now();
    const double prove_ms = std::chrono::duration<double, std::milli>(
        prove_stop - prove_start).count();
    ads_vso_benchmark::requireDuration(prove_ms, "Smoke PTT prove time");

    core::resetPairingCounters();
    const core::PairingCounters warmup_before = core::getPairingCounters();
    const bool warmup_verified = ptt::PTT_ACC_Intersection::verify(params, proof);
    const core::PairingCounters warmup_after = core::getPairingCounters();
    const core::PairingCounters warmup_delta =
        ads_vso_benchmark::counterDelta(warmup_before, warmup_after);
    emitCounters("VSI", "PTT", m, "warmup", 0, warmup_delta);
    ads_vso_benchmark::require(warmup_verified,
                               "Smoke PTT warmup verification failed");
    ads_vso_benchmark::requireCounters(
        warmup_delta,
        ads_vso_benchmark::expectedPttIntersectionPairings(m),
        "Smoke PTT warmup");

    constexpr size_t kMeasuredRepetitions = 10;
    double verify_total_ms = 0;
    core::PairingCounters measured_counts{};
    for (size_t repetition = 0; repetition < kMeasuredRepetitions;
         ++repetition) {
        // Keep reset, counter reads, validation, and stderr output outside the
        // external wall-clock window. The timed call is the untimed overload.
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = ptt::PTT_ACC_Intersection::verify(params, proof);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters after = core::getPairingCounters();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        emitCounters("VSI", "PTT", m, "measured", repetition, delta);
        ads_vso_benchmark::requireDuration(verify_ms,
                                           "Smoke PTT verify time");
        ads_vso_benchmark::require(verified,
                                   "Smoke PTT measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedPttIntersectionPairings(m),
            "Smoke PTT measured");
        if (repetition == 0) {
            measured_counts = delta;
        } else {
            ads_vso_benchmark::require(
                delta.pairing_terms == measured_counts.pairing_terms &&
                    delta.pairing_apply_calls ==
                        measured_counts.pairing_apply_calls &&
                    delta.product_pairing_calls ==
                        measured_counts.product_pairing_calls,
                "Smoke PTT measured counter delta changed");
        }
        verify_total_ms += verify_ms;
    }

    const double average = verify_total_ms /
                           static_cast<double>(kMeasuredRepetitions);
    requirePositiveFinite(average, "Smoke PTT verify average");
    (void)prove_ms;
    return {average, measured_counts};
}

CandidateMeasurement measureVso(const ptt::PublicParams& params,
                                const ads_vso_benchmark::Dataset& dataset,
                                size_t m) {
    const auto prove_start = std::chrono::steady_clock::now();
    const vso::VSO_ACC_IntersectionProof proof =
        vso::VSO_ACC_Intersection::prove(params, dataset.sets,
                                          dataset.intersection_answer);
    const auto prove_stop = std::chrono::steady_clock::now();
    const double prove_ms = std::chrono::duration<double, std::milli>(
        prove_stop - prove_start).count();
    ads_vso_benchmark::requireDuration(prove_ms, "Smoke VSO prove time");

    core::resetPairingCounters();
    const core::PairingCounters warmup_before = core::getPairingCounters();
    const bool warmup_verified = vso::VSO_ACC_Intersection::verify(params, proof);
    const core::PairingCounters warmup_after = core::getPairingCounters();
    const core::PairingCounters warmup_delta =
        ads_vso_benchmark::counterDelta(warmup_before, warmup_after);
    emitCounters("VSI", "VSO", m, "warmup", 0, warmup_delta);
    ads_vso_benchmark::require(warmup_verified,
                               "Smoke VSO warmup verification failed");
    ads_vso_benchmark::requireCounters(
        warmup_delta,
        ads_vso_benchmark::expectedVsoIntersectionPairings(),
        "Smoke VSO warmup");

    constexpr size_t kMeasuredRepetitions = 10;
    double verify_total_ms = 0;
    core::PairingCounters measured_counts{};
    for (size_t repetition = 0; repetition < kMeasuredRepetitions;
         ++repetition) {
        // Keep reset, counter reads, validation, and stderr output outside the
        // external wall-clock window. The timed call is the untimed overload.
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = vso::VSO_ACC_Intersection::verify(params, proof);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters after = core::getPairingCounters();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        emitCounters("VSI", "VSO", m, "measured", repetition, delta);
        ads_vso_benchmark::requireDuration(verify_ms,
                                           "Smoke VSO verify time");
        ads_vso_benchmark::require(verified,
                                   "Smoke VSO measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedVsoIntersectionPairings(),
            "Smoke VSO measured");
        if (repetition == 0) {
            measured_counts = delta;
        } else {
            ads_vso_benchmark::require(
                delta.pairing_terms == measured_counts.pairing_terms &&
                    delta.pairing_apply_calls ==
                        measured_counts.pairing_apply_calls &&
                    delta.product_pairing_calls ==
                        measured_counts.product_pairing_calls,
                "Smoke VSO measured counter delta changed");
        }
        verify_total_ms += verify_ms;
    }

    const double average = verify_total_ms /
                           static_cast<double>(kMeasuredRepetitions);
    requirePositiveFinite(average, "Smoke VSO verify average");
    (void)prove_ms;
    return {average, measured_counts};
}

PointMeasurement runVsiPoint(core::PairingParams& pairing,
                             core::PolyAccumulator& accumulator,
                             const ads_vso_benchmark::Dataset& dataset,
                             size_t m) {
    ads_vso_benchmark::require(dataset.sets.size() == m,
                               "Smoke VSI dataset has the wrong m");
    ads_vso_benchmark::require(dataset.t == 100,
                               "Smoke VSI dataset has the wrong answer size");
    const core::GroupElement root = core::GroupElement::identity(&pairing);
    const ptt::PublicParams params(&pairing, &accumulator, root, m);
    PointMeasurement result;
    result.m = m;
    result.ptt = measurePtt(params, dataset, m);
    result.vso = measureVso(params, dataset, m);
    return result;
}

void runVsuCounterGate(core::PairingParams& pairing,
                       core::PolyAccumulator& accumulator,
                       const ads_vso_benchmark::Dataset& dataset) {
    constexpr size_t kM = 8;
    const core::GroupElement root = core::GroupElement::identity(&pairing);
    const ptt::PublicParams params(&pairing, &accumulator, root, kM);
    // G3 is a counter invariant, so this cheap union leg performs one proof
    // and one untimed verification instead of acting as a timing threshold.
    const vso::VSO_ACC_UnionProof proof =
        vso::VSO_ACC_Union::prove(params, dataset.sets, dataset.union_answer);
    core::resetPairingCounters();
    const core::PairingCounters before = core::getPairingCounters();
    const bool verified = vso::VSO_ACC_Union::verify(params, proof);
    const core::PairingCounters after = core::getPairingCounters();
    const core::PairingCounters delta =
        ads_vso_benchmark::counterDelta(before, after);
    emitCounters("VSU", "VSO", kM, "g3", 0, delta);
    ads_vso_benchmark::require(verified,
                               "Smoke VSU G3 verification failed");
    ads_vso_benchmark::requireCounters(
        delta,
        ads_vso_benchmark::expectedVsoUnionPairings(kM),
        "Smoke VSU G3");
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool enforce = parseEnforce(argc, argv);
        core::PairingParams pairing =
            ads_vso_benchmark::loadPaperTypeAProfile();
        ads_vso_benchmark::emitParameterMetadata(pairing, "smoke_gate");
        const mpz_class alpha = ads_vso_benchmark::setupAlpha();

        const auto vsi64 = ads_vso_benchmark::makeIntersectionDataset(64, 100, 20);
        const auto vsi1024 =
            ads_vso_benchmark::makeIntersectionDataset(1024, 100, 20);
        ads_vso_benchmark::requireSetupPreconditions(pairing, vsi64, alpha);
        ads_vso_benchmark::requireSetupPreconditions(pairing, vsi1024, alpha);

        // Both Scenario A points use the same q=121 intersection SRS.
        core::PolyAccumulator intersection_accumulator(&pairing);
        intersection_accumulator.setup(121, alpha);
        const PointMeasurement point64 =
            runVsiPoint(pairing, intersection_accumulator, vsi64, 64);
        const PointMeasurement point1024 =
            runVsiPoint(pairing, intersection_accumulator, vsi1024, 1024);

        const auto vsu = ads_vso_benchmark::makeUnionDataset(8, 379, 47);
        ads_vso_benchmark::requireSetupPreconditions(pairing, vsu, alpha);
        // The union leg gets a separate q=379 SRS context as required by G3.
        core::PolyAccumulator union_accumulator(&pairing);
        union_accumulator.setup(379, alpha);
        runVsuCounterGate(pairing, union_accumulator, vsu);

        const bool g1_64 = point64.vso.verify_avg_ms < 80.0;
        const bool g1_1024 = point1024.vso.verify_avg_ms < 300.0;
        const double speedup64 =
            point64.ptt.verify_avg_ms / point64.vso.verify_avg_ms;
        const double speedup1024 =
            point1024.ptt.verify_avg_ms / point1024.vso.verify_avg_ms;
        requirePositiveFinite(speedup64, "Smoke G2 m=64 speedup");
        requirePositiveFinite(speedup1024, "Smoke G2 m=1024 speedup");
        const bool g2_64 = speedup64 > 1.5;
        const bool g2_1024 = speedup1024 > 1.5;

        std::cout << "gate=G1,m=64,vso_acc_verify_avg_ms="
                  << point64.vso.verify_avg_ms
                  << ",threshold_ms=80,pass=" << (g1_64 ? 1 : 0) << '\n';
        std::cout << "gate=G1,m=1024,vso_acc_verify_avg_ms="
                  << point1024.vso.verify_avg_ms
                  << ",threshold_ms=300,pass=" << (g1_1024 ? 1 : 0) << '\n';
        std::cout << "gate=G2,m=64,ptt_acc_verify_avg_ms="
                  << point64.ptt.verify_avg_ms << ",speedup=" << speedup64
                  << ",threshold=1.5,pass=" << (g2_64 ? 1 : 0) << '\n';
        std::cout << "gate=G2,m=1024,ptt_acc_verify_avg_ms="
                  << point1024.ptt.verify_avg_ms << ",speedup=" << speedup1024
                  << ",threshold=1.5,pass=" << (g2_1024 ? 1 : 0) << '\n';
        std::cout << "gate=G3,check=vsi_pairings_2,pass=1\n";
        std::cout << "gate=G3,check=vsu_pairings_2m_plus_1,m=8,pass=1\n";

        const bool all_thresholds_pass = g1_64 && g1_1024 && g2_64 && g2_1024;
        return enforce && !all_thresholds_pass ? 1 : 0;
    } catch (const UsageError& error) {
        std::cerr << error.what() << '\n';
        return 64;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_failed=" << error.what() << '\n';
        return 1;
    }
}
