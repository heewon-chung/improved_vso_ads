#include "benchmark_common.h"
#include "vso/vso_acc_intersection.h"

#include <chrono>
#include <iostream>
#include <string>
#include <vector>

using namespace ads_vso;
using ads_vso_benchmark::Dataset;

namespace {

std::vector<ads_vso_benchmark::IntersectionCase> breakdownCases(bool quick) {
    if (quick) {
        return {{3, 1, 2}};
    }
    return {{64, 100, 20},
            {128, 100, 20},
            {256, 100, 20},
            {512, 100, 20},
            {1024, 100, 20}};
}

bool includesRhsMicrocomparison(bool quick, size_t m) {
    return quick || m == 64 || m == 1024;
}

core::GroupElement naiveRhs(
    const std::vector<core::GroupElement>& bases,
    const std::vector<mpz_class>& weights,
    core::PairingParams* pairing) {
    core::GroupElement result = core::GroupElement::identity(pairing);
    for (size_t i = 0; i < bases.size(); ++i) {
        result *= bases[i].pow(weights[i]);
    }
    return result;
}

void addTimings(vso::VSO_ACC_Intersection::VerifyTimings& total,
                const vso::VSO_ACC_Intersection::VerifyTimings& value) {
    total.sanity_ms += value.sanity_ms;
    total.gcd_ms += value.gcd_ms;
    total.weights_ms += value.weights_ms;
    total.weight_coefficients_ms += value.weight_coefficients_ms;
    total.fold_sum_ms += value.fold_sum_ms;
    total.fold_multiexp_ms += value.fold_multiexp_ms;
    total.rhs_multiexp_ms += value.rhs_multiexp_ms;
    total.g_acc_ms += value.g_acc_ms;
    total.pairing_ms += value.pairing_ms;
    total.total_ms += value.total_ms;
}

void requireTimingFields(const vso::VSO_ACC_Intersection::VerifyTimings& timings) {
    ads_vso_benchmark::requireDuration(timings.sanity_ms, "VSI sanity time");
    ads_vso_benchmark::requireDuration(timings.gcd_ms, "VSI gcd time");
    ads_vso_benchmark::requireDuration(timings.weights_ms, "VSI weights time");
    ads_vso_benchmark::requireDuration(timings.weight_coefficients_ms,
                                       "VSI weighted-coefficients time");
    ads_vso_benchmark::requireDuration(timings.fold_sum_ms,
                                       "VSI fold-sum time");
    ads_vso_benchmark::requireDuration(timings.fold_multiexp_ms,
                                       "VSI fold-multiexp time");
    ads_vso_benchmark::requireDuration(timings.rhs_multiexp_ms,
                                       "VSI RHS multi-exponentiation time");
    ads_vso_benchmark::requireDuration(timings.g_acc_ms, "VSI G accumulator time");
    ads_vso_benchmark::requireDuration(timings.pairing_ms, "VSI pairing time");
    ads_vso_benchmark::requireDuration(timings.total_ms, "VSI total time");
}

Dataset makeCaseDataset(bool quick, const ads_vso_benchmark::IntersectionCase& row) {
    return quick ? ads_vso_benchmark::makeQuickDataset()
                 : ads_vso_benchmark::makeIntersectionDataset(
                       row.m, row.t, row.unique);
}

void runCase(bool quick,
             const ads_vso_benchmark::IntersectionCase& row,
             core::PairingParams& pairing,
             const mpz_class& alpha) {
    const Dataset dataset = makeCaseDataset(quick, row);
    const bool rhs_microcomparison = includesRhsMicrocomparison(quick, row.m);
    const size_t q = std::max<size_t>(2, dataset.n + 1);
    ads_vso_benchmark::requireSetupPreconditions(pairing, dataset, alpha);

    core::PolyAccumulator accumulator(&pairing);
    accumulator.setup(q, alpha);
    const core::GroupElement root = core::GroupElement::identity(&pairing);
    const ptt::PublicParams params(&pairing, &accumulator, root, row.m);
    const size_t zr_bytes =
        (mpz_sizeinbase(pairing.getGroupOrder().get_mpz_t(), 2) + 7) / 8;
    const ads::TreeTopology topology = ads_vso_benchmark::topologyFor(row.m);

    {
        const vso::VSO_ACC_IntersectionProof proof =
            vso::VSO_ACC_Intersection::prove(params, dataset.sets,
                                              dataset.intersection_answer);
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const bool verified = vso::VSO_ACC_Intersection::verify(params, proof, nullptr);
        const core::PairingCounters after = core::getPairingCounters();
        ads_vso_benchmark::require(verified, "VSI breakdown warmup verification failed");
        ads_vso_benchmark::requireCounters(
            ads_vso_benchmark::counterDelta(before, after),
            ads_vso_benchmark::expectedVsoIntersectionPairings(),
            "VSI breakdown warmup");
        if (rhs_microcomparison) {
            const std::vector<mpz_class> weights =
                vso::VSO_ACC_Intersection::deriveWeights(params, proof);
            const core::GroupElement naive_rhs =
                naiveRhs(proof.acc_values, weights, &pairing);
            const core::GroupElement multiexp_rhs = core::GroupElement::multiExp(
                proof.acc_values, weights, &pairing);
            ads_vso_benchmark::require(naive_rhs == multiexp_rhs,
                                       "VSI RHS warmup disagrees");
        }
    }

    const size_t repetitions = ads_vso_benchmark::measuredRepetitions(quick);
    vso::VSO_ACC_Intersection::VerifyTimings timing_total{};
    double prove_total = 0;
    double verify_total = 0;
    double rhs_naive_total = 0;
    double rhs_multiexp_total = 0;
    size_t proof_bytes = 0;
    size_t answer_bytes = 0;
    core::PairingCounters measured_counts{};

    for (size_t repetition = 0; repetition < repetitions; ++repetition) {
        const auto prove_start = std::chrono::steady_clock::now();
        const vso::VSO_ACC_IntersectionProof proof =
            vso::VSO_ACC_Intersection::prove(params, dataset.sets,
                                              dataset.intersection_answer);
        const auto prove_stop = std::chrono::steady_clock::now();
        const double prove_ms = std::chrono::duration<double, std::milli>(
            prove_stop - prove_start).count();
        ads_vso_benchmark::requireDuration(prove_ms, "VSI breakdown prove time");

        if (rhs_microcomparison) {
            const std::vector<mpz_class> weights =
                vso::VSO_ACC_Intersection::deriveWeights(params, proof);
            const auto naive_start = std::chrono::steady_clock::now();
            const core::GroupElement naive_rhs =
                naiveRhs(proof.acc_values, weights, &pairing);
            const auto naive_stop = std::chrono::steady_clock::now();
            const double naive_ms = std::chrono::duration<double, std::milli>(
                naive_stop - naive_start).count();

            const auto multi_start = std::chrono::steady_clock::now();
            const core::GroupElement multiexp_rhs = core::GroupElement::multiExp(
                proof.acc_values, weights, &pairing);
            const auto multi_stop = std::chrono::steady_clock::now();
            const double multiexp_ms = std::chrono::duration<double, std::milli>(
                multi_stop - multi_start).count();
            ads_vso_benchmark::requireDuration(naive_ms, "VSI naive RHS time");
            ads_vso_benchmark::requireDuration(multiexp_ms, "VSI multi-exp RHS time");
            ads_vso_benchmark::require(naive_rhs == multiexp_rhs,
                                       "VSI RHS microcomparison disagrees");
            rhs_naive_total += naive_ms;
            rhs_multiexp_total += multiexp_ms;
        }

        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        vso::VSO_ACC_Intersection::VerifyTimings timings;
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = vso::VSO_ACC_Intersection::verify(
            params, proof, &timings);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters after = core::getPairingCounters();
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        ads_vso_benchmark::requireDuration(verify_ms, "VSI breakdown verify time");
        ads_vso_benchmark::require(verified,
                                   "VSI breakdown measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedVsoIntersectionPairings(),
            "VSI breakdown measured");
        if (repetition == 0) {
            measured_counts = delta;
        } else {
            ads_vso_benchmark::require(
                delta.pairing_terms == measured_counts.pairing_terms &&
                    delta.pairing_apply_calls == measured_counts.pairing_apply_calls &&
                    delta.product_pairing_calls == measured_counts.product_pairing_calls,
                "VSI breakdown measured counter delta changed");
        }
        requireTimingFields(timings);
        addTimings(timing_total, timings);
        prove_total += prove_ms;
        verify_total += verify_ms;

        const size_t current_proof_bytes = proof.proofBytes(zr_bytes);
        const size_t current_answer_bytes = proof.answerBytes(zr_bytes);
        if (repetition == 0) {
            proof_bytes = current_proof_bytes;
            answer_bytes = current_answer_bytes;
        } else {
            ads_vso_benchmark::require(
                proof_bytes == current_proof_bytes && answer_bytes == current_answer_bytes,
                "VSI breakdown payload changed between repetitions");
        }
    }

    const auto average = [repetitions](double value) {
        return value / static_cast<double>(repetitions);
    };
    const auto& timing = timing_total;
    const std::string rhs_naive_output = rhs_microcomparison
        ? std::to_string(average(rhs_naive_total))
        : "NA";
    const std::string rhs_multiexp_output = rhs_microcomparison
        ? std::to_string(average(rhs_multiexp_total))
        : "NA";
    std::cout << "benchmark=vsi_verify_breakdown"
              << ",candidate=VSO,m=" << row.m
              << ",n=" << dataset.n
              << ",M=" << topology.num_leaves
              << ",d=" << topology.depth
              << ",q=" << q
              << ",t=" << dataset.t
              << ",N=" << dataset.N
              << ",answer_size=" << dataset.intersection_answer.size()
              << ",repetitions=" << repetitions
              << ",warmup_repetitions=" << ads_vso_benchmark::kWarmupRepetitions
              << ",prove_ms=" << average(prove_total)
              << ",verify_ms=" << average(verify_total)
              << ",paper_pairings=2"
              << ",expected_online_pairings=2"
              << ",measured_pairing_terms=" << measured_counts.pairing_terms
              << ",pairing_apply_calls=" << measured_counts.pairing_apply_calls
              << ",product_pairing_calls=" << measured_counts.product_pairing_calls
              << ",proof_payload_bytes=" << proof_bytes
              << ",answer_payload_bytes=" << answer_bytes
              << ",response_payload_bytes=" << proof_bytes + answer_bytes
              << ",rhs_naive_ms=" << rhs_naive_output
              << ",rhs_multiexp_micro_ms=" << rhs_multiexp_output
              << ",sanity_ms=" << average(timing.sanity_ms)
              << ",gcd_ms=" << average(timing.gcd_ms)
              << ",weights_ms=" << average(timing.weights_ms)
              << ",weight_coefficients_ms=" << average(timing.weight_coefficients_ms)
              << ",fold_sum_ms=" << average(timing.fold_sum_ms)
              << ",fold_multiexp_ms=" << average(timing.fold_multiexp_ms)
              << ",rhs_multiexp_ms=" << average(timing.rhs_multiexp_ms)
              << ",g_acc_ms=" << average(timing.g_acc_ms)
              << ",pairing_ms=" << average(timing.pairing_ms)
              << ",total_ms=" << average(timing.total_ms)
              << ",zr_bytes=" << zr_bytes << '\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool quick = ads_vso_benchmark::parseQuick(argc, argv);
        const mpz_class alpha = ads_vso_benchmark::setupAlpha();
        core::PairingParams pairing = ads_vso_benchmark::loadPaperTypeAProfile();
        ads_vso_benchmark::emitParameterMetadata(pairing,
                                                  "vsi_verify_breakdown");
        const auto rows = breakdownCases(quick);
        for (const auto& row : rows) {
            runCase(quick, row, pairing, alpha);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_failed=" << error.what() << '\n';
        return 1;
    }
}
