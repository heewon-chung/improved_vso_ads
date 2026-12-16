#include "benchmark_common.h"
#include "ptt/ptt_intersection.h"
#include "vso/vso_intersection.h"

#include <chrono>
#include <iostream>
#include <string>
#include <vector>

using namespace ads_vso;
using ads_vso_benchmark::Dataset;

namespace {

struct Measurement {
    double prove_ms = 0;
    double verify_ms = 0;
    core::PairingCounters counters;
    size_t proof_bytes = 0;
    size_t answer_bytes = 0;
    size_t response_bytes = 0;
    size_t aic_digest_bytes = 0;
    size_t aic_witness_bytes = 0;
    size_t acc_proof_bytes = 0;
};

size_t pttDigestBytes(const ptt::PTT_IntersectionProof& proof) {
    size_t total = 0;
    for (const auto& path : proof.aic_proof.paths) {
        for (const auto& digest : path.delta) {
            total += digest.sizeInBytes();
        }
    }
    return total;
}

size_t pttWitnessBytes(const ptt::PTT_IntersectionProof& proof) {
    size_t total = 0;
    for (const auto& path : proof.aic_proof.paths) {
        for (const auto& witness : path.omega) {
            total += witness.sizeInBytes();
        }
    }
    return total;
}

size_t vsoDigestBytes(const vso::VSO_IntersectionProof& proof) {
    size_t total = 0;
    for (const auto& digest : proof.aic_proof.node_digests) {
        total += digest.sizeInBytes();
    }
    return total;
}

size_t vsoWitnessBytes(const vso::VSO_IntersectionProof& proof) {
    size_t total = 0;
    for (const auto& witness : proof.aic_proof.witnesses) {
        total += witness.sizeInBytes();
    }
    return total;
}

void requireStableSizes(const Measurement& first,
                        size_t proof_bytes,
                        size_t answer_bytes,
                        size_t response_bytes,
                        size_t digest_bytes,
                        size_t witness_bytes,
                        size_t acc_proof_bytes,
                        const std::string& label) {
    ads_vso_benchmark::require(
        first.proof_bytes == proof_bytes && first.answer_bytes == answer_bytes &&
            first.response_bytes == response_bytes &&
            first.aic_digest_bytes == digest_bytes &&
            first.aic_witness_bytes == witness_bytes &&
            first.acc_proof_bytes == acc_proof_bytes,
        label + " payload changed between repetitions");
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
    ads_vso_benchmark::require(dataset.sets.size() == row.m,
                               "Full intersection row has the wrong m");
    ads_vso_benchmark::require(dataset.t == row.t,
                               "Full intersection row has the wrong answer size");
    const size_t q = std::max<size_t>(2, dataset.n + 1);
    ads_vso_benchmark::requireSetupPreconditions(pairing, dataset, alpha);

    core::PolyAccumulator accumulator(&pairing);
    accumulator.setup(q, alpha);
    ads::MerkleTree tree(&accumulator);
    tree.buildFromSets(ads_vso_benchmark::asMpz(dataset.sets),
                       pairing.getGroupOrder(), alpha);
    const ads::TreeTopology topology = tree.getTopology();
    const ptt::PublicParams params(&pairing, &accumulator,
                                   tree.getRootDigest(), tree.getNumSets());
    const size_t zr_bytes =
        (mpz_sizeinbase(pairing.getGroupOrder().get_mpz_t(), 2) + 7) / 8;

    {
        const ptt::PTT_IntersectionProof proof =
            ptt::PTT_Intersection::prove(tree, dataset.intersection_answer, params);
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const bool verified = ptt::PTT_Intersection::verify(proof, params);
        const core::PairingCounters after = core::getPairingCounters();
        ads_vso_benchmark::require(verified,
                                   "PTT full intersection warmup verification failed");
        ads_vso_benchmark::requireCounters(
            ads_vso_benchmark::counterDelta(before, after),
            ads_vso_benchmark::expectedPttAicPairings(row.m, topology.depth) +
                ads_vso_benchmark::expectedPttIntersectionPairings(row.m),
            "PTT full intersection warmup");
    }

    Measurement ptt;
    for (size_t repetition = 0;
         repetition < ads_vso_benchmark::measuredRepetitions(quick); ++repetition) {
        const auto prove_start = std::chrono::steady_clock::now();
        const ptt::PTT_IntersectionProof proof =
            ptt::PTT_Intersection::prove(tree, dataset.intersection_answer, params);
        const auto prove_stop = std::chrono::steady_clock::now();
        const double prove_ms = std::chrono::duration<double, std::milli>(
            prove_stop - prove_start).count();
        ads_vso_benchmark::requireDuration(prove_ms,
                                           "PTT full intersection prove time");

        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = ptt::PTT_Intersection::verify(proof, params);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters after = core::getPairingCounters();
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        ads_vso_benchmark::requireDuration(verify_ms,
                                           "PTT full intersection verify time");
        ads_vso_benchmark::require(verified,
                                   "PTT full intersection measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedPttAicPairings(row.m, topology.depth) +
                ads_vso_benchmark::expectedPttIntersectionPairings(row.m),
            "PTT full intersection measured");

        const size_t digest_bytes = pttDigestBytes(proof);
        const size_t witness_bytes = pttWitnessBytes(proof);
        const size_t acc_proof_bytes = proof.acc_proof.proofBytes(zr_bytes);
        const size_t proof_bytes = proof.proofBytes(zr_bytes);
        const size_t answer_bytes = proof.answerBytes(zr_bytes);
        const size_t response_bytes = proof.responseBytes(zr_bytes);
        ads_vso_benchmark::require(
            proof_bytes == digest_bytes + witness_bytes + acc_proof_bytes,
            "PTT full intersection payload decomposition mismatch");
        if (repetition == 0) {
            ptt.prove_ms = prove_ms;
            ptt.verify_ms = verify_ms;
            ptt.counters = delta;
            ptt.proof_bytes = proof_bytes;
            ptt.answer_bytes = answer_bytes;
            ptt.response_bytes = response_bytes;
            ptt.aic_digest_bytes = digest_bytes;
            ptt.aic_witness_bytes = witness_bytes;
            ptt.acc_proof_bytes = acc_proof_bytes;
        } else {
            requireStableSizes(ptt, proof_bytes, answer_bytes, response_bytes,
                                digest_bytes, witness_bytes, acc_proof_bytes,
                                "PTT full intersection");
            ptt.prove_ms += prove_ms;
            ptt.verify_ms += verify_ms;
        }
    }

    {
        const vso::VSO_IntersectionProof proof =
            vso::VSO_Intersection::prove(tree, dataset.intersection_answer, params);
        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const bool verified = vso::VSO_Intersection::verify(proof, params);
        const core::PairingCounters after = core::getPairingCounters();
        ads_vso_benchmark::require(verified,
                                   "VSO full intersection warmup verification failed");
        ads_vso_benchmark::requireCounters(
            ads_vso_benchmark::counterDelta(before, after),
            ads_vso_benchmark::expectedVsoAicPairings(topology.num_leaves) +
                ads_vso_benchmark::expectedVsoIntersectionPairings(),
            "VSO full intersection warmup");
    }

    Measurement vso_measurement;
    for (size_t repetition = 0;
         repetition < ads_vso_benchmark::measuredRepetitions(quick); ++repetition) {
        const auto prove_start = std::chrono::steady_clock::now();
        const vso::VSO_IntersectionProof proof =
            vso::VSO_Intersection::prove(tree, dataset.intersection_answer, params);
        const auto prove_stop = std::chrono::steady_clock::now();
        const double prove_ms = std::chrono::duration<double, std::milli>(
            prove_stop - prove_start).count();
        ads_vso_benchmark::requireDuration(prove_ms,
                                           "VSO full intersection prove time");

        core::resetPairingCounters();
        const core::PairingCounters before = core::getPairingCounters();
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = vso::VSO_Intersection::verify(proof, params);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters after = core::getPairingCounters();
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(before, after);
        ads_vso_benchmark::requireDuration(verify_ms,
                                           "VSO full intersection verify time");
        ads_vso_benchmark::require(verified,
                                   "VSO full intersection measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedVsoAicPairings(topology.num_leaves) +
                ads_vso_benchmark::expectedVsoIntersectionPairings(),
            "VSO full intersection measured");

        const size_t digest_bytes = vsoDigestBytes(proof);
        const size_t witness_bytes = vsoWitnessBytes(proof);
        const size_t acc_proof_bytes = proof.acc_proof.proofBytes(zr_bytes);
        const size_t proof_bytes = proof.proofBytes(zr_bytes);
        const size_t answer_bytes = proof.answerBytes(zr_bytes);
        const size_t response_bytes = proof.responseBytes(zr_bytes);
        ads_vso_benchmark::require(
            proof_bytes == digest_bytes + witness_bytes + acc_proof_bytes,
            "VSO full intersection payload decomposition mismatch");
        if (repetition == 0) {
            vso_measurement.prove_ms = prove_ms;
            vso_measurement.verify_ms = verify_ms;
            vso_measurement.counters = delta;
            vso_measurement.proof_bytes = proof_bytes;
            vso_measurement.answer_bytes = answer_bytes;
            vso_measurement.response_bytes = response_bytes;
            vso_measurement.aic_digest_bytes = digest_bytes;
            vso_measurement.aic_witness_bytes = witness_bytes;
            vso_measurement.acc_proof_bytes = acc_proof_bytes;
        } else {
            requireStableSizes(vso_measurement, proof_bytes, answer_bytes,
                                response_bytes, digest_bytes, witness_bytes,
                                acc_proof_bytes, "VSO full intersection");
            vso_measurement.prove_ms += prove_ms;
            vso_measurement.verify_ms += verify_ms;
        }
    }

    const size_t repetitions = ads_vso_benchmark::measuredRepetitions(quick);
    std::cout << "benchmark=full_intersection_comparison"
              << ",candidate=PTT,m=" << row.m
              << ",n=" << dataset.n
              << ",M=" << topology.num_leaves
              << ",d=" << topology.depth
              << ",q=" << q
              << ",t=" << dataset.t
              << ",answer_size=" << dataset.intersection_answer.size()
              << ",repetitions=" << repetitions
              << ",warmup_repetitions=" << ads_vso_benchmark::kWarmupRepetitions
              << ",prove_ms=" << ptt.prove_ms / repetitions
              << ",verify_ms=" << ptt.verify_ms / repetitions
              << ",paper_pairings="
              << ads_vso_benchmark::expectedPttAicPairings(row.m, topology.depth) +
                     ads_vso_benchmark::expectedPttIntersectionPairings(row.m)
              << ",expected_online_pairings="
              << ads_vso_benchmark::expectedPttAicPairings(row.m, topology.depth) +
                     ads_vso_benchmark::expectedPttIntersectionPairings(row.m)
              << ",measured_pairing_terms=" << ptt.counters.pairing_terms
              << ",pairing_apply_calls=" << ptt.counters.pairing_apply_calls
              << ",product_pairing_calls=" << ptt.counters.product_pairing_calls
              << ",proof_payload_bytes=" << ptt.proof_bytes
              << ",answer_payload_bytes=" << ptt.answer_bytes
              << ",response_payload_bytes=" << ptt.response_bytes
              << ",aic_digest_bytes=" << ptt.aic_digest_bytes
              << ",aic_witness_bytes=" << ptt.aic_witness_bytes
              << ",acc_proof_payload_bytes=" << ptt.acc_proof_bytes
              << ",zr_bytes=" << zr_bytes << '\n';
    std::cout << "benchmark=full_intersection_comparison"
              << ",candidate=VSO,m=" << row.m
              << ",n=" << dataset.n
              << ",M=" << topology.num_leaves
              << ",d=" << topology.depth
              << ",q=" << q
              << ",t=" << dataset.t
              << ",answer_size=" << dataset.intersection_answer.size()
              << ",repetitions=" << repetitions
              << ",warmup_repetitions=" << ads_vso_benchmark::kWarmupRepetitions
              << ",prove_ms=" << vso_measurement.prove_ms / repetitions
              << ",verify_ms=" << vso_measurement.verify_ms / repetitions
              << ",paper_pairings=" << 4 * row.m
              << ",expected_online_pairings="
              << ads_vso_benchmark::expectedVsoAicPairings(topology.num_leaves) +
                     ads_vso_benchmark::expectedVsoIntersectionPairings()
              << ",measured_pairing_terms=" << vso_measurement.counters.pairing_terms
              << ",pairing_apply_calls=" << vso_measurement.counters.pairing_apply_calls
              << ",product_pairing_calls=" << vso_measurement.counters.product_pairing_calls
              << ",proof_payload_bytes=" << vso_measurement.proof_bytes
              << ",answer_payload_bytes=" << vso_measurement.answer_bytes
              << ",response_payload_bytes=" << vso_measurement.response_bytes
              << ",aic_digest_bytes=" << vso_measurement.aic_digest_bytes
              << ",aic_witness_bytes=" << vso_measurement.aic_witness_bytes
              << ",acc_proof_payload_bytes=" << vso_measurement.acc_proof_bytes
              << ",zr_bytes=" << zr_bytes << '\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool quick = ads_vso_benchmark::parseQuick(argc, argv);
        const mpz_class alpha = ads_vso_benchmark::setupAlpha();
        core::PairingParams pairing = ads_vso_benchmark::loadPaperTypeAProfile();
        ads_vso_benchmark::emitParameterMetadata(
            pairing, "full_intersection_comparison");
        for (const auto& row : ads_vso_benchmark::intersectionCases(quick)) {
            runCase(quick, row, pairing, alpha);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_failed=" << error.what() << '\n';
        return 1;
    }
}
