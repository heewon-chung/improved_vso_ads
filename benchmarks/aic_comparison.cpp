#include "benchmark_common.h"
#include "ptt/ptt_aic.h"
#include "ptt/ptt_types.h"
#include "vso/vso_aic.h"

#include <chrono>
#include <iostream>
#include <string>
#include <vector>

using namespace ads_vso;

namespace {

struct Measurement {
    double prove_ms = 0;
    double verify_ms = 0;
    core::PairingCounters counters;
    size_t proof_bytes = 0;
    size_t answer_bytes = 0;
    size_t response_bytes = 0;
    size_t digest_bytes = 0;
    size_t witness_bytes = 0;
};

size_t pathDigestBytes(const ptt::PTT_AICProof& proof) {
    size_t total = 0;
    for (const auto& path : proof.paths) {
        for (const auto& digest : path.delta) {
            total += digest.sizeInBytes();
        }
    }
    return total;
}

size_t pathWitnessBytes(const ptt::PTT_AICProof& proof) {
    size_t total = 0;
    for (const auto& path : proof.paths) {
        for (const auto& witness : path.omega) {
            total += witness.sizeInBytes();
        }
    }
    return total;
}

size_t vsoDigestBytes(const vso::VSO_AICProof& proof) {
    size_t total = 0;
    for (const auto& digest : proof.node_digests) {
        total += digest.sizeInBytes();
    }
    return total;
}

size_t vsoWitnessBytes(const vso::VSO_AICProof& proof) {
    size_t total = 0;
    for (const auto& witness : proof.witnesses) {
        total += witness.sizeInBytes();
    }
    return total;
}

void requireStableSizes(const Measurement& first,
                        size_t proof_bytes,
                        size_t answer_bytes,
                        size_t digest_bytes,
                        size_t witness_bytes,
                        const std::string& label) {
    ads_vso_benchmark::require(
        first.proof_bytes == proof_bytes && first.answer_bytes == answer_bytes &&
            first.digest_bytes == digest_bytes && first.witness_bytes == witness_bytes,
        label + " payload changed between repetitions");
}

void runCase(bool quick,
             size_t m,
             core::PairingParams& pairing,
             const mpz_class& alpha) {
    const auto dataset = quick ? ads_vso_benchmark::makeQuickDataset()
                               : ads_vso_benchmark::makeAicDataset(m);
    ads_vso_benchmark::require(dataset.sets.size() == m,
                               "AIC dataset has the wrong m");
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
        const ptt::PTT_AICProof warmup_proof = ptt::PTT_AIC::prove(tree, params);
        core::resetPairingCounters();
        const bool warmup_ok = ptt::PTT_AIC::verify(warmup_proof, params);
        const core::PairingCounters warmup_counts = core::getPairingCounters();
        ads_vso_benchmark::require(warmup_ok, "PTT AIC warmup verification failed");
        ads_vso_benchmark::requireCounters(
            warmup_counts,
            ads_vso_benchmark::expectedPttAicPairings(m, topology.depth),
            "PTT AIC warmup");
    }

    Measurement ptt;
    for (size_t repetition = 0;
         repetition < ads_vso_benchmark::measuredRepetitions(quick); ++repetition) {
        const auto prove_start = std::chrono::steady_clock::now();
        const ptt::PTT_AICProof proof = ptt::PTT_AIC::prove(tree, params);
        const auto prove_stop = std::chrono::steady_clock::now();
        const double prove_ms = std::chrono::duration<double, std::milli>(
            prove_stop - prove_start).count();
        ads_vso_benchmark::requireDuration(prove_ms, "PTT AIC prove time");

        core::resetPairingCounters();
        const core::PairingCounters verify_before = core::getPairingCounters();
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = ptt::PTT_AIC::verify(proof, params);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters verify_after = core::getPairingCounters();
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(verify_before, verify_after);
        ads_vso_benchmark::requireDuration(verify_ms, "PTT AIC verify time");
        ads_vso_benchmark::require(verified, "PTT AIC measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedPttAicPairings(m, topology.depth),
            "PTT AIC measured");

        const size_t proof_bytes = proof.proofBytes();
        const size_t answer_bytes = proof.answerBytes();
        const size_t digest_bytes = pathDigestBytes(proof);
        const size_t witness_bytes = pathWitnessBytes(proof);
        ads_vso_benchmark::require(proof_bytes == digest_bytes + witness_bytes,
                                   "PTT AIC payload decomposition mismatch");
        if (repetition == 0) {
            ptt.prove_ms = prove_ms;
            ptt.verify_ms = verify_ms;
            ptt.counters = delta;
            ptt.proof_bytes = proof_bytes;
            ptt.answer_bytes = answer_bytes;
            ptt.response_bytes = proof_bytes + answer_bytes;
            ptt.digest_bytes = digest_bytes;
            ptt.witness_bytes = witness_bytes;
        } else {
            requireStableSizes(ptt, proof_bytes, answer_bytes,
                                digest_bytes, witness_bytes, "PTT AIC");
            ptt.prove_ms += prove_ms;
            ptt.verify_ms += verify_ms;
        }
    }

    {
        const vso::VSO_AICProof warmup_proof = vso::VSO_AIC::prove(tree, params);
        core::resetPairingCounters();
        const bool warmup_ok = vso::VSO_AIC::verify(warmup_proof, params);
        const core::PairingCounters warmup_counts = core::getPairingCounters();
        ads_vso_benchmark::require(warmup_ok, "VSO AIC warmup verification failed");
        ads_vso_benchmark::requireCounters(
            warmup_counts,
            ads_vso_benchmark::expectedVsoAicPairings(topology.num_leaves),
            "VSO AIC warmup");
    }

    Measurement vso_measurement;
    for (size_t repetition = 0;
         repetition < ads_vso_benchmark::measuredRepetitions(quick); ++repetition) {
        const auto prove_start = std::chrono::steady_clock::now();
        const vso::VSO_AICProof proof = vso::VSO_AIC::prove(tree, params);
        const auto prove_stop = std::chrono::steady_clock::now();
        const double prove_ms = std::chrono::duration<double, std::milli>(
            prove_stop - prove_start).count();
        ads_vso_benchmark::requireDuration(prove_ms, "VSO AIC prove time");

        core::resetPairingCounters();
        const core::PairingCounters verify_before = core::getPairingCounters();
        const auto verify_start = std::chrono::steady_clock::now();
        const bool verified = vso::VSO_AIC::verify(proof, params);
        const auto verify_stop = std::chrono::steady_clock::now();
        const core::PairingCounters verify_after = core::getPairingCounters();
        const double verify_ms = std::chrono::duration<double, std::milli>(
            verify_stop - verify_start).count();
        const core::PairingCounters delta =
            ads_vso_benchmark::counterDelta(verify_before, verify_after);
        ads_vso_benchmark::requireDuration(verify_ms, "VSO AIC verify time");
        ads_vso_benchmark::require(verified, "VSO AIC measured verification failed");
        ads_vso_benchmark::requireCounters(
            delta,
            ads_vso_benchmark::expectedVsoAicPairings(topology.num_leaves),
            "VSO AIC measured");

        const size_t proof_bytes = proof.proofBytes();
        const size_t answer_bytes = proof.answerBytes();
        const size_t digest_bytes = vsoDigestBytes(proof);
        const size_t witness_bytes = vsoWitnessBytes(proof);
        ads_vso_benchmark::require(proof_bytes == digest_bytes + witness_bytes,
                                   "VSO AIC payload decomposition mismatch");
        if (repetition == 0) {
            vso_measurement.prove_ms = prove_ms;
            vso_measurement.verify_ms = verify_ms;
            vso_measurement.counters = delta;
            vso_measurement.proof_bytes = proof_bytes;
            vso_measurement.answer_bytes = answer_bytes;
            vso_measurement.response_bytes = proof_bytes + answer_bytes;
            vso_measurement.digest_bytes = digest_bytes;
            vso_measurement.witness_bytes = witness_bytes;
        } else {
            requireStableSizes(vso_measurement, proof_bytes, answer_bytes,
                                digest_bytes, witness_bytes, "VSO AIC");
            vso_measurement.prove_ms += prove_ms;
            vso_measurement.verify_ms += verify_ms;
        }
    }

    const size_t repetitions = ads_vso_benchmark::measuredRepetitions(quick);
    std::cout << "benchmark=aic_comparison"
              << ",candidate=PTT,m=" << m
              << ",n=" << dataset.n
              << ",M=" << topology.num_leaves
              << ",d=" << topology.depth
              << ",q=" << q
              << ",answer_size=" << m
              << ",repetitions=" << repetitions
              << ",warmup_repetitions=" << ads_vso_benchmark::kWarmupRepetitions
              << ",prove_ms=" << ptt.prove_ms / repetitions
              << ",verify_ms=" << ptt.verify_ms / repetitions
              << ",paper_pairings=" << 2 * m * (topology.depth + 1)
              << ",expected_online_pairings="
              << ads_vso_benchmark::expectedPttAicPairings(m, topology.depth)
              << ",measured_pairing_terms=" << ptt.counters.pairing_terms
              << ",pairing_apply_calls=" << ptt.counters.pairing_apply_calls
              << ",product_pairing_calls=" << ptt.counters.product_pairing_calls
              << ",proof_payload_bytes=" << ptt.proof_bytes
              << ",answer_payload_bytes=" << ptt.answer_bytes
              << ",response_payload_bytes=" << ptt.response_bytes
              << ",aic_digest_bytes=" << ptt.digest_bytes
              << ",aic_witness_bytes=" << ptt.witness_bytes
              << ",zr_bytes=" << zr_bytes << '\n';
    std::cout << "benchmark=aic_comparison"
              << ",candidate=VSO,m=" << m
              << ",n=" << dataset.n
              << ",M=" << topology.num_leaves
              << ",d=" << topology.depth
              << ",q=" << q
              << ",answer_size=" << m
              << ",repetitions=" << repetitions
              << ",warmup_repetitions=" << ads_vso_benchmark::kWarmupRepetitions
              << ",prove_ms=" << vso_measurement.prove_ms / repetitions
              << ",verify_ms=" << vso_measurement.verify_ms / repetitions
              << ",paper_pairings=" << 4 * m - 2
              << ",expected_online_pairings="
              << ads_vso_benchmark::expectedVsoAicPairings(topology.num_leaves)
              << ",measured_pairing_terms=" << vso_measurement.counters.pairing_terms
              << ",pairing_apply_calls=" << vso_measurement.counters.pairing_apply_calls
              << ",product_pairing_calls=" << vso_measurement.counters.product_pairing_calls
              << ",proof_payload_bytes=" << vso_measurement.proof_bytes
              << ",answer_payload_bytes=" << vso_measurement.answer_bytes
              << ",response_payload_bytes=" << vso_measurement.response_bytes
              << ",aic_digest_bytes=" << vso_measurement.digest_bytes
              << ",aic_witness_bytes=" << vso_measurement.witness_bytes
              << ",zr_bytes=" << zr_bytes << '\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool quick = ads_vso_benchmark::parseQuick(argc, argv);
        const mpz_class alpha = ads_vso_benchmark::setupAlpha();
        core::PairingParams pairing = ads_vso_benchmark::loadPaperTypeAProfile();
        ads_vso_benchmark::emitParameterMetadata(pairing, "aic_comparison");
        const std::vector<size_t> rows = quick
            ? std::vector<size_t>{3}
            : std::vector<size_t>{64, 128, 256, 512, 1024};
        for (size_t m : rows) {
            runCase(quick, m, pairing, alpha);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_failed=" << error.what() << '\n';
        return 1;
    }
}
