#include "ptt/ptt_aic.h"
#include "vso/vso_aic.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <ctime>
#include <sstream>
#include <cmath>
#include <vector>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;
using namespace ads_vso::ads;

/**
 * Benchmark: PTT AIC vs VSO AIC Runtime Comparison
 *
 * Compares proof generation and verification time for:
 * - PTT AIC: Hash-based tree + O(m log m) witnesses (no deduplication, Section 4)
 * - VSO AIC: Hash-based tree + O(m) witnesses (Algorithm 5.1 FindMpc, Protocol 5.3)
 *
 * KEY DIFFERENCE:
 * - Both use same tree construction (hash-based with α and H())
 * - PTT: m independent paths → O(m log m) witnesses
 * - VSO: Minimal path cover (FindMpc) → O(m) witnesses
 *
 * VERIFICATION COMPLEXITY:
 * - PTT: m × (d+1) pairings (pairings at ALL levels)
 * - VSO: m pairings (pairings only at leaves)
 *
 * Metrics:
 * - Proof generation time
 * - Verification time
 * - Witness count
 * - Verification speedup
 *
 * Output: CSV format for paper plots
 */

struct BenchmarkResult {
    size_t n;                    // Total number of sets
    size_t m;                    // Number of queried sets

    // PTT metrics
    double ptt_prove_ms;
    double ptt_verify_ms;
    size_t ptt_witnesses;

    // VSO metrics
    double vso_prove_ms;
    double vso_verify_ms;
    size_t vso_witnesses;

    // Comparison
    double prove_speedup;        // PTT prove time / VSO prove time
    double verify_speedup;       // PTT verify time / VSO verify time
    double witness_reduction;    // PTT witnesses / VSO witnesses
};

std::string formatTime(std::chrono::system_clock::time_point tp) {
    std::time_t t = std::chrono::system_clock::to_time_t(tp);
    std::ostringstream oss;
    oss << std::put_time(std::localtime(&t), "%H:%M:%S");
    return oss.str();
}

std::string formatDuration(double seconds) {
    if (seconds < 1.0) {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(0) << (seconds * 1000) << "ms";
        return oss.str();
    }
    int h = (int)(seconds / 3600);
    int m = (int)(std::fmod(seconds, 3600) / 60);
    int s = (int)(std::fmod(seconds, 60));
    std::ostringstream oss;
    if (h > 0) oss << h << "h ";
    if (h > 0 || m > 0) oss << m << "m ";
    oss << s << "s";
    return oss.str();
}

std::string formatIterTime(double seconds) {
    if (seconds < 0.1) {
        return std::to_string((int)(seconds * 1000)) + "ms";
    }
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(1) << seconds << "s";
    return oss.str();
}

BenchmarkResult runBenchmark(size_t n, size_t m, PairingParams* pairing_params, PolyAccumulator* accumulator, const mpz_class& modulus) {
    BenchmarkResult result;
    result.n = n;
    result.m = m;

    const int NUM_ITERATIONS = 10;

    // --- Phase 1/5: Set & Tree Generation ---
    std::cerr << "    [Phase 1/5] Generating sets and building trees..." << std::endl;
    auto phase_start = std::chrono::high_resolution_clock::now();

    std::vector<std::vector<mpz_class>> sets;
    for (size_t i = 0; i < n; ++i) {
        std::vector<mpz_class> set;
        for (int j = 0; j < 5; ++j) {
            set.push_back(mpz_class(i * 10 + j + 1));
        }
        sets.push_back(set);
    }

    mpz_class alpha("123456789");

    // PTT tree: hash-based with NO witness deduplication
    MerkleTree ptt_tree(accumulator);
    ptt_tree.buildFromSets(sets, modulus, alpha);

    // VSO tree: hash-based WITH witness deduplication (Algorithm 5.1)
    MerkleTree vso_tree(accumulator);
    vso_tree.buildFromSets(sets, modulus, alpha);

    // Prepare query: m evenly distributed sets
    std::vector<size_t> queried;
    for (size_t i = 0; i < m; ++i) {
        queried.push_back(i * (n / m));
    }

    // Setup public params
    GroupElement ptt_root_digest = ptt_tree.getRootDigest();
    PublicParams ptt_params(pairing_params, accumulator, modulus, ptt_root_digest);
    ptt_params.num_sets = n;

    GroupElement vso_root_digest = vso_tree.getRootDigest();
    PublicParams vso_params(pairing_params, accumulator, modulus, vso_root_digest);
    vso_params.num_sets = n;

    auto phase_end = std::chrono::high_resolution_clock::now();
    double phase_sec = std::chrono::duration<double>(phase_end - phase_start).count();
    std::cerr << "    [Phase 1/5] Done. n=" << n << ", m=" << m
              << ", tree depth=" << (size_t)std::ceil(std::log2(n))
              << " (" << std::fixed << std::setprecision(1) << phase_sec << "s)" << std::endl;

    // --- Phase 2/5: PTT AIC Prove ---
    std::cerr << "    [Phase 2/5] PTT AIC Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    PTT_AICProof ptt_proof = PTT_AIC::prove(ptt_tree, queried);
    auto warmup_end = std::chrono::high_resolution_clock::now();
    double warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto ptt_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_proof = PTT_AIC::prove(ptt_tree, queried);
        auto now = std::chrono::system_clock::now();
        auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - ptt_prove_start).count();
        double avg_per_iter = elapsed / (i + 1);
        double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
        std::cerr << "      [PTT Prove] Iter " << i + 1 << "/" << NUM_ITERATIONS
                  << " - " << formatTime(now)
                  << " (iter: " << formatIterTime(avg_per_iter)
                  << ", ETA phase: " << formatDuration(remaining) << ")" << std::endl;
    }
    auto ptt_prove_end = std::chrono::high_resolution_clock::now();

    result.ptt_prove_ms = std::chrono::duration<double, std::milli>(
        ptt_prove_end - ptt_prove_start
    ).count() / NUM_ITERATIONS;
    result.ptt_witnesses = ptt_proof.totalWitnesses();

    phase_sec = std::chrono::duration<double>(ptt_prove_end - phase_start).count();
    std::cerr << "    [Phase 2/5] PTT Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_prove_ms << "ms, " << result.ptt_witnesses << " witnesses"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 3/5: PTT AIC Verify ---
    std::cerr << "    [Phase 3/5] PTT AIC Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool ptt_valid = false;
    auto ptt_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_valid = PTT_AIC::verify(ptt_proof, ptt_tree, ptt_params);
        auto now = std::chrono::system_clock::now();
        auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - ptt_verify_start).count();
        double avg_per_iter = elapsed / (i + 1);
        double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
        std::cerr << "      [PTT Verify] Iter " << i + 1 << "/" << NUM_ITERATIONS
                  << " - " << formatTime(now)
                  << " (iter: " << formatIterTime(avg_per_iter)
                  << ", ETA phase: " << formatDuration(remaining) << ")" << std::endl;
    }
    auto ptt_verify_end = std::chrono::high_resolution_clock::now();

    result.ptt_verify_ms = std::chrono::duration<double, std::milli>(
        ptt_verify_end - ptt_verify_start
    ).count() / NUM_ITERATIONS;

    if (!ptt_valid) {
        std::cerr << "    ✗ PTT verification FAILED for n=" << n << ", m=" << m << std::endl;
    }
    assert(ptt_valid);

    phase_sec = std::chrono::duration<double>(ptt_verify_end - phase_start).count();
    std::cerr << "    [Phase 3/5] PTT Verify done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_verify_ms << "ms (" << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 4/5: VSO AIC Prove ---
    std::cerr << "    [Phase 4/5] VSO AIC Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    VSO_AICProof vso_proof = VSO_AIC::prove(vso_tree, queried);
    warmup_end = std::chrono::high_resolution_clock::now();
    warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto vso_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_proof = VSO_AIC::prove(vso_tree, queried);
        auto now = std::chrono::system_clock::now();
        auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - vso_prove_start).count();
        double avg_per_iter = elapsed / (i + 1);
        double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
        std::cerr << "      [VSO Prove] Iter " << i + 1 << "/" << NUM_ITERATIONS
                  << " - " << formatTime(now)
                  << " (iter: " << formatIterTime(avg_per_iter)
                  << ", ETA phase: " << formatDuration(remaining) << ")" << std::endl;
    }
    auto vso_prove_end = std::chrono::high_resolution_clock::now();

    result.vso_prove_ms = std::chrono::duration<double, std::milli>(
        vso_prove_end - vso_prove_start
    ).count() / NUM_ITERATIONS;
    result.vso_witnesses = vso_proof.totalWitnesses();

    phase_sec = std::chrono::duration<double>(vso_prove_end - phase_start).count();
    std::cerr << "    [Phase 4/5] VSO Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_prove_ms << "ms, " << result.vso_witnesses << " witnesses"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 5/5: VSO AIC Verify ---
    std::cerr << "    [Phase 5/5] VSO AIC Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool vso_valid = false;
    auto vso_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_valid = VSO_AIC::verify(vso_proof, vso_tree, vso_params);
        auto now = std::chrono::system_clock::now();
        auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - vso_verify_start).count();
        double avg_per_iter = elapsed / (i + 1);
        double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
        std::cerr << "      [VSO Verify] Iter " << i + 1 << "/" << NUM_ITERATIONS
                  << " - " << formatTime(now)
                  << " (iter: " << formatIterTime(avg_per_iter)
                  << ", ETA phase: " << formatDuration(remaining) << ")" << std::endl;
    }
    auto vso_verify_end = std::chrono::high_resolution_clock::now();

    result.vso_verify_ms = std::chrono::duration<double, std::milli>(
        vso_verify_end - vso_verify_start
    ).count() / NUM_ITERATIONS;

    if (!vso_valid) {
        std::cerr << "    ✗ VSO verification FAILED for n=" << n << ", m=" << m << std::endl;
    }
    assert(vso_valid);

    phase_sec = std::chrono::duration<double>(vso_verify_end - phase_start).count();
    std::cerr << "    [Phase 5/5] VSO Verify done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_verify_ms << "ms (" << formatDuration(phase_sec) << ")" << std::endl;

    // Compute comparison metrics
    result.prove_speedup = result.ptt_prove_ms / result.vso_prove_ms;
    result.verify_speedup = result.ptt_verify_ms / result.vso_verify_ms;
    result.witness_reduction = (double)result.ptt_witnesses / (double)result.vso_witnesses;

    return result;
}

void printHeader() {
    std::cout << "n,m,ptt_prove_ms,vso_prove_ms,prove_speedup,"
              << "ptt_verify_ms,vso_verify_ms,verify_speedup,"
              << "ptt_witnesses,vso_witnesses,witness_reduction" << std::endl;
}

void printResult(const BenchmarkResult& result) {
    std::cout << std::fixed << std::setprecision(3);
    std::cout << result.n << ","
              << result.m << ","
              << result.ptt_prove_ms << ","
              << result.vso_prove_ms << ","
              << result.prove_speedup << ","
              << result.ptt_verify_ms << ","
              << result.vso_verify_ms << ","
              << result.verify_speedup << ","
              << result.ptt_witnesses << ","
              << result.vso_witnesses << ","
              << result.witness_reduction << std::endl;
}

void printSummaryTable(const std::vector<BenchmarkResult>& results) {
    std::cout << "\n=== Summary Table ===" << std::endl;
    std::cout << std::setw(6) << "n"
              << std::setw(6) << "m"
              << std::setw(12) << "PTT P(ms)"
              << std::setw(12) << "VSO P(ms)"
              << std::setw(10) << "P Speed"
              << std::setw(12) << "PTT V(ms)"
              << std::setw(12) << "VSO V(ms)"
              << std::setw(10) << "V Speed"
              << std::setw(10) << "PTT W"
              << std::setw(10) << "VSO W"
              << std::setw(10) << "W Red" << std::endl;
    std::cout << std::string(110, '-') << std::endl;

    for (const auto& r : results) {
        std::cout << std::fixed << std::setprecision(2);
        std::cout << std::setw(6) << r.n
                  << std::setw(6) << r.m
                  << std::setw(12) << r.ptt_prove_ms
                  << std::setw(12) << r.vso_prove_ms
                  << std::setw(9) << r.prove_speedup << "x"
                  << std::setw(12) << r.ptt_verify_ms
                  << std::setw(12) << r.vso_verify_ms
                  << std::setw(9) << r.verify_speedup << "x"
                  << std::setw(10) << r.ptt_witnesses
                  << std::setw(10) << r.vso_witnesses
                  << std::setw(9) << r.witness_reduction << "x" << std::endl;
    }
}

int main() {
    auto benchmark_start = std::chrono::high_resolution_clock::now();
    auto wall_start = std::chrono::system_clock::now();

    std::cerr << "========================================" << std::endl;
    std::cerr << "  AIC Comparison Benchmark: PTT vs VSO" << std::endl;
    std::cerr << "  Started: " << formatTime(wall_start) << std::endl;
    std::cerr << "========================================" << std::endl;

    std::cout << "=== AIC Comparison Benchmark: PTT vs VSO ===" << std::endl;
    std::cout << "Comparing: PTT AIC (O(m log m) witnesses) vs VSO AIC (O(m) witnesses)" << std::endl;
    std::cout << std::endl;

    /*
     // PAPER MODEL: tree_size = m (all m sets in tree are queried)
     // This aligns with the paper's D = {S_1,...,S_m} model
     // where m sets are stored in a Merkle tree and ALL m are queried.
     // AIC performance depends only on tree depth (log₂(m)), not set content.
     */

    // PAPER SCALE PARAMETERS: n=m (all sets queried)
    std::vector<std::pair<size_t, size_t>> configurations = {
        {64, 64},
        {128, 128},
        {256, 256},
        {512, 512},
        {1024, 1024}
    };

    // OLD CONFIGURATIONS (kept for reference):
    // Toy Scale (for quick testing / optimization comparison)
    // std::vector<std::pair<size_t, size_t>> configurations = {
    //     {16, 2},
    //     {16, 4},
    //     {32, 4},
    //     {32, 8}
    // };
    //
    // LARGE SCALE PARAMETERS FOR ACADEMIC PAPERS
    // std::vector<std::pair<size_t, size_t>> configurations = {
    //     // Large Scale - Primary benchmarks
    //     {16384, 128},
    //     {16384, 256},
    //     {16384, 512},
    //     {16384, 1024},
    //
    //     // Medium Scale - For comparison
    //     {4096, 64},
    //     {4096, 128},
    //     {8192, 128},
    //     {8192, 256}
    // };

    // Setup cryptographic parameters
    std::cerr << "\n[Setup] Initializing pairing parameters (512-bit)..." << std::endl;
    auto setup_start = std::chrono::high_resolution_clock::now();
    PairingParams pairing_params(512, 512);
    auto setup_end = std::chrono::high_resolution_clock::now();
    double setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Pairing params ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    std::cerr << "[Setup] Running accumulator.setup(200)..." << std::endl;
    setup_start = std::chrono::high_resolution_clock::now();
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(200, alpha);
    setup_end = std::chrono::high_resolution_clock::now();
    setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Accumulator ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    mpz_class modulus = pairing_params.getGroupOrder();

    std::cerr << "\n[Plan] " << configurations.size() << " configurations, 10 iterations each" << std::endl;
    std::cerr << "[Plan] n=m (all sets queried), sizes: 64 → 1024" << std::endl;
    std::cerr << std::endl;

    // CSV header
    printHeader();

    // Run benchmarks
    std::vector<BenchmarkResult> results;
    double total_config_seconds = 0;
    for (const auto& [n, m] : configurations) {
        size_t config_idx = results.size() + 1;
        std::cerr << "\n╔══════════════════════════════════════════════════" << std::endl;
        std::cerr << "║ [Config " << config_idx << "/" << configurations.size()
                  << "] n=" << n << ", m=" << m
                  << " (tree depth=" << (size_t)std::ceil(std::log2(n)) << ")" << std::endl;
        auto config_start = std::chrono::high_resolution_clock::now();

        BenchmarkResult result = runBenchmark(n, m, &pairing_params, &accumulator, modulus);

        auto config_end = std::chrono::high_resolution_clock::now();
        double config_sec = std::chrono::duration<double>(config_end - config_start).count();
        total_config_seconds += config_sec;
        double avg_config_sec = total_config_seconds / config_idx;
        size_t remaining_configs = configurations.size() - config_idx;
        double eta_sec = avg_config_sec * remaining_configs;
        double total_elapsed = std::chrono::duration<double>(config_end - benchmark_start).count();

        std::cerr << "║ Config " << config_idx << " done in " << formatDuration(config_sec) << std::endl;
        std::cerr << "║ Elapsed: " << formatDuration(total_elapsed)
                  << " | Remaining: ~" << remaining_configs << " configs"
                  << " | ETA: " << formatDuration(eta_sec) << std::endl;
        std::cerr << "╚══════════════════════════════════════════════════" << std::endl;

        results.push_back(result);
        printResult(result);
    }

    // Print summary table
    printSummaryTable(results);

    std::cout << "\n=== Key Observations ===" << std::endl;
    std::cout << "  - Both PTT and VSO use hash-based tree construction" << std::endl;
    std::cout << "  - PTT AIC: O(m log m) witnesses, m×(d+1) pairings" << std::endl;
    std::cout << "  - VSO AIC: O(m) witnesses via FindMpc, m pairings (leaves only)" << std::endl;
    std::cout << "  - Witness reduction: " << std::fixed << std::setprecision(1)
              << (results.back().witness_reduction) << "x" << std::endl;
    std::cout << "  - VSO verification ~" << (results.back().verify_speedup) << "x faster" << std::endl;
    std::cout << std::endl;

    std::cout << "=== Benchmark Complete ===" << std::endl;

    auto benchmark_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(benchmark_end - benchmark_start).count();
    auto wall_end = std::chrono::system_clock::now();

    std::cerr << "\n═══════════════════════════════════════════" << std::endl;
    std::cerr << "  Benchmark finished!" << std::endl;
    std::cerr << "  Start:    " << formatTime(wall_start) << std::endl;
    std::cerr << "  End:      " << formatTime(wall_end) << std::endl;
    std::cerr << "  Duration: " << formatDuration(total_sec) << std::endl;
    std::cerr << "  Configs:  " << results.size() << "/" << configurations.size() << " completed" << std::endl;
    std::cerr << "═══════════════════════════════════════════" << std::endl;

    return 0;
}
