#include "ptt/ptt_acc_intersection.h"
#include "vso/vso_acc_intersection.h"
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

/**
 * Benchmark: ACC Intersection Protocol Comparison
 *
 * Compares accumulator-based (ACC) intersection verification for:
 * - PTT: 3m+1 pairings (Condition #1: 2m, Condition #2: m+1)
 * - VSO: 2 pairings (Relation R1 with Bézout batching)
 */

struct BenchmarkResult {
    size_t m;
    size_t intersection_size;
    size_t set_size;

    double ptt_prove_ms;
    double ptt_verify_ms;
    size_t ptt_pairings;

    double vso_prove_ms;
    double vso_verify_ms;
    size_t vso_pairings;

    double prove_speedup;
    double verify_speedup;
    double pairing_reduction;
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

BenchmarkResult runBenchmark(
    size_t m,
    size_t intersection_size,
    size_t unique_per_set,
    PublicParams& params
) {
    BenchmarkResult result;
    result.m = m;
    result.intersection_size = intersection_size;
    result.set_size = intersection_size + unique_per_set;

    std::cerr << "    [Phase 1/5] Generating sets..." << std::endl;
    auto phase_start = std::chrono::high_resolution_clock::now();

    std::vector<std::vector<int>> sets;
    std::vector<int> intersection;

    for (size_t i = 0; i < intersection_size; ++i) {
        intersection.push_back(i + 1);
    }

    for (size_t i = 0; i < m; ++i) {
        std::vector<int> set = intersection;
        for (size_t j = 0; j < unique_per_set; ++j) {
            set.push_back(1000 + i * (unique_per_set + 1) + j);
        }
        sets.push_back(set);
    }

    auto phase_end = std::chrono::high_resolution_clock::now();
    double phase_sec = std::chrono::duration<double>(phase_end - phase_start).count();
    std::cerr << "    [Phase 1/5] Done. " << m << " sets generated, |I|=" << intersection_size
              << ", set_size=" << (intersection_size + unique_per_set)
              << " (" << std::fixed << std::setprecision(1) << phase_sec << "s)" << std::endl;

    const int NUM_ITERATIONS = 5;

    // --- Phase 2: PTT Prove ---
    std::cerr << "    [Phase 2/5] PTT Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    PTT_ACC_IntersectionProof ptt_proof = PTT_ACC_Intersection::prove(params, sets, intersection);
    auto warmup_end = std::chrono::high_resolution_clock::now();
    double warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto ptt_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_proof = PTT_ACC_Intersection::prove(params, sets, intersection);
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
    result.ptt_pairings = ptt_proof.pairingCount();

    phase_sec = std::chrono::duration<double>(ptt_prove_end - phase_start).count();
    std::cerr << "    [Phase 2/5] PTT Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_prove_ms << "ms, " << result.ptt_pairings << " pairings"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 3: PTT Verify ---
    std::cerr << "    [Phase 3/5] PTT Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool ptt_valid = false;
    auto ptt_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_valid = PTT_ACC_Intersection::verify(params, ptt_proof);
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
        std::cerr << "    ✗ PTT verification FAILED for m=" << m << std::endl;
    }
    assert(ptt_valid);

    phase_sec = std::chrono::duration<double>(ptt_verify_end - phase_start).count();
    std::cerr << "    [Phase 3/5] PTT Verify done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_verify_ms << "ms (" << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 4: VSO Prove ---
    std::cerr << "    [Phase 4/5] VSO Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    VSO_ACC_IntersectionProof vso_proof = VSO_ACC_Intersection::prove(params, sets, intersection);
    warmup_end = std::chrono::high_resolution_clock::now();
    warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto vso_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_proof = VSO_ACC_Intersection::prove(params, sets, intersection);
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
    result.vso_pairings = vso_proof.pairingCount();

    phase_sec = std::chrono::duration<double>(vso_prove_end - phase_start).count();
    std::cerr << "    [Phase 4/5] VSO Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_prove_ms << "ms, " << result.vso_pairings << " pairings"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 5: VSO Verify ---
    std::cerr << "    [Phase 5/5] VSO Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

     bool vso_valid = false;
     auto vso_verify_start = std::chrono::high_resolution_clock::now();
     for (int i = 0; i < NUM_ITERATIONS; ++i) {
         vso_valid = VSO_ACC_Intersection::verify(params, vso_proof);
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
        std::cerr << "    ✗ VSO verification FAILED for m=" << m << std::endl;
    }
    assert(vso_valid);

    phase_sec = std::chrono::duration<double>(vso_verify_end - phase_start).count();
    std::cerr << "    [Phase 5/5] VSO Verify done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_verify_ms << "ms (" << formatDuration(phase_sec) << ")" << std::endl;

    result.prove_speedup = result.ptt_prove_ms / result.vso_prove_ms;
    result.verify_speedup = result.ptt_verify_ms / result.vso_verify_ms;
    result.pairing_reduction = (double)result.ptt_pairings / (double)result.vso_pairings;

    return result;
}

void printHeader() {
    std::cout << "m,int_size,set_size,ptt_prove_ms,vso_prove_ms,prove_speedup,"
              << "ptt_verify_ms,vso_verify_ms,verify_speedup,"
              << "ptt_pairings,vso_pairings,pairing_reduction" << std::endl;
}

void printResult(const BenchmarkResult& result) {
    std::cout << std::fixed << std::setprecision(3);
    std::cout << result.m << ","
              << result.intersection_size << ","
              << result.set_size << ","
              << result.ptt_prove_ms << ","
              << result.vso_prove_ms << ","
              << result.prove_speedup << ","
              << result.ptt_verify_ms << ","
              << result.vso_verify_ms << ","
              << result.verify_speedup << ","
              << result.ptt_pairings << ","
              << result.vso_pairings << ","
              << result.pairing_reduction << std::endl;
}

void printSummaryTable(const std::vector<BenchmarkResult>& results) {
    std::cout << "\n=== Summary Table ===" << std::endl;
    std::cout << std::setw(6) << "m"
              << std::setw(6) << "|I|"
              << std::setw(6) << "|S|"
              << std::setw(12) << "PTT P(ms)"
              << std::setw(12) << "VSO P(ms)"
              << std::setw(10) << "P Speed"
              << std::setw(12) << "PTT V(ms)"
              << std::setw(12) << "VSO V(ms)"
              << std::setw(10) << "V Speed"
              << std::setw(10) << "PTT Pair"
              << std::setw(10) << "VSO Pair"
              << std::setw(10) << "Pair Red" << std::endl;
    std::cout << std::string(116, '-') << std::endl;

    for (const auto& r : results) {
        std::cout << std::fixed << std::setprecision(2);
        std::cout << std::setw(6) << r.m
                  << std::setw(6) << r.intersection_size
                  << std::setw(6) << r.set_size
                  << std::setw(12) << r.ptt_prove_ms
                  << std::setw(12) << r.vso_prove_ms
                  << std::setw(9) << r.prove_speedup << "x"
                  << std::setw(12) << r.ptt_verify_ms
                  << std::setw(12) << r.vso_verify_ms
                  << std::setw(9) << r.verify_speedup << "x"
                  << std::setw(10) << r.ptt_pairings
                  << std::setw(10) << r.vso_pairings
                  << std::setw(9) << r.pairing_reduction << "x" << std::endl;
    }
}

void printKeyFormulas(size_t m) {
    std::cout << "\n=== Pairing Count Formulas ===" << std::endl;
    std::cout << "  For m=" << m << " sets:" << std::endl;
    std::cout << "  - PTT ACC Intersection:  3m+1  =  " << (3*m + 1) << " pairings" << std::endl;
    std::cout << "  - VSO ACC Intersection:  2     =  2 pairings (constant)" << std::endl;
    std::cout << std::endl;
}

int main() {
    auto benchmark_start = std::chrono::high_resolution_clock::now();
    auto wall_start = std::chrono::system_clock::now();

    std::cerr << "========================================" << std::endl;
    std::cerr << "  ACC Intersection Protocol Comparison" << std::endl;
    std::cerr << "  Started: " << formatTime(wall_start) << std::endl;
    std::cerr << "========================================" << std::endl;

    std::cout << "=== ACC Intersection Protocol Comparison Benchmark ===" << std::endl;
    std::cout << "Comparing: PTT ACC vs VSO ACC" << std::endl;
    std::cout << "(Accumulator-based verification only, no AIC)" << std::endl;
    std::cout << std::endl;

    // (m, |I|, unique_per_set) — consistent with AIC: m=64..1024, Scenario B/C fix m=128
    std::vector<std::tuple<size_t, size_t, size_t>> configurations = {
        // Scenario A: Vary m (|I|=100, |S|=120)
        {64, 100, 20}, {128, 100, 20}, {256, 100, 20}, {512, 100, 20}, {1024, 100, 20},
        // Scenario B: Vary |I| with fixed |S|=220 (m=128)
        // unique = |S| - |I| = 220 - |I|
        {128, 50, 170}, {128, 100, 120}, {128, 150, 70}, {128, 200, 20},
        // Scenario C: Vary |S| (m=128, |I|=100)
        // Max Bézout: 127*190 = 24130 < 25000
        {128, 100, 20}, {128, 100, 50}, {128, 100, 100}, {128, 100, 150}, {128, 100, 190}
    };

    std::cerr << "\n[Setup] Initializing pairing parameters (512-bit)..." << std::endl;
    auto setup_start = std::chrono::high_resolution_clock::now();
    PairingParams pairing_params(512, 512);
    auto setup_end = std::chrono::high_resolution_clock::now();
    double setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Pairing params ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    std::cerr << "[Setup] Running accumulator.setup(25000)..." << std::endl;
    setup_start = std::chrono::high_resolution_clock::now();
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(25000, alpha);
    setup_end = std::chrono::high_resolution_clock::now();
    setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Accumulator ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cerr << "\n[Plan] " << configurations.size() << " configurations, 5 iterations each" << std::endl;
    std::cerr << "[Plan] Scenario A: 5 configs (varying m, |I|=100, |S|=120)" << std::endl;
    std::cerr << "[Plan] Scenario B: 4 configs (varying |I|, m=128, |S|=220)" << std::endl;
    std::cerr << "[Plan] Scenario C: 5 configs (varying |S|, m=128, |I|=100)" << std::endl;
    std::cerr << std::endl;

    printHeader();

    std::vector<BenchmarkResult> results;
    double total_config_seconds = 0;
    size_t scenario_a_count = 5;
    size_t scenario_b_count = 4;

    for (const auto& [m, int_size, unique] : configurations) {
        size_t config_idx = results.size() + 1;
        std::cerr << "\n╔══════════════════════════════════════════════════" << std::endl;
        std::cerr << "║ [Config " << config_idx << "/" << configurations.size()
                  << "] m=" << m << ", |I|=" << int_size
                  << ", unique=" << unique
                  << ", |S|=" << (int_size + unique) << std::endl;
        if (config_idx <= scenario_a_count) {
            std::cerr << "║ Scenario A: Varying m (|I|=100, |S|=120)" << std::endl;
        } else if (config_idx <= scenario_a_count + scenario_b_count) {
            std::cerr << "║ Scenario B: Varying |I| (m=128, |S|=220)" << std::endl;
        } else {
            std::cerr << "║ Scenario C: Varying |S| (m=128, |I|=100)" << std::endl;
        }
        auto config_start = std::chrono::high_resolution_clock::now();

        BenchmarkResult result = runBenchmark(m, int_size, unique, params);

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

    printSummaryTable(results);

    auto& last = results.back();
    printKeyFormulas(last.m);

    std::cout << "=== Key Observations ===" << std::endl;
    std::cout << "  - PTT Intersection ACC: 3m+1 pairings" << std::endl;
    std::cout << "  - VSO Intersection ACC: 2 pairings (constant, independent of m)" << std::endl;
    std::cout << "  - Scenario A (Varying m, |I|=100): VSO pairing count constant at 2" << std::endl;
    std::cout << "    PTT grows linearly (3m+1)" << std::endl;
    std::cout << "  - Scenario B (Varying |I|, m=128): Both pairing counts independent of |I|" << std::endl;
    std::cout << "    PTT=385, VSO=2" << std::endl;
    std::cout << "  - Scenario C (Varying |S|, m=128, |I|=100): Pairing counts independent of |S|" << std::endl;
    std::cout << "    Prover time increases with |S| (polynomial degree)" << std::endl;
    std::cout << std::endl;

    auto benchmark_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(benchmark_end - benchmark_start).count();
    auto wall_end = std::chrono::system_clock::now();

    std::cout << "=== Benchmark Complete ===" << std::endl;

    std::cerr << "\n════════════════════════════════════════" << std::endl;
    std::cerr << "  Benchmark finished!" << std::endl;
    std::cerr << "  Start:    " << formatTime(wall_start) << std::endl;
    std::cerr << "  End:      " << formatTime(wall_end) << std::endl;
    std::cerr << "  Duration: " << formatDuration(total_sec) << std::endl;
    std::cerr << "  Configs:  " << results.size() << "/" << configurations.size() << " completed" << std::endl;
    std::cerr << "════════════════════════════════════════" << std::endl;

    return 0;
}
