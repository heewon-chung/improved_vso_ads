#include "ptt/ptt_acc_union.h"
#include "vso/vso_acc_union.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <ctime>
#include <sstream>
#include <cmath>
#include <vector>
#include <set>
#include <cassert>

using namespace ads_vso;
using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;

/**
 * Benchmark: ACC Union Protocol Comparison
 *
 * Compares accumulator-based (ACC) union verification for:
 * - PTT: N+3m+2 pairings (N union elements, m sets)
 * - VSO: 2m+3 pairings (optimized batching)
 */

struct BenchmarkResult {
    size_t n;             // max set cardinality (= avg_set_size for union)
    size_t m;
    size_t union_size;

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
    size_t union_size_target,
    size_t unique_per_set,
    PublicParams& params
) {
    BenchmarkResult result;
    result.m = m;

    // --- Phase 1: Set Generation ---
    std::cerr << "    [Phase 1/5] Generating sets..." << std::endl;
    auto phase_start = std::chrono::high_resolution_clock::now();

    std::vector<std::vector<int>> sets;
    size_t shared_elements = std::max((size_t)1, std::min(union_size_target / 3, (size_t)5));

    std::vector<int> shared_pool;
    for (size_t i = 0; i < shared_elements; ++i) {
        shared_pool.push_back(i + 1);
    }

    size_t unique_base = 10000;
    for (size_t i = 0; i < m; ++i) {
        std::vector<int> set;

        size_t num_shared = std::min(shared_elements, (size_t)3);
        for (size_t j = 0; j < num_shared && j < shared_pool.size(); ++j) {
            set.push_back(shared_pool[j]);
        }

        for (size_t j = 0; j < unique_per_set; ++j) {
            int elem = unique_base + i * (unique_per_set + 1) + j;
            set.push_back(elem);
        }

        sets.push_back(set);
    }

    std::set<int> union_set;
    for (const auto& set : sets) {
        for (int elem : set) {
            union_set.insert(elem);
        }
    }
    std::vector<int> union_result(union_set.begin(), union_set.end());
    result.union_size = union_result.size();

    size_t total_elements = 0;
    for (const auto& set : sets) {
        total_elements += set.size();
    }
    result.n = total_elements / m;

    auto phase_end = std::chrono::high_resolution_clock::now();
    double phase_sec = std::chrono::duration<double>(phase_end - phase_start).count();
    std::cerr << "    [Phase 1/5] Done. " << m << " sets generated, actual |U|=" << result.union_size
              << ", n=" << result.n
              << " (" << std::fixed << std::setprecision(1) << phase_sec << "s)" << std::endl;

    const int NUM_ITERATIONS = 3;

    // --- Phase 2: PTT Prove ---
    std::cerr << "    [Phase 2/5] PTT Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    PTT_ACC_UnionProof ptt_proof = PTT_ACC_Union::prove(params, sets, union_result);
    auto warmup_end = std::chrono::high_resolution_clock::now();
    double warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

     auto ptt_prove_start = std::chrono::high_resolution_clock::now();
     for (int i = 0; i < NUM_ITERATIONS; ++i) {
         ptt_proof = PTT_ACC_Union::prove(params, sets, union_result);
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
         ptt_valid = PTT_ACC_Union::verify(params, ptt_proof);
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

    VSO_ACC_UnionProof vso_proof = VSO_ACC_Union::prove(params, sets, union_result);
    warmup_end = std::chrono::high_resolution_clock::now();
    warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

     auto vso_prove_start = std::chrono::high_resolution_clock::now();
     for (int i = 0; i < NUM_ITERATIONS; ++i) {
         vso_proof = VSO_ACC_Union::prove(params, sets, union_result);
         auto now = std::chrono::system_clock::now();
         auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - vso_prove_start).count();
         double avg_per_iter = elapsed / (i + 1);
         double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
         std::cerr << "      [VSO Prove] Iter " << i + 1 << "/" << NUM_ITERATIONS
                   << " - " << formatTime(now)
                   << " (iter: " << std::fixed << std::setprecision(1) << avg_per_iter << "s"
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
         vso_valid = VSO_ACC_Union::verify(params, vso_proof);
         auto now = std::chrono::system_clock::now();
         auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - vso_verify_start).count();
         double avg_per_iter = elapsed / (i + 1);
         double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
         std::cerr << "      [VSO Verify] Iter " << i + 1 << "/" << NUM_ITERATIONS
                   << " - " << formatTime(now)
                   << " (iter: " << std::fixed << std::setprecision(1) << avg_per_iter << "s"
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
    std::cout << "n,m,union_size,"
              << "ptt_prove_ms,vso_prove_ms,prove_speedup,"
              << "ptt_verify_ms,vso_verify_ms,verify_speedup,"
              << "ptt_pairings,vso_pairings,pairing_reduction" << std::endl;
}

void printResult(const BenchmarkResult& result) {
    std::cout << std::fixed << std::setprecision(3);
    std::cout << result.n << ","
              << result.m << ","
              << result.union_size << ","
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
    std::cout << std::setw(6) << "n"
              << std::setw(6) << "m"
              << std::setw(8) << "|U|"
              << std::setw(12) << "PTT P"
              << std::setw(12) << "VSO P"
              << std::setw(12) << "PTT V"
              << std::setw(12) << "VSO V"
              << std::setw(8) << "V Spd"
              << std::setw(10) << "PTT Pair"
              << std::setw(10) << "VSO Pair" << std::endl;
    std::cout << std::string(106, '-') << std::endl;

    for (const auto& r : results) {
        std::cout << std::fixed << std::setprecision(2);
        std::cout << std::setw(6) << r.n
                  << std::setw(6) << r.m
                  << std::setw(8) << r.union_size
                  << std::setw(12) << r.ptt_prove_ms
                  << std::setw(12) << r.vso_prove_ms
                  << std::setw(12) << r.ptt_verify_ms
                  << std::setw(12) << r.vso_verify_ms
                  << std::setw(8) << r.verify_speedup
                  << std::setw(10) << r.ptt_pairings
                  << std::setw(10) << r.vso_pairings << std::endl;
    }
}

void printKeyFormulas(size_t m, size_t N) {
    std::cout << "\n=== Pairing Count Formulas ===" << std::endl;
    std::cout << "  For m=" << m << " sets, N=" << N << " union elements:" << std::endl;
    std::cout << "  - PTT ACC Union:  N+3m+2  =  " << (N + 3*m + 2) << " pairings" << std::endl;
    std::cout << "  - VSO ACC Union:  2m+3    =  " << (2*m + 3) << " pairings" << std::endl;
    std::cout << std::endl;
}

int main() {
    auto benchmark_start = std::chrono::high_resolution_clock::now();
    auto wall_start = std::chrono::system_clock::now();

    std::cerr << "========================================" << std::endl;
    std::cerr << "  ACC Union Protocol Comparison" << std::endl;
    std::cerr << "  Started: " << formatTime(wall_start) << std::endl;
    std::cerr << "========================================" << std::endl;

    std::cout << "=== ACC Union Protocol Comparison Benchmark ===" << std::endl;
    std::cout << "Comparing: PTT ACC vs VSO ACC" << std::endl;
    std::cout << "(Accumulator-based verification only, no AIC)" << std::endl;
    std::cout << std::endl;

    // (m, union_size_target, unique_per_set)
    // n = 3 + unique_per_set, |U| = 3 + m * unique_per_set
    std::vector<std::tuple<size_t, size_t, size_t>> configurations;

    // Scenario A: Vary m, n=50 fixed (unique=47)
    configurations.emplace_back(8, 379, 47);     // |U| = 3 + 8*47 = 379
    configurations.emplace_back(16, 755, 47);    // |U| = 3 + 16*47 = 755
    configurations.emplace_back(32, 1507, 47);   // |U| = 3 + 32*47 = 1507
    configurations.emplace_back(64, 3011, 47);   // |U| = 3 + 64*47 = 3011

    // Scenario B: Vary n, m=32 fixed
    configurations.emplace_back(32, 707, 22);    // n=25, |U| = 3 + 32*22 = 707
    configurations.emplace_back(32, 1507, 47);   // n=50, |U| = 3 + 32*47 = 1507
    configurations.emplace_back(32, 2307, 72);   // n=75, |U| = 3 + 32*72 = 2307
    configurations.emplace_back(32, 3107, 97);   // n=100, |U| = 3 + 32*97 = 3107

    size_t max_degree_needed = 0;
    for (const auto& [m, union_size, unique_per_set] : configurations) {
        size_t set_size = unique_per_set + 3;
        max_degree_needed = std::max(max_degree_needed, set_size);
        max_degree_needed = std::max(max_degree_needed, m * set_size);
        max_degree_needed = std::max(max_degree_needed, union_size);
        max_degree_needed = std::max(max_degree_needed, (m - 1) * set_size);
        max_degree_needed = std::max(max_degree_needed, unique_per_set * m * (m - 1) / 2);
    }
    size_t setup_degree = max_degree_needed * 2;

    std::cerr << "\n[Setup] Initializing pairing parameters (512-bit)..." << std::endl;
    auto setup_start = std::chrono::high_resolution_clock::now();
    PairingParams pairing_params(512, 512);
    auto setup_end = std::chrono::high_resolution_clock::now();
    double setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Pairing params ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    std::cerr << "[Setup] Max polynomial degree needed: " << max_degree_needed << std::endl;
    std::cerr << "[Setup] Running accumulator.setup(" << setup_degree << ")..." << std::endl;
    setup_start = std::chrono::high_resolution_clock::now();
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(setup_degree, alpha);
    setup_end = std::chrono::high_resolution_clock::now();
    setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Accumulator ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cerr << "\n[Plan] " << configurations.size() << " configurations, 10 iterations each" << std::endl;
    std::cerr << "[Plan] Scenario A: 4 configs (vary m=8,16,32,64, n=50 fixed)" << std::endl;
    std::cerr << "[Plan] Scenario B: 4 configs (vary n=25,50,75,100, m=32 fixed)" << std::endl;
    std::cerr << std::endl;

    printHeader();

     std::vector<BenchmarkResult> results;
     double total_config_seconds = 0;
     for (const auto& [m, union_size_target, unique] : configurations) {
         size_t config_idx = results.size() + 1;
         std::cerr << "\n╔══════════════════════════════════════════════════" << std::endl;
         std::cerr << "║ [Config " << config_idx << "/" << configurations.size() 
                   << "] m=" << m << ", target |U|=" << union_size_target 
                   << ", unique=" << unique << std::endl;
        if (config_idx <= 4) {
            std::cerr << "║ Scenario A: Vary m (n=50 fixed)" << std::endl;
        } else {
            std::cerr << "║ Scenario B: Vary n (m=32 fixed)" << std::endl;
        }
         auto config_start = std::chrono::high_resolution_clock::now();

         BenchmarkResult result = runBenchmark(m, union_size_target, unique, params);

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
    printKeyFormulas(last.m, last.union_size);

    std::cout << "=== Key Observations ===" << std::endl;
    std::cout << "  - Scenario A (Vary m=8-64, n=50 fixed): |U| grows with m" << std::endl;
    std::cout << "    PTT pairings: N+3m+2 (dominated by N), VSO: 2m+3" << std::endl;
    std::cout << "  - Scenario B (Vary n=25-100, m=32 fixed): |U| grows with n" << std::endl;
    std::cout << "    PTT pairings grow with |U|, VSO constant at " << (2*32 + 3) << std::endl;
    std::cout << std::endl;

    auto benchmark_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(benchmark_end - benchmark_start).count();
    auto wall_end = std::chrono::system_clock::now();

    std::cout << "=== Benchmark Complete ===" << std::endl;

    std::cerr << "\n========================================" << std::endl;
    std::cerr << "  Benchmark finished!" << std::endl;
    std::cerr << "  Start:    " << formatTime(wall_start) << std::endl;
    std::cerr << "  End:      " << formatTime(wall_end) << std::endl;
    std::cerr << "  Duration: " << formatDuration(total_sec) << std::endl;
    std::cerr << "  Configs:  " << results.size() << "/" << configurations.size() << " completed" << std::endl;
    std::cerr << "========================================" << std::endl;

    return 0;
}
