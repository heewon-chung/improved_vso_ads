#include "ptt/ptt_intersection.h"
#include "vso/vso_intersection.h"
#include "ads/merkle_tree.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <ctime>
#include <sstream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <set>
#include <map>
#include <memory>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;
using namespace ads_vso::ads;

/**
 * Benchmark: PTT Full Intersection vs VSO Full Intersection
 *
 * Compares FULL protocol (AIC + ACC) runtime for:
 * - PTT: Hash-based tree + O(m log m) witnesses + 3m+1 ACC pairings
 * - VSO: Hash-based tree + O(m) witnesses + 2 ACC pairings (constant!)
 *
 * Output: CSV format for paper plots
 *
 * Optimization: Merkle trees are built once per unique (n, intersection_size,
 * unique_per_set) tuple and reused across configurations that share the same
 * set parameters.
 */

struct BenchmarkResult {
    size_t n;                    // Total number of sets in tree
    size_t m;                    // Number of queried sets
    size_t intersection_size;    // Size of intersection
    size_t avg_set_size;         // Average set size

    // PTT metrics
    double ptt_prove_ms;
    double ptt_verify_ms;
    size_t ptt_witnesses;
    size_t ptt_pairings;

    // VSO metrics
    double vso_prove_ms;
    double vso_verify_ms;
    size_t vso_witnesses;
    size_t vso_pairings;

    // Comparison
    double prove_speedup;        // PTT / VSO
    double verify_speedup;       // PTT / VSO
    double witness_reduction;    // PTT / VSO
    double pairing_reduction;    // PTT / VSO
};

struct CachedTreeSetup {
    std::vector<std::vector<int>> all_sets;
    std::unique_ptr<MerkleTree> tree;
};

std::string formatTime(std::chrono::system_clock::time_point tp) {
    std::time_t t = std::chrono::system_clock::to_time_t(tp);
    std::ostringstream oss;
    oss << std::put_time(std::localtime(&t), "%H:%M:%S");
    return oss.str();
}

std::string formatDuration(double seconds) {
    int h = (int)(seconds / 3600);
    int m = (int)(std::fmod(seconds, 3600) / 60);
    int s = (int)(std::fmod(seconds, 60));
    std::ostringstream oss;
    if (h > 0) oss << h << "h ";
    if (h > 0 || m > 0) oss << m << "m ";
    oss << s << "s";
    return oss.str();
}

/**
 * Generate n sets for intersection benchmark.
 * Each set has intersection_size common elements {1,...,|I|} plus
 * unique_per_set unique elements. (All sets are queried since n=m.)
 * Deterministic given (n, intersection_size, unique_per_set).
 */
std::vector<std::vector<int>> generateSets(
    size_t n, size_t intersection_size, size_t unique_per_set
) {
    std::vector<std::vector<int>> all_sets;

    for (size_t i = 0; i < n; ++i) {
        std::vector<int> set;

        // Add common intersection elements
        for (size_t j = 0; j < intersection_size; ++j) {
            set.push_back(j + 1);
        }

        // Add unique elements per set
        for (size_t j = 0; j < unique_per_set; ++j) {
            int elem = 1000 + i * (unique_per_set + 1) + j;
            set.push_back(elem);
        }

        all_sets.push_back(set);
    }
    return all_sets;
}

/**
 * Build a Merkle tree from the given sets.
 * Returns a unique_ptr to the constructed tree.
 */
std::unique_ptr<MerkleTree> buildMerkleTree(
    const std::vector<std::vector<int>>& all_sets,
    PublicParams& params
) {
    std::vector<std::vector<mpz_class>> all_sets_mpz;
    all_sets_mpz.reserve(all_sets.size());
    for (const auto& set : all_sets) {
        std::vector<mpz_class> set_mpz;
        set_mpz.reserve(set.size());
        for (int val : set) {
            set_mpz.push_back(mpz_class(val));
        }
        all_sets_mpz.push_back(std::move(set_mpz));
    }

    auto tree = std::make_unique<MerkleTree>(params.accumulator);
    mpz_class alpha("123456789");
    tree->buildFromSets(all_sets_mpz, params.modulus, alpha);
    return tree;
}

BenchmarkResult runBenchmark(
    size_t n,
    size_t m,
    size_t intersection_size,
    size_t unique_per_set,
    PublicParams& params,
    MerkleTree& tree,
    const std::vector<std::vector<int>>& all_sets
) {
    BenchmarkResult result;
    result.n = n;
    result.m = m;
    result.intersection_size = intersection_size;

    // Compute average set size (only queried sets)
    size_t total_elements = 0;
    for (size_t i = 0; i < m; ++i) {
        total_elements += all_sets[i].size();
    }
    result.avg_set_size = total_elements / m;

    // Build intersection vector {1, ..., intersection_size}
    std::vector<int> intersection;
    for (size_t i = 0; i < intersection_size; ++i) {
        intersection.push_back(i + 1);
    }

    // Queried indices (first m sets)
    std::vector<size_t> queried_indices;
    for (size_t i = 0; i < m; ++i) {
        queried_indices.push_back(i);
    }

    // Create params with tree root
    GroupElement tree_root = tree.getRootDigest();
    PublicParams local_params(params.pairing_params, params.accumulator, params.modulus, tree_root);
    local_params.num_sets = n;

    std::cerr << "    actual |I|=" << result.intersection_size
              << ", avg_set_size=" << result.avg_set_size << std::endl;

    const int NUM_ITERATIONS = 3;

    // --- Phase 1/4: PTT Prove ---
    std::cerr << "    [Phase 1/4] PTT Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    auto phase_start = std::chrono::high_resolution_clock::now();

    PTT_IntersectionProof ptt_proof = PTT_Intersection::prove(
        tree, queried_indices, intersection, local_params
    );
    auto warmup_end = std::chrono::high_resolution_clock::now();
    double warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto ptt_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_proof = PTT_Intersection::prove(
            tree, queried_indices, intersection, local_params
        );
        auto now = std::chrono::system_clock::now();
        auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - ptt_prove_start).count();
        double avg_per_iter = elapsed / (i + 1);
        double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
        std::cerr << "      [PTT Prove] Iter " << i + 1 << "/" << NUM_ITERATIONS
                  << " - " << formatTime(now)
                  << " (iter: " << std::fixed << std::setprecision(1) << avg_per_iter << "s"
                  << ", ETA phase: " << formatDuration(remaining) << ")" << std::endl;
    }
    auto ptt_prove_end = std::chrono::high_resolution_clock::now();

    result.ptt_prove_ms = std::chrono::duration<double, std::milli>(ptt_prove_end - ptt_prove_start).count() / NUM_ITERATIONS;
    result.ptt_witnesses = ptt_proof.totalWitnesses();
    result.ptt_pairings = ptt_proof.totalPairings();

    auto phase_end = std::chrono::high_resolution_clock::now();
    double phase_sec = std::chrono::duration<double>(phase_end - phase_start).count();
    std::cerr << "    [Phase 1/4] PTT Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_prove_ms << "ms, " << result.ptt_pairings << " pairings"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 2/4: PTT Verify ---
    std::cerr << "    [Phase 2/4] PTT Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool ptt_valid = false;
    auto ptt_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_valid = PTT_Intersection::verify(ptt_proof, tree, local_params);
        auto now = std::chrono::system_clock::now();
        auto elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - ptt_verify_start).count();
        double avg_per_iter = elapsed / (i + 1);
        double remaining = avg_per_iter * (NUM_ITERATIONS - i - 1);
        std::cerr << "      [PTT Verify] Iter " << i + 1 << "/" << NUM_ITERATIONS
                  << " - " << formatTime(now)
                  << " (iter: " << std::fixed << std::setprecision(1) << avg_per_iter << "s"
                  << ", ETA phase: " << formatDuration(remaining) << ")" << std::endl;
    }
    auto ptt_verify_end = std::chrono::high_resolution_clock::now();

    result.ptt_verify_ms = std::chrono::duration<double, std::milli>(ptt_verify_end - ptt_verify_start).count() / NUM_ITERATIONS;
    if (!ptt_valid) {
        std::cerr << "    ✗ PTT verification FAILED for m=" << m << std::endl;
    }
    assert(ptt_valid);

    phase_sec = std::chrono::duration<double>(ptt_verify_end - phase_start).count();
    std::cerr << "    [Phase 2/4] PTT Verify done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_verify_ms << "ms (" << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 3/4: VSO Prove ---
    std::cerr << "    [Phase 3/4] VSO Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    VSO_IntersectionProof vso_proof = VSO_Intersection::prove(
        tree, queried_indices, intersection, local_params
    );
    warmup_end = std::chrono::high_resolution_clock::now();
    warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto vso_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_proof = VSO_Intersection::prove(
            tree, queried_indices, intersection, local_params
        );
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

    result.vso_prove_ms = std::chrono::duration<double, std::milli>(vso_prove_end - vso_prove_start).count() / NUM_ITERATIONS;
    result.vso_witnesses = vso_proof.totalWitnesses();

    // Calculate tree depth for AIC pairing count
    size_t depth = 0;
    size_t temp = n;
    while (temp > 1) {
        temp = (temp + 1) / 2;
        depth++;
    }
    result.vso_pairings = vso_proof.aic_proof.pairingCount(depth) + vso_proof.accPairings();

    phase_sec = std::chrono::duration<double>(vso_prove_end - phase_start).count();
    std::cerr << "    [Phase 3/4] VSO Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_prove_ms << "ms, " << result.vso_pairings << " pairings"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 4/4: VSO Verify ---
    std::cerr << "    [Phase 4/4] VSO Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool vso_valid = false;
    auto vso_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_valid = VSO_Intersection::verify(vso_proof, tree, local_params);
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

    result.vso_verify_ms = std::chrono::duration<double, std::milli>(vso_verify_end - vso_verify_start).count() / NUM_ITERATIONS;
    if (!vso_valid) {
        std::cerr << "    ✗ VSO verification FAILED for m=" << m << std::endl;
    }
    assert(vso_valid);

    phase_sec = std::chrono::duration<double>(vso_verify_end - phase_start).count();
    std::cerr << "    [Phase 4/4] VSO Verify done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_verify_ms << "ms (" << formatDuration(phase_sec) << ")" << std::endl;

    result.prove_speedup = result.ptt_prove_ms / result.vso_prove_ms;
    result.verify_speedup = result.ptt_verify_ms / result.vso_verify_ms;
    result.witness_reduction = (double)result.ptt_witnesses / (double)result.vso_witnesses;
    result.pairing_reduction = (double)result.ptt_pairings / (double)result.vso_pairings;

    return result;
}

void printHeader() {
    std::cout << "n,m,int_size,avg_set_size,"
              << "ptt_prove_ms,ptt_verify_ms,ptt_witnesses,ptt_pairings,"
              << "vso_prove_ms,vso_verify_ms,vso_witnesses,vso_pairings,"
              << "prove_speedup,verify_speedup,witness_reduction,pairing_reduction"
              << std::endl;
}

void printResult(const BenchmarkResult& result) {
    std::cout << std::fixed << std::setprecision(3);
    std::cout << result.n << ","
              << result.m << ","
              << result.intersection_size << ","
              << result.avg_set_size << ","
              << result.ptt_prove_ms << ","
              << result.ptt_verify_ms << ","
              << result.ptt_witnesses << ","
              << result.ptt_pairings << ","
              << result.vso_prove_ms << ","
              << result.vso_verify_ms << ","
              << result.vso_witnesses << ","
              << result.vso_pairings << ","
              << result.prove_speedup << ","
              << result.verify_speedup << ","
              << result.witness_reduction << ","
              << result.pairing_reduction << std::endl;
}

void printSummaryTable(const std::vector<BenchmarkResult>& results) {
    std::cout << "\n=== Summary Table ===" << std::endl;
    std::cout << std::setw(6) << "n"
              << std::setw(6) << "m"
              << std::setw(8) << "|I|"
              << std::setw(12) << "PTT P(ms)"
              << std::setw(12) << "VSO P(ms)"
              << std::setw(10) << "P Spd"
              << std::setw(12) << "PTT V(ms)"
              << std::setw(12) << "VSO V(ms)"
              << std::setw(10) << "V Spd"
              << std::setw(10) << "PTT Wit"
              << std::setw(10) << "VSO Wit"
              << std::setw(10) << "PTT Pair"
              << std::setw(10) << "VSO Pair" << std::endl;
    std::cout << std::string(140, '-') << std::endl;

    for (const auto& r : results) {
        std::cout << std::fixed << std::setprecision(2);
        std::cout << std::setw(6) << r.n
                  << std::setw(6) << r.m
                  << std::setw(8) << r.intersection_size
                  << std::setw(12) << r.ptt_prove_ms
                  << std::setw(12) << r.vso_prove_ms
                  << std::setw(9) << r.prove_speedup << "x"
                  << std::setw(12) << r.ptt_verify_ms
                  << std::setw(12) << r.vso_verify_ms
                  << std::setw(9) << r.verify_speedup << "x"
                  << std::setw(10) << r.ptt_witnesses
                  << std::setw(10) << r.vso_witnesses
                  << std::setw(10) << r.ptt_pairings
                  << std::setw(10) << r.vso_pairings << std::endl;
    }
}

void printKeyFormulas(size_t m, size_t d) {
    std::cout << "\n=== Pairing Count Formulas ===" << std::endl;
    std::cout << "  For m=" << m << ", tree depth d=" << d << ":" << std::endl;
    std::cout << "  - PTT Intersection:  AIC: 2m(d+1) + ACC: 3m+1  =  "
              << (2*m*(d+1) + 3*m + 1) << " pairings" << std::endl;
    std::cout << "  - VSO Intersection:  AIC: 2m(d+1) + ACC: 2     =  "
              << (2*m*(d+1) + 2) << " pairings" << std::endl;
    std::cout << "\n  Key improvement: ACC pairings reduced from 3m+1="
              << (3*m+1) << " to 2 (constant)" << std::endl;
    std::cout << std::endl;
}

int main() {
    auto benchmark_start = std::chrono::high_resolution_clock::now();
    auto wall_start = std::chrono::system_clock::now();

    std::cerr << "========================================" << std::endl;
    std::cerr << "  Full Intersection Protocol Comparison" << std::endl;
    std::cerr << "  Started: " << formatTime(wall_start) << std::endl;
    std::cerr << "========================================" << std::endl;

    std::cout << "=== Full Intersection Protocol Comparison Benchmark ===" << std::endl;
    std::cout << "Comparing: PTT Full Intersection vs VSO Full Intersection" << std::endl;
    std::cout << "(AIC + ACC combined)" << std::endl;
    std::cout << std::endl;

    // --- Configuration ---
    // (n, m, intersection_size, unique_per_set)
    // n = tree size (padded to next power of 2 for balanced Merkle tree)
    // m = number of queried sets (first m leaves)
    std::vector<std::tuple<size_t, size_t, size_t, size_t>> configurations;

    // Scenario A: Vary m with n=m (power-of-2), |I|=100, unique_per_set=20
    // Max Bézout degree: (1024-1)*20 = 20460 < 25000
    configurations.emplace_back(64, 64, 100, 20);
    configurations.emplace_back(128, 128, 100, 20);
    configurations.emplace_back(256, 256, 100, 20);
    configurations.emplace_back(512, 512, 100, 20);
    configurations.emplace_back(1024, 1024, 100, 20);

    // Scenario B: Vary |I| with fixed |S|=220 (m=n=128)
    // unique = |S| - |I| = 220 - |I|
    configurations.emplace_back(128, 128, 50, 170);
    configurations.emplace_back(128, 128, 100, 120);
    configurations.emplace_back(128, 128, 150, 70);
    configurations.emplace_back(128, 128, 200, 20);

    // Scenario C: Vary max cardinality (m=n=128, |I|=100, unique varies)
    // |S| = |I| + unique: 120, 150, 200, 250, 290
    // Max Bézout: 127*190 = 24130 < 25000
    configurations.emplace_back(128, 128, 100, 20);
    configurations.emplace_back(128, 128, 100, 50);
    configurations.emplace_back(128, 128, 100, 100);
    configurations.emplace_back(128, 128, 100, 150);
    configurations.emplace_back(128, 128, 100, 190);

    // --- Initialize crypto ---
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
    // PTT multiBezout: degree up to (m-1)*deg(F_i), m=1024, deg(F_i)=20 → 20460
    accumulator.setup(25000, alpha);
    setup_end = std::chrono::high_resolution_clock::now();
    setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Accumulator ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // --- Pre-build Merkle trees ---
    // Cache key: (n, intersection_size, unique_per_set)
    // For intersection, each config may have different n and intersection_size,
    // so we key on the full tuple.
    std::map<std::string, CachedTreeSetup> tree_cache;

    auto make_cache_key = [](size_t n, size_t int_size, size_t ups) -> std::string {
        return std::to_string(n) + "_" + std::to_string(int_size) + "_" + std::to_string(ups);
    };

    // Collect unique tree configurations
    std::set<std::string> unique_tree_keys;
    for (const auto& [n, m, int_size, unique_per_set] : configurations) {
        unique_tree_keys.insert(make_cache_key(n, int_size, unique_per_set));
    }

    std::cerr << "\n[Tree Build] Pre-building " << unique_tree_keys.size()
              << " Merkle trees (from " << configurations.size()
              << " configs)..." << std::endl;

    size_t tree_idx = 0;
    for (const auto& [n, m, int_size, unique_per_set] : configurations) {
        std::string key = make_cache_key(n, int_size, unique_per_set);
        if (tree_cache.count(key)) continue;  // Already built

        ++tree_idx;
        std::cerr << "  [Tree " << tree_idx << "/" << unique_tree_keys.size()
                  << "] n=" << n << ", |I|=" << int_size
                  << ", unique_per_set=" << unique_per_set
                  << " (set_size=" << (int_size + unique_per_set) << ")..." << std::endl;

        auto tree_start = std::chrono::high_resolution_clock::now();

        CachedTreeSetup setup;
        setup.all_sets = generateSets(n, int_size, unique_per_set);
        setup.tree = buildMerkleTree(setup.all_sets, params);

        auto tree_end = std::chrono::high_resolution_clock::now();
        double tree_sec = std::chrono::duration<double>(tree_end - tree_start).count();
        std::cerr << "  [Tree " << tree_idx << "/" << unique_tree_keys.size()
                  << "] Done (" << formatDuration(tree_sec) << ")" << std::endl;

        tree_cache[key] = std::move(setup);
    }

    std::cerr << "[Tree Build] All trees ready." << std::endl;

    // --- Run benchmarks ---
    size_t scenario_a_count = 5;
    size_t scenario_b_count = 4;

    std::cerr << "\n[Plan] " << configurations.size() << " configurations, 5 iterations each" << std::endl;
    std::cerr << "[Plan] Scenario A: 5 configs (varying m, |I|=100, |S|=120)" << std::endl;
    std::cerr << "[Plan] Scenario B: 4 configs (varying |I|, m=n=128, |S|=220)" << std::endl;
    std::cerr << "[Plan] Scenario C: 5 configs (varying |S|, m=n=128, |I|=100)" << std::endl;
    std::cerr << std::endl;

    printHeader();

    std::vector<BenchmarkResult> results;
    double total_config_seconds = 0;

    for (const auto& [n, m, int_size, unique_per_set] : configurations) {
        size_t config_idx = results.size() + 1;
        std::string key = make_cache_key(n, int_size, unique_per_set);

        std::cerr << "\n╔══════════════════════════════════════════════════" << std::endl;
        std::cerr << "║ [Config " << config_idx << "/" << configurations.size()
                  << "] n=" << n << ", m=" << m << ", |I|=" << int_size
                  << ", unique=" << unique_per_set << std::endl;
        if (config_idx <= scenario_a_count) {
            std::cerr << "║ Scenario A: Varying m (|I|=100, |S|=120)" << std::endl;
        } else if (config_idx <= scenario_a_count + scenario_b_count) {
            std::cerr << "║ Scenario B: Varying |I| (m=n=128, |S|=220)" << std::endl;
        } else {
            std::cerr << "║ Scenario C: Varying |S| (m=n=128, |I|=100)" << std::endl;
        }
        std::cerr << "║ (reusing cached tree: " << key << ")" << std::endl;

        auto config_start = std::chrono::high_resolution_clock::now();

        auto& cached = tree_cache[key];
        BenchmarkResult result = runBenchmark(
            n, m, int_size, unique_per_set, params,
            *cached.tree, cached.all_sets
        );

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

    // Print key formulas for largest benchmark
    auto& last = results.back();
    size_t depth = 0;
    size_t temp = last.n;
    while (temp > 1) {
        temp = (temp + 1) / 2;
        depth++;
    }
    printKeyFormulas(last.m, depth);

    std::cout << "=== Key Observations ===" << std::endl;
    std::cout << "  - PTT Full Intersection: O(m log m) witnesses + 3m+1 ACC pairings" << std::endl;
    std::cout << "  - VSO Full Intersection: O(m) witnesses + 2 ACC pairings (constant)" << std::endl;
    std::cout << "  - Witness reduction: " << std::fixed << std::setprecision(1)
              << results.back().witness_reduction << "x for m=" << last.m << std::endl;
    std::cout << "  - Pairing reduction: " << std::fixed << std::setprecision(1)
              << results.back().pairing_reduction << "x for m=" << last.m << std::endl;
    std::cout << "  - Verification speedup: " << std::fixed << std::setprecision(1)
              << results.back().verify_speedup << "x" << std::endl;
    std::cout << std::endl;

    std::cout << "=== Benchmark Complete ===" << std::endl;
    std::cout << "Output can be saved to CSV for plotting with:" << std::endl;
    std::cout << "  ./full_intersection_comparison > results/full_intersection_comparison.csv" << std::endl;

    auto benchmark_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(benchmark_end - benchmark_start).count();
    auto wall_end = std::chrono::system_clock::now();

    std::cerr << "\n========================================" << std::endl;
    std::cerr << "  Benchmark finished!" << std::endl;
    std::cerr << "  Start:    " << formatTime(wall_start) << std::endl;
    std::cerr << "  End:      " << formatTime(wall_end) << std::endl;
    std::cerr << "  Duration: " << formatDuration(total_sec) << std::endl;
    std::cerr << "  Configs:  " << results.size() << "/" << configurations.size() << " completed" << std::endl;
    std::cerr << "  Trees built: " << unique_tree_keys.size()
              << " (saved " << (configurations.size() - unique_tree_keys.size()) << " rebuilds)" << std::endl;
    std::cerr << "========================================" << std::endl;

    return 0;
}
