#include "ptt/ptt_union.h"
#include "vso/vso_union.h"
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
 * Benchmark: PTT Union vs VSO Union
 *
 * Compares FULL protocol (AIC + ACC) runtime for:
 * - PTT: O(m log m) + N+3m+2 pairings
 * - VSO: O(m) + 2m+3 pairings
 *
 * Output: CSV format for paper plots
 *
 * Optimization: Merkle trees are built once per unique (n, unique_per_set)
 * pair and reused across configurations that share the same set parameters.
 */

struct BenchmarkResult {
    size_t n;
    size_t m;
    size_t union_size;
    size_t avg_set_size;

    double ptt_prove_ms;
    double ptt_verify_ms;
    size_t ptt_pairings;
    size_t ptt_witnesses;
    size_t ptt_proof_bytes;

    double vso_prove_ms;
    double vso_verify_ms;
    size_t vso_pairings;
    size_t vso_witnesses;
    size_t vso_proof_bytes;

    double prove_speedup;
    double verify_speedup;
    double pairing_reduction;
    double size_reduction;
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
 * Generate n sets with given unique_per_set parameter.
 * Each set has 3 shared elements from {1,2,3} plus unique_per_set unique elements.
 * Deterministic given (n, unique_per_set).
 */
std::vector<std::vector<int>> generateSets(size_t n, size_t unique_per_set) {
    std::vector<std::vector<int>> all_sets;
    size_t shared_elements = 5;

    std::vector<int> shared_pool;
    for (size_t i = 0; i < shared_elements; ++i) {
        shared_pool.push_back(i + 1);
    }

    size_t unique_base = 10000;
    for (size_t i = 0; i < n; ++i) {
        std::vector<int> set;

        size_t num_shared = std::min(shared_elements, (size_t)3);
        for (size_t j = 0; j < num_shared && j < shared_pool.size(); ++j) {
            set.push_back(shared_pool[j]);
        }

        for (size_t j = 0; j < unique_per_set; ++j) {
            int elem = unique_base + i * (unique_per_set + 1) + j;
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

/**
 * Compute the maximum polynomial degree needed across all configurations.
 * Accounts for all polynomials that get accumulated:
 * - Leaf Sᵢ(x): degree = set_size
 * - Product A(x) = ∏Sᵢ: degree = m × set_size
 * - Union Y(x): degree = union_size
 * - Complement Ŝᵢ(x) = ∏_{j≠i}Sⱼ: degree = (m-1) × set_size
 * - Bézout T̂ᵢ(x): degree ≤ unique_per_set × m(m-1)/2
 */
size_t computeMaxDegree(
    const std::vector<std::tuple<size_t, size_t, size_t, size_t>>& configurations
) {
    size_t max_degree = 0;
    for (const auto& [n, m, union_size, unique_per_set] : configurations) {
        size_t set_size = unique_per_set + 3;
        max_degree = std::max(max_degree, set_size);
        max_degree = std::max(max_degree, m * set_size);
        max_degree = std::max(max_degree, union_size);
        max_degree = std::max(max_degree, (m - 1) * set_size);
        max_degree = std::max(max_degree, unique_per_set * m * (m - 1) / 2);
    }
    return max_degree;
}

BenchmarkResult runBenchmark(
    size_t n,
    size_t m,
    size_t union_size,
    size_t unique_per_set,
    PublicParams& params,
    MerkleTree& tree,
    const std::vector<std::vector<int>>& all_sets
) {
    BenchmarkResult result;
    result.n = n;
    result.m = m;
    result.union_size = union_size;

    // --- Compute union from queried sets ---
    std::vector<std::vector<int>> sets(all_sets.begin(), all_sets.begin() + m);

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
    result.avg_set_size = total_elements / m;

    std::vector<size_t> queried_indices;
    for (size_t i = 0; i < m; ++i) {
        queried_indices.push_back(i);
    }

    std::cerr << "    actual |U|=" << result.union_size
              << ", avg_set_size=" << result.avg_set_size << std::endl;

    const int NUM_ITERATIONS = 1;

    // --- Phase 1: PTT Prove ---
    std::cerr << "    [Phase 1/4] PTT Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    auto phase_start = std::chrono::high_resolution_clock::now();

    PTT_UnionProof ptt_proof = PTT_Union::prove(tree, queried_indices, union_result, params);
    auto warmup_end = std::chrono::high_resolution_clock::now();
    double warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto ptt_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_proof = PTT_Union::prove(tree, queried_indices, union_result, params);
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
    result.ptt_pairings = ptt_proof.totalPairings();
    result.ptt_witnesses = ptt_proof.totalWitnesses();
    result.ptt_proof_bytes = result.ptt_witnesses * 128 + 3 * 128;

    auto phase_end = std::chrono::high_resolution_clock::now();
    double phase_sec = std::chrono::duration<double>(phase_end - phase_start).count();
    std::cerr << "    [Phase 1/4] PTT Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.ptt_prove_ms << "ms, " << result.ptt_pairings << " pairings"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 2: PTT Verify ---
    std::cerr << "    [Phase 2/4] PTT Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool ptt_valid = false;
    auto ptt_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        ptt_valid = PTT_Union::verify(ptt_proof, tree, params);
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

    // --- Phase 3: VSO Prove ---
    std::cerr << "    [Phase 3/4] VSO Prove (warmup + " << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    VSO_UnionProof vso_proof = VSO_Union::prove(tree, queried_indices, union_result, params);
    warmup_end = std::chrono::high_resolution_clock::now();
    warmup_sec = std::chrono::duration<double>(warmup_end - phase_start).count();
    std::cerr << "      Warmup done (" << std::fixed << std::setprecision(1) << warmup_sec << "s)" << std::endl;

    auto vso_prove_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_proof = VSO_Union::prove(tree, queried_indices, union_result, params);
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
    size_t depth = 0;
    size_t temp = m;
    while (temp > 1) {
        temp = (temp + 1) / 2;
        depth++;
    }
    result.vso_pairings = vso_proof.aic_proof.pairingCount(depth) + vso_proof.accPairings();
    result.vso_witnesses = vso_proof.totalWitnesses();
    result.vso_proof_bytes = vso_proof.totalProofSize();

    phase_sec = std::chrono::duration<double>(vso_prove_end - phase_start).count();
    std::cerr << "    [Phase 3/4] VSO Prove done. Avg=" << std::fixed << std::setprecision(1)
              << result.vso_prove_ms << "ms, " << result.vso_pairings << " pairings"
              << " (total: " << formatDuration(phase_sec) << ")" << std::endl;

    // --- Phase 4: VSO Verify ---
    std::cerr << "    [Phase 4/4] VSO Verify (" << NUM_ITERATIONS << " iterations)..." << std::endl;
    phase_start = std::chrono::high_resolution_clock::now();

    bool vso_valid = false;
    auto vso_verify_start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < NUM_ITERATIONS; ++i) {
        vso_valid = VSO_Union::verify(vso_proof, tree, params);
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
    result.pairing_reduction = (double)result.ptt_pairings / (double)result.vso_pairings;
    result.size_reduction = (double)result.ptt_proof_bytes / (double)result.vso_proof_bytes;

    return result;
}

void printHeader() {
    std::cout << "n,m,union_size,avg_set_size,"
              << "ptt_prove_ms,ptt_verify_ms,ptt_pairings,ptt_witnesses,ptt_bytes,"
              << "vso_prove_ms,vso_verify_ms,vso_pairings,vso_witnesses,vso_bytes,"
              << "prove_speedup,verify_speedup,pairing_reduction,size_reduction" << std::endl;
}

void printResult(const BenchmarkResult& result) {
    std::cout << std::fixed << std::setprecision(3);
    std::cout << result.n << ","
              << result.m << ","
              << result.union_size << ","
              << result.avg_set_size << ","
              << result.ptt_prove_ms << ","
              << result.ptt_verify_ms << ","
              << result.ptt_pairings << ","
              << result.ptt_witnesses << ","
              << result.ptt_proof_bytes << ","
              << result.vso_prove_ms << ","
              << result.vso_verify_ms << ","
              << result.vso_pairings << ","
              << result.vso_witnesses << ","
              << result.vso_proof_bytes << ","
              << result.prove_speedup << ","
              << result.verify_speedup << ","
              << result.pairing_reduction << ","
              << result.size_reduction << std::endl;
}

void printSummaryTable(const std::vector<BenchmarkResult>& results) {
    std::cout << "\n=== Summary Table ===" << std::endl;
    std::cout << std::setw(6) << "N"
              << std::setw(6) << "m"
              << std::setw(8) << "|U|"
              << std::setw(10) << "PTT P"
              << std::setw(10) << "VSO P"
              << std::setw(9) << "P Spd"
              << std::setw(10) << "PTT V"
              << std::setw(10) << "VSO V"
              << std::setw(9) << "V Spd"
              << std::setw(10) << "PTT Pair"
              << std::setw(10) << "VSO Pair"
              << std::setw(10) << "PTT Wit"
              << std::setw(10) << "VSO Wit"
              << std::setw(10) << "PTT Byte"
              << std::setw(10) << "VSO Byte" << std::endl;
    std::cout << std::string(148, '-') << std::endl;

    for (const auto& r : results) {
        std::cout << std::fixed << std::setprecision(2);
        std::cout << std::setw(6) << r.n
                  << std::setw(6) << r.m
                  << std::setw(8) << r.union_size
                  << std::setw(10) << r.ptt_prove_ms
                  << std::setw(10) << r.vso_prove_ms
                  << std::setw(8) << r.prove_speedup << "x"
                  << std::setw(10) << r.ptt_verify_ms
                  << std::setw(10) << r.vso_verify_ms
                  << std::setw(8) << r.verify_speedup << "x"
                  << std::setw(10) << r.ptt_pairings
                  << std::setw(10) << r.vso_pairings
                  << std::setw(10) << r.ptt_witnesses
                  << std::setw(10) << r.vso_witnesses
                  << std::setw(10) << r.ptt_proof_bytes
                  << std::setw(10) << r.vso_proof_bytes << std::endl;
    }
}

void printKeyFormulas(size_t m, size_t N) {
    std::cout << "\n=== Pairing Count Formulas ===" << std::endl;
    std::cout << "  For m=" << m << ", N=" << N << ":" << std::endl;
    std::cout << "  - PTT Union:  AIC: 2m(d+1) + ACC: N+3m+2  =  ~" << (N + 3*m + 2) << " pairings" << std::endl;
    std::cout << "  - VSO Union:  AIC: O(m)    + ACC: 2m+3    =  " << (2*m + 3) << " pairings" << std::endl;
    std::cout << std::endl;
}

int main() {
    auto benchmark_start = std::chrono::high_resolution_clock::now();
    auto wall_start = std::chrono::system_clock::now();

    std::cerr << "========================================" << std::endl;
    std::cerr << "  Full Union Protocol Comparison" << std::endl;
    std::cerr << "  Started: " << formatTime(wall_start) << std::endl;
    std::cerr << "========================================" << std::endl;

    std::cout << "=== Union Protocol Comparison Benchmark ===" << std::endl;
    std::cout << "Comparing: PTT Union vs VSO Union" << std::endl;
    std::cout << std::endl;

    // --- Configuration ---
    // Tuple: (tree_n, m, target_union_size, unique_per_set)
    // n = 3 + unique_per_set, |U| = 3 + m * unique_per_set
    std::vector<std::tuple<size_t, size_t, size_t, size_t>> configurations;

    // Scenario A: Vary m, n=50 fixed (unique=47)
    configurations.emplace_back(128, 8, 379, 47);    // |U| = 3 + 8*47 = 379
    configurations.emplace_back(128, 16, 755, 47);   // |U| = 3 + 16*47 = 755
    configurations.emplace_back(128, 32, 1507, 47);  // |U| = 3 + 32*47 = 1507
    configurations.emplace_back(128, 64, 3011, 47);  // |U| = 3 + 64*47 = 3011

    // Scenario B: Vary n, m=32 fixed
    configurations.emplace_back(128, 32, 707, 22);   // n=25, |U| = 3 + 32*22 = 707
    configurations.emplace_back(128, 32, 1507, 47);  // n=50, |U| = 3 + 32*47 = 1507
    configurations.emplace_back(128, 32, 2307, 72);  // n=75, |U| = 3 + 32*72 = 2307
    configurations.emplace_back(128, 32, 3107, 97);  // n=100, |U| = 3 + 32*97 = 3107

    // --- Compute max polynomial degree needed ---
    size_t max_degree_needed = computeMaxDegree(configurations);
    size_t setup_degree = max_degree_needed * 2;

    std::cerr << "\n[Setup] Max polynomial degree needed: " << max_degree_needed << std::endl;
    std::cerr << "[Setup] Accumulator setup degree: " << setup_degree << std::endl;

    // --- Initialize crypto ---
    std::cerr << "[Setup] Initializing pairing parameters (512-bit)..." << std::endl;
    auto setup_start = std::chrono::high_resolution_clock::now();
    PairingParams pairing_params(512, 512);
    auto setup_end = std::chrono::high_resolution_clock::now();
    double setup_sec = std::chrono::duration<double>(setup_end - setup_start).count();
    std::cerr << "[Setup] Pairing params ready (" << std::fixed << std::setprecision(1) << setup_sec << "s)" << std::endl;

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

    // --- Pre-build Merkle trees (one per unique unique_per_set) ---
    std::map<size_t, CachedTreeSetup> tree_cache;

    std::set<size_t> unique_ups_values;
    for (const auto& [tree_n, m, union_size, unique_per_set] : configurations) {
        unique_ups_values.insert(unique_per_set);
    }

    std::cerr << "\n[Tree Build] Pre-building " << unique_ups_values.size()
              << " Merkle trees (from " << configurations.size()
              << " configs)..." << std::endl;

    size_t tree_idx = 0;
    for (size_t ups : unique_ups_values) {
        ++tree_idx;
        size_t tree_n = 128;
        for (const auto& [cn, cm, cu, cup] : configurations) {
            if (cup == ups) {
                tree_n = cn;
                break;
            }
        }

        std::cerr << "  [Tree " << tree_idx << "/" << unique_ups_values.size()
                  << "] tree_n=" << tree_n << ", unique_per_set=" << ups
                  << " (set_size=" << (ups + 3) << ")..." << std::endl;

        auto tree_start = std::chrono::high_resolution_clock::now();

        CachedTreeSetup setup;
        setup.all_sets = generateSets(tree_n, ups);
        setup.tree = buildMerkleTree(setup.all_sets, params);

        auto tree_end = std::chrono::high_resolution_clock::now();
        double tree_sec = std::chrono::duration<double>(tree_end - tree_start).count();
        std::cerr << "  [Tree " << tree_idx << "/" << unique_ups_values.size()
                  << "] Done (" << formatDuration(tree_sec) << ")" << std::endl;

        tree_cache[ups] = std::move(setup);
    }

    std::cerr << "[Tree Build] All trees ready." << std::endl;

    // --- Run benchmarks ---
    std::cerr << "\n[Plan] " << configurations.size() << " configurations, 10 iterations each" << std::endl;
    std::cerr << "[Plan] Scenario A: 4 configs (vary m=8,16,32,64, n=50 fixed)" << std::endl;
    std::cerr << "[Plan] Scenario B: 4 configs (vary n=25,50,75,100, m=32 fixed)" << std::endl;
    std::cerr << std::endl;

    printHeader();

    std::vector<BenchmarkResult> results;
    double total_config_seconds = 0;

    for (const auto& [tree_n, m, union_size, unique_per_set] : configurations) {
        size_t config_idx = results.size() + 1;
        size_t set_size = 3 + unique_per_set;
        std::cerr << "\n╔══════════════════════════════════════════════════" << std::endl;
        std::cerr << "║ [Config " << config_idx << "/" << configurations.size()
                  << "] tree_n=" << tree_n << ", m=" << m << ", n=" << set_size
                  << ", target |U|=" << union_size << std::endl;
        if (config_idx <= 4) {
            std::cerr << "║ Scenario A: Vary m (n=50 fixed)" << std::endl;
        } else {
            std::cerr << "║ Scenario B: Vary n (m=32 fixed)" << std::endl;
        }
        std::cerr << "║ (reusing cached tree for unique_per_set=" << unique_per_set << ")" << std::endl;

        auto config_start = std::chrono::high_resolution_clock::now();

        auto& cached = tree_cache[unique_per_set];
        BenchmarkResult result = runBenchmark(
            tree_n, m, union_size, unique_per_set, params,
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

    printSummaryTable(results);

    auto& last = results.back();
    printKeyFormulas(last.m, last.union_size);

    std::cout << "=== Key Observations ===" << std::endl;
    std::cout << "  - Scenario A (Vary m=8-64, n=50 fixed): |U| grows with m" << std::endl;
    std::cout << "    PTT pairings: N+3m+2 (dominated by N), VSO: 2m+3" << std::endl;
    std::cout << "  - Scenario B (Vary n=25-100, m=32 fixed): |U| grows with n" << std::endl;
    std::cout << "    PTT pairings grow with |U|, VSO constant at " << (2*32 + 3) << std::endl;
    std::cout << "  - Maximum pairing reduction: " << std::fixed << std::setprecision(1)
              << results.back().pairing_reduction << "x for m=" << last.m
              << ", |U|=" << last.union_size << std::endl;
    std::cout << "  - Verification speedup: " << std::fixed << std::setprecision(1)
              << results.back().verify_speedup << "x" << std::endl;
    std::cout << std::endl;

    auto benchmark_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(benchmark_end - benchmark_start).count();
    auto wall_end = std::chrono::system_clock::now();

    std::cout << "=== Benchmark Complete ===" << std::endl;
    std::cout << "Output can be saved to CSV for plotting with:" << std::endl;
    std::cout << "  ./union_comparison > results/union_comparison.csv" << std::endl;

    std::cerr << "\n========================================" << std::endl;
    std::cerr << "  Benchmark finished!" << std::endl;
    std::cerr << "  Start:    " << formatTime(wall_start) << std::endl;
    std::cerr << "  End:      " << formatTime(wall_end) << std::endl;
    std::cerr << "  Duration: " << formatDuration(total_sec) << std::endl;
    std::cerr << "  Configs:  " << results.size() << "/" << configurations.size() << " completed" << std::endl;
    std::cerr << "  Trees built: " << unique_ups_values.size()
              << " (saved " << (configurations.size() - unique_ups_values.size()) << " rebuilds)" << std::endl;
    std::cerr << "========================================" << std::endl;

    return 0;
}
