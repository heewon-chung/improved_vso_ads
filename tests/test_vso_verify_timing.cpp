/**
 * Diagnostic test: Measure per-step timing of VSO ACC Union verify
 * and check for zero/identity elements in proof components.
 */
#include "vso/vso_acc_union.h"
#include "ptt/ptt_acc_union.h"
#include <iostream>
#include <chrono>
#include <cassert>
#include <vector>
#include <set>
#include <algorithm>

using namespace ads_vso::vso;
using namespace ads_vso::ptt;
using namespace ads_vso::core;

std::vector<int> computeUnion(const std::vector<std::vector<int>>& sets) {
    std::set<int> u;
    for (const auto& s : sets) for (int e : s) u.insert(e);
    return std::vector<int>(u.begin(), u.end());
}

int main() {
    std::cout << "=== VSO Verify Timing Diagnostic ===" << std::endl;

    // Use benchmark-like parameters: m=10, larger sets
    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("9876543210");
    accumulator.setup(5000, alpha);  // Larger degree for bigger sets

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Generate m=10 sets, each with ~50 elements, overlapping
    size_t m = 10;
    std::vector<std::vector<int>> sets;
    for (size_t i = 0; i < m; ++i) {
        std::vector<int> s;
        for (int j = 0; j < 50; ++j) {
            s.push_back(static_cast<int>(i * 30 + j));
        }
        sets.push_back(s);
    }
    std::vector<int> union_result = computeUnion(sets);
    std::cout << "m=" << m << ", |U|=" << union_result.size() << std::endl;

    // Prove
    auto prove_start = std::chrono::high_resolution_clock::now();
    VSO_ACC_UnionProof proof = VSO_ACC_Union::prove(params, sets, union_result);
    auto prove_end = std::chrono::high_resolution_clock::now();
    double prove_ms = std::chrono::duration<double, std::milli>(prove_end - prove_start).count();
    std::cout << "Prove: " << prove_ms << " ms" << std::endl;

    // Check for identity elements
    std::cout << "\n--- Identity Element Check ---" << std::endl;
    std::cout << "A_acc identity? " << proof.A_acc.isIdentity() << std::endl;
    std::cout << "B_acc identity? " << proof.B_acc.isIdentity() << std::endl;
    std::cout << "Y_acc identity? " << proof.Y_acc.isIdentity() << std::endl;
    for (size_t i = 0; i < m; ++i) {
        if (proof.S_hat_witnesses[i].isIdentity()) {
            std::cout << "S_hat_witnesses[" << i << "] IS IDENTITY!" << std::endl;
        }
        if (proof.T_hat_witnesses[i].isIdentity()) {
            std::cout << "T_hat_witnesses[" << i << "] IS IDENTITY!" << std::endl;
        }
        if (proof.S_acc[i].isIdentity()) {
            std::cout << "S_acc[" << i << "] IS IDENTITY!" << std::endl;
        }
    }
    std::cout << "(No output above = no identity elements)" << std::endl;

    // Timed verify - total
    auto verify_start = std::chrono::high_resolution_clock::now();
    bool valid = VSO_ACC_Union::verify(params, proof);
    auto verify_end = std::chrono::high_resolution_clock::now();
    double verify_ms = std::chrono::duration<double, std::milli>(verify_end - verify_start).count();
    std::cout << "\nTotal Verify: " << verify_ms << " ms, valid=" << valid << std::endl;

    // Now do step-by-step timing
    std::cout << "\n--- Step-by-Step Timing ---" << std::endl;
    GroupElement g = pairing_params.getG1Generator();

    // Step 1: m+1 individual pairings
    auto t0 = std::chrono::high_resolution_clock::now();
    GroupElement lhs_cached = GroupElement::pairing(proof.A_acc, g);
    auto t1 = std::chrono::high_resolution_clock::now();
    std::cout << "Step 1 LHS pairing(A_acc, g): "
              << std::chrono::duration<double, std::milli>(t1 - t0).count() << " ms" << std::endl;

    for (size_t i = 0; i < m; ++i) {
        auto ta = std::chrono::high_resolution_clock::now();
        GroupElement rhs = GroupElement::pairing(proof.S_hat_witnesses[i], proof.S_acc[i]);
        auto tb = std::chrono::high_resolution_clock::now();
        bool eq = (lhs_cached == rhs);
        if (i < 3 || !eq) {
            std::cout << "  Step 1 RHS[" << i << "] pairing: "
                      << std::chrono::duration<double, std::milli>(tb - ta).count() << " ms, match=" << eq << std::endl;
        }
    }
    auto t2 = std::chrono::high_resolution_clock::now();
    std::cout << "Step 1 total: "
              << std::chrono::duration<double, std::milli>(t2 - t0).count() << " ms" << std::endl;

    // Step 2: 1 pairing + productPairing(m)
    auto t3 = std::chrono::high_resolution_clock::now();
    GroupElement lhs_step2 = GroupElement::pairing(proof.B_acc, g);
    auto t4 = std::chrono::high_resolution_clock::now();
    std::cout << "Step 2 LHS pairing(B_acc, g): "
              << std::chrono::duration<double, std::milli>(t4 - t3).count() << " ms" << std::endl;

    auto t5 = std::chrono::high_resolution_clock::now();
    GroupElement rhs_step2 = GroupElement::productPairing(
        proof.S_hat_witnesses, proof.T_hat_witnesses);
    auto t6 = std::chrono::high_resolution_clock::now();
    std::cout << "Step 2 RHS productPairing(" << m << "): "
              << std::chrono::duration<double, std::milli>(t6 - t5).count() << " ms" << std::endl;

    bool step2_ok = (lhs_step2 == rhs_step2);
    std::cout << "Step 2 match: " << step2_ok << std::endl;
    std::cout << "Step 2 total: "
              << std::chrono::duration<double, std::milli>(t6 - t3).count() << " ms" << std::endl;

    // Step 2 alternative: compute product of individual pairings
    auto t7 = std::chrono::high_resolution_clock::now();
    GroupElement rhs_step2_manual = GroupElement::pairing(
        proof.S_hat_witnesses[0], proof.T_hat_witnesses[0]);
    for (size_t i = 1; i < m; ++i) {
        rhs_step2_manual *= GroupElement::pairing(
            proof.S_hat_witnesses[i], proof.T_hat_witnesses[i]);
    }
    auto t8 = std::chrono::high_resolution_clock::now();
    std::cout << "Step 2 RHS manual " << m << " individual pairings: "
              << std::chrono::duration<double, std::milli>(t8 - t7).count() << " ms" << std::endl;
    std::cout << "Step 2 manual match: " << (lhs_step2 == rhs_step2_manual) << std::endl;
    std::cout << "productPairing == manual: " << (rhs_step2 == rhs_step2_manual) << std::endl;

    // Step 3
    auto t9 = std::chrono::high_resolution_clock::now();
    GroupElement rhs_step3 = GroupElement::pairing(proof.Y_acc, proof.B_acc);
    auto t10 = std::chrono::high_resolution_clock::now();
    std::cout << "\nStep 3 RHS pairing(Y_acc, B_acc): "
              << std::chrono::duration<double, std::milli>(t10 - t9).count() << " ms" << std::endl;
    std::cout << "Step 3 match: " << (lhs_cached == rhs_step3) << std::endl;

    std::cout << "\n=== Done ===" << std::endl;
    return 0;
}
