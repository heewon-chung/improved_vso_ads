#include "vso/vso_acc_union.h"
#include <random>
#include <stdexcept>
#include <algorithm>
#include <iostream>

namespace ads_vso {
namespace vso {

core::Polynomial VSO_ACC_Union::computeComplement(
    const std::vector<core::Polynomial>& S_polys,
    size_t i,
    const mpz_class& modulus
) {
    core::Polynomial result = core::Polynomial::constant(1, modulus);
    for (size_t j = 0; j < S_polys.size(); ++j) {
        if (j != i) {
            result = result * S_polys[j];
        }
    }
    return result;
}

std::vector<core::Polynomial> VSO_ACC_Union::computeAllComplements(
    const std::vector<core::Polynomial>& S_polys,
    const mpz_class& modulus
) {
    size_t m = S_polys.size();
    if (m <= 1) {
        return {core::Polynomial::constant(1, modulus)};
    }

    // prefix[i] = S₀ * S₁ * ... * S_{i-1}
    std::vector<core::Polynomial> prefix(m, core::Polynomial::constant(1, modulus));
    for (size_t i = 1; i < m; ++i) {
        prefix[i] = prefix[i - 1] * S_polys[i - 1];
    }

    // suffix[i] = S_{i+1} * S_{i+2} * ... * S_{m-1}
    std::vector<core::Polynomial> suffix(m, core::Polynomial::constant(1, modulus));
    for (size_t i = m - 1; i > 0; --i) {
        suffix[i - 1] = suffix[i] * S_polys[i];
    }

    // Ŝᵢ = prefix[i] * suffix[i]
    std::vector<core::Polynomial> complements(m);
    for (size_t i = 0; i < m; ++i) {
        complements[i] = prefix[i] * suffix[i];
    }

    return complements;
}

VSO_ACC_UnionProof VSO_ACC_Union::prove(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set
) {
    size_t m = sets.size();
    mpz_class field_order = params.pairing_params->getFieldOrder();

    // Step 1: Convert sets to polynomials Sᵢ(x)
    std::vector<core::Polynomial> S_polys;
    std::vector<core::GroupElement> S_acc;

    for (const auto& set : sets) {
        // Convert int set to mpz_class
        std::vector<mpz_class> set_mpz;
        for (int val : set) {
            set_mpz.push_back(mpz_class(val));
        }

        core::Polynomial S_poly = core::Polynomial::fromSet(set_mpz, field_order);
        S_polys.push_back(S_poly);
        S_acc.push_back(params.accumulator->accumulate(S_poly));
    }

    // Step 2: Compute A(x) = ∏ᵢ Sᵢ(x)
    core::Polynomial A_poly = core::Polynomial::constant(1, field_order);
    for (const auto& S_poly : S_polys) {
        A_poly = A_poly * S_poly;
    }
    core::GroupElement A_acc = params.accumulator->accumulate(A_poly);

    std::vector<core::Polynomial> S_hat_polys = computeAllComplements(S_polys, field_order);
    std::vector<core::GroupElement> S_hat_witnesses;
    S_hat_witnesses.reserve(m);

    // Accumulate witnesses (Serial)
    for (size_t i = 0; i < m; ++i) {
        S_hat_witnesses.push_back(params.accumulator->accumulate(S_hat_polys[i]));
    }

    // Step 4: Compute B(x) = gcd(Ŝ₁,...,Ŝₘ)
    core::Polynomial B_poly = core::Polynomial::multiGcd(S_hat_polys);
    core::GroupElement B_acc = params.accumulator->accumulate(B_poly);

    // Step 5: Compute Bézout coefficients T̂ᵢ(x) such that Σᵢ T̂ᵢ(x)Ŝᵢ(x) = B(x)
    core::Polynomial computed_gcd;  // Will be set to B(x)
    std::vector<core::Polynomial> T_hat_polys;
    // multiBezout is recursive and hard to parallelize at top level, but internal operations might benefit if granular enough
    core::Polynomial::multiBezout(S_hat_polys, computed_gcd, T_hat_polys);

    std::vector<core::GroupElement> T_hat_witnesses;
    T_hat_witnesses.reserve(m);
    
    for (const auto& T_hat : T_hat_polys) {
        T_hat_witnesses.push_back(params.accumulator->accumulate(T_hat));
    }

    // Step 6: Compute Y(x) from union
    std::vector<mpz_class> union_mpz;
    for (int val : union_set) {
        union_mpz.push_back(mpz_class(val));
    }
    core::Polynomial Y_poly = core::Polynomial::fromSet(union_mpz, field_order);
    core::GroupElement Y_acc = params.accumulator->accumulate(Y_poly);

    // Construct proof using designated initializers to avoid default constructor issue
    return VSO_ACC_UnionProof{
        std::move(S_hat_witnesses),
        std::move(T_hat_witnesses),
        std::move(A_acc),
        std::move(B_acc),
        std::move(Y_acc),
        std::move(S_acc),
        std::move(union_mpz),
        m
    };
}

bool VSO_ACC_Union::verify(
    const ptt::PublicParams& params,
    const VSO_ACC_UnionProof& proof
) {
    size_t m = proof.m;
    mpz_class field_order = params.pairing_params->getFieldOrder();

    // Get generator g
    core::GroupElement g = params.pairing_params->getG1Generator();

    // ==================== STEP ①: Product Verification (OPTIMIZED) ====================
    // Verify ∀i: A(x) = Ŝᵢ(x)·Sᵢ(x)
    // Check: e(g^{A(α)}, g) = e(g^{Ŝᵢ(α)}, g^{Sᵢ(α)}) for each i
    //
    // OPTIMIZATION: Cache e(g^{A(α)}, g) to avoid recomputing m times
    // - Before: 2m pairings (m LHS + m RHS)
    // - After: m+1 pairings (1 cached LHS + m RHS)

    // Cache LHS (same for all i)
    core::GroupElement lhs_cached = core::GroupElement::pairing(proof.A_acc, g);

    for (size_t i = 0; i < m; ++i) {
        // RHS: e(g^{Ŝᵢ(α)}, g^{Sᵢ(α)})
        core::GroupElement rhs = core::GroupElement::pairing(
            proof.S_hat_witnesses[i],
            proof.S_acc[i]
        );

    if (!(lhs_cached == rhs)) {
        std::cerr << "Step 1 failed for set " << i << std::endl;
        return false;  // Step ① failed for set i
    }

    }

    // Step ① complete: m+1 pairings total

    // ==================== STEP ②: Bézout Identity Verification ====================
    // Verify B(x) = Σᵢ T̂ᵢ(x)Ŝᵢ(x)
    // Check: e(g^{B(α)}, g) = ∏ᵢ e(g^{Ŝᵢ(α)}, g^{T̂ᵢ(α)})

    // LHS: e(g^{B(α)}, g)
    core::GroupElement lhs_step2 = core::GroupElement::pairing(proof.B_acc, g);

    // RHS: ∏ᵢ e(g^{Ŝᵢ(α)}, g^{T̂ᵢ(α)}) — batched via PBC's element_prod_pairing
    core::GroupElement rhs_step2 = core::GroupElement::productPairing(
        proof.S_hat_witnesses,
        proof.T_hat_witnesses
    );

    if (!(lhs_step2 == rhs_step2)) {
        std::cerr << "Step 2 failed" << std::endl;
        return false;  // Step ② failed
    }

     // ==================== STEP ③: Product-GCD Relation ====================
     // Verify A(x) = Y(x)·B(x)
     // Check: e(g^{A(α)}, g) = e(g^{Y(α)}, g^{B(α)})
 
     // LHS: reuse e(g^{A(α)}, g) from Step ①
     core::GroupElement lhs_step3 = lhs_cached;

    // RHS: e(g^{Y(α)}, g^{B(α)})
    core::GroupElement rhs_step3 = core::GroupElement::pairing(proof.Y_acc, proof.B_acc);

    if (!(lhs_step3 == rhs_step3)) {
        std::cerr << "Step 3 failed" << std::endl;
        return false;  // Step ③ failed
    }

    // All three steps passed!
    return true;
}

} // namespace vso
} // namespace ads_vso
