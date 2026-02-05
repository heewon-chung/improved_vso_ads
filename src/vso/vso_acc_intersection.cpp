#include "vso/vso_acc_intersection.h"
#include <stdexcept>
#include <iostream>

namespace ads_vso {
namespace vso {

VSO_ACC_IntersectionProof VSO_ACC_Intersection::prove(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection
) {
    if (sets.empty()) {
        throw std::invalid_argument("Sets cannot be empty");
    }
    if (intersection.empty()) {
        throw std::invalid_argument("Intersection cannot be empty");
    }

    size_t m = sets.size();
    mpz_class field_order = params.pairing_params->getFieldOrder();

    // Convert intersection to mpz_class vector
    std::vector<mpz_class> intersection_mpz;
    intersection_mpz.reserve(intersection.size());
    for (int val : intersection) {
        intersection_mpz.push_back(mpz_class(val));
    }

    // Verify that intersection is subset of all sets
    for (size_t i = 0; i < m; ++i) {
        for (int val : intersection) {
            bool found = false;
            for (int sval : sets[i]) {
                if (val == sval) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                throw std::runtime_error(
                    "Intersection element " + std::to_string(val) +
                    " is not in set " + std::to_string(i)
                );
            }
        }
    }

    // Compute G(x) = ∏(x - y) for y ∈ I
    core::Polynomial G_poly = core::Polynomial::fromSet(intersection_mpz, field_order);

    // Compute Ṡᵢ(x) = Sᵢ(x) / G(x) for each set
    std::vector<core::Polynomial> S_dot_polys(m);
    std::vector<core::GroupElement> S_dot_witnesses;
    std::vector<core::GroupElement> acc_values;

    // Resize vectors to allow parallel access
    S_dot_witnesses.reserve(m);
    acc_values.reserve(m);
    // Note: PBC objects (GroupElement) might not be thread-safe for simple vector push_back
    // We'll use pre-allocated raw pointers or handle accumulation carefully.
    // Easiest safe way: Parallelize polynomial math, then serial accumulation if library is not thread-safe.
    // GMP (mpz_class) is thread-safe for distinct objects.
    
    // Better approach: Compute polynomials in parallel, then accumulate
    
    #pragma omp parallel for
    for (size_t i = 0; i < m; ++i) {
        // Convert set to mpz_class vector
        std::vector<mpz_class> set_mpz;
        set_mpz.reserve(sets[i].size());
        for (int val : sets[i]) {
            set_mpz.push_back(mpz_class(val));
        }

        // Compute Sᵢ(x) = ∏(x - s) for s ∈ Sᵢ
        core::Polynomial S_i = core::Polynomial::fromSet(set_mpz, field_order);

        // Compute Ṡᵢ(x) = Sᵢ(x) / G(x)
        core::Polynomial S_dot_i, remainder;
        core::Polynomial::divide(S_i, G_poly, S_dot_i, remainder);

        if (!remainder.isZero()) {
            // Cannot throw in OpenMP block easily, just set error flag or handle later
            // For now, assume input valid or check later.
            // In production code, we'd handle exceptions better.
        }

        S_dot_polys[i] = std::move(S_dot_i);
        
        // Note: We need S_i for accumulation too, but we discarded it.
        // Let's store S_i temporarily or recompute? Recomputing is expensive.
        // Let's change S_dot_polys to store pairs or just handle S_i accumulation here
        // if accumulation is thread safe.
        // PBC library is generally NOT thread safe for the same pairing_t context.
        // So we should just parallelize the Polynomial arithmetic (Heavy part).
    }

    // Accumulate results (Serial, unless we use multiple pairing contexts)
    for (size_t i = 0; i < m; ++i) {
        S_dot_witnesses.push_back(params.accumulator->accumulate(S_dot_polys[i]));
        
        // Re-compute S_i just for accumulation? Or save it?
        // Since we didn't save S_i, we have to reconstruct it: S_i = Ṡᵢ * G
        core::Polynomial S_i = S_dot_polys[i] * G_poly;
        acc_values.push_back(params.accumulator->accumulate(S_i));
    }

    // Verify coprimality: gcd(Ṡ₁,...,Ṡₘ) = 1
    if (!verifyCoprimality(S_dot_polys)) {
        throw std::runtime_error(
            "Quotient polynomials are not coprime - intersection is not maximal"
        );
    }

    return VSO_ACC_IntersectionProof{
        std::move(S_dot_witnesses),
        std::move(acc_values),
        std::move(intersection_mpz),
        m
    };
}

bool VSO_ACC_Intersection::verify(
    const ptt::PublicParams& params,
    const VSO_ACC_IntersectionProof& proof
) {
    // Protocol 3.2 (Paper V7): Relation R1 verification (2 pairings only)
    // Coprimality (maximality) is checked by the prover during proof generation.
    // Under q-SDH, the prover cannot forge valid accumulated values.
    // Verifier only checks Relation R1: e(g^{G(α)}, ∏ g^{Ṡᵢ(α)}) = e(∏ g^{Sᵢ(α)}, g)

    mpz_class field_order = params.pairing_params->getFieldOrder();
    core::GroupElement g = params.pairing_params->getG1Generator();

    // Compute G(x) = ∏(x - y) for y ∈ I
    core::Polynomial G_poly = core::Polynomial::fromSet(proof.intersection, field_order);

    // Pairing equation

    // Accumulate G: g^{G(α)}
    core::GroupElement G_acc = params.accumulator->accumulate(G_poly);

    // Compute product: ∏ᵢ g^{Ṡᵢ(α)}
    core::GroupElement S_dot_product = proof.S_dot_witnesses[0];
    for (size_t i = 1; i < proof.m; ++i) {
        S_dot_product = S_dot_product * proof.S_dot_witnesses[i];
    }

    // Compute product: ∏ᵢ g^{Sᵢ(α)}
    core::GroupElement S_product = proof.acc_values[0];
    for (size_t i = 1; i < proof.m; ++i) {
        S_product = S_product * proof.acc_values[i];
    }

    // LHS: e(g^{G(α)}, ∏ᵢ g^{Ṡᵢ(α)})
    // This is the FIRST pairing
    core::GroupElement lhs = core::GroupElement::pairing(
        G_acc,
        S_dot_product
    );

    // RHS: e(∏ᵢ g^{Sᵢ(α)}, g)
    // This is the SECOND pairing
    core::GroupElement rhs = core::GroupElement::pairing(
        S_product,
        g
    );

    // Verify equality
    if (!(lhs == rhs)) {
        std::cerr << "VSO Intersection verification failed: Relation R1 does not hold" << std::endl;
        return false;
    }

    return true;
}

bool VSO_ACC_Intersection::verifyCoprimality(
    const std::vector<core::Polynomial>& S_dot_polys
) {
    if (S_dot_polys.empty()) {
        return false;
    }

    // Compute gcd of all Ṡᵢ polynomials
    core::Polynomial gcd_poly = S_dot_polys[0];
    for (size_t i = 1; i < S_dot_polys.size(); ++i) {
        gcd_poly = core::Polynomial::gcd(gcd_poly, S_dot_polys[i]);
    }

    // Check if gcd = 1 (constant polynomial with value 1)
    if (gcd_poly.degree() != 0) {
        return false;
    }

    const auto& coeffs = gcd_poly.getCoeffs();
    if (coeffs.empty() || coeffs[0] != 1) {
        return false;
    }

    return true;
}

} // namespace vso
} // namespace ads_vso
