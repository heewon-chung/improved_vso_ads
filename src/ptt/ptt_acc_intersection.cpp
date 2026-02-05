#include "ptt/ptt_acc_intersection.h"
#include <stdexcept>
#include <iostream>

namespace ads_vso {
namespace ptt {

PTT_ACC_IntersectionProof PTT_ACC_Intersection::prove(
    const PublicParams& params,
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

    // Compute Fᵢ(x) and Hᵢ(x) for each set
    std::vector<core::Polynomial> F_polys;
    std::vector<core::GroupElement> omega_dot;
    std::vector<core::GroupElement> omega_ddot;
    std::vector<core::GroupElement> acc_values;

    F_polys.reserve(m);
    omega_dot.reserve(m);
    omega_ddot.reserve(m);
    acc_values.reserve(m);

    for (size_t i = 0; i < m; ++i) {
        // Convert set to mpz_class vector
        std::vector<mpz_class> set_mpz;
        set_mpz.reserve(sets[i].size());
        for (int val : sets[i]) {
            set_mpz.push_back(mpz_class(val));
        }

        // Compute Sᵢ(x) = ∏(x - s) for s ∈ Sᵢ
        core::Polynomial S_i = core::Polynomial::fromSet(set_mpz, field_order);

        // Compute set difference: Sᵢ \ I
        std::vector<mpz_class> diff_set;
        for (int val : sets[i]) {
            bool in_intersection = false;
            for (int ival : intersection) {
                if (val == ival) {
                    in_intersection = true;
                    break;
                }
            }
            if (!in_intersection) {
                diff_set.push_back(mpz_class(val));
            }
        }

        // Fᵢ(x) = ∏_{s∈Sᵢ\I}(x - s)
        core::Polynomial F_i;
        if (diff_set.empty()) {
            // If Sᵢ = I, then Fᵢ(x) = 1
            F_i = core::Polynomial(mpz_class(1), field_order);
        } else {
            F_i = core::Polynomial::fromSet(diff_set, field_order);
        }
        F_polys.push_back(F_i);

        // Accumulate Fᵢ: ω̇ᵢ = g^{Fᵢ(α)}
        omega_dot.push_back(params.accumulator->accumulate(F_i));

        // Accumulate Sᵢ: aᵢ = g^{Sᵢ(α)}
        acc_values.push_back(params.accumulator->accumulate(S_i));
    }

    // Compute Bézout coefficients: find Hᵢ such that Σᵢ Fᵢ(x)Hᵢ(x) = gcd(F₁,...,Fₘ)
    core::Polynomial gcd_poly;
    std::vector<core::Polynomial> H_polys;
    core::Polynomial::multiBezout(F_polys, gcd_poly, H_polys);

    // Verify that gcd = 1 (set differences are coprime)
    if (gcd_poly.degree() != 0 || gcd_poly.getCoeffs()[0] != 1) {
        throw std::runtime_error(
            "Bézout identity failed - set differences are not coprime (intersection is not maximal)"
        );
    }

    // Accumulate Hᵢ: ω̈ᵢ = g^{Hᵢ(α)}
    for (size_t i = 0; i < m; ++i) {
        omega_ddot.push_back(params.accumulator->accumulate(H_polys[i]));
    }

    return PTT_ACC_IntersectionProof{
        std::move(omega_dot),
        std::move(omega_ddot),
        std::move(acc_values),
        std::move(intersection_mpz),
        m
    };
}

bool PTT_ACC_Intersection::verify(
    const PublicParams& params,
    const PTT_ACC_IntersectionProof& proof
) {
    // Verify both conditions
    if (!verifyCondition1(params, proof)) {
        std::cerr << "Condition #1 failed: Some set does not contain intersection" << std::endl;
        return false;
    }

    if (!verifyCondition2(params, proof)) {
        std::cerr << "Condition #2 failed: Set differences are not coprime" << std::endl;
        return false;
    }

    return true;
}

bool PTT_ACC_Intersection::verifyCondition1(
    const PublicParams& params,
    const PTT_ACC_IntersectionProof& proof
) {
    /**
     * Verify Condition #1: ∀i ∈ [1..m]: Sᵢ(x) = G(x) · Fᵢ(x)
     *
     * Paper equation (line 758):
     *   e(aᵢ, g) = e(∏_{k=0}^t (g^{α^k})^{bₖ}, ω̇ᵢ)
     *
     * Where:
     *   - aᵢ = g^{Sᵢ(α)}
     *   - G(x) = Σₖ bₖx^k is the intersection polynomial
     *   - ω̇ᵢ = g^{Fᵢ(α)}
     *
     * This checks that Sᵢ(α) = G(α) · Fᵢ(α)
     *
     * For each i:
     *   LHS = e(aᵢ, g) = e(g^{Sᵢ(α)}, g) = e(g, g)^{Sᵢ(α)}
     *   RHS = e(g^{G(α)}, ω̇ᵢ) = e(g^{G(α)}, g^{Fᵢ(α)}) = e(g, g)^{G(α)·Fᵢ(α)}
     *
     * Cost: 2 pairings per set = 2m pairings total
     */

    mpz_class field_order = params.pairing_params->getFieldOrder();
    core::GroupElement g = params.pairing_params->getG1Generator();

    // Compute G(x) = ∏(x - y) for y ∈ I
    core::Polynomial G_poly = core::Polynomial::fromSet(proof.intersection, field_order);

    // Compute g^{G(α)} by accumulating G
    core::GroupElement G_acc = params.accumulator->accumulate(G_poly);

    for (size_t i = 0; i < proof.m; ++i) {
        // LHS: e(aᵢ, g)
        core::GroupElement lhs = core::GroupElement::pairing(
            proof.acc_values[i],
            g
        );

        // RHS: e(g^{G(α)}, ω̇ᵢ)
        core::GroupElement rhs = core::GroupElement::pairing(
            G_acc,
            proof.omega_dot[i]
        );

        // Verify equality
        if (!(lhs == rhs)) {
            std::cerr << "Condition #1 failed for set " << i << std::endl;
            return false;
        }
    }

    return true;
}

bool PTT_ACC_Intersection::verifyCondition2(
    const PublicParams& params,
    const PTT_ACC_IntersectionProof& proof
) {
    /**
     * Verify Condition #2: ∩(Sᵢ\I) = ∅ (coprimality via Bézout)
     *
     * Paper equation (line 760):
     *   ∏ᵢ₌₁ᵐ e(ω̈ᵢ, ω̇ᵢ) = e(g, g)
     *
     * Where:
     *   - ω̈ᵢ = g^{Hᵢ(α)}
     *   - ω̇ᵢ = g^{Fᵢ(α)}
     *   - Σᵢ Fᵢ(x)Hᵢ(x) = 1 (Bézout identity)
     *
     * This checks that Σᵢ Fᵢ(α)Hᵢ(α) = 1, which holds iff gcd(F₁,...,Fₘ) = 1
     *
     * LHS = ∏ᵢ e(ω̈ᵢ, ω̇ᵢ) = ∏ᵢ e(g^{Hᵢ(α)}, g^{Fᵢ(α)})
     *     = ∏ᵢ e(g, g)^{Hᵢ(α)·Fᵢ(α)}
     *     = e(g, g)^{Σᵢ Hᵢ(α)·Fᵢ(α)}
     *
     * RHS = e(g, g) = e(g, g)^1
     *
     * Cost: m pairings (one per e(ω̈ᵢ, ω̇ᵢ)) + 1 pairing (RHS) = m+1 pairings
     */

    core::GroupElement g = params.pairing_params->getG1Generator();

    // Compute product ∏ᵢ e(ω̈ᵢ, ω̇ᵢ)
    // Start with first pairing
    core::GroupElement product = core::GroupElement::pairing(
        proof.omega_ddot[0],
        proof.omega_dot[0]
    );

    // Multiply remaining pairings
    for (size_t i = 1; i < proof.m; ++i) {
        core::GroupElement pairing_i = core::GroupElement::pairing(
            proof.omega_ddot[i],
            proof.omega_dot[i]
        );
        product = product * pairing_i;
    }

    // RHS: e(g, g)
    core::GroupElement rhs = core::GroupElement::pairing(g, g);

    // Verify equality
    if (!(product == rhs)) {
        std::cerr << "Condition #2 failed: Bézout identity does not hold" << std::endl;
        return false;
    }

    return true;
}

} // namespace ptt
} // namespace ads_vso
