#ifndef PTT_ACC_INTERSECTION_H
#define PTT_ACC_INTERSECTION_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include "ptt/ptt_types.h"
#include <vector>

namespace ads_vso {
namespace ptt {

/**
 * PTT Intersection ACC (Accumulator-based) Protocol
 *
 * Based on Papamanthou-Tamassia-Triandopoulos (PTT) paper Section 4
 *
 * Verifies intersection correctness using two conditions:
 *
 * Condition #1: ∀i ∈ [1..m]: Sᵢ(x) = G(x) · Fᵢ(x)
 *   - G(x) = ∏_{y∈I}(x-y) is the intersection polynomial
 *   - Fᵢ(x) = ∏_{s∈Sᵢ\I}(x-s) is the set difference polynomial
 *   - Verify: e(aᵢ, g) = e(∏_{k=0}^t (g^{α^k})^{bₖ}, ω̇ᵢ)
 *     where G(x) = Σₖ bₖx^k and ω̇ᵢ = g^{Fᵢ(α)}
 *   - Cost: 2m pairings (2 per set)
 *
 * Condition #2: ∩(Sᵢ\I) = ∅ (coprimality via Bézout)
 *   - Find Hᵢ(x) such that Σᵢ Fᵢ(x)Hᵢ(x) = 1
 *   - Verify: ∏ᵢ e(ω̈ᵢ, ω̇ᵢ) = e(g, g)
 *     where ω̈ᵢ = g^{Hᵢ(α)}
 *   - Cost: m+1 pairings (m product terms + 1 RHS)
 *
 * Total Cost: 2m + (m+1) = 3m+1 pairings
 *
 * This is the PTT baseline that VSO will improve to 2 pairings using
 * optimized Bézout verification.
 */

struct PTT_ACC_IntersectionProof {
    // ω̇ᵢ = g^{Fᵢ(α)} where Fᵢ(x) = ∏_{s∈Sᵢ\I}(x-s)
    std::vector<core::GroupElement> omega_dot;

    // ω̈ᵢ = g^{Hᵢ(α)} where Σᵢ Fᵢ(x)Hᵢ(x) = 1
    std::vector<core::GroupElement> omega_ddot;

    // Accumulator values: aᵢ = g^{Sᵢ(α)}
    std::vector<core::GroupElement> acc_values;

    // Intersection I = {y₁,...,yₜ}
    std::vector<mpz_class> intersection;

    // Number of sets
    size_t m;

    /** Canonical payload bytes for the 2m carried proof G1 elements. */
    size_t proofBytes(size_t zr_bytes) const {
        (void)zr_bytes;
        size_t total = 0;
        for (const auto& element : omega_dot) {
            total += element.sizeInBytes();
        }
        for (const auto& element : omega_ddot) {
            total += element.sizeInBytes();
        }
        return total;
    }

    /** Canonical answer bytes: a[1..m] once, then fixed-width y values. */
    size_t answerBytes(size_t zr_bytes) const {
        size_t total = 0;
        for (const auto& element : acc_values) {
            total += element.sizeInBytes();
        }
        total += intersection.size() * zr_bytes;
        return total;
    }

    /** Expected online pairing terms (formula only; not a measured counter). */
    size_t pairingCount() const {
        return 3 * m + 1;
    }
};

class PTT_ACC_Intersection {
public:
    /**
     * Prove intersection correctness using accumulator-based protocol
     *
     * @param params Public parameters (pairing, accumulator)
     * @param sets Input sets S₁,...,Sₘ
     * @param intersection Claimed intersection I
     * @return Proof with quotient polynomial commitments
     */
    static PTT_ACC_IntersectionProof prove(
        const PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& intersection
    );

    /** Reuse AIC-authenticated leaf accumulators during full proving. */
    static PTT_ACC_IntersectionProof prove(
        const PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& intersection,
        const std::vector<core::GroupElement>& acc_values
    );

    /**
     * Verify intersection proof using 3m+1 pairings
     *
     * @param params Public parameters
     * @param proof Proof from prover
     * @return true if verification succeeds, false otherwise
     */
    static bool verify(
        const PublicParams& params,
        const PTT_ACC_IntersectionProof& proof
    );

private:
    /**
     * Verify Condition #1: ∀i ∈ [1..m]: Sᵢ(x) = G(x) · Fᵢ(x)
     * Check: e(aᵢ, g) = e(∏_{k=0}^t (g^{α^k})^{bₖ}, ω̇ᵢ)
     * Cost: 2m pairings (2 per set)
     */
    static bool verifyCondition1(
        const PublicParams& params,
        const PTT_ACC_IntersectionProof& proof
    );

    /**
     * Verify Condition #2: ∩(Sᵢ\I) = ∅ (coprimality)
     * Check: ∏ᵢ e(ω̈ᵢ, ω̇ᵢ) = e(g, g)
     * Cost: m+1 pairings
     */
    static bool verifyCondition2(
        const PublicParams& params,
        const PTT_ACC_IntersectionProof& proof
    );
};

} // namespace ptt
} // namespace ads_vso

#endif // PTT_ACC_INTERSECTION_H
