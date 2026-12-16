#ifndef PTT_ACC_UNION_H
#define PTT_ACC_UNION_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include "ptt/ptt_types.h"
#include <vector>

namespace ads_vso {
namespace ptt {

/**
 * PTT Union ACC (Accumulator-based) Protocol
 *
 * Based on Papamanthou-Tamassia-Triandopoulos (PTT) principles
 *
 * Verifies union correctness using two conditions:
 *
 * Condition #1': ∀yᵢ ∈ U: ∃j such that yᵢ ∈ Sⱼ
 *   - Each element in union comes from at least one set
 *   - For each yᵢ, provide witness jᵢ and quotient Qᵢ = Sⱼᵢ / (x - yᵢ)
 *   - Verify: e(aⱼᵢ, g) = e(g^{α-yᵢ}, ωᵢ) where ωᵢ = g^{Qᵢ(α)}
 *   - Cost: N + m pairings (m cached LHS for distinct sets + N RHS)
 *
 * Condition #2': ∀i: Sᵢ ⊆ U (all sets subset of union)
 *   - Similar to intersection Condition #1, but verifying Sᵢ ⊆ U
 *   - Define Rᵢ(x) = U(x) / Sᵢ(x) (quotient polynomial)
 *   - Use Bézout-style verification for completeness
 *   - Part 1: m+1 pairings (1 cached LHS + m RHS)
 *   - Part 2: m+1 pairings (Bézout identity)
 *   - Cost: 2m+2 pairings
 *
 * Total Cost: N + 3m + 2 pairings
 *
 * This PTT baseline uses N+3m+2 online pairings; the current Y-direct
 * VSO union verifier uses 2m+1 online pairings.
 */

struct PTT_ACC_UnionProof {
    // Condition #1': Membership witnesses for each union element
    // For each yᵢ ∈ U: which set contains it and quotient witness
    std::vector<size_t> element_set_indices;  // jᵢ for each yᵢ
    std::vector<core::GroupElement> membership_witnesses;  // g^{Qᵢ(α)}

    // Condition #2': Inclusion witnesses Sᵢ ⊆ U
    // ω̇ᵢ = g^{Rᵢ(α)} where U = Sᵢ · Rᵢ
    std::vector<core::GroupElement> omega_dot;

    // ω̈ᵢ = g^{Hᵢ(α)} for Bézout coefficients (coprimality check)
    std::vector<core::GroupElement> omega_ddot;

    // Accumulator values: aᵢ = g^{Sᵢ(α)}
    std::vector<core::GroupElement> acc_values;

    // Union set U = {y₁,...,yₙ}
    std::vector<mpz_class> union_set;

    // Number of sets
    size_t m;

    // g^{gcd(R₁,...,Rₘ)(α)} — Bézout GCD accumulator for Condition #2' verification
    core::GroupElement gcd_acc;

    /**
     * Canonical payload bytes for proof witnesses, gcd_acc, and U64 indices.
     * Membership indices are always eight unsigned big-endian bytes each.
     */
    size_t proofBytes(size_t zr_bytes) const {
        (void)zr_bytes;
        size_t total = 8 * union_set.size();
        for (const auto& element : membership_witnesses) {
            total += element.sizeInBytes();
        }
        for (const auto& element : omega_dot) {
            total += element.sizeInBytes();
        }
        for (const auto& element : omega_ddot) {
            total += element.sizeInBytes();
        }
        total += gcd_acc.sizeInBytes();
        return total;
    }

    /** Canonical answer bytes: a[1..m] once, then fixed-width union values. */
    size_t answerBytes(size_t zr_bytes) const {
        size_t total = 0;
        for (const auto& element : acc_values) {
            total += element.sizeInBytes();
        }
        total += union_set.size() * zr_bytes;
        return total;
    }

    /** Expected online pairing terms (formula only; not a measured counter). */
    size_t pairingCount() const {
        return union_set.size() + 3 * m + 2;
    }
};

class PTT_ACC_Union {
public:
    /**
     * Prove union correctness using accumulator-based protocol
     *
     * @param params Public parameters (pairing, accumulator)
     * @param sets Input sets S₁,...,Sₘ
     * @param union_set Claimed union U
     * @return Proof with membership and inclusion witnesses
     */
    static PTT_ACC_UnionProof prove(
        const PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& union_set
    );

    /** Reuse AIC-authenticated leaf accumulators during full proving. */
    static PTT_ACC_UnionProof prove(
        const PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& union_set,
        const std::vector<core::GroupElement>& acc_values
    );

    /**
     * Verify union proof using N+3m+2 pairings
     *
     * @param params Public parameters
     * @param proof Proof from prover
     * @return true if verification succeeds, false otherwise
     */
    static bool verify(
        const PublicParams& params,
        const PTT_ACC_UnionProof& proof
    );

private:
    /**
     * Verify Condition #1': ∀yᵢ ∈ U: ∃j such that yᵢ ∈ Sⱼ
     * Check: e(aⱼᵢ, g) = e(g^{α-yᵢ}, ωᵢ)
     * Cost: N + m pairings (m cached LHS + N RHS)
     */
    static bool verifyCondition1Prime(
        const PublicParams& params,
        const PTT_ACC_UnionProof& proof
    );

    /**
     * Verify Condition #2': ∀i: Sᵢ ⊆ U
     * Check: Similar to intersection verification
     * Cost: 2m+2 pairings (m+1 inclusion + m+1 Bézout)
     */
    static bool verifyCondition2Prime(
        const PublicParams& params,
        const PTT_ACC_UnionProof& proof
    );
};

} // namespace ptt
} // namespace ads_vso

#endif // PTT_ACC_UNION_H
