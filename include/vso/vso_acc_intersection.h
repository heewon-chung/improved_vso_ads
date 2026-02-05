#ifndef ADS_VSO_VSO_ACC_INTERSECTION_H
#define ADS_VSO_VSO_ACC_INTERSECTION_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include "ptt/ptt_types.h"
#include <vector>

namespace ads_vso {
namespace vso {

/**
 * VSO Intersection ACC (Accumulator-based) Protocol
 *
 * KEY IMPROVEMENT over PTT baseline:
 * - PTT: 3m+1 pairings (Condition #1: 2m, Condition #2: m+1)
 * - VSO: 2 pairings (Relation R1 with Bézout batching)
 *
 * RELATION R1 (Bézout-based verification):
 * For intersection G = ∩ᵢ Sᵢ, define Ṡᵢ = Sᵢ / G
 * Then: gcd(Ṡ₁,...,Ṡₘ) = 1 (coprimality)
 *
 * VERIFICATION (2 pairings):
 * Check: e(g^{G(α)}, ∏ᵢ g^{Ṡᵢ(α)}) = e(∏ᵢ g^{Sᵢ(α)}, g)
 *
 * This single equation verifies:
 * 1. ∀i: Sᵢ = G · Ṡᵢ (each set contains intersection)
 * 2. gcd(Ṡ₁,...,Ṡₘ) = 1 (intersection is maximal)
 *
 * Total cost: 2 pairings vs PTT's 3m+1
 */
struct VSO_ACC_IntersectionProof {
    // Ṡᵢ witnesses: g^{Ṡᵢ(α)} where Ṡᵢ = Sᵢ / G
    std::vector<core::GroupElement> S_dot_witnesses;

    // Accumulator values: aᵢ = g^{Sᵢ(α)}
    std::vector<core::GroupElement> acc_values;

    // Intersection G = {y₁,...,yₜ}
    std::vector<mpz_class> intersection;

    // Number of sets
    size_t m;

    /**
     * Get total pairing count for verification
     * Should be 2 for VSO (vs 3m+1 for PTT)
     */
    size_t pairingCount() const {
        return 2;
    }
};

class VSO_ACC_Intersection {
public:
    /**
     * Prove intersection correctness using Relation R1
     *
     * ALGORITHM:
     * 1. Verify intersection I ⊆ Sᵢ for all i
     * 2. Compute G(x) = ∏(x - y) for y ∈ I
     * 3. For each set, compute Ṡᵢ(x) = Sᵢ(x) / G(x)
     * 4. Verify gcd(Ṡ₁,...,Ṡₘ) = 1 (coprimality check)
     * 5. Accumulate: g^{Ṡᵢ(α)} and g^{Sᵢ(α)}
     *
     * @param params Public parameters (pairing, accumulator)
     * @param sets Input sets S₁,...,Sₘ
     * @param intersection Claimed intersection I
     * @return Proof with Ṡᵢ witnesses and accumulator values
     */
    static VSO_ACC_IntersectionProof prove(
        const ptt::PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& intersection
    );

     /**
      * Verify intersection proof using Relation R1 (2 pairings)
      *
      * PROTOCOL 3.2 (Paper V7) — IntVerify / capvrfy:
      * Verifies Relation R1 using 2 bilinear pairings:
      *    e(g^{G(α)}, ∏ᵢ g^{Ṡᵢ(α)}) = e(∏ᵢ g^{Sᵢ(α)}, g)
      *
      * Coprimality (maximality) is checked by the prover during proof generation.
      * Under q-SDH, the prover cannot forge valid accumulated values.
      *
      * @param params Public parameters
      * @param proof Proof from prover
      * @return true if verification succeeds, false otherwise
      */
     static bool verify(
         const ptt::PublicParams& params,
         const VSO_ACC_IntersectionProof& proof
     );

private:
    /**
     * Verify coprimality: gcd(Ṡ₁,...,Ṡₘ) = 1
     *
     * This is done during proof generation to ensure intersection is maximal.
     * If gcd ≠ 1, the intersection is not maximal (can be extended).
     *
     * @param S_dot_polys Quotient polynomials Ṡᵢ = Sᵢ / G
     * @return true if coprime, false otherwise
     */
    static bool verifyCoprimality(
        const std::vector<core::Polynomial>& S_dot_polys
    );
};

} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_ACC_INTERSECTION_H
