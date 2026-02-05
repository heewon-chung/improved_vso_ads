#ifndef VSO_ACC_UNION_H
#define VSO_ACC_UNION_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include "ptt/ptt_types.h"
#include <vector>
#include <gmpxx.h>

namespace ads_vso {
namespace vso {

/**
 * VSO ACC Union: Redesigned union verification with 2m+3 pairings
 *
 * PROTOCOL OVERVIEW:
 * Given m sets S₁,...,Sₘ with union U, verify correctness using:
 * - A(x) = ∏ᵢ Sᵢ(x) (product polynomial)
 * - Ŝᵢ(x) = ∏_{j≠i} Sⱼ(x) (complement polynomials)
 * - B(x) = gcd(Ŝ₁,...,Ŝₘ) (GCD of complements)
 * - Y(x) = ∏_{y∈U}(x-y) (union polynomial)
 * - T̂ᵢ(x): Bézout coefficients s.t. Σᵢ T̂ᵢ(x)Ŝᵢ(x) = B(x)
 *
 * THREE-STEP VERIFICATION:
 * Step ①: Verify ∀i: A(x) = Ŝᵢ(x)·Sᵢ(x) (m+1 pairings, cached LHS)
 * Step ②: Verify B(x) = Σᵢ T̂ᵢ(x)Ŝᵢ(x) (m+1 pairings)
 * Step ③: Verify A(x) = Y(x)·B(x) (1 pairing, reuses cached LHS from ①)
 *
 * TOTAL: 2m+3 pairings (vs PTT's N+3m+2)
 */
struct VSO_ACC_UnionProof {
    // Polynomial witnesses
    std::vector<core::GroupElement> S_hat_witnesses;  // g^{Ŝᵢ(α)} for each i
    std::vector<core::GroupElement> T_hat_witnesses;  // g^{T̂ᵢ(α)} for each i

    // Accumulators
    core::GroupElement A_acc;                         // g^{A(α)} = product
    core::GroupElement B_acc;                         // g^{B(α)} = gcd(Ŝᵢ)
    core::GroupElement Y_acc;                         // g^{Y(α)} = union

    // Original set accumulators (needed for Step ①)
    std::vector<core::GroupElement> S_acc;            // g^{Sᵢ(α)} for each i

    // The claimed union
    std::vector<mpz_class> union_set;

    size_t m;  // Number of sets

    /**
     * Pairing count: 2m+3 (Optimized verification)
     * - Step ①: m+1 pairings (1 cached LHS + m RHS comparisons)
     * - Step ②: m+1 pairings (Bézout identity: 1 LHS + m via productPairing)
     * - Step ③: 1 pairing (reuses cached LHS from Step ①, only 1 new RHS)
     *
     * OPTIMIZATIONS:
     * - Caching e(g^{A(α)}, g) reduces Step ① from 2m to m+1
     * - Step ③ reuses the cached LHS from Step ①, saving 1 pairing
     *
     * Performance vs PTT:
     * - PTT: N+3m+2 pairings
     * - VSO: 2m+3 pairings
     * - Wins when: N > m (typical case)
     */
    size_t pairingCount() const {
        return 2 * m + 3;  // Optimized: Step ③ reuses cached LHS from Step ①
    }

    /**
     * Get total witness count (group elements)
     */
    size_t totalWitnesses() const {
        return S_hat_witnesses.size() + T_hat_witnesses.size() + S_acc.size() + 3;
    }
};

class VSO_ACC_Union {
public:
    /**
     * Generate VSO ACC Union proof
     *
     * @param params Public parameters (accumulator, modulus)
     * @param sets Input sets S₁,...,Sₘ
     * @param union_set The claimed union U
     * @return Proof containing all witnesses and accumulators
     */
    static VSO_ACC_UnionProof prove(
        const ptt::PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& union_set
    );

    /**
     * Verify VSO ACC Union proof using 3-step verification
     *
     * Step ①: Batched product verification (m+1 pairings, cached LHS)
     * Step ②: Bézout identity verification (m+1 pairings)
     * Step ③: Product-GCD relation (1 pairing, reuses cached LHS)
     *
     * @param params Public parameters
     * @param proof The proof to verify
     * @return true if all three verification steps pass
     */
    static bool verify(
        const ptt::PublicParams& params,
        const VSO_ACC_UnionProof& proof
    );

private:
    static core::Polynomial computeComplement(
        const std::vector<core::Polynomial>& S_polys,
        size_t i,
        const mpz_class& modulus
    );

    static std::vector<core::Polynomial> computeAllComplements(
        const std::vector<core::Polynomial>& S_polys,
        const mpz_class& modulus
    );
};

} // namespace vso
} // namespace ads_vso

#endif // VSO_ACC_UNION_H
