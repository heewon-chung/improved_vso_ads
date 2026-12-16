#ifndef ADS_VSO_VSO_ACC_INTERSECTION_H
#define ADS_VSO_VSO_ACC_INTERSECTION_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include "ptt/ptt_types.h"
#include <cstdint>
#include <vector>

namespace ads_vso {
namespace vso {

/**
 * VSO Intersection ACC (Accumulator-based) Protocol
 *
 * KEY IMPROVEMENT over PTT baseline:
 * - PTT: 3m+1 pairings (Condition #1: 2m, Condition #2: m+1)
 * - VSO: 2 pairings (Relation R1 with randomized batching)
 *
 * RELATION R1 (Bézout-based verification):
 * For intersection G = ∩ᵢ Sᵢ, define Ṡᵢ = Sᵢ / G
 * Then: gcd(Ṡ₁,...,Ṡₘ) = 1 (coprimality)
 *
 * RANDOMIZED VERIFICATION (Fiat–Shamir, 2 pairings):
 * The prover sends the plaintext coefficient vectors of Ṡᵢ. The verifier
 * derives weights ρ₁,...,ρₘ ∈ [1, r−1] from the complete public-key/query
 * transcript, sums the weighted coefficient vectors in Z_r as
 * W(X) = Σᵢ ρᵢṠᵢ(X), computes one public commitment g^{W(α)}, and checks
 *
 *    e(g^{G(α)}, g^{W(α)}) = e(∏ᵢ aᵢ^{ρᵢ}, g).
 *
 * A single Fiat–Shamir weight per polynomial binds every per-set relation
 * Sᵢ = G · Ṡᵢ simultaneously. The quotient-commitment work drops from
 * O(mℓ/log ℓ) to O(ℓ/log ℓ) group multiplications. Separately, expansion of
 * G retains O(t²) field work and its commitment adds O(t/log t) group
 * multiplications; the verifier also retains m group exponentiations for the
 * RHS multi-exponentiation, weighting and summation O(Σᵢ(ℓᵢ+1)) field work,
 * the GCD, and exactly 2 pairings. Coprimality (maximality) is re-checked on
 * the plaintext Ṡᵢ.
 *
 * Total cost: 2 pairings vs PTT's 3m+1
 */
struct VSO_ACC_IntersectionProof {
    // Plaintext coefficients of Ṡᵢ(x) = Sᵢ(x)/G(x), one vector per set.
    // S_dot_coeffs[i][k] is the coefficient of x^k, canonical in [0, r).
    std::vector<std::vector<mpz_class>> S_dot_coeffs;

    // Accumulator values aᵢ = g^{Sᵢ(α)} (answer part; authenticated by AIC)
    std::vector<core::GroupElement> acc_values;

    // Claimed intersection y = {y₁,...,yₜ} (answer part)
    std::vector<mpz_class> intersection;

    // Number of sets
    size_t m;

    /** Expected online pairing terms (formula only; not a measured counter). */
    size_t pairingCount() const {
        return 2;
    }

    /**
     * Total number of Z_r coefficients on the wire: Σᵢ |S_dot_coeffs[i]|
     */
    size_t coeffCount() const;

    /** Canonical payload bytes for all plaintext coefficient slots. */
    size_t proofBytes(size_t zr_bytes) const {
        return coeffCount() * zr_bytes;
    }

    /** Canonical answer bytes: a[1..m] once, then fixed-width intersection values. */
    size_t answerBytes(size_t zr_bytes) const {
        size_t total = 0;
        for (const auto& element : acc_values) {
            total += element.sizeInBytes();
        }
        total += intersection.size() * zr_bytes;
        return total;
    }
};

class VSO_ACC_Intersection {
public:
    /**
     * Per-step wall-clock breakdown of verify(); all in milliseconds.
     */
    struct VerifyTimings {
        double sanity_ms = 0;        // Step V1
        double gcd_ms = 0;           // Step V2
        double weights_ms = 0;                 // transcript + SHA256 reductions
        double weight_coefficients_ms = 0;     // m weighted coefficient vectors
        double fold_sum_ms = 0;                // W[k] = Σᵢ ρᵢ·ṡᵢ,k field summation
        double fold_multiexp_ms = 0;           // single commit(W) multi-exp
        double rhs_multiexp_ms = 0;             // ∏ aᵢ^{ρᵢ}
        double g_acc_ms = 0;                    // G expansion + commitment
        double pairing_ms = 0;                  // two pairings + compare
        double total_ms = 0;
    };

    /**
     * Prove intersection correctness using Relation R1
     *
     * ALGORITHM:
     * 1. Validate the full collection and claimed answer over Z_r.
     * 2. Compute the exact intersection and require the claim to match it.
     * 3. Expand each direct set difference Sᵢ \ y as Ṡᵢ.
     * 4. Accumulate each original Sᵢ once and emit Ṡᵢ coefficients.
     *
     * @param params Public parameters (pairing, accumulator)
     * @param sets Input sets S₁,...,Sₘ
     * @param intersection Claimed intersection I
     * @return Proof with Ṡᵢ coefficient vectors and accumulator values
     */
    static VSO_ACC_IntersectionProof prove(
        const ptt::PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& intersection
    );

    /**
     * Prove using AIC-authenticated original set accumulators during full
     * proving. The same implementation validates and normalizes the sets and
     * answer exactly once; it does not recommit Sᵢ.
     */
    static VSO_ACC_IntersectionProof prove(
        const ptt::PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& intersection,
        const std::vector<core::GroupElement>& acc_values
    );

    /**
     * Verify intersection proof using the randomized Relation R1 (2 pairings)
     *
     * Equivalent to verify(params, proof, nullptr): no timestamps are taken.
     *
     * @param params Public parameters
     * @param proof Proof from prover
     * @return true if verification succeeds, false otherwise
     */
    static bool verify(
        const ptt::PublicParams& params,
        const VSO_ACC_IntersectionProof& proof
    );

    /**
     * Verify intersection proof, optionally recording a per-step breakdown
     *
     * Paper IntVerify: V1 sanity checks, V2 coprimality, V3 Fiat–Shamir
     * weights, V4 m weighted coefficient vectors, V5 coefficient fold +
     * single commitment, V6 ∏ᵢ aᵢ^{ρᵢ}, and the two-pairing equality
     * e(g^{G(α)}, g^{W(α)}) = e(∏ᵢ aᵢ^{ρᵢ}, g). Verification calls
     * accumulate exactly once for W and once for G.
     *
     * @param params Public parameters
     * @param proof Proof from prover
     * @param timings If non-null, receives the per-step breakdown; when null
     *                the verifier takes no timestamps at all
     * @return true if verification succeeds, false otherwise
     */
    static bool verify(
        const ptt::PublicParams& params,
        const VSO_ACC_IntersectionProof& proof,
        VerifyTimings* timings
    );

    // ---- helpers exposed for tests / micro-benchmarks ----

    /**
     * Byte width of a canonical Z_r element: ceil(bits(r)/8)
     */
    static size_t zrBytes(const mpz_class& r);

    /**
     * Build the Fiat–Shamir transcript T over which the weights are derived
     *
     * Section 6's U64-framed v2 transcript, binding the cached complete
     * public key, trusted root, fixed IntersectionAll query, trusted m and
     * ordered indices, ordered answer accumulators/values, and every encoded
     * quotient coefficient slot.
     */
    static std::vector<unsigned char> buildTranscript(
        const ptt::PublicParams& params,
        const VSO_ACC_IntersectionProof& proof
    );

    /**
     * Derive the weights ρ₁,...,ρₘ ∈ [1, r−1] from the transcript
     */
    static std::vector<mpz_class> deriveWeights(
        const ptt::PublicParams& params,
        const VSO_ACC_IntersectionProof& proof
    );

private:
    /**
     * Verify coprimality: gcd(Ṡ₁,...,Ṡₘ) = 1
     *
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
