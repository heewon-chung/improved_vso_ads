#ifndef ADS_VSO_ACCUMULATOR_H
#define ADS_VSO_ACCUMULATOR_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include <vector>
#include <memory>

namespace ads_vso {
namespace core {

/**
 * @class PolyAccumulator
 * @brief Polynomial commitment scheme using q-SBDH assumption
 *
 * The accumulator implements a polynomial commitment scheme where:
 * - Setup generates {g, g^α, g^{α²}, ..., g^{α^d}} for secret α
 * - Commitment: P(x) → g^{P(α)} (without knowing α)
 * - Verification: Use pairing equations e(A,B) ?= e(C,D)
 *
 * SECURITY: Based on q-Strong Bilinear Diffie-Hellman assumption
 * The secret α must NEVER be revealed after setup.
 *
 * CRITICAL for VSO protocols:
 * - Set S → Polynomial S(x) = ∏(x - sᵢ)
 * - Accumulator aₛ = g^{S(α)}
 * - All VSO proofs use pairing checks on accumulators
 */
class PolyAccumulator {
private:
    PairingParams* params;  // Non-owning pointer to pairing parameters
    std::vector<GroupElement> g_alpha_powers;  // {g, g^α, g^{α²}, ...}
    size_t max_degree;
    bool is_setup;

public:
    /**
     * @brief Constructor
     * @param p Pairing parameters (must outlive this accumulator)
     */
    explicit PolyAccumulator(PairingParams* p);

    /**
     * @brief Destructor
     */
    ~PolyAccumulator() = default;

    // Non-copyable (due to large g_alpha_powers vector)
    PolyAccumulator(const PolyAccumulator&) = delete;
    PolyAccumulator& operator=(const PolyAccumulator&) = delete;

    // Move semantics
    PolyAccumulator(PolyAccumulator&& other) noexcept;
    PolyAccumulator& operator=(PolyAccumulator&& other) noexcept;

    // ========== Setup Phase ==========

    /**
     * @brief Setup: Generate {g^{α^i}} for i ∈ [0..max_deg]
     *
     * This is the trusted setup phase. After setup:
     * - α MUST be securely deleted
     * - g_alpha_powers is public
     * - Anyone can compute commitments without knowing α
     *
     * SECURITY: In production, use MPC for distributed setup
     * to avoid single point of failure.
     *
     * @param max_deg Maximum polynomial degree supported
     * @param alpha Secret value (MUST be destroyed after setup!)
     */
    void setup(size_t max_deg, const mpz_class& alpha);

    /**
     * @brief Check if accumulator is set up
     */
    bool isSetup() const { return is_setup; }

    /**
     * @brief Get maximum supported degree
     */
    size_t getMaxDegree() const { return max_degree; }

    /**
     * @brief Get public parameters (for prover)
     * Returns {g, g^α, g^{α²}, ...}
     */
    const std::vector<GroupElement>& getPublicParams() const {
        return g_alpha_powers;
    }

    /**
     * @brief Get pairing parameters
     */
    PairingParams* getParams() const {
        return params;
    }

    // ========== Commitment (Accumulation) ==========

    /**
     * @brief Accumulate polynomial: P(x) → g^{P(α)}
     *
     * Computes the polynomial commitment without knowing α.
     * Uses Horner's method for efficiency.
     *
     * REQUIRES: poly.degree() <= max_degree
     * COMPLEXITY: O(d) group exponentiations
     *
     * @param poly Polynomial to accumulate
     * @return g^{P(α)} in G1
     */
    GroupElement accumulate(const Polynomial& poly) const;

    /**
     * @brief Accumulate set: S → g^{S(α)}
     *
     * Convenience method: converts set to polynomial, then accumulates.
     * S(x) = ∏_{s∈S}(x - s)
     *
     * @param set Set of elements
     * @param modulus Field modulus for polynomial
     * @return g^{S(α)} where S(x) = ∏(x - s)
     */
    GroupElement accumulateSet(const std::vector<mpz_class>& set,
                              const mpz_class& modulus) const;

    /**
     * @brief Public accumulation (anyone can compute)
     *
     * Static method: compute g^{P(α)} using public parameters.
     * Used by prover who doesn't have PolyAccumulator instance.
     *
     * ALGORITHM:
     * g^{P(α)} = ∏ᵢ (g^{α^i})^{cᵢ} where P(x) = Σᵢ cᵢx^i
     *
     * @param poly Polynomial to accumulate
     * @param g_alpha_powers Public parameters {g^{α^i}}
     * @param group_order Group order (for coefficient reduction)
     * @param params Pairing parameters
     * @return g^{P(α)}
     */
    static GroupElement accumulatePublic(
        const Polynomial& poly,
        const std::vector<GroupElement>& g_alpha_powers,
        const mpz_class& group_order,
        PairingParams* params
    );

    // ========== Verification ==========

    /**
     * @brief Verify pairing equation: e(A, B) ?= e(C, D)
     *
     * This is the fundamental verification primitive for VSO protocols.
     *
     * EXAMPLES:
     * - Merkle tree: e(aᵢ, g) ?= e(g^{Hᵢ(α)}, δᵢ)
     * - Intersection R1: e(g^{G(α)}, ∏ṡᵢ) ?= e(∏aᵢ, g)
     * - Union Step ③: e(g^{A(α)}, g) ?= e(g^{Y(α)}, g^{B(α)})
     *
     * @return true if e(A, B) = e(C, D)
     */
    bool verifyPairing(const GroupElement& A, const GroupElement& B,
                      const GroupElement& C, const GroupElement& D) const;

    // ========== Multi-Exponentiation ==========

    /**
     * @brief Multi-exponentiation: ∏ᵢ bases[i]^{exps[i]}
     *
     * More efficient than computing each term separately.
     * Uses naive algorithm (can be optimized with Pippenger later).
     *
     * CRITICAL for accumulator operations with many terms:
     * - Computing g^{P(α)} from coefficients
     * - Batched verification in VSO Union Step ②
     *
     * COMPLEXITY: O(n·m) where n = |bases|, m = avg exponent bit length
     *
     * @param bases Vector of base elements
     * @param exps Vector of exponents
     * @param group_order Group order (for exponent reduction)
     * @return ∏ᵢ bases[i]^{exps[i]}
     */
    static GroupElement multiExp(const std::vector<GroupElement>& bases,
                                const std::vector<mpz_class>& exps,
                                const mpz_class& group_order);

    // ========== Utilities ==========

    /**
     * @brief Export public parameters as hex strings (for debugging)
     */
    std::vector<std::string> exportPublicParams() const;
};

} // namespace core
} // namespace ads_vso

#endif // ADS_VSO_ACCUMULATOR_H
