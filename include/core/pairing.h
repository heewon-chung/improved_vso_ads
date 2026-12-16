#ifndef ADS_VSO_PAIRING_H
#define ADS_VSO_PAIRING_H

#include <gmpxx.h>
#include <pbc/pbc.h>
#include <memory>
#include <cstddef>
#include <string>
#include <vector>
#include <iostream>

namespace ads_vso {
namespace core {

// Forward declarations
class PairingParams;
class GroupElement;

/**
 * Counts actual pairing-library dispatches in the current thread.
 * `pairing_terms` is the mathematical number of pairing terms; a multi-term
 * product pairing has one product dispatch but contributes all of its terms.
 */
struct PairingCounters {
    size_t pairing_terms = 0;
    size_t pairing_apply_calls = 0;
    size_t product_pairing_calls = 0;
};

void resetPairingCounters();
PairingCounters getPairingCounters();

/**
 * @class PairingParams
 * @brief RAII wrapper for PBC pairing parameters
 *
 * Manages the lifecycle of pairing_t and generators.
 * Non-copyable to prevent double-free issues.
 *
 * Typical usage:
 *   PairingParams params(160, 512);  // Type A curve, rbits=160, qbits=512
 *   GroupElement g1 = params.getG1Generator();
 *   GroupElement g2 = params.getG2Generator();
 */
class PairingParams {
private:
    pairing_t pairing;
    element_t g1_gen;  // Generator for G1
    element_t g2_gen;  // Generator for G2 (same as G1 in Type A)
    bool initialized;
    // Canonical PBC text emitted from the parsed/generate pbc_param_t.
    // This is captured while that short-lived object is still available.
    std::string parameter_encoding;

public:
    /**
     * @brief Initialize pairing with Type A curve
     *
     * Type A pairings are symmetric (G1 = G2). The security level is set by
     * qbits (base field) together with the embedding degree k = 2: the
     * discrete log in G_T lives in F_{q^2}, so qbits = 512 gives ~80-bit
     * security. rbits only fixes the order of G1; raising it above the
     * ~160 bits needed to resist Pollard rho on G1 buys no extra security,
     * it only widens every Z_r scalar (and hence the serialized proof).
     *
     * IMPORTANT: These are RESEARCH parameters, NOT production-ready!
     * - qbits =  512: ~80-bit security (fast, used by the benchmarks)
     * - qbits = 1024: ~128-bit security (slower)
     *
     * @param rbits Bit length of group order (default: 160, the PBC Type A
     *              standard; zrBytes(r) = 20)
     * @param qbits Bit length of base field (default: 512)
     */
    explicit PairingParams(int rbits = 160, int qbits = 512);

    /**
     * @brief Initialize from PBC parameter string
     * Allows loading pre-generated parameters
     *
     * @param param_str PBC parameter string (from pbc_param_init_set_str)
     */
    explicit PairingParams(const std::string& param_str);

    /**
     * @brief Destructor - cleanup PBC elements
     */
    ~PairingParams();

    // Non-copyable (pairing_t cannot be safely copied)
    PairingParams(const PairingParams&) = delete;
    PairingParams& operator=(const PairingParams&) = delete;

    // Move semantics
    PairingParams(PairingParams&& other) noexcept;
    PairingParams& operator=(PairingParams&& other) noexcept;

    // ========== Accessors ==========

    /**
     * @brief Get raw PBC pairing object (for internal use)
     */
    pairing_t& getPairing() { return pairing; }
    const pairing_t& getPairing() const { return pairing; }

    /**
     * @brief Get G1 generator
     */
    GroupElement getG1Generator() const;

    /**
     * @brief Get G2 generator (same as G1 for Type A)
     */
    GroupElement getG2Generator() const;

    /**
     * @brief Get group order (number of elements in G1/G2)
     */
    mpz_class getGroupOrder() const;

    /**
     * @brief Legacy scalar-order alias; returns the same Z_r order as
     * getGroupOrder(), not the Type-A base-field characteristic.
     */
    mpz_class getFieldOrder() const;

    /**
     * @brief Get size of a group element in bytes
     * Used for proof size calculations
     */
    size_t getG1ElementSize() const;
    size_t getG2ElementSize() const;
    size_t getGTElementSize() const;

    /**
     * @brief Check if pairing is initialized
     */
    bool isInitialized() const { return initialized; }

    /**
     * @brief Export pairing parameters as string
     * Useful for saving/loading configurations
     */
    std::string exportParams() const;
};

/**
 * @class GroupElement
 * @brief RAII wrapper for PBC group elements
 *
 * Represents an element in one of the pairing groups:
 * - G1: Source group 1
 * - G2: Source group 2 (same as G1 for Type A)
 * - GT: Target group (result of pairing)
 *
 * Automatic memory management prevents element_clear() bugs.
 *
 * CRITICAL: All elements must be initialized before use.
 * Operations check for valid pairing parameters.
 */
class GroupElement {
public:
    enum class GroupType {
        G1,
        G2,
        GT
    };

private:
    element_t elem;
    PairingParams* params;  // Non-owning pointer
    bool elem_initialized;
    GroupType group_type;

    // Private constructor for internal use
    GroupElement(PairingParams* p, GroupType type, bool skip_init);

public:
    /**
     * @brief Create an uninitialized element placeholder
     *
     * The placeholder is safe to destroy and can be replaced by a later
     * initialized value. Operations still require isInitialized() first.
     */
    GroupElement();

    /**
     * @brief Constructor: creates identity element in G1
     * @param p Pairing parameters (must outlive this element)
     */
    explicit GroupElement(PairingParams* p);

    /**
     * @brief Copy constructor: deep copy of element
     */
    GroupElement(const GroupElement& other);

    /**
     * @brief Copy assignment
     */
    GroupElement& operator=(const GroupElement& other);

    /**
     * @brief Move constructor
     */
    GroupElement(GroupElement&& other) noexcept;

    /**
     * @brief Move assignment
     */
    GroupElement& operator=(GroupElement&& other) noexcept;

    /**
     * @brief Destructor: automatic cleanup
     */
    ~GroupElement();

    // ========== Factory Methods ==========

    /**
     * @brief Create identity element (1 in multiplicative notation)
     */
    static GroupElement identity(PairingParams* params);

    /**
     * @brief Create random element in G1
     */
    static GroupElement randomG1(PairingParams* params);

    /**
     * @brief Create random element in G2
     */
    static GroupElement randomG2(PairingParams* params);

    /**
     * @brief Create element from generator raised to exponent
     * Computes g^exp in G1
     *
     * @param params Pairing parameters
     * @param exp Exponent (integer)
     * @return g^exp where g is G1 generator
     */
    static GroupElement fromExponent(PairingParams* params, const mpz_class& exp);

    // ========== Group Operations ==========

    /**
     * @brief Group multiplication: this * rhs
     * In multiplicative notation: g1 * g2
     * In PBC: element_mul(result, this, rhs)
     */
    GroupElement operator*(const GroupElement& rhs) const;

    /**
     * @brief In-place multiplication
     */
    GroupElement& operator*=(const GroupElement& rhs);

    /**
     * @brief Group division: this / rhs = this * rhs^(-1)
     */
    GroupElement operator/(const GroupElement& rhs) const;

    /**
     * @brief Exponentiation: this^exp
     * Uses square-and-multiply algorithm
     *
     * @param exp Exponent (can be negative)
     * @return this^exp
     */
    GroupElement pow(const mpz_class& exp) const;

    /**
     * @brief Multiplicative inverse: this^(-1)
     */
    GroupElement inverse() const;

    /**
     * @brief Equality comparison
     */
    bool operator==(const GroupElement& rhs) const;

    /**
     * @brief Inequality comparison
     */
    bool operator!=(const GroupElement& rhs) const;

    // ========== Pairing Operations ==========

    /**
     * @brief Compute bilinear pairing: e(g1, g2)
     *
     * Properties:
     * - Bilinearity: e(g1^a, g2^b) = e(g1, g2)^(ab)
     * - Non-degeneracy: e(g, g) ≠ 1 for generator g
     *
     * CRITICAL for all VSO verification protocols.
     *
     * @param g1 Element from G1
     * @param g2 Element from G2
     * @return Element in GT (target group)
     */
    static GroupElement pairing(const GroupElement& g1, const GroupElement& g2);

    /**
     * @brief Check pairing equation: e(A, B) == e(C, D)
     *
     * This is the fundamental verification check in VSO protocols.
     * More efficient than computing both pairings separately.
     *
     * @return true if e(A, B) = e(C, D)
     */
    static bool checkPairingEquality(const GroupElement& A, const GroupElement& B,
                                     const GroupElement& C, const GroupElement& D);

    /**
     * @brief Batched product of pairings: ∏ᵢ e(g1s[i], g2s[i])
     *
     * Uses PBC's element_prod_pairing for potential speedup over
     * computing each pairing individually and multiplying in GT.
     *
     * @param g1s Vector of G1 elements
     * @param g2s Vector of G2 elements
     * @return ∏ᵢ e(g1s[i], g2s[i]) in GT
     */
    static GroupElement productPairing(const std::vector<GroupElement>& g1s,
                                       const std::vector<GroupElement>& g2s);

    // ========== Multi-Exponentiation ==========

    /**
     * @brief Multi-exponentiation: ∏ᵢ bases[i]^exps[i]
     *
     * More efficient than computing each term separately.
     * Uses Pippenger's algorithm when available.
     *
     * CRITICAL for accumulator operations with many terms.
     *
     * @param bases Vector of base elements
     * @param exps Vector of exponents
     * @param params Pairing parameters
     * @return Product ∏ᵢ bases[i]^exps[i]
     */
    static GroupElement multiExp(const std::vector<GroupElement>& bases,
                                 const std::vector<mpz_class>& exps,
                                 PairingParams* params);

    // ========== Utility Methods ==========

    /**
     * @brief Check if element is identity (1)
     */
    bool isIdentity() const;

    /**
     * @brief Get size of element in bytes (for proof size calculation)
     */
    size_t sizeInBytes() const;

    /**
     * @brief Serialize element to bytes
     * @param[out] buffer Output buffer (must be at least sizeInBytes())
     * @return Number of bytes written
     */
    size_t toBytes(unsigned char* buffer) const;

    /**
     * @brief Deserialize element from bytes
     * @param buffer Input buffer
     * @param len Buffer length
     * @return true if successful
     */
    bool fromBytes(const unsigned char* buffer, size_t len);

    /**
     * @brief Export element as hex string (for debugging)
     */
    std::string toHex() const;

    /**
     * @brief Get raw PBC element (for internal use)
     */
    element_t& getElement() { return elem; }
    const element_t& getElement() const { return elem; }

    /**
     * @brief Get pairing parameters
     */
    PairingParams* getParams() { return params; }
    const PairingParams* getParams() const { return params; }

    /**
     * @brief Check if element is initialized
     */
    bool isInitialized() const { return elem_initialized; }

    // ========== Debugging ==========

    /**
     * @brief Print element to output stream
     */
    friend std::ostream& operator<<(std::ostream& os, const GroupElement& elem);
};

// ========== Hash Function for AIC ==========

/**
 * @brief Hash group element to field element: H: G → Zp*
 *
 * Used for AIC internal node construction per Section 4.1:
 *   δ(parent) = g^{∏(α + H(δ_child))}
 *
 * Implementation:
 * 1. Serialize GroupElement to canonical bytes
 * 2. Compute SHA-256 hash
 * 3. Interpret as mpz_class mod field_order
 * 4. Ensure non-zero (return 1 if hash gives 0)
 *
 * @param elem Group element to hash
 * @param field_order Modulus for the resulting field element
 * @return Non-zero field element in [1, field_order)
 */
mpz_class hashToField(const GroupElement& elem, const mpz_class& field_order);

} // namespace core
} // namespace ads_vso

#endif // ADS_VSO_PAIRING_H
