#ifndef ADS_VSO_POLYNOMIAL_H
#define ADS_VSO_POLYNOMIAL_H

#include <vector>
#include <gmpxx.h>
#include <string>
#include <iostream>

namespace ads_vso {
namespace core {

/**
 * @class Polynomial
 * @brief Polynomial with coefficients in Z_p (integers modulo prime p)
 *
 * Represents a polynomial P(x) = c₀ + c₁x + c₂x² + ... + cₙxⁿ
 * where all coefficients cᵢ are reduced modulo a prime p.
 *
 * Storage: coeffs[i] holds the coefficient of x^i
 * Example: P(x) = 3 + 2x + 5x² → coeffs = {3, 2, 5}
 *
 * CRITICAL: All arithmetic operations reduce coefficients modulo `modulus`.
 * Protocol polynomials use the scalar group order r as that modulus; the
 * class remains generic for algebra unit tests.
 */
class Polynomial {
private:
    std::vector<mpz_class> coeffs;  // Coefficients (index i = x^i term)
    mpz_class modulus;               // Field modulus (r for protocol polynomials)

    /**
     * @brief Remove leading zero coefficients
     * Ensures canonical form: highest degree coeff is non-zero (unless poly is zero)
     */
    void normalize();

    /**
     * @brief Reduce all coefficients modulo p
     */
    void reduceCoeffs();

public:
    // ========== Constructors ==========

    /**
     * @brief Default constructor: zero polynomial mod 2
     */
    Polynomial();

    /**
     * @brief Constructor from coefficient vector
     * @param coeffs Coefficient vector (coeffs[i] = coeff of x^i)
     * @param mod Field modulus (should be prime)
     */
    Polynomial(const std::vector<mpz_class>& coeffs, const mpz_class& mod);

    /**
     * @brief Constructor for constant polynomial
     * @param constant Constant value
     * @param mod Field modulus
     */
    Polynomial(const mpz_class& constant, const mpz_class& mod);

    /**
     * @brief Copy constructor
     */
    Polynomial(const Polynomial& other) = default;

    /**
     * @brief Move constructor
     */
    Polynomial(Polynomial&& other) noexcept = default;

    /**
     * @brief Assignment operator
     */
    Polynomial& operator=(const Polynomial& other) = default;

    /**
     * @brief Move assignment
     */
    Polynomial& operator=(Polynomial&& other) noexcept = default;

    // ========== Factory Methods ==========

    /**
     * @brief Create polynomial from set using Vieta's formulas
     *
     * Given S = {s₁, s₂, ..., sₙ}, creates polynomial:
     * S(x) = (x - s₁)(x - s₂)...(x - sₙ)
     *
     * Example: {1, 2, 3} → (x-1)(x-2)(x-3) = x³ - 6x² + 11x - 6
     *
     * @param set Set elements
     * @param mod Field modulus
     * @return Polynomial representing the set
     */
    static Polynomial fromSet(const std::vector<mpz_class>& set, const mpz_class& mod);

    /**
     * @brief Create polynomial from coefficient vector (alias for constructor)
     */
    static Polynomial fromCoeffs(const std::vector<mpz_class>& coeffs, const mpz_class& mod);

    /**
     * @brief Create zero polynomial
     */
    static Polynomial zero(const mpz_class& mod);

    /**
     * @brief Create constant polynomial
     */
    static Polynomial constant(const mpz_class& value, const mpz_class& mod);

    // ========== Basic Arithmetic ==========

    /**
     * @brief Polynomial addition: (P + Q)(x) = P(x) + Q(x) mod p
     */
    Polynomial operator+(const Polynomial& rhs) const;

    /**
     * @brief Polynomial subtraction: (P - Q)(x) = P(x) - Q(x) mod p
     */
    Polynomial operator-(const Polynomial& rhs) const;

    /**
     * @brief Polynomial multiplication: (P * Q)(x) = P(x) * Q(x) mod p
     */
    Polynomial operator*(const Polynomial& rhs) const;

    /**
     * @brief Polynomial division: returns quotient Q such that P = Q*rhs + R
     * @throws std::invalid_argument if rhs is zero polynomial
     */
    Polynomial operator/(const Polynomial& rhs) const;

    /**
     * @brief Polynomial modulo: returns remainder R such that P = Q*rhs + R
     * @throws std::invalid_argument if rhs is zero polynomial
     */
    Polynomial operator%(const Polynomial& rhs) const;

    /**
     * @brief In-place addition
     */
    Polynomial& operator+=(const Polynomial& rhs);

    /**
     * @brief In-place subtraction
     */
    Polynomial& operator-=(const Polynomial& rhs);

    /**
     * @brief In-place multiplication
     */
    Polynomial& operator*=(const Polynomial& rhs);

    /**
     * @brief Unary negation: -P(x) = -P(x) mod p
     */
    Polynomial operator-() const;

    /**
     * @brief Equality comparison
     */
    bool operator==(const Polynomial& rhs) const;

    /**
     * @brief Inequality comparison
     */
    bool operator!=(const Polynomial& rhs) const;

    // ========== GCD/LCM Algorithms ==========

    /**
     * @brief Compute GCD of two polynomials using Euclidean algorithm
     *
     * Returns polynomial G such that:
     * - G divides both a and b
     * - G has maximum degree among all common divisors
     * - G is monic (leading coefficient = 1)
     *
     * @param a First polynomial
     * @param b Second polynomial
     * @return gcd(a, b) as monic polynomial
     */
    static Polynomial gcd(const Polynomial& a, const Polynomial& b);

    /**
     * @brief Compute LCM of two polynomials
     *
     * lcm(a, b) = (a * b) / gcd(a, b)
     *
     * @param a First polynomial
     * @param b Second polynomial
     * @return lcm(a, b)
     */
    static Polynomial lcm(const Polynomial& a, const Polynomial& b);

    /**
     * @brief Extended Euclidean Algorithm for polynomials
     *
     * Computes g, u, v such that:
     * g = gcd(a, b) = u*a + v*b (Bézout's identity)
     *
     * This is CRITICAL for ACC verification in both PTT and VSO protocols.
     *
     * @param a First polynomial
     * @param b Second polynomial
     * @param[out] g GCD polynomial (monic)
     * @param[out] u Bézout coefficient for a
     * @param[out] v Bézout coefficient for b
     */
    static void extendedGcd(const Polynomial& a, const Polynomial& b,
                           Polynomial& g, Polynomial& u, Polynomial& v);

    /**
     * @brief Multi-polynomial GCD
     *
     * Computes gcd(P₁, P₂, ..., Pₘ) iteratively:
     * gcd(P₁, P₂, P₃) = gcd(gcd(P₁, P₂), P₃)
     *
     * @param polys Vector of polynomials
     * @return gcd(all polynomials) as monic polynomial
     * @throws std::invalid_argument if polys is empty
     */
    static Polynomial multiGcd(const std::vector<Polynomial>& polys);

    /**
     * @brief Multi-polynomial LCM
     *
     * Computes lcm(P₁, P₂, ..., Pₘ) iteratively
     *
     * @param polys Vector of polynomials
     * @return lcm(all polynomials)
     * @throws std::invalid_argument if polys is empty
     */
    static Polynomial multiLcm(const std::vector<Polynomial>& polys);

    /**
     * @brief Multi-polynomial Bézout's identity (CRITICAL for VSO Union)
     *
     * Given polynomials P₁, P₂, ..., Pₘ, computes:
     * - g = gcd(P₁, P₂, ..., Pₘ)
     * - U₁, U₂, ..., Uₘ such that:
     *   g = U₁*P₁ + U₂*P₂ + ... + Uₘ*Pₘ
     *
     * This is computed iteratively using extended GCD:
     * 1. g₂, u₁, u₂ ← extendedGcd(P₁, P₂)  // g₂ = u₁*P₁ + u₂*P₂
     * 2. g₃, v, u₃ ← extendedGcd(g₂, P₃)   // g₃ = v*g₂ + u₃*P₃
     * 3. Substitute: g₃ = v*(u₁*P₁ + u₂*P₂) + u₃*P₃
     *              = (v*u₁)*P₁ + (v*u₂)*P₂ + u₃*P₃
     * 4. Continue for all polynomials
     *
     * ESSENTIAL for:
     * - PTT Intersection ACC (Condition #2)
     * - VSO Intersection ACC (Relation R1)
     * - VSO Union ACC (Step ②)
     *
     * @param polys Vector of polynomials
     * @param[out] g GCD of all polynomials (monic)
     * @param[out] bezout_coeffs Bézout coefficients [U₁, U₂, ..., Uₘ]
     * @throws std::invalid_argument if polys is empty
     */
    static void multiBezout(const std::vector<Polynomial>& polys,
                           Polynomial& g,
                           std::vector<Polynomial>& bezout_coeffs);

    /**
     * @brief Compute the deterministic bounded Bézout tuple for a monic,
     * jointly coprime polynomial list.
     *
     * The input must be nonempty and contain only nonzero monic polynomials
     * over one modulus.  On success this returns gcd = 1 and coefficients T
     * satisfying sum_i polys[i] * T[i] = 1.  The later coefficients are
     * reduced modulo polys[0], then T[0] is reconstructed by exact division;
     * this bounds every nonzero coefficient by max_degree(polys) - 1 when
     * the inputs are nonconstant.  The original multiBezout contract remains
     * unchanged for callers that require its general output.
     *
     * @throws std::invalid_argument for an invalid input list or non-unit gcd
     * @throws std::runtime_error if an internal EEA/reconstruction invariant
     *         cannot be established
     */
    static void multiBezoutBoundedToOne(
        const std::vector<Polynomial>& polys,
        Polynomial& gcd,
        std::vector<Polynomial>& coefficients);

    // ========== Polynomial Division (Internal) ==========

    /**
     * @brief Polynomial division with remainder
     *
     * Given polynomials P and D, computes Q and R such that:
     * P = Q*D + R where deg(R) < deg(D)
     *
     * @param dividend Polynomial P
     * @param divisor Polynomial D
     * @param[out] quotient Q
     * @param[out] remainder R
     * @throws std::invalid_argument if divisor is zero
     */
    static void divide(const Polynomial& dividend, const Polynomial& divisor,
                      Polynomial& quotient, Polynomial& remainder);

    // ========== Utility Methods ==========

    /**
     * @brief Get polynomial degree
     * @return Degree (highest power with non-zero coefficient), or 0 for zero polynomial
     */
    size_t degree() const;

    /**
     * @brief Evaluate polynomial at point x: P(x) mod p
     * Uses Horner's method for efficiency
     *
     * @param x Evaluation point
     * @return P(x) mod p
     */
    mpz_class evaluate(const mpz_class& x) const;

    /**
     * @brief Get coefficient of x^i
     * @param i Degree
     * @return Coefficient (0 if i > degree)
     */
    mpz_class getCoeff(size_t i) const;

    /**
     * @brief Get all coefficients
     * @return Reference to coefficient vector
     */
    const std::vector<mpz_class>& getCoeffs() const;

    /**
     * @brief Get modulus
     * @return Field modulus p
     */
    const mpz_class& getModulus() const;

    /**
     * @brief Check if polynomial is zero
     */
    bool isZero() const;

    /**
     * @brief Check if polynomial is constant (degree 0)
     */
    bool isConstant() const;

    /**
     * @brief Check if polynomial is monic (leading coefficient = 1)
     */
    bool isMonic() const;

    /**
     * @brief Make polynomial monic by dividing by leading coefficient
     * @return Monic version of this polynomial
     */
    Polynomial makeMonic() const;

    /**
     * @brief Compute modular inverse of leading coefficient
     * Used internally for making polynomials monic
     *
     * @param a Value to invert
     * @param mod Modulus
     * @return a^(-1) mod mod
     * @throws std::invalid_argument if gcd(a, mod) != 1
     */
    static mpz_class modInverse(const mpz_class& a, const mpz_class& mod);

    // ========== String Representation ==========

    /**
     * @brief Convert polynomial to string representation
     * Example: "3 + 2x + 5x^2"
     */
    std::string toString() const;

    /**
     * @brief Output stream operator
     */
    friend std::ostream& operator<<(std::ostream& os, const Polynomial& poly);
};

} // namespace core
} // namespace ads_vso

#endif // ADS_VSO_POLYNOMIAL_H
