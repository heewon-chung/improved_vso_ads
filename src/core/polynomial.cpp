#include "core/polynomial.h"
#include <stdexcept>
#include <algorithm>
#include <sstream>

namespace ads_vso {
namespace core {

// ========== Private Helper Methods ==========

void Polynomial::normalize() {
    // Remove trailing zero coefficients
    while (coeffs.size() > 1 && coeffs.back() == 0) {
        coeffs.pop_back();
    }
    // Ensure at least one coefficient (zero polynomial = {0})
    if (coeffs.empty()) {
        coeffs.push_back(0);
    }
}

void Polynomial::reduceCoeffs() {
    for (auto& c : coeffs) {
        c %= modulus;
        if (c < 0) {
            c += modulus;  // Ensure positive remainder
        }
    }
}

// ========== Constructors ==========

Polynomial::Polynomial() : coeffs({0}), modulus(2) {}

Polynomial::Polynomial(const std::vector<mpz_class>& coeffs, const mpz_class& mod)
    : coeffs(coeffs), modulus(mod) {
    if (this->coeffs.empty()) {
        this->coeffs.push_back(0);
    }
    reduceCoeffs();
    normalize();
}

Polynomial::Polynomial(const mpz_class& constant, const mpz_class& mod)
    : coeffs({constant}), modulus(mod) {
    reduceCoeffs();
    normalize();
}

// ========== Factory Methods ==========

namespace {

static constexpr size_t PRODUCT_TREE_THRESHOLD = 16;

Polynomial productTreeFromSet(const std::vector<mpz_class>& set, size_t begin, size_t end,
                               const mpz_class& mod) {
    size_t n = end - begin;

    if (n == 0) {
        return Polynomial::constant(1, mod);
    }

    if (n == 1) {
        // (x - s)
        std::vector<mpz_class> coeffs = {-set[begin], mpz_class(1)};
        return Polynomial(coeffs, mod);
    }

    if (n <= PRODUCT_TREE_THRESHOLD) {
        std::vector<mpz_class> result = {1};
        for (size_t i = begin; i < end; ++i) {
            std::vector<mpz_class> new_coeffs(result.size() + 1, mpz_class(0));
            for (size_t j = 0; j < result.size(); ++j) {
                new_coeffs[j + 1] += result[j];
                new_coeffs[j] -= set[i] * result[j];
            }
            result = std::move(new_coeffs);
        }
        return Polynomial(result, mod);
    }

    size_t mid = begin + n / 2;
    Polynomial left = productTreeFromSet(set, begin, mid, mod);
    Polynomial right = productTreeFromSet(set, mid, end, mod);
    return left * right;
}

} // anonymous namespace

Polynomial Polynomial::fromSet(const std::vector<mpz_class>& set, const mpz_class& mod) {
    if (set.empty()) {
        return Polynomial::constant(1, mod);
    }

    return productTreeFromSet(set, 0, set.size(), mod);
}

Polynomial Polynomial::fromCoeffs(const std::vector<mpz_class>& coeffs, const mpz_class& mod) {
    return Polynomial(coeffs, mod);
}

Polynomial Polynomial::zero(const mpz_class& mod) {
    return Polynomial(mpz_class(0), mod);
}

Polynomial Polynomial::constant(const mpz_class& value, const mpz_class& mod) {
    return Polynomial(value, mod);
}

// ========== Basic Arithmetic ==========

Polynomial Polynomial::operator+(const Polynomial& rhs) const {
    if (modulus != rhs.modulus) {
        throw std::invalid_argument("Cannot add polynomials with different moduli");
    }

    size_t max_size = std::max(coeffs.size(), rhs.coeffs.size());
    std::vector<mpz_class> result(max_size, mpz_class(0));

    for (size_t i = 0; i < coeffs.size(); ++i) {
        result[i] += coeffs[i];
    }
    for (size_t i = 0; i < rhs.coeffs.size(); ++i) {
        result[i] += rhs.coeffs[i];
    }

    return Polynomial(result, modulus);
}

Polynomial Polynomial::operator-(const Polynomial& rhs) const {
    if (modulus != rhs.modulus) {
        throw std::invalid_argument("Cannot subtract polynomials with different moduli");
    }

    size_t max_size = std::max(coeffs.size(), rhs.coeffs.size());
    std::vector<mpz_class> result(max_size, mpz_class(0));

    for (size_t i = 0; i < coeffs.size(); ++i) {
        result[i] += coeffs[i];
    }
    for (size_t i = 0; i < rhs.coeffs.size(); ++i) {
        result[i] -= rhs.coeffs[i];
    }

    return Polynomial(result, modulus);
}

namespace {

static constexpr size_t KARATSUBA_THRESHOLD = 32;

void naiveMultiply(const std::vector<mpz_class>& a, const std::vector<mpz_class>& b,
                   std::vector<mpz_class>& result) {
    size_t result_size = a.size() + b.size() - 1;
    result.assign(result_size, mpz_class(0));
    for (size_t i = 0; i < a.size(); ++i) {
        for (size_t j = 0; j < b.size(); ++j) {
            result[i + j] += a[i] * b[j];
        }
    }
}

void karatsubaMultiply(const std::vector<mpz_class>& a, const std::vector<mpz_class>& b,
                       std::vector<mpz_class>& result) {
    size_t na = a.size(), nb = b.size();

    if (na == 0 || nb == 0) {
        result.assign(1, mpz_class(0));
        return;
    }

    if (na < KARATSUBA_THRESHOLD || nb < KARATSUBA_THRESHOLD) {
        naiveMultiply(a, b, result);
        return;
    }

    size_t half = std::max(na, nb) / 2;

    size_t a_split = std::min(half, na);
    size_t b_split = std::min(half, nb);

    std::vector<mpz_class> a_low(a.begin(), a.begin() + a_split);
    std::vector<mpz_class> a_high(a.begin() + a_split, a.end());
    std::vector<mpz_class> b_low(b.begin(), b.begin() + b_split);
    std::vector<mpz_class> b_high(b.begin() + b_split, b.end());

    // a_sum = a_low + a_high (coefficient-wise)
    size_t sum_a_size = std::max(a_low.size(), a_high.size());
    std::vector<mpz_class> a_sum(sum_a_size, mpz_class(0));
    for (size_t i = 0; i < a_low.size(); ++i) a_sum[i] += a_low[i];
    for (size_t i = 0; i < a_high.size(); ++i) a_sum[i] += a_high[i];

    size_t sum_b_size = std::max(b_low.size(), b_high.size());
    std::vector<mpz_class> b_sum(sum_b_size, mpz_class(0));
    for (size_t i = 0; i < b_low.size(); ++i) b_sum[i] += b_low[i];
    for (size_t i = 0; i < b_high.size(); ++i) b_sum[i] += b_high[i];

    std::vector<mpz_class> z0, z2, z1_temp;
    karatsubaMultiply(a_low, b_low, z0);
    karatsubaMultiply(a_high, b_high, z2);
    karatsubaMultiply(a_sum, b_sum, z1_temp);

    // z1 = z1_temp - z0 - z2
    size_t z1_size = z1_temp.size();
    for (size_t i = 0; i < z1_size; ++i) {
        if (i < z0.size()) z1_temp[i] -= z0[i];
        if (i < z2.size()) z1_temp[i] -= z2[i];
    }

    // result = z0 + z1 * x^half + z2 * x^(2*half)
    size_t result_size = na + nb - 1;
    result.assign(result_size, mpz_class(0));

    for (size_t i = 0; i < z0.size(); ++i) {
        result[i] += z0[i];
    }
    for (size_t i = 0; i < z1_size; ++i) {
        result[i + half] += z1_temp[i];
    }
    for (size_t i = 0; i < z2.size(); ++i) {
        result[i + 2 * half] += z2[i];
    }
}

} // anonymous namespace

Polynomial Polynomial::operator*(const Polynomial& rhs) const {
    if (modulus != rhs.modulus) {
        throw std::invalid_argument("Cannot multiply polynomials with different moduli");
    }

    if (isZero() || rhs.isZero()) {
        return Polynomial::zero(modulus);
    }

    std::vector<mpz_class> result;
    karatsubaMultiply(coeffs, rhs.coeffs, result);

    return Polynomial(result, modulus);
}

Polynomial Polynomial::operator/(const Polynomial& rhs) const {
    Polynomial quotient, remainder;
    divide(*this, rhs, quotient, remainder);
    return quotient;
}

Polynomial Polynomial::operator%(const Polynomial& rhs) const {
    Polynomial quotient, remainder;
    divide(*this, rhs, quotient, remainder);
    return remainder;
}

Polynomial& Polynomial::operator+=(const Polynomial& rhs) {
    *this = *this + rhs;
    return *this;
}

Polynomial& Polynomial::operator-=(const Polynomial& rhs) {
    *this = *this - rhs;
    return *this;
}

Polynomial& Polynomial::operator*=(const Polynomial& rhs) {
    *this = *this * rhs;
    return *this;
}

Polynomial Polynomial::operator-() const {
    std::vector<mpz_class> neg_coeffs = coeffs;
    for (auto& c : neg_coeffs) {
        c = -c;
    }
    return Polynomial(neg_coeffs, modulus);
}

bool Polynomial::operator==(const Polynomial& rhs) const {
    if (modulus != rhs.modulus) return false;
    if (coeffs.size() != rhs.coeffs.size()) return false;

    for (size_t i = 0; i < coeffs.size(); ++i) {
        mpz_class diff = (coeffs[i] - rhs.coeffs[i]) % modulus;
        if (diff != 0) return false;
    }
    return true;
}

bool Polynomial::operator!=(const Polynomial& rhs) const {
    return !(*this == rhs);
}

// ========== GCD/LCM Algorithms ==========

Polynomial Polynomial::gcd(const Polynomial& a, const Polynomial& b) {
    if (a.modulus != b.modulus) {
        throw std::invalid_argument("GCD requires polynomials with same modulus");
    }

    // Euclidean algorithm: gcd(a, b) = gcd(b, a mod b)
    Polynomial r0 = a;
    Polynomial r1 = b;

    while (!r1.isZero()) {
        Polynomial temp = r1;
        r1 = r0 % r1;
        r0 = temp;
    }

    // Make monic (leading coefficient = 1)
    return r0.makeMonic();
}

Polynomial Polynomial::lcm(const Polynomial& a, const Polynomial& b) {
    if (a.modulus != b.modulus) {
        throw std::invalid_argument("LCM requires polynomials with same modulus");
    }

    if (a.isZero() || b.isZero()) {
        return Polynomial::zero(a.modulus);
    }

    // lcm(a, b) = (a * b) / gcd(a, b)
    Polynomial g = gcd(a, b);
    return (a * b) / g;
}

void Polynomial::extendedGcd(const Polynomial& a, const Polynomial& b,
                            Polynomial& g, Polynomial& u, Polynomial& v) {
    if (a.modulus != b.modulus) {
        throw std::invalid_argument("Extended GCD requires polynomials with same modulus");
    }

    const mpz_class& mod = a.modulus;

    // Extended Euclidean Algorithm
    // Maintains: rᵢ = sᵢ*a + tᵢ*b

    // Initial values: r₀ = a = 1*a + 0*b
    Polynomial r0 = a;
    Polynomial s0 = Polynomial::constant(1, mod);
    Polynomial t0 = Polynomial::zero(mod);

    // Initial values: r₁ = b = 0*a + 1*b
    Polynomial r1 = b;
    Polynomial s1 = Polynomial::zero(mod);
    Polynomial t1 = Polynomial::constant(1, mod);

    while (!r1.isZero()) {
        // Compute quotient and remainder: r₀ = q*r₁ + r₂
        Polynomial q, r2;
        divide(r0, r1, q, r2);

        // Update: rᵢ₊₁ = rᵢ₋₁ - qᵢ*rᵢ
        //         sᵢ₊₁ = sᵢ₋₁ - qᵢ*sᵢ
        //         tᵢ₊₁ = tᵢ₋₁ - qᵢ*tᵢ
        Polynomial s2 = s0 - q * s1;
        Polynomial t2 = t0 - q * t1;

        // Shift for next iteration
        r0 = r1; s0 = s1; t0 = t1;
        r1 = r2; s1 = s2; t1 = t2;
    }

    // Result: g = gcd(a,b), u and v are Bézout coefficients
    // g = u*a + v*b

    // Make g monic and adjust coefficients accordingly
    if (!r0.isZero() && !r0.isMonic()) {
        mpz_class lead = r0.coeffs.back();
        mpz_class lead_inv = modInverse(lead, mod);

        g = r0.makeMonic();
        u = s0 * Polynomial::constant(lead_inv, mod);
        v = t0 * Polynomial::constant(lead_inv, mod);
    } else {
        g = r0;
        u = s0;
        v = t0;
    }
}

Polynomial Polynomial::multiGcd(const std::vector<Polynomial>& polys) {
    if (polys.empty()) {
        throw std::invalid_argument("multiGcd requires at least one polynomial");
    }

    if (polys.size() == 1) {
        return polys[0].makeMonic();
    }

    // Compute iteratively: gcd(P₁, P₂, P₃) = gcd(gcd(P₁, P₂), P₃)
    Polynomial result = polys[0];
    for (size_t i = 1; i < polys.size(); ++i) {
        result = gcd(result, polys[i]);
    }

    return result.makeMonic();
}

Polynomial Polynomial::multiLcm(const std::vector<Polynomial>& polys) {
    if (polys.empty()) {
        throw std::invalid_argument("multiLcm requires at least one polynomial");
    }

    if (polys.size() == 1) {
        return polys[0];
    }

    // Compute iteratively: lcm(P₁, P₂, P₃) = lcm(lcm(P₁, P₂), P₃)
    Polynomial result = polys[0];
    for (size_t i = 1; i < polys.size(); ++i) {
        result = lcm(result, polys[i]);
    }

    return result;
}

void Polynomial::multiBezout(const std::vector<Polynomial>& polys,
                             Polynomial& g,
                             std::vector<Polynomial>& bezout_coeffs) {
    if (polys.empty()) {
        throw std::invalid_argument("multiBezout requires at least one polynomial");
    }

    const mpz_class& mod = polys[0].modulus;
    bezout_coeffs.clear();
    bezout_coeffs.resize(polys.size());

    if (polys.size() == 1) {
        // Base case: g = P₁ = 1*P₁
        g = polys[0].makeMonic();

        if (!polys[0].isZero()) {
            mpz_class lead = polys[0].coeffs.back();
            mpz_class lead_inv = modInverse(lead, mod);
            bezout_coeffs[0] = Polynomial::constant(lead_inv, mod);
        } else {
            bezout_coeffs[0] = Polynomial::constant(1, mod);
        }
        return;
    }

    // Iterative approach using extended GCD
    // Start with first two polynomials
    Polynomial g_prev, u, v;
    extendedGcd(polys[0], polys[1], g_prev, u, v);

    // Initialize coefficients: g₂ = u*P₁ + v*P₂
    std::vector<Polynomial> current_coeffs(polys.size(), Polynomial::zero(mod));
    current_coeffs[0] = u;
    current_coeffs[1] = v;

    // Process remaining polynomials
    for (size_t i = 2; i < polys.size(); ++i) {
        // Compute gᵢ₊₁ = gcd(gᵢ, Pᵢ₊₁) = w*gᵢ + uᵢ₊₁*Pᵢ₊₁
        Polynomial g_new, w, u_next;
        extendedGcd(g_prev, polys[i], g_new, w, u_next);

        // Update coefficients: multiply previous coeffs by w
        for (size_t j = 0; j < i; ++j) {
            current_coeffs[j] = current_coeffs[j] * w;
        }

        // Add new coefficient
        current_coeffs[i] = u_next;

        // Update g for next iteration
        g_prev = g_new;
    }

    // Final result
    g = g_prev;
    bezout_coeffs = current_coeffs;
}

void Polynomial::multiBezoutBoundedToOne(
    const std::vector<Polynomial>& polys,
    Polynomial& gcd,
    std::vector<Polynomial>& coefficients) {
    if (polys.empty()) {
        throw std::invalid_argument(
            "multiBezoutBoundedToOne requires at least one polynomial");
    }

    const mpz_class r = polys[0].getModulus();
    const Polynomial zero = Polynomial::zero(r);
    const Polynomial one = Polynomial::constant(1, r);
    const size_t m = polys.size();

    size_t max_degree = 0;
    for (const Polynomial& poly : polys) {
        if (poly.getModulus() != r) {
            throw std::invalid_argument(
                "multiBezoutBoundedToOne requires one polynomial modulus");
        }
        if (poly.isZero()) {
            throw std::invalid_argument(
                "multiBezoutBoundedToOne rejects zero polynomials");
        }
        if (!poly.isMonic()) {
            throw std::invalid_argument(
                "multiBezoutBoundedToOne requires monic polynomials");
        }
        max_degree = std::max(max_degree, poly.degree());
    }

    std::vector<Polynomial> tuple(m, zero);
    Polynomial result_gcd = zero;

    if (polys[0] == one) {
        tuple[0] = one;
        result_gcd = one;
    } else {
        if (m == 1) {
            throw std::invalid_argument(
                "A nonconstant singleton cannot have unit polynomial gcd");
        }

        const size_t first_degree = polys[0].degree();
        std::vector<Polynomial> u(m, zero);
        std::vector<Polynomial> v(m, zero);
        Polynomial current_gcd = polys[0];

        for (size_t k = 1; k < m; ++k) {
            Polynomial next_gcd = zero;
            Polynomial uk = zero;
            Polynomial vk = zero;
            Polynomial::extendedGcd(current_gcd, polys[k], next_gcd, uk, vk);
#ifndef NDEBUG
            if (uk * current_gcd + vk * polys[k] != next_gcd) {
                throw std::runtime_error(
                    "Extended GCD failed its Bézout identity during bounded reconstruction");
            }
#endif
            current_gcd = next_gcd;
            u[k] = uk % polys[0];
            v[k] = vk % polys[0];
        }

        if (current_gcd != one) {
            throw std::invalid_argument(
                "multiBezoutBoundedToOne requires joint gcd equal to one");
        }

        Polynomial suffix_product = one;
        for (size_t k = m - 1; k > 0; --k) {
            tuple[k] = (v[k] * suffix_product) % polys[0];
            suffix_product = (suffix_product * u[k]) % polys[0];
        }

        Polynomial numerator = one;
        for (size_t k = 1; k < m; ++k) {
            numerator -= polys[k] * tuple[k];
        }
        Polynomial quotient = zero;
        Polynomial remainder = zero;
        Polynomial::divide(numerator, polys[0], quotient, remainder);
        if (!remainder.isZero()) {
            throw std::runtime_error(
                "Bounded Bézout reconstruction was not exactly divisible");
        }
        tuple[0] = quotient;
        result_gcd = current_gcd;

        for (size_t k = 1; k < m; ++k) {
            if (!tuple[k].isZero() && tuple[k].degree() >= first_degree) {
                throw std::runtime_error(
                    "Bounded Bézout later coefficient exceeds first-polynomial degree");
            }
        }
    }

    const size_t degree_bound = max_degree == 0 ? 0 : max_degree - 1;
    for (size_t k = 0; k < m; ++k) {
        if (!tuple[k].isZero() && tuple[k].degree() > degree_bound) {
            throw std::runtime_error("Bounded Bézout coefficient exceeds degree bound");
        }
    }
#ifndef NDEBUG
    Polynomial identity_sum = zero;
    for (size_t k = 0; k < m; ++k) {
        identity_sum += polys[k] * tuple[k];
    }
    if (identity_sum != one) {
        throw std::runtime_error("Bounded Bézout tuple failed its final identity");
    }
#endif

    gcd = result_gcd;
    coefficients = std::move(tuple);
}

// ========== Polynomial Division ==========

void Polynomial::divide(const Polynomial& dividend, const Polynomial& divisor,
                       Polynomial& quotient, Polynomial& remainder) {
    if (divisor.isZero()) {
        throw std::invalid_argument("Division by zero polynomial");
    }

    if (dividend.modulus != divisor.modulus) {
        throw std::invalid_argument("Division requires polynomials with same modulus");
    }

    const mpz_class& mod = dividend.modulus;

    // If deg(dividend) < deg(divisor), quotient = 0, remainder = dividend
    if (dividend.degree() < divisor.degree()) {
        quotient = Polynomial::zero(mod);
        remainder = dividend;
        return;
    }

    // Polynomial long division
    remainder = dividend;
    std::vector<mpz_class> q_coeffs;

    mpz_class divisor_lead = divisor.coeffs.back();
    mpz_class divisor_lead_inv = modInverse(divisor_lead, mod);

    while (!remainder.isZero() && remainder.degree() >= divisor.degree()) {
        // Compute leading term of quotient
        mpz_class r_lead = remainder.coeffs.back();
        mpz_class q_coeff = (r_lead * divisor_lead_inv) % mod;
        if (q_coeff < 0) q_coeff += mod;

        size_t deg_diff = remainder.degree() - divisor.degree();

        // Subtract q_coeff * x^deg_diff * divisor from remainder
        for (size_t i = 0; i < divisor.coeffs.size(); ++i) {
            size_t r_idx = i + deg_diff;
            remainder.coeffs[r_idx] -= q_coeff * divisor.coeffs[i];
            remainder.coeffs[r_idx] %= mod;
            if (remainder.coeffs[r_idx] < 0) {
                remainder.coeffs[r_idx] += mod;
            }
        }

        remainder.normalize();

        // Build quotient
        if (q_coeffs.empty()) {
            q_coeffs.resize(deg_diff + 1, mpz_class(0));
        }
        q_coeffs[deg_diff] = q_coeff;
    }

    if (q_coeffs.empty()) {
        quotient = Polynomial::zero(mod);
    } else {
        quotient = Polynomial(q_coeffs, mod);
    }
}

// ========== Utility Methods ==========

size_t Polynomial::degree() const {
    if (coeffs.empty() || (coeffs.size() == 1 && coeffs[0] == 0)) {
        return 0;
    }
    return coeffs.size() - 1;
}

mpz_class Polynomial::evaluate(const mpz_class& x) const {
    if (coeffs.empty()) {
        return 0;
    }

    // Horner's method: P(x) = c₀ + x(c₁ + x(c₂ + ...))
    mpz_class result = coeffs.back();
    for (int i = static_cast<int>(coeffs.size()) - 2; i >= 0; --i) {
        result = (result * x + coeffs[i]) % modulus;
        if (result < 0) result += modulus;
    }

    return result;
}

mpz_class Polynomial::getCoeff(size_t i) const {
    if (i >= coeffs.size()) {
        return 0;
    }
    return coeffs[i];
}

const std::vector<mpz_class>& Polynomial::getCoeffs() const {
    return coeffs;
}

const mpz_class& Polynomial::getModulus() const {
    return modulus;
}

bool Polynomial::isZero() const {
    return coeffs.size() == 1 && coeffs[0] == 0;
}

bool Polynomial::isConstant() const {
    return coeffs.size() == 1;
}

bool Polynomial::isMonic() const {
    if (coeffs.empty()) return false;
    return coeffs.back() == 1;
}

Polynomial Polynomial::makeMonic() const {
    if (isZero()) {
        return *this;
    }

    mpz_class lead = coeffs.back();
    if (lead == 1) {
        return *this;  // Already monic
    }

    mpz_class lead_inv = modInverse(lead, modulus);

    std::vector<mpz_class> monic_coeffs = coeffs;
    for (auto& c : monic_coeffs) {
        c = (c * lead_inv) % modulus;
        if (c < 0) c += modulus;
    }

    return Polynomial(monic_coeffs, modulus);
}

mpz_class Polynomial::modInverse(const mpz_class& a, const mpz_class& mod) {
    // Extended Euclidean Algorithm for integers
    mpz_class t = 0, new_t = 1;
    mpz_class r = mod, new_r = a;

    while (new_r != 0) {
        mpz_class quotient = r / new_r;

        mpz_class temp_t = new_t;
        new_t = t - quotient * new_t;
        t = temp_t;

        mpz_class temp_r = new_r;
        new_r = r - quotient * new_r;
        r = temp_r;
    }

    if (r > 1) {
        throw std::invalid_argument("Modular inverse does not exist (gcd != 1)");
    }

    if (t < 0) {
        t += mod;
    }

    return t;
}

// ========== String Representation ==========

std::string Polynomial::toString() const {
    if (isZero()) {
        return "0";
    }

    std::ostringstream oss;
    bool first = true;

    for (int i = static_cast<int>(coeffs.size()) - 1; i >= 0; --i) {
        if (coeffs[i] == 0) continue;

        if (!first && coeffs[i] > 0) {
            oss << " + ";
        } else if (coeffs[i] < 0) {
            oss << " - ";
        }

        mpz_class abs_coeff = coeffs[i];
        if (abs_coeff < 0) abs_coeff = -abs_coeff;

        // Print coefficient if not 1 (except for constant term)
        if (abs_coeff != 1 || i == 0) {
            oss << abs_coeff;
        }

        // Print variable
        if (i > 0) {
            if (abs_coeff != 1) oss << "*";
            oss << "x";
            if (i > 1) {
                oss << "^" << i;
            }
        }

        first = false;
    }

    return oss.str();
}

std::ostream& operator<<(std::ostream& os, const Polynomial& poly) {
    os << poly.toString();
    return os;
}

} // namespace core
} // namespace ads_vso
