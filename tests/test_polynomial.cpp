#include "core/polynomial.h"
#include <algorithm>
#include <iostream>
#include <cassert>
#include <functional>
#include <stdexcept>
#include <vector>

using namespace ads_vso::core;

// Simple test framework (if GoogleTest not available)
#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_FALSE(x) assert(!(x))

// Test basic construction
TEST_CASE(testConstruction) {
    std::cout << "Testing construction..." << std::endl;

    // Zero polynomial
    Polynomial p1 = Polynomial::zero(17);
    ASSERT_TRUE(p1.isZero());
    ASSERT_EQ(p1.degree(), 0);

    // Constant polynomial
    Polynomial p2 = Polynomial::constant(5, 17);
    ASSERT_TRUE(p2.isConstant());
    ASSERT_EQ(p2.getCoeff(0), 5);

    // From coefficients: 3 + 2x + 5x^2
    std::vector<mpz_class> coeffs = {3, 2, 5};
    Polynomial p3(coeffs, 17);
    ASSERT_EQ(p3.degree(), 2);
    ASSERT_EQ(p3.getCoeff(0), 3);
    ASSERT_EQ(p3.getCoeff(1), 2);
    ASSERT_EQ(p3.getCoeff(2), 5);

    std::cout << "  ✓ Construction tests passed" << std::endl;
}

// Test set-to-polynomial conversion
TEST_CASE(testFromSet) {
    std::cout << "Testing set-to-polynomial conversion..." << std::endl;

    mpz_class mod = 101;  // Prime modulus

    // Test 1: {1, 2, 3} → (x-1)(x-2)(x-3) = x³ - 6x² + 11x - 6
    std::vector<mpz_class> set1 = {1, 2, 3};
    Polynomial p1 = Polynomial::fromSet(set1, mod);

    ASSERT_EQ(p1.degree(), 3);

    // Evaluate at roots: P(1) = P(2) = P(3) = 0
    ASSERT_EQ(p1.evaluate(1), 0);
    ASSERT_EQ(p1.evaluate(2), 0);
    ASSERT_EQ(p1.evaluate(3), 0);

    // Test 2: Empty set → constant 1
    std::vector<mpz_class> set2 = {};
    Polynomial p2 = Polynomial::fromSet(set2, mod);
    ASSERT_TRUE(p2.isConstant());
    ASSERT_EQ(p2.getCoeff(0), 1);

    // Test 3: Single element {5} → (x-5)
    std::vector<mpz_class> set3 = {5};
    Polynomial p3 = Polynomial::fromSet(set3, mod);
    ASSERT_EQ(p3.degree(), 1);
    ASSERT_EQ(p3.evaluate(5), 0);

    std::cout << "  ✓ Set conversion tests passed" << std::endl;
}

// Test basic arithmetic
TEST_CASE(testArithmetic) {
    std::cout << "Testing arithmetic operations..." << std::endl;

    mpz_class mod = 17;

    // P(x) = 3 + 2x
    Polynomial p({3, 2}, mod);
    // Q(x) = 1 + x
    Polynomial q({1, 1}, mod);

    // Addition: (3 + 2x) + (1 + x) = 4 + 3x
    Polynomial sum = p + q;
    ASSERT_EQ(sum.degree(), 1);
    ASSERT_EQ(sum.getCoeff(0), 4);
    ASSERT_EQ(sum.getCoeff(1), 3);

    // Subtraction: (3 + 2x) - (1 + x) = 2 + x
    Polynomial diff = p - q;
    ASSERT_EQ(diff.degree(), 1);
    ASSERT_EQ(diff.getCoeff(0), 2);
    ASSERT_EQ(diff.getCoeff(1), 1);

    // Multiplication: (3 + 2x)(1 + x) = 3 + 5x + 2x²
    Polynomial prod = p * q;
    ASSERT_EQ(prod.degree(), 2);
    ASSERT_EQ(prod.getCoeff(0), 3);
    ASSERT_EQ(prod.getCoeff(1), 5);
    ASSERT_EQ(prod.getCoeff(2), 2);

    std::cout << "  ✓ Arithmetic tests passed" << std::endl;
}

// Test polynomial division
TEST_CASE(testDivision) {
    std::cout << "Testing polynomial division..." << std::endl;

    mpz_class mod = 17;

    // Dividend: P(x) = x³ + 2x² + 3x + 4
    Polynomial dividend({4, 3, 2, 1}, mod);
    // Divisor: D(x) = x + 1
    Polynomial divisor({1, 1}, mod);

    // Perform division
    Polynomial quotient, remainder;
    Polynomial::divide(dividend, divisor, quotient, remainder);

    // Verify: P = Q*D + R
    Polynomial reconstructed = quotient * divisor + remainder;
    ASSERT_TRUE(reconstructed == dividend);

    // Direct operators
    Polynomial q = dividend / divisor;
    Polynomial r = dividend % divisor;
    ASSERT_TRUE(q == quotient);
    ASSERT_TRUE(r == remainder);

    std::cout << "  ✓ Division tests passed" << std::endl;
}

// Test GCD algorithm
TEST_CASE(testGCD) {
    std::cout << "Testing GCD algorithm..." << std::endl;

    mpz_class mod = 17;

    // Test 1: gcd(x² - 1, x - 1) = x - 1
    // x² - 1 = (x-1)(x+1)
    Polynomial p1({mpz_class(-1), 0, 1}, mod);  // x² - 1
    Polynomial p2({mpz_class(-1), 1}, mod);     // x - 1

    Polynomial g = Polynomial::gcd(p1, p2);

    // GCD should be monic version of (x - 1)
    ASSERT_TRUE(g.isMonic());
    ASSERT_EQ(g.degree(), 1);
    ASSERT_EQ(g.evaluate(1), 0);  // Root at x=1

    // Test 2: gcd of coprime polynomials = 1
    Polynomial p3({1, 1}, mod);  // x + 1
    Polynomial p4({2, 1}, mod);  // x + 2

    Polynomial g2 = Polynomial::gcd(p3, p4);
    ASSERT_TRUE(g2.isConstant());
    ASSERT_EQ(g2.getCoeff(0), 1);

    std::cout << "  ✓ GCD tests passed" << std::endl;
}

// Test Extended GCD (Bézout's identity)
TEST_CASE(testExtendedGCD) {
    std::cout << "Testing Extended GCD (Bézout)..." << std::endl;

    mpz_class mod = 17;

    // Test with two polynomials
    Polynomial a({3, 1}, mod);  // x + 3
    Polynomial b({5, 1}, mod);  // x + 5

    Polynomial g, u, v;
    Polynomial::extendedGcd(a, b, g, u, v);

    // Verify Bézout's identity: g = u*a + v*b
    Polynomial lhs = g;
    Polynomial rhs = u * a + v * b;

    ASSERT_TRUE(lhs == rhs);

    // g should divide both a and b
    Polynomial rem_a = a % g;
    Polynomial rem_b = b % g;
    ASSERT_TRUE(rem_a.isZero());
    ASSERT_TRUE(rem_b.isZero());

    std::cout << "  ✓ Extended GCD tests passed" << std::endl;
}

// Test Multi-polynomial Bézout (CRITICAL for VSO)
TEST_CASE(testMultiBezout) {
    std::cout << "Testing Multi-polynomial Bézout..." << std::endl;

    mpz_class mod = 17;

    // Test with three polynomials
    std::vector<Polynomial> polys;
    polys.push_back(Polynomial({2, 1}, mod));  // x + 2
    polys.push_back(Polynomial({3, 1}, mod));  // x + 3
    polys.push_back(Polynomial({5, 1}, mod));  // x + 5

    Polynomial g;
    std::vector<Polynomial> bezout_coeffs;

    Polynomial::multiBezout(polys, g, bezout_coeffs);

    ASSERT_EQ(bezout_coeffs.size(), polys.size());

    // Verify: g = U₁*P₁ + U₂*P₂ + U₃*P₃
    Polynomial sum = Polynomial::zero(mod);
    for (size_t i = 0; i < polys.size(); ++i) {
        sum += bezout_coeffs[i] * polys[i];
    }

    ASSERT_TRUE(g == sum);

    // g should divide all polynomials
    for (const auto& p : polys) {
        Polynomial rem = p % g;
        ASSERT_TRUE(rem.isZero());
    }

    std::cout << "  ✓ Multi-Bézout tests passed" << std::endl;
}

// Test multiGcd and multiLcm
TEST_CASE(testMultiGcdLcm) {
    std::cout << "Testing multi-polynomial GCD and LCM..." << std::endl;

    mpz_class mod = 17;

    // Create polynomials: (x-1)(x-2), (x-1)(x-3), (x-1)(x-4)
    // Common factor: (x-1)
    Polynomial p1 = Polynomial::fromSet({1, 2}, mod);
    Polynomial p2 = Polynomial::fromSet({1, 3}, mod);
    Polynomial p3 = Polynomial::fromSet({1, 4}, mod);

    std::vector<Polynomial> polys = {p1, p2, p3};

    // Test multiGcd: should be (x-1)
    Polynomial g = Polynomial::multiGcd(polys);
    ASSERT_EQ(g.degree(), 1);
    ASSERT_EQ(g.evaluate(1), 0);  // Root at x=1
    ASSERT_TRUE(g.isMonic());

    // Test multiLcm
    Polynomial l = Polynomial::multiLcm(polys);

    // LCM should be divisible by all polynomials
    for (const auto& p : polys) {
        Polynomial rem = l % p;
        ASSERT_TRUE(rem.isZero());
    }

    std::cout << "  ✓ Multi-GCD/LCM tests passed" << std::endl;
}

// Test Vieta's formulas correctness
TEST_CASE(testVietasFormulas) {
    std::cout << "Testing Vieta's formulas..." << std::endl;

    mpz_class mod = 101;

    // Test: {1, 2, 3} → x³ - 6x² + 11x - 6
    std::vector<mpz_class> set = {1, 2, 3};
    Polynomial p = Polynomial::fromSet(set, mod);

    ASSERT_EQ(p.degree(), 3);

    // Check coefficients (mod 101):
    // Constant term: (-1)³ * (1*2*3) = -6 ≡ 95 (mod 101)
    mpz_class const_term = (mpz_class(-6) % mod + mod) % mod;
    ASSERT_EQ(p.getCoeff(0), const_term);

    // All roots should evaluate to zero
    for (const auto& root : set) {
        ASSERT_EQ(p.evaluate(root), 0);
    }

    std::cout << "  ✓ Vieta's formulas tests passed" << std::endl;
}

// Test modular arithmetic correctness
TEST_CASE(testModularArithmetic) {
    std::cout << "Testing modular arithmetic..." << std::endl;

    mpz_class mod = 7;

    // Test coefficient reduction
    Polynomial p({10, -3, 15}, mod);  // Should reduce to {3, 4, 1}

    ASSERT_EQ(p.getCoeff(0), 3);   // 10 mod 7 = 3
    ASSERT_EQ(p.getCoeff(1), 4);   // -3 mod 7 = 4
    ASSERT_EQ(p.getCoeff(2), 1);   // 15 mod 7 = 1

    // Test arithmetic with reduction
    Polynomial q({5, 6}, mod);
    Polynomial sum = p + q;  // All coefficients should be in [0, mod)

    for (size_t i = 0; i <= sum.degree(); ++i) {
        mpz_class c = sum.getCoeff(i);
        ASSERT_TRUE(c >= 0 && c < mod);
    }

    std::cout << "  ✓ Modular arithmetic tests passed" << std::endl;
}

// Test monic polynomial operations
TEST_CASE(testMonic) {
    std::cout << "Testing monic polynomials..." << std::endl;

    mpz_class mod = 17;

    // Non-monic: 3x² + 2x + 1 (leading coeff = 3)
    Polynomial p({1, 2, 3}, mod);
    ASSERT_FALSE(p.isMonic());

    // Make monic: x² + ...
    Polynomial m = p.makeMonic();
    ASSERT_TRUE(m.isMonic());
    ASSERT_EQ(m.getCoeff(2), 1);

    // Monic polynomial should remain monic
    Polynomial p2({1, 2, 1}, mod);  // x² + 2x + 1
    ASSERT_TRUE(p2.isMonic());

    Polynomial m2 = p2.makeMonic();
    ASSERT_TRUE(m2 == p2);

    std::cout << "  ✓ Monic polynomial tests passed" << std::endl;
}

namespace {

void expectInvalid(const std::function<void()>& action) {
    bool rejected = false;
    try {
        action();
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    assert(rejected);
}

std::vector<Polynomial> normalizedRawReference(const std::vector<Polynomial>& polys) {
    const mpz_class r = polys.front().getModulus();
    const Polynomial one = Polynomial::constant(1, r);
    const Polynomial zero = Polynomial::zero(r);
    if (polys.front() == one) {
        std::vector<Polynomial> result(polys.size(), zero);
        result[0] = one;
        return result;
    }

    Polynomial raw_gcd = zero;
    std::vector<Polynomial> raw;
    Polynomial::multiBezout(polys, raw_gcd, raw);
    assert(raw_gcd == one);
    for (size_t i = 1; i < raw.size(); ++i) {
        raw[i] = raw[i] % polys[0];
    }
    Polynomial numerator = one;
    for (size_t i = 1; i < raw.size(); ++i) {
        numerator -= polys[i] * raw[i];
    }
    Polynomial quotient = zero;
    Polynomial remainder = zero;
    Polynomial::divide(numerator, polys[0], quotient, remainder);
    assert(remainder.isZero());
    raw[0] = quotient;
    return raw;
}

void assertBoundedIdentity(const std::vector<Polynomial>& polys,
                           const Polynomial& gcd,
                           const std::vector<Polynomial>& coefficients) {
    const mpz_class r = polys.front().getModulus();
    const Polynomial one = Polynomial::constant(1, r);
    const Polynomial zero = Polynomial::zero(r);
    assert(gcd == one);
    assert(gcd.getModulus() == r);
    assert(coefficients.size() == polys.size());

    size_t max_degree = 0;
    for (const Polynomial& poly : polys) {
        max_degree = std::max(max_degree, poly.degree());
    }
    const size_t degree_bound = max_degree == 0 ? 0 : max_degree - 1;
    Polynomial sum = zero;
    for (size_t i = 0; i < coefficients.size(); ++i) {
        assert(coefficients[i].getModulus() == r);
        if (!coefficients[i].isZero()) {
            assert(coefficients[i].degree() <= degree_bound);
            if (polys.front() != one && i > 0) {
                assert(coefficients[i].degree() < polys.front().degree());
            }
        }
        sum += polys[i] * coefficients[i];
    }
    assert(sum == one);
}

} // namespace

TEST_CASE(testMultiBezoutBoundedToOne) {
    std::cout << "Testing bounded multi-polynomial Bézout..." << std::endl;

    const mpz_class r = 101;
    const Polynomial one = Polynomial::constant(1, r);
    const Polynomial zero = Polynomial::zero(r);

    std::vector<Polynomial> five_complements;
    five_complements.reserve(5);
    for (int omitted = 1; omitted <= 5; ++omitted) {
        std::vector<mpz_class> roots;
        for (int root = 1; root <= 5; ++root) {
            if (root != omitted) {
                roots.emplace_back(root);
            }
        }
        five_complements.push_back(Polynomial::fromSet(roots, r));
    }

    Polynomial raw_gcd = zero;
    std::vector<Polynomial> raw;
    Polynomial::multiBezout(five_complements, raw_gcd, raw);
    assert(raw_gcd == one);
    const std::vector<size_t> expected_raw_degrees = {6, 6, 5, 3, 0};
    for (size_t i = 0; i < raw.size(); ++i) {
        assert(raw[i].degree() == expected_raw_degrees[i]);
    }

    const std::vector<Polynomial> reference = normalizedRawReference(five_complements);
    Polynomial bounded_gcd;
    std::vector<Polynomial> bounded;
    Polynomial::multiBezoutBoundedToOne(five_complements, bounded_gcd, bounded);
    assertBoundedIdentity(five_complements, bounded_gcd, bounded);
    const std::vector<size_t> expected_bounded_degrees = {3, 3, 3, 3, 0};
    for (size_t i = 0; i < bounded.size(); ++i) {
        assert(bounded[i] == reference[i]);
        assert(bounded[i].degree() == expected_bounded_degrees[i]);
    }

    {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({one}, gcd, coefficients);
        assertBoundedIdentity({one}, gcd, coefficients);
        assert(coefficients.size() == 1 && coefficients[0] == one);
    }
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne(
            {Polynomial::fromSet({mpz_class(1)}, r)}, gcd, coefficients);
    });
    {
        const Polynomial later = Polynomial::fromSet({mpz_class(2)}, r);
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({one, later}, gcd, coefficients);
        assertBoundedIdentity({one, later}, gcd, coefficients);
        assert(coefficients[0] == one && coefficients[1] == zero);
    }
    {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({one, one, one}, gcd, coefficients);
        assertBoundedIdentity({one, one, one}, gcd, coefficients);
        assert(coefficients[0] == one && coefficients[1] == zero && coefficients[2] == zero);
    }
    {
        const Polynomial first = Polynomial::fromSet({mpz_class(1)}, r);
        const Polynomial later_one = one;
        const Polynomial third = Polynomial::fromSet({mpz_class(3)}, r);
        const std::vector<Polynomial> polys = {first, later_one, third};
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne(polys, gcd, coefficients);
        assertBoundedIdentity(polys, gcd, coefficients);
        const std::vector<Polynomial> reference_later_one = normalizedRawReference(polys);
        for (size_t i = 0; i < coefficients.size(); ++i) {
            assert(coefficients[i] == reference_later_one[i]);
        }
    }

    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({}, gcd, coefficients);
    });
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({zero}, gcd, coefficients);
    });
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({Polynomial({1, 2}, r)}, gcd, coefficients);
    });
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne(
            {Polynomial::fromSet({mpz_class(1)}, r),
             Polynomial::fromSet({mpz_class(2)}, mpz_class(103))},
            gcd, coefficients);
    });
    expectInvalid([&] {
        const Polynomial repeated = Polynomial::fromSet({mpz_class(1)}, r);
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({repeated, repeated}, gcd, coefficients);
    });
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({one, zero}, gcd, coefficients);
    });
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne({one, Polynomial({1, 2}, r)}, gcd, coefficients);
    });
    expectInvalid([&] {
        Polynomial gcd;
        std::vector<Polynomial> coefficients;
        Polynomial::multiBezoutBoundedToOne(
            {one, Polynomial::fromSet({mpz_class(2)}, mpz_class(103))}, gcd, coefficients);
    });

    std::cout << "  ✓ Bounded multi-Bézout tests passed" << std::endl;
}

// Run all tests
int main() {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Running Polynomial Tests" << std::endl;
    std::cout << "========================================\n" << std::endl;

    try {
        testConstruction();
        testFromSet();
        testArithmetic();
        testDivision();
        testGCD();
        testExtendedGCD();
        testMultiBezout();
        testMultiGcdLcm();
        testVietasFormulas();
        testModularArithmetic();
        testMonic();
        testMultiBezoutBoundedToOne();

        std::cout << "\n========================================" << std::endl;
        std::cout << "✓ All Polynomial tests PASSED!" << std::endl;
        std::cout << "========================================\n" << std::endl;

        return 0;
    } catch (const std::exception& e) {
        std::cerr << "\n✗ Test FAILED: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "\n✗ Test FAILED with unknown exception" << std::endl;
        return 1;
    }
}
