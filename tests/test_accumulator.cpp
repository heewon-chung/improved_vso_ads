#include "core/accumulator.h"
#include <iostream>
#include <cassert>
#include <stdexcept>

using namespace ads_vso::core;

// Simple test framework
#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_FALSE(x) assert(!(x))

// Test accumulator setup
TEST_CASE(testAccumulatorSetup) {
    std::cout << "Testing accumulator setup..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    ASSERT_FALSE(acc.isSetup());

    // Setup with max degree 10
    mpz_class alpha = 12345;
    acc.setup(10, alpha);

    ASSERT_TRUE(acc.isSetup());
    ASSERT_EQ(acc.getMaxDegree(), 10);
    ASSERT_EQ(acc.getPublicParams().size(), 11);  // 0..10 inclusive

    std::cout << "  ✓ Accumulator setup test passed" << std::endl;
}

// Test polynomial accumulation
TEST_CASE(testPolynomialAccumulation) {
    std::cout << "Testing polynomial accumulation..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    mpz_class alpha = 7;
    acc.setup(10, alpha);

    mpz_class group_order = params.getGroupOrder();

    // Test P(x) = 3 + 2x + 5x²
    // P(α) = 3 + 2·7 + 5·49 = 3 + 14 + 245 = 262
    std::vector<mpz_class> coeffs = {3, 2, 5};
    Polynomial poly = Polynomial::fromCoeffs(coeffs, group_order);

    GroupElement acc_result = acc.accumulate(poly);

    // Verify: should equal g^{262}
    mpz_class expected_exp = 262;
    GroupElement g = params.getG1Generator();
    GroupElement expected = g.pow(expected_exp);

    ASSERT_TRUE(acc_result == expected);

    std::cout << "  ✓ Polynomial accumulation test passed" << std::endl;
}

// Test set accumulation
TEST_CASE(testSetAccumulation) {
    std::cout << "Testing set accumulation..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    mpz_class alpha = 11;
    acc.setup(10, alpha);

    mpz_class group_order = params.getGroupOrder();

    // Test S = {1, 2, 3}
    // S(x) = (x-1)(x-2)(x-3) = x³ - 6x² + 11x - 6
    // S(α) = 11³ - 6·11² + 11·11 - 6 = 1331 - 726 + 121 - 6 = 720
    std::vector<mpz_class> set = {1, 2, 3};

    GroupElement acc_result = acc.accumulateSet(set, group_order);

    // Verify
    mpz_class expected_exp = 720;
    GroupElement g = params.getG1Generator();
    GroupElement expected = g.pow(expected_exp % group_order);

    ASSERT_TRUE(acc_result == expected);

    std::cout << "  ✓ Set accumulation test passed" << std::endl;
}

// Test public accumulation (without accumulator instance)
TEST_CASE(testPublicAccumulation) {
    std::cout << "Testing public accumulation..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    mpz_class alpha = 13;
    acc.setup(10, alpha);

    mpz_class group_order = params.getGroupOrder();

    // Test P(x) = 1 + x + x²
    std::vector<mpz_class> coeffs = {1, 1, 1};
    Polynomial poly = Polynomial::fromCoeffs(coeffs, group_order);

    // Accumulate using instance method
    GroupElement result1 = acc.accumulate(poly);

    // Accumulate using public static method
    GroupElement result2 = PolyAccumulator::accumulatePublic(
        poly, acc.getPublicParams(), group_order, &params
    );

    // Should be equal
    ASSERT_TRUE(result1 == result2);

    std::cout << "  ✓ Public accumulation test passed" << std::endl;
}

// Protocol commitments must use the scalar group order r, not an unrelated
// field modulus supplied by a caller.
TEST_CASE(testScalarModulusEnforced) {
    std::cout << "Testing scalar modulus enforcement..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);
    acc.setup(4, mpz_class(13));

    const Polynomial wrong_modulus = Polynomial::constant(1, 17);
    bool rejected = false;
    try {
        (void)acc.accumulate(wrong_modulus);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    ASSERT_TRUE(rejected);

    rejected = false;
    try {
        (void)PolyAccumulator::accumulatePublic(
            wrong_modulus, acc.getPublicParams(), params.getGroupOrder(), &params);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    ASSERT_TRUE(rejected);

    std::cout << "  ✓ Scalar modulus enforcement test passed" << std::endl;
}

// Test pairing verification
TEST_CASE(testPairingVerification) {
    std::cout << "Testing pairing verification..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    mpz_class alpha = 17;
    acc.setup(10, alpha);

    GroupElement g = params.getG1Generator();
    mpz_class a = 5;
    mpz_class b = 7;

    GroupElement g_a = g.pow(a);
    GroupElement g_b = g.pow(b);
    GroupElement g_ab = g.pow(a * b);

    // Test: e(g^a, g^b) == e(g, g^{ab})
    ASSERT_TRUE(acc.verifyPairing(g_a, g_b, g, g_ab));

    // Test: e(g^a, g^b) != e(g, g)
    ASSERT_FALSE(acc.verifyPairing(g_a, g_b, g, g));

    std::cout << "  ✓ Pairing verification test passed" << std::endl;
}

// Test multi-exponentiation
TEST_CASE(testMultiExponentiation) {
    std::cout << "Testing multi-exponentiation..." << std::endl;

    PairingParams params(160, 512);
    mpz_class group_order = params.getGroupOrder();

    GroupElement g = params.getG1Generator();

    // Compute g^2 * g^3 * g^5 = g^10 using multi-exp
    std::vector<GroupElement> bases = {g, g, g};
    std::vector<mpz_class> exps = {2, 3, 5};

    GroupElement result = PolyAccumulator::multiExp(bases, exps, group_order);
    GroupElement expected = g.pow(10);

    ASSERT_TRUE(result == expected);

    // Test with different bases
    GroupElement g2 = g.pow(2);
    GroupElement g3 = g.pow(3);

    // Compute g^5 * (g^2)^3 * (g^3)^2 = g^5 * g^6 * g^6 = g^17
    std::vector<GroupElement> bases2 = {g, g2, g3};
    std::vector<mpz_class> exps2 = {5, 3, 2};

    GroupElement result2 = PolyAccumulator::multiExp(bases2, exps2, group_order);
    GroupElement expected2 = g.pow(17);

    ASSERT_TRUE(result2 == expected2);

    std::cout << "  ✓ Multi-exponentiation test passed" << std::endl;
}

// Test accumulator with zero polynomial
TEST_CASE(testZeroPolynomial) {
    std::cout << "Testing zero polynomial accumulation..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    acc.setup(10, mpz_class(7));

    mpz_class group_order = params.getGroupOrder();

    // Zero polynomial
    std::vector<mpz_class> coeffs = {0};
    Polynomial poly = Polynomial::fromCoeffs(coeffs, group_order);

    GroupElement result = acc.accumulate(poly);

    // Should be identity
    ASSERT_TRUE(result.isIdentity());

    std::cout << "  ✓ Zero polynomial test passed" << std::endl;
}

// Test accumulator consistency across multiple operations
TEST_CASE(testAccumulatorConsistency) {
    std::cout << "Testing accumulator consistency..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    mpz_class alpha = 19;
    acc.setup(20, alpha);

    mpz_class group_order = params.getGroupOrder();

    // Test: acc(P + Q) = acc(P) * acc(Q) when polynomials are small enough
    // P(x) = 1 + x
    std::vector<mpz_class> p_coeffs = {1, 1};
    Polynomial P = Polynomial::fromCoeffs(p_coeffs, group_order);

    // Q(x) = 2 + 3x
    std::vector<mpz_class> q_coeffs = {2, 3};
    Polynomial Q = Polynomial::fromCoeffs(q_coeffs, group_order);

    // P + Q = 3 + 4x
    Polynomial P_plus_Q = P + Q;

    GroupElement acc_P = acc.accumulate(P);
    GroupElement acc_Q = acc.accumulate(Q);
    GroupElement acc_P_plus_Q = acc.accumulate(P_plus_Q);

    // Property: g^{P(α) + Q(α)} = g^{P(α)} * g^{Q(α)}
    GroupElement product = acc_P * acc_Q;
    ASSERT_TRUE(acc_P_plus_Q == product);

    std::cout << "  ✓ Accumulator consistency test passed" << std::endl;
}

// Test VSO-style protocol simulation
TEST_CASE(testVSOProtocolSimulation) {
    std::cout << "Testing VSO protocol simulation..." << std::endl;

    PairingParams params(160, 512);
    PolyAccumulator acc(&params);

    mpz_class alpha = 23;
    acc.setup(20, alpha);

    mpz_class group_order = params.getGroupOrder();

    // Simulate: Prover commits to set S₁ = {1, 2, 3}
    std::vector<mpz_class> S1 = {1, 2, 3};
    GroupElement a1 = acc.accumulateSet(S1, group_order);

    // Prover commits to set S₂ = {2, 3, 4}
    std::vector<mpz_class> S2 = {2, 3, 4};
    GroupElement a2 = acc.accumulateSet(S2, group_order);

    // Intersection I = {2, 3}
    std::vector<mpz_class> I = {2, 3};
    Polynomial I_poly = Polynomial::fromSet(I, group_order);
    GroupElement g_I = acc.accumulate(I_poly);

    // For each set, compute quotient: Sᵢ / I
    // S₁ / I = (x-1)(x-2)(x-3) / (x-2)(x-3) = (x-1)
    std::vector<mpz_class> S1_minus_I = {1};
    Polynomial F1 = Polynomial::fromSet(S1_minus_I, group_order);
    GroupElement omega1 = acc.accumulate(F1);

    // S₂ / I = (x-2)(x-3)(x-4) / (x-2)(x-3) = (x-4)
    std::vector<mpz_class> S2_minus_I = {4};
    Polynomial F2 = Polynomial::fromSet(S2_minus_I, group_order);
    GroupElement omega2 = acc.accumulate(F2);

    // Verify: e(a1, g) == e(g_I, omega1)
    GroupElement g = params.getG1Generator();
    ASSERT_TRUE(acc.verifyPairing(a1, g, g_I, omega1));

    // Verify: e(a2, g) == e(g_I, omega2)
    ASSERT_TRUE(acc.verifyPairing(a2, g, g_I, omega2));

    std::cout << "  ✓ VSO protocol simulation test passed" << std::endl;
}

// Run all tests
int main() {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Running Accumulator Tests" << std::endl;
    std::cout << "========================================\n" << std::endl;

    try {
        testAccumulatorSetup();
        testPolynomialAccumulation();
        testSetAccumulation();
        testPublicAccumulation();
        testScalarModulusEnforced();
        testPairingVerification();
        testMultiExponentiation();
        testZeroPolynomial();
        testAccumulatorConsistency();
        testVSOProtocolSimulation();

        std::cout << "\n========================================" << std::endl;
        std::cout << "✓ All Accumulator tests PASSED!" << std::endl;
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
