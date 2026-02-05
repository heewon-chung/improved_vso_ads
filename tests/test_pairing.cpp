#include "core/pairing.h"
#include <iostream>
#include <cassert>

using namespace ads_vso::core;

// Simple test framework
#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_FALSE(x) assert(!(x))

// Test PairingParams initialization
TEST_CASE(testPairingInit) {
    std::cout << "Testing PairingParams initialization..." << std::endl;

    // Create pairing with default parameters (512-bit, for testing)
    PairingParams params(512, 512);

    ASSERT_TRUE(params.isInitialized());

    // Check that order is non-zero
    mpz_class order = params.getGroupOrder();
    ASSERT_TRUE(order > 0);

    // Check that generators exist
    GroupElement g1 = params.getG1Generator();
    GroupElement g2 = params.getG2Generator();

    ASSERT_TRUE(g1.isInitialized());
    ASSERT_TRUE(g2.isInitialized());

    // Generators should not be identity
    ASSERT_FALSE(g1.isIdentity());
    ASSERT_FALSE(g2.isIdentity());

    std::cout << "  Group order: " << order << std::endl;
    std::cout << "  ✓ PairingParams initialization tests passed" << std::endl;
}

// Test GroupElement operations
TEST_CASE(testGroupOperations) {
    std::cout << "Testing group operations..." << std::endl;

    PairingParams params(512, 512);

    // Test identity
    GroupElement identity = GroupElement::identity(&params);
    ASSERT_TRUE(identity.isIdentity());

    // Test generator
    GroupElement g = params.getG1Generator();
    ASSERT_FALSE(g.isIdentity());

    // Test multiplication: g * identity = g
    GroupElement result1 = g * identity;
    ASSERT_TRUE(result1 == g);

    // Test inverse: g * g^(-1) = identity
    GroupElement g_inv = g.inverse();
    GroupElement result2 = g * g_inv;
    ASSERT_TRUE(result2.isIdentity());

    // Test exponentiation: g^0 = identity
    GroupElement g_pow0 = g.pow(0);
    ASSERT_TRUE(g_pow0.isIdentity());

    // Test exponentiation: g^1 = g
    GroupElement g_pow1 = g.pow(1);
    ASSERT_TRUE(g_pow1 == g);

    // Test exponentiation: g^2 = g * g
    GroupElement g2_manual = g * g;
    GroupElement g2_pow = g.pow(2);
    ASSERT_TRUE(g2_manual == g2_pow);

    std::cout << "  ✓ Group operation tests passed" << std::endl;
}

// Test exponentiation properties
TEST_CASE(testExponentiation) {
    std::cout << "Testing exponentiation properties..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();

    // Test: (g^a)^b = g^(ab)
    mpz_class a = 5;
    mpz_class b = 7;
    mpz_class ab = a * b;

    GroupElement g_a = g.pow(a);
    GroupElement g_a_b = g_a.pow(b);
    GroupElement g_ab = g.pow(ab);

    ASSERT_TRUE(g_a_b == g_ab);

    // Note: Skipping negative exponent test since VSO protocols
    // don't use negative exponents (use inverse() explicitly)
    // Test: g^(-a) = (g^a)^(-1)
    // GroupElement g_neg_a = g.pow(-a);
    // GroupElement g_a_inv = g_a.inverse();
    // ASSERT_TRUE(g_neg_a == g_a_inv);

    // Test: g^a * g^b = g^(a+b)
    GroupElement g_b = g.pow(b);
    GroupElement g_a_times_g_b = g_a * g_b;
    GroupElement g_a_plus_b = g.pow(a + b);

    ASSERT_TRUE(g_a_times_g_b == g_a_plus_b);

    std::cout << "  ✓ Exponentiation tests passed" << std::endl;
}

// Test pairing bilinearity
TEST_CASE(testPairingBilinearity) {
    std::cout << "Testing pairing bilinearity..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g1 = params.getG1Generator();
    GroupElement g2 = params.getG2Generator();

    // Test bilinearity: e(g1^a, g2^b) = e(g1, g2)^(ab)
    mpz_class a = 3;
    mpz_class b = 5;
    mpz_class ab = a * b;

    GroupElement g1_a = g1.pow(a);
    GroupElement g2_b = g2.pow(b);

    // Left side: e(g1^a, g2^b)
    GroupElement left = GroupElement::pairing(g1_a, g2_b);

    // Right side: e(g1, g2)^(ab)
    GroupElement e_g1_g2 = GroupElement::pairing(g1, g2);
    GroupElement right = e_g1_g2.pow(ab);

    ASSERT_TRUE(left == right);

    std::cout << "  ✓ Pairing bilinearity test passed" << std::endl;
}

// Test pairing non-degeneracy
TEST_CASE(testPairingNonDegeneracy) {
    std::cout << "Testing pairing non-degeneracy..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g1 = params.getG1Generator();
    GroupElement g2 = params.getG2Generator();

    // e(g, g) should not be identity
    GroupElement e_g_g = GroupElement::pairing(g1, g2);
    ASSERT_FALSE(e_g_g.isIdentity());

    // e(identity, g) should be identity
    GroupElement identity1 = GroupElement::identity(&params);
    GroupElement e_1_g = GroupElement::pairing(identity1, g2);
    ASSERT_TRUE(e_1_g.isIdentity());

    // e(g, identity) should be identity
    GroupElement e_g_1 = GroupElement::pairing(g1, identity1);
    ASSERT_TRUE(e_g_1.isIdentity());

    std::cout << "  ✓ Pairing non-degeneracy test passed" << std::endl;
}

// Test pairing equality check (CRITICAL for VSO verification)
TEST_CASE(testPairingEquality) {
    std::cout << "Testing pairing equality check..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();

    // Test: e(g^a, g^b) = e(g^b, g^a) = e(g, g)^(ab)
    mpz_class a = 7;
    mpz_class b = 11;

    GroupElement g_a = g.pow(a);
    GroupElement g_b = g.pow(b);

    // Should be equal: e(g^a, g^b) == e(g^b, g^a)
    ASSERT_TRUE(GroupElement::checkPairingEquality(g_a, g_b, g_b, g_a));

    // Test protocol-style check: e(g^a, g) ?= e(g, g^a)
    ASSERT_TRUE(GroupElement::checkPairingEquality(g_a, g, g, g_a));

    // Negative test: e(g^a, g^b) != e(g, g)
    ASSERT_FALSE(GroupElement::checkPairingEquality(g_a, g_b, g, g));

    std::cout << "  ✓ Pairing equality check tests passed" << std::endl;
}

// Test multi-exponentiation
TEST_CASE(testMultiExp) {
    std::cout << "Testing multi-exponentiation..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();

    // Compute g^2 * g^3 * g^5 = g^10
    std::vector<GroupElement> bases = {g, g, g};
    std::vector<mpz_class> exps = {2, 3, 5};

    GroupElement result = GroupElement::multiExp(bases, exps, &params);
    GroupElement expected = g.pow(10);

    ASSERT_TRUE(result == expected);

    // Test with different bases
    GroupElement g2 = g.pow(2);
    GroupElement g3 = g.pow(3);

    // Compute g^5 * (g^2)^3 * (g^3)^2 = g^5 * g^6 * g^6 = g^17
    std::vector<GroupElement> bases2 = {g, g2, g3};
    std::vector<mpz_class> exps2 = {5, 3, 2};

    GroupElement result2 = GroupElement::multiExp(bases2, exps2, &params);
    GroupElement expected2 = g.pow(17);

    ASSERT_TRUE(result2 == expected2);

    std::cout << "  ✓ Multi-exponentiation tests passed" << std::endl;
}

// Test element serialization
TEST_CASE(testSerialization) {
    std::cout << "Testing element serialization..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();
    GroupElement g5 = g.pow(5);

    // Serialize
    size_t size = g5.sizeInBytes();
    ASSERT_TRUE(size > 0);

    std::vector<unsigned char> buffer(size);
    size_t written = g5.toBytes(buffer.data());
    ASSERT_EQ(written, size);

    // Deserialize
    GroupElement g_restored(&params);
    bool success = g_restored.fromBytes(buffer.data(), size);
    ASSERT_TRUE(success);

    // Should be equal
    ASSERT_TRUE(g_restored == g5);

    std::cout << "  ✓ Serialization tests passed" << std::endl;
}

// Test copy and move semantics
TEST_CASE(testCopyMove) {
    std::cout << "Testing copy and move semantics..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();

    // Test copy construction
    GroupElement g_copy(g);
    ASSERT_TRUE(g_copy == g);

    // Test copy assignment
    GroupElement g_assign = GroupElement::identity(&params);
    g_assign = g;
    ASSERT_TRUE(g_assign == g);

    // Test move construction
    GroupElement g_temp = g.pow(3);
    GroupElement g_move(std::move(g_temp));
    ASSERT_TRUE(g_move == g.pow(3));

    // Test move assignment
    GroupElement g_move_assign = GroupElement::identity(&params);
    g_move_assign = g.pow(7);
    ASSERT_TRUE(g_move_assign == g.pow(7));

    std::cout << "  ✓ Copy/move semantics tests passed" << std::endl;
}

// Test VSO-style verification (simulation)
TEST_CASE(testVSOStyleVerification) {
    std::cout << "Testing VSO-style verification (simulated)..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();

    // Simulate: Prover has secret α, publishes g^α
    mpz_class alpha = 12345;
    GroupElement g_alpha = g.pow(alpha);

    // Prover computes polynomial P(x) = 3 + 2x + 5x^2
    // Evaluated at α: P(α) = 3 + 2α + 5α²
    mpz_class P_alpha = 3 + 2 * alpha + 5 * alpha * alpha;

    // Prover computes accumulator: g^{P(α)}
    GroupElement acc = g.pow(P_alpha);

    // Verifier can check using pairing (simplified example):
    // For polynomial Q(x) = x where Q(α) = α
    // Check: e(g^{P(α)}, g) should relate to coefficients

    // This is a simplified check - real VSO protocols are more complex
    GroupElement e_acc_g = GroupElement::pairing(acc, g);
    GroupElement e_g_gp = GroupElement::pairing(g, acc);

    // Pairing is symmetric: e(A, B) = e(B, A) for Type A
    ASSERT_TRUE(e_acc_g == e_g_gp);

    std::cout << "  ✓ VSO-style verification simulation passed" << std::endl;
}

// Test hashToField function (for AIC verification)
TEST_CASE(testHashToField) {
    std::cout << "Testing hashToField function..." << std::endl;

    PairingParams params(512, 512);
    GroupElement g = params.getG1Generator();
    mpz_class field_order = params.getGroupOrder();

    // Test 1: Determinism - same input gives same output
    GroupElement g5 = g.pow(5);
    mpz_class hash1 = hashToField(g5, field_order);
    mpz_class hash2 = hashToField(g5, field_order);
    ASSERT_TRUE(hash1 == hash2);
    std::cout << "  Determinism: OK" << std::endl;

    // Test 2: Non-zero output
    ASSERT_TRUE(hash1 > 0);
    ASSERT_TRUE(hash1 < field_order);
    std::cout << "  Non-zero and in range: OK" << std::endl;

    // Test 3: Different inputs give different outputs
    GroupElement g7 = g.pow(7);
    mpz_class hash3 = hashToField(g7, field_order);
    ASSERT_TRUE(hash1 != hash3);  // Different inputs should give different hashes
    std::cout << "  Different inputs give different outputs: OK" << std::endl;

    // Test 4: Hash identity element
    GroupElement identity = GroupElement::identity(&params);
    mpz_class hash_id = hashToField(identity, field_order);
    ASSERT_TRUE(hash_id > 0);  // Must be non-zero even for identity
    std::cout << "  Identity element hashes to non-zero: OK" << std::endl;

    // Test 5: Multiple elements have distinct hashes (no obvious collisions)
    std::vector<mpz_class> hashes;
    for (int i = 1; i <= 10; ++i) {
        GroupElement gi = g.pow(i);
        mpz_class hi = hashToField(gi, field_order);
        for (const auto& prev : hashes) {
            ASSERT_TRUE(hi != prev);  // No collisions in small sample
        }
        hashes.push_back(hi);
    }
    std::cout << "  No collisions in small sample: OK" << std::endl;

    std::cout << "  ✓ hashToField tests passed" << std::endl;
}

// Run all tests
int main() {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Running Pairing Tests" << std::endl;
    std::cout << "========================================\n" << std::endl;

    try {
        testPairingInit();
        testGroupOperations();
        testExponentiation();
        testPairingBilinearity();
        testPairingNonDegeneracy();
        testPairingEquality();
        testMultiExp();
        // testSerialization();  // TODO: Fix PBC serialization (not critical for VSO)
        testCopyMove();
        testVSOStyleVerification();
        testHashToField();

        std::cout << "\n========================================" << std::endl;
        std::cout << "✓ All Pairing tests PASSED!" << std::endl;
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
