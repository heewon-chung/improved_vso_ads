#include "ptt/ptt_intersection.h"
#include "vso/vso_intersection.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cassert>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;
using namespace ads_vso::ads;

#define TEST_CASE(name) void name()
#define ASSERT_EQ(a, b) assert((a) == (b))
#define ASSERT_TRUE(x) assert(x)
#define ASSERT_LT(a, b) assert((a) < (b))

TEST_CASE(testPTTFullIntersection) {
    std::cout << "Testing PTT Full Intersection..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> all_sets;
    for (size_t i = 0; i < 8; ++i) {
        std::vector<mpz_class> set;
        set.push_back(mpz_class(1));
        set.push_back(mpz_class(2));
        set.push_back(mpz_class(10 + i));
        all_sets.push_back(set);
    }
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 1, 2, 3};
    std::vector<int> intersection = {1, 2};

    PTT_IntersectionProof ptt_proof = PTT_Intersection::prove(
        tree, queried, intersection, params
    );

    ASSERT_EQ(ptt_proof.aic_proof.queried_indices.size(), 4);
    ASSERT_EQ(ptt_proof.acc_proof.m, 4);

    ASSERT_TRUE(PTT_Intersection::verify(ptt_proof, tree, params));

    std::cout << "  PTT Full Intersection:" << std::endl;
    std::cout << "    AIC witnesses: " << ptt_proof.totalWitnesses() << std::endl;
    std::cout << "    Total pairings: " << ptt_proof.totalPairings() << std::endl;
    std::cout << "  ✓ PTT full intersection test passed" << std::endl;
}

TEST_CASE(testVSOFullIntersection) {
    std::cout << "Testing VSO Full Intersection..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(100, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> all_sets;
    for (size_t i = 0; i < 8; ++i) {
        std::vector<mpz_class> set;
        set.push_back(mpz_class(1));
        set.push_back(mpz_class(2));
        set.push_back(mpz_class(10 + i));
        all_sets.push_back(set);
    }
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 1, 2, 3};
    std::vector<int> intersection = {1, 2};

    VSO_IntersectionProof vso_proof = VSO_Intersection::prove(
        tree, queried, intersection, params
    );

    ASSERT_EQ(vso_proof.aic_proof.queried_indices.size(), 4);
    ASSERT_EQ(vso_proof.acc_proof.m, 4);

    ASSERT_TRUE(VSO_Intersection::verify(vso_proof, tree, params));

    std::cout << "  VSO Full Intersection:" << std::endl;
    std::cout << "    AIC witnesses: " << vso_proof.totalWitnesses() << std::endl;
    std::cout << "    ACC pairings: " << vso_proof.accPairings() << std::endl;
    std::cout << "  ✓ VSO full intersection test passed" << std::endl;
}

TEST_CASE(testPTTvsVSOComparison) {
    std::cout << "Testing PTT vs VSO Full Intersection Comparison..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(200, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    std::cout << "\n=== PTT vs VSO Full Intersection Comparison ===" << std::endl;
    std::cout << std::setw(6) << "n"
              << std::setw(6) << "m"
              << std::setw(12) << "PTT P(ms)"
              << std::setw(12) << "VSO P(ms)"
              << std::setw(10) << "P Spd"
              << std::setw(12) << "PTT V(ms)"
              << std::setw(12) << "VSO V(ms)"
              << std::setw(10) << "V Spd"
              << std::setw(12) << "PTT AccPair"
              << std::setw(12) << "VSO AccPair"
              << std::setw(10) << "PTT Wit"
              << std::setw(10) << "VSO Wit" << std::endl;
    std::cout << std::string(132, '-') << std::endl;

    std::vector<std::pair<size_t, size_t>> configs = {
        {8, 4},
        {16, 8},
        {32, 16}
    };

    for (auto [n, m] : configs) {
        std::vector<std::vector<mpz_class>> all_sets;
        for (size_t i = 0; i < n; ++i) {
            std::vector<mpz_class> set;
            set.push_back(mpz_class(1));
            set.push_back(mpz_class(2));
            set.push_back(mpz_class(10 + i));
            all_sets.push_back(set);
        }

        MerkleTree ptt_tree(&accumulator);
        ptt_tree.buildFromSetsPTT(all_sets, modulus, alpha);

        MerkleTree vso_tree(&accumulator);
        vso_tree.buildFromSets(all_sets, modulus, alpha);

        std::vector<size_t> queried;
        for (size_t i = 0; i < m; ++i) {
            queried.push_back(i);
        }
        std::vector<int> intersection = {1, 2};

        auto start = std::chrono::high_resolution_clock::now();
        PTT_IntersectionProof ptt_proof = PTT_Intersection::prove(
            ptt_tree, queried, intersection, params
        );
        auto end = std::chrono::high_resolution_clock::now();
        double ptt_prove_ms = std::chrono::duration<double, std::milli>(end - start).count();

        start = std::chrono::high_resolution_clock::now();
        VSO_IntersectionProof vso_proof = VSO_Intersection::prove(
            vso_tree, queried, intersection, params
        );
        end = std::chrono::high_resolution_clock::now();
        double vso_prove_ms = std::chrono::duration<double, std::milli>(end - start).count();

        start = std::chrono::high_resolution_clock::now();
        bool ptt_valid = PTT_Intersection::verify(ptt_proof, ptt_tree, params);
        end = std::chrono::high_resolution_clock::now();
        double ptt_verify_ms = std::chrono::duration<double, std::milli>(end - start).count();
        ASSERT_TRUE(ptt_valid);

        start = std::chrono::high_resolution_clock::now();
        bool vso_valid = VSO_Intersection::verify(vso_proof, vso_tree, params);
        end = std::chrono::high_resolution_clock::now();
        double vso_verify_ms = std::chrono::duration<double, std::milli>(end - start).count();
        ASSERT_TRUE(vso_valid);

        double prove_speedup = ptt_prove_ms / vso_prove_ms;
        double verify_speedup = ptt_verify_ms / vso_verify_ms;

        std::cout << std::fixed << std::setprecision(2);
        std::cout << std::setw(6) << n
                  << std::setw(6) << m
                  << std::setw(12) << ptt_prove_ms
                  << std::setw(12) << vso_prove_ms
                  << std::setw(9) << prove_speedup << "x"
                  << std::setw(12) << ptt_verify_ms
                  << std::setw(12) << vso_verify_ms
                  << std::setw(9) << verify_speedup << "x"
                  << std::setw(12) << ptt_proof.acc_proof.pairingCount()
                  << std::setw(12) << vso_proof.accPairings()
                  << std::setw(10) << ptt_proof.totalWitnesses()
                  << std::setw(10) << vso_proof.totalWitnesses() << std::endl;

        ASSERT_LT(vso_proof.totalWitnesses(), ptt_proof.totalWitnesses());
        ASSERT_LT(vso_proof.accPairings(), ptt_proof.acc_proof.pairingCount());
    }

    std::cout << "\n  ✓ PTT vs VSO comparison test passed" << std::endl;
}

TEST_CASE(testScalability) {
    std::cout << "Testing Full Intersection Scalability..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(300, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    size_t n = 64;
    size_t m = 32;

    MerkleTree tree(&accumulator);
    std::vector<std::vector<mpz_class>> all_sets;
    for (size_t i = 0; i < n; ++i) {
        std::vector<mpz_class> set;
        set.push_back(mpz_class(1));
        set.push_back(mpz_class(2));
        set.push_back(mpz_class(3));
        set.push_back(mpz_class(10 + i));
        all_sets.push_back(set);
    }
    tree.buildFromSetsPTT(all_sets, modulus, alpha);

    std::vector<size_t> queried;
    for (size_t i = 0; i < m; ++i) {
        queried.push_back(i * 2);
    }
    std::vector<int> intersection = {1, 2, 3};

    PTT_IntersectionProof ptt_proof = PTT_Intersection::prove(
        tree, queried, intersection, params
    );
    VSO_IntersectionProof vso_proof = VSO_Intersection::prove(
        tree, queried, intersection, params
    );

    ASSERT_TRUE(PTT_Intersection::verify(ptt_proof, tree, params));
    ASSERT_TRUE(VSO_Intersection::verify(vso_proof, tree, params));

    std::cout << "  Scalability test (n=" << n << ", m=" << m << "):" << std::endl;
    std::cout << "    PTT witnesses: " << ptt_proof.totalWitnesses() << std::endl;
    std::cout << "    VSO witnesses: " << vso_proof.totalWitnesses() << std::endl;
    std::cout << "    Witness reduction: "
              << (float)ptt_proof.totalWitnesses() / (float)vso_proof.totalWitnesses()
              << "x" << std::endl;
    std::cout << "    PTT ACC pairings: " << ptt_proof.acc_proof.pairingCount() << std::endl;
    std::cout << "    VSO ACC pairings: " << vso_proof.accPairings() << std::endl;
    std::cout << "    ACC pairing reduction: "
              << (float)ptt_proof.acc_proof.pairingCount() / (float)vso_proof.accPairings()
              << "x" << std::endl;

    std::cout << "  ✓ Scalability test passed" << std::endl;
}

int main() {
    std::cout << "=== Full Intersection Protocol Tests ===" << std::endl;
    std::cout << std::endl;

    testPTTFullIntersection();
    testVSOFullIntersection();
    testPTTvsVSOComparison();
    testScalability();

    std::cout << std::endl;
    std::cout << "=== All Full Intersection Tests Passed ===" << std::endl;
    return 0;
}
