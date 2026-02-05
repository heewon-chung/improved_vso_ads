#include "ptt/ptt_union.h"
#include <iostream>
#include <cassert>
#include <set>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::ads;

std::vector<int> computeUnion(const std::vector<std::vector<int>>& sets) {
    std::set<int> union_set;
    for (const auto& s : sets) {
        for (int elem : s) {
            union_set.insert(elem);
        }
    }
    return std::vector<int>(union_set.begin(), union_set.end());
}

std::vector<std::vector<mpz_class>> convertToMpz(const std::vector<std::vector<int>>& sets) {
    std::vector<std::vector<mpz_class>> result;
    for (const auto& set : sets) {
        std::vector<mpz_class> set_mpz;
        for (int val : set) {
            set_mpz.push_back(mpz_class(val));
        }
        result.push_back(set_mpz);
    }
    return result;
}

void testPTTFullUnion() {
    std::cout << "Testing PTT Full Union (N+3m+2 ACC pairings)..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(200, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5},
        {4, 5, 6},
        {5, 6, 7},
        {6, 7, 8},
        {7, 8, 9},
        {8, 9, 10}
    };
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 1, 2, 3};
    std::vector<std::vector<int>> queried_sets = {
        all_sets_int[0], all_sets_int[1], all_sets_int[2], all_sets_int[3]
    };
    std::vector<int> union_result = computeUnion(queried_sets);

    size_t m = queried.size();
    size_t N = union_result.size();

    std::cout << "  Queried sets: " << m << std::endl;
    std::cout << "  Union size: " << N << std::endl;

    PTT_UnionProof proof = PTT_Union::prove(
        tree, queried, union_result, params
    );

    assert(proof.aic_proof.queried_indices.size() == 4);
    assert(proof.acc_proof.m == 4);

    bool valid = PTT_Union::verify(proof, tree, params);
    assert(valid && "PTT full union verification should succeed");

    std::cout << "  AIC witnesses: " << proof.totalWitnesses() << std::endl;
    size_t acc_pairings = proof.acc_proof.pairingCount();
    size_t expected_acc = N + 3 * m + 2;
    std::cout << "  ACC pairings: " << acc_pairings << std::endl;
    std::cout << "  Expected ACC (N+3m+2): " << expected_acc << std::endl;
    assert(acc_pairings == expected_acc);

    std::cout << "  Total pairings: " << proof.totalPairings() << std::endl;

    std::cout << "  ✓ PTT full union test passed" << std::endl;
}

void testSoundness() {
    std::cout << "\nTesting soundness..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(200, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Use power-of-2 set count (PTT AIC requires balanced binary tree)
    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5},
        {4, 5, 6}
    };
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 1, 2, 3};

    // Prove with correct union first, then tamper with the proof
    std::vector<int> correct_union = {1, 2, 3, 4, 5, 6};
    PTT_UnionProof proof = PTT_Union::prove(
        tree, queried, correct_union, params
    );

    // Verify correct proof passes
    bool valid = PTT_Union::verify(proof, tree, params);
    assert(valid && "Correct union should pass");
    std::cout << "  ✓ Correct proof accepted" << std::endl;

    // Tamper: modify a membership witness
    PTT_UnionProof tampered = proof;
    tampered.acc_proof.membership_witnesses[0] = pairing_params.getG1Generator();
    valid = PTT_Union::verify(tampered, tree, params);
    assert(!valid && "Tampered membership witness should fail");
    std::cout << "  ✓ Tampered membership witness rejected" << std::endl;

    // Tamper: modify an omega_dot witness
    PTT_UnionProof tampered2 = proof;
    tampered2.acc_proof.omega_dot[0] = pairing_params.getG1Generator();
    valid = PTT_Union::verify(tampered2, tree, params);
    assert(!valid && "Tampered omega_dot should fail");
    std::cout << "  ✓ Tampered omega_dot rejected" << std::endl;

    std::cout << "  ✓ All soundness tests passed" << std::endl;
}

void testLargeSets() {
    std::cout << "\nTesting with larger sets..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(500, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Use 8 sets (power of 2) for balanced binary tree
    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int;
    for (size_t i = 0; i < 8; ++i) {
        std::vector<int> set;
        for (int j = 0; j < 10; ++j) {
            set.push_back(static_cast<int>(i * 5 + j));
        }
        all_sets_int.push_back(set);
    }
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 2, 4, 6};
    std::vector<std::vector<int>> queried_sets;
    for (size_t idx : queried) {
        queried_sets.push_back(all_sets_int[idx]);
    }
    std::vector<int> union_result = computeUnion(queried_sets);

    size_t m = queried.size();
    size_t N = union_result.size();

    std::cout << "  m = " << m << std::endl;
    std::cout << "  Union size = " << N << std::endl;

    PTT_UnionProof proof = PTT_Union::prove(
        tree, queried, union_result, params
    );
    bool valid = PTT_Union::verify(proof, tree, params);
    assert(valid && "Large set union should verify");

    size_t acc_pairings = proof.acc_proof.pairingCount();
    size_t expected_acc = N + 3 * m + 2;
    std::cout << "  ACC pairings: " << acc_pairings << " (expected N+3m+2 = " << expected_acc << ")" << std::endl;
    assert(acc_pairings == expected_acc);

    std::cout << "  ✓ Large sets test passed" << std::endl;
}

void testDisjointSets() {
    std::cout << "\nTesting with disjoint sets..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(200, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Use 4 sets (power of 2) for balanced binary tree
    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int = {
        {1, 2, 3},
        {4, 5, 6},
        {7, 8, 9},
        {10, 11, 12}
    };
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 1, 2, 3};
    std::vector<int> union_result = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};

    PTT_UnionProof proof = PTT_Union::prove(
        tree, queried, union_result, params
    );
    bool valid = PTT_Union::verify(proof, tree, params);
    assert(valid && "Disjoint sets union should verify");

    size_t m = queried.size();
    size_t N = union_result.size();
    assert(proof.acc_proof.pairingCount() == N + 3 * m + 2);

    std::cout << "  ✓ Disjoint sets test passed" << std::endl;
}

void testSingleSet() {
    std::cout << "\nTesting with single queried set..." << std::endl;

    PairingParams pairing_params(512, 512);
    PolyAccumulator accumulator(&pairing_params);
    mpz_class alpha("123456789");
    accumulator.setup(200, alpha);

    mpz_class modulus = pairing_params.getGroupOrder();
    GroupElement dummy_root = pairing_params.getG1Generator();
    PublicParams params(&pairing_params, &accumulator, modulus, dummy_root);

    // Use 4 sets (power of 2) for balanced binary tree
    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int = {
        {1, 2, 3},
        {4, 5, 6},
        {7, 8, 9},
        {10, 11, 12}
    };
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    // Query only one set — union is the set itself
    std::vector<size_t> queried = {1};
    std::vector<int> union_result = {4, 5, 6};

    PTT_UnionProof proof = PTT_Union::prove(
        tree, queried, union_result, params
    );
    bool valid = PTT_Union::verify(proof, tree, params);
    assert(valid && "Single set union should verify");

    std::cout << "  ✓ Single set test passed" << std::endl;
}

int main() {
    std::cout << "=== PTT Full Union Tests ===" << std::endl;
    std::cout << "(AIC + ACC Combined)" << std::endl;
    std::cout << std::endl;

    testPTTFullUnion();
    testSoundness();
    testLargeSets();
    testDisjointSets();
    testSingleSet();

    std::cout << "\n=== All PTT Full Union Tests Passed ===" << std::endl;

    return 0;
}
