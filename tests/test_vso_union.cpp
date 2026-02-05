#include "vso/vso_union.h"
#include <iostream>
#include <cassert>
#include <set>
#include <algorithm>

using namespace ads_vso::core;
using namespace ads_vso::ptt;
using namespace ads_vso::vso;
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

void testVSOFullUnion() {
    std::cout << "Testing VSO Full Union (2m+3 pairings)..." << std::endl;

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

    std::cout << "  Queried sets: " << queried.size() << std::endl;
    std::cout << "  Union size: " << union_result.size() << std::endl;

    VSO_UnionProof vso_proof = VSO_Union::prove(
        tree, queried, union_result, params
    );

    assert(vso_proof.aic_proof.queried_indices.size() == 4);
    assert(vso_proof.acc_proof.m == 4);

    assert(VSO_Union::verify(vso_proof, tree, params));

    std::cout << "  AIC witnesses: " << vso_proof.totalWitnesses() << std::endl;
    std::cout << "  ACC pairings: " << vso_proof.accPairings() << std::endl;
    std::cout << "  Expected ACC: " << (2 * 4 + 3) << std::endl;
    assert(vso_proof.accPairings() == 2 * 4 + 3);

    std::cout << "  ✓ VSO full union test passed" << std::endl;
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

    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int = {
        {1, 2, 3},
        {2, 3, 4},
        {3, 4, 5}
    };
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 1, 2};
    std::vector<int> wrong_union = {1, 2, 3, 4, 5, 6};

    VSO_UnionProof bad_proof = VSO_Union::prove(
        tree, queried, wrong_union, params
    );
    assert(!VSO_Union::verify(bad_proof, tree, params));

    std::cout << "  ✓ Soundness test passed" << std::endl;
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

    MerkleTree tree(&accumulator);
    std::vector<std::vector<int>> all_sets_int;
    for (size_t i = 0; i < 10; ++i) {
        std::vector<int> set;
        for (int j = 0; j < 10; ++j) {
            set.push_back(static_cast<int>(i * 5 + j));
        }
        all_sets_int.push_back(set);
    }
    std::vector<std::vector<mpz_class>> all_sets = convertToMpz(all_sets_int);
    tree.buildFromSets(all_sets, modulus, alpha);

    std::vector<size_t> queried = {0, 2, 4, 6, 8};
    std::vector<std::vector<int>> queried_sets;
    for (size_t idx : queried) {
        queried_sets.push_back(all_sets_int[idx]);
    }
    std::vector<int> union_result = computeUnion(queried_sets);

    std::cout << "  m = " << queried.size() << std::endl;
    std::cout << "  Union size = " << union_result.size() << std::endl;

    VSO_UnionProof proof = VSO_Union::prove(
        tree, queried, union_result, params
    );
    assert(VSO_Union::verify(proof, tree, params));
    std::cout << "  Pairings: " << proof.accPairings() << std::endl;

    std::cout << "  ✓ Large sets test passed" << std::endl;
}

int main() {
    std::cout << "=== VSO Full Union Tests ===" << std::endl;
    std::cout << "(AIC + ACC Combined)" << std::endl;
    std::cout << std::endl;

    testVSOFullUnion();
    testSoundness();
    testLargeSets();

    std::cout << "\n=== All VSO Full Union Tests Passed ===" << std::endl;

    return 0;
}
