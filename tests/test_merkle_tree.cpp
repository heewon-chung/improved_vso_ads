#include "ads/merkle_tree.h"

#include <cassert>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace ads_vso::ads;
using namespace ads_vso::core;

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

MerkleTree buildTree(PolyAccumulator& accumulator,
                     PairingParams& params,
                     const std::vector<std::vector<mpz_class>>& sets,
                     const mpz_class& alpha) {
    MerkleTree tree(&accumulator);
    tree.buildFromSets(sets, params.getGroupOrder(), alpha);
    return tree;
}

void testTopologyAndPadding() {
    const TreeTopology two = TreeTopology::fromNumSets(2);
    const TreeTopology three = TreeTopology::fromNumSets(3);
    const TreeTopology four = TreeTopology::fromNumSets(4);
    const TreeTopology five = TreeTopology::fromNumSets(5);
    assert(two.num_leaves == 2 && two.total_nodes == 3);
    assert(three.num_leaves == 4 && three.total_nodes == 7);
    assert(four.num_leaves == 4 && four.total_nodes == 7);
    assert(five.num_leaves == 8 && five.total_nodes == 15);

    PairingParams params(160, 512);
    PolyAccumulator accumulator(&params);
    accumulator.setup(8, 17);
    MerkleTree tree = buildTree(accumulator, params, {{1}, {2}, {3}}, 17);
    assert(tree.getNumSets() == 3);
    assert(tree.getLeaves().size() == 4);
    assert(tree.getTopology().depth == 2);
    assert(tree.getRoot()->id == 0);
    for (size_t k = 0; k < 4; ++k) {
        assert(tree.getLeaf(k)->id == 3 + k);
        assert(tree.getLeaf(k)->set_index == k);
    }
    assert(tree.getLeaf(3)->set_elements.empty());
    assert(tree.getLeaf(3)->poly == Polynomial::constant(1, params.getGroupOrder()));
    assert(tree.getRoot()->children.size() == 2);
    assert(tree.getNode(1)->children.size() == 2);
    assert(tree.getNode(2)->children.size() == 2);
}

void testDigestEquationsAndIds() {
    PairingParams params(160, 512);
    PolyAccumulator accumulator(&params);
    const mpz_class alpha = 17;
    accumulator.setup(8, alpha);
    MerkleTree tree = buildTree(accumulator, params, {{1, 2}, {3}, {4}}, alpha);
    const mpz_class r = params.getGroupOrder();
    const GroupElement g = params.getG1Generator();

    for (size_t k = 0; k < tree.getLeaves().size(); ++k) {
        const auto leaf = tree.getLeaf(k);
        const GroupElement expected = leaf->accumulator.pow((alpha + k + 1) % r);
        assert(leaf->digest == expected);
    }
    for (size_t parent = 0; parent < tree.getTopology().num_leaves - 1; ++parent) {
        const auto left = tree.getNode(2 * parent + 1);
        const auto right = tree.getNode(2 * parent + 2);
        const mpz_class exponent = ((alpha + hashToField(left->digest, r)) % r) *
                                   ((alpha + hashToField(right->digest, r)) % r) % r;
        assert(tree.getNode(parent)->digest == g.pow(exponent));
    }
}

void testFindMpcAndInputRules() {
    const TreeTopology topology = TreeTopology::fromNumSets(3);
    assert((findMpc(topology, 0, 3) == std::vector<size_t>{4, 2}));
    assert((findMpc(topology, 2, 5) == std::vector<size_t>{6}));
    assert(findMpc(topology, 3, 3).empty());
    expectInvalid([&] { (void)findMpc(topology, 3, 4); });
    expectInvalid([&] { (void)findMpc(topology, 0, 1); });
    expectInvalid([&] { (void)findMpc(topology, 0, 7); });

    PairingParams params(160, 512);
    PolyAccumulator accumulator(&params);
    accumulator.setup(8, 17);
    const mpz_class r = params.getGroupOrder();
    expectInvalid([&] {
        MerkleTree tree(&accumulator);
        tree.buildFromSets({{r - 1}, {2}}, r, 17);
    });
    expectInvalid([&] {
        MerkleTree tree(&accumulator);
        tree.buildFromSets({{r - 2}, {2}}, r, 17);
    });
    expectInvalid([&] {
        MerkleTree tree(&accumulator);
        tree.buildFromSets({{1, 1}, {2}}, r, 17);
    });
    expectInvalid([&] {
        MerkleTree tree(&accumulator);
        tree.buildFromSets({{1, r + 1}, {2}}, r, 17);
    });
    MerkleTree allowed = buildTree(accumulator, params, {{-3}, {2}}, 17);
    assert(allowed.getNumSets() == 2);
    expectInvalid([&] {
        MerkleTree tree(&accumulator);
        tree.buildFromSets({{1}}, r, 17);
    });
}

void testApplicationExtractionRange() {
    PairingParams params(160, 512);
    PolyAccumulator accumulator(&params);
    accumulator.setup(8, 17);
    const mpz_class too_large = mpz_class(static_cast<long>(std::numeric_limits<int>::max())) + 1;
    MerkleTree tree = buildTree(accumulator, params, {{too_large}, {2}}, 17);
    expectInvalid([&] { (void)extractAllSets(tree); });
}

} // namespace

int main() {
    testTopologyAndPadding();
    testDigestEquationsAndIds();
    testFindMpcAndInputRules();
    testApplicationExtractionRange();
    std::cout << "Merkle tree Group A tests passed\n";
    return 0;
}
