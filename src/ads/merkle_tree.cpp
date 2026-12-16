#include "ads/merkle_tree.h"

#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace ads_vso {
namespace ads {

namespace {

mpz_class normalize(const mpz_class& value, const mpz_class& modulus) {
    mpz_class result = value % modulus;
    if (result < 0) {
        result += modulus;
    }
    return result;
}

size_t parentId(size_t node_id) {
    return (node_id - 1) / 2;
}

size_t siblingId(size_t node_id) {
    return (node_id % 2 == 0) ? node_id - 1 : node_id + 1;
}

} // namespace

TreeTopology TreeTopology::fromNumSets(size_t m) {
    if (m < 2) {
        throw std::invalid_argument("Full ADS topology requires at least two real sets");
    }

    const size_t max_value = std::numeric_limits<size_t>::max();
    size_t leaves = 1;
    size_t depth = 0;
    while (leaves < m) {
        if (leaves > max_value / 2) {
            throw std::invalid_argument("Padded tree leaf count is not representable");
        }
        leaves *= 2;
        ++depth;
    }
    if (leaves > max_value / 2 + max_value % 2) {
        throw std::invalid_argument("Padded tree node count is not representable");
    }

    // Compute 2M-1 without relying on unsigned wrap at the largest
    // representable power-of-two leaf count.
    return TreeTopology{m, leaves, depth, 2, 2 * (leaves - 1) + 1};
}

TreeNode::TreeNode(size_t node_id,
                   size_t node_level,
                   bool leaf,
                   size_t index,
                   const std::vector<mpz_class>& elements,
                   const core::Polynomial& polynomial,
                   const core::GroupElement& node_digest,
                   const mpz_class& node_digest_hash,
                   const core::GroupElement& acc_value)
    : id(node_id),
      level(node_level),
      digest(node_digest),
      digest_hash(node_digest_hash),
      is_leaf(leaf),
      set_index(index),
      set_elements(elements),
      accumulator(acc_value),
      poly(polynomial) {}

MerkleTree::MerkleTree(const core::PolyAccumulator* acc, size_t branching_factor)
    : accumulator(acc) {
    if (accumulator == nullptr || !accumulator->isSetup()) {
        throw std::invalid_argument("MerkleTree requires a set-up accumulator");
    }
    if (branching_factor != 2) {
        throw std::invalid_argument("MerkleTree supports only binary branching");
    }
    topology.branching_factor = 2;
}

MerkleTree::MerkleTree(MerkleTree&& other) noexcept
    : root(std::move(other.root)),
      nodes(std::move(other.nodes)),
      leaves(std::move(other.leaves)),
      accumulator(other.accumulator),
      topology(other.topology),
      modulus(std::move(other.modulus)) {
    other.accumulator = nullptr;
}

MerkleTree& MerkleTree::operator=(MerkleTree&& other) noexcept {
    if (this != &other) {
        root = std::move(other.root);
        nodes = std::move(other.nodes);
        leaves = std::move(other.leaves);
        accumulator = other.accumulator;
        topology = other.topology;
        modulus = std::move(other.modulus);
        other.accumulator = nullptr;
    }
    return *this;
}

void MerkleTree::buildFromSets(const std::vector<std::vector<mpz_class>>& sets,
                               const mpz_class& mod,
                               const mpz_class& alpha) {
    if (accumulator == nullptr || !accumulator->isSetup()) {
        throw std::runtime_error("MerkleTree accumulator is not set up");
    }
    if (sets.size() < 2) {
        throw std::invalid_argument("Full ADS tree requires at least two real sets");
    }

    const mpz_class r = accumulator->getParams()->getGroupOrder();
    if (mod != r) {
        throw std::invalid_argument("MerkleTree polynomial modulus must equal the scalar group order");
    }

    size_t max_cardinality = 0;
    for (const auto& set : sets) {
        max_cardinality = std::max(max_cardinality, set.size());
    }
    if (accumulator->getMaxDegree() < std::max<size_t>(2, max_cardinality + 1)) {
        throw std::invalid_argument("Accumulator degree capacity is too small for full ADS setup");
    }

    topology = TreeTopology::fromNumSets(sets.size());
    modulus = r;
    nodes.assign(topology.total_nodes, nullptr);
    leaves.assign(topology.num_leaves, nullptr);

    const mpz_class alpha_normalized = normalize(alpha, r);
    const core::GroupElement g = accumulator->getParams()->getG1Generator();
    std::set<mpz_class> forbidden_residues;
    for (size_t i = 1; i <= topology.num_sets; ++i) {
        forbidden_residues.insert(normalize(
            -mpz_class(static_cast<unsigned long>(i)), r));
    }

    for (size_t k = 0; k < topology.num_leaves; ++k) {
        const size_t node_id = topology.num_leaves - 1 + k;
        const mpz_class position = mpz_class(static_cast<unsigned long>(k + 1));
        std::vector<mpz_class> original_elements;
        std::vector<mpz_class> canonical_elements;

        if (k < topology.num_sets) {
            original_elements = sets[k];
            canonical_elements.reserve(sets[k].size());
            std::set<mpz_class> seen;
            for (const auto& element : sets[k]) {
                const mpz_class canonical = normalize(element, r);
                if (!seen.insert(canonical).second) {
                    throw std::invalid_argument("A real set contains duplicate scalar residues");
                }
                if (forbidden_residues.find(canonical) != forbidden_residues.end()) {
                    throw std::invalid_argument("A real set contains a forbidden ADS encoding residue");
                }
                canonical_elements.push_back(canonical);
            }
        }

        const core::Polynomial polynomial =
            k < topology.num_sets
                ? core::Polynomial::fromSet(canonical_elements, r)
                : core::Polynomial::constant(1, r);
        const core::GroupElement acc_value = accumulator->accumulate(polynomial);
        const core::GroupElement digest =
            acc_value.pow(normalize(alpha_normalized + position, r));
        const mpz_class digest_hash = core::hashToField(digest, r);

        auto leaf = std::make_shared<TreeNode>(node_id, 0, true, k,
                                               original_elements, polynomial, digest,
                                               digest_hash, acc_value);
        nodes[node_id] = leaf;
        leaves[k] = std::move(leaf);
    }

    for (size_t parent = topology.num_leaves - 1; parent-- > 0;) {
        const size_t left_id = 2 * parent + 1;
        const size_t right_id = left_id + 1;
        const auto& left = nodes[left_id];
        const auto& right = nodes[right_id];
        const mpz_class left_factor = normalize(alpha_normalized + left->digest_hash, r);
        const mpz_class right_factor = normalize(alpha_normalized + right->digest_hash, r);
        const core::GroupElement digest = g.pow((left_factor * right_factor) % r);
        const mpz_class digest_hash = core::hashToField(digest, r);
        const core::Polynomial unused_poly = core::Polynomial::zero(r);
        auto internal = std::make_shared<TreeNode>(parent, left->level + 1, false, 0,
                                                   std::vector<mpz_class>{}, unused_poly,
                                                   digest, digest_hash, g);
        internal->children = {left, right};
        left->parent = internal;
        right->parent = internal;
        nodes[parent] = std::move(internal);
    }

    root = nodes[0];
}

const core::GroupElement& MerkleTree::getRootDigest() const {
    if (!root) {
        throw std::runtime_error("MerkleTree has not been built");
    }
    return root->digest;
}

std::shared_ptr<TreeNode> MerkleTree::getNode(size_t id) const {
    if (!root || id >= nodes.size()) {
        throw std::out_of_range("MerkleTree node id is out of range");
    }
    return nodes[id];
}

std::shared_ptr<TreeNode> MerkleTree::getLeaf(size_t index) const {
    if (!root || index >= leaves.size()) {
        throw std::out_of_range("MerkleTree leaf index is out of range");
    }
    return leaves[index];
}

std::vector<size_t> findMpc(const TreeTopology& topology,
                            size_t subtree_root,
                            size_t leaf_id) {
    if (topology.branching_factor != 2 || topology.num_leaves < 2 ||
        topology.total_nodes != 2 * topology.num_leaves - 1 ||
        subtree_root >= topology.total_nodes || leaf_id >= topology.total_nodes ||
        leaf_id < topology.num_leaves - 1) {
        throw std::invalid_argument("Invalid trusted binary tree topology or node id");
    }

    std::vector<size_t> siblings;
    size_t current = leaf_id;
    while (current != subtree_root) {
        if (current == 0) {
            throw std::invalid_argument("Leaf is not a descendant of the requested subtree root");
        }
        siblings.push_back(siblingId(current));
        current = parentId(current);
    }
    return siblings;
}

std::vector<std::vector<int>> extractAllSets(const MerkleTree& tree) {
    if (!tree.isBuilt()) {
        throw std::invalid_argument("Cannot extract sets from an unbuilt MerkleTree");
    }

    const mpz_class int_min(static_cast<long>(std::numeric_limits<int>::min()));
    const mpz_class int_max(static_cast<long>(std::numeric_limits<int>::max()));
    std::vector<std::vector<int>> result;
    result.reserve(tree.getNumSets());

    for (size_t k = 0; k < tree.getNumSets(); ++k) {
        const auto leaf = tree.getLeaf(k);
        std::vector<int> set;
        set.reserve(leaf->set_elements.size());
        for (const auto& value : leaf->set_elements) {
            if (value < int_min || value > int_max) {
                throw std::invalid_argument("Stored tree value does not fit the full-protocol int API");
            }
            set.push_back(static_cast<int>(value.get_si()));
        }
        result.push_back(std::move(set));
    }
    return result;
}

} // namespace ads
} // namespace ads_vso
