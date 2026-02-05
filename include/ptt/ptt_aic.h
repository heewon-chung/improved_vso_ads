#ifndef ADS_VSO_PTT_AIC_H
#define ADS_VSO_PTT_AIC_H

#include "ptt/ptt_types.h"
#include "ads/merkle_tree.h"
#include <vector>

namespace ads_vso {
namespace ptt {

/**
 * @struct PTT_AICProof
 * @brief PTT Authenticated Intersection Check proof
 *
 * BASELINE APPROACH (for comparison with VSO):
 * - Provides m separate authentication paths
 * - Each path has depth d
 * - Total witnesses: m × d = O(m log m)
 *
 * VSO IMPROVEMENT:
 * - Uses Algorithm 5.1 (FindMpc) to deduplicate
 * - Total witnesses: O(m)
 *
 * VERIFICATION COST: 2m(d+1) pairings
 * - For each of m paths:
 *   - d+1 levels (leaf to root)
 *   - 2 pairings per level (check parent = product of children)
 */
struct PTT_AICProof {
    std::vector<AuthenticationPath> paths;  // m authentication paths
    core::GroupElement root_digest;         // Expected root digest
    std::vector<size_t> queried_indices;    // Which sets are queried
    std::vector<core::GroupElement> accumulators;  // g^{Si(α)} for each queried leaf

    /**
     * @brief Get total number of witnesses
     * Should be O(m log m) for PTT
     */
    size_t totalWitnesses() const {
        size_t total = 0;
        for (const auto& path : paths) {
            total += path.witnessCount();
        }
        return total;
    }

    /**
     * @brief Get total pairing operations needed
     * Should be 2m(d+1) for PTT
     */
    size_t pairingCount() const {
        if (paths.empty()) return 0;
        size_t m = paths.size();
        size_t d = paths[0].depth();
        return 2 * m * (d + 1);
    }
};

/**
 * @class PTT_AIC
 * @brief PTT Authenticated Intersection Check protocol
 *
 * This is the BASELINE protocol for comparison.
 * Uses naive approach: m separate paths without deduplication.
 *
 * PROTOCOL FLOW:
 * 1. Setup: Prover builds Merkle tree from sets
 * 2. Commit: Prover sends root digest to verifier
 * 3. Query: Verifier requests proof for subset of sets
 * 4. Prove: Prover generates m authentication paths
 * 5. Verify: Verifier checks each path independently
 *
 * COMPLEXITY:
 * - Proof size: O(m log m) group elements
 * - Verification: O(m log m) pairings
 * - Communication: O(m log m) group elements
 */
class PTT_AIC {
public:
    /**
     * @brief Generate AIC proof for queried sets
     *
     * For each queried set index:
     * 1. Get leaf node from Merkle tree
     * 2. Traverse path from leaf to root
     * 3. Collect node digests (delta) and siblings (omega)
     * 4. Package into AuthenticationPath
     *
     * COMPLEXITY: O(m log m) witnesses
     *
     * @param tree Merkle tree containing sets
     * @param queried_indices Indices of sets to query
     * @return PTT AIC proof with m paths
     */
    static PTT_AICProof prove(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices
    );

    /**
     * @brief Verify PTT AIC proof with full pairing verification
     *
     * For each queried set, verifies the authentication path using pairings:
     *
     * LEAF VERIFICATION:
     *   - Polynomial-based tree: e(leaf->digest, g) ?= e(accumulator, g)
     *   - Hash-based tree: e(δi,0, g) ?= e(ai, g^{α+i})
     *
     * INTERNAL NODE VERIFICATION:
     *   - Polynomial-based: Recompute from stored polynomials
     *   - Hash-based: Field arithmetic verification
     *
     * PAIRING COUNT: O(m) pairings for leaf verification
     *
     * @param proof PTT AIC proof to verify
     * @param tree Merkle tree (needed for tree access and alpha if hash-based)
     * @param params Public parameters
     * @return true if all pairing equations hold
     */
    static bool verify(
        const PTT_AICProof& proof,
        const ads::MerkleTree& tree,
        const PublicParams& params
    );

    /**
     * @brief Count witnesses for given query
     *
     * Utility to demonstrate O(m log m) complexity.
     *
     * @param num_sets Total number of sets (n)
     * @param queried_indices Indices being queried (m)
     * @return Expected witness count: m × log(n)
     */
    static size_t expectedWitnessCount(
        size_t num_sets,
        const std::vector<size_t>& queried_indices
    );
};

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_AIC_H
