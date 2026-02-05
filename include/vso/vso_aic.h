#ifndef ADS_VSO_VSO_AIC_H
#define ADS_VSO_VSO_AIC_H

#include "ptt/ptt_types.h"
#include "ads/merkle_tree.h"
#include <vector>
#include <map>

namespace ads_vso {
namespace vso {

/**
 * @struct VSO_AICProof
 * @brief VSO Authenticated Intersection/Union Check proof (Protocol 5.3)
 *
 * KEY IMPROVEMENT over PTT:
 * - PTT: m separate paths = O(m log m) witnesses
 * - VSO: Uses Algorithm 5.1 (FindMpc) = O(m) witnesses
 *
 * The proof contains:
 * - Minimal path cover (deduplicated node references)
 * - Witness values: ω = g^{α+H(sibling)} for verification
 * - Root digest
 * - Queried indices
 * - Accumulator values for leaf verification
 *
 * VERIFICATION per Protocol 5.3:
 * - Leaf: e(δi,0, g) ?= e(ai, g^{α+i}) where ai = g^{Si(α)}
 * - Internal: e(δi,j, g) ?= e(ωi,j-1, g^{α+H(δi,j-1)})
 *
 * COMMUNICATION COST: O(m) group elements
 */
struct VSO_AICProof {
    ads::MinimalPathCover cover;            // O(m) node references (key improvement)
    std::map<size_t, core::GroupElement> witnesses;  // node_id → ω = g^{α+H(sibling)} for pairing verification
    core::GroupElement root_digest;         // Expected root digest
    std::vector<size_t> queried_indices;    // Which sets are queried
    std::vector<core::GroupElement> accumulators;  // g^{Si(α)} for each queried leaf

    /**
     * @brief Get total number of witnesses
     * Should be O(m) for VSO (vs O(m log m) for PTT)
     */
    size_t totalWitnesses() const {
        return witnesses.size();
    }

    /**
     * @brief Get total pairing operations needed
     * Paper Proposition 4: 2(2^{d+1} - 1) pairings for VSO AIC
     */
    size_t pairingCount(size_t depth) const {
        return 2 * ((1ULL << (depth + 1)) - 1);
    }
};

/**
 * @class VSO_AIC
 * @brief VSO Authenticated Intersection/Union Check protocol
 *
 * IMPROVEMENT over PTT baseline:
 * - Uses Algorithm 5.1 (FindMpc) to deduplicate witnesses
 * - Reduces proof size from O(m log m) to O(m)
 * - Verification complexity unchanged (still need to check m paths)
 *
 * PROTOCOL FLOW:
 * 1. Setup: Prover builds Merkle tree from sets
 * 2. Commit: Prover sends root digest to verifier
 * 3. Query: Verifier requests proof for subset of sets
 * 4. Prove: Prover uses FindMpc to generate O(m) witnesses
 * 5. Verify: Verifier checks paths using minimal cover
 *
 * COMPLEXITY COMPARISON:
 *                      PTT                 VSO (this)
 * Proof size:          O(m log m)         O(m)
 * Verification:        O(m log m)         O(m log m) [same]
 * Communication:       O(m log m)         O(m)
 */
class VSO_AIC {
public:
    /**
     * @brief Generate VSO AIC proof for queried sets
     *
     * KEY OPTIMIZATION: Use Algorithm 5.1 (FindMpc)
     * 1. Get queried leaf nodes
     * 2. Find minimal path cover (deduplicates common ancestors)
     * 3. Return proof with O(m) witnesses
     *
     * COMPLEXITY: O(m) witnesses (vs O(m log m) for PTT)
     *
     * @param tree Merkle tree containing sets
     * @param queried_indices Indices of sets to query
     * @return VSO AIC proof with O(m) witnesses
     */
    static VSO_AICProof prove(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices
    );

    /**
     * @brief Verify VSO AIC proof with full pairing verification (Protocol 5.3)
     *
     * For each queried set, verifies the authentication path using pairings:
     *
     * LEAF VERIFICATION:
     *   e(δi,0, g) ?= e(ai, g^{α+i})
     *   where δi,0 is the leaf digest, ai = g^{Si(α)} is the accumulator
     *
     * INTERNAL NODE VERIFICATION (Protocol 5.3 optimization):
     *   Uses field arithmetic instead of pairings
     *   parent_digest = g^{∏(α + H(child_digest))}
     *
     * PAIRING COUNT: O(m) pairings (only at leaves)
     *
     * @param proof VSO AIC proof to verify
     * @param tree Merkle tree (needed for alpha and tree structure)
     * @param params Public parameters
     * @return true if all pairing equations hold
     */
    static bool verify(
        const VSO_AICProof& proof,
        const ads::MerkleTree& tree,
        const ptt::PublicParams& params
    );

    /**
     * @brief Verify single path using minimal cover
     *
     * Uses witnesses from minimal cover to reconstruct path.
     * Checks that:
     * 1. Path ends at expected root
     * 2. Each level verified using cover nodes
     *
     * @param tree Merkle tree
     * @param leaf_index Index of leaf to verify
     * @param cover Minimal path cover containing witnesses
     * @param expected_root Expected root digest
     * @param params Public parameters
     * @return true if path is valid
     */
    static bool verifySinglePathWithCover(
        const ads::MerkleTree& tree,
        size_t leaf_index,
        const ads::MinimalPathCover& cover,
        const core::GroupElement& expected_root,
        const ptt::PublicParams& params
    );

    /**
     * @brief Count expected witnesses for VSO
     *
     * Utility to demonstrate O(m) complexity.
     * For m queried sets in a tree of n total sets:
     * - PTT: m × log(n) witnesses
     * - VSO: ≈ 2m witnesses (depends on tree structure)
     *
     * @param num_sets Total number of sets (n)
     * @param queried_indices Indices being queried (m)
     * @return Expected witness count: O(m)
     */
    static size_t expectedWitnessCount(
        size_t num_sets,
        const std::vector<size_t>& queried_indices
    );
};

} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_AIC_H
