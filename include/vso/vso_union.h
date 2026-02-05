#ifndef ADS_VSO_VSO_UNION_H
#define ADS_VSO_VSO_UNION_H

#include "vso/vso_aic.h"
#include "vso/vso_acc_union.h"
#include "ads/merkle_tree.h"
#include <vector>

namespace ads_vso {
namespace vso {

/**
 * @struct VSO_UnionProof
 * @brief Complete VSO union proof (AIC + ACC)
 *
 * FULL PROTOCOL (IMPROVED):
 * 1. AIC: Authenticate which sets are queried
 *    - O(m) witnesses (using Algorithm 5.1)
 *    - Same verification cost as PTT but fewer witnesses to communicate
 *
 * 2. ACC: Verify union correctness
 *    - 2m+3 pairings
 *
 * TOTAL COST:
 * - O(m) witnesses + (2m+3) pairings
 *
 * IMPROVEMENT OVER PTT:
 * - Witnesses: O(m log m) → O(m)
 * - ACC Pairings: N+3m+2 → 2m+3
 */
struct VSO_UnionProof {
    VSO_AICProof aic_proof;           // Authentication proof
    VSO_ACC_UnionProof acc_proof;     // ACC proof

    /**
     * Get total witness count
     */
    size_t totalWitnesses() const {
        return aic_proof.totalWitnesses();
    }

    /**
     * Get total pairing count for ACC verification
     * (AIC pairings not counted as they're the same as PTT)
     */
    size_t accPairings() const {
        return acc_proof.pairingCount();
    }

    /**
     * Get total proof size in bytes
     */
    size_t totalProofSize() const {
        size_t aic_size = aic_proof.totalWitnesses() * 128;  // G1 elements
        return aic_size + acc_proof.pairingCount() * 128;     // Approximate
    }
};

/**
 * @class VSO_Union
 * @brief Complete VSO union protocol
 *
 * PROTOCOL FLOW:
 * 1. Setup: Prover builds Merkle tree from all sets
 * 2. Commit: Prover sends root digest to verifier
 * 3. Query: Verifier requests union of subset of sets
 * 4. Prove:
 *    a) AIC: Generate minimal path cover (O(m) witnesses)
 *    b) ACC: Generate union proof (2m+3 pairings)
 * 5. Verify:
 *    a) Verify AIC: Check authentication using minimal cover
 *    b) Verify ACC: Check union correctness
 *
 * COMPLEXITY (VSO improved):
 * - Proof size: O(m) group elements
 * - Verification: O(m log m) (AIC) + (2m+3) (ACC) pairings
 *
 * KEY IMPROVEMENTS:
 * - Communication: O(m log m) → O(m) witnesses
 * - ACC Verification: N+3m+2 → 2m+3 pairings
 */
class VSO_Union {
public:
    /**
     * @brief Generate complete union proof
     *
     * @param tree Merkle tree containing all sets
     * @param queried_indices Indices of sets to union
     * @param union_result Claimed union result
     * @param params Public parameters
     * @return Complete VSO union proof (2m+3 pairings)
     */
    static VSO_UnionProof prove(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices,
        const std::vector<int>& union_result,
        const ptt::PublicParams& params
    );

    /**
     * @brief Verify complete union proof with full Protocol 5.3 verification
     *
     * Uses Protocol 5.3 AIC verification:
     * - Leaf: e(δi,0, g) ?= e(ai, g^{α+i})
     * - Internal: Verifies hash-based parent construction
     *
     * @param proof Complete union proof
     * @param tree Merkle tree (needed for Protocol 5.3 verification)
     * @param params Public parameters
     * @return true if all pairings verify
     */
    static bool verify(
        const VSO_UnionProof& proof,
        const ads::MerkleTree& tree,
        const ptt::PublicParams& params
    );

private:
    /**
     * Helper: Extract queried sets from tree
     */
    static std::vector<std::vector<int>> extractQueriedSets(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices
    );
};

} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_UNION_H
