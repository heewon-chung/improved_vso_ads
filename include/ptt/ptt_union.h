#ifndef ADS_VSO_PTT_UNION_H
#define ADS_VSO_PTT_UNION_H

#include "ptt/ptt_aic.h"
#include "ptt/ptt_acc_union.h"
#include "ads/merkle_tree.h"
#include <vector>

namespace ads_vso {
namespace ptt {

/**
 * @struct PTT_UnionProof
 * @brief Complete PTT union proof (AIC + ACC)
 *
 * FULL PROTOCOL (BASELINE):
 * 1. AIC: Authenticate which sets are queried
 *    - O(m log m) witnesses
 *    - 2m(d+1) pairings for verification
 *
 * 2. ACC: Verify union correctness
 *    - N+3m+2 pairings for verification
 *    - N = size of union
 *
 * TOTAL COST: O(m log m) witnesses + (2m(d+1) + N+3m+2) pairings
 *
 * This is the baseline that VSO will improve:
 * - VSO: O(m) witnesses + (2m+3) pairings
 */
struct PTT_UnionProof {
    PTT_AICProof aic_proof;           // Authentication proof
    PTT_ACC_UnionProof acc_proof;     // Correctness proof

    /**
     * Get total witness count
     */
    size_t totalWitnesses() const {
        return aic_proof.totalWitnesses();
    }

    /**
     * Get total pairing count for verification
     */
    size_t totalPairings() const {
        // AIC pairings + ACC pairings
        return aic_proof.pairingCount() + acc_proof.pairingCount();
    }
};

/**
 * @class PTT_Union
 * @brief Complete PTT union protocol
 *
 * PROTOCOL FLOW:
 * 1. Setup: Prover builds Merkle tree from all sets
 * 2. Commit: Prover sends root digest to verifier
 * 3. Query: Verifier requests union of subset of sets
 * 4. Prove:
 *    a) AIC: Generate m authentication paths (O(m log m) witnesses)
 *    b) ACC: Generate union proof (N+3m+2 pairings)
 * 5. Verify:
 *    a) Verify AIC: Check authentication paths
 *    b) Verify ACC: Check union correctness
 *
 * COMPLEXITY (PTT baseline):
 * - Proof size: O(m log m) group elements
 * - Verification: O(m log m) + N+3m+2 pairings
 */
class PTT_Union {
public:
    /**
     * @brief Generate complete union proof
     *
     * @param tree Merkle tree containing all sets
     * @param queried_indices Indices of sets to union
     * @param union_result Claimed union result
     * @param params Public parameters
     * @return Complete PTT union proof
     */
    static PTT_UnionProof prove(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices,
        const std::vector<int>& union_result,
        const PublicParams& params
    );

    /**
     * @brief Verify complete union proof
     *
     * @param proof Complete union proof
     * @param tree Merkle tree (needed for AIC verification)
     * @param params Public parameters
     * @return true if verification succeeds
     */
    static bool verify(
        const PTT_UnionProof& proof,
        const ads::MerkleTree& tree,
        const PublicParams& params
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

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_UNION_H
