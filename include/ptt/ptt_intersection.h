#ifndef ADS_VSO_PTT_INTERSECTION_H
#define ADS_VSO_PTT_INTERSECTION_H

#include "ptt/ptt_aic.h"
#include "ptt/ptt_acc_intersection.h"
#include "ads/merkle_tree.h"
#include <vector>

namespace ads_vso {
namespace ptt {

/**
 * @struct PTT_IntersectionProof
 * @brief Complete PTT intersection proof (AIC + ACC)
 *
 * FULL PROTOCOL:
 * 1. AIC: Authenticate which sets are queried
 *    - O(m log m) witnesses
 *    - 2m(d+1) pairings for verification
 *
 * 2. ACC: Verify intersection correctness
 *    - 3m+1 pairings for verification
 *
 * TOTAL COST: O(m log m) witnesses + (2m(d+1) + 3m+1) pairings
 */
struct PTT_IntersectionProof {
    PTT_AICProof aic_proof;                   // Authentication proof
    PTT_ACC_IntersectionProof acc_proof;      // Correctness proof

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
 * @class PTT_Intersection
 * @brief Complete PTT intersection protocol
 *
 * PROTOCOL FLOW:
 * 1. Setup: Prover builds Merkle tree from all sets
 * 2. Commit: Prover sends root digest to verifier
 * 3. Query: Verifier requests intersection of subset of sets
 * 4. Prove:
 *    a) AIC: Generate m authentication paths (O(m log m) witnesses)
 *    b) ACC: Generate intersection proof (3m+1 pairings)
 * 5. Verify:
 *    a) Verify AIC: Check authentication paths
 *    b) Verify ACC: Check intersection correctness
 *
 * COMPLEXITY (PTT baseline):
 * - Proof size: O(m log m) group elements
 * - Verification: O(m log m) + 3m+1 pairings
 */
class PTT_Intersection {
public:
    /**
     * @brief Generate complete intersection proof
     *
     * @param tree Merkle tree containing all sets
     * @param queried_indices Indices of sets to intersect
     * @param intersection Claimed intersection result
     * @param params Public parameters
     * @return Complete PTT intersection proof
     */
    static PTT_IntersectionProof prove(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices,
        const std::vector<int>& intersection,
        const PublicParams& params
    );

    /**
     * @brief Verify complete intersection proof with full pairing verification
     *
     * Verifies both AIC and ACC components with pairings:
     * 1. AIC: Full pairing-based path verification (O(m) leaf pairings)
     * 2. ACC: Full pairing-based intersection verification (3m+1 pairings)
     *
     * TOTAL PAIRING COUNT: m + 3m+1 = 4m+1 pairings
     *
     * @param proof Complete intersection proof
     * @param tree Merkle tree (needed for tree access)
     * @param params Public parameters
     * @return true if all pairing equations hold
     */
    static bool verify(
        const PTT_IntersectionProof& proof,
        const ads::MerkleTree& tree,
        const PublicParams& params
    );
};

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_INTERSECTION_H
