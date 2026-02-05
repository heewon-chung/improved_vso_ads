#ifndef ADS_VSO_VSO_INTERSECTION_H
#define ADS_VSO_VSO_INTERSECTION_H

#include "vso/vso_aic.h"
#include "vso/vso_acc_intersection.h"
#include "ads/merkle_tree.h"
#include <vector>

namespace ads_vso {
namespace vso {

/**
 * @struct VSO_IntersectionProof
 * @brief Complete VSO intersection proof (AIC + ACC)
 *
 * FULL PROTOCOL (IMPROVED):
 * 1. AIC: Authenticate which sets are queried
 *    - O(m) witnesses (using Algorithm 5.1)
 *    - Same verification cost as PTT but fewer witnesses to communicate
 *
 * 2. ACC: Verify intersection correctness
 *    - 2 pairings (using Relation R1)
 *
 * TOTAL COST: O(m) witnesses + 2 pairings
 *
 * IMPROVEMENT OVER PTT:
 * - Witnesses: O(m log m) → O(m)
 * - ACC Pairings: 3m+1 → 2
 */
struct VSO_IntersectionProof {
    VSO_AICProof aic_proof;                       // Authentication proof
    VSO_ACC_IntersectionProof acc_proof;          // Correctness proof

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
};

/**
 * @class VSO_Intersection
 * @brief Complete VSO intersection protocol
 *
 * PROTOCOL FLOW:
 * 1. Setup: Prover builds Merkle tree from all sets
 * 2. Commit: Prover sends root digest to verifier
 * 3. Query: Verifier requests intersection of subset of sets
 * 4. Prove:
 *    a) AIC: Generate minimal path cover (O(m) witnesses)
 *    b) ACC: Generate intersection proof (2 pairings)
 * 5. Verify:
 *    a) Verify AIC: Check authentication using minimal cover
 *    b) Verify ACC: Check Relation R1
 *
 * COMPLEXITY (VSO improved):
 * - Proof size: O(m) group elements
 * - Verification: O(m log m) (AIC) + 2 (ACC) pairings
 *
 * KEY IMPROVEMENTS:
 * - Communication: O(m log m) → O(m) witnesses
 * - ACC Verification: 3m+1 → 2 pairings
 */
class VSO_Intersection {
public:
    /**
     * @brief Generate complete intersection proof
     *
     * @param tree Merkle tree containing all sets
     * @param queried_indices Indices of sets to intersect
     * @param intersection Claimed intersection result
     * @param params Public parameters
     * @return Complete VSO intersection proof
     */
    static VSO_IntersectionProof prove(
        const ads::MerkleTree& tree,
        const std::vector<size_t>& queried_indices,
        const std::vector<int>& intersection,
        const ptt::PublicParams& params
    );

    /**
     * @brief Verify complete intersection proof with full pairing verification
     *
     * Uses Protocol 5.3 verification:
     * - AIC: Leaf pairings e(δi,0, g) ?= e(ai, g^{α+i})
     * - AIC: Internal nodes via field arithmetic
     * - ACC: Intersection correctness (2 pairings)
     *
     * TOTAL PAIRING COUNT: m + 2 pairings
     *
     * @param proof Complete intersection proof
     * @param tree Merkle tree (needed for Protocol 5.3 verification)
     * @param params Public parameters
     * @return true if all pairing equations hold
     */
    static bool verify(
        const VSO_IntersectionProof& proof,
        const ads::MerkleTree& tree,
        const ptt::PublicParams& params
    );
};

} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_INTERSECTION_H
