#ifndef ADS_VSO_VSO_INTERSECTION_H
#define ADS_VSO_VSO_INTERSECTION_H

#include "ads/merkle_tree.h"
#include "vso/vso_acc_intersection.h"
#include "vso/vso_aic.h"

#include <vector>

namespace ads_vso {
namespace vso {

struct VSO_IntersectionProof {
    VSO_AICProof aic_proof;
    VSO_ACC_IntersectionProof acc_proof;

    /** Canonical proof payload, excluding the answer and all framing. */
    size_t proofBytes(size_t zr_bytes) const {
        return aic_proof.proofBytes() + acc_proof.proofBytes(zr_bytes);
    }

    /** Canonical answer payload, with the accumulator vector counted once. */
    size_t answerBytes(size_t zr_bytes) const {
        return acc_proof.answerBytes(zr_bytes);
    }

    /** Canonical full response payload. */
    size_t responseBytes(size_t zr_bytes) const {
        return proofBytes(zr_bytes) + answerBytes(zr_bytes);
    }

    size_t totalWitnesses() const { return aic_proof.totalWitnesses(); }
};

class VSO_Intersection {
public:
    static VSO_IntersectionProof prove(const ads::MerkleTree& tree,
                                       const std::vector<int>& answer,
                                       const ptt::PublicParams& params);
    static bool verify(const VSO_IntersectionProof& proof,
                       const ptt::PublicParams& params);
};

} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_INTERSECTION_H
