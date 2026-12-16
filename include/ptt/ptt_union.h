#ifndef ADS_VSO_PTT_UNION_H
#define ADS_VSO_PTT_UNION_H

#include "ads/merkle_tree.h"
#include "ptt/ptt_acc_union.h"
#include "ptt/ptt_aic.h"

#include <vector>

namespace ads_vso {
namespace ptt {

struct PTT_UnionProof {
    PTT_AICProof aic_proof;
    PTT_ACC_UnionProof acc_proof;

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

class PTT_Union {
public:
    static PTT_UnionProof prove(const ads::MerkleTree& tree,
                                const std::vector<int>& answer,
                                const PublicParams& params);
    static bool verify(const PTT_UnionProof& proof,
                       const PublicParams& params);
};

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_UNION_H
