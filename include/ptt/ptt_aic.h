#ifndef ADS_VSO_PTT_AIC_H
#define ADS_VSO_PTT_AIC_H

#include "ads/merkle_tree.h"
#include "ptt/ptt_types.h"

#include <vector>

namespace ads_vso {
namespace ptt {

/** Independent full-collection authentication paths for the PTT baseline. */
struct PTT_AICProof {
    std::vector<AuthenticationPath> paths;          // exactly m paths in leaf order
    std::vector<core::GroupElement> accumulators;   // exactly m real values

    /** Canonical payload bytes: delta and omega G1 elements only. */
    size_t proofBytes() const {
        size_t total = 0;
        for (const auto& path : paths) {
            for (const auto& delta : path.delta) {
                total += delta.sizeInBytes();
            }
            for (const auto& omega : path.omega) {
                total += omega.sizeInBytes();
            }
        }
        return total;
    }

    /** Canonical payload bytes for the real answer accumulators. */
    size_t answerBytes() const {
        size_t total = 0;
        for (const auto& accumulator : accumulators) {
            total += accumulator.sizeInBytes();
        }
        return total;
    }

    size_t totalWitnesses() const {
        size_t total = 0;
        for (const auto& path : paths) {
            total += path.witnessCount();
        }
        return total;
    }
};

class PTT_AIC {
public:
    static PTT_AICProof prove(const ads::MerkleTree& tree,
                              const PublicParams& params);
    static bool verify(const PTT_AICProof& proof,
                       const PublicParams& params);
};

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_AIC_H
