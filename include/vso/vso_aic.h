#ifndef ADS_VSO_VSO_AIC_H
#define ADS_VSO_VSO_AIC_H

#include "ads/merkle_tree.h"
#include "ptt/ptt_types.h"

#include <vector>

namespace ads_vso {
namespace vso {

/** Value-owned full-collection AdsQuery response. Slot v-1 represents node v. */
struct VSO_AICProof {
    std::vector<core::GroupElement> node_digests; // all non-root deltas
    std::vector<core::GroupElement> witnesses;    // omega(child), all non-root children
    std::vector<core::GroupElement> accumulators; // exactly the m real leaf values

    /** Canonical payload bytes: all carried digest and witness G1 elements. */
    size_t proofBytes() const {
        size_t total = 0;
        for (const auto& digest : node_digests) {
            total += digest.sizeInBytes();
        }
        for (const auto& witness : witnesses) {
            total += witness.sizeInBytes();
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

    size_t totalWitnesses() const { return witnesses.size(); }
};

class VSO_AIC {
public:
    static VSO_AICProof prove(const ads::MerkleTree& tree,
                              const ptt::PublicParams& params);
    static bool verify(const VSO_AICProof& proof,
                       const ptt::PublicParams& params);

    static bool matchesAccumulators(const std::vector<core::GroupElement>& authenticated,
                                   const std::vector<core::GroupElement>& claimed,
                                   size_t expected_m);
};

} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_AIC_H
