#ifndef VSO_ACC_UNION_H
#define VSO_ACC_UNION_H

#include "core/accumulator.h"
#include "core/pairing.h"
#include "core/polynomial.h"
#include "ptt/ptt_types.h"

#include <gmpxx.h>
#include <vector>

namespace ads_vso {
namespace vso {

/** Deterministic Y-direct VSO accumulator-union proof. */
struct VSO_ACC_UnionProof {
    // g^{Q_hat_i(alpha)} where Q_hat_i = Y / S_i, in input-set order.
    std::vector<core::GroupElement> Q_hat_witnesses;
    // g^{T_hat_i(alpha)} for the bounded tuple sum_i Q_hat_i*T_hat_i = 1.
    std::vector<core::GroupElement> T_hat_witnesses;
    // a_i = g^{S_i(alpha)}; authenticated answer data in full proofs.
    std::vector<core::GroupElement> acc_values;
    // Claimed union in received order, normalized into Z_r by the prover.
    std::vector<mpz_class> union_set;
    size_t m;

    /** Expected online pairing terms (formula only; not a measured counter). */
    size_t pairingCount() const { return 2 * m + 1; }

    /** Proof-only group witnesses; acc_values belong to the answer. */
    size_t totalWitnesses() const {
        return Q_hat_witnesses.size() + T_hat_witnesses.size();
    }

    /** Canonical payload bytes for Q-hat and T-hat witness G1 elements. */
    size_t proofBytes(size_t zr_bytes) const {
        (void)zr_bytes;
        size_t total = 0;
        for (const auto& witness : Q_hat_witnesses) {
            total += witness.sizeInBytes();
        }
        for (const auto& witness : T_hat_witnesses) {
            total += witness.sizeInBytes();
        }
        return total;
    }

    /** Canonical answer bytes: a[1..m] once, then fixed-width union values. */
    size_t answerBytes(size_t zr_bytes) const {
        size_t total = 0;
        for (const auto& element : acc_values) {
            total += element.sizeInBytes();
        }
        total += union_set.size() * zr_bytes;
        return total;
    }
};

class VSO_ACC_Union {
public:
    /** Per-step wall-clock breakdown of deterministic Y-direct verification. */
    struct VerifyTimings {
        double sanity_ms = 0;
        double y_expansion_ms = 0;
        double y_commitment_ms = 0;
        double divisibility_ms = 0;
        double bezout_ms = 0;
        double total_ms = 0;
    };

    /**
     * Validate the trusted context and complete proof shape before any
     * generator access or pairing dispatch.
     */
    static bool preflight(const ptt::PublicParams& params,
                          const VSO_ACC_UnionProof& proof);

    /** Generate a deterministic Y-direct union proof. */
    static VSO_ACC_UnionProof prove(
        const ptt::PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& union_set
    );

    /** Reuse AIC-authenticated leaf accumulators during full proving. */
    static VSO_ACC_UnionProof prove(
        const ptt::PublicParams& params,
        const std::vector<std::vector<int>>& sets,
        const std::vector<int>& union_set,
        const std::vector<core::GroupElement>& acc_values
    );

    /** Verify without collecting timestamps. */
    static bool verify(
        const ptt::PublicParams& params,
        const VSO_ACC_UnionProof& proof
    );

    /** Verify and optionally collect the official timing breakdown. */
    static bool verify(
        const ptt::PublicParams& params,
        const VSO_ACC_UnionProof& proof,
        VerifyTimings* timings
    );
};

} // namespace vso
} // namespace ads_vso

#endif // VSO_ACC_UNION_H
