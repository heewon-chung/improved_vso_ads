#ifndef ADS_VSO_PTT_TYPES_H
#define ADS_VSO_PTT_TYPES_H

#include "core/polynomial.h"
#include "core/pairing.h"
#include "core/accumulator.h"
#include <vector>
#include <memory>

namespace ads_vso {
namespace ptt {

/**
 * @brief Common types for PTT (baseline) protocols
 *
 * PTT protocols serve as the baseline for comparison with VSO improvements.
 * Key differences:
 * - PTT AIC: O(m log m) witnesses (no deduplication)
 * - VSO AIC: O(m) witnesses (Algorithm 5.1)
 */

/**
 * @struct PublicParams
 * @brief Public parameters for PTT protocols
 *
 * Contains all public information needed for proofs and verification.
 */
struct PublicParams {
    core::PairingParams* pairing_params;    // Pairing parameters
    core::PolyAccumulator* accumulator;     // Polynomial accumulator
    mpz_class modulus;                      // Field modulus
    core::GroupElement root_digest;         // Merkle tree root digest
    size_t num_sets;                        // Total number of sets

    PublicParams(core::PairingParams* pp, core::PolyAccumulator* acc,
                 const mpz_class& mod, const core::GroupElement& root)
        : pairing_params(pp), accumulator(acc), modulus(mod),
          root_digest(root), num_sets(0) {}
};

/**
 * @struct AuthenticationPath
 * @brief Single authentication path from leaf to root
 *
 * In PTT, each queried set has its own authentication path.
 * Path contains:
 * - delta: Node digests on path from leaf to root
 * - omega: Sibling digests (witnesses)
 */
struct AuthenticationPath {
    std::vector<core::GroupElement> delta;  // Path node digests
    std::vector<core::GroupElement> omega;  // Sibling digests (witnesses)
    size_t leaf_index;                      // Which leaf this path authenticates

    AuthenticationPath() : leaf_index(0) {}

    /**
     * @brief Get path depth (number of levels)
     */
    size_t depth() const {
        return delta.size() - 1;  // Exclude leaf
    }

    /**
     * @brief Get number of witnesses
     */
    size_t witnessCount() const {
        return omega.size();
    }
};

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_TYPES_H
