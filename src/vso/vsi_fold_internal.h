#ifndef ADS_VSO_VSO_VSI_FOLD_INTERNAL_H
#define ADS_VSO_VSO_VSI_FOLD_INTERNAL_H

#include <gmpxx.h>
#include <vector>

namespace ads_vso {
namespace vso {
namespace detail {

/**
 * @brief Slot-wise sum of the already-weighted quotient coefficient vectors in Z_r.
 *
 * Internal implementation detail of VSO_ACC_Intersection::verify (new Remark 4
 * fold), shared with the T-F1 equivalence test. Not part of the public API.
 *
 * Result length = max input vector length; shorter vectors contribute zero to
 * missing slots. An all-zero result is valid (commits to the group identity).
 *
 * @throws std::invalid_argument if the outer vector is empty or r <= 1
 */
std::vector<mpz_class> foldWeightedCoefficients(
    const std::vector<std::vector<mpz_class>>& weighted_coefficients,
    const mpz_class& r);

} // namespace detail
} // namespace vso
} // namespace ads_vso

#endif // ADS_VSO_VSO_VSI_FOLD_INTERNAL_H
