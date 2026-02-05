#include "ptt/ptt_acc_union.h"
#include <stdexcept>
#include <iostream>

namespace ads_vso {
namespace ptt {

PTT_ACC_UnionProof PTT_ACC_Union::prove(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set
) {
    if (sets.empty()) {
        throw std::invalid_argument("Sets cannot be empty");
    }
    if (union_set.empty()) {
        throw std::invalid_argument("Union cannot be empty");
    }

    size_t m = sets.size();
    mpz_class field_order = params.pairing_params->getFieldOrder();

    // Convert union to mpz_class vector
    std::vector<mpz_class> union_mpz;
    union_mpz.reserve(union_set.size());
    for (int val : union_set) {
        union_mpz.push_back(mpz_class(val));
    }

    // Condition #1': For each y ∈ U, find a set containing it
    std::vector<size_t> element_set_indices;
    std::vector<core::GroupElement> membership_witnesses;
    element_set_indices.reserve(union_set.size());
    membership_witnesses.reserve(union_set.size());

    for (size_t yi = 0; yi < union_set.size(); ++yi) {
        int y = union_set[yi];

        // Find a set Sⱼ that contains y
        size_t j = m;  // Invalid index
        for (size_t ji = 0; ji < m; ++ji) {
            bool found = false;
            for (int sval : sets[ji]) {
                if (sval == y) {
                    found = true;
                    break;
                }
            }
            if (found) {
                j = ji;
                break;
            }
        }

        if (j == m) {
            throw std::runtime_error(
                "Union element " + std::to_string(y) + " is not in any set"
            );
        }

        element_set_indices.push_back(j);

        // Compute quotient Qᵢ = Sⱼ / (x - y)
        std::vector<mpz_class> set_mpz;
        for (int val : sets[j]) {
            set_mpz.push_back(mpz_class(val));
        }
        core::Polynomial S_j = core::Polynomial::fromSet(set_mpz, field_order);
        core::Polynomial divisor = core::Polynomial::fromSet({mpz_class(y)}, field_order);

        core::Polynomial Q_i, remainder;
        core::Polynomial::divide(S_j, divisor, Q_i, remainder);

        if (!remainder.isZero()) {
            throw std::runtime_error(
                "Element " + std::to_string(y) + " is not actually in set " + std::to_string(j)
            );
        }

        // Accumulate: ωᵢ = g^{Qᵢ(α)}
        membership_witnesses.push_back(params.accumulator->accumulate(Q_i));
    }

    // Condition #2': Verify Sᵢ ⊆ U for all i
    // Compute Rᵢ(x) = U(x) / Sᵢ(x) for each set
    core::Polynomial U_poly = core::Polynomial::fromSet(union_mpz, field_order);

    std::vector<core::Polynomial> R_polys;
    std::vector<core::GroupElement> omega_dot;
    std::vector<core::GroupElement> omega_ddot;
    std::vector<core::GroupElement> acc_values;

    R_polys.reserve(m);
    omega_dot.reserve(m);
    omega_ddot.reserve(m);
    acc_values.reserve(m);

    for (size_t i = 0; i < m; ++i) {
        // Convert set to mpz_class vector
        std::vector<mpz_class> set_mpz;
        set_mpz.reserve(sets[i].size());
        for (int val : sets[i]) {
            set_mpz.push_back(mpz_class(val));
        }

        // Compute Sᵢ(x)
        core::Polynomial S_i = core::Polynomial::fromSet(set_mpz, field_order);

        // Compute Rᵢ(x) = U(x) / Sᵢ(x)
        core::Polynomial R_i, remainder;
        core::Polynomial::divide(U_poly, S_i, R_i, remainder);

        if (!remainder.isZero()) {
            throw std::runtime_error(
                "Set " + std::to_string(i) + " is not a subset of union"
            );
        }

        R_polys.push_back(R_i);

        // Accumulate: ω̇ᵢ = g^{Rᵢ(α)}
        omega_dot.push_back(params.accumulator->accumulate(R_i));

        // Accumulate: aᵢ = g^{Sᵢ(α)}
        acc_values.push_back(params.accumulator->accumulate(S_i));
    }

    // Compute Bézout coefficients for Rᵢ: Σᵢ Rᵢ(x)Hᵢ(x) = gcd(R₁,...,Rₘ)
    core::Polynomial gcd_poly;
    std::vector<core::Polynomial> H_polys;
    core::Polynomial::multiBezout(R_polys, gcd_poly, H_polys);

    // Note: For union, the gcd doesn't need to be 1 necessarily
    // The union might have common remainder structure

    // Accumulate Hᵢ: ω̈ᵢ = g^{Hᵢ(α)}
    for (size_t i = 0; i < m; ++i) {
        omega_ddot.push_back(params.accumulator->accumulate(H_polys[i]));
    }

    // Accumulate GCD polynomial: g^{gcd(R₁,...,Rₘ)(α)}
    core::GroupElement gcd_acc = params.accumulator->accumulate(gcd_poly);

    return PTT_ACC_UnionProof{
        std::move(element_set_indices),
        std::move(membership_witnesses),
        std::move(omega_dot),
        std::move(omega_ddot),
        std::move(acc_values),
        std::move(union_mpz),
        m,
        std::move(gcd_acc)
    };
}

bool PTT_ACC_Union::verify(
    const PublicParams& params,
    const PTT_ACC_UnionProof& proof
) {
    // Verify both conditions
    if (!verifyCondition1Prime(params, proof)) {
        std::cerr << "Condition #1' failed: Some union element is not in any set" << std::endl;
        return false;
    }

    if (!verifyCondition2Prime(params, proof)) {
        std::cerr << "Condition #2' failed: Some set is not subset of union" << std::endl;
        return false;
    }

    return true;
}

bool PTT_ACC_Union::verifyCondition1Prime(
    const PublicParams& params,
    const PTT_ACC_UnionProof& proof
) {
    /**
     * Verify Condition #1': ∀yᵢ ∈ U: ∃j such that yᵢ ∈ Sⱼ
     *
     * For each element yᵢ in the union:
     *   - jᵢ is the index of a set containing yᵢ
     *   - ωᵢ = g^{Qᵢ(α)} where Qᵢ = Sⱼᵢ / (x - yᵢ)
     *
     * Verification: e(aⱼᵢ, g) = e(g^{α-yᵢ}, ωᵢ)
     *   - LHS = e(g^{Sⱼᵢ(α)}, g)
     *   - RHS = e(g^{α-yᵢ}, g^{Qᵢ(α)})
     *   - This verifies Sⱼᵢ(α) = (α - yᵢ) · Qᵢ(α)
     *
     * Cost: N + m pairings (m cached LHS + N RHS)
     */

    mpz_class field_order = params.pairing_params->getFieldOrder();
    core::GroupElement g = params.pairing_params->getG1Generator();

    // Cache LHS pairings: e(aⱼ, g) for each of the m sets
    std::vector<core::GroupElement> cached_acc_pairings;
    cached_acc_pairings.reserve(proof.acc_values.size());
    for (size_t j = 0; j < proof.acc_values.size(); ++j) {
        cached_acc_pairings.push_back(core::GroupElement::pairing(proof.acc_values[j], g));
    }

    for (size_t i = 0; i < proof.union_set.size(); ++i) {
        size_t j = proof.element_set_indices[i];

        // Compute g^{α - yᵢ}
        // (α - yᵢ) is represented as the polynomial (x - yᵢ)
        core::Polynomial divisor = core::Polynomial::fromSet({proof.union_set[i]}, field_order);
        core::GroupElement divisor_acc = params.accumulator->accumulate(divisor);

        // LHS: e(aⱼ, g) — use cached value
        const core::GroupElement& lhs = cached_acc_pairings[j];

        // RHS: e(g^{α-yᵢ}, ωᵢ)
        core::GroupElement rhs = core::GroupElement::pairing(
            divisor_acc,
            proof.membership_witnesses[i]
        );

        if (!(lhs == rhs)) {
            std::cerr << "Condition #1' failed for union element " << i << std::endl;
            return false;
        }
    }

    return true;
}

bool PTT_ACC_Union::verifyCondition2Prime(
    const PublicParams& params,
    const PTT_ACC_UnionProof& proof
) {
    /**
     * Verify Condition #2': ∀i: Sᵢ ⊆ U
     *
     * Similar to intersection Condition #1, but with roles reversed:
     *   - Verify U(α) = Sᵢ(α) · Rᵢ(α) for each i
     *   - ω̇ᵢ = g^{Rᵢ(α)} where Rᵢ = U / Sᵢ
     *
     * Also verify completeness using Bézout (like intersection Condition #2):
     *   - Σᵢ Rᵢ(x)Hᵢ(x) = gcd(R₁,...,Rₘ)
     *   - ω̈ᵢ = g^{Hᵢ(α)}
     *
     * Cost: (m+1) pairings (inclusion) + (m+1) pairings (Bézout) = 2m+2 pairings
     */

    mpz_class field_order = params.pairing_params->getFieldOrder();
    core::GroupElement g = params.pairing_params->getG1Generator();

    // Compute U(x) = ∏(x - y) for y ∈ U
    core::Polynomial U_poly = core::Polynomial::fromSet(proof.union_set, field_order);
    core::GroupElement U_acc = params.accumulator->accumulate(U_poly);

    // Cache LHS: e(g^{U(α)}, g) — same for all i
    core::GroupElement lhs_cached = core::GroupElement::pairing(U_acc, g);

    // Part 1: Verify U = Sᵢ · Rᵢ for each i (m+1 pairings: 1 cached LHS + m RHS)
    for (size_t i = 0; i < proof.m; ++i) {
        // RHS: e(g^{Sᵢ(α)}, ω̇ᵢ)
        core::GroupElement rhs = core::GroupElement::pairing(
            proof.acc_values[i],
            proof.omega_dot[i]
        );

        if (!(lhs_cached == rhs)) {
            std::cerr << "Condition #2' part 1 failed for set " << i << std::endl;
            return false;
        }
    }

    // Part 2: Bézout verification ∏ᵢ e(ω̈ᵢ, ω̇ᵢ) = e(g^{gcd(α)}, g) (m+1 pairings)
    // Start with first pairing
    core::GroupElement product = core::GroupElement::pairing(
        proof.omega_ddot[0],
        proof.omega_dot[0]
    );

    // Multiply remaining pairings
    for (size_t i = 1; i < proof.m; ++i) {
        core::GroupElement pairing_i = core::GroupElement::pairing(
            proof.omega_ddot[i],
            proof.omega_dot[i]
        );
        product = product * pairing_i;
    }

    // RHS: e(g^{gcd(α)}, g)
    core::GroupElement gcd_pairing = core::GroupElement::pairing(proof.gcd_acc, g);

    if (!(product == gcd_pairing)) {
        std::cerr << "Condition #2' part 2 failed: Bézout identity does not hold" << std::endl;
        return false;
    }

    return true;
}

} // namespace ptt
} // namespace ads_vso
