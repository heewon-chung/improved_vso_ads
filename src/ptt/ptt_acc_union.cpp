#include "ptt/ptt_acc_union.h"

#include <algorithm>
#include <set>
#include <stdexcept>

namespace ads_vso {
namespace ptt {

namespace {

mpz_class normalize(const mpz_class& value, const mpz_class& r) {
    mpz_class result = value % r;
    if (result < 0) {
        result += r;
    }
    return result;
}

bool validElement(const core::GroupElement& value, const PublicParams& params) {
    return value.isInitialized() && value.getParams() == params.pairing_params;
}

std::vector<std::vector<mpz_class>> canonicalSets(
    const std::vector<std::vector<int>>& sets,
    const mpz_class& r) {
    std::vector<std::vector<mpz_class>> result;
    result.reserve(sets.size());
    for (const auto& set : sets) {
        std::set<mpz_class> seen;
        std::vector<mpz_class> canonical;
        canonical.reserve(set.size());
        for (int value : set) {
            const mpz_class normalized = normalize(mpz_class(value), r);
            if (!seen.insert(normalized).second) {
                throw std::invalid_argument("Input set contains duplicate scalar residues");
            }
            canonical.push_back(normalized);
        }
        result.push_back(std::move(canonical));
    }
    return result;
}

std::vector<mpz_class> canonicalClaim(const std::vector<int>& values, const mpz_class& r) {
    std::set<mpz_class> seen;
    std::vector<mpz_class> result;
    result.reserve(values.size());
    for (int value : values) {
        const mpz_class normalized = normalize(mpz_class(value), r);
        if (!seen.insert(normalized).second) {
            throw std::invalid_argument("Claimed answer contains duplicate scalar residues");
        }
        result.push_back(normalized);
    }
    return result;
}

PTT_ACC_UnionProof proveImpl(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set,
    const std::vector<core::GroupElement>* supplied_accumulators) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params ||
        params.modulus != params.pairing_params->getGroupOrder() || params.num_sets < 1 ||
        sets.size() != params.num_sets) {
        throw std::invalid_argument("PTT union input does not match trusted PublicParams");
    }

    const mpz_class r = params.pairing_params->getGroupOrder();
    const auto normalized_sets = canonicalSets(sets, r);
    const auto normalized_union = canonicalClaim(union_set, r);
    if (normalized_union.size() > params.accumulator->getMaxDegree()) {
        throw std::invalid_argument("Claimed union exceeds accumulator capacity");
    }
    std::set<mpz_class> actual_union;
    for (const auto& set : normalized_sets) {
        actual_union.insert(set.begin(), set.end());
    }
    const std::set<mpz_class> claimed_union(normalized_union.begin(), normalized_union.end());
    if (actual_union != claimed_union) {
        throw std::invalid_argument("Claimed union is not the exact full-set union");
    }

    if (supplied_accumulators != nullptr) {
        if (supplied_accumulators->size() != params.num_sets) {
            throw std::invalid_argument("Preauthenticated accumulator count is incorrect");
        }
        for (const auto& value : *supplied_accumulators) {
            if (!validElement(value, params)) {
                throw std::invalid_argument("Preauthenticated accumulator is foreign or uninitialized");
            }
        }
    }

    std::vector<core::Polynomial> set_polynomials;
    set_polynomials.reserve(params.num_sets);
    for (const auto& set : normalized_sets) {
        set_polynomials.push_back(core::Polynomial::fromSet(set, r));
    }

    std::vector<size_t> element_set_indices;
    std::vector<core::GroupElement> membership_witnesses;
    element_set_indices.reserve(normalized_union.size());
    membership_witnesses.reserve(normalized_union.size());
    for (const auto& value : normalized_union) {
        size_t set_index = params.num_sets;
        for (size_t i = 0; i < params.num_sets; ++i) {
            const auto& set = normalized_sets[i];
            if (std::find(set.begin(), set.end(), value) != set.end()) {
                set_index = i;
                break;
            }
        }
        if (set_index == params.num_sets) {
            throw std::logic_error("Exact union validation lost a member");
        }
        core::Polynomial quotient;
        core::Polynomial remainder;
        core::Polynomial::divide(set_polynomials[set_index],
                                 core::Polynomial::fromSet({value}, r),
                                 quotient, remainder);
        if (!remainder.isZero()) {
            throw std::logic_error("Membership quotient division failed");
        }
        element_set_indices.push_back(set_index);
        membership_witnesses.push_back(params.accumulator->accumulate(quotient));
    }

    const core::Polynomial union_polynomial = core::Polynomial::fromSet(normalized_union, r);
    std::vector<core::Polynomial> quotients;
    std::vector<core::GroupElement> omega_dot;
    std::vector<core::GroupElement> acc_values;
    quotients.reserve(params.num_sets);
    omega_dot.reserve(params.num_sets);
    acc_values.reserve(params.num_sets);
    for (size_t i = 0; i < params.num_sets; ++i) {
        core::Polynomial quotient;
        core::Polynomial remainder;
        core::Polynomial::divide(union_polynomial, set_polynomials[i], quotient, remainder);
        if (!remainder.isZero()) {
            throw std::logic_error("Exact union validation lost a subset");
        }
        quotients.push_back(quotient);
        omega_dot.push_back(params.accumulator->accumulate(quotient));
        if (supplied_accumulators == nullptr) {
            acc_values.push_back(params.accumulator->accumulate(set_polynomials[i]));
        } else {
            acc_values.push_back((*supplied_accumulators)[i]);
        }
    }

    core::Polynomial gcd;
    std::vector<core::Polynomial> bezout;
    core::Polynomial::multiBezoutBoundedToOne(quotients, gcd, bezout);
    if (gcd.degree() != 0 || gcd.getCoeffs().empty() || gcd.getCoeffs()[0] != 1) {
        throw std::invalid_argument("Union quotient polynomials are not coprime");
    }
    std::vector<core::GroupElement> omega_ddot;
    omega_ddot.reserve(params.num_sets);
    for (const auto& coefficient : bezout) {
        omega_ddot.push_back(params.accumulator->accumulate(coefficient));
    }

    return PTT_ACC_UnionProof{std::move(element_set_indices),
                              std::move(membership_witnesses),
                              std::move(omega_dot), std::move(omega_ddot),
                              std::move(acc_values), normalized_union,
                              params.num_sets, params.accumulator->accumulate(gcd)};
}

} // namespace

PTT_ACC_UnionProof PTT_ACC_Union::prove(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set) {
    return proveImpl(params, sets, union_set, nullptr);
}

PTT_ACC_UnionProof PTT_ACC_Union::prove(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set,
    const std::vector<core::GroupElement>& acc_values) {
    return proveImpl(params, sets, union_set, &acc_values);
}

bool PTT_ACC_Union::verify(const PublicParams& params,
                           const PTT_ACC_UnionProof& proof) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params ||
        params.modulus != params.pairing_params->getGroupOrder() ||
        proof.m != params.num_sets || proof.m < 1 ||
        proof.omega_dot.size() != proof.m || proof.omega_ddot.size() != proof.m ||
        proof.acc_values.size() != proof.m ||
        proof.union_set.size() > params.accumulator->getMaxDegree() ||
        proof.element_set_indices.size() != proof.union_set.size() ||
        proof.membership_witnesses.size() != proof.union_set.size() ||
        !validElement(proof.gcd_acc, params)) {
        return false;
    }
    const mpz_class r = params.pairing_params->getGroupOrder();
    std::set<mpz_class> seen;
    for (size_t i = 0; i < proof.union_set.size(); ++i) {
        if (!seen.insert(normalize(proof.union_set[i], r)).second ||
            proof.element_set_indices[i] >= proof.m ||
            !validElement(proof.membership_witnesses[i], params)) {
            return false;
        }
    }
    for (size_t i = 0; i < proof.m; ++i) {
        if (!validElement(proof.omega_dot[i], params) ||
            !validElement(proof.omega_ddot[i], params) ||
            !validElement(proof.acc_values[i], params)) {
            return false;
        }
    }
    return verifyCondition1Prime(params, proof) && verifyCondition2Prime(params, proof);
}

bool PTT_ACC_Union::verifyCondition1Prime(
    const PublicParams& params,
    const PTT_ACC_UnionProof& proof) {
    const core::GroupElement g = params.pairing_params->getG1Generator();
    const auto& powers = params.accumulator->getPublicParams();
    if (powers.size() < 2) {
        return false;
    }
    const core::GroupElement& g_alpha = powers[1];
    const mpz_class r = params.pairing_params->getGroupOrder();
    std::vector<core::GroupElement> cached;
    cached.reserve(proof.m);
    for (size_t i = 0; i < proof.m; ++i) {
        cached.push_back(core::GroupElement::pairing(proof.acc_values[i], g));
    }
    for (size_t i = 0; i < proof.union_set.size(); ++i) {
        const core::GroupElement alpha_minus_y = g_alpha * g.pow(
            normalize(-proof.union_set[i], r));
        const core::GroupElement rhs = core::GroupElement::pairing(
            alpha_minus_y, proof.membership_witnesses[i]);
        if (cached[proof.element_set_indices[i]] != rhs) {
            return false;
        }
    }
    return true;
}

bool PTT_ACC_Union::verifyCondition2Prime(
    const PublicParams& params,
    const PTT_ACC_UnionProof& proof) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const core::GroupElement g = params.pairing_params->getG1Generator();
    const core::GroupElement union_acc = params.accumulator->accumulate(
        core::Polynomial::fromSet(proof.union_set, r));
    const core::GroupElement cached_union_pairing = core::GroupElement::pairing(union_acc, g);
    for (size_t i = 0; i < proof.m; ++i) {
        if (cached_union_pairing != core::GroupElement::pairing(
                proof.acc_values[i], proof.omega_dot[i])) {
            return false;
        }
    }
    core::GroupElement product = core::GroupElement::pairing(
        proof.omega_ddot[0], proof.omega_dot[0]);
    for (size_t i = 1; i < proof.m; ++i) {
        product *= core::GroupElement::pairing(proof.omega_ddot[i], proof.omega_dot[i]);
    }
    return product == core::GroupElement::pairing(proof.gcd_acc, g);
}

} // namespace ptt
} // namespace ads_vso
