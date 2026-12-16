#include "ptt/ptt_acc_intersection.h"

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
    std::vector<std::vector<mpz_class>> normalized;
    normalized.reserve(sets.size());
    for (const auto& set : sets) {
        std::set<mpz_class> seen;
        std::vector<mpz_class> values;
        values.reserve(set.size());
        for (int value : set) {
            const mpz_class canonical = normalize(mpz_class(value), r);
            if (!seen.insert(canonical).second) {
                throw std::invalid_argument("Input set contains duplicate scalar residues");
            }
            values.push_back(canonical);
        }
        normalized.push_back(std::move(values));
    }
    return normalized;
}

std::vector<mpz_class> canonicalClaim(const std::vector<int>& values, const mpz_class& r) {
    std::set<mpz_class> seen;
    std::vector<mpz_class> result;
    result.reserve(values.size());
    for (int value : values) {
        const mpz_class canonical = normalize(mpz_class(value), r);
        if (!seen.insert(canonical).second) {
            throw std::invalid_argument("Claimed answer contains duplicate scalar residues");
        }
        result.push_back(canonical);
    }
    return result;
}

std::set<mpz_class> asSet(const std::vector<mpz_class>& values) {
    return std::set<mpz_class>(values.begin(), values.end());
}

PTT_ACC_IntersectionProof proveImpl(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection,
    const std::vector<core::GroupElement>* supplied_accumulators) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params ||
        params.modulus != params.pairing_params->getGroupOrder() || params.num_sets < 1 ||
        sets.size() != params.num_sets) {
        throw std::invalid_argument("PTT intersection input does not match trusted PublicParams");
    }

    const mpz_class r = params.pairing_params->getGroupOrder();
    const auto normalized_sets = canonicalSets(sets, r);
    const auto normalized_intersection = canonicalClaim(intersection, r);
    if (normalized_intersection.size() > params.accumulator->getMaxDegree()) {
        throw std::invalid_argument("Claimed intersection exceeds accumulator capacity");
    }

    std::set<mpz_class> actual = asSet(normalized_sets.front());
    for (size_t i = 1; i < normalized_sets.size(); ++i) {
        const std::set<mpz_class> next = asSet(normalized_sets[i]);
        for (auto it = actual.begin(); it != actual.end();) {
            if (next.find(*it) == next.end()) {
                it = actual.erase(it);
            } else {
                ++it;
            }
        }
    }
    if (actual != asSet(normalized_intersection)) {
        throw std::invalid_argument("Claimed intersection is not the exact full-set intersection");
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

    std::vector<core::Polynomial> differences;
    std::vector<core::GroupElement> omega_dot;
    std::vector<core::GroupElement> acc_values;
    differences.reserve(params.num_sets);
    omega_dot.reserve(params.num_sets);
    acc_values.reserve(params.num_sets);
    const std::set<mpz_class> intersection_set = asSet(normalized_intersection);

    for (size_t i = 0; i < params.num_sets; ++i) {
        std::vector<mpz_class> difference;
        for (const auto& value : normalized_sets[i]) {
            if (intersection_set.find(value) == intersection_set.end()) {
                difference.push_back(value);
            }
        }
        const core::Polynomial difference_poly = core::Polynomial::fromSet(difference, r);
        differences.push_back(difference_poly);
        omega_dot.push_back(params.accumulator->accumulate(difference_poly));
        if (supplied_accumulators == nullptr) {
            acc_values.push_back(params.accumulator->accumulate(
                core::Polynomial::fromSet(normalized_sets[i], r)));
        } else {
            acc_values.push_back((*supplied_accumulators)[i]);
        }
    }

    core::Polynomial gcd;
    std::vector<core::Polynomial> bezout;
    core::Polynomial::multiBezoutBoundedToOne(differences, gcd, bezout);
    if (gcd.degree() != 0 || gcd.getCoeffs().empty() || gcd.getCoeffs()[0] != 1) {
        throw std::invalid_argument("Claimed intersection is not maximal");
    }

    std::vector<core::GroupElement> omega_ddot;
    omega_ddot.reserve(params.num_sets);
    for (const auto& coefficient : bezout) {
        omega_ddot.push_back(params.accumulator->accumulate(coefficient));
    }

    return PTT_ACC_IntersectionProof{std::move(omega_dot), std::move(omega_ddot),
                                      std::move(acc_values), normalized_intersection,
                                      params.num_sets};
}

} // namespace

PTT_ACC_IntersectionProof PTT_ACC_Intersection::prove(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection) {
    return proveImpl(params, sets, intersection, nullptr);
}

PTT_ACC_IntersectionProof PTT_ACC_Intersection::prove(
    const PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection,
    const std::vector<core::GroupElement>& acc_values) {
    return proveImpl(params, sets, intersection, &acc_values);
}

bool PTT_ACC_Intersection::verify(const PublicParams& params,
                                  const PTT_ACC_IntersectionProof& proof) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params ||
        params.modulus != params.pairing_params->getGroupOrder() ||
        proof.m != params.num_sets ||
        proof.m < 1 || proof.omega_dot.size() != proof.m ||
        proof.omega_ddot.size() != proof.m || proof.acc_values.size() != proof.m ||
        proof.intersection.size() > params.accumulator->getMaxDegree()) {
        return false;
    }
    const mpz_class r = params.pairing_params->getGroupOrder();
    std::set<mpz_class> seen;
    for (const auto& value : proof.intersection) {
        if (!seen.insert(normalize(value, r)).second) {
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
    return verifyCondition1(params, proof) && verifyCondition2(params, proof);
}

bool PTT_ACC_Intersection::verifyCondition1(
    const PublicParams& params,
    const PTT_ACC_IntersectionProof& proof) {
    const mpz_class r = params.pairing_params->getGroupOrder();
    const core::GroupElement g = params.pairing_params->getG1Generator();
    const core::GroupElement intersection_acc = params.accumulator->accumulate(
        core::Polynomial::fromSet(proof.intersection, r));
    for (size_t i = 0; i < proof.m; ++i) {
        const core::GroupElement lhs = core::GroupElement::pairing(proof.acc_values[i], g);
        const core::GroupElement rhs = core::GroupElement::pairing(intersection_acc, proof.omega_dot[i]);
        if (lhs != rhs) {
            return false;
        }
    }
    return true;
}

bool PTT_ACC_Intersection::verifyCondition2(
    const PublicParams& params,
    const PTT_ACC_IntersectionProof& proof) {
    core::GroupElement product = core::GroupElement::pairing(
        proof.omega_ddot[0], proof.omega_dot[0]);
    for (size_t i = 1; i < proof.m; ++i) {
        product *= core::GroupElement::pairing(proof.omega_ddot[i], proof.omega_dot[i]);
    }
    const core::GroupElement g = params.pairing_params->getG1Generator();
    // Deliberately online: PTT's baseline executes the paper's +1 RHS pairing.
    return product == core::GroupElement::pairing(g, g);
}

} // namespace ptt
} // namespace ads_vso
