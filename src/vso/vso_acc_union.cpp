#include "vso/vso_acc_union.h"

#include <chrono>
#include <set>
#include <stdexcept>

namespace ads_vso {
namespace vso {

namespace {

mpz_class normalize(const mpz_class& value, const mpz_class& r) {
    mpz_class result = value % r;
    if (result < 0) {
        result += r;
    }
    return result;
}

bool validContext(const ptt::PublicParams& params) {
    return params.pairing_params != nullptr && params.pairing_params->isInitialized() &&
           params.accumulator != nullptr && params.accumulator->isSetup() &&
           params.accumulator->getParams() == params.pairing_params &&
           params.modulus == params.pairing_params->getGroupOrder();
}

bool validElement(const core::GroupElement& value, const ptt::PublicParams& params) {
    return value.isInitialized() && value.getParams() == params.pairing_params;
}

std::vector<std::vector<mpz_class>> canonicalSets(
    const std::vector<std::vector<int>>& sets,
    const mpz_class& r) {
    std::vector<std::vector<mpz_class>> normalized_sets;
    normalized_sets.reserve(sets.size());
    for (const auto& set : sets) {
        std::set<mpz_class> seen;
        std::vector<mpz_class> normalized;
        normalized.reserve(set.size());
        for (int value : set) {
            const mpz_class canonical = normalize(mpz_class(value), r);
            if (!seen.insert(canonical).second) {
                throw std::invalid_argument("Input set contains duplicate scalar residues");
            }
            normalized.push_back(canonical);
        }
        normalized_sets.push_back(std::move(normalized));
    }
    return normalized_sets;
}

std::vector<mpz_class> canonicalClaim(const std::vector<int>& values, const mpz_class& r) {
    std::set<mpz_class> seen;
    std::vector<mpz_class> normalized;
    normalized.reserve(values.size());
    for (int value : values) {
        const mpz_class canonical = normalize(mpz_class(value), r);
        if (!seen.insert(canonical).second) {
            throw std::invalid_argument("Claimed union contains duplicate scalar residues");
        }
        normalized.push_back(canonical);
    }
    return normalized;
}

VSO_ACC_UnionProof proveImpl(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set,
    const std::vector<core::GroupElement>* supplied_accumulators) {
    if (!validContext(params) || params.num_sets < 1 || sets.size() != params.num_sets) {
        throw std::invalid_argument("VSO union input does not match trusted PublicParams");
    }

    const mpz_class r = params.modulus;
    const size_t q = params.accumulator->getMaxDegree();
    const std::vector<std::vector<mpz_class>> normalized_sets = canonicalSets(sets, r);
    const std::vector<mpz_class> normalized_union = canonicalClaim(union_set, r);
    if (normalized_union.size() > q) {
        throw std::invalid_argument("Claimed union exceeds accumulator capacity");
    }

    std::set<mpz_class> actual_union;
    for (const auto& set : normalized_sets) {
        actual_union.insert(set.begin(), set.end());
    }
    if (actual_union != std::set<mpz_class>(normalized_union.begin(), normalized_union.end())) {
        throw std::invalid_argument("Claimed union is not the exact full-set union");
    }

    if (supplied_accumulators != nullptr) {
        if (supplied_accumulators->size() != params.num_sets) {
            throw std::invalid_argument("Preauthenticated accumulator count is incorrect");
        }
        for (const auto& accumulator : *supplied_accumulators) {
            if (!validElement(accumulator, params)) {
                throw std::invalid_argument("Preauthenticated accumulator is foreign or uninitialized");
            }
        }
    }

    std::vector<core::Polynomial> set_polynomials;
    set_polynomials.reserve(params.num_sets);
    for (const auto& set : normalized_sets) {
        core::Polynomial set_polynomial = core::Polynomial::fromSet(set, r);
        if (set_polynomial.degree() > q) {
            throw std::invalid_argument("Input set exceeds accumulator capacity");
        }
        set_polynomials.push_back(std::move(set_polynomial));
    }

    const core::Polynomial y_polynomial = core::Polynomial::fromSet(normalized_union, r);
    std::vector<core::Polynomial> quotients;
    std::vector<core::GroupElement> q_hat_witnesses;
    std::vector<core::GroupElement> acc_values;
    quotients.reserve(params.num_sets);
    q_hat_witnesses.reserve(params.num_sets);
    acc_values.reserve(params.num_sets);

    for (size_t i = 0; i < params.num_sets; ++i) {
        core::Polynomial quotient = core::Polynomial::zero(r);
        core::Polynomial remainder = core::Polynomial::zero(r);
        core::Polynomial::divide(y_polynomial, set_polynomials[i], quotient, remainder);
        if (!remainder.isZero() || quotient.isZero() || quotient.degree() > q) {
            throw std::runtime_error("Exact Y/S_i quotient construction failed");
        }
        quotients.push_back(quotient);
        q_hat_witnesses.push_back(params.accumulator->accumulate(quotient));
        if (supplied_accumulators == nullptr) {
            acc_values.push_back(params.accumulator->accumulate(set_polynomials[i]));
        } else {
            acc_values.push_back((*supplied_accumulators)[i]);
        }
    }

    core::Polynomial gcd = core::Polynomial::zero(r);
    std::vector<core::Polynomial> bezout_coefficients;
    core::Polynomial::multiBezoutBoundedToOne(quotients, gcd, bezout_coefficients);

    std::vector<core::GroupElement> t_hat_witnesses;
    t_hat_witnesses.reserve(params.num_sets);
    for (const core::Polynomial& coefficient : bezout_coefficients) {
        if (coefficient.degree() > q) {
            throw std::runtime_error("Bounded Bézout coefficient exceeds accumulator capacity");
        }
        t_hat_witnesses.push_back(params.accumulator->accumulate(coefficient));
    }

    return VSO_ACC_UnionProof{std::move(q_hat_witnesses), std::move(t_hat_witnesses),
                              std::move(acc_values), normalized_union, params.num_sets};
}

} // namespace

bool VSO_ACC_Union::preflight(
    const ptt::PublicParams& params,
    const VSO_ACC_UnionProof& proof) {
    if (!validContext(params) || params.num_sets < 1 || proof.m != params.num_sets ||
        proof.Q_hat_witnesses.size() != params.num_sets ||
        proof.T_hat_witnesses.size() != params.num_sets ||
        proof.acc_values.size() != params.num_sets ||
        proof.union_set.size() > params.accumulator->getMaxDegree() ||
        !validElement(params.e_gg, params)) {
        return false;
    }

    const mpz_class r = params.modulus;
    std::set<mpz_class> seen;
    for (const mpz_class& value : proof.union_set) {
        if (!seen.insert(normalize(value, r)).second) {
            return false;
        }
    }
    for (const auto& witness : proof.Q_hat_witnesses) {
        if (!validElement(witness, params)) {
            return false;
        }
    }
    for (const auto& witness : proof.T_hat_witnesses) {
        if (!validElement(witness, params)) {
            return false;
        }
    }
    for (const auto& accumulator : proof.acc_values) {
        if (!validElement(accumulator, params)) {
            return false;
        }
    }
    return true;
}

VSO_ACC_UnionProof VSO_ACC_Union::prove(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set) {
    return proveImpl(params, sets, union_set, nullptr);
}

VSO_ACC_UnionProof VSO_ACC_Union::prove(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& union_set,
    const std::vector<core::GroupElement>& acc_values) {
    return proveImpl(params, sets, union_set, &acc_values);
}

bool VSO_ACC_Union::verify(
    const ptt::PublicParams& params,
    const VSO_ACC_UnionProof& proof) {
    return verify(params, proof, nullptr);
}

bool VSO_ACC_Union::verify(
    const ptt::PublicParams& params,
    const VSO_ACC_UnionProof& proof,
    VerifyTimings* timings) {
    using Clock = std::chrono::steady_clock;
    using Milliseconds = std::chrono::duration<double, std::milli>;

    Clock::time_point start;
    Clock::time_point mark;
    if (timings != nullptr) {
        *timings = VerifyTimings{};
        start = Clock::now();
        mark = start;
    }

    const auto lap = [&](double VerifyTimings::*field) {
        if (timings != nullptr) {
            const Clock::time_point now = Clock::now();
            timings->*field = Milliseconds(now - mark).count();
            mark = now;
        }
    };
    const auto reject = [&]() {
        if (timings != nullptr) {
            timings->total_ms = Milliseconds(Clock::now() - start).count();
        }
        return false;
    };

    if (!preflight(params, proof)) {
        return reject();
    }
    lap(&VerifyTimings::sanity_ms);

    const mpz_class r = params.modulus;
    const core::Polynomial y_polynomial = core::Polynomial::fromSet(proof.union_set, r);
    lap(&VerifyTimings::y_expansion_ms);

    const core::GroupElement y_acc = params.accumulator->accumulate(y_polynomial);
    lap(&VerifyTimings::y_commitment_ms);

    const core::GroupElement g = params.pairing_params->getG1Generator();
    const core::GroupElement target = core::GroupElement::pairing(y_acc, g);
    for (size_t i = 0; i < proof.m; ++i) {
        if (core::GroupElement::pairing(proof.Q_hat_witnesses[i], proof.acc_values[i]) !=
            target) {
            lap(&VerifyTimings::divisibility_ms);
            return reject();
        }
    }
    lap(&VerifyTimings::divisibility_ms);

    core::GroupElement bezout_product = core::GroupElement::pairing(
        proof.Q_hat_witnesses[0], proof.T_hat_witnesses[0]);
    for (size_t i = 1; i < proof.m; ++i) {
        bezout_product *= core::GroupElement::pairing(
            proof.Q_hat_witnesses[i], proof.T_hat_witnesses[i]);
    }
    const bool valid = (bezout_product == params.e_gg);
    lap(&VerifyTimings::bezout_ms);

    if (timings != nullptr) {
        timings->total_ms = Milliseconds(Clock::now() - start).count();
    }
    return valid;
}

} // namespace vso
} // namespace ads_vso
