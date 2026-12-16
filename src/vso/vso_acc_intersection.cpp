#include "vso/vso_acc_intersection.h"
#include "vsi_fold_internal.h"

#include <openssl/evp.h>

#include <chrono>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ads_vso {
namespace vso {

namespace {

constexpr char kTranscriptTag[] = "IVSO-VSI-FS-v2";
constexpr char kIntersectionQuery[] = "IntersectionAll";

mpz_class normalize(const mpz_class& value, const mpz_class& modulus) {
    mpz_class result = value % modulus;
    if (result < 0) {
        result += modulus;
    }
    return result;
}

bool isOwnedBy(const core::GroupElement& value, const ptt::PublicParams& params) {
    return value.isInitialized() && value.getParams() == params.pairing_params;
}

bool validPublicParams(const ptt::PublicParams& params) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized() ||
        params.accumulator == nullptr || !params.accumulator->isSetup() ||
        params.accumulator->getParams() != params.pairing_params || params.num_sets < 1 ||
        params.pk_encoding.empty() || !isOwnedBy(params.root_digest, params)) {
        return false;
    }
    const mpz_class r = params.pairing_params->getGroupOrder();
    return r > 1 && params.modulus == r;
}

std::vector<std::vector<mpz_class>> canonicalSets(
    const std::vector<std::vector<int>>& sets,
    const mpz_class& modulus) {
    std::vector<std::vector<mpz_class>> normalized;
    normalized.reserve(sets.size());
    for (const auto& set : sets) {
        std::set<mpz_class> seen;
        std::vector<mpz_class> values;
        values.reserve(set.size());
        for (int value : set) {
            const mpz_class canonical = normalize(mpz_class(value), modulus);
            if (!seen.insert(canonical).second) {
                throw std::invalid_argument("Input set contains duplicate scalar residues");
            }
            values.push_back(canonical);
        }
        normalized.push_back(std::move(values));
    }
    return normalized;
}

std::vector<mpz_class> canonicalClaim(const std::vector<int>& values,
                                      const mpz_class& modulus) {
    std::set<mpz_class> seen;
    std::vector<mpz_class> result;
    result.reserve(values.size());
    for (int value : values) {
        const mpz_class canonical = normalize(mpz_class(value), modulus);
        if (!seen.insert(canonical).second) {
            throw std::invalid_argument("Claimed intersection contains duplicate scalar residues");
        }
        result.push_back(canonical);
    }
    return result;
}

std::set<mpz_class> asSet(const std::vector<mpz_class>& values) {
    return std::set<mpz_class>(values.begin(), values.end());
}

uint64_t checkedU64(size_t value) {
    if constexpr (sizeof(size_t) > sizeof(uint64_t)) {
        if (value > static_cast<size_t>(std::numeric_limits<uint64_t>::max())) {
            throw std::invalid_argument("Transcript length is not representable as U64");
        }
    }
    return static_cast<uint64_t>(value);
}

void appendU64(std::vector<unsigned char>& out, uint64_t value) {
    for (int shift = 56; shift >= 0; shift -= 8) {
        out.push_back(static_cast<unsigned char>((value >> shift) & 0xffU));
    }
}

void appendBytes(std::vector<unsigned char>& out,
                 const unsigned char* bytes,
                 size_t length) {
    appendU64(out, checkedU64(length));
    if (length != 0) {
        out.insert(out.end(), bytes, bytes + length);
    }
}

void appendLiteral(std::vector<unsigned char>& out, const char* literal) {
    const size_t length = std::strlen(literal);
    appendBytes(out, reinterpret_cast<const unsigned char*>(literal), length);
}

void appendElement(std::vector<unsigned char>& out, const core::GroupElement& element) {
    if (!element.isInitialized()) {
        throw std::invalid_argument("Cannot encode an uninitialized group element");
    }
    std::vector<unsigned char> bytes(element.sizeInBytes());
    const size_t written = element.toBytes(bytes.data());
    if (written != bytes.size()) {
        throw std::runtime_error("Group element serialization length changed unexpectedly");
    }
    appendBytes(out, bytes.data(), bytes.size());
}

void appendZr(std::vector<unsigned char>& out,
              const mpz_class& value,
              const mpz_class& modulus,
              size_t width) {
    const mpz_class canonical = normalize(value, modulus);
    const size_t start = out.size();
    out.resize(start + width, 0);
    if (canonical == 0) {
        return;
    }

    const size_t encoded_width =
        (mpz_sizeinbase(canonical.get_mpz_t(), 2) + 7) / 8;
    if (encoded_width > width) {
        throw std::runtime_error("Canonical scalar does not fit the fixed transcript width");
    }
    std::vector<unsigned char> encoded(encoded_width);
    size_t written = 0;
    mpz_export(encoded.data(), &written, 1, 1, 1, 0, canonical.get_mpz_t());
    if (written != encoded_width) {
        throw std::runtime_error("Canonical scalar serialization length changed unexpectedly");
    }
    std::memcpy(out.data() + start + width - written, encoded.data(), written);
}

VSO_ACC_IntersectionProof proveImpl(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection,
    const std::vector<core::GroupElement>* supplied_accumulators) {
    if (!validPublicParams(params) || sets.size() != params.num_sets) {
        throw std::invalid_argument("VSO intersection input does not match trusted PublicParams");
    }

    const mpz_class r = params.pairing_params->getGroupOrder();
    const size_t q = params.accumulator->getMaxDegree();
    const std::vector<std::vector<mpz_class>> normalized_sets = canonicalSets(sets, r);
    const std::vector<mpz_class> normalized_intersection = canonicalClaim(intersection, r);
    if (normalized_intersection.size() > q) {
        throw std::invalid_argument("Claimed intersection exceeds accumulator capacity");
    }
    for (const auto& set : normalized_sets) {
        if (set.size() > q) {
            throw std::invalid_argument("Input set exceeds accumulator capacity");
        }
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
            if (!isOwnedBy(value, params)) {
                throw std::invalid_argument("Preauthenticated accumulator is foreign or uninitialized");
            }
        }
    }

    const std::set<mpz_class> intersection_set = asSet(normalized_intersection);
    std::vector<std::vector<mpz_class>> quotient_coefficients;
    std::vector<core::GroupElement> acc_values;
    quotient_coefficients.reserve(params.num_sets);
    acc_values.reserve(params.num_sets);

    for (size_t i = 0; i < params.num_sets; ++i) {
        std::vector<mpz_class> difference;
        difference.reserve(normalized_sets[i].size());
        for (const auto& value : normalized_sets[i]) {
            if (intersection_set.find(value) == intersection_set.end()) {
                difference.push_back(value);
            }
        }

        // Paper IntQuery expands the true difference directly. In particular,
        // this never computes a quotient/remainder from a claimed G polynomial.
        const core::Polynomial difference_poly = core::Polynomial::fromSet(difference, r);
        quotient_coefficients.push_back(difference_poly.getCoeffs());

        if (supplied_accumulators == nullptr) {
            const core::Polynomial set_poly = core::Polynomial::fromSet(normalized_sets[i], r);
            acc_values.push_back(params.accumulator->accumulate(set_poly));
        } else {
            acc_values.push_back((*supplied_accumulators)[i]);
        }
    }

    return VSO_ACC_IntersectionProof{std::move(quotient_coefficients),
                                      std::move(acc_values),
                                      normalized_intersection,
                                      params.num_sets};
}

} // namespace

std::vector<mpz_class> detail::foldWeightedCoefficients(
    const std::vector<std::vector<mpz_class>>& weighted_coefficients,
    const mpz_class& r) {
    if (weighted_coefficients.empty()) {
        throw std::invalid_argument("VSI coefficient fold requires at least one vector");
    }
    if (r <= 1) {
        throw std::invalid_argument("VSI coefficient fold requires a scalar order greater than one");
    }

    size_t result_length = 0;
    for (const auto& coefficients : weighted_coefficients) {
        if (coefficients.size() > result_length) {
            result_length = coefficients.size();
        }
    }

    std::vector<mpz_class> folded(result_length, 0);
    for (const auto& coefficients : weighted_coefficients) {
        for (size_t k = 0; k < coefficients.size(); ++k) {
            folded[k] = (folded[k] + coefficients[k]) % r;
        }
    }
    return folded;
}

size_t VSO_ACC_IntersectionProof::coeffCount() const {
    size_t total = 0;
    for (const auto& coefficients : S_dot_coeffs) {
        total += coefficients.size();
    }
    return total;
}

VSO_ACC_IntersectionProof VSO_ACC_Intersection::prove(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection) {
    return proveImpl(params, sets, intersection, nullptr);
}

VSO_ACC_IntersectionProof VSO_ACC_Intersection::prove(
    const ptt::PublicParams& params,
    const std::vector<std::vector<int>>& sets,
    const std::vector<int>& intersection,
    const std::vector<core::GroupElement>& acc_values) {
    return proveImpl(params, sets, intersection, &acc_values);
}

size_t VSO_ACC_Intersection::zrBytes(const mpz_class& r) {
    if (r <= 0) {
        throw std::invalid_argument("Z_r transcript encoding requires a positive modulus");
    }
    return (mpz_sizeinbase(r.get_mpz_t(), 2) + 7) / 8;
}

std::vector<unsigned char> VSO_ACC_Intersection::buildTranscript(
    const ptt::PublicParams& params,
    const VSO_ACC_IntersectionProof& proof) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized()) {
        throw std::invalid_argument("Cannot build a VSI transcript without initialized pairing parameters");
    }
    const mpz_class r = params.pairing_params->getGroupOrder();
    const size_t width = zrBytes(r);

    std::vector<unsigned char> transcript;
    appendLiteral(transcript, kTranscriptTag);
    appendBytes(transcript, params.pk_encoding.data(), params.pk_encoding.size());
    appendElement(transcript, params.root_digest);
    appendLiteral(transcript, kIntersectionQuery);
    appendU64(transcript, checkedU64(params.num_sets));
    appendU64(transcript, checkedU64(params.num_sets));
    for (size_t index = 1; index <= params.num_sets; ++index) {
        appendU64(transcript, checkedU64(index));
    }
    appendU64(transcript, checkedU64(proof.acc_values.size()));
    for (const auto& value : proof.acc_values) {
        appendElement(transcript, value);
    }
    appendU64(transcript, checkedU64(proof.intersection.size()));
    for (const auto& value : proof.intersection) {
        appendZr(transcript, value, r, width);
    }
    appendU64(transcript, checkedU64(proof.S_dot_coeffs.size()));
    for (const auto& coefficients : proof.S_dot_coeffs) {
        appendU64(transcript, checkedU64(coefficients.size()));
        for (const auto& coefficient : coefficients) {
            appendZr(transcript, coefficient, r, width);
        }
    }
    return transcript;
}

std::vector<mpz_class> VSO_ACC_Intersection::deriveWeights(
    const ptt::PublicParams& params,
    const VSO_ACC_IntersectionProof& proof) {
    if (params.pairing_params == nullptr || !params.pairing_params->isInitialized()) {
        throw std::invalid_argument("Cannot derive VSI weights without initialized pairing parameters");
    }
    const mpz_class r = params.pairing_params->getGroupOrder();
    if (r <= 1) {
        throw std::invalid_argument("VSI weight derivation requires a scalar order greater than one");
    }
    const std::vector<unsigned char> transcript = buildTranscript(params, proof);

    using EvpContext = std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)>;
    EvpContext base(EVP_MD_CTX_new(), &EVP_MD_CTX_free);
    if (!base || EVP_DigestInit_ex(base.get(), EVP_sha256(), nullptr) != 1 ||
        EVP_DigestUpdate(base.get(), transcript.data(), transcript.size()) != 1) {
        throw std::runtime_error("SHA-256 transcript hashing failed");
    }

    std::vector<mpz_class> weights;
    weights.reserve(params.num_sets);
    for (size_t index = 1; index <= params.num_sets; ++index) {
        std::vector<unsigned char> encoded_index;
        appendU64(encoded_index, checkedU64(index));

        EvpContext context(EVP_MD_CTX_new(), &EVP_MD_CTX_free);
        unsigned char digest[EVP_MAX_MD_SIZE];
        unsigned int digest_size = 0;
        if (!context || EVP_MD_CTX_copy_ex(context.get(), base.get()) != 1 ||
            EVP_DigestUpdate(context.get(), encoded_index.data(), encoded_index.size()) != 1 ||
            EVP_DigestFinal_ex(context.get(), digest, &digest_size) != 1) {
            throw std::runtime_error("SHA-256 weight derivation failed");
        }

        mpz_class hash_value;
        mpz_import(hash_value.get_mpz_t(), digest_size, 1, 1, 1, 0, digest);
        weights.push_back((hash_value % (r - 1)) + 1);
    }
    return weights;
}

bool VSO_ACC_Intersection::verify(
    const ptt::PublicParams& params,
    const VSO_ACC_IntersectionProof& proof) {
    return verify(params, proof, nullptr);
}

bool VSO_ACC_Intersection::verify(
    const ptt::PublicParams& params,
    const VSO_ACC_IntersectionProof& proof,
    VerifyTimings* timings) {
    using Clock = std::chrono::steady_clock;
    using Milliseconds = std::chrono::duration<double, std::milli>;

    Clock::time_point start;
    Clock::time_point mark;
    if (timings != nullptr) {
        *timings = VerifyTimings();
        start = Clock::now();
        mark = start;
    }

    const auto lap = [&](double VerifyTimings::* field) {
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

    if (!validPublicParams(params)) {
        return reject();
    }
    const mpz_class r = params.pairing_params->getGroupOrder();
    const size_t q = params.accumulator->getMaxDegree();

    // V1: all shape, ownership, degree, and canonical-residue checks occur
    // before any pairing dispatch.
    if (proof.m != params.num_sets || proof.m < 1 ||
        proof.acc_values.size() != proof.m || proof.S_dot_coeffs.size() != proof.m ||
        proof.intersection.size() > q) {
        return reject();
    }
    {
        std::set<mpz_class> seen;
        for (const auto& value : proof.intersection) {
            if (!seen.insert(normalize(value, r)).second) {
                return reject();
            }
        }
    }
    for (size_t i = 0; i < proof.m; ++i) {
        if (!isOwnedBy(proof.acc_values[i], params)) {
            return reject();
        }
        const auto& coefficients = proof.S_dot_coeffs[i];
        if (coefficients.empty() || coefficients.size() - 1 > q) {
            return reject();
        }
        bool all_zero = true;
        for (const auto& coefficient : coefficients) {
            if (normalize(coefficient, r) != 0) {
                all_zero = false;
                break;
            }
        }
        if (all_zero) {
            return reject();
        }
    }
    lap(&VerifyTimings::sanity_ms);

    // V2: the quotient GCD must be exactly the monic constant one. Starting
    // from makeMonic also handles the permitted m=1 nonzero-constant case.
    std::vector<core::Polynomial> quotient_polynomials;
    quotient_polynomials.reserve(proof.m);
    for (const auto& coefficients : proof.S_dot_coeffs) {
        quotient_polynomials.emplace_back(coefficients, r);
    }
    if (!verifyCoprimality(quotient_polynomials)) {
        return reject();
    }
    lap(&VerifyTimings::gcd_ms);

    // V3: Fiat--Shamir weights bind the cached complete public key, trusted
    // root, fixed full query, answer, and every transmitted coefficient slot.
    const std::vector<mpz_class> weights = deriveWeights(params, proof);
    lap(&VerifyTimings::weights_ms);

    // V4: weight each quotient vector by rho. V5 folds those weighted vectors
    // across polynomials according to the new Remark 4 relation.
    std::vector<std::vector<mpz_class>> weighted_coefficients;
    weighted_coefficients.reserve(proof.m);
    for (size_t i = 0; i < proof.m; ++i) {
        std::vector<mpz_class> weighted;
        weighted.reserve(proof.S_dot_coeffs[i].size());
        for (const auto& coefficient : proof.S_dot_coeffs[i]) {
            weighted.push_back((weights[i] * normalize(coefficient, r)) % r);
        }
        weighted_coefficients.push_back(std::move(weighted));
    }
    lap(&VerifyTimings::weight_coefficients_ms);

    // V5 (new Remark 4): fold the weighted coefficient vectors in Z_r, then
    // evaluate one public commitment for W(X) = sum_i rho_i * S_dot_i(X).
    const std::vector<mpz_class> folded =
        detail::foldWeightedCoefficients(weighted_coefficients, r);
    lap(&VerifyTimings::fold_sum_ms);

    const core::GroupElement lhs_commit =
        params.accumulator->accumulate(core::Polynomial(folded, r));
    lap(&VerifyTimings::fold_multiexp_ms);

    const core::GroupElement rhs = core::GroupElement::multiExp(
        proof.acc_values, weights, params.pairing_params);
    lap(&VerifyTimings::rhs_multiexp_ms);

    const core::Polynomial intersection_poly =
        core::Polynomial::fromSet(proof.intersection, r);
    const core::GroupElement intersection_acc =
        params.accumulator->accumulate(intersection_poly);
    const core::GroupElement g = params.pairing_params->getG1Generator();
    lap(&VerifyTimings::g_acc_ms);

    const core::GroupElement lhs_pairing =
        core::GroupElement::pairing(intersection_acc, lhs_commit);
    const core::GroupElement rhs_pairing = core::GroupElement::pairing(rhs, g);
    const bool accepted = lhs_pairing == rhs_pairing;
    lap(&VerifyTimings::pairing_ms);

    if (timings != nullptr) {
        timings->total_ms = Milliseconds(Clock::now() - start).count();
    }
    return accepted;
}

bool VSO_ACC_Intersection::verifyCoprimality(
    const std::vector<core::Polynomial>& quotient_polynomials) {
    if (quotient_polynomials.empty()) {
        return false;
    }

    core::Polynomial gcd_poly = quotient_polynomials.front().makeMonic();
    for (size_t i = 1; i < quotient_polynomials.size(); ++i) {
        gcd_poly = core::Polynomial::gcd(gcd_poly, quotient_polynomials[i]);
    }
    const auto& coefficients = gcd_poly.getCoeffs();
    return gcd_poly.degree() == 0 && coefficients.size() == 1 && coefficients[0] == 1;
}

} // namespace vso
} // namespace ads_vso
