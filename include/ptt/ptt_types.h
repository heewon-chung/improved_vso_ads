#ifndef ADS_VSO_PTT_TYPES_H
#define ADS_VSO_PTT_TYPES_H

#include "core/accumulator.h"
#include "core/pairing.h"
#include "core/polynomial.h"

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ads_vso {
namespace ptt {

namespace detail {

inline void appendU64(std::vector<unsigned char>& out, uint64_t value) {
    for (int shift = 56; shift >= 0; shift -= 8) {
        out.push_back(static_cast<unsigned char>((value >> shift) & 0xffU));
    }
}

inline void appendBytes(std::vector<unsigned char>& out,
                        const unsigned char* bytes,
                        size_t length) {
    if (length > std::numeric_limits<uint64_t>::max()) {
        throw std::invalid_argument("Public-key encoding length is not representable as U64");
    }
    appendU64(out, static_cast<uint64_t>(length));
    if (length != 0) {
        out.insert(out.end(), bytes, bytes + length);
    }
}

inline void appendString(std::vector<unsigned char>& out, const char* literal) {
    const std::string text(literal);
    appendBytes(out, reinterpret_cast<const unsigned char*>(text.data()), text.size());
}

inline void appendElement(std::vector<unsigned char>& out, const core::GroupElement& element) {
    if (!element.isInitialized()) {
        throw std::invalid_argument("Cannot encode an uninitialized group element");
    }
    std::vector<unsigned char> bytes(element.sizeInBytes());
    element.toBytes(bytes.data());
    appendBytes(out, bytes.data(), bytes.size());
}

inline void appendMinimalUnsigned(std::vector<unsigned char>& out, const mpz_class& value) {
    if (value < 0) {
        throw std::invalid_argument("Cannot encode a negative public scalar");
    }
    const size_t length = value == 0
        ? 1
        : (mpz_sizeinbase(value.get_mpz_t(), 2) + 7) / 8;
    std::vector<unsigned char> bytes(length, 0);
    if (value != 0) {
        size_t written = 0;
        mpz_export(bytes.data(), &written, 1, 1, 1, 0, value.get_mpz_t());
    }
    appendBytes(out, bytes.data(), bytes.size());
}

inline core::PairingParams* validatePublicParamsInputs(
    core::PairingParams* pairing_params,
    const core::PolyAccumulator* accumulator,
    const core::GroupElement& trusted_root,
    size_t num_sets) {
    if (pairing_params == nullptr || !pairing_params->isInitialized() ||
        accumulator == nullptr || !accumulator->isSetup() ||
        accumulator->getParams() != pairing_params || num_sets < 1 ||
        !trusted_root.isInitialized() || trusted_root.getParams() != pairing_params) {
        throw std::invalid_argument("Invalid PublicParams construction inputs");
    }
    return pairing_params;
}

} // namespace detail

inline std::vector<unsigned char> encodePublicKey(
    const core::PairingParams* pairing_params,
    const core::PolyAccumulator* accumulator,
    const mpz_class& modulus) {
    const size_t q = accumulator->getMaxDegree();
    const auto& powers = accumulator->getPublicParams();
    if (powers.size() != q + 1 || powers.empty()) {
        throw std::invalid_argument("Accumulator public powers are incomplete");
    }

    std::vector<unsigned char> encoding;
    detail::appendString(encoding, "IVSO-PK-v1");
    detail::appendString(encoding, "PBC-Type-A-symmetric");
    const std::string exported = pairing_params->exportParams();
    detail::appendBytes(encoding, reinterpret_cast<const unsigned char*>(exported.data()),
                        exported.size());
    detail::appendMinimalUnsigned(encoding, modulus);
    detail::appendU64(encoding, static_cast<uint64_t>(q));
    detail::appendString(encoding, "ADS:SHA256-PBC-mod-r-zero-to-one");
    detail::appendString(encoding, "VSI:SHA256-mod-(r-1)-plus-one");
    detail::appendElement(encoding, powers[0]);
    detail::appendU64(encoding, static_cast<uint64_t>(q + 1));
    for (const auto& power : powers) {
        detail::appendElement(encoding, power);
    }
    return encoding;
}

/** Shared trusted public context for both PTT and VSO protocols. */
struct PublicParams {
    core::PairingParams* pairing_params;                 // non-owning
    const core::PolyAccumulator* accumulator;            // public powers only
    mpz_class modulus;                                   // scalar order r
    core::GroupElement root_digest;                      // trusted owner root
    size_t num_sets;                                     // trusted real m
    core::GroupElement e_gg;                             // setup cache for VSO union
    std::vector<unsigned char> pk_encoding;              // canonical public-key bytes

    PublicParams(core::PairingParams* pp,
                 const core::PolyAccumulator* acc,
                 const core::GroupElement& trusted_root,
                 size_t m)
        : pairing_params(detail::validatePublicParamsInputs(pp, acc, trusted_root, m)),
          accumulator(acc),
          modulus(pairing_params->getGroupOrder()),
          root_digest(trusted_root),
          num_sets(m),
          e_gg(core::GroupElement::pairing(pairing_params->getG1Generator(),
                                            pairing_params->getG1Generator())),
          pk_encoding(ptt::encodePublicKey(pairing_params, accumulator, modulus)) {}
};

/** One PTT path; delta excludes the root and has the same length as omega. */
struct AuthenticationPath {
    std::vector<core::GroupElement> delta;
    std::vector<core::GroupElement> omega;
    size_t leaf_index = 0;

    size_t depth() const { return omega.size(); }
    size_t witnessCount() const { return omega.size(); }
};

} // namespace ptt
} // namespace ads_vso

#endif // ADS_VSO_PTT_TYPES_H
