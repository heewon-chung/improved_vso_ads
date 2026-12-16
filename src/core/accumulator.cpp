#include "core/accumulator.h"
#include <stdexcept>
#include <sstream>

namespace ads_vso {
namespace core {

// ========== Constructor & Destructor ==========

PolyAccumulator::PolyAccumulator(PairingParams* p)
    : params(p), max_degree(0), is_setup(false) {
    if (!params || !params->isInitialized()) {
        throw std::invalid_argument("Invalid or uninitialized PairingParams");
    }
}

PolyAccumulator::PolyAccumulator(PolyAccumulator&& other) noexcept
    : params(other.params),
      g_alpha_powers(std::move(other.g_alpha_powers)),
      max_degree(other.max_degree),
      is_setup(other.is_setup) {
    other.is_setup = false;
}

PolyAccumulator& PolyAccumulator::operator=(PolyAccumulator&& other) noexcept {
    if (this != &other) {
        params = other.params;
        g_alpha_powers = std::move(other.g_alpha_powers);
        max_degree = other.max_degree;
        is_setup = other.is_setup;
        other.is_setup = false;
    }
    return *this;
}

// ========== Setup Phase ==========

void PolyAccumulator::setup(size_t max_deg, const mpz_class& alpha) {
    if (!params || !params->isInitialized()) {
        throw std::runtime_error("PairingParams not initialized");
    }

    max_degree = max_deg;
    g_alpha_powers.clear();
    g_alpha_powers.reserve(max_degree + 1);

    // Get group order for exponent reduction
    mpz_class group_order = params->getGroupOrder();

    // Compute alpha^i mod group_order for each i
    mpz_class alpha_power = 1;  // alpha^0 = 1

    // Get generator
    GroupElement g = params->getG1Generator();

    for (size_t i = 0; i <= max_degree; ++i) {
        // Compute g^{alpha^i}
        GroupElement g_alpha_i = g.pow(alpha_power % group_order);
        g_alpha_powers.push_back(std::move(g_alpha_i));

        // Update alpha_power for next iteration
        alpha_power = (alpha_power * alpha) % group_order;
    }

    is_setup = true;
}

// ========== Commitment (Accumulation) ==========

GroupElement PolyAccumulator::accumulate(const Polynomial& poly) const {
    if (!is_setup) {
        throw std::runtime_error("Accumulator not set up");
    }

    const mpz_class group_order = params->getGroupOrder();
    if (poly.getModulus() != group_order) {
        throw std::invalid_argument("Polynomial modulus must equal the scalar group order");
    }

    size_t degree = poly.degree();
    if (degree > max_degree) {
        throw std::invalid_argument("Polynomial degree exceeds max_degree");
    }

    const auto& coeffs = poly.getCoeffs();
    // Handle zero polynomial
    if (coeffs.empty() || (coeffs.size() == 1 && coeffs[0] == 0)) {
        return GroupElement::identity(params);
    }

    // Use multi-exponentiation: g^{P(α)} = ∏ᵢ (g^{α^i})^{cᵢ}
    std::vector<GroupElement> bases;
    std::vector<mpz_class> exps;

    for (size_t i = 0; i < coeffs.size(); ++i) {
        mpz_class coeff = coeffs[i] % group_order;
        if (coeff != 0) {
            bases.push_back(g_alpha_powers[i]);
            exps.push_back(coeff);
        }
    }

    if (bases.empty()) {
        return GroupElement::identity(params);
    }

    return multiExp(bases, exps, group_order);
}

GroupElement PolyAccumulator::accumulateSet(const std::vector<mpz_class>& set,
                                           const mpz_class& modulus) const {
    if (!is_setup) {
        throw std::runtime_error("Accumulator not set up");
    }

    // Convert set to polynomial: S(x) = ∏(x - s)
    Polynomial poly = Polynomial::fromSet(set, modulus);

    // Accumulate
    return accumulate(poly);
}

GroupElement PolyAccumulator::accumulatePublic(
    const Polynomial& poly,
    const std::vector<GroupElement>& g_alpha_powers,
    const mpz_class& group_order,
    PairingParams* params
) {
    if (g_alpha_powers.empty()) {
        throw std::invalid_argument("Empty public parameters");
    }

    if (poly.getModulus() != group_order) {
        throw std::invalid_argument("Polynomial modulus must equal the scalar group order");
    }

    size_t degree = poly.degree();
    if (degree >= g_alpha_powers.size()) {
        throw std::invalid_argument("Polynomial degree exceeds available powers");
    }

    const auto& coeffs = poly.getCoeffs();

    // Handle zero polynomial
    if (coeffs.empty() || (coeffs.size() == 1 && coeffs[0] == 0)) {
        return GroupElement::identity(params);
    }

    // Use multi-exponentiation
    std::vector<GroupElement> bases;
    std::vector<mpz_class> exps;

    for (size_t i = 0; i < coeffs.size(); ++i) {
        mpz_class coeff = coeffs[i] % group_order;
        if (coeff != 0) {
            bases.push_back(g_alpha_powers[i]);
            exps.push_back(coeff);
        }
    }

    if (bases.empty()) {
        return GroupElement::identity(params);
    }

    return multiExp(bases, exps, group_order);
}

// ========== Verification ==========

bool PolyAccumulator::verifyPairing(const GroupElement& A, const GroupElement& B,
                                   const GroupElement& C, const GroupElement& D) const {
    return GroupElement::checkPairingEquality(A, B, C, D);
}

// ========== Multi-Exponentiation ==========

GroupElement PolyAccumulator::multiExp(const std::vector<GroupElement>& bases,
                                      const std::vector<mpz_class>& exps,
                                      const mpz_class& group_order) {
    if (bases.size() != exps.size()) {
        throw std::invalid_argument("bases and exps must have same size");
    }
    if (bases.empty()) {
        throw std::invalid_argument("Empty bases vector");
    }

    // Reduce exponents mod group_order, then delegate to GroupElement::multiExp (Pippenger)
    PairingParams* params = const_cast<PairingParams*>(bases[0].getParams());

    std::vector<mpz_class> reduced_exps(exps.size());
    for (size_t i = 0; i < exps.size(); ++i) {
        reduced_exps[i] = exps[i] % group_order;
    }

    return GroupElement::multiExp(bases, reduced_exps, params);
}

// ========== Utilities ==========

std::vector<std::string> PolyAccumulator::exportPublicParams() const {
    if (!is_setup) {
        return {};
    }

    std::vector<std::string> result;
    result.reserve(g_alpha_powers.size());

    for (const auto& elem : g_alpha_powers) {
        result.push_back(elem.toHex());
    }

    return result;
}

} // namespace core
} // namespace ads_vso
