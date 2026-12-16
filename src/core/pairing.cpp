#include "core/pairing.h"
#include <array>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <sstream>
#include <cstring>
#include <iomanip>
#include <openssl/sha.h>
#include <utility>

namespace ads_vso {
namespace core {

namespace {
thread_local PairingCounters pairing_counters;

std::string serializeParameterEncoding(pbc_param_t param) {
    using FileHandle = std::unique_ptr<FILE, decltype(&std::fclose)>;
    FileHandle output(std::tmpfile(), &std::fclose);
    if (!output) {
        throw std::runtime_error("Failed to create a temporary stream for PBC parameters");
    }

    pbc_param_out_str(output.get(), param);
    if (std::fflush(output.get()) != 0 || std::ferror(output.get()) != 0) {
        throw std::runtime_error("Failed to write canonical PBC parameters");
    }
    std::rewind(output.get());
    if (std::ferror(output.get()) != 0) {
        throw std::runtime_error("Failed to rewind canonical PBC parameters");
    }

    std::string encoding;
    std::array<char, 4096> chunk{};
    while (true) {
        const size_t count = std::fread(chunk.data(), 1, chunk.size(), output.get());
        encoding.append(chunk.data(), count);
        if (count != chunk.size()) {
            if (std::ferror(output.get()) != 0) {
                throw std::runtime_error("Failed to read canonical PBC parameters");
            }
            break;
        }
    }
    if (encoding.empty()) {
        throw std::runtime_error("PBC emitted an empty parameter encoding");
    }
    return encoding;
}
}

void resetPairingCounters() {
    pairing_counters = PairingCounters{};
}

PairingCounters getPairingCounters() {
    return pairing_counters;
}

// ========== PairingParams Implementation ==========

PairingParams::PairingParams(int rbits, int qbits) : initialized(false) {
    // Generate Type A pairing parameters
    // Type A: symmetric pairing, G1 = G2, efficient for testing
    pbc_param_t param;
    pbc_param_init_a_gen(param, rbits, qbits);

    try {
        parameter_encoding = serializeParameterEncoding(param);
    } catch (...) {
        pbc_param_clear(param);
        throw;
    }

    // Initialize pairing
    pairing_init_pbc_param(pairing, param);
    pbc_param_clear(param);

    // Initialize generators
    element_init_G1(g1_gen, pairing);
    element_init_G2(g2_gen, pairing);

    // Set to random generators
    element_random(g1_gen);
    element_random(g2_gen);

    initialized = true;
}

PairingParams::PairingParams(const std::string& param_str) : initialized(false) {
    // Initialize from parameter string
    pbc_param_t param;
    if (pbc_param_init_set_str(param, param_str.c_str()) != 0) {
        throw std::invalid_argument("Failed to parse PBC parameter string");
    }

    try {
        // Preserve the successfully parsed parameter bytes exactly as supplied.
        parameter_encoding = param_str;
    } catch (...) {
        pbc_param_clear(param);
        throw;
    }

    pairing_init_pbc_param(pairing, param);
    pbc_param_clear(param);

    // Initialize generators
    element_init_G1(g1_gen, pairing);
    element_init_G2(g2_gen, pairing);
    element_random(g1_gen);
    element_random(g2_gen);

    initialized = true;
}

PairingParams::~PairingParams() {
    if (initialized) {
        element_clear(g1_gen);
        element_clear(g2_gen);
        pairing_clear(pairing);
        initialized = false;
    }
}

PairingParams::PairingParams(PairingParams&& other) noexcept
    : initialized(other.initialized),
      parameter_encoding(std::move(other.parameter_encoding)) {
    if (initialized) {
        // Transfer ownership (shallow copy of PBC structures)
        memcpy(&pairing, &other.pairing, sizeof(pairing_t));
        memcpy(&g1_gen, &other.g1_gen, sizeof(element_t));
        memcpy(&g2_gen, &other.g2_gen, sizeof(element_t));

        // Mark other as moved-from
        other.initialized = false;
    }
}

PairingParams& PairingParams::operator=(PairingParams&& other) noexcept {
    if (this != &other) {
        // Clean up existing resources
        if (initialized) {
            element_clear(g1_gen);
            element_clear(g2_gen);
            pairing_clear(pairing);
        }

        // Transfer ownership
        initialized = other.initialized;
        parameter_encoding = std::move(other.parameter_encoding);
        if (initialized) {
            memcpy(&pairing, &other.pairing, sizeof(pairing_t));
            memcpy(&g1_gen, &other.g1_gen, sizeof(element_t));
            memcpy(&g2_gen, &other.g2_gen, sizeof(element_t));

            other.initialized = false;
        }
    }
    return *this;
}

GroupElement PairingParams::getG1Generator() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }

    GroupElement g(const_cast<PairingParams*>(this));
    element_init_same_as(g.getElement(), const_cast<element_t&>(g1_gen));
    element_set(g.getElement(), const_cast<element_t&>(g1_gen));
    return g;
}

GroupElement PairingParams::getG2Generator() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }

    GroupElement g(const_cast<PairingParams*>(this));
    element_init_same_as(g.getElement(), const_cast<element_t&>(g2_gen));
    element_set(g.getElement(), const_cast<element_t&>(g2_gen));
    return g;
}

mpz_class PairingParams::getGroupOrder() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }

    // Access group order from pairing structure
    mpz_class result(pairing->r);
    return result;
}

mpz_class PairingParams::getFieldOrder() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }

    // Historical API compatibility: protocol scalar arithmetic is over Z_r.
    mpz_class result(pairing->r);
    return result;
}

size_t PairingParams::getG1ElementSize() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }
    return pairing_length_in_bytes_G1(const_cast<pairing_t&>(pairing));
}

size_t PairingParams::getG2ElementSize() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }
    return pairing_length_in_bytes_G2(const_cast<pairing_t&>(pairing));
}

size_t PairingParams::getGTElementSize() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }
    return pairing_length_in_bytes_GT(const_cast<pairing_t&>(pairing));
}

std::string PairingParams::exportParams() const {
    if (!initialized) {
        throw std::runtime_error("PairingParams not initialized");
    }

    return parameter_encoding;
}

// ========== GroupElement Implementation ==========

GroupElement::GroupElement()
    : params(nullptr), elem_initialized(false), group_type(GroupType::G1) {}

GroupElement::GroupElement(PairingParams* p)
    : params(p), elem_initialized(false), group_type(GroupType::G1) {
    if (!params || !params->isInitialized()) {
        throw std::invalid_argument("Invalid or uninitialized PairingParams");
    }

    element_init_G1(elem, params->getPairing());
    element_set1(elem);  // Set to identity
    elem_initialized = true;
}

GroupElement::GroupElement(PairingParams* p, GroupType type, bool skip_init)
    : params(p), elem_initialized(false), group_type(type) {
    if (!skip_init) {
        if (!params || !params->isInitialized()) {
            throw std::invalid_argument("Invalid or uninitialized PairingParams");
        }

        // Initialize based on group type
        switch (group_type) {
            case GroupType::G1:
                element_init_G1(elem, params->getPairing());
                break;
            case GroupType::G2:
                element_init_G2(elem, params->getPairing());
                break;
            case GroupType::GT:
                element_init_GT(elem, params->getPairing());
                break;
        }
        elem_initialized = true;
    }
}

GroupElement::GroupElement(const GroupElement& other)
    : params(other.params), elem_initialized(false), group_type(other.group_type) {
    if (other.elem_initialized) {
        element_init_same_as(elem, const_cast<element_t&>(other.elem));
        element_set(elem, const_cast<element_t&>(other.elem));
        elem_initialized = true;
    }
}

GroupElement& GroupElement::operator=(const GroupElement& other) {
    if (this != &other) {
        // Clean up existing element
        if (elem_initialized) {
            element_clear(elem);
            elem_initialized = false;
        }

        // Copy from other
        params = other.params;
        group_type = other.group_type;
        if (other.elem_initialized) {
            element_init_same_as(elem, const_cast<element_t&>(other.elem));
            element_set(elem, const_cast<element_t&>(other.elem));
            elem_initialized = true;
        }
    }
    return *this;
}

GroupElement::GroupElement(GroupElement&& other) noexcept
    : params(other.params), elem_initialized(other.elem_initialized), group_type(other.group_type) {
    if (elem_initialized) {
        memcpy(&elem, &other.elem, sizeof(element_t));
        other.elem_initialized = false;
    }
}

GroupElement& GroupElement::operator=(GroupElement&& other) noexcept {
    if (this != &other) {
        if (elem_initialized) {
            element_clear(elem);
        }

        params = other.params;
        elem_initialized = other.elem_initialized;
        group_type = other.group_type;

        if (elem_initialized) {
            memcpy(&elem, &other.elem, sizeof(element_t));
            other.elem_initialized = false;
        }
    }
    return *this;
}

GroupElement::~GroupElement() {
    if (elem_initialized) {
        element_clear(elem);
        elem_initialized = false;
    }
}

// ========== Factory Methods ==========

GroupElement GroupElement::identity(PairingParams* params) {
    GroupElement g(params);
    element_set1(g.elem);
    return g;
}

GroupElement GroupElement::randomG1(PairingParams* params) {
    GroupElement g(params);
    element_random(g.elem);
    return g;
}

GroupElement GroupElement::randomG2(PairingParams* params) {
    // For Type A, G1 = G2
    return randomG1(params);
}

GroupElement GroupElement::fromExponent(PairingParams* params, const mpz_class& exp) {
    GroupElement g = params->getG1Generator();

    // Compute g^exp using pow method (already handles const_cast)
    return g.pow(exp);
}

// ========== Group Operations ==========

GroupElement GroupElement::operator*(const GroupElement& rhs) const {
    if (!elem_initialized || !rhs.elem_initialized) {
        throw std::runtime_error("Cannot multiply uninitialized elements");
    }
    if (params != rhs.params) {
        throw std::invalid_argument("Cannot multiply elements from different pairings");
    }

    // Preserve group type (both operands should have same type)
    GroupElement result(params, group_type, false);
    element_mul(result.elem, const_cast<element_t&>(elem), const_cast<element_t&>(rhs.elem));
    return result;
}

GroupElement& GroupElement::operator*=(const GroupElement& rhs) {
    if (!elem_initialized || !rhs.elem_initialized) {
        throw std::runtime_error("Cannot multiply uninitialized elements");
    }
    if (params != rhs.params) {
        throw std::invalid_argument("Cannot multiply elements from different pairings");
    }

    element_mul(elem, elem, const_cast<element_t&>(rhs.elem));
    return *this;
}

GroupElement GroupElement::operator/(const GroupElement& rhs) const {
    if (!elem_initialized || !rhs.elem_initialized) {
        throw std::runtime_error("Cannot divide uninitialized elements");
    }
    if (params != rhs.params) {
        throw std::invalid_argument("Cannot divide elements from different pairings");
    }

    // Preserve group type
    GroupElement result(params, group_type, false);
    element_div(result.elem, const_cast<element_t&>(elem), const_cast<element_t&>(rhs.elem));
    return result;
}

GroupElement GroupElement::pow(const mpz_class& exp) const {
    if (!elem_initialized) {
        throw std::runtime_error("Cannot exponentiate uninitialized element");
    }

    mpz_t exp_mpz;
    mpz_init_set(exp_mpz, exp.get_mpz_t());

    // Preserve group type (G1, G2, or GT)
    GroupElement result(params, group_type, false);
    element_pow_mpz(result.elem, const_cast<element_t&>(elem), exp_mpz);

    mpz_clear(exp_mpz);
    return result;
}

GroupElement GroupElement::inverse() const {
    if (!elem_initialized) {
        throw std::runtime_error("Cannot invert uninitialized element");
    }

    // Preserve group type
    GroupElement result(params, group_type, false);
    element_invert(result.elem, const_cast<element_t&>(elem));
    return result;
}

bool GroupElement::operator==(const GroupElement& rhs) const {
    if (!elem_initialized || !rhs.elem_initialized) {
        return !elem_initialized && !rhs.elem_initialized;
    }
    if (params != rhs.params) {
        return false;
    }

    return element_cmp(const_cast<element_t&>(elem), const_cast<element_t&>(rhs.elem)) == 0;
}

bool GroupElement::operator!=(const GroupElement& rhs) const {
    return !(*this == rhs);
}

// ========== Pairing Operations ==========

GroupElement GroupElement::pairing(const GroupElement& g1, const GroupElement& g2) {
    if (!g1.elem_initialized || !g2.elem_initialized) {
        throw std::runtime_error("Cannot pair uninitialized elements");
    }
    if (g1.params != g2.params) {
        throw std::invalid_argument("Cannot pair elements from different pairings");
    }

    // Create GT element (FIX: use GroupType::GT)
    GroupElement result(g1.params, GroupType::GT, false);

    // Count immediately before the actual PBC dispatch.
    ++pairing_counters.pairing_terms;
    ++pairing_counters.pairing_apply_calls;

    // Compute pairing
    pairing_apply(result.elem, const_cast<element_t&>(g1.elem),
                 const_cast<element_t&>(g2.elem), g1.params->getPairing());

    return result;
}

bool GroupElement::checkPairingEquality(const GroupElement& A, const GroupElement& B,
                                        const GroupElement& C, const GroupElement& D) {
    // Compute e(A, B) and e(C, D), then compare
    GroupElement left = pairing(A, B);
    GroupElement right = pairing(C, D);

    return left == right;
}

GroupElement GroupElement::productPairing(const std::vector<GroupElement>& g1s,
                                          const std::vector<GroupElement>& g2s) {
    if (g1s.size() != g2s.size()) {
        throw std::invalid_argument("g1s and g2s must have same size");
    }
    if (g1s.empty()) {
        throw std::invalid_argument("Empty input vectors for productPairing");
    }

    size_t n = g1s.size();
    PairingParams* params = g1s[0].params;

    if (n == 1) {
        return pairing(g1s[0], g2s[0]);
    }

    // element_prod_pairing expects contiguous element_s arrays
    // element_t is element_s[1], so we build shallow-copy arrays
    std::vector<element_s> in1(n);
    std::vector<element_s> in2(n);
    for (size_t i = 0; i < n; ++i) {
        in1[i] = const_cast<element_s&>(g1s[i].elem[0]);
        in2[i] = const_cast<element_s&>(g2s[i].elem[0]);
    }

    GroupElement result(params, GroupType::GT, false);

    pairing_counters.pairing_terms += n;
    ++pairing_counters.product_pairing_calls;

    element_prod_pairing(result.elem,
                         reinterpret_cast<element_t*>(in1.data()),
                         reinterpret_cast<element_t*>(in2.data()),
                         static_cast<int>(n));

    return result;
}

// ========== Multi-Exponentiation ==========

GroupElement GroupElement::multiExp(const std::vector<GroupElement>& bases,
                                    const std::vector<mpz_class>& exps,
                                    PairingParams* params) {
    if (bases.size() != exps.size()) {
        throw std::invalid_argument("bases and exps must have same size");
    }
    if (bases.empty()) {
        return GroupElement::identity(params);
    }

    size_t n = bases.size();

    if (n <= 4) {
        GroupElement result = GroupElement::identity(params);
        for (size_t i = 0; i < n; ++i) {
            result *= bases[i].pow(exps[i]);
        }
        return result;
    }

    // Pippenger's bucket method
    // Determine max bit length of exponents
    size_t max_bits = 0;
    for (size_t i = 0; i < n; ++i) {
        size_t bits = mpz_sizeinbase(exps[i].get_mpz_t(), 2);
        if (bits > max_bits) max_bits = bits;
    }

    if (max_bits == 0) {
        return GroupElement::identity(params);
    }

    // Window size w ≈ max(1, log2(n)/2)
    size_t w = 1;
    {
        size_t temp = n;
        while (temp > 1) { temp >>= 1; w++; }
        w = std::max((size_t)1, w / 2);
        if (w > 16) w = 16;
    }

    size_t num_buckets = (1u << w);
    size_t num_windows = (max_bits + w - 1) / w;

    GroupElement total = GroupElement::identity(params);

    for (size_t win = num_windows; win > 0; --win) {
        size_t window_idx = win - 1;

        // Square the running total w times (shift left by w bits)
        if (win < num_windows) {
            for (size_t s = 0; s < w; ++s) {
                total = total * total;
            }
        }

        // Bucket accumulation
        std::vector<GroupElement> buckets;
        buckets.reserve(num_buckets);
        for (size_t b = 0; b < num_buckets; ++b) {
            buckets.push_back(GroupElement::identity(params));
        }

        for (size_t i = 0; i < n; ++i) {
            // Extract w-bit window from exponent
            mpz_class shifted;
            mpz_tdiv_q_2exp(shifted.get_mpz_t(), exps[i].get_mpz_t(), window_idx * w);
            size_t bucket_idx = mpz_get_ui(shifted.get_mpz_t()) & (num_buckets - 1);

            if (bucket_idx > 0) {
                buckets[bucket_idx] *= bases[i];
            }
        }

        // Combine buckets: sum = 1*B[1] + 2*B[2] + ... + (2^w-1)*B[2^w-1]
        // Using running sum trick:
        // running = B[K] + B[K-1] + ... + B[j]
        // sum += running at each step
        GroupElement running = GroupElement::identity(params);
        GroupElement window_sum = GroupElement::identity(params);

        for (size_t b = num_buckets - 1; b >= 1; --b) {
            running *= buckets[b];
            window_sum *= running;
        }

        total *= window_sum;
    }

    return total;
}

// ========== Utility Methods ==========

bool GroupElement::isIdentity() const {
    if (!elem_initialized) {
        return false;
    }
    return element_is1(const_cast<element_t&>(elem));
}

size_t GroupElement::sizeInBytes() const {
    if (!elem_initialized) {
        return 0;
    }
    return element_length_in_bytes(const_cast<element_t&>(elem));
}

size_t GroupElement::toBytes(unsigned char* buffer) const {
    if (!elem_initialized) {
        return 0;
    }
    return element_to_bytes(buffer, const_cast<element_t&>(elem));
}

bool GroupElement::fromBytes(const unsigned char* buffer, size_t len) {
    if (!elem_initialized) {
        return false;
    }
    return element_from_bytes(elem, const_cast<unsigned char*>(buffer)) == 0;
}

std::string GroupElement::toHex() const {
    if (!elem_initialized) {
        return "(uninitialized)";
    }

    size_t len = sizeInBytes();
    std::vector<unsigned char> bytes(len);
    toBytes(bytes.data());

    std::ostringstream oss;
    oss << std::hex << std::setfill('0');
    for (unsigned char byte : bytes) {
        oss << std::setw(2) << static_cast<int>(byte);
    }

    return oss.str();
}

std::ostream& operator<<(std::ostream& os, const GroupElement& elem) {
    if (!elem.elem_initialized) {
        os << "(uninitialized)";
    } else {
        // Use PBC's element_fprintf (writes to stdout, so we'll use hex instead)
        os << elem.toHex();
    }
    return os;
}

// ========== Hash Function for AIC ==========

mpz_class hashToField(const GroupElement& elem, const mpz_class& field_order) {
    if (!elem.isInitialized()) {
        throw std::invalid_argument("Cannot hash uninitialized GroupElement");
    }
    if (field_order <= 0) {
        throw std::invalid_argument("field_order must be positive");
    }

    // Step 1: Serialize GroupElement to canonical bytes
    size_t elem_size = elem.sizeInBytes();
    std::vector<unsigned char> elem_bytes(elem_size);
    elem.toBytes(elem_bytes.data());

    // Step 2: Compute SHA-256 hash
    unsigned char hash[SHA256_DIGEST_LENGTH];
    SHA256(elem_bytes.data(), elem_bytes.size(), hash);

    // Step 3: Convert hash to mpz_class
    // Import as big-endian unsigned integer
    mpz_class result;
    mpz_import(result.get_mpz_t(), SHA256_DIGEST_LENGTH, 1, 1, 1, 0, hash);

    // Step 4: Reduce mod field_order
    result = result % field_order;

    // Step 5: Ensure non-zero (return 1 if hash gives 0)
    // This is important for AIC construction to avoid (α + 0) = α
    if (result == 0) {
        result = 1;
    }

    return result;
}

} // namespace core
} // namespace ads_vso
