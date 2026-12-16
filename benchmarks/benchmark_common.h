#ifndef ADS_VSO_BENCHMARK_COMMON_H
#define ADS_VSO_BENCHMARK_COMMON_H

#include "ads/merkle_tree.h"
#include "core/pairing.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <iterator>
#include <memory>
#include <openssl/evp.h>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ads_vso_benchmark {

constexpr size_t kWarmupRepetitions = 1;

struct Dataset {
    std::vector<std::vector<int>> sets;
    std::vector<int> intersection_answer;
    std::vector<int> union_answer;
    size_t n = 0;
    size_t t = 0;
    size_t N = 0;
};

struct IntersectionCase {
    size_t m;
    size_t t;
    size_t unique;
};

struct UnionCase {
    size_t m;
    size_t expected_union;
    size_t unique;
};

inline std::vector<IntersectionCase> intersectionCases(bool quick) {
    if (quick) {
        return {{3, 1, 2}};
    }
    return {
        {64, 100, 20},
        {128, 100, 20},
        {256, 100, 20},
        {512, 100, 20},
        {1024, 100, 20},
        {128, 50, 170},
        {128, 100, 120},
        {128, 150, 70},
        {128, 200, 20},
        {128, 100, 20},
        {128, 100, 50},
        {128, 100, 100},
        {128, 100, 150},
        {128, 100, 190}
    };
}

inline std::vector<UnionCase> unionCases(bool quick) {
    if (quick) {
        return {{3, 7, 2}};
    }
    return {
        {8, 379, 47},
        {16, 755, 47},
        {32, 1507, 47},
        {64, 3011, 47},
        {32, 707, 22},
        {32, 1507, 47},
        {32, 2307, 72},
        {32, 3107, 97}
    };
}

[[noreturn]] inline void fail(const std::string& message) {
    throw std::runtime_error(message);
}

inline void require(bool condition, const std::string& message) {
    if (!condition) {
        fail(message);
    }
}

#ifndef ADS_VSO_BENCHMARK_PROFILE_PATH
#error "ADS_VSO_BENCHMARK_PROFILE_PATH must be defined for benchmark profile users"
#endif

struct PaperTypeAParameterText {
    mpz_class q;
    mpz_class r;
};

struct PaperTypeAProfileDimensions {
    size_t base_field_bits;
    size_t scalar_order_bits;
    size_t scalar_bytes;
    size_t scalar_serialized_bytes;
    size_t g1_api_bytes;
    size_t g1_serialized_bytes;
};

inline std::string paperTypeAProfilePath() {
    return ADS_VSO_BENCHMARK_PROFILE_PATH;
}

inline mpz_class parsePositiveDecimal(const std::string& value,
                                      const std::string& field) {
    require(!value.empty(), field + " must be a positive decimal");
    for (char character : value) {
        require(character >= '0' && character <= '9',
                field + " must be a positive decimal");
    }
    mpz_class result;
    require(mpz_set_str(result.get_mpz_t(), value.c_str(), 10) == 0 && result > 0,
            field + " must be a positive decimal");
    return result;
}

inline PaperTypeAParameterText parsePaperTypeAParameterText(const std::string& text) {
    require(!text.empty(), "Pairing parameter text is empty");
    std::istringstream input(text);
    std::string key;
    std::string value;
    bool type_seen = false;
    bool q_seen = false;
    bool r_seen = false;
    PaperTypeAParameterText result;

    while (input >> key) {
        require(static_cast<bool>(input >> value),
                "Pairing parameter text has a dangling key");
        if (key == "type") {
            require(!type_seen && value == "a", "Pairing profile must be Type A");
            type_seen = true;
        } else if (key == "q") {
            require(!q_seen, "Pairing parameter text has duplicate q");
            result.q = parsePositiveDecimal(value, "q");
            q_seen = true;
        } else if (key == "r") {
            require(!r_seen, "Pairing parameter text has duplicate r");
            result.r = parsePositiveDecimal(value, "r");
            r_seen = true;
        }
    }

    require(type_seen, "Pairing parameter text is missing Type A");
    require(q_seen, "Pairing parameter text is missing q");
    require(r_seen, "Pairing parameter text is missing r");
    return result;
}

inline std::string readPaperTypeAProfileFile(
    const std::string& path = paperTypeAProfilePath()) {
    std::ifstream input(path, std::ios::binary);
    require(input.is_open(), "Unable to read benchmark parameter profile: " + path);
    const std::string text((std::istreambuf_iterator<char>(input)),
                           std::istreambuf_iterator<char>());
    require(!input.bad(), "Unable to read benchmark parameter profile: " + path);
    require(!text.empty(), "Benchmark parameter profile is empty: " + path);
    return text;
}

class ScopedZrElement {
public:
    explicit ScopedZrElement(pairing_t& pairing) {
        element_init_Zr(element, pairing);
    }

    ~ScopedZrElement() {
        element_clear(element);
    }

    ScopedZrElement(const ScopedZrElement&) = delete;
    ScopedZrElement& operator=(const ScopedZrElement&) = delete;

    element_t element;
};

inline PaperTypeAProfileDimensions validatePaperTypeAProfile(
    ads_vso::core::PairingParams& pairing) {
    const PaperTypeAParameterText parsed =
        parsePaperTypeAParameterText(pairing.exportParams());
    const size_t base_field_bits = mpz_sizeinbase(parsed.q.get_mpz_t(), 2);
    require(base_field_bits == 512, "Benchmark Type A profile must have a 512-bit q");

    const mpz_class runtime_r = pairing.getGroupOrder();
    const size_t scalar_order_bits = mpz_sizeinbase(runtime_r.get_mpz_t(), 2);
    require(runtime_r == parsed.r, "Imported pairing r does not match parameter text");
    require(scalar_order_bits == 160,
            "Benchmark Type A profile must have a 160-bit scalar order");
    require((scalar_order_bits + 7) / 8 == 20,
            "Benchmark Type A profile must have 20-byte scalar width");

    const size_t g1_api_bytes = pairing.getG1ElementSize();
    require(g1_api_bytes == 128,
            "Benchmark Type A profile must have 128-byte G1 API width");
    const ads_vso::core::GroupElement generator = pairing.getG1Generator();
    require(!generator.isIdentity(), "Benchmark Type A G1 generator is the identity");
    const size_t generator_bytes = generator.sizeInBytes();
    require(generator_bytes == 128,
            "Benchmark Type A profile must have 128-byte G1 serialization width");
    std::vector<unsigned char> generator_encoding(generator_bytes);
    const size_t g1_serialized_bytes = generator.toBytes(generator_encoding.data());
    require(g1_serialized_bytes == 128,
            "Benchmark Type A profile wrote the wrong G1 serialization length");

    ScopedZrElement scalar(pairing.getPairing());
    element_set_si(scalar.element, 1);
    const int scalar_api_width = element_length_in_bytes(scalar.element);
    require(scalar_api_width == 20,
            "Benchmark Type A profile must have 20-byte Zr API width");
    std::vector<unsigned char> scalar_encoding(static_cast<size_t>(scalar_api_width));
    const int scalar_serialized_width =
        element_to_bytes(scalar_encoding.data(), scalar.element);
    require(scalar_serialized_width == 20,
            "Benchmark Type A profile wrote the wrong Zr serialization length");

    return {base_field_bits,
            scalar_order_bits,
            static_cast<size_t>(scalar_api_width),
            static_cast<size_t>(scalar_serialized_width),
            g1_api_bytes,
            g1_serialized_bytes};
}

inline ads_vso::core::PairingParams loadPaperTypeAProfile(
    const std::string& path = paperTypeAProfilePath()) {
    const std::string text = readPaperTypeAProfileFile(path);
    parsePaperTypeAParameterText(text);
    ads_vso::core::PairingParams pairing(text);
    validatePaperTypeAProfile(pairing);
    return pairing;
}

inline std::string sha256Hex(const std::string& bytes) {
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> context(
        EVP_MD_CTX_new(), EVP_MD_CTX_free);
    require(context != nullptr, "Unable to allocate SHA-256 context");
    require(EVP_DigestInit_ex(context.get(), EVP_sha256(), nullptr) == 1,
            "Unable to initialize SHA-256");
    require(EVP_DigestUpdate(context.get(), bytes.data(), bytes.size()) == 1,
            "Unable to hash parameter bytes");

    std::array<unsigned char, EVP_MAX_MD_SIZE> digest{};
    unsigned int digest_size = 0;
    require(EVP_DigestFinal_ex(context.get(), digest.data(), &digest_size) == 1,
            "Unable to finalize SHA-256");
    require(digest_size == 32, "Unexpected SHA-256 digest size");

    static constexpr char kHex[] = "0123456789abcdef";
    std::string result;
    result.reserve(digest_size * 2);
    for (size_t index = 0; index < digest_size; ++index) {
        const unsigned char byte = digest[index];
        result.push_back(kHex[byte >> 4]);
        result.push_back(kHex[byte & 0x0f]);
    }
    return result;
}

inline bool parseQuick(int argc, char** argv) {
    if (argc == 1) {
        return false;
    }
    if (argc == 2 && std::string(argv[1]) == "--quick") {
        return true;
    }
    throw std::invalid_argument("Usage: benchmark [--quick]");
}

inline size_t measuredRepetitions(bool quick) {
    return quick ? 1 : 10;
}

inline mpz_class setupAlpha() {
    return mpz_class("123456789");
}

inline std::vector<int> rangeInclusive(int first, size_t count) {
    std::vector<int> values;
    values.reserve(count);
    for (size_t i = 0; i < count; ++i) {
        const long long value = static_cast<long long>(first) +
                                static_cast<long long>(i);
        require(value >= std::numeric_limits<int>::min() &&
                    value <= std::numeric_limits<int>::max(),
                "Generated dataset value does not fit int");
        values.push_back(static_cast<int>(value));
    }
    return values;
}

inline Dataset summarize(std::vector<std::vector<int>> sets) {
    require(!sets.empty(), "Dataset must contain at least one set");

    std::set<int> union_values;
    std::set<int> intersection_values;
    bool first = true;
    size_t maximum_cardinality = 0;
    for (const auto& set_values : sets) {
        require(std::is_sorted(set_values.begin(), set_values.end()),
                "Dataset sets must be sorted");
        require(std::adjacent_find(set_values.begin(), set_values.end()) ==
                    set_values.end(),
                "Dataset contains a within-set duplicate");
        maximum_cardinality = std::max(maximum_cardinality, set_values.size());

        const std::set<int> current(set_values.begin(), set_values.end());
        union_values.insert(current.begin(), current.end());
        if (first) {
            intersection_values = current;
            first = false;
        } else {
            std::set<int> next_intersection;
            std::set_intersection(intersection_values.begin(),
                                  intersection_values.end(),
                                  current.begin(), current.end(),
                                  std::inserter(next_intersection,
                                                next_intersection.end()));
            intersection_values = std::move(next_intersection);
        }
    }

    Dataset dataset;
    dataset.sets = std::move(sets);
    dataset.n = maximum_cardinality;
    dataset.t = intersection_values.size();
    dataset.N = union_values.size();
    dataset.intersection_answer.assign(intersection_values.begin(), intersection_values.end());
    dataset.union_answer.assign(union_values.begin(), union_values.end());
    return dataset;
}

inline void validateIntersectionFamily(const Dataset& dataset,
                                       size_t m,
                                       size_t t,
                                       size_t unique) {
    require(dataset.sets.size() == m, "Intersection dataset has the wrong m");
    require(dataset.n == t + unique,
            "Intersection dataset n is not the maximum set cardinality");
    require(dataset.t == t, "Intersection dataset has the wrong true answer");
    require(dataset.intersection_answer.size() == t,
            "Intersection answer cardinality does not match the row");

    std::set<int> all_unique;
    for (size_t i = 0; i < m; ++i) {
        const auto& set_values = dataset.sets[i];
        require(set_values.size() == t + unique,
                "Intersection generated sets have inconsistent cardinality");
        for (size_t j = 0; j < t; ++j) {
            require(set_values[j] == static_cast<int>(j + 1),
                    "Intersection common prefix changed");
        }
        for (size_t j = 0; j < unique; ++j) {
            const long long expected = 1000LL +
                                       static_cast<long long>(i) *
                                           static_cast<long long>(unique + 1) +
                                       static_cast<long long>(j);
            require(set_values[t + j] == expected,
                    "Intersection unique range changed");
            require(all_unique.insert(set_values[t + j]).second,
                    "Intersection unique ranges overlap");
        }
    }
    require(all_unique.size() == m * unique,
            "Intersection unique cardinality changed");
    for (size_t j = 0; j < t; ++j) {
        require(dataset.intersection_answer[j] == static_cast<int>(j + 1),
                "Intersection answer is not sorted true data");
    }
}

inline Dataset makeIntersectionDataset(size_t m, size_t t, size_t unique) {
    require(m > 0, "Intersection dataset m must be positive");
    std::vector<std::vector<int>> sets;
    sets.reserve(m);
    const std::vector<int> common = rangeInclusive(1, t);
    for (size_t i = 0; i < m; ++i) {
        std::vector<int> set_values = common;
        const long long first = 1000LL +
                                static_cast<long long>(i) *
                                    static_cast<long long>(unique + 1);
        require(first <= std::numeric_limits<int>::max(),
                "Intersection dataset start does not fit int");
        const std::vector<int> suffix = rangeInclusive(static_cast<int>(first), unique);
        set_values.insert(set_values.end(), suffix.begin(), suffix.end());
        sets.push_back(std::move(set_values));
    }
    Dataset dataset = summarize(std::move(sets));
    validateIntersectionFamily(dataset, m, t, unique);
    return dataset;
}

inline void validateUnionFamily(const Dataset& dataset,
                                size_t m,
                                size_t expected_union,
                                size_t unique) {
    require(dataset.sets.size() == m, "Union dataset has the wrong m");
    require(dataset.n == unique + 3,
            "Union dataset n is not the maximum set cardinality");
    require(dataset.t == 3, "Union common intersection changed");
    require(dataset.N == expected_union,
            "Union dataset has the wrong true cardinality");
    require(dataset.union_answer.size() == expected_union,
            "Union answer cardinality does not match the row");

    const std::vector<int> common = {1, 2, 3};
    std::set<int> all_unique;
    for (size_t i = 0; i < m; ++i) {
        const auto& set_values = dataset.sets[i];
        require(set_values.size() == unique + common.size(),
                "Union generated sets have inconsistent cardinality");
        for (size_t j = 0; j < common.size(); ++j) {
            require(set_values[j] == common[j], "Union common prefix changed");
        }
        for (size_t j = 0; j < unique; ++j) {
            const long long expected = 10000LL +
                                       static_cast<long long>(i) *
                                           static_cast<long long>(unique + 1) +
                                       static_cast<long long>(j);
            require(set_values[common.size() + j] == expected,
                    "Union unique range changed");
            require(all_unique.insert(set_values[common.size() + j]).second,
                    "Union unique ranges overlap");
        }
    }
    require(all_unique.size() == m * unique,
            "Union unique cardinality changed");
    require(dataset.union_answer[0] == 1 && dataset.union_answer[1] == 2 &&
                dataset.union_answer[2] == 3,
            "Union answer lost the common values");
}

inline Dataset makeUnionDataset(size_t m,
                                size_t expected_union,
                                size_t unique) {
    require(m > 0, "Union dataset m must be positive");
    require(expected_union == 3 + m * unique,
            "Union row cardinality does not match the deterministic formula");
    std::vector<std::vector<int>> sets;
    sets.reserve(m);
    const std::vector<int> common = {1, 2, 3};
    for (size_t i = 0; i < m; ++i) {
        std::vector<int> set_values = common;
        const long long first = 10000LL +
                                static_cast<long long>(i) *
                                    static_cast<long long>(unique + 1);
        require(first <= std::numeric_limits<int>::max(),
                "Union dataset start does not fit int");
        const std::vector<int> suffix = rangeInclusive(static_cast<int>(first), unique);
        set_values.insert(set_values.end(), suffix.begin(), suffix.end());
        sets.push_back(std::move(set_values));
    }
    Dataset dataset = summarize(std::move(sets));
    validateUnionFamily(dataset, m, expected_union, unique);
    return dataset;
}

inline Dataset makeAicDataset(size_t m) {
    require(m > 0, "AIC dataset m must be positive");
    std::vector<std::vector<int>> sets;
    sets.reserve(m);
    for (size_t i = 0; i < m; ++i) {
        const long long first = 10LL * static_cast<long long>(i) + 1;
        require(first <= std::numeric_limits<int>::max(),
                "AIC dataset start does not fit int");
        sets.push_back(rangeInclusive(static_cast<int>(first), 5));
    }
    Dataset dataset = summarize(std::move(sets));
    require(dataset.n == 5, "AIC dataset n changed");
    require(dataset.t == 0, "AIC dataset unexpectedly overlaps");
    require(dataset.N == 5 * m, "AIC dataset union cardinality changed");
    return dataset;
}

inline Dataset makeQuickDataset() {
    Dataset dataset = summarize({{1, 2, 10}, {2, 3, 11}, {2, 4, 12}});
    require(dataset.sets.size() == 3 && dataset.n == 3 && dataset.t == 1 &&
                dataset.N == 7 && dataset.intersection_answer == std::vector<int>({2}) &&
                dataset.union_answer == std::vector<int>({1, 2, 3, 4, 10, 11, 12}),
            "Quick dataset changed");
    return dataset;
}

inline std::vector<std::vector<mpz_class>> asMpz(
    const std::vector<std::vector<int>>& sets) {
    std::vector<std::vector<mpz_class>> result;
    result.reserve(sets.size());
    for (const auto& set_values : sets) {
        std::vector<mpz_class> values;
        values.reserve(set_values.size());
        for (int value : set_values) {
            values.emplace_back(value);
        }
        result.push_back(std::move(values));
    }
    return result;
}

inline ads_vso::ads::TreeTopology topologyFor(size_t m) {
    return ads_vso::ads::TreeTopology::fromNumSets(m);
}

inline void requireSetupPreconditions(const ads_vso::core::PairingParams& pairing,
                                      const Dataset& dataset,
                                      const mpz_class& alpha) {
    require(alpha > 0, "Benchmark setup alpha must be positive");
    const mpz_class r = pairing.getGroupOrder();
    require(r > alpha, "Actual scalar order is not greater than setup alpha");
    for (const auto& set_values : dataset.sets) {
        for (int value : set_values) {
            const mpz_class scalar(value);
            require(scalar >= 0 && scalar < alpha,
                    "Generated input is outside the fixed setup-alpha range");
        }
    }
    for (int value : dataset.intersection_answer) {
        const mpz_class scalar(value);
        require(scalar >= 0 && scalar < alpha,
                "Generated intersection answer is outside the fixed setup-alpha range");
    }
    for (int value : dataset.union_answer) {
        const mpz_class scalar(value);
        require(scalar >= 0 && scalar < alpha,
                "Generated union answer is outside the fixed setup-alpha range");
    }
}

inline void emitParameterMetadata(ads_vso::core::PairingParams& pairing,
                                  const std::string& benchmark_name) {
    const PaperTypeAProfileDimensions dimensions = validatePaperTypeAProfile(pairing);
    const std::string exported = pairing.exportParams();
    std::cerr << "benchmark=" << benchmark_name << '\n'
              << "parameter_profile=paper_type_a_160_512\n"
              << "parameter_sha256=" << sha256Hex(exported) << '\n'
              << "base_field_bits=" << dimensions.base_field_bits << '\n'
              << "scalar_bytes=" << dimensions.scalar_bytes << '\n'
              << "scalar_serialized_bytes="
              << dimensions.scalar_serialized_bytes << '\n'
              << "g1_serialized_bytes=" << dimensions.g1_serialized_bytes << '\n'
              << "parameter_export_bytes=" << exported.size() << '\n'
              << "g1_element_bytes=" << dimensions.g1_api_bytes << '\n'
              << "g2_element_bytes=" << pairing.getG2ElementSize() << '\n'
              << "gt_element_bytes=" << pairing.getGTElementSize() << '\n'
              << "scalar_order_bits=" << dimensions.scalar_order_bits << '\n'
              << "parameter_export_begin\n";
    std::cerr.write(exported.data(), static_cast<std::streamsize>(exported.size()));
    if (exported.empty() || exported.back() != '\n') {
        std::cerr << '\n';
    }
    std::cerr << "parameter_export_end\n";
}

inline void requireDuration(double milliseconds, const std::string& label) {
    require(std::isfinite(milliseconds) && milliseconds >= 0,
            label + " is not finite and non-negative");
}

inline void requireCounters(const ads_vso::core::PairingCounters& counters,
                            size_t expected_terms,
                            const std::string& label) {
    require(counters.pairing_terms == expected_terms,
            label + " measured pairing term count mismatch");
    require(counters.pairing_apply_calls == expected_terms,
            label + " measured pairing dispatch count mismatch");
    require(counters.product_pairing_calls == 0,
            label + " unexpectedly dispatched product pairing");
}

inline ads_vso::core::PairingCounters counterDelta(
    const ads_vso::core::PairingCounters& before,
    const ads_vso::core::PairingCounters& after) {
    return ads_vso::core::PairingCounters{
        after.pairing_terms - before.pairing_terms,
        after.pairing_apply_calls - before.pairing_apply_calls,
        after.product_pairing_calls - before.product_pairing_calls};
}

inline size_t expectedPttAicPairings(size_t m, size_t depth) {
    return 2 * m * (depth + 1);
}

inline size_t expectedVsoAicPairings(size_t num_leaves) {
    return 4 * num_leaves - 2;
}

inline size_t expectedPttIntersectionPairings(size_t m) {
    return 3 * m + 1;
}

inline size_t expectedVsoIntersectionPairings() {
    return 2;
}

inline size_t expectedPttUnionPairings(size_t N, size_t m) {
    return N + 3 * m + 2;
}

inline size_t expectedVsoUnionPairings(size_t m) {
    return 2 * m + 1;
}

} // namespace ads_vso_benchmark

#endif // ADS_VSO_BENCHMARK_COMMON_H
