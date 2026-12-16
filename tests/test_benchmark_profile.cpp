#include "benchmark_common.h"

#include <cassert>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace ads_vso;

namespace {

template <typename Action>
void expectFailure(Action&& action) {
    bool failed = false;
    try {
        action();
    } catch (const std::exception&) {
        failed = true;
    }
    assert(failed);
}

void testFixedProfile() {
    const std::string raw = ads_vso_benchmark::readPaperTypeAProfileFile();
    assert(!raw.empty());

    const auto parsed = ads_vso_benchmark::parsePaperTypeAParameterText(raw);
    assert(mpz_sizeinbase(parsed.q.get_mpz_t(), 2) == 512);
    assert(mpz_sizeinbase(parsed.r.get_mpz_t(), 2) == 160);

    core::PairingParams pairing = ads_vso_benchmark::loadPaperTypeAProfile();
    assert(pairing.exportParams() == raw);
    const auto dimensions = ads_vso_benchmark::validatePaperTypeAProfile(pairing);
    assert(dimensions.base_field_bits == 512);
    assert(dimensions.scalar_order_bits == 160);
    assert(dimensions.scalar_bytes == 20);
    assert(dimensions.scalar_serialized_bytes == 20);
    assert(dimensions.g1_api_bytes == 128);
    assert(dimensions.g1_serialized_bytes == 128);

    assert(ads_vso_benchmark::sha256Hex("abc") ==
           "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    assert(ads_vso_benchmark::expectedPttIntersectionPairings(3) == 10);
    assert(ads_vso_benchmark::expectedPttAicPairings(3, 2) +
               ads_vso_benchmark::expectedPttIntersectionPairings(3) ==
           28);
}

void testRejectedProfiles() {
    expectFailure([] {
        ads_vso_benchmark::parsePaperTypeAParameterText("type a\nr 19\n");
    });
    expectFailure([] {
        ads_vso_benchmark::parsePaperTypeAParameterText(
            "type a\nq 17\nq 19\nr 23\n");
    });
    expectFailure([] {
        ads_vso_benchmark::parsePaperTypeAParameterText(
            "type a\nq not-a-decimal\nr 23\n");
    });

    const std::filesystem::path temporary =
        std::filesystem::temp_directory_path() / "ads_vso_empty_profile_test.param";
    std::filesystem::remove(temporary);
    expectFailure([&] {
        ads_vso_benchmark::loadPaperTypeAProfile(temporary.string() + ".missing");
    });
    {
        std::ofstream empty(temporary, std::ios::binary);
        assert(empty.is_open());
    }
    expectFailure([&] {
        ads_vso_benchmark::loadPaperTypeAProfile(temporary.string());
    });
    std::filesystem::remove(temporary);

    core::PairingParams generated(80, 256);
    expectFailure([&] {
        ads_vso_benchmark::validatePaperTypeAProfile(generated);
    });
}

} // namespace

int main() {
    try {
        testFixedProfile();
        testRejectedProfiles();
        std::cout << "Benchmark profile tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Benchmark profile test failed: " << error.what() << '\n';
        return 1;
    }
}
