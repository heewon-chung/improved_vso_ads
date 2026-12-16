#include "test_support.h"
#include "vso/vso_acc_union.h"

#include <cassert>
#include <cmath>
#include <iostream>

using namespace ads_vso;

int main() {
    ads_vso_test::Fixture fixture(4);
    const ptt::PublicParams params = fixture.accParams(2);
    const auto proof = vso::VSO_ACC_Union::prove(params, {{1, 2}, {2, 3}}, {1, 2, 3});

    core::resetPairingCounters();
    assert(vso::VSO_ACC_Union::verify(params, proof));
    const core::PairingCounters untimed = core::getPairingCounters();
    assert(untimed.pairing_terms == 5);
    assert(untimed.product_pairing_calls == 0);

    vso::VSO_ACC_Union::VerifyTimings timings;
    core::resetPairingCounters();
    assert(vso::VSO_ACC_Union::verify(params, proof, &timings));
    const core::PairingCounters timed = core::getPairingCounters();
    assert(timed.pairing_terms == untimed.pairing_terms);
    assert(timed.pairing_apply_calls == untimed.pairing_apply_calls);
    assert(timed.product_pairing_calls == 0);
    for (double value : {timings.sanity_ms, timings.y_expansion_ms, timings.y_commitment_ms,
                         timings.divisibility_ms, timings.bezout_ms, timings.total_ms}) {
        assert(std::isfinite(value));
        assert(value >= 0.0);
    }

    std::cout << "VSO union verification timing test passed\n";
    return 0;
}
