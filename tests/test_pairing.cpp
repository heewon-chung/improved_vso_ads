#include "core/pairing.h"
#include "ptt/ptt_types.h"

#include <cassert>
#include <iostream>
#include <utility>

using namespace ads_vso::core;

namespace {

void assertCounters(size_t terms, size_t applies, size_t products) {
    const PairingCounters counters = getPairingCounters();
    assert(counters.pairing_terms == terms);
    assert(counters.pairing_apply_calls == applies);
    assert(counters.product_pairing_calls == products);
}

size_t g1Width(PairingParams& params) {
    const GroupElement generator = params.getG1Generator();
    return generator.sizeInBytes();
}

void testElementsAndDispatchCounters() {
    PairingParams params(160, 512);
    const GroupElement g = params.getG1Generator();
    const GroupElement h = g.pow(7);
    assert(g.isInitialized() && h.isInitialized());
    assert(g * GroupElement::identity(&params) == g);
    assert(g.pow(0).isIdentity());

    resetPairingCounters();
    const GroupElement one = GroupElement::pairing(g, g);
    assert(one.isInitialized());
    assertCounters(1, 1, 0);

    resetPairingCounters();
    assert(GroupElement::checkPairingEquality(g, g, h, h.pow(-7)) == false);
    assertCounters(2, 2, 0);

    resetPairingCounters();
    const GroupElement product = GroupElement::productPairing({g, h, g.pow(3)},
                                                               {g, g, g});
    assert(product.isInitialized());
    assertCounters(3, 0, 1);

    resetPairingCounters();
    const GroupElement singleton = GroupElement::productPairing({g}, {g});
    assert(singleton == one);
    assertCounters(1, 1, 0);
}

void testCanonicalParameterRoundTrip() {
    PairingParams original(160, 512);
    const std::string canonical = original.exportParams();
    assert(!canonical.empty());
    const mpz_class order = original.getGroupOrder();
    const size_t width = g1Width(original);

    PairingParams restored(canonical);
    assert(restored.exportParams() == canonical);
    assert(restored.getGroupOrder() == order);
    assert(g1Width(restored) == width);

    const std::string with_trailing_whitespace = canonical + "\n\n";
    PairingParams whitespace_parsed(with_trailing_whitespace);
    assert(whitespace_parsed.exportParams() == with_trailing_whitespace);
    assert(whitespace_parsed.exportParams() != canonical);
    assert(whitespace_parsed.getGroupOrder() == order);
    assert(g1Width(whitespace_parsed) == width);

    PairingParams moved(std::move(whitespace_parsed));
    assert(!whitespace_parsed.isInitialized());
    assert(moved.exportParams() == with_trailing_whitespace);
    assert(moved.getGroupOrder() == order);
    assert(g1Width(moved) == width);

    PairingParams destination(160, 512);
    destination = std::move(moved);
    assert(!moved.isInitialized());
    assert(destination.exportParams() == with_trailing_whitespace);
    assert(destination.getGroupOrder() == order);
    assert(g1Width(destination) == width);

    PolyAccumulator accumulator(&destination);
    accumulator.setup(4, 17);
    const GroupElement trusted_root = destination.getG1Generator();
    const ads_vso::ptt::PublicParams params(
        &destination, &accumulator, trusted_root, 2);
    const std::vector<unsigned char> encoded = ads_vso::ptt::encodePublicKey(
        &destination, &accumulator, destination.getGroupOrder());
    assert(!encoded.empty());
    assert(encoded == params.pk_encoding);
}

} // namespace

int main() {
    testElementsAndDispatchCounters();
    testCanonicalParameterRoundTrip();
    std::cout << "Pairing counter tests passed\n";
    return 0;
}
