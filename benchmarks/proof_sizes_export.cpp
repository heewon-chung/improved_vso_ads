#include "benchmark_common.h"
#include "ptt/ptt_intersection.h"
#include "ptt/ptt_union.h"
#include "vso/vso_intersection.h"
#include "vso/vso_union.h"

#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace ads_vso;
using ads_vso_benchmark::Dataset;

namespace {

constexpr size_t kU64Bytes = 8;

enum class PayloadSide {
    Proof,
    Answer,
    Response,
};

const char* sideName(PayloadSide side) {
    switch (side) {
    case PayloadSide::Proof:
        return "proof";
    case PayloadSide::Answer:
        return "answer";
    case PayloadSide::Response:
        return "response";
    }
    return "unknown";
}

size_t checkedAdd(size_t left, size_t right, const std::string& label) {
    ads_vso_benchmark::require(
        left <= std::numeric_limits<size_t>::max() - right,
        label + " payload byte count overflows size_t");
    return left + right;
}

size_t checkedProduct(size_t count, size_t unit_bytes, const std::string& label) {
    ads_vso_benchmark::require(
        unit_bytes == 0 || count <= std::numeric_limits<size_t>::max() / unit_bytes,
        label + " payload byte count overflows size_t");
    return count * unit_bytes;
}

size_t scalarBytes(const core::PairingParams& pairing) {
    const mpz_class order = pairing.getGroupOrder();
    ads_vso_benchmark::require(order > 0, "Pairing scalar order must be positive");
    return (mpz_sizeinbase(order.get_mpz_t(), 2) + 7) / 8;
}

struct ElementMeasurement {
    size_t count = 0;
    size_t unit_bytes = 0;
    size_t total_bytes = 0;
};

class ElementCounter {
public:
    ElementCounter(size_t expected_unit_bytes, std::string label)
        : expected_unit_bytes_(expected_unit_bytes), label_(std::move(label)) {
        ads_vso_benchmark::require(expected_unit_bytes_ > 0,
                                   label_ + " has no live G1 byte width");
    }

    void add(const core::GroupElement& element) {
        ads_vso_benchmark::require(element.isInitialized(),
                                   label_ + " contains an uninitialized element");
        const size_t bytes = element.sizeInBytes();
        ads_vso_benchmark::require(
            bytes == expected_unit_bytes_,
            label_ + " element byte width differs from the live G1 width");
        total_bytes_ = checkedAdd(total_bytes_, bytes, label_);
        ++count_;
    }

    void add(const std::vector<core::GroupElement>& elements) {
        for (const auto& element : elements) {
            add(element);
        }
    }

    ElementMeasurement measurement() const {
        return {count_, expected_unit_bytes_, total_bytes_};
    }

private:
    size_t expected_unit_bytes_;
    std::string label_;
    size_t count_ = 0;
    size_t total_bytes_ = 0;
};

struct ComponentRow {
    std::string part;
    std::string component;
    PayloadSide side;
    size_t count;
    size_t unit_bytes;
    size_t total_bytes;
};

class ExportBlock {
public:
    ExportBlock(size_t config_id,
                std::string operation,
                std::string candidate,
                size_t m,
                size_t n,
                size_t answer_size)
        : config_id_(config_id),
          operation_(std::move(operation)),
          candidate_(std::move(candidate)),
          m_(m),
          n_(n),
          answer_size_(answer_size) {}

    void addComponent(const std::string& part,
                      const std::string& component,
                      PayloadSide side,
                      size_t count,
                      size_t unit_bytes,
                      size_t total_bytes) {
        const std::string label = candidate_ + " " + operation_ + " " + part +
                                  " " + component;
        ads_vso_benchmark::require(
            total_bytes == checkedProduct(count, unit_bytes, label),
            label + " total does not equal its actual count and unit width");
        rows_.push_back({part, component, side, count, unit_bytes, total_bytes});
        if (side == PayloadSide::Proof) {
            proof_component_bytes_ = checkedAdd(proof_component_bytes_, total_bytes, label);
        } else if (side == PayloadSide::Answer) {
            answer_component_bytes_ = checkedAdd(answer_component_bytes_, total_bytes, label);
        }
    }

    void addElements(const std::string& part,
                     const std::string& component,
                     PayloadSide side,
                     const ElementMeasurement& elements) {
        addComponent(part, component, side, elements.count, elements.unit_bytes,
                     elements.total_bytes);
    }

    void finalize(size_t proof_bytes, size_t answer_bytes, size_t response_bytes) {
        ads_vso_benchmark::require(
            proof_component_bytes_ == proof_bytes,
            candidate_ + " " + operation_ + " proof components disagree with proofBytes()");
        ads_vso_benchmark::require(
            answer_component_bytes_ == answer_bytes,
            candidate_ + " " + operation_ + " answer components disagree with answerBytes()");
        ads_vso_benchmark::require(
            response_bytes == checkedAdd(proof_bytes, answer_bytes,
                                         candidate_ + " " + operation_),
            candidate_ + " " + operation_ + " responseBytes() is not proof plus answer");

        proof_bytes_ = proof_bytes;
        answer_bytes_ = answer_bytes;
        response_bytes_ = response_bytes;
        rows_.push_back({"total", "proof_bytes", PayloadSide::Proof,
                         1, proof_bytes, proof_bytes});
        rows_.push_back({"total", "answer_bytes", PayloadSide::Answer,
                         1, answer_bytes, answer_bytes});
        rows_.push_back({"total", "response_bytes", PayloadSide::Response,
                         1, response_bytes, response_bytes});
    }

    size_t componentBytes(const std::string& part,
                          const std::string& component) const {
        size_t matches = 0;
        size_t bytes = 0;
        for (const auto& row : rows_) {
            if (row.part == part && row.component == component) {
                ++matches;
                bytes = row.total_bytes;
            }
        }
        ads_vso_benchmark::require(
            matches == 1,
            candidate_ + " " + operation_ + " lacks a unique " + part +
                " " + component + " component");
        return bytes;
    }

    size_t proofBytes() const { return proof_bytes_; }
    size_t answerBytes() const { return answer_bytes_; }
    size_t responseBytes() const { return response_bytes_; }

    size_t configId() const { return config_id_; }
    const std::string& operation() const { return operation_; }
    const std::string& candidate() const { return candidate_; }

    void writeCsv(std::ostream& output) const {
        for (const auto& row : rows_) {
            output << config_id_ << ',' << operation_ << ',' << candidate_ << ','
                   << m_ << ',' << n_ << ',' << answer_size_ << ','
                   << row.part << ',' << row.component << ',' << sideName(row.side)
                   << ',' << row.count << ',' << row.unit_bytes << ','
                   << row.total_bytes << '\n';
        }
    }

private:
    size_t config_id_;
    std::string operation_;
    std::string candidate_;
    size_t m_;
    size_t n_;
    size_t answer_size_;
    size_t proof_component_bytes_ = 0;
    size_t answer_component_bytes_ = 0;
    size_t proof_bytes_ = 0;
    size_t answer_bytes_ = 0;
    size_t response_bytes_ = 0;
    std::vector<ComponentRow> rows_;
};

void requireAicAccumulatorBinding(
    const std::vector<core::GroupElement>& aic_accumulators,
    const std::vector<core::GroupElement>& acc_values,
    size_t expected_m,
    const std::string& label) {
    ads_vso_benchmark::require(
        vso::VSO_AIC::matchesAccumulators(aic_accumulators, acc_values, expected_m),
        label + " AIC and accumulator proof disagree on answer accumulators");
}

template <typename AicProof>
void addVsoAicRows(ExportBlock& block,
                   const AicProof& aic_proof,
                   const std::vector<core::GroupElement>& acc_values,
                   size_t expected_m,
                   size_t g1_bytes,
                   const std::string& label) {
    requireAicAccumulatorBinding(aic_proof.accumulators, acc_values, expected_m, label);

    ElementCounter digests(g1_bytes, label + " path digests");
    digests.add(aic_proof.node_digests);
    block.addElements("aic", "path_digests", PayloadSide::Proof,
                      digests.measurement());

    ElementCounter witnesses(g1_bytes, label + " sibling witnesses");
    witnesses.add(aic_proof.witnesses);
    block.addElements("aic", "sibling_witnesses", PayloadSide::Proof,
                      witnesses.measurement());

    ElementCounter accumulators(g1_bytes, label + " AIC accumulators");
    accumulators.add(aic_proof.accumulators);
    block.addElements("aic", "accumulators", PayloadSide::Answer,
                      accumulators.measurement());
}

void addPttAicRows(ExportBlock& block,
                   const ptt::PTT_AICProof& aic_proof,
                   const std::vector<core::GroupElement>& acc_values,
                   size_t expected_m,
                   size_t g1_bytes,
                   const std::string& label) {
    requireAicAccumulatorBinding(aic_proof.accumulators, acc_values, expected_m, label);

    ElementCounter digests(g1_bytes, label + " path digests");
    ElementCounter witnesses(g1_bytes, label + " sibling witnesses");
    for (const auto& path : aic_proof.paths) {
        digests.add(path.delta);
        witnesses.add(path.omega);
    }
    block.addElements("aic", "path_digests", PayloadSide::Proof,
                      digests.measurement());
    block.addElements("aic", "sibling_witnesses", PayloadSide::Proof,
                      witnesses.measurement());

    ElementCounter accumulators(g1_bytes, label + " AIC accumulators");
    accumulators.add(aic_proof.accumulators);
    block.addElements("aic", "accumulators", PayloadSide::Answer,
                      accumulators.measurement());
}

ExportBlock exportVsoIntersection(size_t config_id,
                                  const Dataset& dataset,
                                  const vso::VSO_IntersectionProof& proof,
                                  size_t zr_bytes,
                                  size_t g1_bytes) {
    const size_t m = proof.acc_proof.m;
    ads_vso_benchmark::require(m == dataset.sets.size(),
                               "VSO intersection proof has the wrong m");
    ads_vso_benchmark::require(
        proof.acc_proof.intersection.size() == dataset.intersection_answer.size(),
        "VSO intersection proof has the wrong answer size");

    ExportBlock block(config_id, "intersection", "VSO", m, dataset.n,
                      proof.acc_proof.intersection.size());
    addVsoAicRows(block, proof.aic_proof, proof.acc_proof.acc_values, m, g1_bytes,
                  "VSO intersection");

    size_t enumerated_coefficients = 0;
    for (const auto& coefficients : proof.acc_proof.S_dot_coeffs) {
        enumerated_coefficients = checkedAdd(enumerated_coefficients,
                                             coefficients.size(),
                                             "VSO intersection coefficients");
    }
    const size_t coefficients = proof.acc_proof.coeffCount();
    ads_vso_benchmark::require(
        enumerated_coefficients == coefficients,
        "VSO intersection coeffCount() disagrees with real coefficient vectors");
    block.addComponent("acc_intersection", "coefficients", PayloadSide::Proof,
                       coefficients, zr_bytes,
                       checkedProduct(coefficients, zr_bytes,
                                      "VSO intersection coefficients"));

    const size_t answer_values = proof.acc_proof.intersection.size();
    block.addComponent("answer", "answer_values", PayloadSide::Answer,
                       answer_values, zr_bytes,
                       checkedProduct(answer_values, zr_bytes,
                                      "VSO intersection answer values"));
    block.finalize(proof.proofBytes(zr_bytes), proof.answerBytes(zr_bytes),
                   proof.responseBytes(zr_bytes));
    return block;
}

ExportBlock exportPttIntersection(size_t config_id,
                                  const Dataset& dataset,
                                  const ptt::PTT_IntersectionProof& proof,
                                  size_t zr_bytes,
                                  size_t g1_bytes) {
    const size_t m = proof.acc_proof.m;
    ads_vso_benchmark::require(m == dataset.sets.size(),
                               "PTT intersection proof has the wrong m");
    ads_vso_benchmark::require(
        proof.acc_proof.intersection.size() == dataset.intersection_answer.size(),
        "PTT intersection proof has the wrong answer size");

    ExportBlock block(config_id, "intersection", "PTT", m, dataset.n,
                      proof.acc_proof.intersection.size());
    addPttAicRows(block, proof.aic_proof, proof.acc_proof.acc_values, m, g1_bytes,
                  "PTT intersection");

    ElementCounter omega_dot(g1_bytes, "PTT intersection omega_dot");
    omega_dot.add(proof.acc_proof.omega_dot);
    block.addElements("acc_intersection", "omega_dot", PayloadSide::Proof,
                      omega_dot.measurement());

    ElementCounter omega_ddot(g1_bytes, "PTT intersection omega_ddot");
    omega_ddot.add(proof.acc_proof.omega_ddot);
    block.addElements("acc_intersection", "omega_ddot", PayloadSide::Proof,
                      omega_ddot.measurement());

    const size_t answer_values = proof.acc_proof.intersection.size();
    block.addComponent("answer", "answer_values", PayloadSide::Answer,
                       answer_values, zr_bytes,
                       checkedProduct(answer_values, zr_bytes,
                                      "PTT intersection answer values"));
    block.finalize(proof.proofBytes(zr_bytes), proof.answerBytes(zr_bytes),
                   proof.responseBytes(zr_bytes));
    return block;
}

ExportBlock exportVsoUnion(size_t config_id,
                           const Dataset& dataset,
                           const vso::VSO_UnionProof& proof,
                           size_t zr_bytes,
                           size_t g1_bytes) {
    const size_t m = proof.acc_proof.m;
    ads_vso_benchmark::require(m == dataset.sets.size(),
                               "VSO union proof has the wrong m");
    ads_vso_benchmark::require(proof.acc_proof.union_set.size() ==
                                   dataset.union_answer.size(),
                               "VSO union proof has the wrong answer size");

    ExportBlock block(config_id, "union", "VSO", m, dataset.n,
                      proof.acc_proof.union_set.size());
    addVsoAicRows(block, proof.aic_proof, proof.acc_proof.acc_values, m, g1_bytes,
                  "VSO union");

    ElementCounter q_hat(g1_bytes, "VSO union q_hat");
    q_hat.add(proof.acc_proof.Q_hat_witnesses);
    block.addElements("acc_union", "q_hat", PayloadSide::Proof,
                      q_hat.measurement());

    ElementCounter t_hat(g1_bytes, "VSO union t_hat");
    t_hat.add(proof.acc_proof.T_hat_witnesses);
    block.addElements("acc_union", "t_hat", PayloadSide::Proof,
                      t_hat.measurement());

    const size_t answer_values = proof.acc_proof.union_set.size();
    block.addComponent("answer", "answer_values", PayloadSide::Answer,
                       answer_values, zr_bytes,
                       checkedProduct(answer_values, zr_bytes,
                                      "VSO union answer values"));
    block.finalize(proof.proofBytes(zr_bytes), proof.answerBytes(zr_bytes),
                   proof.responseBytes(zr_bytes));
    return block;
}

ExportBlock exportPttUnion(size_t config_id,
                           const Dataset& dataset,
                           const ptt::PTT_UnionProof& proof,
                           size_t zr_bytes,
                           size_t g1_bytes) {
    const size_t m = proof.acc_proof.m;
    ads_vso_benchmark::require(m == dataset.sets.size(),
                               "PTT union proof has the wrong m");
    ads_vso_benchmark::require(proof.acc_proof.union_set.size() ==
                                   dataset.union_answer.size(),
                               "PTT union proof has the wrong answer size");
    ads_vso_benchmark::require(
        proof.acc_proof.element_set_indices.size() == proof.acc_proof.union_set.size() &&
            proof.acc_proof.membership_witnesses.size() == proof.acc_proof.union_set.size(),
        "PTT union membership vectors do not match the real union answer");

    ExportBlock block(config_id, "union", "PTT", m, dataset.n,
                      proof.acc_proof.union_set.size());
    addPttAicRows(block, proof.aic_proof, proof.acc_proof.acc_values, m, g1_bytes,
                  "PTT union");

    ElementCounter membership(g1_bytes, "PTT union membership witnesses");
    membership.add(proof.acc_proof.membership_witnesses);
    block.addElements("acc_union", "membership_witnesses", PayloadSide::Proof,
                      membership.measurement());

    const size_t membership_indices = proof.acc_proof.element_set_indices.size();
    block.addComponent("acc_union", "membership_indices", PayloadSide::Proof,
                       membership_indices, kU64Bytes,
                       checkedProduct(membership_indices, kU64Bytes,
                                      "PTT union membership indices"));

    ElementCounter omega_dot(g1_bytes, "PTT union omega_dot");
    omega_dot.add(proof.acc_proof.omega_dot);
    block.addElements("acc_union", "omega_dot", PayloadSide::Proof,
                      omega_dot.measurement());

    ElementCounter omega_ddot(g1_bytes, "PTT union omega_ddot");
    omega_ddot.add(proof.acc_proof.omega_ddot);
    block.addElements("acc_union", "omega_ddot", PayloadSide::Proof,
                      omega_ddot.measurement());

    ElementCounter gcd_acc(g1_bytes, "PTT union gcd_acc");
    gcd_acc.add(proof.acc_proof.gcd_acc);
    block.addElements("acc_union", "gcd_acc", PayloadSide::Proof,
                      gcd_acc.measurement());

    const size_t answer_values = proof.acc_proof.union_set.size();
    block.addComponent("answer", "answer_values", PayloadSide::Answer,
                       answer_values, zr_bytes,
                       checkedProduct(answer_values, zr_bytes,
                                      "PTT union answer values"));
    block.finalize(proof.proofBytes(zr_bytes), proof.answerBytes(zr_bytes),
                   proof.responseBytes(zr_bytes));
    return block;
}

void appendIntersectionBlocks(std::vector<ExportBlock>& blocks,
                              size_t config_id,
                              const Dataset& dataset,
                              core::PairingParams& pairing,
                              const mpz_class& alpha,
                              size_t zr_bytes,
                              size_t g1_bytes) {
    ads_vso_benchmark::require(dataset.sets.size() >= 2,
                               "Full intersection needs at least two sets");
    ads_vso_benchmark::requireSetupPreconditions(pairing, dataset, alpha);
    const size_t q = std::max<size_t>(2, dataset.n + 1);

    core::PolyAccumulator accumulator(&pairing);
    accumulator.setup(q, alpha);
    ads::MerkleTree tree(&accumulator);
    tree.buildFromSets(ads_vso_benchmark::asMpz(dataset.sets), pairing.getGroupOrder(), alpha);
    const ptt::PublicParams params(&pairing, &accumulator, tree.getRootDigest(),
                                   tree.getNumSets());

    const ptt::PTT_IntersectionProof ptt_proof =
        ptt::PTT_Intersection::prove(tree, dataset.intersection_answer, params);
    blocks.push_back(exportPttIntersection(config_id, dataset, ptt_proof, zr_bytes,
                                           g1_bytes));

    const vso::VSO_IntersectionProof vso_proof =
        vso::VSO_Intersection::prove(tree, dataset.intersection_answer, params);
    blocks.push_back(exportVsoIntersection(config_id, dataset, vso_proof, zr_bytes,
                                           g1_bytes));
}

void appendUnionBlocks(std::vector<ExportBlock>& blocks,
                       size_t config_id,
                       const Dataset& dataset,
                       core::PairingParams& pairing,
                       const mpz_class& alpha,
                       size_t zr_bytes,
                       size_t g1_bytes) {
    ads_vso_benchmark::require(dataset.sets.size() >= 2,
                               "Full union needs at least two sets");
    ads_vso_benchmark::requireSetupPreconditions(pairing, dataset, alpha);
    const size_t q = std::max({size_t(2), dataset.n + 1, dataset.N});

    core::PolyAccumulator accumulator(&pairing);
    accumulator.setup(q, alpha);
    ads::MerkleTree tree(&accumulator);
    tree.buildFromSets(ads_vso_benchmark::asMpz(dataset.sets), pairing.getGroupOrder(), alpha);
    const ptt::PublicParams params(&pairing, &accumulator, tree.getRootDigest(),
                                   tree.getNumSets());

    const ptt::PTT_UnionProof ptt_proof =
        ptt::PTT_Union::prove(tree, dataset.union_answer, params);
    blocks.push_back(exportPttUnion(config_id, dataset, ptt_proof, zr_bytes, g1_bytes));

    const vso::VSO_UnionProof vso_proof =
        vso::VSO_Union::prove(tree, dataset.union_answer, params);
    blocks.push_back(exportVsoUnion(config_id, dataset, vso_proof, zr_bytes, g1_bytes));
}

const ExportBlock& findBlock(const std::vector<ExportBlock>& blocks,
                             size_t config_id,
                             const std::string& operation,
                             const std::string& candidate) {
    const ExportBlock* result = nullptr;
    for (const auto& block : blocks) {
        if (block.configId() == config_id && block.operation() == operation &&
            block.candidate() == candidate) {
            ads_vso_benchmark::require(result == nullptr,
                                       "Quick export has duplicate candidate blocks");
            result = &block;
        }
    }
    ads_vso_benchmark::require(result != nullptr,
                               "Quick export lacks an expected candidate block");
    return *result;
}

void requireQuickOracles(const std::vector<ExportBlock>& blocks,
                         size_t zr_bytes,
                         size_t g1_bytes) {
    // These Appendix A constants are deliberately independent of proof API
    // formulas so that a payload-accounting regression fails closed.
    constexpr size_t kAicProofBytes = 1536;       // 12 * 128
    constexpr size_t kAicAnswerBytes = 384;       // 3 * 128
    constexpr size_t kVsiAccProofBytes = 180;     // 9 * 20
    constexpr size_t kVsoIntersectionResponse = 2120;  // 15 * 128 + 10 * 20
    constexpr size_t kVsoUnionAccProofBytes = 768;      // 6 * 128
    constexpr size_t kVsoUnionResponse = 2828;           // 21 * 128 + 7 * 20
    constexpr size_t kPttIntersectionResponse = 2708;    // 21 * 128 + 20
    constexpr size_t kPttUnionResponse = 3908;            // 29 * 128 + 56 + 7 * 20

    ads_vso_benchmark::require(g1_bytes == 128 && zr_bytes == 20,
                               "Quick export did not use the Appendix A b=128, w=20 profile");

    const ExportBlock& ptt_intersection =
        findBlock(blocks, 1, "intersection", "PTT");
    const ExportBlock& vso_intersection =
        findBlock(blocks, 1, "intersection", "VSO");
    const ExportBlock& ptt_union = findBlock(blocks, 2, "union", "PTT");
    const ExportBlock& vso_union = findBlock(blocks, 2, "union", "VSO");

    for (const ExportBlock* block : {&ptt_intersection, &vso_intersection,
                                     &ptt_union, &vso_union}) {
        const size_t aic_proof =
            checkedAdd(block->componentBytes("aic", "path_digests"),
                       block->componentBytes("aic", "sibling_witnesses"),
                       "quick AIC proof");
        ads_vso_benchmark::require(aic_proof == kAicProofBytes,
                                   "Quick AIC proof total disagrees with Appendix A");
        ads_vso_benchmark::require(
            block->componentBytes("aic", "accumulators") == kAicAnswerBytes,
            "Quick AIC answer total disagrees with Appendix A");
    }

    ads_vso_benchmark::require(
        vso_intersection.componentBytes("acc_intersection", "coefficients") ==
            kVsiAccProofBytes,
        "Quick VSI accumulator proof disagrees with Appendix A");
    ads_vso_benchmark::require(vso_intersection.responseBytes() ==
                                   kVsoIntersectionResponse,
                               "Quick VSO intersection response disagrees with Appendix A");
    ads_vso_benchmark::require(
        checkedAdd(vso_union.componentBytes("acc_union", "q_hat"),
                   vso_union.componentBytes("acc_union", "t_hat"),
                   "quick VSO union accumulator proof") == kVsoUnionAccProofBytes,
        "Quick VSO union accumulator proof disagrees with Appendix A");
    ads_vso_benchmark::require(vso_union.responseBytes() == kVsoUnionResponse,
                               "Quick VSO union response disagrees with Appendix A");
    ads_vso_benchmark::require(ptt_intersection.responseBytes() ==
                                   kPttIntersectionResponse,
                               "Quick PTT intersection response disagrees with Appendix A");
    ads_vso_benchmark::require(ptt_union.responseBytes() == kPttUnionResponse,
                               "Quick PTT union response disagrees with Appendix A");
}

std::vector<ExportBlock> buildExport(bool quick,
                                     core::PairingParams& pairing,
                                     const mpz_class& alpha,
                                     size_t zr_bytes,
                                     size_t g1_bytes) {
    std::vector<ExportBlock> blocks;
    if (quick) {
        const Dataset dataset = ads_vso_benchmark::makeQuickDataset();
        appendIntersectionBlocks(blocks, 1, dataset, pairing, alpha, zr_bytes, g1_bytes);
        appendUnionBlocks(blocks, 2, dataset, pairing, alpha, zr_bytes, g1_bytes);
        requireQuickOracles(blocks, zr_bytes, g1_bytes);
        return blocks;
    }

    size_t config_id = 1;
    for (const auto& row : ads_vso_benchmark::intersectionCases(false)) {
        const Dataset dataset = ads_vso_benchmark::makeIntersectionDataset(
            row.m, row.t, row.unique);
        appendIntersectionBlocks(blocks, config_id, dataset, pairing, alpha,
                                 zr_bytes, g1_bytes);
        ++config_id;
    }
    for (const auto& row : ads_vso_benchmark::unionCases(false)) {
        const Dataset dataset = ads_vso_benchmark::makeUnionDataset(
            row.m, row.expected_union, row.unique);
        appendUnionBlocks(blocks, config_id, dataset, pairing, alpha,
                          zr_bytes, g1_bytes);
        ++config_id;
    }
    ads_vso_benchmark::require(config_id == 23,
                               "Full proof-size export did not retain 22 grid configurations");
    return blocks;
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool quick = ads_vso_benchmark::parseQuick(argc, argv);
        const mpz_class alpha = ads_vso_benchmark::setupAlpha();
        core::PairingParams pairing = ads_vso_benchmark::loadPaperTypeAProfile();
        ads_vso_benchmark::emitParameterMetadata(pairing, "proof_sizes_export");
        const size_t zr_bytes = scalarBytes(pairing);
        const size_t g1_bytes = pairing.getG1Generator().sizeInBytes();
        const std::vector<ExportBlock> blocks =
            buildExport(quick, pairing, alpha, zr_bytes, g1_bytes);

        std::cout << "config_id,operation,candidate,m,n,answer_size,part,component,side,"
                     "count,unit_bytes,total_bytes\n";
        for (const auto& block : blocks) {
            block.writeCsv(std::cout);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_failed=" << error.what() << '\n';
        return 1;
    }
}
