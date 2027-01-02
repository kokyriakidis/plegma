// plegma's C++ API: a header-only wrapper over plegma.h. A Model owns a loaded homopolymer model (load it once,
// share it across threads); consensus() takes the reads and returns the consensus parts, throwing
// std::runtime_error on failure.
//
//     plegma::Model model = plegma::Model::load("HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv");
//     std::vector<plegma::Read> reads = {{"ACGT...", plegma::Anchor::Both, plegma::Strand::Forward}, ...};
//     std::vector<std::string> parts = plegma::consensus(reads, &model, plegma::Options().pinned(false));
#pragma once

#include "plegma.h"

#include <cstdint>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace plegma {

static_assert(sizeof(plegma_options) == 84, "plegma_options laid out as the library reads it");

enum class Anchor : std::int32_t {
    Both = PLEGMA_ANCHOR_BOTH,
    Left = PLEGMA_ANCHOR_LEFT,
    Right = PLEGMA_ANCHOR_RIGHT,
    Inside = PLEGMA_ANCHOR_INSIDE
};
enum class Strand : std::int32_t {
    Forward = PLEGMA_STRAND_FORWARD,
    Reverse = PLEGMA_STRAND_REVERSE,
    Unknown = PLEGMA_STRAND_UNKNOWN
};
enum class Order : std::int32_t {
    Input = PLEGMA_ORDER_INPUT,
    Guide = PLEGMA_ORDER_GUIDE,
    Longest = PLEGMA_ORDER_LONGEST
};
enum class Mode : std::int32_t {
    Global = PLEGMA_MODE_GLOBAL,
    Local = PLEGMA_MODE_LOCAL,
    Extension = PLEGMA_MODE_EXTENSION
};

// A read of a local assembly: its letters (A, C, G, T), where it is fixed, its strand (for the homopolymer model).
struct Read {
    std::string_view sequence;
    Anchor anchor = Anchor::Both;
    Strand strand = Strand::Unknown;
};

// The library's version ("major.minor.patch").
inline std::string version() { return plegma_version(); }
inline std::string build_id() { return plegma_build_id(); }

// plegma poa's options (plegma_options in plegma.h, which says what each means): polishing rounds by edit distance,
// then by likelihood (-P); each read pinned to the consensus so far (-S) or aligned to the whole graph (-N: pinned
// false, what a local assembler wants); where a one-directional assembly stops (-c); the scoring (-M -X -O -E) and
// the adaptive band (-b -f -B). Default: plegma poa's. A value out of range fails the consensus call.
struct Options {
    plegma_options values;
    Options() { plegma_options_init_sized(&values, sizeof(values)); }
    Options& polishRounds(std::int32_t rounds) { values.polish_rounds = rounds; return *this; }
    Options& likelyRounds(std::int32_t rounds) { values.likely_rounds = rounds; return *this; }
    Options& pinned(bool pinned) { values.pinned = pinned ? 1 : 0; return *this; }
    Options& minCover(std::int32_t cover) { values.min_cover = cover; return *this; }
    Options& scoring(std::int32_t match, std::int32_t mismatch)
    {
        values.match = match;
        values.mismatch = mismatch;
        return *this;
    }
    Options& gaps(std::int32_t open1, std::int32_t extend1, std::int32_t open2 = 0, std::int32_t extend2 = 0)
    {
        values.gap_open1 = open1;
        values.gap_extend1 = extend1;
        values.gap_open2 = open2;
        values.gap_extend2 = extend2;
        return *this;
    }
    Options& noiseRun(std::int32_t run) { values.noise_run = run; return *this; }
    Options& twoLengthsDb(float db) { values.two_lengths_db = db; return *this; }
    Options& threads(std::int32_t count) { values.threads = count; return *this; }
    Options& batchSize(std::int32_t size) { values.batch_size = size; return *this; }
    Options& strand(bool enable) { values.strand = enable ? 1 : 0; return *this; }
    Options& order(Order value) { values.order = static_cast<std::int32_t>(value); return *this; }
    Options& mode(Mode value) { values.mode = static_cast<std::int32_t>(value); return *this; }
    Options& band(std::int32_t b, float f, std::int32_t max = 64)
    {
        values.band_b = b;
        values.band_f = f;
        values.band_max = max;
        return *this;
    }
};

// A homopolymer model (shasta2's csv), read-only once made.
class Model {
public:
    static Model load(const std::string& path)
    {
        char error[512] = {0};
        plegma_model* model = plegma_model_load(path.c_str(), error, sizeof error);
        if (not model) {
            throw std::runtime_error(std::string("plegma: ") + error);
        }
        return Model(model);
    }

    static Model parse(std::string_view text)
    {
        char error[512] = {0};
        plegma_model* model = plegma_model_parse(text.data(), text.size(), error, sizeof error);
        if (not model) {
            throw std::runtime_error(std::string("plegma: ") + error);
        }
        return Model(model);
    }

    const plegma_model* get() const { return model.get(); }

private:
    struct Free {
        void operator()(plegma_model* model) const { plegma_model_free(model); }
    };
    std::unique_ptr<plegma_model, Free> model;
    explicit Model(plegma_model* model) : model(model) {}
};

// Reusable scratch buffers for consensus calls: create one per worker thread and pass to consensus(),
// clusteredConsensus(), or phasedConsensus() to avoid reallocating buffers across windows.
class Scratch {
public:
    Scratch() : scratch(plegma_scratch_create()) {}
    plegma_scratch* get() const { return scratch.get(); }

private:
    struct Free {
        void operator()(plegma_scratch* s) const { plegma_scratch_free(s); }
    };
    std::unique_ptr<plegma_scratch, Free> scratch;
};

// The consensus of the reads, as plegma poa -r 0 writes it (with -H when a model is given): one part, or the left and
// the right side when no read spans both anchors and the two could not be joined.
inline std::vector<std::string> consensus(const std::vector<Read>& reads, const Model* model = nullptr,
                                          const Options& options = Options(), Scratch* scratch = nullptr)
{
    std::vector<const std::uint8_t*> sequences;
    std::vector<std::size_t> lengths;
    std::vector<std::int32_t> anchors;
    std::vector<std::int32_t> strands;
    sequences.reserve(reads.size());
    lengths.reserve(reads.size());
    anchors.reserve(reads.size());
    strands.reserve(reads.size());
    for (const Read& read : reads) {
        sequences.push_back(reinterpret_cast<const std::uint8_t*>(read.sequence.data()));
        lengths.push_back(read.sequence.size());
        anchors.push_back(static_cast<std::int32_t>(read.anchor));
        strands.push_back(static_cast<std::int32_t>(read.strand));
    }
    std::unique_ptr<plegma_result, void (*)(plegma_result*)> result(
        plegma_consensus_with_scratch(scratch ? scratch->get() : nullptr, reads.size(), sequences.data(),
                                      lengths.data(), anchors.data(), strands.data(), model ? model->get() : nullptr,
                                      &options.values),
        plegma_result_free);
    if (const char* error = plegma_result_error(result.get())) {
        throw std::runtime_error(std::string("plegma: ") + error);
    }
    std::vector<std::string> parts;
    for (std::size_t part = 0; part < plegma_result_parts(result.get()); part++) {
        std::size_t length = 0;
        const std::uint8_t* letters = plegma_result_sequence(result.get(), part, &length);
        if (length > 0 && letters) {
            parts.emplace_back(reinterpret_cast<const char*>(letters), length);
        } else {
            parts.emplace_back();
        }
    }
    return parts;
}

// A read's alignment to its cluster's consensus (plegma_placement): the cluster, the CIGAR (=, X, I, D), its cost and
// the spans it covers, [consensusStart, consensusEnd) and [readStart, readEnd).
struct Placement {
    int cluster = -1;
    std::string cigar;
    std::int64_t cost = 0;
    std::size_t consensusStart = 0, consensusEnd = 0, readStart = 0, readEnd = 0;
    std::int64_t margin = 0;
    bool reversed = false;
};

// plegma_clustered_consensus's outcome: per cluster its consensus, its reads (input indices) and whether it is
// joined; per read its placement.
struct Clustering {
    std::vector<std::string> consensus;
    std::vector<std::vector<int>> members;
    std::vector<bool> joined;
    std::vector<Placement> placements;
};

namespace detail {
struct PackedReads {
    std::vector<const std::uint8_t*> sequences;
    std::vector<std::size_t> lengths;
    std::vector<std::int32_t> anchors;
    std::vector<std::int32_t> strands;

    explicit PackedReads(const std::vector<Read>& reads)
    {
        sequences.reserve(reads.size());
        lengths.reserve(reads.size());
        anchors.reserve(reads.size());
        strands.reserve(reads.size());
        for (const Read& read : reads) {
            sequences.push_back(reinterpret_cast<const std::uint8_t*>(read.sequence.data()));
            lengths.push_back(read.sequence.size());
            anchors.push_back(static_cast<std::int32_t>(read.anchor));
            strands.push_back(static_cast<std::int32_t>(read.strand));
        }
    }
};

inline std::vector<std::string> extractParts(plegma_result* result)
{
    std::vector<std::string> out;
    const std::size_t n = plegma_result_parts(result);
    out.reserve(n);
    for (std::size_t part = 0; part < n; part++) {
        std::size_t length = 0;
        const std::uint8_t* letters = plegma_result_sequence(result, part, &length);
        if (length > 0 && letters) {
            out.emplace_back(reinterpret_cast<const char*>(letters), length);
        } else {
            out.emplace_back();
        }
    }
    return out;
}

inline std::vector<std::string> parts(plegma_result* raw)
{
    std::unique_ptr<plegma_result, void (*)(plegma_result*)> result(raw, plegma_result_free);
    if (const char* error = plegma_result_error(result.get())) {
        throw std::runtime_error(std::string("plegma: ") + error);
    }
    return extractParts(result.get());
}

template <typename SeqList>
inline std::vector<std::string> refMsaImpl(const SeqList& sequences, const std::uint8_t* leftFlank,
                                           std::size_t leftLen, const std::uint8_t* rightFlank,
                                           std::size_t rightLen, const Options& options)
{
    std::vector<const std::uint8_t*> ptrs;
    std::vector<std::size_t> lens;
    ptrs.reserve(sequences.size());
    lens.reserve(sequences.size());
    for (const auto& seq : sequences) {
        std::string_view sv(seq);
        ptrs.push_back(reinterpret_cast<const std::uint8_t*>(sv.data()));
        lens.push_back(sv.size());
    }
    return parts(plegma_ref_msa(sequences.size(), ptrs.data(), lens.data(), leftFlank, leftLen, rightFlank,
                                rightLen, &options.values));
}

inline Clustering clustering(plegma_result* raw, std::size_t count)
{
    std::unique_ptr<plegma_result, void (*)(plegma_result*)> result(raw, plegma_result_free);
    if (const char* error = plegma_result_error(result.get())) {
        throw std::runtime_error(std::string("plegma: ") + error);
    }
    Clustering out;
    out.consensus = extractParts(result.get());
    for (std::size_t part = 0; part < out.consensus.size(); part++) {
        const std::int32_t* ids = nullptr;
        std::size_t n = plegma_result_members(result.get(), part, &ids);
        if (n > 0 && ids) {
            out.members.emplace_back(ids, ids + n);
        } else {
            out.members.emplace_back();
        }
        out.joined.push_back(plegma_result_joined(result.get(), part) != 0);
    }
    for (std::size_t r = 0; r < count; r++) {
        plegma_placement held{};
        const char* cigar = plegma_result_cigar(result.get(), r, &held);
        Placement placement;
        if (!cigar) {
            // No placement for this read: the defaults (cluster -1), not the zeroed struct's cluster 0.
            out.placements.push_back(std::move(placement));
            continue;
        }
        placement.cluster = static_cast<int>(held.cluster);
        placement.cigar = cigar;
        placement.cost = held.cost;
        placement.consensusStart = static_cast<std::size_t>(held.consensus_start);
        placement.consensusEnd = static_cast<std::size_t>(held.consensus_end);
        placement.readStart = static_cast<std::size_t>(held.read_start);
        placement.readEnd = static_cast<std::size_t>(held.read_end);
        placement.margin = plegma_result_margin(result.get(), r);
        placement.reversed = plegma_result_reversed(result.get(), r) != 0;
        out.placements.push_back(std::move(placement));
    }
    return out;
}
}  // namespace detail

// At most maxClusters consensus sequences of the reads (haplotypes, abPOA's -d), each from the reads nearest it, a
// cluster kept apart only with at least minFreq of the reads (see plegma_clustered_consensus).
inline Clustering clusteredConsensus(const std::vector<Read>& reads, const Model* model = nullptr,
                                     const Options& options = Options(), int maxClusters = 2, float minFreq = 0.25f,
                                     Scratch* scratch = nullptr)
{
    std::vector<const std::uint8_t*> sequences;
    std::vector<std::size_t> lengths;
    std::vector<std::int32_t> anchors;
    std::vector<std::int32_t> strands;
    sequences.reserve(reads.size());
    lengths.reserve(reads.size());
    anchors.reserve(reads.size());
    strands.reserve(reads.size());
    for (const Read& read : reads) {
        sequences.push_back(reinterpret_cast<const std::uint8_t*>(read.sequence.data()));
        lengths.push_back(read.sequence.size());
        anchors.push_back(static_cast<std::int32_t>(read.anchor));
        strands.push_back(static_cast<std::int32_t>(read.strand));
    }
    return detail::clustering(
        plegma_clustered_consensus_with_scratch(scratch ? scratch->get() : nullptr, reads.size(), sequences.data(),
                                                lengths.data(), anchors.data(), strands.data(),
                                                model ? model->get() : nullptr, &options.values, maxClusters, minFreq),
        reads.size());
}

// The two haplotypes' consensus sequences of reads already phased (haplotypes[i] 0, 1 or -1; see
// plegma_phased_consensus).
inline Clustering phasedConsensus(const std::vector<Read>& reads, const std::vector<int>& haplotypes,
                                  const Model* model = nullptr, const Options& options = Options(),
                                  Scratch* scratch = nullptr)
{
    if (haplotypes.size() != reads.size()) throw std::runtime_error("plegma: one haplotype per read");
    std::vector<const std::uint8_t*> sequences;
    std::vector<std::size_t> lengths;
    std::vector<std::int32_t> anchors, strands, haps;
    sequences.reserve(reads.size());
    lengths.reserve(reads.size());
    anchors.reserve(reads.size());
    strands.reserve(reads.size());
    haps.reserve(reads.size());
    for (std::size_t r = 0; r < reads.size(); r++) {
        sequences.push_back(reinterpret_cast<const std::uint8_t*>(reads[r].sequence.data()));
        lengths.push_back(reads[r].sequence.size());
        anchors.push_back(static_cast<std::int32_t>(reads[r].anchor));
        strands.push_back(static_cast<std::int32_t>(reads[r].strand));
        haps.push_back(static_cast<std::int32_t>(haplotypes[r]));
    }
    return detail::clustering(
        plegma_phased_consensus_with_scratch(scratch ? scratch->get() : nullptr, reads.size(), sequences.data(),
                                             lengths.data(), anchors.data(), strands.data(), haps.data(),
                                             model ? model->get() : nullptr, &options.values),
        reads.size());
}

namespace detail {
struct ResultBatchGuard {
    std::vector<plegma_result*> raw;
    explicit ResultBatchGuard(std::size_t n) : raw(n, nullptr) {}
    ~ResultBatchGuard()
    {
        for (plegma_result* r : raw) {
            if (r) plegma_result_free(r);
        }
    }
    plegma_result* take(std::size_t i)
    {
        plegma_result* r = raw[i];
        raw[i] = nullptr;
        return r;
    }
};

struct PackedBatch {
    std::vector<const std::uint8_t*> sequences;
    std::vector<std::size_t> lengths;
    std::vector<std::int32_t> anchors;
    std::vector<std::int32_t> strands;
    std::vector<std::int32_t> haps;
    std::vector<plegma_locus> loci;

    explicit PackedBatch(const std::vector<std::vector<Read>>& batch,
                         const std::vector<std::vector<int>>* haplotypesBatch = nullptr)
    {
        const std::size_t n = batch.size();
        std::size_t total = 0;
        for (std::size_t i = 0; i < n; i++) {
            if (haplotypesBatch && (*haplotypesBatch)[i].size() != batch[i].size()) {
                throw std::runtime_error("plegma: one haplotype per read");
            }
            total += batch[i].size();
        }
        sequences.reserve(total);
        lengths.reserve(total);
        anchors.reserve(total);
        strands.reserve(total);
        if (haplotypesBatch) haps.reserve(total);
        loci.resize(n);
        std::size_t offset = 0;
        for (std::size_t i = 0; i < n; i++) {
            const auto& reads = batch[i];
            for (std::size_t r = 0; r < reads.size(); r++) {
                sequences.push_back(reinterpret_cast<const std::uint8_t*>(reads[r].sequence.data()));
                lengths.push_back(reads[r].sequence.size());
                anchors.push_back(static_cast<std::int32_t>(reads[r].anchor));
                strands.push_back(static_cast<std::int32_t>(reads[r].strand));
                if (haplotypesBatch) haps.push_back(static_cast<std::int32_t>((*haplotypesBatch)[i][r]));
            }
            const bool any = !reads.empty();
            loci[i] = {reads.size(),
                       any ? sequences.data() + offset : nullptr,
                       any ? lengths.data() + offset : nullptr,
                       any ? anchors.data() + offset : nullptr,
                       any ? strands.data() + offset : nullptr,
                       (any && haplotypesBatch) ? haps.data() + offset : nullptr};
            offset += reads.size();
        }
    }
};
}  // namespace detail

// Parallel multi-locus consensus across `batch` (scheduled longest-first over options.threads workers).
inline std::vector<std::vector<std::string>> consensusBatch(const std::vector<std::vector<Read>>& batch,
                                                            const Model* model = nullptr,
                                                            const Options& options = Options())
{
    if (batch.empty()) return {};
    detail::PackedBatch packed(batch);
    detail::ResultBatchGuard guard(batch.size());
    plegma_consensus_batch(batch.size(), packed.loci.data(), model ? model->get() : nullptr, &options.values,
                           guard.raw.data());
    std::vector<std::vector<std::string>> out;
    out.reserve(batch.size());
    for (std::size_t i = 0; i < batch.size(); i++) {
        plegma_result* res = guard.raw[i];
        if (const char* error = plegma_result_error(res)) {
            throw std::runtime_error(std::string("plegma: ") + error);
        }
        std::vector<std::string> parts;
        for (std::size_t part = 0; part < plegma_result_parts(res); part++) {
            std::size_t length = 0;
            const std::uint8_t* letters = plegma_result_sequence(res, part, &length);
            if (length > 0 && letters) {
                parts.emplace_back(reinterpret_cast<const char*>(letters), length);
            } else {
                parts.emplace_back();
            }
        }
        out.push_back(std::move(parts));
    }
    return out;
}

// Parallel multi-locus clusteredConsensus across `batch`.
inline std::vector<Clustering> clusteredConsensusBatch(const std::vector<std::vector<Read>>& batch,
                                                       const Model* model = nullptr,
                                                       const Options& options = Options(), int maxClusters = 2,
                                                       float minFreq = 0.25f)
{
    if (maxClusters < 1) throw std::runtime_error("plegma: max_clusters must be at least 1");
    if (!(minFreq >= 0.0f && minFreq <= 1.0f)) throw std::runtime_error("plegma: min_freq must be between 0 and 1");
    if (batch.empty()) return {};
    detail::PackedBatch packed(batch);
    detail::ResultBatchGuard guard(batch.size());
    plegma_clustered_consensus_batch(batch.size(), packed.loci.data(), model ? model->get() : nullptr, &options.values,
                                     maxClusters, minFreq, guard.raw.data());
    std::vector<Clustering> out;
    out.reserve(batch.size());
    for (std::size_t i = 0; i < batch.size(); i++) {
        out.push_back(detail::clustering(guard.take(i), batch[i].size()));
    }
    return out;
}

// Parallel multi-locus phasedConsensus across `batch`.
inline std::vector<Clustering> phasedConsensusBatch(const std::vector<std::vector<Read>>& batch,
                                                    const std::vector<std::vector<int>>& haplotypesBatch,
                                                    const Model* model = nullptr, const Options& options = Options())
{
    if (haplotypesBatch.size() != batch.size()) throw std::runtime_error("plegma: one haplotype list per locus");
    if (batch.empty()) return {};
    detail::PackedBatch packed(batch, &haplotypesBatch);
    detail::ResultBatchGuard guard(batch.size());
    plegma_phased_consensus_batch(batch.size(), packed.loci.data(), model ? model->get() : nullptr, &options.values,
                                  guard.raw.data());
    std::vector<Clustering> out;
    out.reserve(batch.size());
    for (std::size_t i = 0; i < batch.size(); i++) {
        out.push_back(detail::clustering(guard.take(i), batch[i].size()));
    }
    return out;
}

// Partial-order multiple sequence alignment (`plegma poa -r 1`): requires Anchor::Both, Left or Right.
// Returns one equal-length aligned row ('-' in skipped columns) per read.
inline std::vector<std::string> msa(const std::vector<Read>& reads, const Options& options = Options(),
                                    Scratch* scratch = nullptr)
{
    detail::PackedReads packed(reads);
    return detail::parts(plegma_msa_with_scratch(
        scratch ? scratch->get() : nullptr, reads.size(), packed.sequences.data(), packed.lengths.data(),
        packed.anchors.data(), &options.values));
}

// Partial-order graph as GFA 1.0 (`plegma poa -r 3` / `-r 4`): requires Anchor::Both, Left or Right.
// When includeConsensus is true, includes the heaviest / consensus P-line (`Consensus_sequence`).
inline std::string gfa(const std::vector<Read>& reads, bool includeConsensus = false,
                       const Options& options = Options(), Scratch* scratch = nullptr)
{
    detail::PackedReads packed(reads);
    std::vector<std::string> out = detail::parts(plegma_gfa_with_scratch(
        scratch ? scratch->get() : nullptr, reads.size(), packed.sequences.data(), packed.lengths.data(),
        packed.anchors.data(), includeConsensus ? 1 : 0, &options.values));
    return out.empty() ? std::string() : std::move(out[0]);
}

// Reference-anchored MSA (`plegma ref`): aligns sequences[1..] to sequences[0] at asm5 costs (with pgrealign
// fallback) or pinned between leftFlank and rightFlank. Uses options.threads.
inline std::vector<std::string> refMsa(const std::vector<std::string_view>& sequences,
                                       const Options& options = Options())
{
    return detail::refMsaImpl(sequences, nullptr, 0, nullptr, 0, options);
}

inline std::vector<std::string> refMsa(const std::vector<std::string>& sequences,
                                       const Options& options = Options())
{
    return detail::refMsaImpl(sequences, nullptr, 0, nullptr, 0, options);
}

inline std::vector<std::string> refMsa(std::initializer_list<std::string_view> sequences,
                                       const Options& options = Options())
{
    return detail::refMsaImpl(sequences, nullptr, 0, nullptr, 0, options);
}

inline std::vector<std::string> refMsa(const std::vector<std::string_view>& sequences, std::string_view leftFlank,
                                       std::string_view rightFlank, const Options& options = Options())
{
    static const std::uint8_t empty = 0;
    const auto* lp = leftFlank.data() ? reinterpret_cast<const std::uint8_t*>(leftFlank.data()) : &empty;
    const auto* rp = rightFlank.data() ? reinterpret_cast<const std::uint8_t*>(rightFlank.data()) : &empty;
    return detail::refMsaImpl(sequences, lp, leftFlank.size(), rp, rightFlank.size(), options);
}

inline std::vector<std::string> refMsa(const std::vector<std::string>& sequences, std::string_view leftFlank,
                                       std::string_view rightFlank, const Options& options = Options())
{
    static const std::uint8_t empty = 0;
    const auto* lp = leftFlank.data() ? reinterpret_cast<const std::uint8_t*>(leftFlank.data()) : &empty;
    const auto* rp = rightFlank.data() ? reinterpret_cast<const std::uint8_t*>(rightFlank.data()) : &empty;
    return detail::refMsaImpl(sequences, lp, leftFlank.size(), rp, rightFlank.size(), options);
}

inline std::vector<std::string> refMsa(std::initializer_list<std::string_view> sequences,
                                       std::string_view leftFlank, std::string_view rightFlank,
                                       const Options& options = Options())
{
    static const std::uint8_t empty = 0;
    const auto* lp = leftFlank.data() ? reinterpret_cast<const std::uint8_t*>(leftFlank.data()) : &empty;
    const auto* rp = rightFlank.data() ? reinterpret_cast<const std::uint8_t*>(rightFlank.data()) : &empty;
    return detail::refMsaImpl(sequences, lp, leftFlank.size(), rp, rightFlank.size(), options);
}

struct RefOptions {
    plegma_ref_options values;

    RefOptions() { plegma_ref_options_init(&values); }
    RefOptions& preset(std::int32_t value) {
        values.preset = value;
        return *this;
    }
    RefOptions& scores(std::int32_t match, std::int32_t mismatch, std::int32_t open1, std::int32_t extend1,
                       std::int32_t open2 = 0, std::int32_t extend2 = 0) {
        values.match = match;
        values.mismatch = mismatch;
        values.gap_open1 = open1;
        values.gap_extend1 = extend1;
        values.gap_open2 = open2;
        values.gap_extend2 = extend2;
        return *this;
    }
    RefOptions& fallback(bool enable) {
        values.fallback = enable ? 1 : 0;
        return *this;
    }
    RefOptions& fragmentGlobal(bool enable) {
        values.fragment_global = enable ? 1 : 0;
        return *this;
    }
    RefOptions& threads(std::int32_t value) {
        values.threads = value;
        return *this;
    }
    RefOptions& maxMemory(std::size_t bytes) {
        values.max_memory = bytes;
        return *this;
    }
    RefOptions& maxExactCells(std::size_t cells) {
        values.max_exact_cells = cells;
        return *this;
    }
};

inline std::vector<std::string> refMsaEx(const std::vector<std::string>& sequences,
                                         const std::vector<std::string>& fragments = {},
                                         const std::vector<std::int32_t>& fragmentSides = {},
                                         std::string_view leftFlank = {}, std::string_view rightFlank = {},
                                         const RefOptions& options = RefOptions())
{
    std::vector<const std::uint8_t*> ptrs;
    std::vector<std::size_t> lens;
    ptrs.reserve(sequences.size());
    lens.reserve(sequences.size());
    for (const auto& seq : sequences) {
        ptrs.push_back(reinterpret_cast<const std::uint8_t*>(seq.data()));
        lens.push_back(seq.size());
    }
    std::vector<const std::uint8_t*> fptrs;
    std::vector<std::size_t> flens;
    fptrs.reserve(fragments.size());
    flens.reserve(fragments.size());
    for (const auto& frag : fragments) {
        fptrs.push_back(reinterpret_cast<const std::uint8_t*>(frag.data()));
        flens.push_back(frag.size());
    }
    static const std::uint8_t empty = 0;
    const bool hasFlanks = !leftFlank.empty() || !rightFlank.empty() || (leftFlank.data() && rightFlank.data());
    const std::uint8_t* lp = hasFlanks ? (leftFlank.data() ? reinterpret_cast<const std::uint8_t*>(leftFlank.data()) : &empty) : nullptr;
    const std::uint8_t* rp = hasFlanks ? (rightFlank.data() ? reinterpret_cast<const std::uint8_t*>(rightFlank.data()) : &empty) : nullptr;
    return detail::parts(plegma_ref_msa_ex(
        sequences.size(), ptrs.data(), lens.data(), fragments.size(),
        fragments.empty() ? nullptr : fptrs.data(),
        fragments.empty() ? nullptr : flens.data(),
        fragmentSides.empty() ? nullptr : fragmentSides.data(),
        lp, hasFlanks ? leftFlank.size() : 0,
        rp, hasFlanks ? rightFlank.size() : 0,
        &options.values));
}

}  // namespace plegma
