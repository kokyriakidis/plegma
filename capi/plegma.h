/* plegma's C API: the consensus of a read set (a local assembly's, between two anchors), as `plegma poa -r 0`
 * writes it, from a C or C++ caller that assembles many. Built as build/libplegma.so (`pixi run build-capi`), the
 * Mojo runtime libraries it needs beside it in build/; link with -lplegma and an rpath to build/ (see README).
 *
 * Threads: every call is re-entrant, whatever options.threads each asks for, and a model is read-only once made, so
 * threads may share one.
 * Errors: nothing aborts the caller. A model that fails to load is NULL, its message in the caller's buffer; a
 * consensus that fails, or whose arguments are wrong, is a result holding the message (plegma_result_error).
 * Compatibility: plegma_options starts with its own size, so a caller built against an older plegma.h keeps working
 * with a newer library (the fields it does not know take their defaults).
 */
#ifndef PLEGMA_H
#define PLEGMA_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define PLEGMA_VERSION_MAJOR 0
#define PLEGMA_VERSION_MINOR 5
#define PLEGMA_VERSION_PATCH 0

/* The library's version, "major.minor.patch" (the header's, PLEGMA_VERSION_*, is what the caller was built with). */
const char* plegma_version(void);

/* The build identifier (release tag and short commit SHA for static builds, or version). */
const char* plegma_build_id(void);

/* Where a read is fixed in a local assembly: on both anchors (spanning it), on the left or the right anchor alone
 * (starting there, ending anywhere; or ending there), or on neither (inside the region: it makes no consensus, and
 * plegma_clustered_consensus aligns it inside one). */
enum { PLEGMA_ANCHOR_BOTH = 0, PLEGMA_ANCHOR_LEFT = 1, PLEGMA_ANCHOR_RIGHT = 2, PLEGMA_ANCHOR_INSIDE = 3 };

/* A read's strand for the homopolymer model: 0 as the consensus runs, 1 reverse-complemented to it, or unknown
 * (both strands' probabilities weigh half each). */
enum { PLEGMA_STRAND_FORWARD = 0, PLEGMA_STRAND_REVERSE = 1, PLEGMA_STRAND_UNKNOWN = 2 };

/* Order in which spanning reads are added to the POA graph: input order, progressive guide-tree order (default), or
 * longest first. */
enum { PLEGMA_ORDER_INPUT = 0, PLEGMA_ORDER_GUIDE = 1, PLEGMA_ORDER_LONGEST = 2 };

/* Kernel alignment mode for spanning reads: global (default), local, or extension. */
enum { PLEGMA_MODE_GLOBAL = 0, PLEGMA_MODE_LOCAL = 1, PLEGMA_MODE_EXTENSION = 2 };

/* How plegma_consensus runs: plegma poa's options. Set them with plegma_options_init first (plegma poa's defaults,
 * and `size`), then change what you need.
 *
 * - polish_rounds, likely_rounds: rounds of polishing by edit distance, then by likelihood (-P 50,20; >= 0).
 * - pinned: each read pinned to the consensus so far as minimap2 pins an alignment, the alignment only between the
 *   pins (-S, 1), or aligned to the whole graph (-N, 0). Pins pay on long, divergent sequences (a pangenome's
 *   alleles); on a local assembly's reads of one place they only cost (shasta2's chr21: 2.4 times the time, the same
 *   consensus), so a local assembler turns them off.
 * - min_cover: a one-directional assembly (no read spanning) stops where fewer reads go on (-c 5; >= 1).
 * - match, mismatch, gap_open1, gap_extend1, gap_open2, gap_extend2: abPOA's scoring (-M 2 -X 4 -O 4,24 -E 2,1); a
 *   g-long gap costs min(gap_open1 + g gap_extend1, gap_open2 + g gap_extend2), gap_open2 0: affine.
 * - band_b, band_f, band_max: the adaptive band, band_b + band_f L letters either side for a read of L (-b 10
 *   -f 0.01), at most band_max (-B 64; negative: no cap); band_b negative: no band. */
typedef struct plegma_options {
    uint32_t size; /* sizeof(plegma_options), set by plegma_options_init */
    int32_t polish_rounds;
    int32_t likely_rounds;
    int32_t pinned;
    int32_t min_cover;
    int32_t match;
    int32_t mismatch;
    int32_t gap_open1;
    int32_t gap_extend1;
    int32_t gap_open2;
    int32_t gap_extend2;
    int32_t band_b;
    float band_f;
    int32_t band_max;
    int32_t noise_run; /* plegma_clustered_consensus: clusters apart only by single letters in runs this long are one
                          (3; 0 never) */
    float two_lengths_db; /* clustered and phased consensus, with a model: how many dB better two run lengths must
                             explain the reads than one to keep two (15) */
    int32_t threads; /* worker threads for parallel stages (1: caller's thread only; >= 1; bit-exact across counts) */
    int32_t batch_size; /* snapshot mini-batch size for parallel single-locus POA (1: strict sequential; > 1:
                           deterministic snapshot batches, bit-exact across thread counts) */
    int32_t strand; /* try reverse-complementing spanning reads that score poorly (0 off, 1 on; 0 default) */
    int32_t order;  /* spanning-read addition order: PLEGMA_ORDER_* (PLEGMA_ORDER_GUIDE default) */
    int32_t mode;   /* spanning-read alignment mode: PLEGMA_MODE_* (PLEGMA_MODE_GLOBAL default) */
} plegma_options;

void plegma_options_init_sized(plegma_options* options, size_t struct_size);
/* The defaults for every field of the caller's own plegma_options, never a byte past it. (The library's
 * plegma_options_init symbol, which binaries built against an older plegma.h call, fills the 64 bytes those had.) */
void plegma_options_init(plegma_options* options);
#define plegma_options_init(options) plegma_options_init_sized((options), sizeof(plegma_options))

typedef struct plegma_model plegma_model;
typedef struct plegma_result plegma_result;
typedef struct plegma_scratch plegma_scratch;

/* Reusable scratch buffers for consensus calls: create one per worker thread and pass to the *_with_scratch calls
 * to avoid reallocating graph, POA and polishing buffers between windows. Not shared concurrently across threads. */
plegma_scratch* plegma_scratch_create(void);
void plegma_scratch_free(plegma_scratch* scratch);

/* A homopolymer model (shasta2's csv: base,strand,left,right,n,m,count,probability,logProbabilityDb), from a file
 * or from its text in memory. NULL on failure, the message (cut to error_size, NUL-ended) in error when given. */
plegma_model* plegma_model_load(const char* path, char* error, size_t error_size);
plegma_model* plegma_model_parse(const char* text, size_t length, char* error, size_t error_size);
void plegma_model_free(plegma_model* model);

/* The consensus of `count` reads: read i is sequences[i], lengths[i] letters long (A, C, G, T, lower case taken as
 * upper; any other byte is read as N, which matches nothing), fixed as anchors[i] says (NULL: all
 * PLEGMA_ANCHOR_BOTH), on strand strands[i] (NULL: all unknown). With a model every homopolymer run takes its most
 * likely length (plegma poa -H). options NULL: plegma poa's defaults. Never NULL; free it with plegma_result_free.
 * One part, polished; two (the left and the right side, unpolished) when no read spans both anchors and the two
 * sides could not be joined. A read may be empty (a read between adjacent anchors): on both anchors it is a vote for
 * no letter between them, and where most such reads are empty the consensus is; fixed at one end it says nothing.
 * Reads far from the consensus (more than 30% edits) shape the graph but are left out of polishing. */
plegma_result* plegma_consensus(size_t count, const uint8_t* const* sequences, const size_t* lengths,
                                const int32_t* anchors, const int32_t* strands, const plegma_model* model,
                                const plegma_options* options);
plegma_result* plegma_consensus_with_scratch(plegma_scratch* scratch, size_t count, const uint8_t* const* sequences,
                                             const size_t* lengths, const int32_t* anchors, const int32_t* strands,
                                             const plegma_model* model, const plegma_options* options);

/* Several consensus sequences of one read set (haplotypes: abPOA's -d, as a diploid caller asks for): at most
 * max_clusters (>= 1) parts, each the consensus of the reads nearest it, made and polished as plegma_consensus makes
 * one; a cluster stays apart only with at least min_freq (0 to 1) of the reads that make consensus sequences (not
 * PLEGMA_ANCHOR_INSIDE). The reads are clustered by the MSA columns where they disagree, then moved, k-means like, to
 * the consensus each aligns to more cheaply until none moves. Each read's alignment to its cluster's consensus
 * (plegma_result_placement) is at the options' scoring as costs (twice the scores: a mismatch 2 (mismatch + match),
 * a gap letter 2 gap_extend + match over twice the openings), gaps leftmost. Arguments as plegma_consensus's. */
plegma_result* plegma_clustered_consensus(size_t count, const uint8_t* const* sequences, const size_t* lengths,
                                          const int32_t* anchors, const int32_t* strands, const plegma_model* model,
                                          const plegma_options* options, int32_t max_clusters, float min_freq);
plegma_result* plegma_clustered_consensus_with_scratch(plegma_scratch* scratch, size_t count,
                                                       const uint8_t* const* sequences, const size_t* lengths,
                                                       const int32_t* anchors, const int32_t* strands,
                                                       const plegma_model* model, const plegma_options* options,
                                                       int32_t max_clusters, float min_freq);

/* The two haplotypes' consensus sequences of reads already phased: haplotypes[i] 0 or 1 (-1: neither, which builds on
 * the haplotype whose letters it carries where the two differ, on both where it covers no such place, on neither
 * where it carries as many of each, and is placed where it fits best). Each made as plegma_consensus makes one from
 * its reads; where the two differ only by homopolymer
 * lengths and a model is given, each such run decided on both haplotypes' reads (their own lengths only when that
 * explains the reads clearly better than one length for both). Two parts always; members and placements as
 * plegma_clustered_consensus's. */
plegma_result* plegma_phased_consensus(size_t count, const uint8_t* const* sequences, const size_t* lengths,
                                       const int32_t* anchors, const int32_t* strands, const int32_t* haplotypes,
                                       const plegma_model* model, const plegma_options* options);
plegma_result* plegma_phased_consensus_with_scratch(plegma_scratch* scratch, size_t count,
                                                    const uint8_t* const* sequences, const size_t* lengths,
                                                    const int32_t* anchors, const int32_t* strands,
                                                    const int32_t* haplotypes, const plegma_model* model,
                                                    const plegma_options* options);

/* One locus's reads for the parallel multi-locus batch calls: anchors/strands NULL take their defaults; haplotypes
 * is used by plegma_phased_consensus_batch only. */
typedef struct plegma_locus {
    size_t count;
    const uint8_t* const* sequences;
    const size_t* lengths;
    const int32_t* anchors;
    const int32_t* strands;
    const int32_t* haplotypes;
} plegma_locus;

/* Parallel multi-locus batch consensus calls: runs `batch_size` independent loci across options->threads workers
 * (longest first, one pooled scratch per worker), writing results[i] for each locus i (caller frees every non-NULL
 * results[i] with plegma_result_free). Bit-exact with calling the single-locus function on each locus. */
void plegma_consensus_batch(size_t batch_size, const plegma_locus* loci, const plegma_model* model,
                            const plegma_options* options, plegma_result** results);
void plegma_clustered_consensus_batch(size_t batch_size, const plegma_locus* loci, const plegma_model* model,
                                      const plegma_options* options, int32_t max_clusters, float min_freq,
                                      plegma_result** results);
void plegma_phased_consensus_batch(size_t batch_size, const plegma_locus* loci, const plegma_model* model,
                                   const plegma_options* options, plegma_result** results);

/* Partial-order multiple sequence alignment (`plegma poa -r 1`): requires PLEGMA_ANCHOR_BOTH, LEFT or RIGHT. Result
 * holds one equal-length aligned row ('-' in skipped columns) per input read (plegma_result_parts == count). */
plegma_result* plegma_msa(size_t count, const uint8_t* const* sequences, const size_t* lengths, const int32_t* anchors,
                          const plegma_options* options);
plegma_result* plegma_msa_with_scratch(plegma_scratch* scratch, size_t count, const uint8_t* const* sequences,
                                       const size_t* lengths, const int32_t* anchors, const plegma_options* options);

/* Partial-order graph as GFA 1.0 (`plegma poa -r 3` / `-r 4`): requires PLEGMA_ANCHOR_BOTH, LEFT or RIGHT. When
 * include_consensus != 0, adds the heaviest / consensus P-line (`Consensus_sequence`). Result holds one part: the GFA
 * 1.0 text. */
plegma_result* plegma_gfa(size_t count, const uint8_t* const* sequences, const size_t* lengths, const int32_t* anchors,
                          int32_t include_consensus, const plegma_options* options);
plegma_result* plegma_gfa_with_scratch(plegma_scratch* scratch, size_t count, const uint8_t* const* sequences,
                                       const size_t* lengths, const int32_t* anchors, int32_t include_consensus,
                                       const plegma_options* options);

/* Reference-anchored MSA presets and fragment anchor sides for plegma_ref_msa_ex. */
enum { PLEGMA_REF_PRESET_ASM5 = 0, PLEGMA_REF_PRESET_PGREALIGN = 1 };
enum { PLEGMA_FRAG_LEFT = 0, PLEGMA_FRAG_RIGHT = 1, PLEGMA_FRAG_INTERNAL = 2 };

/* Extended options for plegma_ref_msa_ex. Initialize with plegma_ref_options_init first. */
typedef struct plegma_ref_options {
    uint32_t size; /* sizeof(plegma_ref_options), set by plegma_ref_options_init */
    int32_t preset; /* PLEGMA_REF_PRESET_ASM5 (0) or PLEGMA_REF_PRESET_PGREALIGN (1) */
    int32_t match; /* custom scoring overrides preset when mismatch > 0 */
    int32_t mismatch;
    int32_t gap_open1;
    int32_t gap_extend1;
    int32_t gap_open2;
    int32_t gap_extend2;
    int32_t fallback; /* 1 to enable asm5->pgrealign divergent fallback, 0 to disable */
    int32_t fragment_global; /* 1 = global fragment alignment (pgrealign contract), 0 = semi-global with match reward */
    int32_t threads; /* >= 1 */
    int32_t reserved;
    size_t max_memory; /* per-pair memory cap in bytes (0 = default 2 GiB) */
    size_t max_exact_cells; /* auto-self-pin unpinned pairs exceeding this cell count (0 = unlimited exact) */
} plegma_ref_options;

/* Fills *options with defaults (asm5 preset, fallback enabled, global fragments, 1 thread). */
void plegma_ref_options_init(plegma_ref_options* options);

/* Reference-anchored MSA (`plegma ref`): aligns sequences[1..] to sequences[0] at asm5 costs (with pgrealign
 * fallback when unpinned) or pinned between left_flank and right_flank (pass both NULL with length 0 for unpinned).
 * Uses options->threads (options NULL: 1 thread). Result holds one aligned row per input sequence. */
plegma_result* plegma_ref_msa(size_t count, const uint8_t* const* sequences, const size_t* lengths,
                              const uint8_t* left_flank, size_t left_flank_length, const uint8_t* right_flank,
                              size_t right_flank_length, const plegma_options* options);

/* Extended reference-anchored MSA with configurable scoring/preset, auto-self-pinning, and native fragment placement.
 * Result holds `count + fragment_count` equal-length aligned rows (alleles first, then fragments). */
plegma_result* plegma_ref_msa_ex(size_t count, const uint8_t* const* sequences, const size_t* lengths,
                                 size_t fragment_count, const uint8_t* const* fragments,
                                 const size_t* fragment_lengths, const int32_t* fragment_sides,
                                 const uint8_t* left_flank, size_t left_flank_length, const uint8_t* right_flank,
                                 size_t right_flank_length, const plegma_ref_options* options);

/* A read's alignment to its cluster's consensus: the cluster (a part), the alignment's cost, and the spans it
 * covers, consensus letters consensus_start ..< consensus_end and read letters read_start ..< read_end. */
typedef struct plegma_placement {
    int64_t cluster;
    int64_t cost;
    int64_t consensus_start;
    int64_t consensus_end;
    int64_t read_start;
    int64_t read_end;
} plegma_placement;

/* The result's parts (0 on failure); part i's letters (valid until the result is freed) and their count; the
 * failure's message, or NULL. */
size_t plegma_result_parts(const plegma_result* result);
const uint8_t* plegma_result_sequence(const plegma_result* result, size_t part, size_t* length);
const char* plegma_result_error(const plegma_result* result);

/* Of a plegma_clustered_consensus or plegma_phased_consensus result: part i's reads (input indices, ascending; valid
 * until the result is freed) and their count; read r's alignment to its cluster's consensus as a CIGAR (=, X, I a letter
 * the read has and the consensus not, D one the consensus has and the read not; NUL-ended), its placement in
 * *placement when given. 0 reads and NULL for a plegma_consensus result, or a part or read out of range.
 * plegma_result_joined returns 1 if cluster `part` was joined (0 otherwise); plegma_result_margin returns read r's
 * cost margin to the next best cluster; plegma_result_reversed returns 1 if read r was reverse-complemented under
 * options.strand (0 otherwise). */
size_t plegma_result_members(const plegma_result* result, size_t part, const int32_t** reads);
const char* plegma_result_cigar(const plegma_result* result, size_t read, plegma_placement* placement);
int32_t plegma_result_joined(const plegma_result* result, size_t part);
int64_t plegma_result_margin(const plegma_result* result, size_t read);
int32_t plegma_result_reversed(const plegma_result* result, size_t read);
void plegma_result_free(plegma_result* result);

#ifdef __cplusplus
}
#endif

#endif
