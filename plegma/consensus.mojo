"""The consensus of a set of reads as one call: `plegma poa`'s default output (`-r 0`) as a library function, for a
caller that assembles many small read sets (a local assembler's, between two anchors) and would rather not run the
command for each.

`consensus` takes the reads, each anchored as a local assembly's reads are (`BOTH`, `LEFT`, `RIGHT`) and on a strand
(`STRAND_UNKNOWN` when not known), and returns what `plegma poa -r 0` writes: one sequence, polished; or, when no read
spans both anchors and the two sides could not be joined, the left side's and the right side's, unpolished.
"""

from std.atomic import Atomic
from std.math import isfinite

from karan import Aligner
from karan.common import spread, thread_count

from .bands import PolishScratch
from .graph import Graph
from .homopolymer import STRAND_UNKNOWN, HomopolymerModel
from .kernel import BOTH, GLOBAL, INSIDE, LEFT, RIGHT
from .poa import Poa, PoaOptions, PoaScratch, _poa_with_scratch
from .polish import _polish_inner, polish_with_scratch


def _check(count: Int, anchors: List[Int], strands: List[Int]) raises:
    """`consensus`'s anchors and strands for `count` sequences: none (the defaults), or one each and valid."""
    if len(anchors) != 0 and len(anchors) != count:
        raise Error(t"{len(anchors)} anchors for {count} sequences")
    if len(strands) != 0 and len(strands) != count:
        raise Error(t"{len(strands)} strands for {count} sequences")
    for r in range(len(anchors)):
        var a = anchors[r]
        if a != BOTH and a != LEFT and a != RIGHT and a != INSIDE:
            raise Error(
                t"read {r}: anchor {a} is not {BOTH} (both), {LEFT} (left), {RIGHT} (right) or {INSIDE} (inside)"
            )
    for r in range(len(strands)):
        if strands[r] != 0 and strands[r] != 1 and strands[r] != STRAND_UNKNOWN:
            raise Error(t"read {r}: strand {strands[r]} is not 0 (forward), 1 (reverse) or {STRAND_UNKNOWN} (unknown)")


struct ConsensusOptions(Copyable, Movable):
    """`poa`'s options and the polishing rounds: `polish_rounds` scored by edit distance, then `likely_rounds` by
    likelihood (`plegma poa -P`), the defaults `plegma poa`'s; and for `clustered_consensus`, `noise_run` and
    `two_lengths_db`."""

    var poa: PoaOptions
    var polish_rounds: Int
    var likely_rounds: Int
    var noise_run: Int
    var two_lengths_db: Float64

    def __init__(out self):
        self.poa = PoaOptions()
        self.polish_rounds = 50
        self.likely_rounds = 20
        self.noise_run = 3
        self.two_lengths_db = 15.0

    def check(self) raises:
        """Raises on options the consensus calls cannot run with (`PoaOptions.check` too), naming the value."""
        self.poa.check()
        if self.polish_rounds < 0 or self.likely_rounds < 0:
            raise Error(t"polishing rounds {self.polish_rounds},{self.likely_rounds}: each must be 0 or more")
        if self.noise_run < 0:
            raise Error(t"noise_run {self.noise_run}: must be 0 or more")
        if not isfinite(self.two_lengths_db):
            raise Error(t"two_lengths_db {self.two_lengths_db}: must be a number")


struct ConsensusScratch(Movable):
    """Reusable scratch buffers for `consensus`, `polished`, `clustered_consensus`, and `phased_consensus` across
    calls."""

    var poa: PoaScratch
    var aligner: Aligner
    var worker_aligners: List[Aligner]
    var polish: PolishScratch

    def __init__(out self):
        self.poa = PoaScratch()
        self.aligner = Aligner(warm=False)
        self.worker_aligners = List[Aligner]()
        self.polish = PolishScratch()

    def trim_buffers(mut self, max_bytes: Int = 12 * 1024 * 1024):
        """Cheaply releases only oversized POA and polishing buffers (zero cost on normal loci)."""
        self.poa.trim_buffers(max_bytes)
        self.polish.trim_buffers(max_bytes)

    def trim(mut self, max_bytes: Int = 16 * 1024 * 1024):
        """Releases oversized buffers after extreme outlier loci so workers do not pin hundreds of MB."""
        self.poa.trim(max_bytes)
        self.polish.trim(max_bytes)
        self.aligner = Aligner(warm=False)
        self.worker_aligners = List[Aligner]()


def _is_outlier(seqs: List[List[UInt8]]) -> Bool:
    """Whether a locus is an extreme outlier worth resetting `karan::Aligner` slabs afterward."""
    var total_bases = 0
    var max_read = 0
    for s in seqs:
        var n = len(s)
        total_bases += n
        if n > max_read:
            max_read = n
    return total_bases > 600000 or max_read > 16000


def consensus(
    var seqs: List[List[UInt8]],
    anchors: List[Int] = List[Int](),
    strands: List[Int] = List[Int](),
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> List[List[UInt8]]:
    """The consensus of `seqs` (A, C, G, T in upper case; any other letter matches none), each anchored as `anchors`
    says (`BOTH`, `LEFT`, `RIGHT`, or `INSIDE`; empty: all `BOTH`) and on `strands`' strand."""
    var scratch = ConsensusScratch()
    return consensus(scratch, seqs^, anchors, strands, options, homopolymers)


def consensus(
    mut scratch: ConsensusScratch,
    var seqs: List[List[UInt8]],
    anchors: List[Int] = List[Int](),
    strands: List[Int] = List[Int](),
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> List[List[UInt8]]:
    """As `consensus`, reusing `scratch` across calls."""
    return _consensus_inner(scratch, seqs^, anchors, strands, options, homopolymers, True)


def _consensus_inner(
    mut scratch: ConsensusScratch,
    var seqs: List[List[UInt8]],
    anchors: List[Int],
    strands: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    trim_after: Bool,
) raises -> List[List[UInt8]]:
    """Internal `consensus` allowing outer callers (`clustered_consensus`, `phased_consensus`) to defer trimming
    until the end of the whole locus."""
    options.check()
    _check(len(seqs), anchors, strands)
    if len(seqs) == 0:
        return [List[UInt8]()]
    if len(anchors) == 0:
        var all_spanning = List[Int](length=len(seqs), fill=BOTH)
        return _consensus_inner(scratch, seqs^, all_spanning, strands, options, homopolymers, trim_after)
    if INSIDE in anchors:
        var kept = List[List[UInt8]](capacity=len(seqs))
        var kept_anchors = List[Int](capacity=len(anchors))
        var kept_strands = List[Int](capacity=len(strands))
        for r in range(len(seqs)):
            if anchors[r] != INSIDE:
                var item = List[UInt8]()
                swap(item, seqs[r])
                kept.append(item^)
                kept_anchors.append(anchors[r])
                if len(strands) > 0:
                    kept_strands.append(strands[r])
        return _consensus_inner(scratch, kept^, kept_anchors, kept_strands, options, homopolymers, trim_after)
    var names = List[String]()
    var outlier = trim_after and _is_outlier(seqs)
    var made = _poa_with_scratch(names, seqs, anchors, options.poa, Graph(), scratch.poa, scratch.aligner)
    var out = polished(scratch, made, seqs, anchors, strands, options, homopolymers)
    if trim_after:
        if outlier:
            scratch.trim()
        else:
            scratch.trim_buffers()
    return out^


def polished(
    made: Poa,
    seqs: List[List[UInt8]],
    anchors: List[Int],
    strands: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
) raises -> List[List[UInt8]]:
    """The consensus of what `poa` made of `seqs`, polished when `options` has rounds or `homopolymers` is loaded."""
    var scratch = ConsensusScratch()
    return polished(scratch, made, seqs, anchors, strands, options, homopolymers)


def polished(
    mut scratch: ConsensusScratch,
    made: Poa,
    seqs: List[List[UInt8]],
    anchors: List[Int],
    strands: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
) raises -> List[List[UInt8]]:
    """As `polished`, reusing `scratch` across calls."""
    options.check()
    _check(len(seqs), anchors, strands)
    var strand_of = strands.copy()
    for r in made.reversed:
        if r < len(strand_of) and strand_of[r] != STRAND_UNKNOWN:
            strand_of[r] = 1 - strand_of[r]
    var polishing = options.polish_rounds > 0 or options.likely_rounds > 0 or homopolymers.loaded()
    polishing = polishing and options.poa.mode == GLOBAL
    if len(made.consensus) > 0:
        if len(made.consensus) > 1 or not polishing:
            return made.consensus.copy()
        var members = List[Int]()
        var f = 0
        for r in range(len(seqs)):
            if f < len(made.foreign) and made.foreign[f] == r:
                f += 1
                continue
            members.append(r)
        var out = polish_with_scratch(
            scratch.aligner,
            scratch.polish,
            made.consensus[0],
            seqs,
            members,
            options.polish_rounds,
            likely_rounds=options.likely_rounds,
            anchors=made.anchors if len(made.anchors) == len(seqs) else anchors,
            homopolymers=homopolymers,
            strands=strand_of,
            threads=options.poa.threads,
        )
        return [out^]
    var letters = List[UInt8]()
    for node in made.graph.heaviest_path(scratch.poa.order_of(made.graph), made.shown):
        letters.append(made.graph.bases[node])
    if not polishing or len(seqs) == 0:
        return [letters^]
    var members = List[Int](capacity=len(seqs))
    for r in range(len(seqs)):
        members.append(r)
    var out = polish_with_scratch(
        scratch.aligner,
        scratch.polish,
        letters,
        seqs,
        members,
        options.polish_rounds,
        likely_rounds=options.likely_rounds,
        homopolymers=homopolymers,
        strands=strand_of,
        threads=options.poa.threads,
    )
    return [out^]


struct _DeferredHp(Copyable, Movable):
    var voters: List[Int]
    var anchors: List[Int]
    var strands: List[Int]
    var ready: Bool

    def __init__(out self):
        self.voters = List[Int]()
        self.anchors = List[Int]()
        self.strands = List[Int]()
        self.ready = False


def _consensus_defer_hp(
    mut scratch: ConsensusScratch,
    var seqs: List[List[UInt8]],
    anchors: List[Int],
    strands: List[Int],
    options: ConsensusOptions,
    mut joined: Bool,
    mut deferred: _DeferredHp,
) raises -> List[UInt8]:
    """Runs consensus+edit+likelihood without homopolymer `_runs`, capturing exact post-outlier `voters`,
    `anchors`, and `strands` so callers can apply `_runs` once after clustering converges."""
    deferred = _DeferredHp()
    options.check()
    _check(len(seqs), anchors, strands)
    if len(seqs) == 0:
        joined = True
        return List[UInt8]()
    var names = List[String]()
    var made = _poa_with_scratch(names, seqs, anchors, options.poa, Graph(), scratch.poa, scratch.aligner)
    var strand_of = strands.copy()
    for r in made.reversed:
        if r < len(strand_of) and strand_of[r] != STRAND_UNKNOWN:
            strand_of[r] = 1 - strand_of[r]
    var polishing = options.poa.mode == GLOBAL
    if len(made.consensus) > 0:
        if len(made.consensus) > 1 or not polishing:
            joined = len(made.consensus) == 1
            var best = 1 if len(made.consensus) > 1 and len(made.consensus[1]) > len(made.consensus[0]) else 0
            return made.consensus[best].copy()
        var members = List[Int]()
        var f = 0
        for r in range(len(seqs)):
            if f < len(made.foreign) and made.foreign[f] == r:
                f += 1
                continue
            members.append(r)
        var used_anchors = made.anchors.copy() if len(made.anchors) == len(seqs) else anchors.copy()
        var voters = List[Int]()
        var out = _polish_inner(
            scratch.aligner,
            scratch.polish,
            made.consensus[0],
            seqs,
            members,
            options.polish_rounds,
            2,
            0.5,
            options.likely_rounds,
            used_anchors,
            HomopolymerModel(),
            strand_of,
            options.poa.threads,
            False,
            voters,
        )
        joined = True
        deferred.voters = voters^
        deferred.anchors = used_anchors^
        deferred.strands = strand_of^
        deferred.ready = len(deferred.voters) > 0
        return out^
    var letters = List[UInt8]()
    for node in made.graph.heaviest_path(scratch.poa.order_of(made.graph), made.shown):
        letters.append(made.graph.bases[node])
    joined = True
    if not polishing:
        return letters^
    var members = List[Int](capacity=len(seqs))
    for r in range(len(seqs)):
        members.append(r)
    var voters = List[Int]()
    var out = _polish_inner(
        scratch.aligner,
        scratch.polish,
        letters,
        seqs,
        members,
        options.polish_rounds,
        2,
        0.5,
        options.likely_rounds,
        List[Int](),
        HomopolymerModel(),
        strand_of,
        options.poa.threads,
        False,
        voters,
    )
    deferred.voters = voters^
    deferred.strands = strand_of^
    deferred.ready = len(deferred.voters) > 0
    return out^


def _run_locus(
    mut scratch: ConsensusScratch,
    seqs_batch: List[List[List[UInt8]]],
    anchors_batch: List[List[Int]],
    strands_batch: List[List[Int]],
    idx: Int,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
) raises -> List[List[UInt8]]:
    """Runs `consensus` on locus `idx` without copying batch anchor/strand vectors."""
    var empty = List[Int]()
    if len(anchors_batch) > 0:
        if len(strands_batch) > 0:
            return consensus(
                scratch, seqs_batch[idx].copy(), anchors_batch[idx], strands_batch[idx], options, homopolymers
            )
        return consensus(scratch, seqs_batch[idx].copy(), anchors_batch[idx], empty, options, homopolymers)
    if len(strands_batch) > 0:
        return consensus(scratch, seqs_batch[idx].copy(), empty, strands_batch[idx], options, homopolymers)
    return consensus(scratch, seqs_batch[idx].copy(), empty, empty, options, homopolymers)


def consensus_batch(
    seqs_batch: List[List[List[UInt8]]],
    anchors_batch: List[List[Int]] = List[List[Int]](),
    strands_batch: List[List[Int]] = List[List[Int]](),
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> List[List[List[UInt8]]]:
    """Runs `consensus` across multiple independent loci in parallel over `options.poa.threads`, scheduling longest
    loci first and reusing one `ConsensusScratch` per worker thread. Results are bit-exact with calling `consensus`
    individually."""
    options.check()
    var n = len(seqs_batch)
    if len(anchors_batch) != 0 and len(anchors_batch) != n:
        raise Error(t"{len(anchors_batch)} anchor lists for {n} loci")
    if len(strands_batch) != 0 and len(strands_batch) != n:
        raise Error(t"{len(strands_batch)} strand lists for {n} loci")
    var out = List[List[List[UInt8]]](length=n, fill=List[List[UInt8]]())
    if n == 0:
        return out^
    var workers = thread_count(options.poa.threads, n)
    if workers > 1 and n >= 2:
        var order = List[UInt64](capacity=n)
        for i in range(n):
            var bases = 0
            for s in seqs_batch[i]:
                bases += len(s)
            order.append((UInt64(bases) << 32) | UInt64(i))
        sort(order)
        order.reverse()
        var sub_options = options.copy()
        sub_options.poa.threads = max(1, options.poa.threads // workers)
        var failed = List[Bool](length=n, fill=False)
        var out_p = out.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def batch_worker(
            slot: Int,
        ) {
            mut taken,
            imm order,
            imm seqs_batch,
            imm anchors_batch,
            imm strands_batch,
            imm sub_options,
            imm homopolymers,
            imm out_p,
            imm failed_p,
        }:
            var local_scratch = ConsensusScratch()
            while True:
                var pos = Int(taken.fetch_add(1))
                if pos >= len(order):
                    return
                var idx = Int(order[pos] & 0xFFFFFFFF)
                try:
                    out_p[unsafe_offset=idx] = _run_locus(
                        local_scratch, seqs_batch, anchors_batch, strands_batch, idx, sub_options, homopolymers
                    )
                except:
                    failed_p[unsafe_offset=idx] = True

        spread(batch_worker, workers, workers)
        var any_failed = False
        for idx in range(n):
            if failed[idx]:
                any_failed = True
                break
        if any_failed:
            var scratch = ConsensusScratch()
            for idx in range(n):
                if failed[idx]:
                    out[idx] = _run_locus(scratch, seqs_batch, anchors_batch, strands_batch, idx, options, homopolymers)
        return out^

    var scratch = ConsensusScratch()
    for idx in range(n):
        out[idx] = _run_locus(scratch, seqs_batch, anchors_batch, strands_batch, idx, options, homopolymers)
    return out^
