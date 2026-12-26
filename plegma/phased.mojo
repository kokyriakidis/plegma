"""The two haplotypes' consensus sequences of reads already phased (`phased_consensus`): each made from its labelled
reads, then again with the unlabelled reads on the haplotype whose letters they carry where the two differ
(`_sides`, at the places `_differences` finds), and each homopolymer run they differ by decided on both haplotypes'
reads together (`runs`)."""

from std.atomic import Atomic

from karan import Aligner, Alignment, Costs, Mode, Ties
from karan.common import spread, thread_count

from .alphabet import encode_base
from .cigar import ALIGN_MATCH, INSERTION, MATCH, haplotype_at, query_at
from .consensus import ConsensusOptions, ConsensusScratch, _check, _is_outlier
from .parallel import longest_first_locus_order
from .homopolymer import STRAND_UNKNOWN, HomopolymerModel, reads_say_one
from .kernel import BOTH, INSIDE
from .dedup import SeqDedup, seq_hash
from .placement import _affine_crossover_strict, Clustered, _consensus_of, _oriented, _placed, alignment_costs
from .runs import _align_group_reads, _flanks, _read_lengths_from, _run_pairs, _set_runs
from .trace import PHASED, Trace


comptime TO_BOTH = 2
"""`_sides`: a read for both haplotypes, covering no place where the two differ."""
comptime MIN_CARRIERS = 1
comptime MIN_CARRIER_SHARE = 0.25
comptime PHASED_CARRIERS = 3
comptime PHASED_AGREEMENT = 0.75
comptime SITE_FLANK = 8


@fieldwise_init
struct _Site(Copyable, Movable):
    """A place where two haplotypes differ, on the longer's letters `start ..< end` (`SITE_FLANK` either side
    included) and the shorter's `short_start ..< short_end`: the longer spells it `longer`, the shorter `shorter`."""

    var start: Int
    var end: Int
    var short_start: Int
    var short_end: Int
    var longer: List[UInt8]
    var shorter: List[UInt8]


def _differences(mut aligner: Aligner, longer: List[UInt8], shorter: List[UInt8], costs: Costs) raises -> List[_Site]:
    """Where `shorter`, placed inside `longer` (`Mode.INFIX`), spells it otherwise, each place widened by
    `SITE_FLANK` and those that then touch joined."""
    var out = List[_Site]()
    if len(longer) == 0 or len(shorter) == 0 or longer == shorter:
        return out^
    var placed = aligner.align(Span(longer), Span(shorter), costs, Mode.INFIX, ties=Ties.LEFT)
    var at = query_at(placed)
    var spans = List[Tuple[Int, Int]]()
    var r = placed.reference_start
    var run_n = 0
    for ch in placed.cigar.as_bytes():
        if ch >= 48 and ch <= 57:
            run_n = run_n * 10 + Int(ch - 48)
            continue
        var length = run_n if run_n > 0 else 1
        run_n = 0
        if ch == MATCH or ch == ALIGN_MATCH:
            r += length
            continue
        var consumed = 0 if ch == INSERTION else length
        var start = max(placed.reference_start, r - SITE_FLANK)
        var end = min(placed.reference_end, r + consumed + SITE_FLANK)
        if len(spans) > 0 and start <= spans[len(spans) - 1][1]:
            spans[len(spans) - 1] = (spans[len(spans) - 1][0], max(end, spans[len(spans) - 1][1]))
        else:
            spans.append((start, end))
        r += consumed
    for ref span in spans:
        var long_letters = List[UInt8](capacity=span[1] - span[0])
        for i in range(span[0], span[1]):
            long_letters.append(longer[i])
        var short_start = at[span[0] - placed.reference_start]
        var short_end = at[span[1] - placed.reference_start]
        var short_letters = List[UInt8](capacity=short_end - short_start)
        for i in range(short_start, short_end):
            short_letters.append(shorter[i])
        out.append(_Site(span[0], span[1], short_start, short_end, long_letters^, short_letters^))
    return out^


def _spelling(seq: List[UInt8], start: Int, end: Int, at: List[Int], lo: Int, hi: Int, site: _Site) -> Int:
    """Which spelling of `site` a read carries: 0 the longer's, 1 the shorter's, -1 neither."""
    if lo <= start or hi >= end:
        return -1
    var q0 = at[lo - start]
    var q1 = at[hi - start]
    var span_len = q1 - q0
    if span_len == len(site.longer):
        var eq = True
        for k in range(span_len):
            if seq[q0 + k] != site.longer[k]:
                eq = False
                break
        if eq:
            return 0
    if span_len == len(site.shorter):
        var eq = True
        for k in range(span_len):
            if seq[q0 + k] != site.shorter[k]:
                eq = False
                break
        if eq:
            return 1
    return -1


def _first(a: List[UInt8], b: List[UInt8]) -> Bool:
    for i in range(min(len(a), len(b))):
        if a[i] != b[i]:
            return a[i] < b[i]
    return len(a) <= len(b)


def _spell_one_builder(
    mut aligner: Aligner,
    made: List[List[UInt8]],
    seq: List[UInt8],
    h: Int,
    long_index: Int,
    short_index: Int,
    sites: List[_Site],
    costs: Costs,
    affine: Costs = Costs.edit(),
    strict_limit: Int = 0,
) raises -> List[Int]:
    """Aligns one builder read to its target haplotype and scores its spelling at every differing site."""
    var on_shorter = h == short_index
    ref haplotype = made[short_index if on_shorter else long_index]
    var start: Int
    var end: Int
    var at: List[Int]
    if len(seq) > len(haplotype):
        var inside: Alignment
        if strict_limit > 0:
            var fast = aligner.align(
                Span(seq), Span(haplotype), affine, Mode.INFIX, ties=Ties.LEFT, max_cost=strict_limit - 1
            )
            if fast:
                inside = fast.take()
            else:
                inside = aligner.align(Span(seq), Span(haplotype), costs, Mode.INFIX, ties=Ties.LEFT)
        else:
            inside = aligner.align(Span(seq), Span(haplotype), costs, Mode.INFIX, ties=Ties.LEFT)
        at = haplotype_at(inside)
        start = 0
        end = len(haplotype)
    else:
        var placed: Alignment
        if strict_limit > 0:
            var fast = aligner.align(
                Span(haplotype), Span(seq), affine, Mode.INFIX, ties=Ties.LEFT, max_cost=strict_limit - 1
            )
            if fast:
                placed = fast.take()
            else:
                placed = aligner.align(Span(haplotype), Span(seq), costs, Mode.INFIX, ties=Ties.LEFT)
        else:
            placed = aligner.align(Span(haplotype), Span(seq), costs, Mode.INFIX, ties=Ties.LEFT)
        at = query_at(placed)
        start = placed.reference_start
        end = placed.reference_end
    var row = List[Int](length=len(sites), fill=-1)
    for k in range(len(sites)):
        ref site = sites[k]
        if on_shorter:
            row[k] = _spelling(seq, start, end, at, site.short_start, site.short_end, site)
        else:
            row[k] = _spelling(seq, start, end, at, site.start, site.end, site)
    return row^


def _spell_all_builders(
    mut aligner: Aligner,
    mut worker_aligners: List[Aligner],
    made: List[List[UInt8]],
    seqs: List[List[UInt8]],
    builders: List[Int],
    long_index: Int,
    short_index: Int,
    sites: List[_Site],
    costs: Costs,
    labels: List[Int],
    threads: Int,
) raises -> List[List[Int]]:
    """Spells each unique `(seq, on_shorter)` builder read across `sites` in parallel over `threads`."""
    var n_builders = len(builders)
    var spelt = List[List[Int]](length=n_builders, fill=List[Int]())
    if n_builders == 0:
        return spelt^
    var affine, strict_limit = _affine_crossover_strict(costs)
    var dedup = SeqDedup()
    var uniq_b = List[Int](capacity=n_builders)
    var dup_of = List[Int](capacity=n_builders)
    for b in range(n_builders):
        var r = builders[b]
        var h = labels[r] if len(labels) > 0 else -1
        var salt = 1 if h == short_index else 0
        var prev = len(dedup.rep_id)
        var slot = dedup.get_or_add_slot(seq_hash(Span(seqs[r]), salt), r, seqs, salt)
        if slot == prev:
            uniq_b.append(b)
        dup_of.append(slot)
    var n_uniq = len(uniq_b)
    var workers = thread_count(threads, n_uniq)
    if workers > 1 and n_uniq >= 2:
        while len(worker_aligners) < workers:
            worker_aligners.append(Aligner(warm=False))
        var pool_p = worker_aligners.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var order = List[UInt64](capacity=n_uniq)
        for u in range(n_uniq):
            var b = uniq_b[u]
            order.append((UInt64(len(seqs[builders[b]])) << 32) | UInt64(b))
        sort(order)
        order.reverse()
        var failed = List[Bool](length=n_builders, fill=False)
        var spelt_p = spelt.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def spell_worker(
            slot: Int,
        ) {
            mut taken,
            imm order,
            imm builders,
            imm labels,
            imm made,
            imm seqs,
            imm long_index,
            imm short_index,
            imm sites,
            imm costs,
            imm affine,
            imm strict_limit,
            imm pool_p,
            imm spelt_p,
            imm failed_p,
        }:
            ref local_aligner = pool_p[unsafe_offset=slot]
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= len(order):
                    return
                var b = Int(order[idx] & 0xFFFFFFFF)
                var r = builders[b]
                var h = labels[r] if len(labels) > 0 else -1
                try:
                    spelt_p[unsafe_offset=b] = _spell_one_builder(
                        local_aligner, made, seqs[r], h, long_index, short_index, sites, costs, affine, strict_limit
                    )
                except:
                    failed_p[unsafe_offset=b] = True

        spread(spell_worker, workers, workers)
        for u in range(n_uniq):
            var b = uniq_b[u]
            if failed[b]:
                var r = builders[b]
                var h = labels[r] if len(labels) > 0 else -1
                spelt[b] = _spell_one_builder(
                    aligner, made, seqs[r], h, long_index, short_index, sites, costs, affine, strict_limit
                )
    else:
        for u in range(n_uniq):
            var b = uniq_b[u]
            var r = builders[b]
            var h = labels[r] if len(labels) > 0 else -1
            spelt[b] = _spell_one_builder(
                aligner, made, seqs[r], h, long_index, short_index, sites, costs, affine, strict_limit
            )
    for b in range(n_builders):
        var src_b = uniq_b[dup_of[b]]
        if src_b != b:
            spelt[b] = spelt[src_b].copy()
    return spelt^


def _vote_by_sites(
    spelt: List[List[Int]],
    builders: List[Int],
    reads: List[Int],
    row_of: List[Int],
    long_index: Int,
    short_index: Int,
    n_sites: Int,
    labels: List[Int],
) -> List[Int]:
    """Selects haplotype-telling sites from `spelt` and votes each read in `reads`."""
    var out = List[Int](length=len(reads), fill=TO_BOTH)
    var counted = List[Bool](length=n_sites, fill=False)
    for k in range(n_sites):
        var carriers = [0, 0]
        var own = List[Int](length=4, fill=0)
        for b in range(len(spelt)):
            var c = spelt[b][k]
            if c < 0:
                continue
            carriers[c] += 1
            var h = labels[builders[b]] if len(labels) > 0 else -1
            if h == 0 or h == 1:
                own[2 * h + c] += 1
        var fewer = min(carriers[0], carriers[1])
        counted[k] = fewer >= MIN_CARRIERS and Float64(fewer) >= MIN_CARRIER_SHARE * Float64(carriers[0] + carriers[1])
        if not counted[k]:
            var mine = own[2 * long_index]
            var theirs = own[2 * short_index + 1]
            var mine_all = own[2 * long_index] + own[2 * long_index + 1]
            var theirs_all = own[2 * short_index] + own[2 * short_index + 1]
            counted[k] = (
                mine >= PHASED_CARRIERS
                and theirs >= PHASED_CARRIERS
                and Float64(mine) >= PHASED_AGREEMENT * Float64(mine_all)
                and Float64(theirs) >= PHASED_AGREEMENT * Float64(theirs_all)
            )
    for i in range(len(reads)):
        var votes = [0, 0]
        ref row = spelt[row_of[reads[i]]]
        for k in range(n_sites):
            if counted[k] and row[k] >= 0:
                votes[long_index if row[k] == 0 else 1 - long_index] += 1
        if votes[0] > votes[1]:
            out[i] = 0
        elif votes[1] > votes[0]:
            out[i] = 1
        elif votes[0] > 0:
            out[i] = -1
    return out^


def _sides(
    mut aligner: Aligner,
    made: List[List[UInt8]],
    seqs: List[List[UInt8]],
    builders: List[Int],
    reads: List[Int],
    costs: Costs,
    labels: List[Int] = List[Int](),
    threads: Int = 1,
) raises -> List[Int]:
    var pool = List[Aligner]()
    return _sides(aligner, pool, made, seqs, builders, reads, costs, labels, threads)


def _sides(
    mut aligner: Aligner,
    mut worker_aligners: List[Aligner],
    made: List[List[UInt8]],
    seqs: List[List[UInt8]],
    builders: List[Int],
    reads: List[Int],
    costs: Costs,
    labels: List[Int] = List[Int](),
    threads: Int = 1,
) raises -> List[Int]:
    """For each of `reads`, the haplotype of `made` whose letters it carries where the two differ."""
    var long_index = (
        0 if len(made[0]) > len(made[1]) or (len(made[0]) == len(made[1]) and _first(made[0], made[1])) else 1
    )
    var short_index = 1 - long_index
    ref longer = made[long_index]
    var sites = _differences(aligner, longer, made[short_index], costs)
    if len(sites) == 0:
        return List[Int](length=len(reads), fill=TO_BOTH)
    var spelt = _spell_all_builders(
        aligner, worker_aligners, made, seqs, builders, long_index, short_index, sites, costs, labels, threads
    )
    var row_of = List[Int](length=len(seqs), fill=-1)
    for b in range(len(builders)):
        row_of[builders[b]] = b
    return _vote_by_sites(spelt, builders, reads, row_of, long_index, short_index, len(sites), labels)


def _any_builds(anchor_of: List[Int]) -> Bool:
    for a in anchor_of:
        if a != INSIDE:
            return True
    return False


def _build_pair(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    build_mask: List[Bool],
    build_anchor: List[Int],
    strand_of: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    mut made: List[List[UInt8]],
    mut joined: List[Bool],
) raises:
    """Builds whichever of the two haplotypes `build_mask` requests, concurrently when both run and `threads > 1`,
    splitting threads proportionally to each haplotype's read bases."""
    if options.poa.threads > 1 and build_mask[0] and build_mask[1]:
        var total_t = options.poa.threads
        var bases0 = 0
        for r in groups[0]:
            bases0 += len(seqs[r])
        var bases1 = 0
        for r in groups[1]:
            bases1 += len(seqs[r])
        var total_b = max(1, bases0 + bases1)
        var t0 = max(1, min(total_t - 1, (total_t * bases0 + total_b // 2) // total_b))
        var t1 = total_t - t0
        var sub0 = options.copy()
        sub0.poa.threads = t0
        var sub1 = options.copy()
        sub1.poa.threads = t1
        var built = List[List[UInt8]](length=2, fill=List[UInt8]())
        var built_joined = List[Bool](length=2, fill=True)
        var failed = List[Bool](length=2, fill=False)
        var built_p = built.unsafe_ptr()
        var joined_p = built_joined.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()

        def build_hap(
            k: Int,
        ) {
            imm seqs,
            imm groups,
            imm build_anchor,
            imm strand_of,
            imm sub0,
            imm sub1,
            imm homopolymers,
            imm built_p,
            imm joined_p,
            imm failed_p,
        }:
            var local_scratch = ConsensusScratch()
            var whole = True
            try:
                built_p[unsafe_offset=k] = _consensus_of(
                    local_scratch,
                    seqs,
                    groups[k],
                    build_anchor,
                    strand_of,
                    sub0 if k == 0 else sub1,
                    homopolymers,
                    whole,
                )
                joined_p[unsafe_offset=k] = whole
            except:
                failed_p[unsafe_offset=k] = True

        spread(build_hap, 2, 2)
        for k in range(2):
            if failed[k]:
                made[k] = _consensus_of(
                    scratch, seqs, groups[k], build_anchor, strand_of, options, homopolymers, joined[k]
                )
            else:
                made[k] = built[k].copy()
                joined[k] = built_joined[k]
        return

    for k in range(2):
        if build_mask[k]:
            made[k] = _consensus_of(scratch, seqs, groups[k], build_anchor, strand_of, options, homopolymers, joined[k])


def _score_run_lengths(
    model: HomopolymerModel,
    base: Int,
    flanks0: Tuple[Int, Int],
    flanks1: Tuple[Int, Int],
    lengths0: List[Int],
    lengths1: List[Int],
    strands: List[Int],
    reads0: List[Int],
    reads1: List[Int],
    low: Int,
    high: Int,
    mut shared_score: Float64,
    mut score0: Float64,
    mut score1: Float64,
) -> Tuple[Int, Int, Int]:
    """Finds best shared and per-haplotype run lengths in one pass over `low ..= high`, preserving exact summation
    order for `shared_score`, `score0`, and `score1`."""
    var shared = -1
    var own0 = -1
    var own1 = -1
    shared_score = -Float64.max
    score0 = -Float64.max
    score1 = -Float64.max
    for n in range(low, high + 1):
        if not model.covers(base, n):
            continue
        var t0 = 0.0
        var any0 = False
        for k in range(len(reads0)):
            if lengths0[k] >= 0:
                any0 = True
                t0 += model.log_probability(base, flanks0[0], flanks0[1], n, lengths0[k], strands[reads0[k]])
        var total_shared = t0
        var t1 = 0.0
        var any1 = False
        for k in range(len(reads1)):
            if lengths1[k] >= 0:
                any1 = True
                var lp = model.log_probability(base, flanks1[0], flanks1[1], n, lengths1[k], strands[reads1[k]])
                total_shared += lp
                t1 += lp
        if (any0 or any1) and total_shared >= shared_score:
            shared_score = total_shared
            shared = n
        if any0 and t0 >= score0:
            score0 = t0
            own0 = n
        if any1 and t1 >= score1:
            score1 = t1
            own1 = n
    return (shared, own0, own1)


def _run_end(seq: List[UInt8], start: Int) -> Int:
    """End index (exclusive) of the homopolymer run starting at `start`."""
    var end = start
    while end < len(seq) and seq[end] == seq[start]:
        end += 1
    return end


def _decide_phased_run(
    homopolymers: HomopolymerModel,
    base: Int,
    len0: Int,
    len1: Int,
    flanks0: Tuple[Int, Int],
    flanks1: Tuple[Int, Int],
    lengths0: List[Int],
    lengths1: List[Int],
    strand_of: List[Int],
    reads0: List[Int],
    reads1: List[Int],
    two_lengths_db: Float64,
) -> Tuple[Int, Int]:
    """Decides the two haplotypes' lengths for one differing homopolymer run under `homopolymers`."""
    var low = max(2, min(len0, len1) - 4)
    var high = max(len0, len1) + 4
    var shared_score = 0.0
    var score0 = 0.0
    var score1 = 0.0
    var bests = _score_run_lengths(
        homopolymers,
        base,
        flanks0,
        flanks1,
        lengths0,
        lengths1,
        strand_of,
        reads0,
        reads1,
        low,
        high,
        shared_score,
        score0,
        score1,
    )
    var shared = bests[0]
    var own0 = bests[1]
    var own1 = bests[2]
    if shared < 0 or own0 < 0 or own1 < 0:
        return (len0, len1)
    var out0 = own0 if score0 + score1 - shared_score > two_lengths_db else shared
    var out1 = own1 if score0 + score1 - shared_score > two_lengths_db else shared
    if reads_say_one(lengths0):
        out0 = 1
    if reads_say_one(lengths1):
        out1 = 1
    return (out0, out1)


def _reconcile_phased_runs(
    mut aligner: Aligner,
    mut worker_aligners: List[Aligner],
    mut made: List[List[UInt8]],
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    anchor_of: List[Int],
    strand_of: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    threads: Int,
) raises:
    """Reconciles homopolymer run lengths between the two haplotypes under `homopolymers`."""
    var runs0 = List[Int]()
    var runs1 = List[Int]()
    if not (homopolymers.loaded() and made[0] != made[1]):
        return
    _ = _run_pairs(aligner, made[0], made[1], max(options.noise_run, 2), runs0, runs1)
    if len(runs0) == 0:
        return
    var aligned0 = _align_group_reads(aligner, worker_aligners, made[0], seqs, groups[0], anchor_of, threads)
    var aligned1 = _align_group_reads(aligner, worker_aligners, made[1], seqs, groups[1], anchor_of, threads)
    var first = List[Int]()
    var second = List[Int]()
    var lengths0 = List[Int]()
    var lengths1 = List[Int]()
    for k in range(len(runs0)):
        var s = runs0[k]
        var e = _run_end(made[0], s)
        var s1 = runs1[k]
        var e1 = _run_end(made[1], s1)
        var base = Int(encode_base(made[0][s]))
        if not homopolymers.covers(base, e - s) or not homopolymers.covers(base, e1 - s1):
            first.append(e - s)
            second.append(e1 - s1)
            continue
        _read_lengths_from(aligned0, made[0], s, e, seqs, groups[0], lengths0)
        _read_lengths_from(aligned1, made[1], s1, e1, seqs, groups[1], lengths1)
        var chosen = _decide_phased_run(
            homopolymers,
            base,
            e - s,
            e1 - s1,
            _flanks(made[0], s, e),
            _flanks(made[1], s1, e1),
            lengths0,
            lengths1,
            strand_of,
            groups[0],
            groups[1],
            options.two_lengths_db,
        )
        first.append(chosen[0])
        second.append(chosen[1])
    var a = made[0].copy()
    var b = made[1].copy()
    made[0] = _set_runs(a, runs0, first)
    made[1] = _set_runs(b, runs1, second)


def phased_consensus(
    var seqs: List[List[UInt8]],
    haplotypes: List[Int],
    anchors: List[Int] = List[Int](),
    strands: List[Int] = List[Int](),
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> Clustered:
    """The two haplotypes' consensus sequences of reads already phased (`haplotypes`: 0 or 1 per read, -1 for a read
    of neither), each made as `consensus` makes one from its reads, and every read's alignment to its haplotype's."""
    var scratch = ConsensusScratch()
    return phased_consensus(scratch, seqs^, haplotypes, anchors, strands, options, homopolymers)


def _partition_phased_reads(
    haplotypes: List[Int],
    build_anchor: List[Int],
    mut groups: List[List[Int]],
    mut cluster_of: List[Int],
    mut unlabelled: List[Int],
) raises:
    """Validates `haplotypes` (0, 1, or -1) and splits building reads into labelled `groups` and `unlabelled`."""
    for r in range(len(haplotypes)):
        var h = haplotypes[r]
        if h != 0 and h != 1 and h != -1:
            raise Error(t"read {r}: haplotype {h} is not 0, 1 or -1")
        if h >= 0:
            cluster_of[r] = h
            if build_anchor[r] != INSIDE:
                groups[h].append(r)
        elif build_anchor[r] != INSIDE:
            unlabelled.append(r)


def _incorporate_unlabelled(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    haplotypes: List[Int],
    unlabelled: List[Int],
    unseen: Int,
    build_anchor: List[Int],
    strand_of: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    threads: Int,
    mut groups: List[List[Int]],
    mut made: List[List[UInt8]],
    mut joined: List[Bool],
) raises:
    """Assigns `unlabelled` reads to the haplotype whose distinguishing letters they carry and rebuilds affected
    haplotypes."""
    var costs = alignment_costs(options.poa.scoring)
    var builders = groups[0].copy()
    builders.extend(groups[1].copy())
    builders.extend(unlabelled.copy())
    var sides = _sides(
        scratch.aligner, scratch.worker_aligners, made, seqs, builders, unlabelled, costs, haplotypes, threads
    )
    var trace = Trace()
    if trace.on(PHASED):
        var count = [0, 0, 0, 0]
        for side in sides:
            count[min(max(side, 0), TO_BOTH) if side >= 0 else 3] += 1
        trace.line(
            PHASED,
            (
                t"{len(groups[0])} and {len(groups[1])} labelled reads build; of {len(unlabelled)} unlabelled:"
                t" {count[0]} to haplotype 0, {count[1]} to 1, {count[2]} to both, {count[3]} to neither"
            ),
        )
    var grew: List[Bool] = [False, False]
    for i in range(len(unlabelled)):
        for k in range(2):
            if sides[i] == k or sides[i] == TO_BOTH:
                groups[k].append(unlabelled[i])
                grew[k] = True
    if unseen >= 0 and not grew[unseen]:  # none of them its own: the labelled one's, as with no unlabelled read
        made[unseen] = made[1 - unseen].copy()
        joined[unseen] = joined[1 - unseen]
    _build_pair(scratch, seqs, groups, grew, build_anchor, strand_of, options, homopolymers, made, joined)


def phased_consensus(
    mut scratch: ConsensusScratch,
    var seqs: List[List[UInt8]],
    haplotypes: List[Int],
    anchors: List[Int] = List[Int](),
    strands: List[Int] = List[Int](),
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
    place_reads: Bool = True,
    place_unlabelled: Bool = True,
) raises -> Clustered:
    """As `phased_consensus`, reusing `scratch` across calls."""
    options.check()
    var n = len(seqs)
    if len(haplotypes) != n:
        raise Error(t"{len(haplotypes)} haplotypes for {n} sequences")
    _check(n, anchors, strands)
    if options.poa.strand:  # every spanning read on one strand first; then no read turns again
        var given_anchors = anchors.copy() if len(anchors) > 0 else List[Int](length=len(seqs), fill=BOTH)
        var given_strands = strands.copy()
        var turned = _oriented(scratch.aligner, seqs, given_anchors, given_strands)
        var forward = options.copy()
        forward.poa.strand = False
        var out = phased_consensus(
            scratch, seqs^, haplotypes, anchors, given_strands, forward, homopolymers, place_reads
        )
        for r in range(len(turned)):
            out.placements[r].reversed = turned[r]
        return out^
    var anchor_of = anchors.copy() if len(anchors) > 0 else List[Int](length=n, fill=BOTH)
    var strand_of = strands.copy() if len(strands) > 0 else List[Int](length=n, fill=STRAND_UNKNOWN)
    var build_anchor = anchor_of.copy()
    if INSIDE in anchor_of and not _any_builds(anchor_of):
        for r in range(n):
            build_anchor[r] = BOTH
    var groups = List[List[Int]](length=2, fill=List[Int]())
    var cluster_of = List[Int](length=n, fill=-1)
    var unlabelled = List[Int]()
    _partition_phased_reads(haplotypes, build_anchor, groups, cluster_of, unlabelled)
    var labelled = [len(groups[0]) > 0, len(groups[1]) > 0]
    var duplicate_unlabelled = False
    if not labelled[0] and not labelled[1] and len(unlabelled) > 0:
        groups[0] = unlabelled.copy()
        groups[1] = unlabelled.copy()
        unlabelled.clear()
        duplicate_unlabelled = True
    # A haplotype no read is labelled with starts as the unlabelled reads' consensus, so they go by where it and
    # the labelled one differ. Starting as the labelled one's copy, every unlabelled read went to both, and three
    # labelled reads were outvoted in their own haplotype by six unlabelled reads of the other.
    var unseen = -1
    if labelled[0] != labelled[1] and len(unlabelled) > 0:
        unseen = 1 if labelled[0] else 0
        groups[unseen] = unlabelled.copy()
    var made = List[List[UInt8]](length=2, fill=List[UInt8]())
    var joined: List[Bool] = [True, True]
    var initial_mask: List[Bool] = [len(groups[0]) > 0, (len(groups[1]) > 0) and not duplicate_unlabelled]
    _build_pair(scratch, seqs, groups, initial_mask, build_anchor, strand_of, options, homopolymers, made, joined)
    if unseen >= 0:
        groups[unseen].clear()
    if duplicate_unlabelled or (len(groups[1]) == 0 and unseen != 1):
        made[1] = made[0].copy()
        joined[1] = joined[0]
    if len(groups[0]) == 0 and unseen != 0:
        made[0] = made[1].copy()
        joined[0] = joined[1]
    var threads = options.poa.threads
    if len(unlabelled) > 0:
        _incorporate_unlabelled(
            scratch,
            seqs,
            haplotypes,
            unlabelled,
            unseen,
            build_anchor,
            strand_of,
            options,
            homopolymers,
            threads,
            groups,
            made,
            joined,
        )
    _reconcile_phased_runs(
        scratch.aligner,
        scratch.worker_aligners,
        made,
        seqs,
        groups,
        anchor_of,
        strand_of,
        options,
        homopolymers,
        threads,
    )
    var outlier = _is_outlier(seqs)
    if not place_unlabelled:
        for r in range(len(cluster_of)):
            if cluster_of[r] < 0:
                cluster_of[r] = 0
    var result = _placed(
        scratch.aligner,
        scratch.worker_aligners,
        made^,
        joined^,
        seqs,
        cluster_of,
        anchor_of,
        alignment_costs(options.poa.scoring),
        threads,
        place_reads,
    )
    if outlier:
        scratch.trim()
    else:
        scratch.trim_buffers()
    return result^


def _phased_locus_order(seqs_batch: List[List[List[UInt8]]]) -> List[UInt64]:
    """Locus indices sorted by descending total read bases, packed as `(bases << 32) | idx`."""
    var n = len(seqs_batch)
    return longest_first_locus_order(seqs_batch)


def _phased_batch_parallel(
    seqs_batch: List[List[List[UInt8]]],
    haplotypes_batch: List[List[Int]],
    anchors_batch: List[List[Int]],
    strands_batch: List[List[Int]],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    workers: Int,
    mut out: List[Clustered],
) raises:
    """Runs `phased_consensus` over `seqs_batch` across `workers` threads, retrying failures sequentially."""
    var n = len(seqs_batch)
    var order = _phased_locus_order(seqs_batch)
    var sub_options = options.copy()
    sub_options.poa.threads = max(1, options.poa.threads // workers)
    var failed = List[Bool](length=n, fill=False)
    var out_p = out.unsafe_ptr()
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)
    var has_anchors = len(anchors_batch) > 0
    var has_strands = len(strands_batch) > 0

    def batch_worker(
        slot: Int,
    ) {
        mut taken,
        imm order,
        imm seqs_batch,
        imm haplotypes_batch,
        imm anchors_batch,
        imm strands_batch,
        imm has_anchors,
        imm has_strands,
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
                out_p[unsafe_offset=idx] = phased_consensus(
                    local_scratch,
                    seqs_batch[idx].copy(),
                    haplotypes_batch[idx],
                    anchors_batch[idx].copy() if has_anchors else List[Int](),
                    strands_batch[idx].copy() if has_strands else List[Int](),
                    sub_options,
                    homopolymers,
                )
            except:
                failed_p[unsafe_offset=idx] = True

    spread(batch_worker, workers, workers)
    var scratch = ConsensusScratch()
    for idx in range(n):
        if failed[idx]:
            out[idx] = phased_consensus(
                scratch,
                seqs_batch[idx].copy(),
                haplotypes_batch[idx],
                anchors_batch[idx].copy() if has_anchors else List[Int](),
                strands_batch[idx].copy() if has_strands else List[Int](),
                options,
                homopolymers,
            )


def _phased_batch_serial(
    seqs_batch: List[List[List[UInt8]]],
    haplotypes_batch: List[List[Int]],
    anchors_batch: List[List[Int]],
    strands_batch: List[List[Int]],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    mut out: List[Clustered],
) raises:
    """Runs `phased_consensus` sequentially over `seqs_batch`, reusing one `ConsensusScratch`."""
    var scratch = ConsensusScratch()
    for idx in range(len(seqs_batch)):
        out[idx] = phased_consensus(
            scratch,
            seqs_batch[idx].copy(),
            haplotypes_batch[idx],
            anchors_batch[idx].copy() if len(anchors_batch) > 0 else List[Int](),
            strands_batch[idx].copy() if len(strands_batch) > 0 else List[Int](),
            options,
            homopolymers,
        )


def phased_consensus_batch(
    seqs_batch: List[List[List[UInt8]]],
    haplotypes_batch: List[List[Int]],
    anchors_batch: List[List[Int]] = List[List[Int]](),
    strands_batch: List[List[Int]] = List[List[Int]](),
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> List[Clustered]:
    """Runs `phased_consensus` across multiple independent loci in parallel over `options.poa.threads`, reusing one
    `ConsensusScratch` per worker thread."""
    options.check()
    var n = len(seqs_batch)
    if len(haplotypes_batch) != n:
        raise Error(t"{len(haplotypes_batch)} haplotype lists for {n} loci")
    if len(anchors_batch) != 0 and len(anchors_batch) != n:
        raise Error(t"{len(anchors_batch)} anchor lists for {n} loci")
    if len(strands_batch) != 0 and len(strands_batch) != n:
        raise Error(t"{len(strands_batch)} strand lists for {n} loci")
    var out = List[Clustered](capacity=n)
    for _ in range(n):
        out.append(Clustered())
    if n == 0:
        return out^
    var workers = thread_count(options.poa.threads, n)
    if workers > 1 and n >= 2:
        _phased_batch_parallel(
            seqs_batch, haplotypes_batch, anchors_batch, strands_batch, options, homopolymers, workers, out
        )
    else:
        _phased_batch_serial(seqs_batch, haplotypes_batch, anchors_batch, strands_batch, options, homopolymers, out)
    return out^
