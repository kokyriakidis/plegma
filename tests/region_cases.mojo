"""`region_cases MODEL [--write OUT] [--consensus] [--threads N] FILE...`: plegma's region rules
(`phased_region`, `clustered_region`) on real cases.

A case (experiments/region/README.md) is plegma's exact input for one of pgphase's MSA regions of HG002, in FASTA
(gzip is fine): a `>ref` record whose header words give the case's `name`, the path (`path=phased` with `phase_set`
and `spanning_only`; `path=clustered` with `max_clusters`, `min_freq_f32` and `homopolymer`) and the scoring (`match`
... `extend2`), its letters the region's reference; one record per read (`anchor`, `spans`, `strand`, `hap`, `ps`,
`mapped`); then, optionally, the region's two truth haplotypes, `>truth1` and `>truth2`.

One line per case: name, path, consensus count, errors, the rules that fired (phased: `topup`, unlabelled reads
joined; clustered: `thin`, the cluster clustered again or -1, -2 unchecked; `polish`, reads over an end joined;
`homopolymer`), and with `--consensus` the consensus sequences. The errors: the edit distance of the consensus
sequences to the truth haplotypes, the better pairing of the two (one consensus stands for both haplotypes); -1 when
plegma made none, -2 for a case without truth haplotypes (the repository's: tests/score_regions.py scores those with
Aardvark from `--consensus`, against their expected.tsv). MODEL is shasta2's homopolymer model csv, or `-` for none.
A case that raises fails the run.
"""

from std.atomic import Atomic
from std.sys import argv, exit

from karan import distance
from karan.common import hardware_threads, spread, thread_count
from sporos.fasta import read_file

from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.kernel import BOTH, INSIDE, LEFT, RIGHT
from plegma.parallel import giant_tier_params, length_spread_proxy
from plegma.region import RegionReads, clustered_region, phased_region


struct _LineRef(Copyable, Movable):
    var start: Int
    var end: Int

    def __init__(out self, start: Int, end: Int):
        self.start = start
        self.end = end


struct _CaseSpan(Copyable, Movable):
    var file_idx: Int
    var first_line: Int
    var line_count: Int
    var total_bytes: Int
    var sum_len: Int
    var min_len: Int
    var max_len: Int
    var expect_seq: Bool

    def __init__(out self, file_idx: Int, first_line: Int, line_count: Int, total_bytes: Int):
        self.file_idx = file_idx
        self.first_line = first_line
        self.line_count = line_count
        self.total_bytes = total_bytes
        self.sum_len = 0
        self.min_len = Int.max
        self.max_len = 0
        self.expect_seq = False


def _starts_with_ref(bytes: List[UInt8], start: Int, end: Int) -> Bool:
    return (
        end - start >= 4
        and bytes[start] == UInt8(ord(">"))
        and bytes[start + 1] == UInt8(ord("r"))
        and bytes[start + 2] == UInt8(ord("e"))
        and bytes[start + 3] == UInt8(ord("f"))
    )


def _line_str(bytes: List[UInt8], ref_pair: _LineRef) -> String:
    return String(StringSpan(unsafe_from_utf8=Span(bytes)[ref_pair.start : ref_pair.end]))


def _line_bytes(bytes: List[UInt8], ref_pair: _LineRef) -> List[UInt8]:
    return List[UInt8](Span(bytes)[ref_pair.start : ref_pair.end])


def _word(words: List[String], key: String) raises -> String:
    var prefix = key + "="
    for w in words:
        if w.startswith(prefix):
            return String(w[byte = prefix.byte_length() :])
    raise Error(t"no {key}= in the case's header")


def _anchor(word: String) raises -> Int:
    if word == "both":
        return BOTH
    if word == "left":
        return LEFT
    if word == "right":
        return RIGHT
    if word == "inside":
        return INSIDE
    raise Error(t"anchor={word}")


def _letters(line: String) -> List[UInt8]:
    return List[UInt8](line.as_bytes())


def _run_case(
    mut scratch: ConsensusScratch,
    bytes: List[UInt8],
    all_lines: List[_LineRef],
    cs: _CaseSpan,
    model: HomopolymerModel,
    consensus: Bool,
    poa_threads: Int = 1,
) raises -> String:
    """One case (its line refs in `bytes`) run and scored, as its result line."""
    var head = _line_str(bytes, all_lines[cs.first_line]).split()
    var words = List[String]()
    for w in head:
        words.append(String(w))
    var options = ConsensusOptions()
    options.poa.seeded = False
    options.poa.threads = poa_threads
    options.poa.scoring.match_score = Int32(Int(_word(words, "match")))
    options.poa.scoring.mismatch = Int32(Int(_word(words, "mismatch")))
    options.poa.scoring.open1 = Int32(Int(_word(words, "open1")))
    options.poa.scoring.extend1 = Int32(Int(_word(words, "extend1")))
    options.poa.scoring.open2 = Int32(Int(_word(words, "open2")))
    options.poa.scoring.extend2 = Int32(Int(_word(words, "extend2")))
    var reads = RegionReads()
    var truth = List[List[UInt8]]()
    var k = 2
    while k + 1 < cs.line_count:
        var h = _line_str(bytes, all_lines[cs.first_line + k]).split()
        var hw = List[String]()
        for w in h:
            hw.append(String(w))
        if hw[0].startswith(">truth"):
            truth.append(_line_bytes(bytes, all_lines[cs.first_line + k + 1]))
        else:
            reads.add(
                _line_bytes(bytes, all_lines[cs.first_line + k + 1]),
                _anchor(_word(hw, "anchor")),
                _word(hw, "spans") == "1",
                Int(_word(hw, "strand")),
                Int(_word(hw, "hap")),
                Int64(Int(_word(hw, "ps"))),
                _word(hw, "mapped") == "1",
            )
        k += 2
    var judged = len(truth) == 2
    var path = _word(words, "path")
    var made: List[List[UInt8]]
    var rules: String
    if path == "phased":
        var got = phased_region(
            scratch, reads, Int64(Int(_word(words, "phase_set"))), _word(words, "spanning_only") == "1", options, model
        )
        made = got.clustered.consensus.copy()
        rules = String(t"topup={1 if len(got.reads) > got.labelled else 0}")
    else:
        # pgphase hands plegma its ALT fraction as a C float.
        var min_freq = Float64(Float32(Float64(_word(words, "min_freq_f32"))))
        var got = clustered_region(
            scratch,
            reads,
            Int(_word(words, "max_clusters")),
            min_freq,
            _word(words, "homopolymer") == "1",
            options,
            model,
        )
        made = got.clustered.consensus.copy()
        var polished = 0
        for idx in got.reads:
            if reads.anchors[idx] != BOTH:
                polished = 1
        rules = String(
            t"thin={got.thin.thin if got.thin.checked else -2},polish={polished},homopolymer={_word(words, 'homopolymer')}"
        )
    var n = min(len(made), 2)
    var errors = -1
    if not judged:
        errors = -2
    elif n == 1:
        errors = distance(Span(made[0]), Span(truth[0])) + distance(Span(made[0]), Span(truth[1]))
    elif n == 2:
        var straight = distance(Span(made[0]), Span(truth[0])) + distance(Span(made[1]), Span(truth[1]))
        var crossed = distance(Span(made[0]), Span(truth[1])) + distance(Span(made[1]), Span(truth[0]))
        errors = min(straight, crossed)
    var out = String(t"{_word(words, 'name')}\t{path}\t{n}\t{errors}\t{rules}")
    if consensus:
        for c in range(n):
            out += "\t" + String(StringSpan(unsafe_from_utf8=Span(made[c])))
    return out^


def _index_cases(
    paths: List[String],
    mut buffers: List[List[UInt8]],
    mut all_lines: List[_LineRef],
    mut cases: List[_CaseSpan],
) raises:
    """Indexes every case in `paths` in place over one backing byte buffer per file (zero line copies)."""
    for fidx in range(len(paths)):
        var p = paths[fidx]
        var buf = read_file(p)
        var n = len(buf)
        var start = 0
        var open_case = False
        for i in range(n + 1):
            if i < n and buf[i] != UInt8(ord("\n")):
                continue
            if i == n and start >= n:
                break
            if _starts_with_ref(buf, start, i):
                cases.append(_CaseSpan(fidx, len(all_lines), 0, 0))
                open_case = True
            if not open_case:
                raise Error(t"{p}: a case starts with >ref")
            all_lines.append(_LineRef(start, i))
            var last = len(cases) - 1
            var line_len = i - start
            cases[last].line_count += 1
            cases[last].total_bytes += line_len
            if cases[last].expect_seq:
                cases[last].sum_len += line_len
                if line_len < cases[last].min_len:
                    cases[last].min_len = line_len
                if line_len > cases[last].max_len:
                    cases[last].max_len = line_len
                cases[last].expect_seq = False
            elif line_len > 0 and buf[start] == UInt8(ord(">")) and not _starts_with_ref(buf, start, i):
                var is_truth = (
                    line_len >= 6
                    and buf[start + 1] == UInt8(ord("t"))
                    and buf[start + 2] == UInt8(ord("r"))
                    and buf[start + 3] == UInt8(ord("u"))
                )
                cases[last].expect_seq = not is_truth
            start = i + 1
        buffers.append(buf^)


def main() raises:
    var args = argv()
    var model_path = String()
    var write_path = String()
    var consensus = False
    var threads = hardware_threads()
    var paths = List[String]()
    var i = 1
    while i < len(args):
        var a = String(args[i])
        if a == "--write":
            write_path = String(args[i + 1])
            i += 1
        elif a == "--threads":
            threads = Int(String(args[i + 1]))
            i += 1
        elif a == "--consensus":
            consensus = True
        elif model_path.byte_length() == 0:
            model_path = a
        else:
            paths.append(a)
        i += 1
    var model = HomopolymerModel()  # MODEL `-`: none, the homopolymer rules off
    if model_path != "-":
        var model_bytes = read_file(model_path)
        model = HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(model_bytes))), model_path)
    var buffers = List[List[UInt8]]()
    var all_lines = List[_LineRef]()
    var cases = List[_CaseSpan]()
    _index_cases(paths, buffers, all_lines, cases)
    var n_cases = len(cases)
    var results = List[String](length=n_cases, fill=String())
    var failed = List[String](length=n_cases, fill=String())
    var results_p = results.unsafe_ptr()
    var failed_p = failed.unsafe_ptr()
    var order = List[UInt64](capacity=n_cases)
    var n_giant = 0
    for idx in range(n_cases):
        ref cs = cases[idx]
        var min_l = cs.min_len if cs.min_len < Int.max else 0
        var proxy = length_spread_proxy(cs.sum_len, min_l, cs.max_len)
        var hi = UInt64(min(proxy >> 12, 0xFFFFFFFF))
        if proxy >= 500_000_000:
            n_giant += 1
        order.append((hi << 32) | UInt64(idx))
    sort(order)
    order.reverse()
    var workers = thread_count(threads, n_cases)
    var giant_cap = min(n_giant, 24) if workers > 2 else 0
    var giant_slots = max(2, workers // 2) if giant_cap > 0 else 0
    var giant_taken = Atomic[Int64](0)
    var active_giants = Atomic[Int64](0)
    var normal_taken = Atomic[Int64](Int64(giant_cap))

    def run(
        slot: Int,
    ) {
        mut giant_taken,
        mut active_giants,
        mut normal_taken,
        imm n_cases,
        imm giant_cap,
        imm giant_slots,
        imm order,
        imm buffers,
        imm all_lines,
        imm cases,
        imm model,
        imm consensus,
        imm results_p,
        imm failed_p,
    }:
        var scratch = ConsensusScratch()
        while True:
            var pos = -1
            var is_giant = False
            if giant_cap > 0 and Int(giant_taken.load()) < giant_cap:
                if Int(active_giants.fetch_add(1)) < giant_slots:
                    var g = Int(giant_taken.fetch_add(1))
                    if g < giant_cap:
                        pos = g
                        is_giant = True
                    else:
                        _ = active_giants.fetch_sub(1)
                else:
                    _ = active_giants.fetch_sub(1)
            if pos < 0:
                pos = Int(normal_taken.fetch_add(1))
                if pos >= n_cases:
                    if giant_cap > 0 and Int(giant_taken.load()) < giant_cap:
                        if Int(active_giants.fetch_add(1)) < giant_slots:
                            var g = Int(giant_taken.fetch_add(1))
                            if g < giant_cap:
                                pos = g
                                is_giant = True
                            else:
                                _ = active_giants.fetch_sub(1)
                                return
                        else:
                            _ = active_giants.fetch_sub(1)
                            return
                    else:
                        return
            var idx = Int(order[pos] & 0xFFFFFFFF)
            ref cs = cases[idx]
            try:
                results_p[unsafe_offset=idx] = _run_case(
                    scratch, buffers[cs.file_idx], all_lines, cs, model, consensus, 1
                )
            except e:
                failed_p[unsafe_offset=idx] = String(e)
            if is_giant:
                _ = active_giants.fetch_sub(1)

    spread(run, workers, workers)
    var bad = 0
    for idx in range(n_cases):
        if failed[idx].byte_length() > 0:
            ref cs = cases[idx]
            print(t"case {idx} ({_line_str(buffers[cs.file_idx], all_lines[cs.first_line])}): {failed[idx]}")
            bad += 1
    if write_path.byte_length() > 0:
        with open(write_path, "w") as f:
            for r in results:
                f.write(r + "\n")
    var total = 0
    var exact = 0
    var none = 0
    for r in results:
        var f = r.split("\t")
        if len(f) < 4:
            continue
        var e = Int(f[3])
        if e == -1:
            none += 1
        elif e >= 0:
            total += e
            exact += 1 if e == 0 else 0
    print(t"{n_cases} cases: {exact} exact, {none} without a consensus, {total} errors in all")
    if bad > 0:
        exit(1)
