"""region_cases MODEL EXPECTED [--write OUT] [--consensus] [--threads N] FILE...: plegma's region rules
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
Aardvark from `--consensus`). With EXPECTED (not `-`), a table of these lines from an earlier run: a case with more
errors than it had (or none made where it made some) fails the run; fewer are reported.
"""

from std.atomic import Atomic
from std.sys import argv, exit

from karan import distance
from karan.common import spread, thread_count
from sporos.fasta import read_file

from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.kernel import BOTH, INSIDE, LEFT, RIGHT
from plegma.region import RegionReads, clustered_region, phased_region


def _lines(bytes: List[UInt8]) -> List[String]:
    """The lines, empty ones kept (a read with no letters in the region has an empty sequence line)."""
    var out = List[String]()
    var start = 0
    for i in range(len(bytes)):
        if bytes[i] == UInt8(ord("\n")):
            out.append(String(StringSpan(unsafe_from_utf8=Span(bytes)[start:i])))
            start = i + 1
    if start < len(bytes):
        out.append(String(StringSpan(unsafe_from_utf8=Span(bytes)[start:])))
    return out^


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
    mut scratch: ConsensusScratch, lines: List[String], model: HomopolymerModel, consensus: Bool
) raises -> String:
    """One case (its lines: `>ref` to `truth2`'s letters) run and scored, as its result line."""
    var head = lines[0].split()
    var words = List[String]()
    for w in head:
        words.append(String(w))
    var options = ConsensusOptions()
    options.poa.seeded = False
    options.poa.scoring.match_score = Int32(Int(_word(words, "match")))
    options.poa.scoring.mismatch = Int32(Int(_word(words, "mismatch")))
    options.poa.scoring.open1 = Int32(Int(_word(words, "open1")))
    options.poa.scoring.extend1 = Int32(Int(_word(words, "extend1")))
    options.poa.scoring.open2 = Int32(Int(_word(words, "open2")))
    options.poa.scoring.extend2 = Int32(Int(_word(words, "extend2")))
    var reads = RegionReads()
    var truth = List[List[UInt8]]()
    var k = 2
    while k + 1 < len(lines):
        var h = lines[k].split()
        var hw = List[String]()
        for w in h:
            hw.append(String(w))
        if hw[0].startswith(">truth"):
            truth.append(_letters(lines[k + 1]))
        else:
            reads.add(
                _letters(lines[k + 1]),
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


def _cases(paths: List[String]) raises -> List[List[String]]:
    """Every case of the files, as its lines."""
    var out = List[List[String]]()
    for p in paths:
        var lines = _lines(read_file(p))
        for line in lines:
            if line.startswith(">ref"):
                out.append(List[String]())
            if len(out) == 0:
                raise Error(t"{p}: a case starts with >ref")
            out[len(out) - 1].append(line)
    return out^


def _expected(path: String) raises -> Dict[String, Tuple[Int, Int]]:
    var out = Dict[String, Tuple[Int, Int]]()
    for line in _lines(read_file(path)):
        var f = line.split("\t")
        out[String(f[0])] = (Int(f[2]), Int(f[3]))
    return out^


def main() raises:
    var args = argv()
    var model_path = String()
    var expected_path = String()
    var write_path = String()
    var consensus = False
    var threads = 10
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
        elif expected_path.byte_length() == 0:
            expected_path = a
        else:
            paths.append(a)
        i += 1
    var model = HomopolymerModel()  # MODEL `-`: none, the homopolymer rules off
    if model_path != "-":
        var model_bytes = read_file(model_path)
        model = HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(model_bytes))), model_path)
    var cases = _cases(paths)
    var n_cases = len(cases)
    var results = List[String](length=n_cases, fill=String())
    var failed = List[String](length=n_cases, fill=String())
    var results_p = results.unsafe_ptr()
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def run(slot: Int) {mut taken, imm n_cases, imm cases, imm model, imm consensus, imm results_p, imm failed_p}:
        var scratch = ConsensusScratch()
        while True:
            var idx = Int(taken.fetch_add(1))
            if idx >= n_cases:
                return
            try:
                results_p[unsafe_offset=idx] = _run_case(scratch, cases[idx], model, consensus)
            except e:
                failed_p[unsafe_offset=idx] = String(e)

    var workers = thread_count(threads, n_cases)
    spread(run, workers, workers)
    var bad = 0
    for idx in range(n_cases):
        if failed[idx].byte_length() > 0:
            print(t"case {idx} ({cases[idx][0]}): {failed[idx]}")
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
    if expected_path.byte_length() > 0 and expected_path != "-":
        var expected = _expected(expected_path)
        var worse = 0
        var better = 0
        for r in results:
            var f = r.split("\t")
            if len(f) < 4:
                continue
            var name = String(f[0])
            if name not in expected:
                print(t"new case {name}: not in the expected table")
                worse += 1
                continue
            var want = expected[name][1]
            var e = Int(f[3])
            var got_worse = (e < 0 and want >= 0) or (e >= 0 and want >= 0 and e > want)
            var got_better = (e >= 0 and want < 0) or (e >= 0 and want >= 0 and e < want)
            if got_worse:
                print(t"WORSE {name}: {want} -> {e} errors")
                worse += 1
            elif got_better:
                print(t"better {name}: {want} -> {e} errors")
                better += 1
        print(t"against {expected_path}: {worse} worse, {better} better")
        if worse > 0 or bad > 0:
            exit(1)
    elif bad > 0:
        exit(1)
