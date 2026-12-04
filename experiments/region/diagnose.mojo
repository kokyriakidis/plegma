"""diagnose MODEL OUT.tsv FILE...: for each region case, whether its reads bear out the truth and what plegma would make
from them with the truth's partition (an oracle), to tell plegma's own errors from its input's. Per case:

name, path, plegma's consensus count and errors (as region_cases scores them), the oracle's errors (`phased_consensus`
of the reads plegma's path would take, each labelled with the truth haplotype it is nearer, a tie unlabelled), the
reads that path takes, how many are nearer truth 1, nearer truth 2, tied, and equal to truth 1 or 2 outright (a read
over one end against the truth's prefix or suffix), and (phased path) the share of the phase set's labelled reads whose
label agrees with the truth, the better of the two ways round (-1 with none).
"""

from std.atomic import Atomic
from std.sys import argv

from karan import Costs, Mode, distance
from karan.common import spread, thread_count
from sporos.fasta import read_file

from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.kernel import BOTH, INSIDE, LEFT
from plegma.phased import phased_consensus
from plegma.region import (
    CLUSTERED_TWO_LENGTHS_DB,
    PHASED_TWO_LENGTHS_DB,
    RegionReads,
    clustered_region,
    phased_region,
)

from region_cases import _anchor, _cases, _letters, _word


def _score(made: List[List[UInt8]], truth: List[List[UInt8]]) raises -> Int:
    var n = min(len(made), 2)
    if n == 0:
        return -1
    if n == 1:
        return distance(Span(made[0]), Span(truth[0])) + distance(Span(made[0]), Span(truth[1]))
    var straight = distance(Span(made[0]), Span(truth[0])) + distance(Span(made[1]), Span(truth[1]))
    var crossed = distance(Span(made[0]), Span(truth[1])) + distance(Span(made[1]), Span(truth[0]))
    return min(straight, crossed)


def _to_truth(seq: List[UInt8], anchor: Int, truth: List[UInt8]) raises -> Int:
    """The read's edit distance to the truth haplotype: whole, or against its prefix (a read over the left end) or
    suffix (the right end)."""
    var mode = Mode.GLOBAL if anchor == BOTH else Mode.PREFIX if anchor == LEFT else Mode.SUFFIX
    return distance(Span(truth), Span(seq), Costs.edit(), mode)


def _diagnose(mut scratch: ConsensusScratch, lines: List[String], model: HomopolymerModel) raises -> String:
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
        var hw = List[String]()
        for w in lines[k].split():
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
    var path = _word(words, "path")
    var made: List[List[UInt8]]
    var taken: List[Int]
    var db: Float64
    var ps = Int64(-1)
    if path == "phased":
        ps = Int64(Int(_word(words, "phase_set")))
        var got = phased_region(scratch, reads, ps, _word(words, "spanning_only") == "1", options, model)
        made = got.clustered.consensus.copy()
        taken = got.reads.copy()
        db = PHASED_TWO_LENGTHS_DB
    else:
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
        taken = got.reads.copy()
        db = CLUSTERED_TWO_LENGTHS_DB
    var errors = _score(made, truth)
    # The truth's partition of the reads that path took.
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    var strands = List[Int]()
    var oracle = List[Int]()
    var near = List[Int](length=3, fill=0)
    var exact = List[Int](length=2, fill=0)
    var agree = List[Int](length=2, fill=0)
    var labelled = 0
    for idx in taken:
        var a = reads.anchors[idx]
        if a == INSIDE or len(reads.seqs[idx]) == 0:
            continue
        var d1 = _to_truth(reads.seqs[idx], a, truth[0])
        var d2 = _to_truth(reads.seqs[idx], a, truth[1])
        var side = 0 if d1 < d2 else 1 if d2 < d1 else -1
        near[side if side >= 0 else 2] += 1
        exact[0] += 1 if d1 == 0 else 0
        exact[1] += 1 if d2 == 0 else 0
        if reads.haps[idx] > 0 and reads.phase_sets[idx] == ps and side >= 0:
            labelled += 1
            agree[0] += 1 if reads.haps[idx] - 1 == side else 0
            agree[1] += 1 if reads.haps[idx] - 1 != side else 0
        seqs.append(reads.seqs[idx].copy())
        anchors.append(a)
        strands.append(reads.strands[idx])
        oracle.append(side)
    var oracle_errors = -1
    if len(seqs) > 0:
        var o = options.copy()
        o.two_lengths_db = db
        var got = phased_consensus(scratch, seqs^, oracle, anchors, strands, o, model)
        oracle_errors = _score(got.consensus, truth)
    var purity = Float64(max(agree[0], agree[1])) / Float64(labelled) if labelled > 0 else -1.0
    return String(
        t"{_word(words, 'name')}\t{path}\t{len(made)}\t{errors}\t{oracle_errors}\t{len(taken)}\t{near[0]}\t{near[1]}"
        t"\t{near[2]}\t{exact[0]}\t{exact[1]}\t{purity}"
    )


def main() raises:
    var args = argv()
    var model_bytes = read_file(String(args[1]))
    var model = HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(model_bytes))), String(args[1]))
    var out_path = String(args[2])
    var paths = List[String]()
    for i in range(3, len(args)):
        paths.append(String(args[i]))
    var cases = _cases(paths)
    var n_cases = len(cases)
    var results = List[String](length=n_cases, fill=String())
    var results_p = results.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def run(slot: Int) {mut taken, imm n_cases, imm cases, imm model, imm results_p}:
        var scratch = ConsensusScratch()
        while True:
            var idx = Int(taken.fetch_add(1))
            if idx >= n_cases:
                return
            try:
                results_p[unsafe_offset=idx] = _diagnose(scratch, cases[idx], model)
            except e:
                results_p[unsafe_offset=idx] = String(t"{cases[idx][0]}\tERROR {e}")

    var workers = thread_count(10, n_cases)
    spread(run, workers, workers)
    with open(out_path, "w") as f:
        for r in results:
            f.write(r + "\n")
