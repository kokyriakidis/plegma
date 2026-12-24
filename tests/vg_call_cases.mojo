"""`vg_call_cases [--write OUT] [--model CSV|-] [--backbone K] [--threads N] FILE...`: plegma's consensus on real
`vg call` snarl/window strand dumps (`vg_call_*.tsv[.gz]`), matching `vg-plegma/artifacts/plegma_consensus.cpp`.

Input TSV columns (lines starting with `#` or empty skipped):
    id  chr  lo  hi  members  strand  kept  called  vg_vote  truth_h1  truth_h2  reads_csv
where empty DNA strings are encoded as `*`.

Output TSV columns (when `--write OUT` is passed, in input order):
    id  chr  lo  hi  members  strand  kept  called  vg_vote  truth_h1  truth_h2  plegma  d_called  d_vg  d_plegma
where `plegma` is `*` for empty consensus, `.` if plegma returned != 1 part or raised.
Distances are exact Levenshtein edit distances (`karan.distance`) to the nearer of `(truth_h1, truth_h2)`.
"""

from std.atomic import Atomic
from std.sys import argv, exit

from karan import distance
from karan.common import hardware_threads, spread, thread_count
from sporos.fasta import read_file

from plegma.consensus import ConsensusOptions, ConsensusScratch, consensus
from plegma.homopolymer import HomopolymerModel


def _lines(bytes: List[UInt8]) -> List[String]:
    var out = List[String]()
    var start = 0
    for i in range(len(bytes)):
        if bytes[i] == UInt8(ord("\n")):
            var end = i
            if end > start and bytes[end - 1] == UInt8(ord("\r")):
                end -= 1
            if end > start:
                out.append(String(StringSpan(unsafe_from_utf8=Span(bytes)[start:end])))
            start = i + 1
    if start < len(bytes):
        var end = len(bytes)
        if end > start and bytes[end - 1] == UInt8(ord("\r")):
            end -= 1
        if end > start:
            out.append(String(StringSpan(unsafe_from_utf8=Span(bytes)[start:end])))
    return out^


def _unstar(s: String) -> List[UInt8]:
    if s == "*":
        return List[UInt8]()
    return List[UInt8](s.as_bytes())


def _nearest(seq: List[UInt8], t1: List[UInt8], t2: List[UInt8]) raises -> Int:
    var d1 = distance(Span(seq), Span(t1))
    var d2 = distance(Span(seq), Span(t2))
    return min(d1, d2)


def _split_reads(csv: String) -> List[List[UInt8]]:
    var out = List[List[UInt8]]()
    var b = csv.as_bytes()
    var start = 0
    for i in range(len(b)):
        if b[i] == UInt8(ord(",")):
            if i - start == 1 and b[start] == UInt8(ord("*")):
                out.append(List[UInt8]())
            else:
                out.append(List[UInt8](b[start:i]))
            start = i + 1
    if start <= len(b):
        if len(b) - start == 1 and b[start] == UInt8(ord("*")):
            out.append(List[UInt8]())
        elif start < len(b):
            out.append(List[UInt8](b[start : len(b)]))
    return out^


def _sort_costliest_first(lines: List[String]) -> List[Int]:
    """Order row indices by total line length descending (proxy for read count * read length)."""
    var n = len(lines)
    var order = List[Int](capacity=n)
    for i in range(n):
        order.append(i)
    # Sort indices using a simple shell sort by line byte length descending (deterministic).
    var gap = n // 2
    while gap > 0:
        for i in range(gap, n):
            var key = order[i]
            var key_len = lines[key].byte_length()
            var j = i
            while j >= gap:
                var prev = order[j - gap]
                var prev_len = lines[prev].byte_length()
                if prev_len > key_len or (prev_len == key_len and prev < key):
                    break
                order[j] = prev
                j -= gap
            order[j] = key
        gap //= 2
    return order^


struct _RowResult(Copyable, Movable):
    var line: String
    var err: String
    var d_called: Int
    var d_vg: Int
    var d_plegma: Int
    var failed: Bool

    def __init__(out self):
        self.line = String()
        self.err = String()
        self.d_called = 0
        self.d_vg = 0
        self.d_plegma = 0
        self.failed = False


def _run_row(
    mut scratch: ConsensusScratch,
    row: String,
    model: HomopolymerModel,
    backbone: Int,
    polish_rounds: Int,
    likely_rounds: Int,
) -> _RowResult:
    var res = _RowResult()
    var fields = row.split("\t")
    if len(fields) < 12:
        res.err = String(t"expected 12 tab-separated fields, got {len(fields)}")
        res.failed = True
        return res^
    var id = String(fields[0])
    var chrom = String(fields[1])
    var lo = String(fields[2])
    var hi = String(fields[3])
    var members = String(fields[4])
    var strand = String(fields[5])
    var kept = String(fields[6])
    var called_s = String(fields[7])
    var vg_s = String(fields[8])
    var t1_s = String(fields[9])
    var t2_s = String(fields[10])
    var reads_csv = String(fields[11])

    var called = _unstar(called_s)
    var vg = _unstar(vg_s)
    var t1 = _unstar(t1_s)
    var t2 = _unstar(t2_s)

    var seqs = List[List[UInt8]]()
    for _ in range(backbone):
        seqs.append(called.copy())
    var raw_reads = _split_reads(reads_csv)
    for k in range(len(raw_reads)):
        seqs.append(raw_reads[k].copy())

    var options = ConsensusOptions()
    options.poa.seeded = False
    options.polish_rounds = polish_rounds
    options.likely_rounds = likely_rounds

    var cons_s = String(".")
    var d_called = -1
    var d_vg = -1
    var d_plegma = -1
    try:
        d_called = _nearest(called, t1, t2)
        d_vg = _nearest(vg, t1, t2)
        var made = consensus(scratch, seqs^, homopolymers=model, options=options)
        if len(made) == 1:
            if len(made[0]) == 0:
                cons_s = String("*")
            else:
                cons_s = String(StringSpan(unsafe_from_utf8=Span(made[0])))
            d_plegma = _nearest(made[0], t1, t2)
        else:
            res.failed = True
    except e:
        res.err = String(e)
        res.failed = True

    res.d_called = d_called
    res.d_vg = d_vg
    res.d_plegma = d_plegma
    res.line = String(
        t"{id}\t{chrom}\t{lo}\t{hi}\t{members}\t{strand}\t{kept}\t{called_s}\t{vg_s}\t{t1_s}\t{t2_s}\t{cons_s}\t{d_called}\t{d_vg}\t{d_plegma}"
    )
    return res^


def main() raises:
    var args = argv()
    var model_path = String("-")
    var write_path = String()
    var threads = hardware_threads()
    var backbone = 0
    var polish_rounds = 50
    var likely_rounds = 20
    var paths = List[String]()
    var i = 1
    while i < len(args):
        var a = String(args[i])
        if a == "--write":
            write_path = String(args[i + 1])
            i += 1
        elif a == "--model":
            model_path = String(args[i + 1])
            i += 1
        elif a == "--threads":
            threads = Int(String(args[i + 1]))
            i += 1
        elif a == "--backbone":
            backbone = Int(String(args[i + 1]))
            i += 1
        elif a == "--polish":
            polish_rounds = Int(String(args[i + 1]))
            i += 1
        elif a == "--likely":
            likely_rounds = Int(String(args[i + 1]))
            i += 1
        elif a == "--help" or a == "-h":
            print(
                "usage: vg_call_cases [--write OUT] [--model CSV|-] [--backbone K] [--polish R] [--likely R] [--threads"
                " N] FILE..."
            )
            return
        else:
            paths.append(a)
        i += 1
    if len(paths) == 0:
        print("error: no input TSV files given")
        exit(2)

    var model = HomopolymerModel()
    if model_path != "-":
        var model_bytes = read_file(model_path)
        model = HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(model_bytes))), model_path)

    var rows = List[String]()
    for p in paths:
        var bytes = read_file(p)
        var lines = _lines(bytes)
        for line in lines:
            if not line.startswith("#"):
                rows.append(line)

    var n_rows = len(rows)
    var order = _sort_costliest_first(rows)
    var results = List[_RowResult](capacity=n_rows)
    for _ in range(n_rows):
        results.append(_RowResult())
    var results_p = results.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def worker(
        slot: Int,
    ) {
        mut taken,
        imm n_rows,
        imm order,
        imm rows,
        imm model,
        imm backbone,
        imm polish_rounds,
        imm likely_rounds,
        imm results_p,
    }:
        var scratch = ConsensusScratch()
        while True:
            var k = Int(taken.fetch_add(1))
            if k >= n_rows:
                return
            var idx = order[k]
            results_p[unsafe_offset=idx] = _run_row(scratch, rows[idx], model, backbone, polish_rounds, likely_rounds)

    var workers = thread_count(threads, n_rows)
    spread(worker, workers, workers)

    var exact_called = 0
    var exact_vg = 0
    var exact_plegma = 0
    var edits_called = 0
    var edits_vg = 0
    var edits_plegma = 0
    var failed = 0
    var win_vs_vg = 0
    var lose_vs_vg = 0
    var win_vs_called = 0
    var lose_vs_called = 0

    for idx in range(n_rows):
        ref r = results[idx]
        if r.failed:
            failed += 1
            continue
        edits_called += r.d_called
        edits_vg += r.d_vg
        edits_plegma += r.d_plegma
        if r.d_called == 0:
            exact_called += 1
        if r.d_vg == 0:
            exact_vg += 1
        if r.d_plegma == 0:
            exact_plegma += 1
        if r.d_plegma < r.d_vg:
            win_vs_vg += 1
        elif r.d_plegma > r.d_vg:
            lose_vs_vg += 1
        if r.d_plegma < r.d_called:
            win_vs_called += 1
        elif r.d_plegma > r.d_called:
            lose_vs_called += 1

    if write_path.byte_length() > 0:
        with open(write_path, "w") as f:
            f.write(
                "#id\tchr\tlo\thi\tmembers\tstrand\tkept\tcalled\tvg_vote\ttruth_h1\ttruth_h2\tplegma\td_called\td_vg\td_plegma\n"
            )
            for idx in range(n_rows):
                f.write(results[idx].line + "\n")

    print(
        t"{n_rows} strands ({failed} failed, {workers} threads): "
        t"called exact={exact_called} edits={edits_called} | "
        t"vg_vote exact={exact_vg} edits={edits_vg} | "
        t"plegma exact={exact_plegma} edits={edits_plegma} | "
        t"vs vg_vote: +{win_vs_vg}/-{lose_vs_vg} | "
        t"vs called: +{win_vs_called}/-{lose_vs_called}"
    )
    if failed > 0:
        var shown = 0
        for idx in range(n_rows):
            if results[idx].failed and results[idx].err.byte_length() > 0:
                print(t"  fail[{idx}]: {results[idx].err}")
                shown += 1
                if shown >= 5:
                    break
