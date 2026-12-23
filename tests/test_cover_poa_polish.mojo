"""Blocks of the graph, the guide order, the POA driver, consensus, polishing, the homopolymer model, run lengths and
placements that no other check ran (experiments/validate/coverage.py at e7a04f3), each reached here and checked against
an expectation written apart from the code: brute force, karan's distance, an invariant the docstrings state, a result
that must not depend on tracing or the thread count, or the error a malformed input must raise."""

from std.math import log10
from std.os import setenv
from std.random import random_ui64, seed
from std.testing import TestSuite, assert_equal, assert_false, assert_true

from karan import Aligner, distance

from plegma.alphabet import reverse_complement
from plegma.consensus import ConsensusOptions, consensus, consensus_batch
from plegma.graph import Graph
from plegma.homopolymer import FLANK_UNKNOWN, HEADER, MAX_RUN, STRAND_UNKNOWN, HomopolymerModel
from plegma.kernel import BOTH, INSIDE, LEFT, RIGHT, Scoring
from plegma.order import _minimizer_keys, guide_order
from plegma.placement import _oriented, _placed, alignment_costs
from plegma.poa import INPUT_ORDER, Poa, PoaOptions, poa
from plegma.polish import polish
from plegma.runs import (
    _align_group_reads,
    _apart_by_runs_alone,
    _best_shared_length,
    _run_at,
    _run_pairs,
    _set_runs,
    _two_lengths_from,
)
from plegma.topology import Topology

comptime LETTERS = "ACGT"
comptime DASH = UInt8(ord("-"))
comptime SENTINEL = "0xFE or 0xFF"
"""What karan says of a byte it cannot align (the wavefront's end markers)."""


# ---------------------------------------------------------------------------------------------------------------------
# Inputs and oracles


def _bytes(text: String) -> List[UInt8]:
    return List[UInt8](text.as_bytes())


def _text(seq: List[UInt8]) -> String:
    return String(unsafe_from_utf8=seq.copy())


def _random(length: Int, alphabet: Int = 4) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        out.append(LETTERS.as_bytes()[Int(random_ui64(0, UInt64(alphabet - 1)))])
    return out^


def _mutated(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    """`seq` with substitutions, deletions and insertions, each at a third of `rate`."""
    var out = List[UInt8]()
    for c in seq:
        var r = Float64(random_ui64(0, 999_999)) / 1e6
        if r < rate / 3:
            out.append(LETTERS.as_bytes()[Int(random_ui64(0, 3))])
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c)
            out.append(LETTERS.as_bytes()[Int(random_ui64(0, 3))])
        else:
            out.append(c)
    return out^


def _slice(seq: List[UInt8], start: Int, end: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=end - start)
    for i in range(start, end):
        out.append(seq[i])
    return out^


def _joined(a: List[UInt8], b: List[UInt8], c: List[UInt8]) -> List[UInt8]:
    var out = a.copy()
    out.extend(b.copy())
    out.extend(c.copy())
    return out^


def _names(count: Int) -> List[String]:
    var out = List[String]()
    for k in range(count):
        out.append(String(t"r{k}"))
    return out^


def _summed(consensus: List[UInt8], reads: List[List[UInt8]]) raises -> Int:
    """The reads' summed unit-cost distance to `consensus`, each whole (karan)."""
    var total = 0
    for r in reads:
        total += distance(_text(consensus), _text(r))
    return total


def _says(said: String, part: String) raises:
    assert_true(part in said, String(t"raised '{said}', not '{part}'"))


# ---------------------------------------------------------------------------------------------------------------------
# Graph


def _reach(graph: Graph) -> List[Bool]:
    """Whether node a reaches node b along one edge or more, at [a * n + b] (Warshall's closure)."""
    var n = len(graph)
    var reach = List[Bool](length=n * n, fill=False)
    for e in range(len(graph.edge_to)):
        reach[Int(graph.edge_from[e]) * n + Int(graph.edge_to[e])] = True
    for k in range(n):
        for a in range(n):
            if reach[a * n + k]:
                for b in range(n):
                    if reach[k * n + b]:
                        reach[a * n + b] = True
    return reach^


def test_a_cycle_of_nodes_is_refused() raises:
    """Oracle: the transitive closure of the edges. A read fused against the order (its letters on nodes 3 then 1 of
    T-A-C-G-T) closes a loop 1-2-3: `node_order` raises, naming the nodes it could not place, which are those on the
    loop or after it (4 of the 5)."""
    var graph = Graph()
    _ = graph.add("a", Span(_bytes("TACGT")))
    _ = graph.fuse_nodes("loop", Span(_bytes("GA")), [3, 1])
    var n = len(graph)
    assert_equal(n, 5)
    var reach = _reach(graph)
    var unplaced = 0
    for b in range(n):
        var held = False
        for a in range(n):
            held = held or (reach[a * n + a] and (a == b or reach[a * n + b]))
        unplaced += Int(held)
    assert_equal(unplaced, 4)
    var said = String()
    try:
        _ = graph.node_order()
    except e:
        said = String(e)
    _says(said, String(t"the nodes form a cycle: {unplaced} of {n} unplaced"))


def test_columns_in_a_cycle_are_refused() raises:
    """Oracle: the columns' edges. Two paths whose nodes are in order but whose columns are not (A-C, then G in C's
    column followed by T in A's): the nodes have a topological order, the columns none, so `column_order` and `msa`
    raise rather than write rows with a letter out of place."""
    var graph = Graph()
    _ = graph.add("a", Span(_bytes("AC")))
    _ = graph.fuse_nodes("b", Span(_bytes("GT")), [1, 0])
    assert_equal(len(graph), 4)
    assert_equal(graph.column_count(), 2)
    var n = len(graph)
    var reach = _reach(graph)
    for a in range(n):
        assert_false(reach[a * n + a], "a node on a loop")
    var rank = graph.node_order()
    for e in range(len(graph.edge_to)):
        assert_true(rank[Int(graph.edge_from[e])] < rank[Int(graph.edge_to[e])])
    # Each column has an edge into the other.
    var into = List[Bool](length=4, fill=False)
    for e in range(len(graph.edge_to)):
        into[Int(graph.columns[Int(graph.edge_from[e])]) * 2 + Int(graph.columns[Int(graph.edge_to[e])])] = True
    assert_true(into[1] and into[2])
    var said = String()
    try:
        _ = graph.column_order()
    except e:
        said = String(e)
    _says(said, "the columns form a cycle: 2 of 2 unplaced")
    said = String()
    try:
        _ = graph.msa()
    except e:
        said = String(e)
    _says(said, "the columns form a cycle")


def _random_rows(count: Int, width: Int) -> List[String]:
    var rows = List[String]()
    for _ in range(count):
        var row = List[UInt8](capacity=width)
        for _ in range(width):
            row.append(DASH if random_ui64(0, 9) < 3 else LETTERS.as_bytes()[Int(random_ui64(0, 3))])
        rows.append(String(unsafe_from_utf8=row))
    return rows^


def test_from_msa_leaves_a_row_out() raises:
    """Oracle: the rows themselves. `from_msa(names, rows, skip)` is the graph of the other rows: `msa` gives them back
    column for column (the columns only the skipped row filled stay, empty), its names are theirs, it has one node per
    letter per column among them and each edge weighs the rows that take that step (counted here from the rows).
    No rows make an empty graph; fewer names than rows raise."""
    seed(3)
    for trial in range(60):
        var count = Int(random_ui64(1, 6))
        var width = Int(random_ui64(0, 12))
        var rows = _random_rows(count, width)
        if trial % 5 == 0 and count > 1:
            rows[1] = String(unsafe_from_utf8=List[UInt8](length=width, fill=DASH))
        var names = _names(count)
        for skip in range(-1, count):
            var graph = Graph.from_msa(names, rows, skip)
            var kept = List[String]()
            var kept_names = List[String]()
            var nodes = 0
            var steps = Dict[String, Int]()
            for r in range(count):
                if r == skip:
                    continue
                kept.append(rows[r])
                kept_names.append(names[r])
                var last = -1
                for c in range(width):
                    var letter = rows[r].as_bytes()[c]
                    if letter == DASH:
                        continue
                    if last >= 0:
                        var key = String(t"{last}:{rows[r].as_bytes()[last]}>{c}:{letter}")
                        steps[key] = steps.get(key, 0) + 1
                    last = c
            for c in range(width):
                var seen = List[Bool](length=256, fill=False)
                for r in range(count):
                    var letter = rows[r].as_bytes()[c]
                    if r != skip and letter != DASH and not seen[Int(letter)]:
                        seen[Int(letter)] = True
                        nodes += 1
            var label = String(t"trial {trial} skip {skip}")
            assert_true(graph.msa() == kept, label)
            assert_true(graph.names == kept_names, label)
            assert_equal(graph.column_count(), width, label)
            assert_equal(len(graph), nodes, label)
            assert_equal(len(graph.edge_to), len(steps), label)
            for e in range(len(graph.edge_to)):
                var a = Int(graph.edge_from[e])
                var b = Int(graph.edge_to[e])
                var key = String(t"{graph.columns[a]}:{graph.bases[a]}>{graph.columns[b]}:{graph.bases[b]}")
                assert_equal(Int(graph.edge_weight[e]), steps.get(key, 0), label)
    var none = Graph.from_msa(List[String](), List[String]())
    assert_equal(len(none), 0)
    assert_equal(len(none.paths), 0)
    assert_equal(len(none.msa()), 0)
    var said = String()
    try:
        _ = Graph.from_msa(["only"], ["AC", "AG"])
    except e:
        said = String(e)
    _says(said, "an MSA of 2 rows and 1 names")


def test_a_walk_from_the_end_skips_a_member_without_letters() raises:
    """Oracle: the member's own path, and the walk without the empty member. An MSA row of gaps alone is a path with no
    nodes: among the members of `heaviest_path_backward` it changes nothing, and with one other member the walk is
    that member's path, node for node."""
    var rows: List[String] = ["ACGTAC", "------", "ACGAAC", "AC-TAC"]
    var graph = Graph.from_msa(_names(4), rows)
    assert_equal(len(graph.paths[1]), 0)
    var topology = Topology(graph)
    for spread in [0, 4]:
        var with_empty = graph.heaviest_path_backward(topology.order, [0, 1, 2, 3], spread)
        assert_true(with_empty == graph.heaviest_path_backward(topology.order, [0, 2, 3], spread))
        assert_true(len(with_empty) > 0)
        var alone = graph.heaviest_path_backward(topology.order, [1, 2], spread)
        assert_equal(len(alone), len(graph.paths[2]))
        for k in range(len(alone)):
            assert_equal(alone[k], Int(graph.paths[2][k]))
        assert_equal(len(graph.heaviest_path_backward(topology.order, [1], spread)), 0)


# ---------------------------------------------------------------------------------------------------------------------
# Homopolymer model


def _db(strand: Int, n: Int, m: Int) -> Float64:
    """The test model's log P(m | n): a read on strand 0 reports a run's length (-1 dB; -15 one off, -40 further), one
    on strand 1 a letter fewer (-3 dB there; -15 and -40 likewise)."""
    var off = abs(m - (n - strand))
    if off == 0:
        return -1.0 if strand == 0 else -3.0
    return -15.0 if off == 1 else -40.0


def _db_text(strand: Int, n: Int, m: Int) -> StaticString:
    var off = abs(m - (n - strand))
    if off == 0:
        return "-1.0" if strand == 0 else "-3.0"
    return "-15.0" if off == 1 else "-40.0"


def _model_text(n_max: Int, newline: StaticString) -> String:
    """The test model as shasta2's csv: every base and strand's `*` rows for n 2..n_max, m 0..n_max + 1."""
    var text = String(HEADER) + newline
    for base in ["A", "C", "G", "T"]:
        for strand in range(2):
            for n in range(2, n_max + 1):
                for m in range(n_max + 2):
                    text += String(t"{base},{strand},*,*,{n},{m},1,0.5,{_db_text(strand, n, m)}") + newline
    return text^


def _small_model(first: StaticString, second: StaticString) -> String:
    """The least whole model (n 2, m 0), strand 0 at `first` dB and strand 1 at `second`."""
    var text = String(HEADER) + "\n"
    for base in ["A", "C", "G", "T"]:
        text += String(t"{base},0,*,*,2,0,1,0.5,{first}\n{base},1,*,*,2,0,1,0.5,{second}\n")
    return text^


def test_model_reads_windows_line_ends_and_blank_lines() raises:
    """Oracle: the numbers the csv was written from. A model with `\\r\\n` line ends, blank lines between and no final
    line end holds the same table as one with `\\n`: every (base, strand, n, m) is the value written, the flanks' rows
    fall back on the `*` rows, and an unknown strand is the two strands' probabilities halved (summed here)."""
    comptime N_MAX = 7
    var unix = HomopolymerModel.parse(_model_text(N_MAX, "\n"))
    var windows_text = _model_text(N_MAX, "\r\n\r\n")
    var windows = HomopolymerModel.parse(String(windows_text.removesuffix("\r\n\r\n")))
    for model in [unix.copy(), windows.copy()]:
        assert_true(model.loaded())
        assert_equal(model.n_count, N_MAX + 1)
        assert_equal(model.m_count, N_MAX + 2)
        for base in range(4):
            for n in range(2, N_MAX + 1):
                assert_true(model.covers(base, n))
                for m in range(N_MAX + 2):
                    for flank in [FLANK_UNKNOWN, 0, 3]:
                        for strand in range(2):
                            assert_equal(model.log_probability(base, flank, flank, n, m, strand), _db(strand, n, m))
                    var both = 10.0 * log10(0.5 * (10.0 ** (_db(0, n, m) / 10.0) + 10.0 ** (_db(1, n, m) / 10.0)))
                    var got = model.log_probability(base, FLANK_UNKNOWN, FLANK_UNKNOWN, n, m, STRAND_UNKNOWN)
                    assert_true(abs(got - both) < 1e-9, String(t"n {n} m {m}: {got} for {both}"))
    assert_true(unix.table == windows.table)
    assert_true(unix.log_prior == windows.log_prior)


def test_model_outside_its_rows_is_impossible() raises:
    """Oracle: `log_probability`'s docstring. A base, flank or n the model has no row for is -Float64.max (never a
    read past the table's end): codes out of range, and n 0 and 1, which no model holds."""
    var model = HomopolymerModel.parse(_model_text(5, "\n"))
    comptime NEVER = -Float64.max
    assert_equal(model.log_probability(-1, 0, 0, 3, 3, 0), NEVER)
    assert_equal(model.log_probability(4, 0, 0, 3, 3, 0), NEVER)
    assert_equal(model.log_probability(0, -1, 0, 3, 3, 0), NEVER)
    assert_equal(model.log_probability(0, 5, 0, 3, 3, 0), NEVER)
    assert_equal(model.log_probability(0, 0, -1, 3, 3, 0), NEVER)
    assert_equal(model.log_probability(0, 0, 5, 3, 3, 0), NEVER)
    assert_equal(model.log_probability(0, 0, 0, -1, 3, 0), NEVER)
    assert_equal(model.log_probability(0, 0, 0, 6, 3, 0), NEVER)
    for n in range(2):
        for strand in [0, 1, STRAND_UNKNOWN]:
            assert_equal(model.log_probability(0, 0, 0, n, 3, strand), NEVER)
        assert_false(model.covers(0, n))
    # In range, a length past the table's last m is the last m's.
    assert_equal(model.log_probability(0, 0, 0, 3, 99, 0), _db(0, 3, 6))
    assert_equal(model.log_probability(0, 0, 0, 3, -4, 0), _db(0, 3, 0))


def test_an_unknown_strand_halves_probabilities_too_small_for_a_double() raises:
    """Oracle: the same average taken from the larger term. At -4000 dB a probability is 1e-400, under the smallest
    double: the two strands' average must come out near -4000 dB all the same (10 log10 of half their sum), not as
    the log of zero; and exponents and signs in the csv's last field read as the numbers they write."""
    var deep = HomopolymerModel.parse(_small_model("-4000.0", "-4010.0"))
    var want = -4000.0 + 10.0 * log10(0.5 * (1.0 + 10.0**-1.0))
    for base in range(4):
        var got = deep.log_probability(base, FLANK_UNKNOWN, FLANK_UNKNOWN, 2, 0, STRAND_UNKNOWN)
        assert_true(abs(got - want) < 1e-9, String(t"{got} for {want}"))
    var even = HomopolymerModel.parse(_small_model("-3500", "-3500"))
    var same = even.log_probability(0, FLANK_UNKNOWN, FLANK_UNKNOWN, 2, 0, STRAND_UNKNOWN)
    assert_true(abs(same + 3500.0) < 1e-9, String(t"{same} for -3500"))
    var written = HomopolymerModel.parse(_small_model("-3.0e0", "-0.045E+2"))
    assert_equal(written.log_probability(0, FLANK_UNKNOWN, FLANK_UNKNOWN, 2, 0, 0), -3.0)
    assert_equal(written.log_probability(0, FLANK_UNKNOWN, FLANK_UNKNOWN, 2, 0, 1), -4.5)
    var small = HomopolymerModel.parse(_small_model("-25e-1", "+0"))
    assert_equal(small.log_probability(3, FLANK_UNKNOWN, FLANK_UNKNOWN, 2, 0, 0), -2.5)
    assert_equal(small.log_probability(3, FLANK_UNKNOWN, FLANK_UNKNOWN, 2, 0, 1), 0.0)


def test_model_refuses_malformed_text() raises:
    """Oracle: shasta2's csv as `homopolymer.mojo` describes it. Every way a text is not that csv raises, the message
    saying what is wrong (and the line, where one line is at fault): never a model with a hole in it."""
    var head = String(HEADER) + "\n"
    var line = "A,0,*,*,2,0,1,0.5,-3.0\n"
    var cases = List[Tuple[String, String]]()
    cases.append((String(""), String("empty")))
    cases.append((head, String("empty")))
    cases.append((head + "\n\r\n", String("empty")))
    cases.append((String("base,strand,left,right,n,m,count\n") + line, String("not shasta2's csv header")))
    cases.append((head + "A,0x,*,*,2,0,1,0.5,-3.0\n", String("a malformed field")))
    cases.append((head + "AC,0,*,*,2,0,1,0.5,-3.0\n", String("a malformed field")))
    cases.append((head + "A,0,*\n", String("a line short of fields")))
    cases.append((head + "A,0,*,*,,0,1,0.5,-3.0\n", String("a number expected")))
    cases.append((head + "A,0,*,*,2,-1,1,0.5,-3.0\n", String("a number expected")))
    cases.append((head + "A,0,*,*,99999999999999,0,1,0.5,-3.0\n", String("a number out of range")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,abc\n", String("a number expected")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,-\n", String("a number expected")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,-3.0e\n", String("an exponent without digits")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,-3.0e+\n", String("an exponent without digits")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,-3.0,7\n", String("line 2: 9 fields expected")))
    cases.append((head + "A,0,*,*,2,0,1,0.5\n", String("a number expected")))
    cases.append((head + "Q,0,*,*,2,0,1,0.5,-3.0\n", String("a flank or base not A, C, G, T or *")))
    cases.append((head + "A,0,*,N,2,0,1,0.5,-3.0\n", String("a flank or base not A, C, G, T or *")))
    cases.append((head + "*,0,*,*,2,0,1,0.5,-3.0\n", String("line 2: out of range")))
    cases.append((head + "A,2,*,*,2,0,1,0.5,-3.0\n", String("line 2: out of range")))
    cases.append((head + "A,0,*,*,1,0,1,0.5,-3.0\n", String("line 2: out of range")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,0.5\n", String("line 2: out of range")))
    cases.append((head + "A,0,*,*,2,0,1,0.5,-1e999\n", String("line 2: out of range")))
    cases.append((head + line + "A,0,*,*,2,0,1,0.5,nan\n", String("a number expected")))
    cases.append(
        (head + String(t"A,0,*,*,{MAX_RUN + 1},0,1,0.5,-3.0\n"), String(t"line 2: a run past {MAX_RUN} letters"))
    )
    cases.append(
        (head + String(t"A,0,*,*,2,{MAX_RUN + 1},1,0.5,-3.0\n"), String(t"line 2: a run past {MAX_RUN} letters"))
    )
    cases.append((head + line + line, String("a line twice")))
    cases.append((head + "A,0,C,G,2,0,1,0.5,-3.0\n", String("a flanks' row without its * row")))
    cases.append((head + line + "A,0,*,*,2,2,1,0.5,-3.0\n", String("a row missing a line")))
    cases.append((head + line, String("a base and strand without * rows")))
    for k in range(len(cases)):
        var said = String()
        try:
            _ = HomopolymerModel.parse(cases[k][0], "csv")
        except e:
            said = String(e)
        _says(said, cases[k][1])
        _says(said, "homopolymer model")
    # The least whole model does load: the lines above fail for what they lack, not for being short.
    assert_true(HomopolymerModel.parse(_small_model("-3.0", "-3.0")).loaded())


# ---------------------------------------------------------------------------------------------------------------------
# Run lengths


@fieldwise_init
struct _Rle(Copyable, Movable):
    var letters: List[UInt8]
    var lengths: List[Int]
    var starts: List[Int]


def _rle(seq: List[UInt8]) -> _Rle:
    var out = _Rle(List[UInt8](), List[Int](), List[Int]())
    for i in range(len(seq)):
        if i > 0 and seq[i] == seq[i - 1]:
            out.lengths[len(out.lengths) - 1] += 1
        else:
            out.letters.append(seq[i])
            out.lengths.append(1)
            out.starts.append(i)
    return out^


def _runs_apart(a: List[UInt8], b: List[UInt8], noise_run: Int, mut runs: List[Int], mut single: Bool) -> Bool:
    """`_apart_by_runs_alone` from the run-length encodings (`noise_run` 2 or more, where no run comes or goes): the
    same letters run for run, the runs that differ each `noise_run` long in one and `noise_run - 1` in the other at
    least, and some run differing."""
    runs.clear()
    single = True
    var x = _rle(a)
    var y = _rle(b)
    if x.letters != y.letters:
        return False
    for k in range(len(x.lengths)):
        var la = x.lengths[k]
        var lb = y.lengths[k]
        if la == lb:
            continue
        if max(la, lb) < noise_run or min(la, lb) < noise_run - 1:
            return False
        runs.append(x.starts[k])
        single = single and abs(la - lb) == 1
    return len(runs) > 0


def _every(alphabet: Int, longest: Int) -> List[List[UInt8]]:
    """Every sequence of 1 to `longest` letters over the first `alphabet` letters."""
    var out = List[List[UInt8]]()
    var last = List[List[UInt8]]()
    last.append(List[UInt8]())
    for _ in range(longest):
        var longer = List[List[UInt8]]()
        for seq in last:
            for x in range(alphabet):
                var s = seq.copy()
                s.append(LETTERS.as_bytes()[x])
                longer.append(s^)
        for seq in longer:
            out.append(seq.copy())
        last = longer^
    return out^


def _runs_changed(a: List[UInt8], b: List[UInt8]) -> Int:
    """How many runs differ in length, of two sequences with the same letters run for run."""
    var x = _rle(a)
    var y = _rle(b)
    var changed = 0
    for k in range(len(x.lengths)):
        changed += Int(x.lengths[k] != y.lengths[k])
    return changed


def test_apart_by_runs_alone_matches_the_run_length_encodings() raises:
    """Oracle: the two sequences' run-length encodings. Over every pair of sequences up to 7 letters of two letters and
    up to 5 of three, at `noise_run` 2 and 3: when it says yes, the encodings say yes, with the same runs and the same
    `single`; when one run alone differs, it says yes whenever the encodings do (the only cheapest alignment is that
    run's gap). Where two runs or more differ it may say no though the encodings say yes: its unit-cost alignment takes
    a substitution where one is as cheap (AAC to ACC, a letter dropped and one added, is one substitution), counted
    here and not checked (it was not the same for a pair and its swap: tests/test_runs_bugs.mojo). It never says yes
    of equal sequences, nor at `noise_run` 0."""
    var aligner = Aligner(warm=False)
    var yes = 0
    var missed = 0
    for shape in range(2):
        var seqs = _every(2, 7) if shape == 0 else _every(3, 5)
        for noise_run in [2, 3]:
            for a in seqs:
                for b in seqs:
                    var runs = List[Int]()
                    var single = False
                    var got = _apart_by_runs_alone(aligner, a, b, noise_run, runs, single)
                    var want_runs = List[Int]()
                    var want_single = False
                    var want = _runs_apart(a, b, noise_run, want_runs, want_single)
                    var label = String(t"{_text(a)} {_text(b)} noise_run {noise_run}")
                    if got:
                        yes += 1
                        assert_true(want, label)
                        assert_true(runs == want_runs, label)
                        assert_equal(single, want_single, label)
                    elif want:
                        missed += 1
                        assert_true(_runs_changed(a, b) >= 2, label)
                    if a == b:
                        assert_false(got, label)
                        assert_equal(len(runs), 0, label)
    assert_true(yes > 1000 and missed > 10, String(t"{yes} yes, {missed} missed"))
    var runs = List[Int]()
    var single = False
    assert_false(_apart_by_runs_alone(aligner, _bytes("CAAAT"), _bytes("CAAT"), 0, runs, single))
    assert_equal(len(runs), 0)
    assert_true(_apart_by_runs_alone(aligner, _bytes("CAAAT"), _bytes("CAAT"), 3, runs, single))
    assert_true(runs == [1] and single)
    # A gap of two letters' runs is no run's change: C-AG-T against C-T.
    assert_false(_apart_by_runs_alone(aligner, _bytes("CAGT"), _bytes("CT"), 1, runs, single))
    assert_false(_apart_by_runs_alone(aligner, _bytes("CT"), _bytes("CAGT"), 1, runs, single))
    # A letter that makes a run of its own is added to no run, at `noise_run` 1 either.
    assert_false(_apart_by_runs_alone(aligner, _bytes("CT"), _bytes("CAT"), 1, runs, single))
    assert_equal(len(runs), 0)


def test_run_pairs_reproduce_the_other_sequence() raises:
    """Oracle: the pairs applied. Over every pair of sequences up to 7 letters of two letters and up to 5 of three:
    each pair `_run_pairs` gives is a run of one letter in both, starting where it says, the two lengths apart and
    within `noise_run`'s bounds; the runs ascend; and when it says the sequences differ by runs alone, setting each
    of `a`'s runs to its partner's length (`_set_runs`) gives `b` exactly. Equal sequences and `noise_run` 0 give
    none; a sequence karan cannot align (a 0xFF byte) gives none either, without raising."""
    var aligner = Aligner(warm=False)
    var alone = 0
    var pairs = 0
    for shape in range(2):
        var seqs = _every(2, 7) if shape == 0 else _every(3, 5)
        for noise_run in [2, 3]:
            for a in seqs:
                for b in seqs:
                    var runs_a = List[Int]()
                    var runs_b = List[Int]()
                    var got = _run_pairs(aligner, a, b, noise_run, runs_a, runs_b)
                    var label = String(t"{_text(a)} {_text(b)} noise_run {noise_run}")
                    assert_equal(len(runs_a), len(runs_b), label)
                    var lengths = List[Int]()
                    for k in range(len(runs_a)):
                        var sa = runs_a[k]
                        var sb = runs_b[k]
                        assert_true(sa == 0 or a[sa - 1] != a[sa], label)
                        assert_true(sb == 0 or b[sb - 1] != b[sb], label)
                        assert_equal(a[sa], b[sb], label)
                        if k > 0:
                            assert_true(sa > runs_a[k - 1] and sb > runs_b[k - 1], label)
                        var la = sa
                        while la < len(a) and a[la] == a[sa]:
                            la += 1
                        var lb = sb
                        while lb < len(b) and b[lb] == b[sb]:
                            lb += 1
                        assert_true(la - sa != lb - sb, label)
                        assert_true(max(la - sa, lb - sb) >= noise_run, label)
                        assert_true(min(la - sa, lb - sb) >= noise_run - 1, label)
                        lengths.append(lb - sb)
                    pairs += len(runs_a)
                    if got:
                        alone += 1
                        assert_true(len(runs_a) > 0, label)
                        assert_true(_set_runs(a, runs_a, lengths) == b, label)
                    if a == b:
                        assert_false(got, label)
                        assert_equal(len(runs_a), 0, label)
    assert_true(alone > 1000 and pairs > alone, String(t"{alone} by runs alone, {pairs} pairs"))
    var runs_a = List[Int]()
    var runs_b = List[Int]()
    assert_false(_run_pairs(aligner, _bytes("CAAAT"), _bytes("CAAT"), 0, runs_a, runs_b))
    assert_equal(len(runs_a) + len(runs_b), 0)
    assert_true(_run_pairs(aligner, _bytes("CAAAT"), _bytes("CAAT"), 3, runs_a, runs_b))
    assert_true(runs_a == [1] and runs_b == [1])
    var marked = _bytes("CAAAT")
    marked[4] = 0xFF
    assert_false(_run_pairs(aligner, marked, _bytes("CAAT"), 3, runs_a, runs_b))
    assert_equal(len(runs_a) + len(runs_b), 0)


def test_run_at_counts_the_run_from_any_letter_of_it() raises:
    """Oracle: a count either way from the letter. `_run_at` is the length of the run holding position i, whichever
    letter of the run i is (its callers pass the run's first)."""
    seed(5)
    for _ in range(50):
        var seq = _random(Int(random_ui64(1, 40)), 2)
        for i in range(len(seq)):
            var count = 1
            var k = i - 1
            while k >= 0 and seq[k] == seq[i]:
                count += 1
                k -= 1
            k = i + 1
            while k < len(seq) and seq[k] == seq[i]:
                count += 1
                k += 1
            assert_equal(_run_at(seq, i), count)


def test_best_shared_length_searches_only_the_models_lengths() raises:
    """Oracle: brute force over the csv's numbers. Two haplotypes' reads together, asked over lengths 0 to 12 of a
    model that holds 2 to 7: the answer is the n in 2..7 that the reads' lengths make most likely (the sum of the
    values the csv was written from; ties to the longer), and -1 when no read has a length."""
    comptime N_MAX = 7
    var model = HomopolymerModel.parse(_model_text(N_MAX, "\n"))
    seed(9)
    for trial in range(200):
        var lengths0 = List[Int]()
        var lengths1 = List[Int]()
        var reads0 = List[Int]()
        var reads1 = List[Int]()
        var strands = List[Int]()
        var around = Int(random_ui64(2, 7))
        for _ in range(Int(random_ui64(0, 5))):
            reads0.append(len(strands))
            strands.append(Int(random_ui64(0, 1)))
            lengths0.append(-1 if random_ui64(0, 5) == 0 else max(0, around + Int(random_ui64(0, 2)) - 1))
        for _ in range(Int(random_ui64(0, 5))):
            reads1.append(len(strands))
            strands.append(Int(random_ui64(0, 1)))
            lengths1.append(-1 if random_ui64(0, 5) == 0 else max(0, around + Int(random_ui64(0, 2)) - 1))
        var best = -1
        var best_total = -Float64.max
        for n in range(2, N_MAX + 1):
            var total = 0.0
            var any = False
            for k in range(len(reads0)):
                if lengths0[k] >= 0:
                    total += _db(strands[reads0[k]], n, min(lengths0[k], N_MAX + 1))
                    any = True
            for k in range(len(reads1)):
                if lengths1[k] >= 0:
                    total += _db(strands[reads1[k]], n, min(lengths1[k], N_MAX + 1))
                    any = True
            if any and total >= best_total:
                best_total = total
                best = n
        var score = 0.0
        var got = _best_shared_length(
            model,
            trial % 4,
            (FLANK_UNKNOWN, 1),
            (2, FLANK_UNKNOWN),
            lengths0,
            lengths1,
            strands,
            reads0,
            reads1,
            0,
            12,
            score,
        )
        assert_equal(got, best, String(t"trial {trial}"))
        if best >= 0:
            assert_true(abs(score - best_total) < 1e-9, String(t"trial {trial}: {score} for {best_total}"))
    # No length the model holds in the range asked, one read: no answer (not the last length asked).
    var score = 0.0
    var none = _best_shared_length(
        model, 0, (FLANK_UNKNOWN, 1), (2, FLANK_UNKNOWN), [9], List[Int](), [0], [0], List[Int](), 8, 12, score
    )
    assert_equal(none, -1)
    assert_equal(
        _best_shared_length(model, 0, (0, 1), (2, 3), List[Int](), [1], [1], List[Int](), [0], 0, 1, score), -1
    )


def test_two_lengths_need_two_reads_and_a_letter() raises:
    """Oracle: the reads as built. Each read is its haplotype's consensus, so it reports that consensus's run length
    (4 and 6) and, with two reads, two lengths (4 and 6) explain them better than one. One read with a length, or a run
    of a letter the model does not hold (N), gives -Float64.max: no evidence of two lengths."""
    var model = HomopolymerModel.parse(_model_text(12, "\n"))
    var aligner = Aligner(warm=False)
    for letter in ["A", "N"]:
        var made = List[List[UInt8]]()
        for run in [4, 6]:
            var hap = _bytes("CGTCGTACGC")
            for _ in range(run):
                hap.append(letter.as_bytes()[0])
            hap.extend(_bytes("GCTGACTGAC"))
            made.append(hap^)
        var seqs: List[List[UInt8]] = [made[0].copy(), made[1].copy()]
        var anchors: List[Int] = [BOTH, BOTH]
        var strands: List[Int] = [0, 0]
        var starts: List[Int] = [10, 10]
        for second in range(2):
            var groups = List[List[Int]]()
            groups.append([0])
            groups.append([1] if second == 1 else List[Int]())
            var aligned0 = _align_group_reads(aligner, made[0], seqs, groups[0], anchors)
            var aligned1 = _align_group_reads(aligner, made[1], seqs, groups[1], anchors)
            var shorter = 0
            var longer = 0
            var single = 0
            var said = List[List[Int]]()
            var gain = _two_lengths_from(
                made, starts, groups, aligned0, aligned1, seqs, strands, model, shorter, longer, single, said
            )
            assert_equal(len(said), 2)
            assert_true(said[0] == [4])
            if second == 1:
                assert_true(said[1] == [6])
            else:
                assert_equal(len(said[1]), 0)
            if letter == "A" and second == 1:
                assert_true(gain > 0.0, String(t"two lengths gain {gain}"))
                assert_equal(shorter, 4)
                assert_equal(longer, 6)
            else:
                assert_equal(gain, -Float64.max)
                assert_equal(single, -1)


def _sentinel_reads() -> List[List[UInt8]]:
    """Six reads of one sequence, the third holding a 0xFF byte (no letter: karan's end marker, which it refuses)."""
    seed(13)
    var truth = _random(120)
    var reads = List[List[UInt8]]()
    for k in range(6):
        var read = _mutated(truth, 0.03)
        if k == 2:
            read[40] = 0xFF
        reads.append(read^)
    return reads^


def test_a_byte_karan_refuses_raises_from_every_thread_count() raises:
    """Oracle: karan's contract (a 0xFE or 0xFF byte raises), and the same outcome whatever the thread count. A read
    holding such a byte makes a parallel worker fail; the caller then aligns that read itself and raises karan's
    error, as one thread does: in the reads' alignments to a consensus (`_align_group_reads`), in their placements
    (`_placed`), and in polishing (`polish`: the reads' paths)."""
    var reads = _sentinel_reads()
    var consensus = reads[0].copy()
    var members: List[Int] = [0, 1, 2, 3, 4, 5]
    var anchors = List[Int](length=6, fill=BOTH)
    var costs = alignment_costs(Scoring())
    for threads in [1, 4]:
        var aligner = Aligner(warm=False)
        var said = String()
        try:
            _ = _align_group_reads(aligner, consensus, reads, members, anchors, threads)
        except e:
            said = String(e)
        _says(said, SENTINEL)
        said = String()
        try:
            var made: List[List[UInt8]] = [consensus.copy()]
            var joined: List[Bool] = [True]
            _ = _placed(aligner, made^, joined^, reads, List[Int](length=6, fill=0), anchors, costs, threads)
        except e:
            said = String(e)
        _says(said, SENTINEL)
        said = String()
        try:
            _ = polish(consensus, reads, members, 5, threads=threads)
        except e:
            said = String(e)
        _says(said, SENTINEL)
    # Without the byte the same calls go through, and threads change nothing.
    reads[2][40] = UInt8(ord("A"))
    var aligner = Aligner(warm=False)
    var one = _align_group_reads(aligner, consensus, reads, members, anchors, 1)
    var four = _align_group_reads(aligner, consensus, reads, members, anchors, 4)
    for k in range(6):
        assert_equal(one[k].cigar, four[k].cigar)
        assert_equal(one[k].cost, distance(_text(consensus), _text(reads[k])))
    assert_true(polish(consensus, reads, members, 5) == polish(consensus, reads, members, 5, threads=4))


# ---------------------------------------------------------------------------------------------------------------------
# Guide order and placements


def test_guide_order_refuses_its_k_on_every_thread() raises:
    """Oracle: `_minimizer_keys`'s bound on k (1..31), at any thread count. Ten reads on four threads take the
    parallel extraction, whose workers fail on k = 40; the caller's own retry raises the same error one thread does.
    Within the bound the order is a permutation, and the same on one thread and four."""
    seed(17)
    var reads = List[List[UInt8]]()
    var truth = _random(200)
    for _ in range(10):
        reads.append(_mutated(truth, 0.05))
    for threads in [1, 4]:
        var said = String()
        try:
            _ = guide_order(reads, k=40, threads=threads)
        except e:
            said = String(e)
        _says(said, "guide order: k 40 past 1..31")
    var one = guide_order(reads, threads=1)
    assert_true(one == guide_order(reads, threads=4))
    var seen = List[Bool](length=10, fill=False)
    for r in one:
        assert_false(seen[r])
        seen[r] = True
    assert_equal(len(one), 10)


def test_a_letter_that_is_none_of_acgt_is_in_no_guide_key() raises:
    """Oracle: brute force over the read's 19-letter words. sporos seeds over U as over T; plegma's letters are A, C,
    G and T alone ("any other letter matches none"), so a minimizer over a U gives no key: every key of a read with
    a U in it is the 2-bit word of 19 letters of the read that are all of ACGT, the keys are sorted, and some
    minimizer did lie over the U (fewer keys than the same read with a T there)."""
    seed(21)
    var fewer = 0
    for trial in range(40):
        var read = _random(80)
        var with_t = read.copy()
        with_t[40] = UInt8(ord("T"))
        read[40] = UInt8(ord("U")) if trial % 2 == 0 else UInt8(ord("u"))
        var words = List[UInt64]()
        for start in range(len(read) - 18):
            var word = UInt64(0)
            var whole = True
            for i in range(19):
                var code = 0
                var found = False
                for x in range(4):
                    if read[start + i] == LETTERS.as_bytes()[x]:
                        code = x
                        found = True
                whole = whole and found
                word = (word << 2) | UInt64(code)
            if whole:
                words.append(word)
        var keys = _minimizer_keys(Span(read), 19, 10)
        for k in range(len(keys)):
            assert_true(keys[k] in words, String(t"trial {trial}: key {k} is no word of the read"))
            if k > 0:
                assert_true(keys[k - 1] <= keys[k])
        var all = _minimizer_keys(Span(with_t), 19, 10)
        assert_true(len(keys) <= len(all))
        fewer += Int(len(keys) < len(all))
    assert_true(fewer > 20, String(t"{fewer} of 40 reads lost a key to the U"))


def test_oriented_turns_spanning_reads_to_the_longest_ones_strand() raises:
    """Oracle: the reads turned by hand. Of eight spanning reads of one sequence, the first the longest, three are given
    reverse-complemented: `_oriented` turns exactly those back (the letters they had before), swaps their strands 0
    and 1 and leaves an unknown strand unknown; a one-sided read given reverse-complemented stays as given. With no
    spanning read there is no strand to turn to: nothing changes."""
    seed(19)
    var aligner = Aligner(warm=False)
    var truth = _random(300)
    var forward = List[List[UInt8]]()
    var given = List[List[UInt8]]()
    var anchors = List[Int]()
    var strands = List[Int]()
    var want_strands = List[Int]()
    var want_turned = List[Bool]()
    for k in range(9):
        var read = _mutated(truth, 0.03)
        if k == 0:
            read.extend(_random(40))
        var flip = k == 2 or k == 5 or k == 6 or k == 8
        var strand = STRAND_UNKNOWN if k == 5 else k % 2
        anchors.append(LEFT if k == 8 else BOTH)
        strands.append(strand)
        given.append(reverse_complement(read) if flip else read.copy())
        if k == 8:
            # One-sided: as given.
            forward.append(reverse_complement(read))
            want_strands.append(strand)
            want_turned.append(False)
        else:
            forward.append(read^)
            want_strands.append(1 - strand if flip and strand != STRAND_UNKNOWN else strand)
            want_turned.append(flip)
    var seqs = given.copy()
    var turned = _oriented(aligner, seqs, anchors, strands)
    assert_true(turned == want_turned)
    assert_true(seqs == forward)
    assert_true(strands == want_strands)
    # No strands given: the reads turn all the same.
    var again = given.copy()
    var none = List[Int]()
    assert_true(_oriented(aligner, again, anchors, none) == want_turned)
    assert_true(again == forward)
    assert_equal(len(none), 0)
    # No spanning read.
    var sides = given.copy()
    var side_anchors = List[Int](length=9, fill=RIGHT)
    side_anchors[0] = LEFT
    var side_strands = strands.copy()
    var unturned = _oriented(aligner, sides, side_anchors, side_strands)
    assert_true(unturned == List[Bool](length=9, fill=False))
    assert_true(sides == given)
    assert_true(side_strands == strands)


# ---------------------------------------------------------------------------------------------------------------------
# Consensus


def _stranded_truth(run: Int) -> List[UInt8]:
    """A fixed sequence with one run of `run` A's in it, between a C and a G."""
    seed(23)
    var left = _random(150)
    left.append(UInt8(ord("C")))
    var right = _random(150)
    right[0] = UInt8(ord("G"))
    var middle = List[UInt8](length=run, fill=UInt8(ord("A")))
    return _joined(left, middle, right)


def _most_likely(strands: List[Int], reported: Int, n_max: Int) -> Int:
    """The n the test model finds most likely when every read reports `reported`, each on its strand (an unknown
    strand: the two strands' probabilities halved); the shorter of two as likely."""
    var best = -1
    var best_total = -Float64.max
    var m = min(reported, n_max + 1)
    for n in range(2, n_max + 1):
        var total = 0.0
        for s in strands:
            if s == STRAND_UNKNOWN:
                total += 10.0 * log10(0.5 * (10.0 ** (_db(0, n, m) / 10.0) + 10.0 ** (_db(1, n, m) / 10.0)))
            else:
                total += _db(s, n, m)
        if total > best_total:
            best_total = total
            best = n
    return best


def _runs_set(seq: List[UInt8], strands: List[Int], n_max: Int) -> List[UInt8]:
    """`seq` with every run of 2 to `n_max` letters at the length the test model finds most likely when every read
    reports the run as `seq` has it: what the homopolymer stage must make of reads that all spell `seq`."""
    var x = _rle(seq)
    var out = List[UInt8]()
    for k in range(len(x.letters)):
        var length = x.lengths[k]
        if length >= 2 and length <= n_max:
            length = _most_likely(strands, length, n_max)
        for _ in range(length):
            out.append(x.letters[k])
    return out^


def test_consensus_keeps_each_reads_strand_through_inside_reads_and_turned_reads() raises:
    """Oracle: the model's own arithmetic on the strands the reads end up on (`_runs_set`: brute force over the csv's
    numbers, run by run). Nine reads spell one sequence; under the test model a read on strand 1 reports every run a
    letter shorter than it is, so on strand 1 they make every run of two or more a letter longer, on strand 0 or of
    unknown strand they leave the sequence as it is.
    (a) Reads anchored INSIDE, on strand 0, between the spanning ones on strand 1: left out with their strands, the
    spanning reads keep theirs.
    (b) Six of the nine given reverse-complemented with strand 0, three as the consensus runs with strand 1: with
    `strand`, `poa` turns the six, which puts them on strand 1 too; were their strands left as given, six reads on
    strand 0 would outvote three and leave the runs as they are."""
    comptime N_MAX = 9
    var model = HomopolymerModel.parse(_model_text(N_MAX, "\n"))
    var read = _stranded_truth(5)
    var truth = _runs_set(read, List[Int](length=9, fill=1), N_MAX)
    assert_true(len(truth) > len(read) + 20)
    assert_true(_runs_set(read, List[Int](length=9, fill=0), N_MAX) == read)
    assert_true(_runs_set(read, [0, 0, 0, 0, 0, 0, 1, 1, 1], N_MAX) == read)
    assert_true(_runs_set(read, List[Int](length=9, fill=STRAND_UNKNOWN), N_MAX) == read)
    var same = List[List[UInt8]](length=9, fill=read.copy())
    assert_true(consensus(same.copy(), homopolymers=model)[0] == read, "unknown strands")
    assert_true(consensus(same.copy(), strands=List[Int](length=9, fill=0), homopolymers=model)[0] == read, "strand 0")
    assert_true(consensus(same.copy(), strands=List[Int](length=9, fill=1), homopolymers=model)[0] == truth, "strand 1")

    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    var strands = List[Int]()
    # The INSIDE reads first and between: strands taken by the wrong index would put most spanning reads on strand 0.
    for _ in range(5):
        seqs.append(_slice(read, 100, 220))
        anchors.append(INSIDE)
        strands.append(0)
    for k in range(9):
        seqs.append(read.copy())
        anchors.append(BOTH)
        strands.append(1)
        if k % 4 == 0:
            seqs.append(_slice(read, 60, 200))
            anchors.append(INSIDE)
            strands.append(0)
    assert_true(_runs_set(read, [0, 0, 0, 0, 0, 1, 0, 1, 1], N_MAX) == read)
    var kept = consensus(seqs^, anchors, strands, homopolymers=model)
    assert_equal(len(kept), 1)
    assert_true(kept[0] == truth, String(t"(a) {len(kept[0])} letters for {len(truth)}"))

    var given = List[List[UInt8]]()
    var given_strands = List[Int]()
    for k in range(9):
        var turned = k >= 1 and k <= 6
        given.append(reverse_complement(read) if turned else read.copy())
        given_strands.append(0 if turned else 1)
    var options = ConsensusOptions()
    options.poa.strand = True
    options.poa.order = INPUT_ORDER
    for batch in [1, 4]:
        options.poa.batch_size = batch
        var made = consensus(given.copy(), strands=given_strands, options=options, homopolymers=model)
        assert_equal(len(made), 1)
        assert_true(made[0] == truth, String(t"(b) batch {batch}: {len(made[0])} letters for {len(truth)}"))


def test_consensus_batch_checks_its_lists_and_raises_a_locus_error() raises:
    """Oracle: `consensus` locus by locus. A batch is each locus's `consensus`, at one thread or four; no loci give no
    results; anchor or strand lists not one per locus raise; and a locus `consensus` refuses (an anchor that is none)
    raises that locus's error from a batch on four threads as on one, the worker's failure not lost."""
    seed(29)
    var loci = List[List[List[UInt8]]]()
    var anchors = List[List[Int]]()
    var strands = List[List[Int]]()
    for _ in range(5):
        var truth = _random(Int(random_ui64(150, 300)))
        var reads = List[List[UInt8]]()
        for _ in range(Int(random_ui64(3, 6))):
            reads.append(_mutated(truth, 0.04))
        anchors.append(List[Int](length=len(reads), fill=BOTH))
        strands.append(List[Int](length=len(reads), fill=STRAND_UNKNOWN))
        loci.append(reads^)
    var options = ConsensusOptions()
    var each = List[List[List[UInt8]]]()
    for k in range(5):
        each.append(consensus(loci[k].copy(), anchors[k], strands[k], options))
    for threads in [1, 4]:
        options.poa.threads = threads
        assert_true(consensus_batch(loci, anchors, strands, options) == each, String(t"{threads} threads"))
        assert_true(consensus_batch(loci, options=options) == each, String(t"{threads} threads, no lists"))
        assert_equal(len(consensus_batch(List[List[List[UInt8]]](), options=options)), 0)
        var said = String()
        try:
            _ = consensus_batch(loci, [anchors[0].copy(), anchors[1].copy(), anchors[2].copy()], options=options)
        except e:
            said = String(e)
        _says(said, "3 anchor lists for 5 loci")
        said = String()
        try:
            _ = consensus_batch(loci, anchors, [strands[0].copy()], options)
        except e:
            said = String(e)
        _says(said, "1 strand lists for 5 loci")
        var bad = anchors.copy()
        bad[3][1] = 7
        said = String()
        try:
            _ = consensus_batch(loci, bad, strands, options)
        except e:
            said = String(e)
        _says(said, "read 1: anchor 7 is not")
    options = ConsensusOptions()
    options.noise_run = -1
    var said = String()
    try:
        _ = consensus_batch(loci, options=options)
    except e:
        said = String(e)
    _says(said, "noise_run -1: must be 0 or more")


# ---------------------------------------------------------------------------------------------------------------------
# POA


def test_poa_options_name_the_value_they_refuse() raises:
    """Oracle: `PoaOptions`'s docstring. A negative score or gap cost, a first gap extension of 0, a two-piece gap
    whose second piece extends for more than its first, a band factor that is negative or no number, and a `min_cover`
    under 1 each raise, the message naming what; the defaults and an affine scoring pass."""
    var cases = List[Tuple[PoaOptions, String]]()
    var o = PoaOptions()
    o.scoring = Scoring(-1, 4, 4, 2, 24, 1)
    cases.append((o.copy(), String("scoring: match, mismatch and gap opens must be 0 or more")))
    o.scoring = Scoring(2, 4, 4, 0, 24, 1)
    cases.append((o.copy(), String("the first gap extension more than 0")))
    o.scoring = Scoring(2, 4, 4, 2, -24, 1)
    cases.append((o.copy(), String("scoring: match, mismatch and gap opens must be 0 or more")))
    o.scoring = Scoring(2, 4, 4, 1, 24, 2)
    cases.append((o.copy(), String("scoring: gap_extend1 must be at least gap_extend2")))
    o = PoaOptions()
    o.band_f = -0.5
    cases.append((o.copy(), String("band_f -0.5: must be 0 or more")))
    o.band_f = Float64.max * 2.0
    cases.append((o.copy(), String("band_f")))
    o = PoaOptions()
    o.min_cover = 0
    cases.append((o.copy(), String("min_cover 0: must be 1 or more")))
    for k in range(len(cases)):
        var said = String()
        try:
            cases[k][0].check()
        except e:
            said = String(e)
        _says(said, cases[k][1])
    PoaOptions().check()
    o = PoaOptions()
    o.scoring = Scoring(2, 4, 4, 2, 0, 0)
    o.check()
    # Two-piece gaps with equal extensions are allowed.
    o.scoring = Scoring(2, 4, 4, 2, 24, 2)
    o.check()


@fieldwise_init
struct _Built(Movable):
    var rows: List[String]
    var consensus: List[List[UInt8]]
    var foreign: List[Int]
    var reversed: List[Int]
    var anchors: List[Int]
    var names: List[String]


def _built(reads: List[List[UInt8]], anchors: List[Int], options: PoaOptions, var start: Graph) raises -> _Built:
    var names = _names(len(reads))
    var seqs = reads.copy()
    var made = poa(names, seqs, anchors, options, start^)
    return _Built(
        made.graph.msa(),
        made.consensus.copy(),
        made.foreign.copy(),
        made.reversed.copy(),
        made.anchors.copy(),
        made.graph.names.copy(),
    )


def _same_built(a: _Built, b: _Built, label: String) raises:
    assert_true(a.rows == b.rows, String(t"{label}: MSA differs"))
    assert_true(a.consensus == b.consensus, String(t"{label}: consensus differs"))
    assert_true(a.foreign == b.foreign, String(t"{label}: foreign differs"))
    assert_true(a.reversed == b.reversed, String(t"{label}: reversed differs"))
    assert_true(a.anchors == b.anchors, String(t"{label}: anchors differ"))
    assert_true(a.names == b.names, String(t"{label}: names differ"))


def test_tracing_changes_nothing_poa_makes() raises:
    """Oracle: the same call untraced, and the reads as built. `PLEGMA_TRACE=poa` only writes: the MSA, consensus,
    foreign reads, turned reads and anchors are those of the untraced call, for a set with a read given as spanning
    whose start is not the locus's (a right read then, and foreign), a left read of another copy (25% apart), and
    spanning reads given reverse-complemented (`strand`)."""
    seed(31)
    var truth = _random(700)
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    for _ in range(4):
        reads.append(_mutated(truth, 0.03))
        anchors.append(BOTH)
    # Read 4: given as spanning, its first 200 letters from elsewhere.
    var stray = _random(200)
    stray.extend(_mutated(_slice(truth, 200, 700), 0.03))
    reads.append(stray^)
    anchors.append(BOTH)
    for _ in range(3):
        reads.append(_mutated(_slice(truth, 0, 450), 0.03))
        anchors.append(LEFT)
    for _ in range(3):
        reads.append(_mutated(_slice(truth, 250, 700), 0.03))
        anchors.append(RIGHT)
    # Read 11: a left read of another copy.
    reads.append(_mutated(_slice(truth, 0, 450), 0.25))
    anchors.append(LEFT)
    var options = PoaOptions()
    _ = setenv("PLEGMA_TRACE", "")
    var quiet = _built(reads, anchors, options, Graph())
    _ = setenv("PLEGMA_TRACE", "poa")
    var traced = _built(reads, anchors, options, Graph())
    _ = setenv("PLEGMA_TRACE", "")
    _same_built(traced, quiet, "anchored reads")
    # Read 4 is a right read now, and with 200 letters of its own as far from the spanning reads as read 11.
    assert_equal(quiet.anchors[4], RIGHT)
    assert_true(quiet.foreign == [4, 11], String(t"{len(quiet.foreign)} foreign reads"))

    var turned = List[List[UInt8]]()
    for k in range(8):
        var read = _mutated(truth, 0.03)
        turned.append(reverse_complement(read) if k == 2 or k == 5 else read^)
    options.strand = True
    options.order = INPUT_ORDER
    var spanning = List[Int](length=8, fill=BOTH)
    var quiet_turned = _built(turned, spanning, options, Graph())
    _ = setenv("PLEGMA_TRACE", "all")
    var traced_turned = _built(turned, spanning, options, Graph())
    _ = setenv("PLEGMA_TRACE", "")
    _same_built(traced_turned, quiet_turned, "turned reads")
    assert_true(quiet_turned.reversed == [2, 5])
    assert_equal(quiet_turned.names[2], "r2_reverse_complement")


def test_a_right_side_that_cannot_be_aligned_raises_from_its_worker() raises:
    """Oracle: the kernel's contract (`no alignment reaches the graph's end` raises) and the one-thread run. Left and
    right reads with no spanning read build their sides on two workers when `threads` > 1. Under a scoring whose
    mismatch and gap open each pass half the kernel's sentinel, a right read with one substitution has no alignment
    ending at the graph's end: the worker's failure is raised by the caller, as on one thread; without the
    substitution the same reads build, the same at one thread and four."""
    seed(37)
    var truth = _random(400)
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    for k in range(3):
        reads.append(_slice(truth, 0, 280 + 10 * k))
        anchors.append(LEFT)
    for k in range(3):
        reads.append(_slice(truth, 90 + 10 * k, 400))
        anchors.append(RIGHT)
    var options = PoaOptions()
    options.seeded = False
    options.scoring = Scoring(2, 300_000_000, 300_000_000, 1, 0, 0)
    options.check()
    var want = _built(reads, anchors, options, Graph())
    assert_equal(len(want.consensus), 1)
    assert_true(want.consensus[0] == truth)
    options.threads = 4
    _same_built(_built(reads, anchors, options, Graph()), want, "4 threads")
    var bad = reads.copy()
    bad[4][150] = UInt8(ord("A")) if bad[4][150] != UInt8(ord("A")) else UInt8(ord("C"))
    for threads in [1, 2, 4]:
        options.threads = threads
        var said = String()
        try:
            _ = _built(bad, anchors, options, Graph())
        except e:
            said = String(e)
        _says(said, "no alignment reaches the graph's end")


def test_a_starting_row_of_gaps_changes_nothing() raises:
    """Oracle: the same POA from the MSA without that row. An MSA to start from may hold a row of gaps alone (a path
    with no nodes): spanning, left and right reads added to it give the rows, consensus and anchors they give when the
    row is not there (its own row all gaps), at one thread and four."""
    seed(41)
    var truth = _random(300)
    var rows: List[String] = [_text(truth), _text(truth), _text(truth)]
    var empty = String(unsafe_from_utf8=List[UInt8](length=300, fill=DASH))
    var with_empty: List[String] = [_text(truth), empty, _text(truth), _text(truth)]
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    for k in range(6):
        if k % 3 == 0:
            reads.append(_mutated(truth, 0.03))
            anchors.append(BOTH)
        elif k % 3 == 1:
            reads.append(_mutated(_slice(truth, 0, 200), 0.03))
            anchors.append(LEFT)
        else:
            reads.append(_mutated(_slice(truth, 120, 300), 0.03))
            anchors.append(RIGHT)
    for threads in [1, 4]:
        var options = PoaOptions()
        options.threads = threads
        var plain = _built(reads, anchors, options, Graph.from_msa(["a", "b", "c"], rows))
        var gapped = _built(reads, anchors, options, Graph.from_msa(["a", "e", "b", "c"], with_empty))
        assert_equal(len(gapped.rows), len(plain.rows) + 1)
        var width = plain.rows[0].byte_length()
        assert_true(gapped.rows[1] == String(unsafe_from_utf8=List[UInt8](length=width, fill=DASH)))
        var others = List[String]()
        for r in range(len(gapped.rows)):
            if r != 1:
                others.append(gapped.rows[r])
        assert_true(others == plain.rows, String(t"{threads} threads: rows"))
        assert_true(gapped.consensus == plain.consensus, String(t"{threads} threads: consensus"))
        assert_true(gapped.anchors == plain.anchors)
        assert_true(gapped.foreign == plain.foreign)


# ---------------------------------------------------------------------------------------------------------------------
# Polishing


comptime UNIT = "GATCCTGAAGTCATTGCGAC"
"""A repeat unit of 20 letters."""


def _array(without: Int) -> List[UInt8]:
    """Six copies of `UNIT` between two 4-letter flanks, each copy with letters of its own at four places, so that no
    12 letters come twice (the repeat mask leaves the array alone) while every copy is the next's but for two letters
    (a period of 20 polishing can edit by); `without`: that copy left out."""
    var out = _bytes("TGCA")
    for c in range(6):
        if c == without:
            continue
        var copy = _bytes(UNIT)
        copy[2] = LETTERS.as_bytes()[c % 4]
        copy[12] = LETTERS.as_bytes()[c % 4]
        copy[7] = LETTERS.as_bytes()[(c // 4) % 4]
        copy[17] = LETTERS.as_bytes()[(c // 4) % 4]
        out.extend(copy^)
    out.extend(_bytes("CTAG"))
    return out^


def _array_reads() -> List[List[UInt8]]:
    """Three reads without the array's first copy, three without its last."""
    var reads = List[List[UInt8]]()
    for k in range(6):
        reads.append(_array(0 if k < 3 else 5))
    return reads^


def test_a_round_that_does_not_lower_the_distance_is_taken_back() raises:
    """Oracle: karan's summed distance, and brute force over deletions of 20 letters. The consensus holds six copies of
    a 20-letter unit; three reads lack the first copy and three the last. Deleting either copy lowers the summed
    distance (the other three reads then shift by a copy, at a few substitutions) and the best such deletion leaves 36
    (searched here), but no two deletions of 20 letters leave less than the 120 the consensus starts at (searched
    here too): a round that takes both, 100 letters apart in one segment, must be taken back. So no number of rounds
    may leave more than the one before (after one round the two deletions stand unchecked by a next round), and the
    stage must end no worse than the one deletion (which one edit a round reaches)."""
    var start = _array(-1)
    var reads = _array_reads()
    var members: List[Int] = [0, 1, 2, 3, 4, 5]
    assert_equal(len(start), 128)
    assert_equal(_summed(start, reads), 120)
    var best = Int.max
    var best_two = Int.max
    for at in range(len(start) - 19):
        var shorter = _slice(start, 0, at)
        shorter.extend(_slice(start, at + 20, len(start)))
        best = min(best, _summed(shorter, reads))
        for next in range(at, len(shorter) - 19):
            var shortest = _slice(shorter, 0, next)
            shortest.extend(_slice(shorter, next + 20, len(shorter)))
            best_two = min(best_two, _summed(shortest, reads))
    assert_equal(best, 36)
    assert_true(best_two >= 120, String(t"two deletions leave {best_two}"))
    var last = 120
    for rounds in range(8):
        var out = polish(start, reads, members, rounds, likely_rounds=0)
        var total = _summed(out, reads)
        assert_true(total <= last, String(t"{rounds} rounds: {total} after {last}"))
        if rounds == 0:
            assert_true(out == start)
        last = total
    assert_true(last <= best, String(t"the edit stage ends at {last}, one deletion reaches {best}"))
    for threads in [2, 4]:
        var out = polish(start, reads, members, 8, likely_rounds=0, threads=threads)
        assert_equal(_summed(out, reads), last, String(t"{threads} threads"))


def test_tracing_changes_nothing_polish_makes() raises:
    """Oracle: the same call untraced. `PLEGMA_TRACE=polish` only writes: through a reverted round, the likelihood
    rounds and the homopolymer stage (a model loaded), the consensus is the untraced one."""
    var model = HomopolymerModel.parse(_model_text(9, "\n"))
    var start = _array(-1)
    var reads = _array_reads()
    var members: List[Int] = [0, 1, 2, 3, 4, 5]
    seed(43)
    var truth = _stranded_truth(6)
    var noisy = List[List[UInt8]]()
    var all = List[Int]()
    var strands = List[Int]()
    for k in range(8):
        noisy.append(_mutated(truth, 0.05))
        all.append(k)
        strands.append(k % 2)
    var draft = _mutated(truth, 0.08)
    _ = setenv("PLEGMA_TRACE", "")
    var quiet = List[List[UInt8]]()
    for rounds in [1, 2, 8]:
        quiet.append(polish(start, reads, members, rounds, homopolymers=model))
    quiet.append(polish(draft, noisy, all, 50, homopolymers=model, strands=strands))
    _ = setenv("PLEGMA_TRACE", "polish")
    var traced = List[List[UInt8]]()
    for rounds in [1, 2, 8]:
        traced.append(polish(start, reads, members, rounds, homopolymers=model))
    traced.append(polish(draft, noisy, all, 50, homopolymers=model, strands=strands))
    _ = setenv("PLEGMA_TRACE", "")
    assert_true(traced == quiet)
    # The noisy reads' polished consensus is nearer the truth than the draft was.
    assert_true(distance(_text(quiet[3]), _text(truth)) < distance(_text(draft), _text(truth)))


def test_polish_checks_strands_and_returns_a_consensus_no_read_polishes() raises:
    """Oracle: `polish`'s contract. Strands not one per sequence raise, naming the counts; with no members there is
    nothing to polish against and the consensus comes back as given, whatever the rounds."""
    var consensus = _bytes("ACGTTGCAACGT")
    var reads: List[List[UInt8]] = [_bytes("ACGTTGCACGT"), _bytes("ACGTGCAACGT")]
    var said = String()
    try:
        _ = polish(consensus, reads, [0, 1], 5, strands=[0])
    except e:
        said = String(e)
    _says(said, "polish: 1 strands for 2 sequences")
    assert_true(polish(consensus, reads, List[Int](), 50) == consensus)
    var model = HomopolymerModel.parse(_model_text(5, "\n"))
    assert_true(polish(consensus, reads, List[Int](), 50, homopolymers=model, strands=[0, 1]) == consensus)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
