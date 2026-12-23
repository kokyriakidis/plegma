"""Blocks of clustered_consensus, phased_consensus, their batch calls and the region rules that no other check ran
(experiments/validate/coverage.py at e7a04f3), each reached with an input whose outcome is known beforehand: reads
drawn from haplotypes written here, a CIGAR replayed letter by letter, the batch call against the single calls, one
thread against four, a reverse-complemented read against its forward twin. All pass on the current code; the inputs
that showed defects, fixed since, are in tests/test_clusters_bugs.mojo."""

from std.math import log10
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_raises, assert_true, TestSuite

from plegma.clustered import clustered_consensus, clustered_consensus_batch
from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import STRAND_UNKNOWN, HomopolymerModel
from plegma.kernel import BOTH, INSIDE, LEFT, RIGHT, Scoring
from plegma.phased import phased_consensus, phased_consensus_batch
from plegma.placement import Clustered
from plegma.region import RegionReads, _binomial_upper_tail, _codes, clustered_region, phased_region


# ---- simulation ----------------------------------------------------------------------------------------------------


def _random(length: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    var letters = "ACGT".as_bytes()
    for _ in range(length):
        out.append(letters[Int(random_ui64(0, 3))])
    return out^


def _mutated(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    var out = List[UInt8]()
    var letters = "ACGT".as_bytes()
    for c in seq:
        var r = Float64(random_ui64(0, 999_999)) / 1e6
        if r < rate / 3:
            out.append(letters[Int(random_ui64(0, 3))])
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c)
            out.append(letters[Int(random_ui64(0, 3))])
        else:
            out.append(c)
    return out^


def _snps(seq: List[UInt8], first: Int, every: Int) -> List[UInt8]:
    """`seq` with the letter at `first`, `first + every`, ... changed to the next of ACGT: another haplotype."""
    var out = seq.copy()
    var letters = "ACGT".as_bytes()
    var i = first
    while i < len(out):
        var code = 0
        for b in range(4):
            if letters[b] == out[i]:
                code = b
        out[i] = letters[(code + 1) % 4]
        i += every
    return out^


def _no_runs(length: Int) -> List[UInt8]:
    """Random letters of C, G and T, no two alike in a row: no run for a homopolymer model to judge."""
    var out = List[UInt8](capacity=length)
    var letters = "CGT".as_bytes()
    while len(out) < length:
        var c = letters[Int(random_ui64(0, 2))]
        if len(out) == 0 or out[len(out) - 1] != c:
            out.append(c)
    return out^


def _reversed(seq: List[UInt8]) -> List[UInt8]:
    """The reverse complement, written here (not the library's)."""
    var out = List[UInt8](capacity=len(seq))
    for k in range(len(seq)):
        var c = seq[len(seq) - 1 - k]
        if c == UInt8(ord("A")):
            out.append(UInt8(ord("T")))
        elif c == UInt8(ord("C")):
            out.append(UInt8(ord("G")))
        elif c == UInt8(ord("G")):
            out.append(UInt8(ord("C")))
        else:
            out.append(UInt8(ord("A")))
    return out^


def _unpinned() -> ConsensusOptions:
    var options = ConsensusOptions()
    options.poa.seeded = False
    return options^


def _exact_model(longest: Int) raises -> HomopolymerModel:
    """Every base and true length n 2 to `longest` read m long: n with 0.8, one off 0.07 each side, two off 0.02, any
    other m 1e-4; both strands alike."""
    var text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in range(2, longest + 1):
                for m in range(longest + 6):
                    var off = abs(m - n)
                    var p = 0.8 if off == 0 else (0.07 if off == 1 else (0.02 if off == 2 else 1e-4))
                    text.write(base, ",", strand, ",*,*,", n, ",", m, ",", 100, ",", p, ",", 10.0 * log10(p), "\n")
    return HomopolymerModel.parse(text)


def _one_short_model() raises -> HomopolymerModel:
    """capi/test_capi.cpp's toy model: true lengths 2 and 3; a read on strand 0 reports a run right 9 times in 10, a
    read on strand 1 one letter short."""
    var text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in range(2, 4):
                var peak = n if strand == 0 else n - 1
                for m in range(5):
                    var p = 0.9 if m == peak else 0.025
                    text.write(base, ",", strand, ",*,*,", n, ",", m, ",", 100, ",", p, ",", 10.0 * log10(p), "\n")
    return HomopolymerModel.parse(text)


# ---- oracles -------------------------------------------------------------------------------------------------------


def _edit(a: List[UInt8], b: List[UInt8]) -> Int:
    """Levenshtein distance, one row."""
    var row = List[Int](capacity=len(b) + 1)
    for j in range(len(b) + 1):
        row.append(j)
    for i in range(1, len(a) + 1):
        var diagonal = row[0]
        row[0] = i
        for j in range(1, len(b) + 1):
            var up = row[j]
            row[j] = min(min(row[j] + 1, row[j - 1] + 1), diagonal + Int(a[i - 1] != b[j - 1]))
            diagonal = up
    return row[len(b)]


def _gap(s: Scoring, k: Int) -> Int:
    """plegma.h's placement cost of a k-letter gap: twice the scores, min over the pieces of 2 open + k (2 extend +
    match); one piece unless both openings are positive."""
    var m = Int(s.match_score)
    var first = 2 * Int(s.open1) + k * (2 * Int(s.extend1) + m)
    if s.open1 > 0 and s.open2 > 0:
        return min(first, 2 * Int(s.open2) + k * (2 * Int(s.extend2) + m))
    return first


def _replayed(
    cigar: String, consensus: List[UInt8], letters: List[UInt8], c0: Int, r0: Int, s: Scoring
) raises -> Tuple[Int, Int, Int]:
    """The CIGAR replayed from consensus `c0` and read `r0`: each `=` equal letters and each `X` different (raises
    otherwise), and its cost from the scoring alone; (consensus end, read end, cost)."""
    var i = c0
    var j = r0
    var cost = 0
    var count = 0
    for c in cigar.as_bytes():
        if c >= UInt8(ord("0")) and c <= UInt8(ord("9")):
            count = count * 10 + Int(c - UInt8(ord("0")))
            continue
        if c == UInt8(ord("=")) or c == UInt8(ord("X")):
            for _ in range(count):
                if i >= len(consensus) or j >= len(letters) or (consensus[i] == letters[j]) != (c == UInt8(ord("="))):
                    raise Error(t"CIGAR {cigar} does not spell the read at consensus {i}, read {j}")
                if c == UInt8(ord("X")):
                    cost += 2 * (Int(s.mismatch) + Int(s.match_score))
                i += 1
                j += 1
        elif c == UInt8(ord("I")):
            cost += _gap(s, count)
            j += count
        elif c == UInt8(ord("D")):
            cost += _gap(s, count)
            i += count
        else:
            raise Error(t"CIGAR {cigar}: operation {c}")
        count = 0
    return (i, j, cost)


def _check_placements(got: Clustered, reads: List[List[UInt8]], anchors: List[Int], s: Scoring) raises:
    """Every read in exactly one cluster's members, that cluster its placement's; each CIGAR spelling its read whole
    (the reverse complement of a `reversed` one) against its consensus from the reported starts to the reported ends,
    at the cost the scoring gives that CIGAR; a spanning read over the whole consensus, a read anchored at one end
    from that end."""
    var n = len(reads)
    assert_equal(len(got.placements), n)
    assert_equal(len(got.members), len(got.consensus))
    assert_equal(len(got.joined), len(got.consensus))
    var seen = List[Int](length=n, fill=0)
    for k in range(len(got.members)):
        for i in range(len(got.members[k])):
            var r = got.members[k][i]
            seen[r] += 1
            assert_equal(got.placements[r].cluster, k)
            assert_true(i == 0 or got.members[k][i - 1] < r, "members out of input order")
    for r in range(n):
        assert_equal(seen[r], 1, String(t"read {r} in {seen[r]} clusters"))
        ref p = got.placements[r]
        ref cons = got.consensus[p.cluster]
        var letters = _reversed(reads[r]) if p.reversed else reads[r].copy()
        var ends = _replayed(p.cigar, cons, letters, p.consensus_start, p.read_start, s)
        assert_equal(ends[0], p.consensus_end, String(t"read {r}: consensus end"))
        assert_equal(ends[1], p.read_end, String(t"read {r}: read end"))
        assert_equal(p.cost, ends[2], String(t"read {r}: cost {p.cost}, its CIGAR costs {ends[2]}"))
        assert_equal(p.read_start, 0, String(t"read {r}: not placed from its first letter"))
        assert_equal(p.read_end, len(letters), String(t"read {r}: not placed to its last letter"))
        var anchor = anchors[r] if len(anchors) > 0 else BOTH
        if anchor == BOTH or anchor == LEFT:
            assert_equal(p.consensus_start, 0, String(t"read {r}: not from the consensus's start"))
        if anchor == BOTH or anchor == RIGHT:
            assert_equal(p.consensus_end, len(cons), String(t"read {r}: not to the consensus's end"))


def _same(a: Clustered, b: Clustered) -> Bool:
    """Two outcomes alike in every field."""
    if a.consensus != b.consensus or a.members != b.members or a.joined != b.joined:
        return False
    if len(a.placements) != len(b.placements):
        return False
    for r in range(len(a.placements)):
        ref p = a.placements[r]
        ref q = b.placements[r]
        if (
            p.cluster != q.cluster
            or p.cigar != q.cigar
            or p.cost != q.cost
            or p.consensus_start != q.consensus_start
            or p.consensus_end != q.consensus_end
            or p.read_start != q.read_start
            or p.read_end != q.read_end
            or p.margin != q.margin
            or p.reversed != q.reversed
        ):
            return False
    return True


def _cluster_of_truth(got: Clustered, truth: List[UInt8]) raises -> Int:
    """The one cluster whose consensus is `truth`."""
    var found = -1
    for k in range(len(got.consensus)):
        if got.consensus[k] == truth:
            assert_equal(found, -1, "two clusters with one consensus")
            found = k
    assert_true(found >= 0, "no cluster's consensus is the haplotype")
    return found


# ---- clustered_consensus -------------------------------------------------------------------------------------------


def test_clustered_reads_all_inside_build_as_spanning() raises:
    """Clustered.mojo:204-205. Every read INSIDE: all of them build as if spanning, so two haplotypes' reads still
    make two clusters, each consensus its haplotype; the reads are placed INFIX (their CIGARs replay)."""
    seed(401)
    var one = _random(300)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 25, 50)]
    var reads = List[List[UInt8]]()
    for k in range(14):
        reads.append(_mutated(truths[k % 2], 0.02))
    var anchors = List[Int](length=14, fill=INSIDE)
    var options = _unpinned()
    var got = clustered_consensus(reads.copy(), anchors, max_clusters=2, min_freq=0.25, options=options)
    assert_equal(len(got.consensus), 2)
    _check_placements(got, reads, anchors, options.poa.scoring)
    for h in range(2):
        var k = _cluster_of_truth(got, truths[h])
        for r in got.members[k]:
            assert_equal(r % 2, h, String(t"read {r} in haplotype {h}'s cluster"))
        assert_equal(len(got.members[k]), 7)


def test_a_cluster_dropped_in_a_moving_round_leaves_the_others() raises:
    """Clustered.mojo:330-333. Three haplotypes' spanning reads (4, 4, 3) split three ways; ten reads anchored at
    the left end, five of each of the first two haplotypes, raise the floor (0.25 of 21 telling reads: 6) past the
    third cluster's 3 reads. It is dropped in the first moving round and two stay: each consensus its haplotype
    exactly, and the third haplotype's reads with the haplotype they are fewer edits from."""
    seed(403)
    var base = _random(400)
    var truths: List[List[UInt8]] = [_snps(base, 10, 23), _snps(base, 17, 29), base.copy()]
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    var truth_of = List[Int]()
    for k in range(11):
        reads.append(truths[k % 3].copy())
        anchors.append(BOTH)
        truth_of.append(k % 3)
    for k in range(10):
        reads.append(List[UInt8](truths[k % 2][:300]))
        anchors.append(LEFT)
        truth_of.append(k % 2)
    var nearer = 0 if _edit(truths[2], truths[0]) < _edit(truths[2], truths[1]) else 1
    assert_true(_edit(truths[2], truths[0]) != _edit(truths[2], truths[1]))
    for threads in [1, 4]:
        var options = _unpinned()
        options.poa.threads = threads
        # Without the reads over the left end the three haplotypes are three clusters.
        var spanning = List[List[UInt8]]()
        for k in range(11):
            spanning.append(reads[k].copy())
        assert_equal(len(clustered_consensus(spanning^, max_clusters=3, min_freq=0.25, options=options).consensus), 3)
        var got = clustered_consensus(reads.copy(), anchors, max_clusters=3, min_freq=0.25, options=options)
        assert_equal(len(got.consensus), 2)
        _check_placements(got, reads, anchors, options.poa.scoring)
        for r in range(len(reads)):
            var mine = truth_of[r] if truth_of[r] < 2 else nearer
            assert_true(got.consensus[got.placements[r].cluster] == truths[mine], String(t"read {r}"))


def _runs_apart(mut one: List[UInt8], mut two: List[UInt8]):
    """Two haplotypes alike but for three runs of 6 letters in `one` that are 7 in `two`."""
    one = _random(100)
    two = one.copy()
    for part in range(3):
        var letter = "ACG".as_bytes()[part]
        var before = UInt8(ord("T"))
        one.append(before)
        two.append(before)
        for _ in range(6):
            one.append(letter)
            two.append(letter)
        two.append(letter)
        one.append(before)
        two.append(before)
        var more = _random(80)
        one.extend(more.copy())
        two.extend(more^)


def test_clusters_apart_by_single_letters_in_runs_are_one_without_a_model() raises:
    """Clustered.mojo:421. Two haplotypes apart only by one letter in each of three runs (6 and 7 long): the MSA
    splits their reads, and without a model the two clusters join, the runs `noise_run` (3) or longer; the consensus
    is the reads' majority. With `noise_run` past the runs (10), or 0, they stay two, each its haplotype."""
    seed(405)
    var one = List[UInt8]()
    var two = List[UInt8]()
    _runs_apart(one, two)
    var truths: List[List[UInt8]] = [one.copy(), two.copy()]
    var reads = List[List[UInt8]]()
    for k in range(12):
        reads.append(truths[0 if k % 12 in [0, 3, 5, 8, 10] else 1].copy())  # 5 of the first, 7 of the second
    for noise_run in [3, 6, 8, 10, 0]:
        var options = _unpinned()
        options.noise_run = noise_run
        var got = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=options)
        _check_placements(got, reads, List[Int](), options.poa.scoring)
        if noise_run >= 3 and noise_run <= 6:
            assert_equal(len(got.consensus), 1, String(t"noise_run {noise_run}"))
            assert_true(got.consensus[0] == two, "the consensus of 7 reads against 5")
        else:
            assert_equal(len(got.consensus), 2, String(t"noise_run {noise_run}"))
            for h in range(2):
                var k = _cluster_of_truth(got, truths[h])
                assert_equal(len(got.members[k]), 5 if h == 0 else 7)


def test_two_of_three_clusters_join_and_the_third_stays() raises:
    """Clustered.mojo:530, 541, 552, 557. Three groups of six reads: two apart by run lengths alone (which join) and a
    third apart by letters. Two clusters come out: the third haplotype's six reads with its consensus, untouched,
    and the twelve others, their consensus made again from all of them: one of the two run haplotypes. The same on
    four threads."""
    seed(407)
    var one = List[UInt8]()
    var two = List[UInt8]()
    _runs_apart(one, two)
    var third = _snps(one, 15, 41)
    var truths: List[List[UInt8]] = [one.copy(), two.copy(), third.copy()]
    var reads = List[List[UInt8]]()
    for k in range(18):
        reads.append(truths[k % 3].copy())
    var options = _unpinned()
    var got = clustered_consensus(reads.copy(), max_clusters=3, min_freq=0.2, options=options)
    assert_equal(len(got.consensus), 2)
    _check_placements(got, reads, List[Int](), options.poa.scoring)
    var apart = _cluster_of_truth(got, third)
    assert_equal(len(got.members[apart]), 6)
    for r in got.members[apart]:
        assert_equal(r % 3, 2)
    assert_true(got.consensus[1 - apart] == one or got.consensus[1 - apart] == two, "the joined clusters' consensus")
    assert_equal(len(got.members[1 - apart]), 12)
    assert_true(got.joined[0] and got.joined[1])
    options.poa.threads = 4
    assert_true(_same(got, clustered_consensus(reads.copy(), max_clusters=3, min_freq=0.2, options=options)))


def test_a_run_at_the_consensus_start_keeps_each_clusters_length_with_a_model() raises:
    """Clustered.mojo:485 and phased.mojo:527. Two haplotypes apart by letters and by a run at their very start (A4,
    A5): no read measures a run with no letter before it, so a model has nothing to judge and each haplotype keeps
    its own consensus's run. Both calls give the two haplotypes exactly."""
    seed(409)
    var tail = _no_runs(200)
    var truths = List[List[UInt8]]()
    for h in range(2):
        var hap = List[UInt8](length=4 + h, fill=UInt8(ord("A")))
        hap.extend(tail.copy() if h == 0 else _snps(tail, 30, 45))
        truths.append(hap^)
    var reads = List[List[UInt8]]()
    var haps = List[Int]()
    for k in range(12):
        reads.append(truths[k % 2].copy())
        haps.append(k % 2)
    var model = _exact_model(20)
    var options = _unpinned()
    var got = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=options, homopolymers=model)
    assert_equal(len(got.consensus), 2)
    _check_placements(got, reads, List[Int](), options.poa.scoring)
    for h in range(2):
        for r in got.members[_cluster_of_truth(got, truths[h])]:
            assert_equal(r % 2, h)
    var phased = phased_consensus(reads.copy(), haps, options=options, homopolymers=model)
    assert_true(phased.consensus[0] == truths[0] and phased.consensus[1] == truths[1], "phased: each haplotype's run")
    _check_placements(phased, reads, List[Int](), options.poa.scoring)


def test_one_letter_against_a_run_stays_one_letter_at_noise_run_2() raises:
    """Clustered.mojo:488, 490 and phased.mojo:537, 539. At `noise_run` 2 a place where one haplotype has T and the
    other TTT counts as a run they differ by. The model holds no length under 2, so its search would make the T two
    or three letters; the reads of that haplotype, all showing one letter, keep it one. Both calls give T and TTT
    exactly, whichever haplotype comes first. (The haplotypes are letters apart too: apart by this place alone the
    clusters join, tests/test_clusters_bugs.mojo.)."""
    seed(427)
    var left = _no_runs(100)
    var right = _no_runs(100)
    var truths = List[List[UInt8]]()
    for count in [1, 3]:
        var hap = left.copy()
        hap.append(UInt8(ord("A")))
        for _ in range(count):
            hap.append(UInt8(ord("T")))
        hap.append(UInt8(ord("A")))
        hap.extend(right.copy() if count == 1 else _snps(right, 20, 30))
        truths.append(hap^)
    var model = _exact_model(20)
    var options = _unpinned()
    options.noise_run = 2
    for first in range(2):
        var reads = List[List[UInt8]]()
        var haps = List[Int]()
        for k in range(12):
            reads.append(truths[(k + first) % 2].copy())
            haps.append(k % 2)
        var got = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=options, homopolymers=model)
        assert_equal(len(got.consensus), 2, String(t"clustered, first {first}"))
        for h in range(2):
            for r in got.members[_cluster_of_truth(got, truths[h])]:
                assert_equal((r + first) % 2, h)
        _check_placements(got, reads, List[Int](), options.poa.scoring)
        var phased = phased_consensus(reads.copy(), haps, options=options, homopolymers=model)
        assert_true(phased.consensus[0] == truths[first], String(t"phased, first {first}: haplotype 0"))
        assert_true(phased.consensus[1] == truths[1 - first], String(t"phased, first {first}: haplotype 1"))


def test_edge_read_sets() raises:
    """Around the blocks: one read; identical reads at max_clusters past their count; min_freq 0 and 1."""
    seed(411)
    var one = _random(200)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 20, 40)]
    var options = _unpinned()
    var single: List[List[UInt8]] = [one.copy()]
    var lone = clustered_consensus(single.copy(), max_clusters=5, min_freq=0.0, options=options)
    assert_equal(len(lone.consensus), 1)
    assert_true(lone.consensus[0] == one)
    _check_placements(lone, single, List[Int](), options.poa.scoring)
    var alike = List[List[UInt8]]()
    for _ in range(6):
        alike.append(one.copy())
    var same = clustered_consensus(alike.copy(), max_clusters=9, min_freq=0.0, options=options)
    assert_equal(len(same.consensus), 1)
    assert_true(same.consensus[0] == one)
    assert_equal(len(same.members[0]), 6)
    var reads = List[List[UInt8]]()
    for k in range(10):
        reads.append(truths[k % 2].copy())
    # Every cluster holding all the reads: one cluster. No floor: the two haplotypes, even at ten clusters allowed.
    var all = clustered_consensus(reads.copy(), max_clusters=2, min_freq=1.0, options=options)
    assert_equal(len(all.consensus), 1)
    assert_equal(len(all.members[0]), 10)
    for max_clusters in [2, 10, 15]:
        var two = clustered_consensus(reads.copy(), max_clusters=max_clusters, min_freq=0.0, options=options)
        assert_equal(len(two.consensus), 2, String(t"max_clusters {max_clusters}"))
        _check_placements(two, reads, List[Int](), options.poa.scoring)
        for h in range(2):
            for r in two.members[_cluster_of_truth(two, truths[h])]:
                assert_equal(r % 2, h)


def _noisy_set(
    s: Int,
    mut reads: List[List[UInt8]],
    mut anchors: List[Int],
    mut max_clusters: Int,
    mut min_freq: Float64,
):
    """Seed `s`'s read set: 20 to 50 noisy reads (2 to 12% errors) of 5 to 10 haplotypes a few edits apart, 60 to 150
    letters, up to a fifth anchored at one end; and the clusters allowed and their smallest share. A search over
    4,500 seeds kept the three whose fourth moving round drops a cluster (130, 2711, 4318)."""
    seed(s)
    var length = Int(random_ui64(60, 150))
    var haps = Int(random_ui64(5, 10))
    var truths = List[List[UInt8]]()
    truths.append(_random(length))
    var letters = "ACGT".as_bytes()
    for h in range(1, haps):
        var from_hap = truths[Int(random_ui64(0, UInt64(h - 1)))].copy()
        for _ in range(Int(random_ui64(1, 4))):
            var at = Int(random_ui64(0, UInt64(len(from_hap) - 1)))
            if random_ui64(0, 2) == 0:
                _ = from_hap.pop(at)
            else:
                from_hap[at] = letters[Int(random_ui64(0, 3))]
        truths.append(from_hap^)
    var n = Int(random_ui64(20, 50))
    var rate = Float64(random_ui64(20, 120)) / 1000.0
    var one_sided = Int(random_ui64(0, 20))
    for _ in range(n):
        var t = truths[Int(random_ui64(0, UInt64(haps - 1)))].copy()
        var anchor = BOTH
        if Int(random_ui64(0, 99)) < one_sided:
            var keep = Int(random_ui64(UInt64(length // 3), UInt64(length - 1)))
            if random_ui64(0, 1) == 0:
                anchor = LEFT
                var cut = List[UInt8](t[0:keep])
                t = cut^
            else:
                anchor = RIGHT
                var cut = List[UInt8](t[len(t) - keep :])
                t = cut^
        reads.append(_mutated(t, rate))
        anchors.append(anchor)
    max_clusters = Int(random_ui64(5, 8))
    min_freq = Float64(random_ui64(4, 15)) / 100.0


def _moving_cost(a: List[UInt8], b: List[UInt8]) -> Int:
    """The least global alignment cost of `a` and `b` at the moving rounds' costs as their docstring states them (a
    substitution 5, a gap of k letters 2 + k): Gotoh, one gap state per direction."""
    comptime BIG = Int.max // 4
    var w = len(b) + 1
    var h = List[Int](length=(len(a) + 1) * w, fill=BIG)
    var down = h.copy()
    var across = h.copy()
    h[0] = 0
    for i in range(len(a) + 1):
        for j in range(len(b) + 1):
            var at = i * w + j
            if i > 0:
                down[at] = min(down[at - w] + 1, h[at - w] + 3)
            if j > 0:
                across[at] = min(across[at - 1] + 1, h[at - 1] + 3)
            if i > 0 or j > 0:
                var best = min(down[at], across[at])
                if i > 0 and j > 0:
                    best = min(best, h[at - w - 1] + (0 if a[i - 1] == b[j - 1] else 5))
                h[at] = best
    return h[len(h) - 1]


def test_reads_of_a_cluster_dropped_in_the_last_round_join_their_nearest() raises:
    """Clustered.mojo:128-140, 349-354, 362-381, 389, 395-396. Three noisy read sets whose fourth (last) moving round
    leaves a cluster under the floor (6, 4 and 1 reads): no round is left to move its reads, so each joins the
    consensus it is cheapest against. Every read is placed once, its CIGAR replays; one thread and four agree (the
    reads are placed by workers on four, when two or more); and every spanning read sits in a cluster no dearer to
    it than any other, by a Gotoh DP written here."""
    for s in [130, 2711, 4318]:
        var reads = List[List[UInt8]]()
        var anchors = List[Int]()
        var max_clusters = 0
        var min_freq = 0.0
        _noisy_set(s, reads, anchors, max_clusters, min_freq)
        var options = _unpinned()
        var got = clustered_consensus(
            reads.copy(), anchors, max_clusters=max_clusters, min_freq=min_freq, options=options
        )
        assert_true(len(got.consensus) >= 2, String(t"seed {s}"))
        _check_placements(got, reads, anchors, options.poa.scoring)
        options.poa.threads = 4
        var parallel = clustered_consensus(
            reads.copy(), anchors, max_clusters=max_clusters, min_freq=min_freq, options=options
        )
        assert_true(_same(got, parallel), String(t"seed {s}: four threads give another outcome"))
        var dearer = 0
        for r in range(len(reads)):
            if anchors[r] != BOTH:
                continue
            var mine = _moving_cost(got.consensus[got.placements[r].cluster], reads[r])
            for k in range(len(got.consensus)):
                if _moving_cost(got.consensus[k], reads[r]) < mine:
                    dearer += 1
                    print(t"seed {s}: read {r} in cluster {got.placements[r].cluster} at {mine}, cluster {k} cheaper")
                    break
        assert_equal(dearer, 0, String(t"seed {s}: {dearer} spanning reads in a cluster dearer than another"))


# ---- strand --------------------------------------------------------------------------------------------------------


def test_strand_turns_reads_to_the_longest_spanning_reads_strand() raises:
    """`options.poa.strand` in clustered and phased: the reads of two haplotypes, some reverse-complemented, give
    what the reads all on the longest spanning read's strand give without it (clusters, CIGARs, costs), and
    `reversed` marks exactly the reads on the other strand to that read: whether the longest is given forward (the
    consensus sequences are the haplotypes) or reverse-complemented (their reverse complements)."""
    seed(413)
    var one = _random(300)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 25, 50)]
    var forward = List[List[UInt8]]()
    var haps = List[Int]()
    for k in range(14):
        forward.append(_mutated(truths[k % 2], 0.02))
        haps.append(k % 2 if k < 10 else -1)
    forward[5].extend(List[UInt8]("ACGTACGTAC".as_bytes()))  # the one longest read
    for r in range(14):
        assert_true(r == 5 or len(forward[r]) < len(forward[5]))
    for longest_reversed in [False, True]:
        var given = List[List[UInt8]]()
        var as_longest = List[List[UInt8]]()
        var turned = List[Bool]()
        for r in range(14):
            var is_reversed = r % 3 == 0 or (r == 5 and longest_reversed)
            given.append(_reversed(forward[r]) if is_reversed else forward[r].copy())
            as_longest.append(_reversed(forward[r]) if longest_reversed else forward[r].copy())
            turned.append(is_reversed != longest_reversed)
        for threads in [1, 4]:
            var plain = _unpinned()
            plain.poa.threads = threads
            var checked = plain.copy()
            checked.poa.strand = True
            var want = clustered_consensus(as_longest.copy(), max_clusters=2, min_freq=0.25, options=plain)
            var got = clustered_consensus(given.copy(), max_clusters=2, min_freq=0.25, options=checked)
            assert_equal(len(got.consensus), 2)
            _check_placements(got, given, List[Int](), plain.poa.scoring)
            for r in range(14):
                assert_equal(got.placements[r].reversed, turned[r], String(t"clustered: read {r}'s strand"))
                want.placements[r].reversed = turned[r]
                var truth = _reversed(truths[r % 2]) if longest_reversed else truths[r % 2].copy()
                assert_true(got.consensus[got.placements[r].cluster] == truth, String(t"clustered: read {r}"))
            assert_true(_same(got, want), "clustered: not what the reads on one strand give")
            var phased_want = phased_consensus(as_longest.copy(), haps, options=plain)
            var phased = phased_consensus(given.copy(), haps, options=checked)
            _check_placements(phased, given, List[Int](), plain.poa.scoring)
            for r in range(14):
                assert_equal(phased.placements[r].reversed, turned[r], String(t"phased: read {r}'s strand"))
                phased_want.placements[r].reversed = turned[r]
                if haps[r] >= 0:
                    assert_equal(phased.placements[r].cluster, haps[r])
            for h in range(2):
                var truth = _reversed(truths[h]) if longest_reversed else truths[h].copy()
                assert_true(phased.consensus[h] == truth, String(t"phased: haplotype {h}"))
            assert_true(_same(phased, phased_want), "phased: not what the reads on one strand give")


def test_strand_swaps_a_turned_reads_strand_for_the_model() raises:
    """A read turned under `options.poa.strand` is on the other strand for the homopolymer model. The toy model has
    strand 1 report a run one letter short: five reads of unknown strand and three reverse-complemented reads said
    to be on strand 0, all showing TT, are TTT only if the three count as strand 1 once turned (as the same reads
    given forward on strand 1 are); taken as strand 0 they would say TT."""
    seed(415)
    var truth = _no_runs(100)
    truth.extend(List[UInt8]("ATTTA".as_bytes()))
    truth.extend(_no_runs(100))
    var shorter = _no_runs(0)
    for i in range(len(truth)):
        if i != 101:
            shorter.append(truth[i])
    assert_equal(len(shorter), len(truth) - 1)
    var model = _one_short_model()
    var forward = List[List[UInt8]]()
    var given = List[List[UInt8]]()
    var forward_strands = List[Int]()
    var given_strands = List[Int]()
    for k in range(8):
        forward.append(shorter.copy())
        given.append(shorter.copy() if k < 5 else _reversed(shorter))
        forward_strands.append(STRAND_UNKNOWN if k < 5 else 1)
        given_strands.append(STRAND_UNKNOWN if k < 5 else 0)
    var plain = _unpinned()
    var checked = _unpinned()
    checked.poa.strand = True
    var labels = List[Int](length=8, fill=0)
    # The forward twins: strand 1 reads showing TT mean TTT; and without the model the reads' own TT stands.
    assert_true(
        clustered_consensus(forward.copy(), strands=forward_strands, options=plain, homopolymers=model).consensus[0]
        == truth
    )
    assert_true(clustered_consensus(forward.copy(), strands=forward_strands, options=plain).consensus[0] == shorter)
    var got = clustered_consensus(given.copy(), strands=given_strands, options=checked, homopolymers=model)
    assert_equal(len(got.consensus), 1)
    assert_true(got.consensus[0] == truth, "clustered: the turned reads' strand was not swapped")
    var phased = phased_consensus(given.copy(), labels, strands=given_strands, options=checked, homopolymers=model)
    assert_true(phased.consensus[0] == truth, "phased: the turned reads' strand was not swapped")
    for r in range(8):
        assert_equal(got.placements[r].reversed, r >= 5)
        assert_equal(phased.placements[r].reversed, r >= 5)


# ---- phased_consensus ----------------------------------------------------------------------------------------------


def test_phased_checks_the_label_count_and_values() raises:
    """Phased.mojo:397. A label list of another length than the reads is refused, the message naming both counts."""
    var reads: List[List[UInt8]] = [List[UInt8]("ACGTACGT".as_bytes()), List[UInt8]("ACGTACGT".as_bytes())]
    with assert_raises(contains="3 haplotypes for 2 sequences"):
        _ = phased_consensus(reads.copy(), [0, 1, 0])
    with assert_raises(contains="0 haplotypes for 2 sequences"):
        _ = phased_consensus(reads.copy(), List[Int]())
    with assert_raises(contains="read 1: haplotype 2"):
        _ = phased_consensus(reads.copy(), [0, 2])


def test_phased_haplotype_0_without_labels_is_its_unlabelled_reads() raises:
    """Phased.mojo:444. Reads labelled 1 alone (8, of one haplotype) and 5 unlabelled reads of the other: haplotype
    0 is made from the unlabelled reads, so consensus 1 is the labelled reads' haplotype and consensus 0 the
    other's; labelled reads sit on their label, the unlabelled ones on the cheaper consensus."""
    seed(417)
    var a = _random(400)
    var truths: List[List[UInt8]] = [_snps(a, 60, 110), a.copy()]
    var reads = List[List[UInt8]]()
    var labels = List[Int]()
    for k in range(13):
        reads.append(truths[1 if k < 8 else 0].copy())
        labels.append(1 if k < 8 else -1)
    var options = _unpinned()
    var got = phased_consensus(reads.copy(), labels, options=options)
    assert_equal(len(got.consensus), 2)
    assert_true(got.consensus[1] == truths[1], "haplotype 1: its labelled reads'")
    assert_true(got.consensus[0] == truths[0], "haplotype 0: the unlabelled reads'")
    _check_placements(got, reads, List[Int](), options.poa.scoring)
    for r in range(13):
        assert_equal(got.placements[r].cluster, 1 if r < 8 else 0)
        assert_equal(got.placements[r].cost, 0)
    # With no unlabelled read either, haplotype 0 has no read: it is haplotype 1's consensus (as haplotype 1 is
    # haplotype 0's when only 0 is labelled), not an empty sequence, and every read stays on its label.
    var only = List[List[UInt8]]()
    for _ in range(8):
        only.append(truths[1].copy())
    var alone = phased_consensus(only.copy(), List[Int](length=8, fill=1), options=options)
    assert_true(alone.consensus[0] == truths[1] and alone.consensus[1] == truths[1])
    assert_equal(len(alone.members[0]), 0)
    assert_equal(len(alone.members[1]), 8)
    var mirror = phased_consensus(only.copy(), List[Int](length=8, fill=0), options=options)
    assert_true(mirror.consensus[0] == truths[1] and mirror.consensus[1] == truths[1])
    assert_equal(len(mirror.members[0]), 8)


def test_a_failed_worker_raises_what_one_thread_raises() raises:
    """Clustered.mojo:281, 289, 659, 664 and phased.mojo:226, 231, 352, 357. A read holding byte 0xFF, which karan
    refuses, makes a worker's alignment fail: of a cluster's consensus (polishing on), of a moving round (polishing
    off), of a haplotype's consensus (a labelled read) and of the unlabelled reads' spelling (an unlabelled one,
    polishing off). The work is run again on the caller's thread and its error raised: on four threads the same
    message as on one."""
    seed(429)
    var one = _random(200)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 30, 60)]
    for polishing in [True, False]:
        for threads in [1, 4]:
            for bad in [3, 9]:  # read 3 is labelled, read 9 is not
                var reads = List[List[UInt8]]()
                var haps = List[Int]()
                for k in range(12):
                    reads.append(truths[k % 2].copy())
                    haps.append(k % 2 if k < 8 else -1)
                reads[bad][100] = 0xFF
                var options = _unpinned()
                options.poa.threads = threads
                if not polishing:
                    options.polish_rounds = 0
                    options.likely_rounds = 0
                with assert_raises(contains="0xFE or 0xFF byte"):
                    _ = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=options)
                with assert_raises(contains="0xFE or 0xFF byte"):
                    _ = phased_consensus(reads.copy(), haps, options=options)


# ---- the batch calls -----------------------------------------------------------------------------------------------


def _loci(
    mut seqs: List[List[List[UInt8]]],
    mut anchors: List[List[Int]],
    mut strands: List[List[Int]],
    mut haps: List[List[Int]],
):
    """Five loci: two haplotypes' reads of differing sizes, one with reads anchored at either end, one of a single
    read, and one with no reads."""
    for locus in range(5):
        var one = _random(150 + 60 * locus)
        var truths: List[List[UInt8]] = [one.copy(), _snps(one, 20, 37)]
        var reads = List[List[UInt8]]()
        var anchor_of = List[Int]()
        var strand_of = List[Int]()
        var labels = List[Int]()
        var count = 0 if locus == 2 else (1 if locus == 4 else 8 + 2 * locus)
        for k in range(count):
            var anchor = BOTH
            if locus == 1 and k >= 8:
                anchor = LEFT if k % 2 == 0 else RIGHT
            var whole = truths[k % 2].copy()
            var letters = whole.copy()
            if anchor == LEFT:
                letters = List[UInt8](whole[:120])
            elif anchor == RIGHT:
                letters = List[UInt8](whole[len(whole) - 120 :])
            reads.append(_mutated(letters, 0.01))
            anchor_of.append(anchor)
            strand_of.append(k % 3 if k % 3 < 2 else STRAND_UNKNOWN)
            labels.append(k % 2 if k % 5 != 4 else -1)
        seqs.append(reads^)
        anchors.append(anchor_of^)
        strands.append(strand_of^)
        haps.append(labels^)


def test_clustered_batch_is_the_single_calls() raises:
    """Clustered.mojo:733, 735, 740 and the batch itself: each locus's outcome is `clustered_consensus`'s of that
    locus alone (an empty locus and a one-read locus among them), on 1 thread, on 4 and on more threads than loci,
    with and without anchor and strand lists and a model; no loci give no outcomes; anchor or strand lists of
    another count than the loci are refused."""
    seed(419)
    var seqs = List[List[List[UInt8]]]()
    var anchors = List[List[Int]]()
    var strands = List[List[Int]]()
    var haps = List[List[Int]]()
    _loci(seqs, anchors, strands, haps)
    var model = _exact_model(12)
    for threads in [1, 4, 16]:
        var options = _unpinned()
        options.poa.threads = threads
        var single = _unpinned()
        var plain = clustered_consensus_batch(seqs, max_clusters=2, min_freq=0.25, options=options)
        var full = clustered_consensus_batch(seqs, anchors, strands, 2, 0.25, options, model)
        assert_equal(len(plain), 5)
        assert_equal(len(full), 5)
        for i in range(5):
            var one = clustered_consensus(seqs[i].copy(), max_clusters=2, min_freq=0.25, options=single)
            assert_true(_same(plain[i], one), String(t"locus {i}, {threads} threads"))
            var with_all = clustered_consensus(seqs[i].copy(), anchors[i], strands[i], 2, 0.25, single, model)
            assert_true(_same(full[i], with_all), String(t"locus {i}, {threads} threads, anchors, strands, model"))
            _check_placements(full[i], seqs[i], anchors[i], single.poa.scoring)
        # The locus with no reads: one empty consensus, as the single call gives it.
        assert_equal(len(full[2].consensus), 1)
        assert_equal(len(full[2].consensus[0]), 0)
        assert_equal(len(full[2].placements), 0)
        assert_equal(len(clustered_consensus_batch(List[List[List[UInt8]]](), options=options)), 0)
        var four_lists = anchors.copy()
        _ = four_lists.pop()
        with assert_raises(contains="4 anchor lists for 5 loci"):
            _ = clustered_consensus_batch(seqs, four_lists, options=options)
        with assert_raises(contains="4 strand lists for 5 loci"):
            _ = clustered_consensus_batch(seqs, anchors, four_lists, options=options)


def test_clustered_batch_raises_what_a_bad_locus_raises() raises:
    """Clustered.mojo:795, 801. One locus of a batch with an anchor too few: on four threads its worker fails, the
    locus is run again on the caller's thread and its error is raised, as on one thread and as the single call
    raises it."""
    seed(421)
    var seqs = List[List[List[UInt8]]]()
    var anchors = List[List[Int]]()
    var strands = List[List[Int]]()
    var haps = List[List[Int]]()
    _loci(seqs, anchors, strands, haps)
    _ = anchors[3].pop()
    for threads in [1, 4]:
        var options = _unpinned()
        options.poa.threads = threads
        with assert_raises(contains="13 anchors for 14 sequences"):
            _ = clustered_consensus_batch(seqs, anchors, options=options)
    anchors[3].append(7)
    var options = _unpinned()
    options.poa.threads = 4
    with assert_raises(contains="anchor 7"):
        _ = clustered_consensus_batch(seqs, anchors, options=options)


def test_phased_batch_is_the_single_calls() raises:
    """Phased.mojo:562, 564, 566, 571, 624, 630 and the batch itself: each locus's outcome is `phased_consensus`'s
    (threads 1, 4, 16; anchors, strands and a model given or not); no loci, no outcomes; label, anchor or strand
    lists of another count are refused; a locus with a label out of range raises its error on one thread and four."""
    seed(423)
    var seqs = List[List[List[UInt8]]]()
    var anchors = List[List[Int]]()
    var strands = List[List[Int]]()
    var haps = List[List[Int]]()
    _loci(seqs, anchors, strands, haps)
    var model = _exact_model(12)
    var none = List[List[Int]]()
    for threads in [1, 4, 16]:
        var options = _unpinned()
        options.poa.threads = threads
        var single = _unpinned()
        var plain = phased_consensus_batch(seqs, haps, options=options)
        var full = phased_consensus_batch(seqs, haps, anchors, strands, options, model)
        assert_equal(len(plain), 5)
        assert_equal(len(full), 5)
        for i in range(5):
            assert_true(
                _same(plain[i], phased_consensus(seqs[i].copy(), haps[i], options=single)),
                String(t"locus {i}, {threads} threads"),
            )
            assert_true(
                _same(full[i], phased_consensus(seqs[i].copy(), haps[i], anchors[i], strands[i], single, model)),
                String(t"locus {i}, {threads} threads, anchors, strands, model"),
            )
            _check_placements(full[i], seqs[i], anchors[i], single.poa.scoring)
            assert_equal(len(full[i].consensus), 2)
            for r in range(len(seqs[i])):
                if haps[i][r] >= 0:
                    assert_equal(full[i].placements[r].cluster, haps[i][r])
        assert_equal(len(phased_consensus_batch(List[List[List[UInt8]]](), none, options=options)), 0)
        var four_lists = haps.copy()
        _ = four_lists.pop()
        with assert_raises(contains="4 haplotype lists for 5 loci"):
            _ = phased_consensus_batch(seqs, four_lists, options=options)
        with assert_raises(contains="4 anchor lists for 5 loci"):
            _ = phased_consensus_batch(seqs, haps, four_lists, options=options)
        with assert_raises(contains="4 strand lists for 5 loci"):
            _ = phased_consensus_batch(seqs, haps, anchors, four_lists, options=options)
    haps[1][3] = 5
    for threads in [1, 4]:
        var options = _unpinned()
        options.poa.threads = threads
        with assert_raises(contains="read 3: haplotype 5 is not 0, 1 or -1"):
            _ = phased_consensus_batch(seqs, haps, options=options)


# ---- region rules --------------------------------------------------------------------------------------------------


def test_phased_region_makes_nothing_without_labelled_reads_or_past_the_length() raises:
    """Region.mojo:186. No read of the phase set labelled 1 or 2: nothing (no reads, no consensus), whatever
    unlabelled or other sets' reads there are. A labelled read of MAX_READ_SEGMENT (50,000) letters: nothing; the
    same region with that read a letter shorter makes both haplotypes."""
    seed(425)
    var one = _random(300)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 30, 60)]
    var reads = RegionReads()
    for k in range(6):
        reads.add(truths[k % 2].copy(), BOTH, True, 0, 0, 0, True)  # unlabelled
    for k in range(6):
        reads.add(truths[k % 2].copy(), BOTH, True, 0, 1 + k % 2, 9, True)  # another phase set's
    reads.add(truths[0].copy(), BOTH, True, 0, 3, 5, True)  # phase set 5, a label that is neither haplotype
    var scratch = ConsensusScratch()
    var got = phased_region(scratch, reads, 5, False, _unpinned(), HomopolymerModel())
    assert_equal(len(got.reads), 0)
    assert_equal(got.labelled, 0)
    assert_equal(len(got.clustered.consensus), 0)
    assert_equal(len(got.clustered.placements), 0)
    # Phase set 9 has them: the same reads make its two haplotypes.
    var nine = phased_region(scratch, reads, 9, False, _unpinned(), HomopolymerModel())
    assert_equal(nine.labelled, 6)
    assert_true(nine.clustered.consensus[0] == truths[0] and nine.clustered.consensus[1] == truths[1])
    for length in [49_999, 50_000]:
        var long = _random(length)
        var region = RegionReads()
        for k in range(4):
            region.add(long.copy(), BOTH, True, 0, 1 + k % 2, 5, True)
        var made = phased_region(scratch, region, 5, False, ConsensusOptions(), HomopolymerModel())
        if length == 50_000:
            assert_equal(len(made.reads), 0)
            assert_equal(len(made.clustered.consensus), 0)
        else:
            assert_equal(made.labelled, 4)
            assert_true(made.clustered.consensus[0] == long and made.clustered.consensus[1] == long)


def test_thin_rules_read_a_letter_that_is_not_acgt_as_no_letter() raises:
    """Region.mojo:141. tests/test_verify_clusters_region.mojo's thin-polish region with an N written into every read
    over the left end: N is a letter apart from each consensus alike, so each such read still fits the haplotype it
    was drawn from and the remade call is the two haplotypes, every read with its own. And the codes themselves, as
    `_code` states them: A, C, G, T upper case 0 to 3, anything else 4."""
    var coded: List[UInt8] = [0, 1, 2, 3, 4, 4, 4, 4, 4, 4, 4]
    assert_equal(_codes(List[UInt8]("ACGTNRacgt-".as_bytes())), coded)
    seed(305)
    var one = _random(600)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 10, 23)]
    var reads = RegionReads()
    for k in range(8):
        reads.add(_mutated(truths[k % 2], 0.005), BOTH, True, 0, 0, 0, True)
    for k in range(12):
        var flank = _mutated(List[UInt8](truths[k % 2][:400]), 0.005)
        flank[100 + 7 * k] = UInt8(ord("N"))
        reads.add(flank^, LEFT, False, 0, 0, 0, True)
    var scratch = ConsensusScratch()
    var got = clustered_region(scratch, reads, 2, 0.25, False, _unpinned(), HomopolymerModel())
    assert_equal(len(got.reads), 20, "the reads over the left end did not all join")
    assert_equal(len(got.clustered.placements), 20)
    for i in range(20):
        var r = got.reads[i]
        var mine = got.clustered.consensus[got.clustered.placements[i].cluster].copy()
        assert_true(mine == truths[(r - 8) % 2 if r >= 8 else r % 2], String(t"read {r}"))


def test_binomial_tail_at_the_ends_of_p() raises:
    """Region.mojo:512, 514. P(X >= k) at p 0 is 0 for any k past 0; at p 1 it is 1 for k up to n (X is n). No
    caller passes either (`_thin_stands` passes 1/2)."""
    for n in [1, 5, 40]:
        for k in range(1, n + 1):
            assert_equal(_binomial_upper_tail(k, n, 0.0), 0.0)
            assert_equal(_binomial_upper_tail(k, n, 1.0), 1.0)
        assert_equal(_binomial_upper_tail(0, n, 0.0), 1.0)
        assert_equal(_binomial_upper_tail(n + 1, n, 0.0), 0.0)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
