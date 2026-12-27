from std.collections import Set
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_true, TestSuite

from karan import Aligner, Costs

from sporos import read_fasta

from plegma.ambig_dp import PGREALIGN_AMBIG_COST, align_two_piece_ambig, ambig_cost_from_scores
from plegma.cigar import GAP, pairing_from_cigar
from plegma.pins import Pins, _left_aligned, left_normalise_pairing, pinned_pairing, pins_in_context
from plegma.reference import (
    FRAG_INTERNAL,
    FRAG_LEFT,
    FRAG_RIGHT,
    _pairing_cost,
    _prune_detour_pins,
    asm5_costs,
    costs_from_scores,
    on_reference,
    on_reference_with_fragments,
    pgrealign_costs,
)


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


def _ungapped(row: List[UInt8]) -> List[UInt8]:
    var out = List[UInt8]()
    for x in row:
        if x != UInt8(ord("-")):
            out.append(x)
    return out^


def _array(
    left: List[UInt8],
    unit: List[UInt8],
    copies: Int,
    right: List[UInt8],
    rate: Float64,
) -> List[UInt8]:
    var out = left.copy()
    for _ in range(copies):
        out.extend(_mutated(unit, rate))
    out.extend(right.copy())
    return out^


def _gap_runs(a: List[UInt8], b: List[UInt8]) -> Int:
    """The runs of letters of `a` facing gaps in `b`, over the columns where either holds a letter."""
    var runs = 0
    var inside = False
    for c in range(len(a)):
        if a[c] == UInt8(ord("-")) and b[c] == UInt8(ord("-")):
            continue
        var gap = a[c] != UInt8(ord("-")) and b[c] == UInt8(ord("-"))
        if gap and not inside:
            runs += 1
        inside = gap
    return runs


def _long_change_places(rows: List[List[UInt8]], least: Int) -> Int:
    """The distinct columns where some row's insertion or deletion of `least` letters or more against `rows[0]`
    starts (an insertion: letters facing the reference's gaps)."""
    var gap = UInt8(ord("-"))
    var starts = Set[Int]()
    for k in range(1, len(rows)):
        var c = 0
        while c < len(rows[0]):
            var deleting = rows[0][c] != gap and rows[k][c] == gap
            var inserting = rows[0][c] == gap and rows[k][c] != gap
            if not deleting and not inserting:
                c += 1
                continue
            var end = c
            var letters = 0
            while end < len(rows[0]):
                if deleting and rows[0][end] != gap and rows[k][end] == gap:
                    letters += 1
                elif inserting and rows[0][end] == gap and rows[k][end] != gap:
                    letters += 1
                elif not (rows[0][end] == gap and rows[k][end] == gap):
                    break
                end += 1
            if letters >= least:
                starts.add(c * 2 + Int(inserting))
            c = end
    return len(starts)


def _b(text: StringSpan) -> List[UInt8]:
    return List[UInt8](text.as_bytes())


def test_on_reference_keeps_each_deletion_whole_against_the_reference() raises:
    seed(59)
    var left = _random(80)
    var right = _random(80)
    var unit = _random(23)
    var reference = _array(left, unit, 20, right, 0.0)
    var seqs = List[List[UInt8]]()
    seqs.append(reference.copy())
    # Sequences with copies deleted, and some with copies added: against the reference one deletion each.
    for copies in [14, 9, 20, 26, 24, 11, 14]:
        seqs.append(_array(left, unit, copies, right, 0.0))
    var rows = on_reference(seqs, Costs.two_piece(40, 78, 7, 162, 3))
    for k in range(len(seqs)):
        assert_true(_ungapped(rows[k]) == seqs[k])
        assert_equal(len(rows[k]), len(rows[0]))
    for k in range(1, len(seqs)):
        assert_true(_gap_runs(rows[0], rows[k]) <= 1)
    # The same sequence twice, the same row.
    assert_true(rows[1] == rows[7])
    # The copies inserted at one place take no more columns than the longest insertion there.
    var extra = len(rows[0]) - len(reference)
    assert_true(extra <= 6 * 23)


def test_on_reference_aligns_distant_sequences_at_the_fallback_costs() raises:
    seed(71)
    # Reads of one sequence at 12% error, about a quarter apart pairwise: past asm5's divergence, whose costs delete
    # and insert each again whole; the fallback costs align them letter by letter.
    var truth = _random(600)
    var seqs = List[List[UInt8]]()
    for _ in range(6):
        seqs.append(_mutated(truth, 0.12))
    var asm5 = Costs.two_piece(40, 78, 7, 162, 3)
    var plain = on_reference(seqs, asm5)
    var rows = on_reference(seqs, asm5, fallback=Costs.two_piece(24, 16, 12, 96, 5))
    for k in range(len(seqs)):
        assert_true(_ungapped(rows[k]) == seqs[k])
        assert_equal(len(rows[k]), len(rows[0]))
    assert_true(_long_change_places(plain, 50) > 0)
    assert_equal(_long_change_places(rows, 50), 0)
    assert_true(len(rows[0]) < len(plain[0]))
    # Alleles: one of six with a stretch of its own in place of the reference's keeps asm5's alignment.
    var left = _random(300)
    var right = _random(300)
    var alleles = List[List[UInt8]]()
    alleles.append(_array(left, _random(120), 1, right, 0.0))
    for _ in range(5):
        alleles.append(_mutated(alleles[0], 0.005))
    alleles.append(_array(left, _random(120), 1, right, 0.0))
    var kept = on_reference(alleles, asm5)
    var with_fallback = on_reference(alleles, asm5, fallback=Costs.two_piece(24, 16, 12, 96, 5))
    assert_true(_long_change_places(kept, 50) > 0)
    for k in range(len(alleles)):
        assert_true(with_fallback[k] == kept[k])


def test_pinned_alignment_spells_and_pins_identical_sequences_on_the_diagonal() raises:
    seed(73)
    var left = _random(1500)
    var right = _random(1500)
    var unit = _random(37)
    var reference = _array(_random(300), unit, 30, _random(300), 0.02)
    var found = pins_in_context(reference, reference, left, right)
    assert_true(len(found.r) > 0)
    for m in range(len(found.r)):
        assert_equal(found.r[m], found.q[m])
    # Copies added and removed: each pairing runs forward through both, every sequence spelled by its row.
    var seqs = List[List[UInt8]]()
    seqs.append(reference.copy())
    for copies in [22, 41, 30, 35]:
        seqs.append(_array(_random(300), unit, copies, _random(300), 0.02))
    var flanks = List[List[UInt8]]()
    flanks.append(left.copy())
    flanks.append(right.copy())
    var aligner = Aligner()
    for k in range(1, len(seqs)):
        var pairing = pinned_pairing(
            aligner,
            seqs[0],
            seqs[k],
            left,
            right,
            Costs.two_piece(40, 78, 7, 162, 3),
        )
        assert_equal(len(pairing), len(seqs[k]))
        var last = -1
        for j in range(len(pairing)):
            if pairing[j] >= 0:
                assert_true(pairing[j] > last)
                last = pairing[j]
    var rows = on_reference(seqs, Costs.two_piece(40, 78, 7, 162, 3), flanks=flanks)
    for k in range(len(seqs)):
        assert_true(_ungapped(rows[k]) == seqs[k])
        assert_equal(len(rows[k]), len(rows[0]))


def test_on_reference_rows_do_not_depend_on_the_threads() raises:
    seed(79)
    var left = _random(1500)
    var right = _random(1500)
    var unit = _random(29)
    var seqs = List[List[UInt8]]()
    seqs.append(_array(_random(200), unit, 25, _random(200), 0.02))
    for copies in [18, 25, 31, 22, 27, 12]:
        seqs.append(_array(_random(200), unit, copies, _random(200), 0.02))
    var flanks = List[List[UInt8]]()
    flanks.append(left.copy())
    flanks.append(right.copy())
    var asm5 = Costs.two_piece(40, 78, 7, 162, 3)
    var exact = on_reference(seqs, asm5)
    var pinned = on_reference(seqs, asm5, flanks=flanks)
    for threads in [2, 4]:
        assert_true(on_reference(seqs, asm5, threads=threads) == exact)
        assert_true(on_reference(seqs, asm5, threads=threads, flanks=flanks) == pinned)


def test_pinned_past_the_pins_reach_raises() raises:
    """Past 2^25 letters with the flanks the seeds' positions do not fit: pinning raises rather than leaving one
    exact alignment of the whole (some 2 GiB of DP)."""
    var long = List[UInt8](length=1 << 25, fill=UInt8(ord("A")))
    var flank = List[UInt8](length=100, fill=UInt8(ord("C")))
    var aligner = Aligner(warm=False)
    var costs = Costs.two_piece(40, 78, 7, 162, 3)
    var raised = False
    try:
        _ = pinned_pairing(aligner, long, long, flank, flank, costs)
    except e:
        raised = "2^25" in String(e)
    assert_true(raised)


def _cigar(reference_row: String, row: String) -> String:
    """The pair's alignment as M/I/D runs, from two MSA rows (columns gapped in both dropped)."""
    var ops = List[UInt8]()
    var a = reference_row.as_bytes()
    var b = row.as_bytes()
    for c in range(len(a)):
        var gap_a = a[c] == UInt8(ord("-"))
        var gap_b = b[c] == UInt8(ord("-"))
        if gap_a and gap_b:
            continue
        ops.append(UInt8(ord("I")) if gap_a else (UInt8(ord("D")) if gap_b else UInt8(ord("M"))))
    var out = String()
    var k = 0
    while k < len(ops):
        var e = k
        while e < len(ops) and ops[e] == ops[k]:
            e += 1
        out.write(e - k, chr(Int(ops[k])))
        k = e
    return out^


def test_pinned_gaps_shift_left_as_minimap2_writes_them() raises:
    """The two alleles of chr20:60,425,968 pinned between their flanks: minimap2 2.31 (-x asm5, dipcall's settings)
    writes the 78-letter deletion at the reference's letter 517 (2017M78D1965M over flank + sequence + flank, flanks
    1,500), shifted left through the matched run before it past the pin at 586 (mm_fix_cigar); aligned between the
    pins alone it sat at 586."""
    var given = read_fasta("tests/data/chr20_left_shift/alleles.fa")
    var flanking = read_fasta("tests/data/chr20_left_shift/flanks.fa")
    var seqs = List[List[UInt8]]()
    for r in range(len(given)):
        seqs.append(List[UInt8](given.seq(r)))
    var flanks = List[List[UInt8]]()
    for r in range(len(flanking)):
        flanks.append(List[UInt8](flanking.seq(r)))
    var rows = on_reference(seqs, Costs.two_piece(40, 78, 7, 162, 3), 1, None, flanks)
    assert_equal(
        _cigar(String(unsafe_from_utf8=rows[0]), String(unsafe_from_utf8=rows[1])),
        "517M78D465M",
    )


def test_left_aligned_shifts_each_gap_through_the_run_before_it() raises:
    """Mm_fix_cigar's first loop on a pairing: a deletion or an insertion between two matched runs moves left while
    the letters allow; one at the sequence's end only with a right flank after it; none before the first match.
    """
    var reference = _b("GATTTTC")
    # GATTT_C against GATTTTC: the deletion of the last T moves to the first.
    var deleted: List[Int] = [0, 1, 2, 3, 4, 6]
    assert_true(_left_aligned(deleted, reference, _b("GATTTC"), True) == [0, 1, 3, 4, 5, 6])
    # An inserted T after the run moves to the run's start.
    var query = _b("GATTTTTC")
    var inserted: List[Int] = [0, 1, 2, 3, 4, 5, -1, 6]
    assert_true(_left_aligned(inserted, reference, query, True) == [0, 1, -1, 2, 3, 4, 5, 6])
    # A deletion at the end: shifted only when the right flank follows.
    var tail: List[Int] = [0, 1, 2, 3, 4, 5]
    assert_true(_left_aligned(tail, reference, _b("GATTTT"), False) == [0, 1, 2, 3, 4, 5])
    var shifted: List[Int] = [0, 1, 2, 3, 4]
    assert_true(_left_aligned(shifted, _b("GATTTT"), _b("GATTT"), True) == [0, 1, 3, 4, 5])


def test_costs_from_scores_matches_presets_and_rejects_invalid() raises:
    assert_true(costs_from_scores(1, 19, 39, 3, 81, 1) == asm5_costs())
    assert_true(costs_from_scores(8, 16, 16, 8, 96, 1) == pgrealign_costs())
    var aff = costs_from_scores(2, 4, 6, 2)
    assert_equal(aff.mismatch, 6)
    assert_equal(aff.opening, 6)
    assert_equal(aff.extension, 3)
    assert_equal(aff.opening2, -1)
    var bad = False
    try:
        _ = costs_from_scores(2, 0, 4, 2)
    except:
        bad = True
    assert_true(bad)


def test_left_normalise_pairing_converges_including_trailing_gap() raises:
    var ref_seq = _b("GATTT")
    var qry_seq = _b("GATT")
    var trailing: List[Int] = [0, 1, 2, 3]
    var normed = left_normalise_pairing(trailing, ref_seq, qry_seq, allow_trailing=True)
    assert_true(normed == [0, 1, 3, 4])
    # Fixed point: second call changes nothing.
    assert_true(left_normalise_pairing(normed, ref_seq, qry_seq, allow_trailing=True) == normed)
    # Multi-pass shift through adjacent deletions/insertions.
    var r2 = _b("ACGTACACACGT")
    var q2 = _b("ACGTACGT")
    var raw2: List[Int] = [0, 1, 2, 3, 8, 9, 10, 11]
    var n2 = left_normalise_pairing(raw2, r2, q2, allow_trailing=True)
    assert_true(left_normalise_pairing(n2, r2, q2, allow_trailing=True) == n2)


def test_on_reference_with_fragments_exact_and_unplaced_and_determinism() raises:
    seed(91)
    var left = _random(80)
    var unit = _random(17)
    var right = _random(80)
    var a0 = _array(left, unit, 6, right, 0.0)
    var a1 = _array(left, unit, 9, right, 0.0)
    var a2 = _array(left, unit, 4, right, 0.0)
    var alleles: List[List[UInt8]] = [a0.copy(), a1.copy(), a2.copy()]
    # Exact left, right, internal fragments + unplaced left/internal/right fragments.
    var f_left_exact = List[UInt8]()
    for i in range(60):
        f_left_exact.append(a1[i])
    var f_right_exact = List[UInt8]()
    for i in range(len(a2) - 55, len(a2)):
        f_right_exact.append(a2[i])
    var f_mid_exact = List[UInt8]()
    for i in range(30, 120):
        f_mid_exact.append(a0[i])
    var f_left_unp = _mutated(f_left_exact, 0.03)
    var f_right_unp = _mutated(f_right_exact, 0.03)
    var f_mid_unp = _mutated(f_mid_exact, 0.03)
    var frags: List[List[UInt8]] = [
        f_left_exact.copy(),
        f_right_exact.copy(),
        f_mid_exact.copy(),
        f_left_unp.copy(),
        f_right_unp.copy(),
        f_mid_unp.copy(),
    ]
    var sides: List[Int] = [
        FRAG_LEFT,
        FRAG_RIGHT,
        FRAG_INTERNAL,
        FRAG_LEFT,
        FRAG_RIGHT,
        FRAG_INTERNAL,
    ]
    var costs = pgrealign_costs()
    var g1 = on_reference_with_fragments(alleles, frags, sides, costs, threads=1, fragment_global=True)
    var g4 = on_reference_with_fragments(alleles, frags, sides, costs, threads=4, fragment_global=True)
    assert_true(g1[0] == g4[0] and g1[1] == g4[1])
    var w = len(g1[0][0])
    for i in range(len(alleles)):
        assert_equal(len(g1[0][i]), w)
        assert_true(_ungapped(g1[0][i]) == alleles[i])
    for i in range(len(frags)):
        assert_equal(len(g1[1][i]), w)
        assert_true(_ungapped(g1[1][i]) == frags[i])
    # Semi-global fragment mode also preserves exact spelling and anchors without blowing up.
    var sg = on_reference_with_fragments(alleles, frags, sides, costs, threads=2, fragment_global=False)
    var ws = len(sg[0][0])
    for i in range(len(alleles)):
        assert_equal(len(sg[0][i]), ws)
        assert_true(_ungapped(sg[0][i]) == alleles[i])
    for i in range(len(frags)):
        assert_equal(len(sg[1][i]), ws)
        assert_true(_ungapped(sg[1][i]) == frags[i])


def test_max_exact_cells_auto_self_pin_is_deterministic_and_spells() raises:
    seed(101)
    var left = _random(1500)
    var right = _random(1500)
    var unit = _random(31)
    var seqs = List[List[UInt8]]()
    seqs.append(_array(left, unit, 30, right, 0.01))
    for copies in [22, 35, 28, 33]:
        seqs.append(_array(left, unit, copies, right, 0.01))
    var costs = pgrealign_costs()
    var r1 = on_reference(seqs, costs, threads=1, max_exact_cells=1_000_000)
    var r4 = on_reference(seqs, costs, threads=4, max_exact_cells=1_000_000)
    assert_true(r1 == r4)
    for k in range(len(seqs)):
        assert_true(_ungapped(r1[k]) == seqs[k])
        assert_equal(len(r1[k]), len(r1[0]))


def test_self_pinned_window_coalescing_recovers_indel() raises:
    seed(202)
    var left = _random(1200)
    var mid = _random(40)
    var right = _random(1200)
    var ref_seq = List[UInt8]()
    ref_seq.extend(left.copy())
    ref_seq.extend(mid.copy())
    ref_seq.extend(mid.copy())
    ref_seq.extend(right.copy())
    # Delete one copy of `mid` plus add a nearby SNP so self-pins land close to the indel.
    var alt_seq = List[UInt8]()
    alt_seq.extend(left^)
    alt_seq.extend(mid^)
    var right_mut = _mutated(right, 0.005)
    alt_seq.extend(right_mut^)
    var seqs: List[List[UInt8]] = [ref_seq.copy(), alt_seq.copy()]
    var costs = pgrealign_costs()
    var exact = on_reference(seqs, costs, threads=1, max_exact_cells=0)
    var coalesced = on_reference(seqs, costs, threads=2, max_exact_cells=1_000_000)
    assert_equal(len(coalesced[0]), len(exact[0]))
    for k in range(2):
        assert_true(_ungapped(coalesced[k]) == seqs[k])
        assert_true(coalesced[k] == exact[k])


def test_left_normalise_pairing_adjacent_opposite_indels() raises:
    # Case 1: _M -> _I -> _D where the insertion can shift left across a matching base, splitting I and D with M.
    # ref:   GCAT   (len 4)
    # query: GCAGT  (raw pairing: 0, 1, -1, 3 -> M2 I1 D1 M1? No: ref="GCAAT", query="GCAAT" with I before D)
    # ref="ACGT" (0:A 1:C 2:G 3:T), query="ACAT": raw pairing [0, 1, -1, 3] => M(A,C) I(A) D(G) M(T)
    # Wait: use ref="ACAGT" (len 5), query="ACAGT" where I('A') precedes D('G'): [0,1,-1,2,4]? No, ref pos 3 is 'G'.
    # ref="CACT" (0:C,1:A,2:C,3:T), query="CAAT": raw pairing [0, 1, -1, 3] (ops: M2, I1, D1, M1).
    # Before I: query[1]=='A', I is query[2]=='A' -> I shifts left by 1 giving pairing [0, -1, 1, 3] (ops: M1, I1, M1, D1, M1).
    var ref1 = List[UInt8]("CACT".as_bytes())
    var qry1 = List[UInt8]("CAAT".as_bytes())
    var raw1: List[Int] = [0, 1, -1, 3]
    var got1 = left_normalise_pairing(raw1, ref1, qry1, allow_trailing=True)
    var exp1: List[Int] = [0, -1, 1, 3]
    assert_true(got1 == exp1)
    # Case 2: multi-base _M -> _I -> _D shift left through a homopolymer run.
    # ref="CAAAT" (len 5), query="CAAAAT" (len 6) with I('A') and D('A')? No, ref="CAAACT" (len 6), query="CAAAAT" (len 6).
    var ref2 = List[UInt8]("CAAACT".as_bytes())
    var qry2 = List[UInt8]("CAAAAT".as_bytes())
    var raw2: List[Int] = [0, 1, 2, 3, -1, 5]
    var got2 = left_normalise_pairing(raw2, ref2, qry2, allow_trailing=True)
    var exp2: List[Int] = [0, -1, 1, 2, 3, 5]
    assert_true(got2 == exp2)



def test_ambig_n_neutral_scoring() raises:
    var flank_l = List[UInt8]("ACGTACGTACGTTTGCA".as_bytes())
    var mid_r = List[UInt8]()
    var mid_q = List[UInt8]()
    var letters = "ACGT".as_bytes()
    for i in range(60):
        mid_r.append(letters[i % 4])
        mid_q.append(UInt8(78))  # 'N'
    var flank_r = List[UInt8]("GGGCCCAAATTTACGTA".as_bytes())
    var ref_seq = List[UInt8]()
    var q_seq = List[UInt8]()
    ref_seq.extend(flank_l.copy())
    ref_seq.extend(mid_r.copy())
    ref_seq.extend(flank_r.copy())
    q_seq.extend(flank_l.copy())
    q_seq.extend(mid_q.copy())
    q_seq.extend(flank_r.copy())
    var seqs: List[List[UInt8]] = [ref_seq.copy(), q_seq.copy()]

    var costs2 = pgrealign_costs()
    assert_equal(ambig_cost_from_scores(8), PGREALIGN_AMBIG_COST)
    assert_equal(ambig_cost_from_scores(2), 2)
    assert_equal(ambig_cost_from_scores(1), 2)

    # Neutral N scoring aligns the 60-bp N run straight across the reference (width == len(ref)).
    var n1 = on_reference(seqs, costs2, threads=1, ambig_cost=PGREALIGN_AMBIG_COST)
    var n4 = on_reference(seqs, costs2, threads=4, ambig_cost=PGREALIGN_AMBIG_COST)
    assert_equal(len(n1[0]), len(ref_seq))
    assert_true(n1[0] == n4[0])
    assert_true(n1[1] == n4[1])

    # Default ambig_cost=-1 preserves karan's mismatch behavior (pushes N run into ins+del).
    var def_rows = on_reference(seqs, costs2, threads=1, ambig_cost=-1)
    assert_true(len(def_rows[0]) > len(ref_seq))

    # Also check 1-piece affine cost path in align_two_piece_ambig.
    var costs1 = Costs.affine(24, 16, 12)
    var p1 = align_two_piece_ambig(Span(ref_seq), Span(q_seq), costs1, PGREALIGN_AMBIG_COST)
    assert_true(Bool(p1))
    var paired = p1.value().copy()
    assert_equal(len(paired), len(q_seq))
    for j in range(len(q_seq)):
        assert_equal(paired[j], j)


def test_pairing_cost_matches_karan_distance() raises:
    seed(42)
    var ref_seq = _random(120)
    var q_seq = List[UInt8]()
    for i in range(120):
        if i >= 20 and i < 24:
            continue  # short deletion
        if i >= 60 and i < 85:
            continue  # long deletion (two-piece regime)
        if i == 10:
            var b = ref_seq[i]
            q_seq.append(UInt8(67) if b == UInt8(65) else UInt8(65))  # mismatch
        else:
            q_seq.append(ref_seq[i])
        if i == 40:
            q_seq.extend(List[UInt8]("ACGTACGTACGTACGTACGT".as_bytes()))  # 20-bp insertion
    var costs = pgrealign_costs()
    var aligner = Aligner(warm=False)
    var found = aligner.align(Span(ref_seq), Span(q_seq), costs)
    var pairing = pairing_from_cigar(found.cigar, len(q_seq))
    var got = _pairing_cost(Span(ref_seq), Span(q_seq), pairing, costs)
    assert_equal(got, found.cost)


def test_prune_detour_pins_recovers_tandem_repeat() raises:
    # Trigger 1: compensating diagonal detour (+100 then -100) drops only (1000, 1100), keeping (1500, 2000).
    var p_det = Pins()
    p_det.r = [500, 1000, 1500, 2000]
    p_det.q = [500, 1100, 1500, 2000]
    var out_det = _prune_detour_pins(p_det, 2500, 2500, 65_000_000, 600_000_000)
    assert_equal(len(out_det.r), 3)
    assert_equal(out_det.r[0], 500)
    assert_equal(out_det.r[1], 1500)
    assert_equal(out_det.r[2], 2000)

    # Downstream tiny indel (-8) separated by >2 kb of jump==0 exact anchors must NOT be swallowed.
    var p_run = Pins()
    p_run.r = [500, 1000, 1500, 2500, 3500, 4500, 5000]
    p_run.q = [500, 1100, 1500, 2500, 3500, 4500, 4992]
    var out_run = _prune_detour_pins(p_run, 5500, 5492, 200_000_000, 600_000_000)
    assert_equal(len(out_run.r), 6)
    assert_equal(out_run.r[0], 500)
    assert_equal(out_run.r[1], 1500)
    assert_equal(out_run.r[5], 5000)

    # Trigger 2: isolated <=1 kb repeat island flanked by two >=500 bp gaps must be pruned.
    var p_isl = Pins()
    p_isl.r = [500, 5000, 5400, 15000]
    p_isl.q = [500, 4200, 4600, 20000]
    var out_isl = _prune_detour_pins(p_isl, 16000, 21000, 50_000_000, 600_000_000)
    assert_equal(len(out_isl.r), 2)
    assert_equal(out_isl.r[0], 500)
    assert_equal(out_isl.r[1], 15000)

    # Clean SNP-only pins (zero jump) must never be pruned.
    var p_clean = Pins()
    p_clean.r = [500, 1000, 1500, 2000]
    p_clean.q = [500, 1000, 1500, 2000]
    var out_clean = _prune_detour_pins(p_clean, 2500, 2500, 50_000_000, 600_000_000)
    assert_equal(len(out_clean.r), 4)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
