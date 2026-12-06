"""Regression tests of what the second review found in the reference MSA: each failed at e7a04f3 and says in its
docstring what it shows."""

from std.testing import TestSuite, assert_true

from karan import Costs

from plegma.reference import on_reference


def _rng_seq(seed: UInt64, length: Int) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        s = s * 6364136223846793005 + 1442695040888963407
        out.append(ALPH.as_bytes()[Int((s >> 33) & 3)])
    return out^


def _one_substitution_apart(length: Int) raises -> List[List[UInt8]]:
    """The rows `on_reference` gives a sequence of `length` letters and its copy with one letter changed."""
    var a = _rng_seq(1, length)
    var b = a.copy()
    b[length // 2] = UInt8(ord("A")) if b[length // 2] != UInt8(ord("A")) else UInt8(ord("C"))
    var seqs: List[List[UInt8]] = [a.copy(), b.copy()]
    var rows = on_reference(seqs, Costs.two_piece(40, 78, 7, 162, 3))
    assert_true(rows[0] == a and rows[1] == b, "one substitution apart: no gap belongs in either row")
    return rows^


def test_an_exact_pair_of_161_800_letters_one_substitution_apart_aligns() raises:
    """`on_reference` without flanks raised for any pair whose two sequences held more than some 161,700 letters
    between them, however alike: two sequences of 80,800 letters one substitution apart aligned (cost 40, under a
    millisecond); of 80,900 karan refused them from their lengths alone, before it searched ("costs this dear may
    keep more than 2147483645 bytes of fronts for this pair"), and so a pinned window of 160 kb of reference against
    6 kb of sequence. karan a77801a caps the rings at `REFERENCE_MEMORY` as they grow and refuses only a pair that
    passes it. By construction each row is its sequence, no gap."""
    _ = _one_substitution_apart(80800)
    _ = _one_substitution_apart(80900)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
