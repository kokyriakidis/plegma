"""Plegma's seeding, chaining and pinning stages dumped for `pins_parity.py` to diff against minimap2's own.

usage: pins_dump <cases.tsv>, each line `id <TAB> left <TAB> reference <TAB> right <TAB> query`. For each case, over
`left + reference + right` against `left + query + right`: `SD x q span flags` (`collect_anchors`, in its order),
`CN x q span` (`primary_chain`), `PN r q` (`pins`), and `CG` the pinned pairing (`pinned_pairing` at asm5's costs)
as a CIGAR over the flanks and the pair.
"""

from std.sys import argv

from karan import Aligner, Costs

from plegma.chain import primary_chain
from plegma.pins import pinned_pairing, pins
from plegma.seeds import collect_anchors


def _cigar(pairing: List[Int], ref_len: Int, left: Int, right: Int) -> String:
    var ops = List[UInt8]()
    var counts = List[Int]()

    def push(op: UInt8, n: Int) {mut ops, mut counts}:
        if n <= 0:
            return
        if len(ops) > 0 and ops[len(ops) - 1] == op:
            counts[len(counts) - 1] += n
        else:
            ops.append(op)
            counts.append(n)

    push(UInt8(ord("M")), left)
    var next_ref = 0
    for p in pairing:
        if p < 0:
            push(UInt8(ord("I")), 1)
            continue
        push(UInt8(ord("D")), p - next_ref)
        push(UInt8(ord("M")), 1)
        next_ref = p + 1
    push(UInt8(ord("D")), ref_len - next_ref)
    push(UInt8(ord("M")), right)
    var out = String()
    for k in range(len(ops)):
        out.write(counts[k], chr(Int(ops[k])))
    return out^


def main() raises:
    var costs = Costs.two_piece(40, 78, 7, 162, 3)
    var aligner = Aligner(warm=False)
    with open(argv()[1], "r") as f:
        for line in f.read().split("\n"):
            if line.byte_length() == 0:
                continue
            var parts = line.split("\t")
            var left = List[UInt8](parts[1].as_bytes())
            var reference = List[UInt8](parts[2].as_bytes())
            var right = List[UInt8](parts[3].as_bytes())
            var query = List[UInt8](parts[4].as_bytes())
            var whole_ref = left.copy()
            whole_ref.extend(reference.copy())
            whole_ref.extend(right.copy())
            var whole_query = left.copy()
            whole_query.extend(query.copy())
            whole_query.extend(right.copy())
            var out = String("C\t", parts[0], "\n")
            for a in collect_anchors(whole_ref, whole_query):
                out.write("SD\t", a.x, "\t", a.q, "\t", a.span, "\t", a.flags, "\n")
            for a in primary_chain(whole_ref, whole_query):
                out.write("CN\t", a.x, "\t", a.q, "\t", a.span, "\n")
            var found = pins(whole_ref, whole_query)
            for m in range(len(found.r)):
                out.write("PN\t", found.r[m], "\t", found.q[m], "\n")
            var pairing = pinned_pairing(aligner, reference, query, left, right, costs)
            out.write("CG\t", _cigar(pairing, len(reference), len(left), len(right)), "\n")
            print(out, end="")
