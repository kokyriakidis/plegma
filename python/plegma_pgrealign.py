"""Drop-in pgrealign integration adapter backed by in-process libplegma.so (`plegma.ref_msa_with_fragments`).

Provides:
  - `PlegmaAligner`: implements pgrealign's `Aligner` contract (`__call__`, `many`, context manager).
  - `realign_package`: drop-in replacement for `pgrealign.realign.realign_package` with medoid centre fallback,
    k-mer homology guard (`min_share`), IUPAC respelling, native fragment placement, and exact `msas.jsonl.gz` schema.
"""

from __future__ import annotations

import collections
import time
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import plegma

K = 15
HOMOLOGY_BP = 100
MEDOID_WORK = 1_000_000_000
SKETCH = 1000
_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
_MIX = 0x9E3779B97F4A7C15
_MASK64 = (1 << 64) - 1
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def kmer_counts(seq: str, k: int = K) -> collections.Counter:
    out: collections.Counter = collections.Counter()
    mask = (1 << (2 * k)) - 1
    code = 0
    valid = 0
    for c in seq.upper():
        v = _CODE.get(c)
        if v is None:
            code = 0
            valid = 0
            continue
        code = ((code << 2) | v) & mask
        valid += 1
        if valid >= k:
            out[code] += 1
    return out


def _sketch(counts: collections.Counter, size: int = SKETCH) -> List[int]:
    hashes: List[int] = []
    for code, n in counts.items():
        for j in range(1, n + 1):
            x = ((code << 20) ^ j) * _MIX & _MASK64
            x ^= x >> 29
            hashes.append(x * _MIX & _MASK64)
    hashes.sort()
    return hashes[:size]


def _sketch_distance(a: Sequence[int], b: Sequence[int], size: int = SKETCH) -> float:
    union = sorted(set(a) | set(b))[:size]
    if not union:
        return 1.0
    sa, sb = set(a), set(b)
    return 1.0 - sum(1 for h in union if h in sa and h in sb) / len(union)


def medoid_index(seqs: Sequence[str], weights: Sequence[int], k: int = K, counts=None) -> int:
    n = len(seqs)
    counts = [kmer_counts(s, k) for s in seqs] if counts is None else counts
    sizes = [sum(c.values()) for c in counts]
    distinct = sorted(len(c) for c in counts)
    work = sum(d * (n - 1 - i) for i, d in enumerate(distinct))
    sketches = [_sketch(c) for c in counts] if work > MEDOID_WORK else None
    dist = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if sketches is not None:
                d = _sketch_distance(sketches[i], sketches[j])
            else:
                a, b = counts[i], counts[j]
                inter = sum(min(a[x], b[x]) for x in a.keys() & b.keys())
                uni = sizes[i] + sizes[j] - inter
                d = 1.0 - (inter / uni if uni else 1.0)
            dist[i][j] = dist[j][i] = d
    cands = [i for i in range(n) if weights[i] > 0] or list(range(n))
    best = None
    for i in cands:
        d = sum(weights[j] * dist[i][j] for j in range(n) if i != j)
        if best is None or d < best[0]:
            best = (d, i)
    return best[1] if best is not None else 0


def kmer_share(a: collections.Counter, b: collections.Counter) -> Optional[float]:
    fewer = min(len(a), len(b))
    if not fewer:
        return None
    return len(a.keys() & b.keys()) / fewer


def check_homology(
    names: Sequence[str],
    weights: Sequence[int],
    counts: Sequence[collections.Counter],
    ci: int,
    seqs: Sequence[str],
    min_share: float,
    k: int = K,
) -> Optional[str]:
    """Returns a failure message if any positive-weight allele fails `min_share` against the centre."""
    if len(seqs[ci]) < HOMOLOGY_BP:
        return None
    low: List[Tuple[float, int]] = []
    for i, (w, c) in enumerate(zip(weights, counts)):
        if i != ci and w > 0 and len(seqs[i]) >= HOMOLOGY_BP:
            s = kmer_share(c, counts[ci])
            if s is not None and s < min_share:
                low.append((s, i))
    if not low:
        return None
    s, i = min(low)
    rc = kmer_share(kmer_counts(seqs[i].translate(_COMPLEMENT)[::-1], k), counts[ci]) or 0.0
    return (
        f"{len(low)} of {len(names)} alleles (weight {sum(weights[j] for _, j in low)}) share less than "
        f"{min_share:g} of their {k}-mers with the centre {names[ci]}; the least, {names[i]} "
        f"(weight {weights[i]}), shares {s:.3f}, and {rc:.3f} reverse-complemented"
    )


def _find_exact_fragment(frag: str, side: str, alleles: Sequence[str]) -> bool:
    if side == "left":
        return any(a.startswith(frag) for a in alleles)
    if side == "right":
        return any(a.endswith(frag) for a in alleles)
    return any(frag in a for a in alleles)


class PlegmaAligner:
    """Implements pgrealign's `Aligner` contract using in-process `libplegma.so` (no subprocesses or temp files)."""

    def __init__(
        self,
        *,
        preset: str = "pgrealign",
        scores=None,
        fallback: Optional[bool] = None,
        max_exact_cells: int = 100_000_000,
        max_memory: int = 0,
        threads: int = 1,
    ):
        self.preset = preset
        self.scores = scores
        self.fallback = fallback
        self.max_exact_cells = max_exact_cells
        self.max_memory = max_memory
        self.threads = threads

    def __enter__(self) -> "PlegmaAligner":
        return self

    def __exit__(self, *exc) -> bool:
        return False

    def __call__(self, seqs: Sequence[str], banded: bool = False, seeded: bool = False) -> List[str]:
        return plegma.ref_msa(
            seqs,
            preset=self.preset if self.scores is None else None,
            scores=self.scores,
            fallback=self.fallback,
            max_exact_cells=self.max_exact_cells,
            max_memory=self.max_memory,
            threads=self.threads,
        )

    def many(
        self, groups: Iterable[Sequence[str]], banded: bool = False, seeded: bool = False
    ) -> List[List[str]]:
        return [self(list(g), banded=banded, seeded=seeded) for g in groups]


def excess(pkg: dict, aid: str) -> float:
    """Share of haplotypes' bases in `pkg` beyond the length of allele `aid` (matches pgrealign.realign.excess)."""
    alleles = pkg.get("alleles", [])
    n = len(next(a["seq"] for a in alleles if a["id"] == aid))
    total = sum(int(a.get("weight", 1)) * len(a["seq"]) for a in alleles)
    if total <= 0:
        return 0.0
    return sum(int(a.get("weight", 1)) * max(0, len(a["seq"]) - n) for a in alleles) / total


def realign_package(
    pkg: dict,
    *,
    preset: str = "pgrealign",
    scores=None,
    fallback: Optional[bool] = None,
    flanks: Optional[Tuple[str, str]] = None,
    reference: Optional[Dict[str, str]] = None,
    flank_bp: int = 1500,
    centre: str = "ref",
    max_excess: Optional[float] = None,
    min_share: Optional[float] = 0.5,
    max_exact_cells: int = 100_000_000,
    max_memory: int = 0,
    threads: int = 1,
    fragment_global: bool = True,
) -> dict:
    """Drop-in replacement for `pgrealign.realign.realign_package` returning the exact `msas.jsonl.gz` schema."""
    if centre not in ("ref", "medoid", "longest"):
        raise ValueError(f"centre must be 'ref', 'medoid', or 'longest', not {centre!r}")
    t0 = time.perf_counter()
    res: dict = {"id": pkg["id"], "method": f"plegma_{preset}"}
    alleles = pkg.get("alleles", [])
    if not alleles:
        res.update(status="no_alleles", message="no spanning allele to align", seconds=0.0)
        return res
    try:
        names = [a["id"] for a in alleles]
        seqs = [a["seq"].upper() for a in alleles]
        weights = [int(a.get("weight", 1)) for a in alleles]
        frags = pkg.get("fragments", [])

        ci: Optional[int] = None
        if centre == "ref" and pkg.get("ref") is not None:
            ref_id = pkg["ref"]
            for i, a in enumerate(alleles):
                if a["id"] == ref_id and weights[i] > 0:
                    if max_excess is None or excess(pkg, ref_id) <= max_excess:
                        ci = i
                    break
        elif centre == "longest":
            cands = [i for i in range(len(alleles)) if weights[i] > 0] or list(range(len(alleles)))
            ci = max(cands, key=lambda i: (len(seqs[i]), weights[i], -i))
        counts = [kmer_counts(s) for s in seqs] if (ci is None or min_share) else None
        if ci is None:
            ci = medoid_index(seqs, weights, counts=counts)
        if min_share:
            why = check_homology(names, weights, counts, ci, seqs, min_share)
            if why is not None:
                res.update(status="not_homologous", message=why, seconds=round(time.perf_counter() - t0, 3))
                return res

        # Reorder so centre allele is at index 0.
        order = [ci] + [i for i in range(len(alleles)) if i != ci]
        ordered_seqs = [seqs[i] for i in order]
        frag_inputs = [(f["seq"].upper(), f["side"]) for f in frags]

        use_flanks = flanks
        if use_flanks is None and reference is not None and pkg.get("contig") in reference and pkg.get("ref_end"):
            contig_seq = reference[pkg["contig"]]
            s0 = int(pkg["ref_start"])
            e0 = int(pkg["ref_end"])
            use_flanks = (
                contig_seq[max(0, s0 - flank_bp) : s0].upper(),
                contig_seq[e0 : e0 + flank_bp].upper(),
            )

        a_rows, f_rows = plegma.ref_msa_with_fragments(
            ordered_seqs,
            frag_inputs,
            flanks=use_flanks,
            preset=preset if scores is None else None,
            scores=scores,
            fallback=fallback,
            fragment_global=fragment_global,
            max_exact_cells=max_exact_cells,
            max_memory=max_memory,
            threads=threads,
        )

        rows: Dict[str, str] = {}
        for pos, orig_idx in enumerate(order):
            rows[names[orig_idx]] = a_rows[pos]
        exact_cnt = 0
        aligned_cnt = 0
        for f_obj, (f_seq, f_side), f_row in zip(frags, frag_inputs, f_rows):
            rows[f_obj["id"]] = f_row
            if _find_exact_fragment(f_seq, f_side, seqs):
                exact_cnt += 1
            else:
                aligned_cnt += 1

        # Verify equal row width and exact ungapped respelling.
        width = len(next(iter(rows.values()), ""))
        for a_id, a_seq in zip(names, seqs):
            if len(rows[a_id]) != width or rows[a_id].replace("-", "") != a_seq:
                raise RuntimeError(f"row {a_id} failed round-trip validation")
        for f_obj, (f_seq, _) in zip(frags, frag_inputs):
            fid = f_obj["id"]
            if len(rows[fid]) != width or rows[fid].replace("-", "") != f_seq:
                raise RuntimeError(f"fragment row {fid} failed round-trip validation")

        res.update(
            status="ok",
            centre=names[ci],
            rows=rows,
            columns=width,
            fragments_exact=exact_cnt,
            fragments_aligned=aligned_cnt,
        )
    except Exception as exc:
        res.update(status="aligner_failed", message=f"{type(exc).__name__}: {exc}")
    res["seconds"] = round(time.perf_counter() - t0, 3)
    return res
