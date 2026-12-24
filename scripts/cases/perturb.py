"""Deterministic stdlib-only perturbation engine for plegma read-set and sequence attacks."""

from __future__ import annotations

import random
import re
from typing import Any

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BASES = "ACGT"
_HP_RUN_RE = re.compile(r"([ACGT])\1+")
_ANCHOR_DEGRADES: dict[str, tuple[str, ...]] = {
    "both": ("left", "right", "inside"),
    "left": ("inside",),
    "right": ("inside",),
    "inside": ("inside",),
}
_ANCHOR_INT_TO_STR = {0: "both", 1: "left", 2: "right", 3: "inside"}

VALID_PERTURB_OPS: tuple[str, ...] = (
    "shuffle_order",
    "flip_strand",
    "downsample",
    "inject_empty",
    "hp_jitter",
    "drop_anchor",
    "inject_foreign",
    "truncate_reads",
)


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA string."""
    return seq.translate(_COMPLEMENT)[::-1]


def _normalize_anchor(anchor: str | int) -> str:
    if isinstance(anchor, int):
        return _ANCHOR_INT_TO_STR.get(anchor, "both")
    return anchor.lower()


def _random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(_BASES) for _ in range(max(0, length)))


def _jitter_sequence_hp(
    seq: str,
    rng: random.Random,
    rate: float = 0.5,
    min_run: int = 3,
    max_delta: int = 1,
) -> str:
    """Perturb homopolymer runs of length >= min_run by ±1..±max_delta bp."""
    if not seq or rate <= 0 or max_delta <= 0:
        return seq
    upper = seq.upper()
    out: list[str] = []
    pos = 0
    for m in _HP_RUN_RE.finditer(upper):
        start, end = m.span()
        out.append(seq[pos:start])
        run = m.group(0)
        base = run[0]
        rlen = len(run)
        if rlen >= min_run and rng.random() < rate:
            step = rng.randint(1, max_delta)
            delta = step if rng.random() < 0.5 else -step
            new_len = max(1, rlen + delta)
            out.append(base * new_len)
        else:
            out.append(seq[start:end])
        pos = end
    out.append(seq[pos:])
    return "".join(out)


def shuffle_order(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Randomly permute read order while keeping anchors and strands aligned."""
    idxs = list(range(len(reads)))
    rng.shuffle(idxs)
    new_reads = [reads[i] for i in idxs]
    new_anchors = [anchors[i] for i in idxs] if anchors is not None else None
    new_strands = [strands[i] for i in idxs] if strands is not None else None
    return new_reads, new_anchors, new_strands


def flip_strand(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    rate: float = 0.5,
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Reverse-complement reads with probability `rate` and flip their strand annotation."""
    new_reads: list[str] = []
    new_anchors: list[str] | None = [] if anchors is not None else None
    new_strands: list[int | None] | None = [] if strands is not None else None

    for i, seq in enumerate(reads):
        do_flip = rng.random() < rate
        new_reads.append(reverse_complement(seq) if do_flip else seq)
        if new_anchors is not None and anchors is not None:
            anc = _normalize_anchor(anchors[i])
            if do_flip:
                if anc == "left":
                    anc = "right"
                elif anc == "right":
                    anc = "left"
            new_anchors.append(anc)
        if new_strands is not None and strands is not None:
            st = strands[i]
            if do_flip and st in (0, 1):
                st = 1 - st
            new_strands.append(st)
    return new_reads, new_anchors, new_strands


def downsample(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    fraction: float = 0.30,
    min_reads: int = 1,
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Retain a random subset of reads of size ~fraction * len(reads)."""
    n = len(reads)
    if n == 0:
        return [], ([] if anchors is not None else None), ([] if strands is not None else None)
    frac = max(0.0, min(1.0, float(fraction)))
    keep_n = max(min(min_reads, n), int(round(n * frac)))
    idxs = sorted(rng.sample(range(n), keep_n))
    new_reads = [reads[i] for i in idxs]
    new_anchors = [anchors[i] for i in idxs] if anchors is not None else None
    new_strands = [strands[i] for i in idxs] if strands is not None else None
    return new_reads, new_anchors, new_strands


def inject_empty(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    fraction: float = 0.25,
    mode: str = "insert",
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Inject empty reads ("") targeting empty-read handling bugs.

    mode="insert": inserts extra empty reads so they make up ~fraction of the final set.
    mode="replace": replaces ~fraction of existing reads with "".
    """
    n = len(reads)
    frac = max(0.0, min(0.95, float(fraction)))
    if mode == "replace":
        new_reads = list(reads)
        new_anchors = list(anchors) if anchors is not None else None
        new_strands = list(strands) if strands is not None else None
        if n > 0:
            k = min(n, max(1 if frac > 0 else 0, int(round(n * frac))))
            for i in rng.sample(range(n), k):
                new_reads[i] = ""
        return new_reads, new_anchors, new_strands

    # Default: insert empty reads
    if frac <= 0.0:
        return (
            list(reads),
            list(anchors) if anchors is not None else None,
            list(strands) if strands is not None else None,
        )
    if n == 0:
        k = 1
    else:
        k = max(1, int(round(n * frac / (1.0 - frac))))

    new_reads = list(reads)
    new_anchors = list(anchors) if anchors is not None else None
    new_strands = list(strands) if strands is not None else None
    for _ in range(k):
        pos = rng.randint(0, len(new_reads))
        new_reads.insert(pos, "")
        if new_anchors is not None:
            new_anchors.insert(pos, "both")
        if new_strands is not None:
            new_strands.insert(pos, None)
    return new_reads, new_anchors, new_strands


def hp_jitter(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    rate: float = 0.5,
    min_run: int = 3,
    delta: int = 1,
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Apply ±1..±delta bp homopolymer length jitter to reads."""
    new_reads = [
        _jitter_sequence_hp(seq, rng, rate=rate, min_run=min_run, max_delta=delta)
        for seq in reads
    ]
    new_anchors = list(anchors) if anchors is not None else None
    new_strands = list(strands) if strands is not None else None
    return new_reads, new_anchors, new_strands


def drop_anchor(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    rate: float = 0.5,
    target: str | None = None,
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Degrade read anchors (e.g. BOTH -> LEFT/RIGHT/INSIDE)."""
    base_anchors = (
        [_normalize_anchor(a) for a in anchors]
        if anchors is not None
        else ["both"] * len(reads)
    )
    new_anchors: list[str] = []
    for anc in base_anchors:
        if rng.random() < rate:
            if target is not None:
                new_anchors.append(target.lower())
            else:
                choices = _ANCHOR_DEGRADES.get(anc, ("inside",))
                new_anchors.append(rng.choice(choices))
        else:
            new_anchors.append(anc)
    new_strands = list(strands) if strands is not None else None
    return list(reads), new_anchors, new_strands


def inject_foreign(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    count: int = 2,
    length: int | None = None,
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Inject unrelated random DNA sequences into the read set."""
    new_reads = list(reads)
    new_anchors = list(anchors) if anchors is not None else None
    new_strands = list(strands) if strands is not None else None
    default_len = max((len(r) for r in reads if r), default=40)
    seq_len = default_len if length is None else max(1, int(length))
    for _ in range(max(0, int(count))):
        pos = rng.randint(0, len(new_reads))
        new_reads.insert(pos, _random_dna(rng, seq_len))
        if new_anchors is not None:
            new_anchors.insert(pos, "both")
        if new_strands is not None:
            new_strands.insert(pos, None)
    return new_reads, new_anchors, new_strands


def truncate_reads(
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    rng: random.Random,
    rate: float = 0.5,
    keep_fraction: float = 0.6,
    side: str = "random",
    **_: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Truncate reads to a partial prefix or suffix of length ~keep_fraction."""
    frac = max(0.05, min(1.0, float(keep_fraction)))
    new_reads: list[str] = []
    for seq in reads:
        if seq and rng.random() < rate:
            keep = max(1, int(round(len(seq) * frac)))
            chosen = side
            if chosen == "random":
                chosen = "prefix" if rng.random() < 0.5 else "suffix"
            if chosen == "prefix":
                new_reads.append(seq[:keep])
            else:
                new_reads.append(seq[-keep:])
        else:
            new_reads.append(seq)
    new_anchors = list(anchors) if anchors is not None else None
    new_strands = list(strands) if strands is not None else None
    return new_reads, new_anchors, new_strands


_OPS = {
    "shuffle_order": shuffle_order,
    "flip_strand": flip_strand,
    "downsample": downsample,
    "inject_empty": inject_empty,
    "hp_jitter": hp_jitter,
    "drop_anchor": drop_anchor,
    "inject_foreign": inject_foreign,
    "truncate_reads": truncate_reads,
}


def apply_perturbation(
    reads: list[str],
    op: str,
    seed: int = 42,
    anchors: list[str] | None = None,
    strands: list[int | None] | None = None,
    **kwargs: Any,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Apply a single named perturbation deterministically using `seed`."""
    if op not in _OPS:
        raise ValueError(f"Unknown perturbation op {op!r}; expected one of {VALID_PERTURB_OPS}")
    rng = random.Random(seed)
    return _OPS[op](list(reads), anchors, strands, rng, **kwargs)


def apply_perturbations(
    reads: list[str],
    spec: list[dict[str, Any]],
    seed: int = 42,
    anchors: list[str] | None = None,
    strands: list[int | None] | None = None,
) -> tuple[list[str], list[str] | None, list[int | None] | None]:
    """Apply a sequence of perturbation specs deterministically using `seed`."""
    rng = random.Random(seed)
    cur_reads = list(reads)
    cur_anchors = list(anchors) if anchors is not None else None
    cur_strands = list(strands) if strands is not None else None
    for step in spec:
        op = step.get("op")
        if op not in _OPS:
            raise ValueError(
                f"Unknown perturbation op {op!r}; expected one of {VALID_PERTURB_OPS}"
            )
        kwargs = {k: v for k, v in step.items() if k != "op"}
        cur_reads, cur_anchors, cur_strands = _OPS[op](
            cur_reads, cur_anchors, cur_strands, rng, **kwargs
        )
    return cur_reads, cur_anchors, cur_strands
