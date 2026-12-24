#!/usr/bin/env python3
"""Parallel perturbation red-teaming sweeper for plegma (stdlib-only, python3 -I safe)."""

from __future__ import annotations

import argparse
import json
import os
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
_PYTHON_DIR = _REPO_ROOT / "python"
if str(_PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(_PYTHON_DIR))

from scripts.cases.perturb import apply_perturbations, reverse_complement  # noqa: E402
from scripts.cases.schema import (  # noqa: E402
    discover_case_files,
    edit_distance,
    load_case_file,
)

VALID_BASES = frozenset("ACGTNacgtn")
VALID_MSA_CHARS = frozenset("ACGTNacgtn-")

SUPPORTED_KINDS: tuple[str, ...] = (
    "consensus",
    "poa",
    "ref",
    "clustered",
    "phased",
)

OUTCOMES: tuple[str, ...] = (
    "RESILIENT",
    "EXPECTED_EMPTY",
    "BOUNDED_DEGRADATION",
    "CRASH_OR_EMPTY",
    "SILENT_CORRUPTION",
)

DEFAULT_ATTACKS: list[tuple[str, list[dict[str, Any]]]] = [
    ("shuffle_order", [{"op": "shuffle_order"}]),
    ("flip_strand_50_strand_off", [{"op": "flip_strand", "rate": 0.50}]),
    ("flip_strand_50_strand_on", [{"op": "flip_strand", "rate": 0.50}]),
    ("downsample_30", [{"op": "downsample", "fraction": 0.30}]),
    ("downsample_15", [{"op": "downsample", "fraction": 0.15}]),
    ("inject_empty_25", [{"op": "inject_empty", "fraction": 0.25}]),
    ("inject_empty_50", [{"op": "inject_empty", "fraction": 0.50}]),
    ("inject_empty_60", [{"op": "inject_empty", "fraction": 0.60}]),
    ("hp_jitter_1", [{"op": "hp_jitter", "rate": 0.50, "min_run": 3, "delta": 1}]),
    ("hp_jitter_2", [{"op": "hp_jitter", "rate": 0.50, "min_run": 3, "delta": 2}]),
    ("drop_anchor_50", [{"op": "drop_anchor", "rate": 0.50}]),
    ("inject_foreign_2", [{"op": "inject_foreign", "count": 2}]),
    ("truncate_reads_50", [{"op": "truncate_reads", "rate": 0.50, "keep_fraction": 0.6}]),
]

# Option overrides applied for specific attacks (e.g. strand=False vs strand=True A/B).
ATTACK_OPTION_OVERRIDES: dict[str, dict[str, Any]] = {
    "flip_strand_50_strand_off": {"strand": False},
    "flip_strand_50_strand_on": {"strand": True},
}

# Paired attacks that intentionally share a perturbation seed offset for direct A/B comparison.
_PAIRED_SEED_BASE: dict[str, str] = {
    "flip_strand_50_strand_on": "flip_strand_50_strand_off",
}

# Phased consensus requires haplotypes aligned 1-to-1 with reads, so only
# length- and order-preserving ops apply to phased cases.
_PHASED_ALLOWED_OPS: frozenset[str] = frozenset(
    {"flip_strand", "hp_jitter", "drop_anchor", "truncate_reads"}
)

# Reference-anchored MSA does not take anchors or strand auto-orientation.
_REF_SKIPPED_ATTACKS: frozenset[str] = frozenset(
    {"drop_anchor_50", "flip_strand_50_strand_on"}
)

_ANCHOR_INT_TO_STR: dict[int, str] = {0: "both", 1: "left", 2: "right", 3: "inside"}


def _normalize_anchor(anchor: str | int) -> str:
    if isinstance(anchor, int):
        return _ANCHOR_INT_TO_STR.get(anchor, "both")
    return str(anchor).lower()


def spanning_empty_stats(
    reads: list[str],
    anchors: list[str | int] | None = None,
) -> tuple[int, int]:
    """Return `(empty_spanning_count, total_spanning_count)` over `BOTH`-anchored reads.

    When `anchors` is None, all reads are spanning (`BOTH`).
    """
    if not reads:
        return 0, 0
    if anchors is None:
        return sum(1 for r in reads if r == ""), len(reads)
    empty_both = 0
    total_both = 0
    for seq, anc in zip(reads, anchors):
        if _normalize_anchor(anc) == "both":
            total_both += 1
            if seq == "":
                empty_both += 1
    return empty_both, total_both


def is_empty_expected(
    reads: list[str],
    anchors: list[str | int] | None = None,
    *,
    kind: str = "consensus",
) -> bool:
    """Return True when an empty consensus (e.g. `[""]`) is mathematically expected.

    - In plegma consensus/POA, spanning (`BOTH`) empty reads vote directly for
      the empty path from start to end; strictly >50% empty spanning reads
      (`2 * empty_both > total_both`) makes an empty consensus `[""]` expected.
    - When `<= 50%` of spanning reads are empty (and non-empty anchored reads exist),
      empty output is NOT expected and must be flagged as `CRASH_OR_EMPTY`.
    - For single-consensus (`consensus`/`poa`), if `anchors` is given and zero
      anchored (`both`/`left`/`right`) non-empty reads remain (e.g. all `inside`),
      empty consensus `[""]` is expected.
    - For `ref` (reference-anchored MSA), empty output is only expected when all
      input sequences are empty.
    """
    if not reads or all(r == "" for r in reads):
        return True
    if kind == "ref":
        return False

    empty_both, total_both = spanning_empty_stats(reads, anchors)
    if total_both > 0:
        return empty_both * 2 > total_both

    if kind in ("consensus", "poa") and anchors is not None:
        has_anchored_nonempty = any(
            seq != "" and _normalize_anchor(anc) in ("both", "left", "right")
            for seq, anc in zip(reads, anchors)
        )
        if not has_anchored_nonempty:
            return True
    return False


def _has_invalid_bases(parts: list[str], *, allow_gaps: bool = False) -> bool:
    allowed = VALID_MSA_CHARS if allow_gaps else VALID_BASES
    for p in parts:
        if any(ch not in allowed for ch in p):
            return True
    return False


def _is_rc_equivalent(baseline: list[str], observed: list[str]) -> bool:
    """Return True if `observed` matches `baseline` up to reverse complementation."""
    if len(baseline) != len(observed):
        return False
    rc_obs = [reverse_complement(p) for p in observed]
    if rc_obs == baseline or list(reversed(rc_obs)) == baseline:
        return True
    if len(baseline) > 1:
        base_canon = sorted(min(p, reverse_complement(p)) for p in baseline)
        obs_canon = sorted(min(p, reverse_complement(p)) for p in observed)
        if base_canon == obs_canon:
            return True
    return False


def classify_attack(
    baseline: list[str],
    observed: list[str] | None,
    *,
    error: str | None = None,
    deterministic: bool = True,
    max_edit_ratio: float = 0.5,
    expected_empty: bool = False,
    allow_rc_match: bool = False,
    allow_gaps: bool = False,
) -> str:
    """Classify a perturbed plegma run into one of five red-team outcomes.

    - CRASH_OR_EMPTY: C API error/exception, None/zero-part output `[]`, or empty
      consensus `[""]` when `expected_empty` is False (<=50% spanning reads empty).
    - SILENT_CORRUPTION: non-deterministic output across 2 runs or invalid bases
      outside ACGTN (or ACGTN- when `allow_gaps=True`).
    - EXPECTED_EMPTY: deterministic empty consensus `[""]` (non-empty list of
      empty strings) when `expected_empty` is True (>50% spanning reads empty).
    - RESILIENT: exact match to baseline (or RC-equivalent when `allow_rc_match=True`).
    - BOUNDED_DEGRADATION: changed output, valid bases, deterministic.
    """
    if error is not None or observed is None:
        return "CRASH_OR_EMPTY"
    if not deterministic:
        return "SILENT_CORRUPTION"
    if _has_invalid_bases(observed, allow_gaps=allow_gaps):
        return "SILENT_CORRUPTION"
    if len(observed) == 0:
        return "CRASH_OR_EMPTY"
    if all(p == "" for p in observed):
        return "EXPECTED_EMPTY" if expected_empty else "CRASH_OR_EMPTY"
    if observed == baseline:
        return "RESILIENT"
    if allow_rc_match and _is_rc_equivalent(baseline, observed):
        return "RESILIENT"
    base_str = "|".join(baseline)
    obs_str = "|".join(observed)
    denom = max(1, len(base_str))
    _ = edit_distance(base_str, obs_str) / float(denom)
    return "BOUNDED_DEGRADATION"


def _load_plegma_module(lib_path: Path | None = None):
    if lib_path is not None:
        os.environ["PLEGMA_LIBRARY"] = str(lib_path)
    import plegma  # type: ignore

    return plegma


def _load_model_cached(
    plegma_mod: Any,
    model_path: str | None,
    model_cache: dict[str, Any] | None,
    model_lock: threading.Lock | None,
) -> Any:
    if not model_path:
        return None
    mp = Path(model_path)
    if not mp.is_absolute():
        mp = _REPO_ROOT / mp
    key = str(mp)
    if model_cache is None:
        return plegma_mod.Model.load(key)
    if model_lock is not None:
        with model_lock:
            if key not in model_cache:
                model_cache[key] = plegma_mod.Model.load(key)
            return model_cache[key]
    if key not in model_cache:
        model_cache[key] = plegma_mod.Model.load(key)
    return model_cache[key]


def _run_target(
    plegma_mod: Any,
    reads: list[str],
    anchors: list[str | int] | None,
    strands: list[int | None] | None,
    options: dict[str, Any] | None = None,
    *,
    kind: str = "consensus",
    flanks: list[str] | tuple[str, str] | None = None,
    haplotypes: list[int | None] | None = None,
    model_cache: dict[str, Any] | None = None,
    model_lock: threading.Lock | None = None,
) -> list[str]:
    opts = dict(options or {})
    opts.pop("backend", None)
    model_path = opts.pop("homopolymer_model", None)
    max_clusters = opts.pop("max_clusters", 2)
    min_freq = opts.pop("min_freq", 0.25)
    opts.pop("output_mode", None)
    opts.pop("include_consensus", None)

    model = _load_model_cached(plegma_mod, model_path, model_cache, model_lock)

    if kind in ("consensus", "poa"):
        return list(
            plegma_mod.consensus(
                reads, anchors=anchors, strands=strands, model=model, **opts
            )
        )
    if kind == "clustered":
        res = plegma_mod.clustered_consensus(
            reads,
            anchors=anchors,
            strands=strands,
            model=model,
            max_clusters=max_clusters,
            min_freq=min_freq,
            **opts,
        )
        return list(res.consensus)
    if kind == "phased":
        res = plegma_mod.phased_consensus(
            reads,
            haplotypes,
            anchors=anchors,
            strands=strands,
            model=model,
            **opts,
        )
        return list(res.consensus)
    if kind == "ref":
        return list(plegma_mod.ref_msa(reads, flanks=flanks, **opts))
    raise ValueError(f"Unsupported red-team kind: {kind!r}")


def _attacks_for_kind(
    kind: str,
    selected_attacks: set[str] | None = None,
) -> list[tuple[str, list[dict[str, Any]], int]]:
    """Return `(attack_name, spec, seed_offset)` list applicable to `kind`."""
    idx_by_name = {name: i for i, (name, _) in enumerate(DEFAULT_ATTACKS)}
    chosen: list[tuple[str, list[dict[str, Any]], int]] = []
    for idx, (atk_name, spec) in enumerate(DEFAULT_ATTACKS):
        if selected_attacks is not None and atk_name not in selected_attacks:
            continue
        if kind == "phased":
            if any(step.get("op") not in _PHASED_ALLOWED_OPS for step in spec):
                continue
        elif kind == "ref":
            if atk_name in _REF_SKIPPED_ATTACKS:
                continue
        base_name = _PAIRED_SEED_BASE.get(atk_name)
        seed_offset = idx_by_name[base_name] if base_name in idx_by_name else idx
        chosen.append((atk_name, spec, seed_offset))
    return chosen


def run_attack_job(
    label: str,
    attack_name: str,
    spec: list[dict[str, Any]],
    baseline_reads: list[str],
    baseline_anchors: list[str | int] | None,
    baseline_strands: list[int | None] | None,
    baseline_out: list[str],
    options: dict[str, Any] | None,
    seed: int,
    lib_path: Path | None,
    max_edit_ratio: float,
    *,
    kind: str = "consensus",
    flanks: list[str] | tuple[str, str] | None = None,
    haplotypes: list[int | None] | None = None,
    model_cache: dict[str, Any] | None = None,
    model_lock: threading.Lock | None = None,
) -> dict[str, Any]:
    p_reads, p_anchors, p_strands = apply_perturbations(
        baseline_reads,
        spec,
        seed=seed,
        anchors=baseline_anchors,
        strands=baseline_strands,
    )
    eff_opts = dict(options or {})
    overrides = ATTACK_OPTION_OVERRIDES.get(attack_name)
    if overrides:
        eff_opts.update(overrides)

    plegma_mod = _load_plegma_module(lib_path)
    err: str | None = None
    out1: list[str] | None = None
    det = True
    try:
        out1 = _run_target(
            plegma_mod,
            p_reads,
            p_anchors,
            p_strands,
            eff_opts,
            kind=kind,
            flanks=flanks,
            haplotypes=haplotypes,
            model_cache=model_cache,
            model_lock=model_lock,
        )
        out2 = _run_target(
            plegma_mod,
            p_reads,
            p_anchors,
            p_strands,
            eff_opts,
            kind=kind,
            flanks=flanks,
            haplotypes=haplotypes,
            model_cache=model_cache,
            model_lock=model_lock,
        )
        det = out1 == out2
    except Exception as exc:
        err = f"{type(exc).__name__}: {exc}"

    empty_both, total_both = spanning_empty_stats(p_reads, p_anchors)
    exp_empty = is_empty_expected(p_reads, p_anchors, kind=kind)
    strand_auto = bool(eff_opts.get("strand")) and kind != "ref"
    allow_gaps = kind == "ref"

    outcome = classify_attack(
        baseline_out,
        out1,
        error=err,
        deterministic=det,
        max_edit_ratio=max_edit_ratio,
        expected_empty=exp_empty,
        allow_rc_match=strand_auto,
        allow_gaps=allow_gaps,
    )
    return {
        "case": label,
        "kind": kind,
        "attack": attack_name,
        "seed": seed,
        "outcome": outcome,
        "error": err,
        "deterministic": det,
        "expected_empty": exp_empty,
        "spanning_empty": empty_both,
        "spanning_total": total_both,
        "strand_auto": strand_auto,
        "baseline_len": sum(len(x) for x in baseline_out),
        "observed_len": sum(len(x) for x in (out1 or [])),
    }


def _default_synthetic_targets() -> list[dict[str, Any]]:
    base = "ACGTTGCAAACTGACCCCGGTTAAAACGTACGTTGCAAACTGACCCCGGTTAAAACGT"
    return [
        {
            "label": "synthetic_simple",
            "kind": "consensus",
            "reads": [base] * 8,
            "anchors": ["both"] * 8,
            "strands": [0, 1] * 4,
            "flanks": None,
            "haplotypes": None,
            "options": {"pinned": False},
        },
        {
            "label": "synthetic_hp",
            "kind": "consensus",
            "reads": [
                base,
                base.replace("AAAA", "AAAAA", 1),
                base.replace("CCCC", "CCCCC", 1),
                base,
                base,
                base.replace("AAAA", "AAA", 1),
                base,
                base,
            ],
            "anchors": ["both"] * 8,
            "strands": [0, 1] * 4,
            "flanks": None,
            "haplotypes": None,
            "options": {"pinned": False},
        },
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Parallel perturbation red-team sweeper for plegma."
    )
    parser.add_argument("--cases-dir", default=str(_REPO_ROOT / "tests" / "cases"))
    parser.add_argument("--categories", default="")
    parser.add_argument(
        "--attacks",
        default="",
        help="Optional comma-separated subset of attack names to run",
    )
    parser.add_argument("--lib", default=str(_REPO_ROOT / "build" / "libplegma.so"))
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-edit-ratio", type=float, default=0.5)
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Exit non-zero if SILENT_CORRUPTION > 0 or unexpected CRASH_OR_EMPTY > 0",
    )
    parser.add_argument("--json-out", default="")
    args = parser.parse_args(argv)

    selected_attacks: set[str] | None = None
    if args.attacks.strip():
        known = {name for name, _ in DEFAULT_ATTACKS}
        selected_attacks = {a.strip() for a in args.attacks.split(",") if a.strip()}
        unknown = selected_attacks - known
        if unknown:
            raise SystemExit(
                f"error: unknown attack(s) {sorted(unknown)}; valid: {sorted(known)}"
            )

    lib_path = Path(args.lib) if args.lib else None
    plegma_mod = _load_plegma_module(lib_path)
    model_cache: dict[str, Any] = {}
    model_lock = threading.Lock()

    targets: list[dict[str, Any]] = []
    skipped_cases: list[dict[str, str]] = []
    cases_dir = Path(args.cases_dir)
    categories = [c.strip() for c in args.categories.split(",") if c.strip()] or None
    for cat, path in discover_case_files(cases_dir, categories=categories):
        try:
            loaded_cat, cases = load_case_file(path)
        except Exception as exc:
            skipped_cases.append({"case": str(path), "reason": f"load error: {exc}"})
            continue
        for c in cases:
            eff_cat = loaded_cat or cat
            label = f"{eff_cat}/{c.get('id', 'unknown')}"
            kind = c.get("kind")
            if kind not in SUPPORTED_KINDS:
                skipped_cases.append(
                    {"case": label, "reason": f"unsupported kind {kind!r}"}
                )
                continue
            exp = c.get("expect") or {}
            if exp.get("allow_error"):
                skipped_cases.append(
                    {"case": label, "reason": "negative error case (allow_error=true)"}
                )
                continue
            inp = c["input"]
            opts = dict(inp.get("options") or {})
            if kind == "poa" and opts.get("output_mode") in ("msa", "gfa"):
                skipped_cases.append(
                    {
                        "case": label,
                        "reason": f"non-consensus poa output_mode={opts.get('output_mode')!r}",
                    }
                )
                continue
            targets.append(
                {
                    "label": label,
                    "kind": kind,
                    "reads": list(inp["sequences"]),
                    "anchors": inp.get("anchors"),
                    "strands": inp.get("strands"),
                    "flanks": inp.get("flanks"),
                    "haplotypes": inp.get("haplotypes"),
                    "options": opts,
                }
            )
    if not targets and not skipped_cases:
        targets = _default_synthetic_targets()

    jobs_list: list[tuple[tuple[Any, ...], dict[str, Any]]] = []
    for t in targets:
        try:
            base_out = _run_target(
                plegma_mod,
                t["reads"],
                t["anchors"],
                t["strands"],
                t["options"],
                kind=t["kind"],
                flanks=t["flanks"],
                haplotypes=t["haplotypes"],
                model_cache=model_cache,
                model_lock=model_lock,
            )
        except Exception as exc:
            skipped_cases.append(
                {"case": t["label"], "reason": f"baseline failed: {type(exc).__name__}: {exc}"}
            )
            continue
        for atk_name, spec, seed_offset in _attacks_for_kind(t["kind"], selected_attacks):
            pos_args = (
                t["label"],
                atk_name,
                spec,
                t["reads"],
                t["anchors"],
                t["strands"],
                base_out,
                t["options"],
                args.seed + seed_offset,
                lib_path,
                args.max_edit_ratio,
            )
            kw_args = {
                "kind": t["kind"],
                "flanks": t["flanks"],
                "haplotypes": t["haplotypes"],
                "model_cache": model_cache,
                "model_lock": model_lock,
            }
            jobs_list.append((pos_args, kw_args))

    results: list[dict[str, Any]] = []
    if jobs_list:
        workers = max(1, min(args.jobs, len(jobs_list)))
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(run_attack_job, *pa, **ka) for pa, ka in jobs_list]
            for fut in as_completed(futs):
                results.append(fut.result())

    results.sort(key=lambda r: (r["case"], r["attack"]))
    counts: dict[str, int] = {}
    for r in results:
        counts[r["outcome"]] = counts.get(r["outcome"], 0) + 1
        err_s = f" ({r['error']})" if r["error"] else ""
        print(f"[{r['outcome']:19s}] {r['case']} :: {r['attack']}{err_s}")

    summary = {
        "total": len(results),
        "skipped": len(skipped_cases),
        "counts": counts,
        "skipped_cases": skipped_cases,
        "results": results,
    }
    print(
        f"\nTotal attacks: {len(results)}  Skipped cases: {len(skipped_cases)}  Counts: {counts}"
    )

    if args.json_out:
        Path(args.json_out).write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf-8"
        )

    bad = counts.get("SILENT_CORRUPTION", 0)
    if args.strict:
        bad += counts.get("CRASH_OR_EMPTY", 0)
    return 1 if bad > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
