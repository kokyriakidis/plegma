#!/usr/bin/env python3
"""Parallel perturbation red-teaming sweeper for plegma (stdlib-only, python3 -I safe)."""

from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
_PYTHON_DIR = _REPO_ROOT / "python"
if str(_PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(_PYTHON_DIR))

from scripts.cases.perturb import apply_perturbations  # noqa: E402
from scripts.cases.schema import (  # noqa: E402
    discover_case_files,
    edit_distance,
    load_case_file,
)

VALID_BASES = frozenset("ACGTNacgtn")

OUTCOMES: tuple[str, ...] = (
    "RESILIENT",
    "BOUNDED_DEGRADATION",
    "CRASH_OR_EMPTY",
    "SILENT_CORRUPTION",
)

DEFAULT_ATTACKS: list[tuple[str, list[dict[str, Any]]]] = [
    ("shuffle_order", [{"op": "shuffle_order"}]),
    ("flip_strand_50", [{"op": "flip_strand", "rate": 0.50}]),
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


def _has_invalid_bases(parts: list[str]) -> bool:
    for p in parts:
        if any(ch not in VALID_BASES for ch in p):
            return True
    return False


def classify_attack(
    baseline: list[str],
    observed: list[str] | None,
    *,
    error: str | None = None,
    deterministic: bool = True,
    max_edit_ratio: float = 0.5,
) -> str:
    """Classify a perturbed plegma run into one of the four red-team outcomes.

    - SILENT_CORRUPTION: non-deterministic output across 2 runs or invalid bases outside ACGTN.
    - CRASH_OR_EMPTY: crash/error/nonzero exit or empty output.
    - RESILIENT: exact match to baseline.
    - BOUNDED_DEGRADATION: changed output, valid bases, deterministic.
    """
    if error is not None:
        return "CRASH_OR_EMPTY"
    if not observed or all(p == "" for p in observed):
        return "CRASH_OR_EMPTY"
    if not deterministic:
        return "SILENT_CORRUPTION"
    if _has_invalid_bases(observed):
        return "SILENT_CORRUPTION"
    if observed == baseline:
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


def _run_target(
    plegma_mod: Any,
    reads: list[str],
    anchors: list[str] | None,
    strands: list[int | None] | None,
    options: dict[str, Any] | None = None,
) -> list[str]:
    opts = dict(options or {})
    opts.pop("backend", None)
    opts.pop("homopolymer_model", None)
    opts.pop("max_clusters", None)
    opts.pop("min_freq", None)
    opts.pop("output_mode", None)
    opts.pop("include_consensus", None)
    return list(
        plegma_mod.consensus(reads, anchors=anchors, strands=strands, **opts)
    )


def run_attack_job(
    label: str,
    attack_name: str,
    spec: list[dict[str, Any]],
    baseline_reads: list[str],
    baseline_anchors: list[str] | None,
    baseline_strands: list[int | None] | None,
    baseline_out: list[str],
    options: dict[str, Any] | None,
    seed: int,
    lib_path: Path | None,
    max_edit_ratio: float,
) -> dict[str, Any]:
    p_reads, p_anchors, p_strands = apply_perturbations(
        baseline_reads,
        spec,
        seed=seed,
        anchors=baseline_anchors,
        strands=baseline_strands,
    )
    plegma_mod = _load_plegma_module(lib_path)
    err: str | None = None
    out1: list[str] | None = None
    det = True
    try:
        out1 = _run_target(plegma_mod, p_reads, p_anchors, p_strands, options)
        out2 = _run_target(plegma_mod, p_reads, p_anchors, p_strands, options)
        det = out1 == out2
    except Exception as exc:
        err = f"{type(exc).__name__}: {exc}"

    outcome = classify_attack(
        baseline_out,
        out1,
        error=err,
        deterministic=det,
        max_edit_ratio=max_edit_ratio,
    )
    return {
        "case": label,
        "attack": attack_name,
        "seed": seed,
        "outcome": outcome,
        "error": err,
        "deterministic": det,
        "baseline_len": sum(len(x) for x in baseline_out),
        "observed_len": sum(len(x) for x in (out1 or [])),
    }


def _default_synthetic_targets() -> list[tuple[str, list[str], list[str] | None, list[int | None] | None, dict[str, Any]]]:
    base = "ACGTTGCAAACTGACCCCGGTTAAAACGTACGTTGCAAACTGACCCCGGTTAAAACGT"
    return [
        (
            "synthetic_simple",
            [base] * 8,
            ["both"] * 8,
            [0, 1] * 4,
            {"pinned": False},
        ),
        (
            "synthetic_hp",
            [
                base,
                base.replace("AAAA", "AAAAA", 1),
                base.replace("CCCC", "CCCCC", 1),
                base,
                base,
                base.replace("AAAA", "AAA", 1),
                base,
                base,
            ],
            ["both"] * 8,
            [0, 1] * 4,
            {"pinned": False},
        ),
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Parallel perturbation red-team sweeper for plegma.")
    parser.add_argument("--cases-dir", default=str(_REPO_ROOT / "tests" / "cases"))
    parser.add_argument("--categories", default="")
    parser.add_argument("--lib", default=str(_REPO_ROOT / "build" / "libplegma.so"))
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-edit-ratio", type=float, default=0.5)
    parser.add_argument("--json-out", default="")
    args = parser.parse_args(argv)

    lib_path = Path(args.lib) if args.lib else None
    plegma_mod = _load_plegma_module(lib_path)

    targets: list[tuple[str, list[str], list[str] | None, list[int | None] | None, dict[str, Any]]] = []
    cases_dir = Path(args.cases_dir)
    categories = [c.strip() for c in args.categories.split(",") if c.strip()] or None
    for cat, path in discover_case_files(cases_dir, categories=categories):
        try:
            loaded_cat, cases = load_case_file(path)
        except Exception:
            continue
        for c in cases:
            if c.get("kind") not in ("consensus", "poa"):
                continue
            inp = c["input"]
            targets.append(
                (
                    f"{loaded_cat or cat}/{c['id']}",
                    list(inp["sequences"]),
                    inp.get("anchors"),
                    inp.get("strands"),
                    dict(inp.get("options") or {}),
                )
            )
    if not targets:
        targets = _default_synthetic_targets()

    jobs_list: list[tuple[Any, ...]] = []
    for label, reads, anchors, strands, opts in targets:
        try:
            base_out = _run_target(plegma_mod, reads, anchors, strands, opts)
        except Exception:
            continue
        for idx, (atk_name, spec) in enumerate(DEFAULT_ATTACKS):
            jobs_list.append(
                (
                    label,
                    atk_name,
                    spec,
                    reads,
                    anchors,
                    strands,
                    base_out,
                    opts,
                    args.seed + idx,
                    lib_path,
                    args.max_edit_ratio,
                )
            )

    results: list[dict[str, Any]] = []
    if jobs_list:
        workers = max(1, min(args.jobs, len(jobs_list)))
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(run_attack_job, *j) for j in jobs_list]
            for fut in as_completed(futs):
                results.append(fut.result())

    results.sort(key=lambda r: (r["case"], r["attack"]))
    counts: dict[str, int] = {}
    for r in results:
        counts[r["outcome"]] = counts.get(r["outcome"], 0) + 1
        err_s = f" ({r['error']})" if r["error"] else ""
        print(f"[{r['outcome']:19s}] {r['case']} :: {r['attack']}{err_s}")

    summary = {"total": len(results), "counts": counts, "results": results}
    print(f"\nTotal attacks: {len(results)}  Counts: {counts}")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    bad = counts.get("SILENT_CORRUPTION", 0)
    return 1 if bad > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
