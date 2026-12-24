#!/usr/bin/env python3
"""Parallel regression case runner for plegma (stdlib-only, python3 -I safe)."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
_PYTHON_DIR = _REPO_ROOT / "python"
if str(_PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(_PYTHON_DIR))

from scripts.cases.schema import (  # noqa: E402
    VALID_CATEGORIES,
    audit_coverage,
    check_expectations,
    discover_case_files,
    evaluate_case_result,
    load_case_file,
)


def _load_plegma_module(lib_path: Path | None = None):
    if lib_path is not None:
        os.environ["PLEGMA_LIBRARY"] = str(lib_path)
    import plegma  # type: ignore

    return plegma


def _write_fasta(
    path: Path,
    sequences: list[str],
    anchors: list[str | int] | None = None,
    strands: list[int | None] | None = None,
) -> None:
    anchor_map = {0: "both", 1: "left", 2: "right", 3: "inside"}
    lines: list[str] = []
    for i, seq in enumerate(sequences):
        tags: list[str] = []
        if anchors is not None:
            anc = anchors[i]
            anc_str = anchor_map.get(anc, str(anc)) if isinstance(anc, int) else str(anc).lower()
            tags.append(f"anchor={anc_str}")
        if strands is not None and strands[i] in (0, 1):
            tags.append(f"strand={strands[i]}")
        header = f">seq{i}" + (" " + " ".join(tags) if tags else "")
        lines.append(header)
        lines.append(seq)
    path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")


def _parse_fasta_seqs(text: str) -> list[str]:
    seqs: list[str] = []
    cur: list[str] = []
    in_rec = False
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if in_rec:
                seqs.append("".join(cur))
            in_rec = True
            cur = []
        elif in_rec:
            cur.append(line)
    if in_rec:
        seqs.append("".join(cur))
    return seqs


def _run_case_capi(
    case: dict[str, Any],
    plegma_mod: Any,
    model_cache: dict[str, Any],
) -> list[str]:
    kind = case["kind"]
    inp = case["input"]
    seqs: list[str] = list(inp["sequences"])
    anchors = inp.get("anchors")
    strands = inp.get("strands")
    flanks = inp.get("flanks")
    haplotypes = inp.get("haplotypes")
    opts = dict(inp.get("options") or {})

    opts.pop("backend", None)
    model_path = opts.pop("homopolymer_model", None)
    max_clusters = opts.pop("max_clusters", 2)
    min_freq = opts.pop("min_freq", 0.25)
    output_mode = opts.pop("output_mode", "consensus")
    include_consensus = bool(opts.pop("include_consensus", False))

    model = None
    if model_path:
        mp = Path(model_path)
        if not mp.is_absolute():
            mp = _REPO_ROOT / mp
        key = str(mp)
        if key not in model_cache:
            model_cache[key] = plegma_mod.Model.load(key)
        model = model_cache[key]

    if kind == "consensus":
        return list(
            plegma_mod.consensus(seqs, anchors=anchors, strands=strands, model=model, **opts)
        )
    if kind == "poa":
        if output_mode == "msa":
            return list(plegma_mod.msa(seqs, anchors=anchors, **opts))
        if output_mode == "gfa":
            return [
                plegma_mod.gfa(
                    seqs, anchors=anchors, include_consensus=include_consensus, **opts
                )
            ]
        return list(
            plegma_mod.consensus(seqs, anchors=anchors, strands=strands, model=model, **opts)
        )
    if kind == "ref":
        return list(plegma_mod.ref_msa(seqs, flanks=flanks, **opts))
    if kind == "clustered":
        res = plegma_mod.clustered_consensus(
            seqs,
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
            seqs,
            haplotypes,
            anchors=anchors,
            strands=strands,
            model=model,
            **opts,
        )
        return list(res.consensus)
    raise ValueError(f"Unsupported kind for C API backend: {kind!r}")


def _run_case_cli(case: dict[str, Any], bin_path: Path) -> list[str]:
    kind = case["kind"]
    inp = case["input"]
    seqs: list[str] = list(inp["sequences"])
    anchors = inp.get("anchors")
    strands = inp.get("strands")
    flanks = inp.get("flanks")
    opts = dict(inp.get("options") or {})

    if kind == "phased":
        raise ValueError("CLI backend does not support kind 'phased'; use capi")

    with tempfile.TemporaryDirectory(prefix="plegma_case_") as tmp:
        td = Path(tmp)
        fa_path = td / "in.fa"
        _write_fasta(fa_path, seqs, anchors=anchors, strands=strands)

        subcmd = "ref" if kind == "ref" else "poa"
        cmd = [str(bin_path), subcmd]

        threads = opts.get("threads", 1)
        cmd.extend(["-t", str(threads)])

        if subcmd == "poa":
            if opts.get("pinned") is False or opts.get("pinned") == 0:
                cmd.append("-N")
            elif opts.get("pinned") is True or opts.get("pinned") == 1:
                cmd.append("-S")
            if "polish_rounds" in opts or "likely_rounds" in opts:
                p = opts.get("polish_rounds", 50)
                l = opts.get("likely_rounds", 20)
                cmd.extend(["-P", f"{p},{l}"])
            if "min_cover" in opts:
                cmd.extend(["-c", str(opts["min_cover"])])
            if "band_b" in opts:
                cmd.extend(["-b", str(opts["band_b"])])
            if "band_f" in opts:
                cmd.extend(["-f", str(opts["band_f"])])
            if "band_max" in opts:
                cmd.extend(["-B", str(opts["band_max"])])
            if "homopolymer_model" in opts and opts["homopolymer_model"]:
                mp = Path(opts["homopolymer_model"])
                if not mp.is_absolute():
                    mp = _REPO_ROOT / mp
                cmd.extend(["-H", str(mp)])
            if kind == "clustered":
                cmd.extend(["-d", str(opts.get("max_clusters", 2))])
                if "min_freq" in opts:
                    cmd.extend(["-q", str(opts["min_freq"])])
            if opts.get("output_mode") == "msa":
                cmd.extend(["-r", "1"])
            elif opts.get("output_mode") == "gfa":
                cmd.extend(["-r", "4" if opts.get("include_consensus") else "3"])
            else:
                cmd.extend(["-r", "0"])
        else:
            if flanks is not None:
                flank_fa = td / "flanks.fa"
                _write_fasta(flank_fa, list(flanks))
                cmd.extend(["-F", str(flank_fa)])
            cmd.extend(["-r", "1"])

        cmd.append(str(fa_path))
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(
                f"CLI exit {proc.returncode}: {proc.stderr.strip() or proc.stdout.strip()}"
            )
        if opts.get("output_mode") == "gfa":
            return [proc.stdout]
        return _parse_fasta_seqs(proc.stdout)


def run_single_case(
    category: str,
    case: dict[str, Any],
    backend: str,
    bin_path: Path,
    lib_path: Path | None,
    model_cache: dict[str, Any],
) -> dict[str, Any]:
    inp = case["input"]
    opts = inp.get("options") or {}
    chosen_backend = opts.get("backend") or backend
    seqs = inp.get("sequences") or []
    input_width = max((len(s) for s in seqs), default=0)
    want_det = bool(case.get("expect", {}).get("must_be_deterministic", False))

    obs: dict[str, Any] = {
        "parts": [],
        "error": None,
        "deterministic": None,
        "input_width": input_width,
    }
    try:
        if chosen_backend == "capi":
            plegma_mod = _load_plegma_module(lib_path)
            parts1 = _run_case_capi(case, plegma_mod, model_cache)
            if want_det:
                parts2 = _run_case_capi(case, plegma_mod, model_cache)
                obs["deterministic"] = parts1 == parts2
            obs["parts"] = parts1
        elif chosen_backend == "cli":
            parts1 = _run_case_cli(case, bin_path)
            if want_det:
                parts2 = _run_case_cli(case, bin_path)
                obs["deterministic"] = parts1 == parts2
            obs["parts"] = parts1
        else:
            raise ValueError(f"Unknown backend {chosen_backend!r}")
    except Exception as exc:
        obs["error"] = f"{type(exc).__name__}: {exc}"

    result = evaluate_case_result(case, obs)
    reasons = check_expectations(case.get("expect", {}), obs)
    return {
        "category": category,
        "id": case["id"],
        "status": case["status"],
        "kind": case["kind"],
        "backend": chosen_backend,
        "result": result,
        "reasons": reasons,
        "error": obs["error"],
        "parts_count": len(obs["parts"]),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run plegma regression cases in parallel.")
    parser.add_argument(
        "--cases-dir",
        default=str(_REPO_ROOT / "tests" / "cases"),
        help="Path to tests/cases directory",
    )
    parser.add_argument(
        "--categories",
        default="",
        help=f"Comma-separated subset of categories ({','.join(VALID_CATEGORIES)})",
    )
    parser.add_argument(
        "--status",
        choices=("all", "pass", "xfail"),
        default="all",
        help="Filter cases by declared status",
    )
    parser.add_argument(
        "--backend",
        choices=("capi", "cli"),
        default="capi",
        help="Execution backend (default: capi)",
    )
    parser.add_argument(
        "--bin",
        default=str(_REPO_ROOT / "build" / "plegma"),
        help="Path to build/plegma CLI binary",
    )
    parser.add_argument(
        "--lib",
        default=str(_REPO_ROOT / "build" / "libplegma.so"),
        help="Path to build/libplegma.so shared library",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=os.cpu_count() or 1,
        help="Parallel worker count (default: all CPU cores)",
    )
    parser.add_argument(
        "--strict-xpass",
        action="store_true",
        help="Exit non-zero if any xfail case unexpectedly passes (XPASS)",
    )
    parser.add_argument(
        "--audit-coverage",
        action="store_true",
        help="Print category coverage audit and exit",
    )
    parser.add_argument(
        "--json-out",
        default="",
        help="Optional path to write JSON results report",
    )
    args = parser.parse_args(argv)

    cases_dir = Path(args.cases_dir)
    if args.audit_coverage:
        report = audit_coverage(cases_dir)
        print(json.dumps(report, indent=2))
        if args.json_out:
            Path(args.json_out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        return 1 if report["errors"] else 0

    categories = [c.strip() for c in args.categories.split(",") if c.strip()] or None
    files = discover_case_files(cases_dir, categories=categories)

    work: list[tuple[str, dict[str, Any]]] = []
    load_errors: list[str] = []
    for cat, path in files:
        try:
            loaded_cat, cases = load_case_file(path)
            eff_cat = loaded_cat or cat
            for c in cases:
                if args.status != "all" and c.get("status") != args.status:
                    continue
                work.append((eff_cat, c))
        except Exception as exc:
            load_errors.append(f"{path}: {exc}")

    if load_errors:
        for err in load_errors:
            print(f"LOAD_ERROR: {err}", file=sys.stderr)
        return 2

    bin_path = Path(args.bin)
    lib_path = Path(args.lib) if args.lib else None
    model_cache: dict[str, Any] = {}
    results: list[dict[str, Any]] = []

    if work:
        jobs = max(1, min(args.jobs, len(work)))
        with ThreadPoolExecutor(max_workers=jobs) as ex:
            futs = [
                ex.submit(run_single_case, cat, c, args.backend, bin_path, lib_path, model_cache)
                for cat, c in work
            ]
            for fut in as_completed(futs):
                results.append(fut.result())

    results.sort(key=lambda r: (r["category"], r["id"]))
    counts: dict[str, int] = {}
    for r in results:
        counts[r["result"]] = counts.get(r["result"], 0) + 1
        detail = f" ({'; '.join(r['reasons'])})" if r["reasons"] else ""
        print(f"[{r['result']:16s}] {r['category']}/{r['id']}{detail}")

    summary = {"total": len(results), "counts": counts, "results": results}
    print(f"\nTotal: {len(results)}  Counts: {counts}")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    bad = counts.get("FAIL", 0) + counts.get("CALIBRATION_FAIL", 0)
    if args.strict_xpass:
        bad += counts.get("XPASS", 0)
    return 1 if bad > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
