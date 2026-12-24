#!/usr/bin/env python3
"""plgh: unified harness for plegma (stdlib-only, macOS ARM64 & Linux compatible).

Subcommands:
  quick <BASE>
  vg-call --run <NAME> [--subset curated|chr20|chr21|all] [--model PATH] [--backbone 0|1] [--threads N]
  regions --run <NAME> [--threads N] [--model PATH]
  vntr --run <NAME> [--jobs N] [--mode ref|poa|both] [--timeout S]
  gate <BASE> <NEW> [--expect-change]
  explain <SUITE> <CASE_ID> [--run NAME] [--data PATH]
  bench [DIR1 ...] [-n 3] [--threads 1,6,12,18] [--cmd TEMPLATE]
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
import os
from pathlib import Path
import re
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(os.environ.get("PLEGMA_DATA", str(Path.home() / "plegma-data")))
RUNS_ROOT = DATA_ROOT / "runs"
DEFAULT_THREADS = os.cpu_count() or 1

LENGTH_BUCKETS = ("0", "1-2", "3-10", "11-100", ">100")
EVENT_CLASSES = ("empty-mix", "homopolymer", "other")


# ---------------------------------------------------------------------------
# Pure helpers (unit-tested in tests/test_harness.py)
# ---------------------------------------------------------------------------


def normalize_allele(seq: Optional[str]) -> str:
    """Normalize missing/deletion markers ('*' or None) to empty string."""
    if seq is None:
        return ""
    s = seq.strip()
    return "" if s in ("", "*") else s.upper()


def _levenshtein_exact(a: str, b: str) -> int:
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        curr = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cost = 0 if ca == cb else 1
            curr[j] = min(
                prev[j] + 1,         # deletion
                curr[j - 1] + 1,     # insertion
                prev[j - 1] + cost,  # match/substitution
            )
        prev = curr
    return prev[-1]


def _levenshtein_banded(a: str, b: str, band: int) -> int:
    m, n = len(a), len(b)
    if abs(m - n) > band:
        band = abs(m - n) + 64
    inf = m + n + 1
    prev: Dict[int, int] = {j: j for j in range(min(n, band) + 1)}
    for i in range(1, m + 1):
        lo = max(0, i - band)
        hi = min(n, i + band)
        ca = a[i - 1]
        curr: Dict[int, int] = {}
        for j in range(lo, hi + 1):
            best = inf
            if j == 0:
                best = i
            else:
                if j in prev:
                    best = min(best, prev[j] + 1)
                if (j - 1) in curr:
                    best = min(best, curr[j - 1] + 1)
                if (j - 1) in prev:
                    cost = 0 if ca == b[j - 1] else 1
                    best = min(best, prev[j - 1] + cost)
            curr[j] = best
        prev = curr
    return prev.get(n, inf)


def edit_distance(a: str, b: str, max_band: Optional[int] = None) -> int:
    """Pure-Python Levenshtein edit distance with prefix/suffix trimming.

    Uses exact rolling-row DP for moderate strings and banded DP for very long strings
    (m * n > 250_000 after trimming).
    """
    if a == b:
        return 0
    if not a:
        return len(b)
    if not b:
        return len(a)

    # Trim common prefix
    start = 0
    min_len = min(len(a), len(b))
    while start < min_len and a[start] == b[start]:
        start += 1
    if start == min_len:
        return abs(len(a) - len(b))

    # Trim common suffix
    end_a, end_b = len(a), len(b)
    while end_a > start and end_b > start and a[end_a - 1] == b[end_b - 1]:
        end_a -= 1
        end_b -= 1

    ta = a[start:end_a]
    tb = b[start:end_b]
    if not ta:
        return len(tb)
    if not tb:
        return len(ta)

    if len(ta) * len(tb) <= 250_000 and max_band is None:
        return _levenshtein_exact(ta, tb)

    band = max(abs(len(ta) - len(tb)) + 64, max_band or 128)
    if len(ta) * len(tb) <= 250_000 and band >= max(len(ta), len(tb)):
        return _levenshtein_exact(ta, tb)
    return _levenshtein_banded(ta, tb, band)


def length_bucket(seq_or_len) -> str:
    """Bucket a called allele length into: 0, 1-2, 3-10, 11-100, >100."""
    n = seq_or_len if isinstance(seq_or_len, int) else len(normalize_allele(seq_or_len))
    if n <= 0:
        return "0"
    if n <= 2:
        return "1-2"
    if n <= 10:
        return "3-10"
    if n <= 100:
        return "11-100"
    return ">100"


def classify_event(reads: Sequence[str], called: str = "") -> str:
    """Classify a vg-call strand event: empty-mix, homopolymer, or other."""
    norm_reads = [normalize_allele(r) for r in reads]
    has_empty = any(r == "" for r in norm_reads)
    non_empty = [r for r in norm_reads if r != ""]
    if has_empty and non_empty:
        return "empty-mix"

    norm_called = normalize_allele(called)
    bases = set()
    for r in non_empty:
        bases.update(r)
    if norm_called:
        bases.update(norm_called)
    if len(bases) == 1 and (non_empty or norm_called):
        return "homopolymer"
    return "other"


def _empty_stats() -> Dict[str, int]:
    return {
        "n": 0,
        "exact": 0,
        "total_edits": 0,
        "vote_exact": 0,
        "vote_edits": 0,
        "called_exact": 0,
        "called_edits": 0,
        "vs_vote_win": 0,
        "vs_vote_loss": 0,
        "vs_vote_tie": 0,
        "vs_called_win": 0,
        "vs_called_loss": 0,
        "vs_called_tie": 0,
    }


def _add_to_stats(stats: Dict[str, int], row: Dict) -> None:
    stats["n"] += 1
    stats["exact"] += int(row["exact"])
    stats["total_edits"] += int(row["edits"])
    stats["vote_exact"] += int(row["vote_exact"])
    stats["vote_edits"] += int(row["vote_edits"])
    stats["called_exact"] += int(row["called_exact"])
    stats["called_edits"] += int(row["called_edits"])
    stats[f"vs_vote_{row['vs_vote']}"] += 1
    stats[f"vs_called_{row['vs_called']}"] += 1


def score_vg_call_records(records: Iterable[Dict[str, str]]) -> Tuple[List[Dict], Dict]:
    """Score vg-call strand records against (truth_h1, truth_h2).

    Each record dict should contain:
      id, called, vg_vote, truth_h1, truth_h2, reads_csv, pred
    """
    scored: List[Dict] = []
    overall = _empty_stats()
    by_bucket: Dict[str, Dict[str, int]] = {b: _empty_stats() for b in LENGTH_BUCKETS}
    by_event: Dict[str, Dict[str, int]] = {e: _empty_stats() for e in EVENT_CLASSES}

    for rec in records:
        cid = rec.get("id", "")
        pred = normalize_allele(rec.get("pred", rec.get("called", "")))
        called = normalize_allele(rec.get("called", ""))
        vote = normalize_allele(rec.get("vg_vote", ""))
        h1 = normalize_allele(rec.get("truth_h1", ""))
        h2 = normalize_allele(rec.get("truth_h2", ""))
        reads_csv = rec.get("reads_csv", "")
        reads = [r for r in reads_csv.split(",") if r != ""] if reads_csv else []

        pred_exact = pred == h1 or pred == h2
        vote_exact = vote == h1 or vote == h2
        called_exact = called == h1 or called == h2

        pred_ed = 0 if pred_exact else min(edit_distance(pred, h1), edit_distance(pred, h2))
        vote_ed = 0 if vote_exact else min(edit_distance(vote, h1), edit_distance(vote, h2))
        called_ed = 0 if called_exact else min(edit_distance(called, h1), edit_distance(called, h2))

        if pred_ed < vote_ed:
            vs_vote = "win"
        elif pred_ed > vote_ed:
            vs_vote = "loss"
        else:
            vs_vote = "tie"

        if pred_ed < called_ed:
            vs_called = "win"
        elif pred_ed > called_ed:
            vs_called = "loss"
        else:
            vs_called = "tie"

        bucket = length_bucket(called)
        event = classify_event(reads, called)

        row = {
            "id": cid,
            "pred": pred,
            "called": called,
            "vg_vote": vote,
            "truth_h1": h1,
            "truth_h2": h2,
            "bucket": bucket,
            "event": event,
            "exact": pred_exact,
            "edits": pred_ed,
            "vote_exact": vote_exact,
            "vote_edits": vote_ed,
            "called_exact": called_exact,
            "called_edits": called_ed,
            "vs_vote": vs_vote,
            "vs_called": vs_called,
        }
        scored.append(row)
        _add_to_stats(overall, row)
        _add_to_stats(by_bucket[bucket], row)
        _add_to_stats(by_event[event], row)

    summary = {
        "overall": overall,
        "by_bucket": by_bucket,
        "by_event": by_event,
    }
    return scored, summary


def parse_fasta_text(text: str) -> List[Tuple[str, str]]:
    """Parse FASTA text into list of (header, sequence)."""
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    chunks: List[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def validate_msa_rows(
    msa_records: Sequence[Tuple[str, str]],
    input_records: Sequence[Tuple[str, str]],
) -> Dict:
    """Validate that an MSA has equal row lengths and every ungapped row matches its input sequence EXACTLY."""
    errors: List[str] = []
    input_seqs = [seq.upper() for _, seq in input_records]
    max_seq_len = max((len(s) for s in input_seqs), default=0)

    if len(msa_records) != len(input_records):
        errors.append(f"row count mismatch: got {len(msa_records)}, expected {len(input_records)}")

    msa_lens = {len(seq) for _, seq in msa_records}
    if len(msa_lens) > 1:
        errors.append(f"ragged MSA row lengths: {sorted(msa_lens)}")
    msa_len = len(msa_records[0][1]) if msa_records else 0

    for i, ((_, msa_seq), in_seq) in enumerate(zip(msa_records, input_seqs)):
        ungapped = msa_seq.replace("-", "").upper()
        if ungapped != in_seq:
            errors.append(
                f"row {i} mismatch: ungapped len={len(ungapped)} vs input len={len(in_seq)}"
            )
            if len(errors) >= 10:
                errors.append("... (truncated further row mismatches)")
                break

    width_ratio = (msa_len / max_seq_len) if max_seq_len > 0 else (1.0 if msa_len == 0 else float("inf"))
    return {
        "ok": len(errors) == 0,
        "n_rows": len(msa_records),
        "n_input": len(input_records),
        "msa_len": msa_len,
        "max_seq_len": max_seq_len,
        "width_ratio": round(width_ratio, 6) if width_ratio != float("inf") else None,
        "errors": errors,
    }


def _compare_dirs(base_dir: Path, new_dir: Path, label: str) -> List[str]:
    diffs: List[str] = []
    base_files = {
        str(p.relative_to(base_dir)): p
        for p in sorted(base_dir.rglob("*"))
        if p.is_file()
    }
    new_files = {
        str(p.relative_to(new_dir)): p
        for p in sorted(new_dir.rglob("*"))
        if p.is_file()
    }
    for rel in sorted(set(base_files) | set(new_files)):
        if rel not in new_files:
            diffs.append(f"{label}/{rel}: missing in new")
        elif rel not in base_files:
            diffs.append(f"{label}/{rel}: extra in new")
        elif base_files[rel].read_bytes() != new_files[rel].read_bytes():
            diffs.append(
                f"{label}/{rel}: content differs "
                f"(base {base_files[rel].stat().st_size}B, new {new_files[rel].stat().st_size}B)"
            )
    return diffs


def _compare_files(base_file: Path, new_file: Path, label: str) -> List[str]:
    if base_file.read_bytes() != new_file.read_bytes():
        return [
            f"{label}: content differs "
            f"(base {base_file.stat().st_size}B, new {new_file.stat().st_size}B)"
        ]
    return []


def gate_compare(base_dir: Path, new_dir: Path) -> Dict:
    """Byte-for-byte comparison of golden, regions, and vg_call outputs plus determinism check."""
    diffs: List[str] = []
    checked: List[str] = []

    # Golden
    b_golden, n_golden = base_dir / "golden", new_dir / "golden"
    if b_golden.is_dir() or n_golden.is_dir():
        if b_golden.is_dir() and n_golden.is_dir():
            checked.append("golden")
            diffs.extend(_compare_dirs(b_golden, n_golden, "golden"))
        else:
            diffs.append("golden: directory present in only one side")

    # Regions
    for rel in ("regions/raw.tsv", "regions/regions.tsv", "regions_18t.tsv", "regions_1t.tsv"):
        bp, np_ = base_dir / rel, new_dir / rel
        if bp.is_file() and np_.is_file():
            checked.append(rel)
            diffs.extend(_compare_files(bp, np_, rel))

    # vg_call
    for rel in ("vg_call/predictions.tsv", "vg_call/scored.tsv", "vg_call.tsv"):
        bp, np_ = base_dir / rel, new_dir / rel
        if bp.is_file() and np_.is_file():
            checked.append(rel)
            diffs.extend(_compare_files(bp, np_, rel))

    # Determinism check inside new_dir
    r1 = new_dir / "regions_1t.tsv"
    r18 = new_dir / "regions_18t.tsv"
    if r1.is_file() and r18.is_file():
        checked.append("determinism:regions_1t_vs_18t")
        diffs.extend(_compare_files(r1, r18, "determinism:regions_1t_vs_18t"))

    det_1 = new_dir / "regions" / "raw_1t.tsv"
    det_n = new_dir / "regions" / "raw.tsv"
    if det_1.is_file() and det_n.is_file():
        checked.append("determinism:regions/raw_1t_vs_raw")
        diffs.extend(_compare_files(det_1, det_n, "determinism:regions/raw_1t_vs_raw"))

    return {
        "ok": len(diffs) == 0,
        "checked": checked,
        "diffs": diffs,
    }


# ---------------------------------------------------------------------------
# Portable subprocess timing / RSS measurement
# ---------------------------------------------------------------------------


def _parse_time_output(text: str, is_darwin: bool) -> Tuple[float, float, float]:
    user_s = 0.0
    sys_s = 0.0
    rss_mb = 0.0
    if is_darwin:
        m = re.search(r"([0-9.]+)\s+user\s+([0-9.]+)\s+sys", text)
        if m:
            user_s, sys_s = float(m.group(1)), float(m.group(2))
        m = re.search(r"(\d+)\s+maximum resident set size", text)
        if m:
            rss_mb = int(m.group(1)) / (1024.0 * 1024.0)
    else:
        m = re.search(r"User time \(seconds\):\s*([0-9.]+)", text)
        if m:
            user_s = float(m.group(1))
        m = re.search(r"System time \(seconds\):\s*([0-9.]+)", text)
        if m:
            sys_s = float(m.group(1))
        m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
        if m:
            rss_mb = int(m.group(1)) / 1024.0
    return user_s, sys_s, rss_mb


def _run_timed(cmd: Sequence[str], cwd: Optional[Path] = None, timeout: Optional[int] = None) -> Dict:
    """Run cmd and return wall_s, user_s, sys_s, rss_mb, returncode, stdout, stderr."""
    time_bin = "/usr/bin/time"
    is_darwin = sys.platform == "darwin"
    use_time = os.path.isfile(time_bin) and os.access(time_bin, os.X_OK)

    t0 = time.perf_counter()
    if use_time:
        tflag = "-l" if is_darwin else "-v"
        proc = subprocess.run(
            [time_bin, tflag, *cmd],
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        wall_s = time.perf_counter() - t0
        stderr_text = proc.stderr or ""
        user_s, sys_s, rss_mb = _parse_time_output(stderr_text, is_darwin)
        return {
            "returncode": proc.returncode,
            "wall_s": wall_s,
            "user_s": user_s,
            "sys_s": sys_s,
            "rss_mb": rss_mb,
            "stdout": proc.stdout,
            "stderr": stderr_text,
        }

    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    proc = subprocess.run(
        list(cmd),
        cwd=str(cwd) if cwd else None,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    wall_s = time.perf_counter() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    user_s = r1.ru_utime - r0.ru_utime
    sys_s = r1.ru_stime - r0.ru_stime
    rss_raw = r1.ru_maxrss
    rss_mb = (rss_raw / (1024 * 1024)) if is_darwin else (rss_raw / 1024)
    return {
        "returncode": proc.returncode,
        "wall_s": wall_s,
        "user_s": user_s,
        "sys_s": sys_s,
        "rss_mb": rss_mb,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
    }


def _open_maybe_gz(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def _find_region_cases_bin() -> Optional[Path]:
    for cand in (REPO_ROOT / "build" / "tests" / "region_cases", REPO_ROOT / "build" / "region_cases"):
        if cand.is_file() and os.access(cand, os.X_OK):
            return cand
    return None


def _find_vg_call_cases_bin() -> Optional[Path]:
    for cand in (REPO_ROOT / "build" / "vg_call_cases", REPO_ROOT / "build" / "tests" / "vg_call_cases"):
        if cand.is_file() and os.access(cand, os.X_OK):
            return cand
    return None


def _default_region_model(base_dir: Optional[Path] = None) -> str:
    if base_dir and (base_dir / "model.csv").is_file():
        return str(base_dir / "model.csv")
    v0 = DATA_ROOT / "baselines" / "v0_main" / "model.csv"
    if v0.is_file():
        return str(v0)
    return "-"


# ---------------------------------------------------------------------------
# Subcommands
# ---------------------------------------------------------------------------


def cmd_quick(args: argparse.Namespace) -> int:
    base = Path(args.base).expanduser().resolve()
    base_golden = base / "golden"
    if not base_golden.is_dir():
        print(f"error: baseline golden dir not found: {base_golden}", file=sys.stderr)
        return 1

    plegma_bin = REPO_ROOT / "build" / "plegma"
    lib_path = REPO_ROOT / "build" / "libplegma.so"
    golden_py = REPO_ROOT / "experiments" / "validate" / "golden.py"
    model_path = args.model or _default_region_model(base)

    ok = True
    with tempfile.TemporaryDirectory(prefix="plgh_quick_") as tmp:
        tmp_path = Path(tmp)
        new_golden = tmp_path / "golden"
        cmd = [sys.executable, str(golden_py), str(plegma_bin), str(lib_path), str(new_golden), "200", "1"]
        if model_path != "-" and Path(model_path).is_file():
            cmd.append(model_path)
        print("[quick] running golden.py (200 cases, seed 1)...")
        t0 = time.perf_counter()
        proc = subprocess.run(cmd, capture_output=True, text=True)
        print(f"[quick] golden.py finished in {time.perf_counter() - t0:.2f}s (rc={proc.returncode})")
        if proc.returncode != 0:
            print(proc.stderr[-2000:], file=sys.stderr)
            return 1

        g_diffs = _compare_dirs(base_golden, new_golden, "golden")
        if g_diffs:
            ok = False
            print(f"[quick] golden DIFF ({len(g_diffs)} files):")
            for d in g_diffs[:20]:
                print(f"  - {d}")
        else:
            print("[quick] golden MATCH (byte-for-byte)")

        # 1t vs all-core determinism on region_cases
        rc_bin = _find_region_cases_bin()
        cases_fa = REPO_ROOT / "tests" / "data" / "regions" / "cases.fa.gz"
        if rc_bin and cases_fa.is_file():
            out_1 = tmp_path / "regions_1t.tsv"
            out_n = tmp_path / f"regions_{DEFAULT_THREADS}t.tsv"
            for threads, out in ((1, out_1), (DEFAULT_THREADS, out_n)):
                c = [str(rc_bin), model_path, "--threads", str(threads), "--write", str(out), str(cases_fa)]
                p = subprocess.run(c, capture_output=True, text=True)
                if p.returncode != 0:
                    print(f"[quick] region_cases -t {threads} failed: {p.stderr}", file=sys.stderr)
                    return 1
            r_diffs = _compare_files(out_1, out_n, f"region_cases_1t_vs_{DEFAULT_THREADS}t")
            if r_diffs:
                ok = False
                print(f"[quick] region_cases determinism DIFF: {r_diffs}")
            else:
                print(f"[quick] region_cases determinism MATCH (1t == {DEFAULT_THREADS}t)")
        else:
            print("[quick] region_cases skipped (binary or data missing)")

        # Optional vg_call_cases determinism
        vc_bin = _find_vg_call_cases_bin()
        vc_data = DATA_ROOT / "vg_call" / "vg_call_curated.tsv.gz"
        if vc_bin and vc_data.is_file():
            v1 = tmp_path / "vg_1t.tsv"
            vn = tmp_path / f"vg_{DEFAULT_THREADS}t.tsv"
            for threads, out in ((1, v1), (DEFAULT_THREADS, vn)):
                c = [str(vc_bin), str(vc_data), "--threads", str(threads), "--write", str(out)]
                p = subprocess.run(c, capture_output=True, text=True)
                if p.returncode != 0:
                    print(f"[quick] vg_call_cases -t {threads} failed: {p.stderr}", file=sys.stderr)
                    return 1
            v_diffs = _compare_files(v1, vn, f"vg_call_cases_1t_vs_{DEFAULT_THREADS}t")
            if v_diffs:
                ok = False
                print(f"[quick] vg_call_cases determinism DIFF: {v_diffs}")
            else:
                print(f"[quick] vg_call_cases determinism MATCH (1t == {DEFAULT_THREADS}t)")
        else:
            print("[quick] vg_call_cases skipped (binary or curated data missing)")

    return 0 if ok else 1


def _load_vg_call_tsv(path: Path) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    with _open_maybe_gz(path) as f:
        header: Optional[List[str]] = None
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                header = line[1:].split("\t")
                continue
            if header is None:
                header = line.split("\t")
                continue
            parts = line.split("\t")
            row = {k: (parts[i] if i < len(parts) else "") for i, k in enumerate(header)}
            rows.append(row)
    return rows


def _parse_vg_predictions(path: Path) -> Dict[str, str]:
    preds: Dict[str, str] = {}
    with open(path) as f:
        header: Optional[List[str]] = None
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                header = line[1:].split("\t")
                continue
            parts = line.split("\t")
            if header and "id" in header:
                rec = {k: (parts[i] if i < len(parts) else "") for i, k in enumerate(header)}
                seq = rec.get("pred", rec.get("consensus", rec.get("seq", "")))
                preds[rec["id"]] = seq
            elif len(parts) >= 2:
                preds[parts[0]] = parts[1]
    return preds


def cmd_vg_call(args: argparse.Namespace) -> int:
    vc_bin = _find_vg_call_cases_bin()
    if vc_bin is None:
        print("error: build/vg_call_cases not found", file=sys.stderr)
        return 1

    subset_map = {
        "curated": [DATA_ROOT / "vg_call" / "vg_call_curated.tsv.gz"],
        "chr20": [DATA_ROOT / "vg_call" / "vg_call_chr20.tsv.gz"],
        "chr21": [DATA_ROOT / "vg_call" / "vg_call_chr21.tsv.gz"],
        "all": [
            DATA_ROOT / "vg_call" / "vg_call_curated.tsv.gz",
            DATA_ROOT / "vg_call" / "vg_call_chr20.tsv.gz",
            DATA_ROOT / "vg_call" / "vg_call_chr21.tsv.gz",
        ],
    }
    inputs = [p for p in subset_map[args.subset] if p.is_file()]
    if not inputs:
        print(f"error: no input TSVs found for subset={args.subset}", file=sys.stderr)
        return 1

    out_dir = RUNS_ROOT / args.run / "vg_call"
    out_dir.mkdir(parents=True, exist_ok=True)
    pred_path = out_dir / "predictions.tsv"

    cmd = [
        str(vc_bin),
        "--threads", str(args.threads),
        "--backbone", str(args.backbone),
        "--write", str(pred_path),
    ]
    if args.model:
        cmd.extend(["--model", args.model])
    cmd.extend(str(p) for p in inputs)

    print(f"[vg-call] running {' '.join(cmd)}")
    timed = _run_timed(cmd)
    if timed["returncode"] != 0:
        print(timed["stderr"], file=sys.stderr)
        return timed["returncode"]

    preds = _parse_vg_predictions(pred_path)
    truth_rows: List[Dict[str, str]] = []
    for p in inputs:
        for row in _load_vg_call_tsv(p):
            row["pred"] = preds.get(row.get("id", ""), "")
            truth_rows.append(row)

    scored, summary = score_vg_call_records(truth_rows)
    summary["run"] = args.run
    summary["subset"] = args.subset
    summary["threads"] = args.threads
    summary["backbone"] = args.backbone
    summary["model"] = args.model or ""
    summary["wall_s"] = round(timed["wall_s"], 4)
    summary["rss_mb"] = round(timed["rss_mb"], 2)

    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    with open(out_dir / "scored.tsv", "w") as w:
        cols = ["id", "bucket", "event", "exact", "edits", "vote_edits", "called_edits", "vs_vote", "vs_called"]
        w.write("\t".join(cols) + "\n")
        for r in scored:
            w.write("\t".join(str(r[c]) for c in cols) + "\n")

    ov = summary["overall"]
    print(
        f"[vg-call] {ov['n']} strands: exact={ov['exact']} edits={ov['total_edits']} "
        f"vs_vote W/L/T={ov['vs_vote_win']}/{ov['vs_vote_loss']}/{ov['vs_vote_tie']} "
        f"vs_called W/L/T={ov['vs_called_win']}/{ov['vs_called_loss']}/{ov['vs_called_tie']} "
        f"({timed['wall_s']:.2f}s, {timed['rss_mb']:.1f} MiB)"
    )
    print(f"[vg-call] wrote {out_dir / 'summary.json'}")
    return 0


def cmd_regions(args: argparse.Namespace) -> int:
    rc_bin = _find_region_cases_bin()
    if rc_bin is None:
        print("error: build/tests/region_cases not found", file=sys.stderr)
        return 1

    data_dir = REPO_ROOT / "tests" / "data" / "regions"
    cases_fa = data_dir / "cases.fa.gz"
    model = args.model or _default_region_model()
    out_dir = RUNS_ROOT / args.run / "regions"
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_tsv = out_dir / "raw.tsv"
    scored_tsv = out_dir / "regions.tsv"

    cmd = [str(rc_bin), model, "--consensus", "--threads", str(args.threads), "--write", str(raw_tsv), str(cases_fa)]
    print(f"[regions] running {' '.join(cmd)}")
    timed = _run_timed(cmd)
    if timed["returncode"] != 0:
        print(timed["stderr"], file=sys.stderr)
        return timed["returncode"]

    score_script = REPO_ROOT / "tests" / "score_regions.py"
    sc_cmd = [sys.executable, str(score_script), str(data_dir), str(raw_tsv), "--write", str(scored_tsv), "--threads", str(args.threads)]
    print("[regions] running score_regions.py...")
    sc_proc = subprocess.run(sc_cmd, capture_output=True, text=True)
    print(sc_proc.stdout, end="")
    if sc_proc.stderr:
        print(sc_proc.stderr, end="", file=sys.stderr)

    n_cases = exact = missing = 0
    total_err = 0.0
    if scored_tsv.is_file():
        for line in scored_tsv.read_text().splitlines():
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            n_cases += 1
            e = float(parts[3])
            if e == 0:
                exact += 1
            elif e < 0:
                missing += 1
            else:
                total_err += e

    summary = {
        "run": args.run,
        "threads": args.threads,
        "model": model,
        "cases": n_cases,
        "exact": exact,
        "missing": missing,
        "total_errors": total_err,
        "score_exit": sc_proc.returncode,
        "wall_s": round(timed["wall_s"], 4),
        "rss_mb": round(timed["rss_mb"], 2),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[regions] wrote {out_dir / 'summary.json'}")
    return sc_proc.returncode


def _run_one_vntr(plegma_bin: Path, pkg_dir: Path, mode: str, timeout_s: int) -> Dict:
    region_id = pkg_dir.name
    in_fa = pkg_dir / "hap32.fa"
    if not in_fa.is_file() or in_fa.stat().st_size == 0:
        in_fa = pkg_dir / "hprc.fa.gz"
    if not in_fa.is_file():
        return {
            "region_id": region_id,
            "mode": mode,
            "ok": False,
            "status": "missing_input",
            "msa_len": 0,
            "max_seq_len": 0,
            "width_ratio": None,
            "wall_s": 0.0,
            "error": "no hap32.fa or hprc.fa.gz",
        }

    with _open_maybe_gz(in_fa) as f:
        input_records = parse_fasta_text(f.read())

    cmd = [str(plegma_bin), mode, "-r", "1", str(in_fa)]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
        wall_s = time.perf_counter() - t0
    except subprocess.TimeoutExpired:
        return {
            "region_id": region_id,
            "mode": mode,
            "ok": False,
            "status": "timeout",
            "msa_len": 0,
            "max_seq_len": max((len(s) for _, s in input_records), default=0),
            "width_ratio": None,
            "wall_s": round(time.perf_counter() - t0, 4),
            "error": f"timeout after {timeout_s}s",
        }

    if proc.returncode != 0:
        return {
            "region_id": region_id,
            "mode": mode,
            "ok": False,
            "status": "failed",
            "msa_len": 0,
            "max_seq_len": max((len(s) for _, s in input_records), default=0),
            "width_ratio": None,
            "wall_s": round(wall_s, 4),
            "error": (proc.stderr or f"exit {proc.returncode}").strip()[:300],
        }

    msa_records = parse_fasta_text(proc.stdout)
    val = validate_msa_rows(msa_records, input_records)
    return {
        "region_id": region_id,
        "mode": mode,
        "ok": val["ok"],
        "status": "ok" if val["ok"] else "mismatch",
        "msa_len": val["msa_len"],
        "max_seq_len": val["max_seq_len"],
        "width_ratio": val["width_ratio"],
        "wall_s": round(wall_s, 4),
        "error": "; ".join(val["errors"])[:300],
    }


def cmd_vntr(args: argparse.Namespace) -> int:
    plegma_bin = REPO_ROOT / "build" / "plegma"
    if not (plegma_bin.is_file() and os.access(plegma_bin, os.X_OK)):
        print(f"error: {plegma_bin} not found", file=sys.stderr)
        return 1

    regions_dir = DATA_ROOT / "vntr_eval" / "regions"
    if not regions_dir.is_dir():
        print(f"error: {regions_dir} not found", file=sys.stderr)
        return 1

    pkgs = sorted(p for p in regions_dir.iterdir() if p.is_dir() and (p / "region.json").is_file())
    modes = ["ref", "poa"] if args.mode == "both" else [args.mode]
    tasks = [(pkg, m) for m in modes for pkg in pkgs]

    out_dir = RUNS_ROOT / args.run / "vntr"
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[vntr] running {len(pkgs)} packages x {modes} with jobs={args.jobs}...")
    t0 = time.perf_counter()
    results: List[Dict] = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(_run_one_vntr, plegma_bin, pkg, m, args.timeout) for pkg, m in tasks]
        for fut in as_completed(futs):
            results.append(fut.result())
    wall_s = time.perf_counter() - t0
    results.sort(key=lambda r: (r["mode"], r["region_id"]))

    with open(out_dir / "vntr.tsv", "w") as w:
        cols = ["region_id", "mode", "status", "msa_len", "max_seq_len", "width_ratio", "wall_s", "error"]
        w.write("\t".join(cols) + "\n")
        for r in results:
            w.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")

    by_mode: Dict[str, Dict] = {}
    for m in modes:
        sub = [r for r in results if r["mode"] == m]
        ratios = [r["width_ratio"] for r in sub if r["width_ratio"] is not None]
        by_mode[m] = {
            "total": len(sub),
            "ok": sum(1 for r in sub if r["ok"]),
            "failed": sum(1 for r in sub if not r["ok"]),
            "mean_width_ratio": round(statistics.mean(ratios), 4) if ratios else None,
            "max_width_ratio": round(max(ratios), 4) if ratios else None,
            "total_wall_s": round(sum(r["wall_s"] for r in sub), 3),
        }

    summary = {
        "run": args.run,
        "jobs": args.jobs,
        "mode": args.mode,
        "packages": len(pkgs),
        "wall_s": round(wall_s, 3),
        "by_mode": by_mode,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    any_fail = False
    for m, s in by_mode.items():
        print(
            f"[vntr] {m}: {s['ok']}/{s['total']} ok, failed={s['failed']}, "
            f"mean_width={s['mean_width_ratio']}, max_width={s['max_width_ratio']}"
        )
        if s["failed"] > 0:
            any_fail = True
    print(f"[vntr] total wall={wall_s:.2f}s, wrote {out_dir / 'summary.json'}")
    return 1 if any_fail else 0


def cmd_gate(args: argparse.Namespace) -> int:
    base_dir = Path(args.base).expanduser().resolve()
    new_dir = Path(args.new).expanduser().resolve()
    res = gate_compare(base_dir, new_dir)
    print(f"[gate] checked: {', '.join(res['checked']) or '(none)'}")
    if res["ok"]:
        print("[gate] PASS (byte-for-byte match)")
        return 0
    print(f"[gate] DIFF ({len(res['diffs'])} items):")
    for d in res["diffs"][:50]:
        print(f"  - {d}")
    if len(res["diffs"]) > 50:
        print(f"  ... ({len(res['diffs']) - 50} more)")
    return 0 if args.expect_change else 1


def cmd_explain(args: argparse.Namespace) -> int:
    suite = args.suite.lower().replace("_", "-")
    case_id = args.case_id

    if suite == "vg-call":
        search_files = [
            DATA_ROOT / "vg_call" / "vg_call_curated.tsv.gz",
            DATA_ROOT / "vg_call" / "vg_call_chr20.tsv.gz",
            DATA_ROOT / "vg_call" / "vg_call_chr21.tsv.gz",
        ]
        if args.data:
            search_files = [Path(args.data)]
        found = None
        for p in search_files:
            if not p.is_file():
                continue
            for row in _load_vg_call_tsv(p):
                if row.get("id") == case_id:
                    found = (p, row)
                    break
            if found:
                break
        if not found:
            print(f"error: vg_call case not found: {case_id}", file=sys.stderr)
            return 1
        p, row = found
        pred = None
        if args.run:
            pp = RUNS_ROOT / args.run / "vg_call" / "predictions.tsv"
            if pp.is_file():
                pred = _parse_vg_predictions(pp).get(case_id)
        reads = [r for r in row.get("reads_csv", "").split(",") if r != ""]
        out = {
            "suite": "vg-call",
            "id": case_id,
            "source": str(p),
            "called": row.get("called"),
            "vg_vote": row.get("vg_vote"),
            "truth_h1": row.get("truth_h1"),
            "truth_h2": row.get("truth_h2"),
            "pred": pred,
            "bucket": length_bucket(row.get("called", "")),
            "event": classify_event(reads, row.get("called", "")),
            "n_reads": len(reads),
            "reads_preview": reads[:20],
        }
        print(json.dumps(out, indent=2))
        return 0

    if suite in ("region", "regions"):
        cases_fa = Path(args.data) if args.data else (REPO_ROOT / "tests" / "data" / "regions" / "cases.fa.gz")
        if not cases_fa.is_file():
            print(f"error: {cases_fa} not found", file=sys.stderr)
            return 1
        in_case = False
        lines: List[str] = []
        with _open_maybe_gz(cases_fa) as f:
            for raw in f:
                if raw.startswith(">ref "):
                    if in_case:
                        break
                    if f"name={case_id}" in raw or case_id in raw:
                        in_case = True
                if in_case:
                    lines.append(raw.rstrip("\n"))
        if not lines:
            print(f"error: region case not found: {case_id}", file=sys.stderr)
            return 1
        recs = parse_fasta_text("\n".join(lines))
        print(f"Region: {case_id}")
        print(f"Records: {len(recs)}")
        for h, s in recs[:10]:
            print(f"  >{h} (len={len(s)})")
        if len(recs) > 10:
            print(f"  ... ({len(recs) - 10} more records)")
        return 0

    if suite in ("vntr", "vntr-eval"):
        pkg = DATA_ROOT / "vntr_eval" / "regions" / case_id
        if not pkg.is_dir():
            print(f"error: vntr package not found: {pkg}", file=sys.stderr)
            return 1
        info = json.loads((pkg / "region.json").read_text()) if (pkg / "region.json").is_file() else {}
        files = {p.name: p.stat().st_size for p in sorted(pkg.iterdir()) if p.is_file()}
        print(json.dumps({"suite": "vntr-eval", "region_id": case_id, "files": files, "region": info}, indent=2))
        return 0

    print(f"error: unknown suite '{args.suite}' (use vg-call, regions, or vntr-eval)", file=sys.stderr)
    return 1


def cmd_bench(args: argparse.Namespace) -> int:
    dirs = [Path(d).expanduser().resolve() for d in args.dirs] if args.dirs else [REPO_ROOT]
    threads_list = [int(x.strip()) for x in args.threads.split(",") if x.strip()]
    repeats = max(1, args.n)

    rows = []
    for d in dirs:
        bin_path = d / "build" / "plegma"
        rc_bin = d / "build" / "tests" / "region_cases"
        if args.cmd:
            template = args.cmd
        elif rc_bin.is_file() and (REPO_ROOT / "tests" / "data" / "regions" / "cases.fa.gz").is_file():
            model = _default_region_model()
            cases = REPO_ROOT / "tests" / "data" / "regions" / "cases.fa.gz"
            template = f"{rc_bin} {model} --threads {{threads}} {cases}"
        elif bin_path.is_file():
            template = f"{bin_path} --version"
        else:
            print(f"error: no benchmarkable binary in {d}", file=sys.stderr)
            return 1

        for t in threads_list:
            wall_samples: List[float] = []
            cpu_samples: List[float] = []
            rss_samples: List[float] = []
            cmd_str = template.format(threads=t, dir=str(d))
            for _ in range(repeats):
                res = _run_timed(["sh", "-c", cmd_str], cwd=d)
                if res["returncode"] != 0:
                    print(f"error: bench failed (rc={res['returncode']}): {res['stderr']}", file=sys.stderr)
                    return res["returncode"]
                wall_samples.append(res["wall_s"])
                cpu_samples.append(res["user_s"] + res["sys_s"])
                rss_samples.append(res["rss_mb"])
            row = {
                "dir": d.name,
                "threads": t,
                "min_wall_s": round(min(wall_samples), 4),
                "med_wall_s": round(statistics.median(wall_samples), 4),
                "med_cpu_s": round(statistics.median(cpu_samples), 4),
                "peak_rss_mb": round(max(rss_samples), 2),
            }
            rows.append(row)
            print(
                f"{row['dir']}\tt={t}\tmin_wall={row['min_wall_s']:.4f}s\t"
                f"med_wall={row['med_wall_s']:.4f}s\tmed_cpu={row['med_cpu_s']:.4f}s\t"
                f"peak_rss={row['peak_rss_mb']:.2f}MiB"
            )

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(rows, indent=2) + "\n")
    return 0


# ---------------------------------------------------------------------------
# CLI parser
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="plgh.py", description="plegma unified evaluation & gating harness")
    sub = p.add_subparsers(dest="command", required=True)

    sp = sub.add_parser("quick", help="golden (200 cases, seed 1) + 1t vs all-core determinism")
    sp.add_argument("base", help="Baseline directory containing golden/")
    sp.add_argument("--model", default=None, help="Optional homopolymer model CSV")
    sp.set_defaults(func=cmd_quick)

    sp = sub.add_parser("vg-call", help="run and score build/vg_call_cases")
    sp.add_argument("--run", required=True, help="Run name under ~/plegma-data/runs/<NAME>/")
    sp.add_argument("--subset", choices=("curated", "chr20", "chr21", "all"), default="curated")
    sp.add_argument("--model", default=None)
    sp.add_argument("--backbone", choices=("0", "1"), default="0")
    sp.add_argument("--threads", type=int, default=DEFAULT_THREADS)
    sp.set_defaults(func=cmd_vg_call)

    sp = sub.add_parser("regions", help="run region_cases + score_regions.py")
    sp.add_argument("--run", required=True, help="Run name under ~/plegma-data/runs/<NAME>/")
    sp.add_argument("--threads", type=int, default=DEFAULT_THREADS)
    sp.add_argument("--model", default=None)
    sp.set_defaults(func=cmd_regions)

    sp = sub.add_parser("vntr", help="run plegma ref/poa across vntr_eval/regions packages")
    sp.add_argument("--run", required=True, help="Run name under ~/plegma-data/runs/<NAME>/")
    sp.add_argument("--jobs", type=int, default=DEFAULT_THREADS)
    sp.add_argument("--mode", choices=("ref", "poa", "both"), default="both")
    sp.add_argument("--timeout", type=int, default=120)
    sp.set_defaults(func=cmd_vntr)

    sp = sub.add_parser("gate", help="byte-for-byte comparison of golden, regions, vg_call")
    sp.add_argument("base")
    sp.add_argument("new")
    sp.add_argument("--expect-change", action="store_true")
    sp.set_defaults(func=cmd_gate)

    sp = sub.add_parser("explain", help="inspect a failing vg_call, region, or vntr-eval case")
    sp.add_argument("suite")
    sp.add_argument("case_id")
    sp.add_argument("--run", default=None)
    sp.add_argument("--data", default=None)
    sp.set_defaults(func=cmd_explain)

    sp = sub.add_parser("bench", help="portable paired min/median wall, CPU, peak-RSS benchmarker")
    sp.add_argument("dirs", nargs="*")
    sp.add_argument("-n", type=int, default=3)
    sp.add_argument("--threads", default="1,6,12,18")
    sp.add_argument("--cmd", default=None, help="Command template supporting {threads} and {dir}")
    sp.add_argument("--json-out", default=None)
    sp.set_defaults(func=cmd_bench)

    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
