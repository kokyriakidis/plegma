#!/usr/bin/env python3
"""Curate an extensive, stratified, zero-duplicate hard-site `vg call` truth test suite.

Reads full `vg_call_{chr20,chr21}.tsv.gz` datasets and `build/vg_call_cases` outputs,
deduplicates against existing `controls_pass.json` and `xfails_baseline.json`, caps JSON
read lengths so the committed test suite stays compact (~2-4 MB), and writes dedicated
per-stratum JSON files plus `tests/cases/vg_call/SUMMARY.md`.

Stdlib-only Python 3 (`python3 -I` safe).
"""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import os
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
sys.path.insert(0, str(SCRIPT_DIR))

from schema import validate_case  # noqa: E402


def max_hp(seq: str) -> int:
    if not seq or seq == "*":
        return 0
    best = cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def str_period(seq: str) -> int:
    if not seq or seq == "*" or len(seq) < 12:
        return 0
    for p in range(2, 7):
        run = 0
        for i in range(p, len(seq)):
            if seq[i] == seq[i - p]:
                run += 1
                if run >= max(10, 3 * p):
                    return p
            else:
                run = 0
    return 0


def case_id_of(raw_id: str) -> str:
    return (
        raw_id.replace(":", "_")
        .replace("-", "_")
        .replace(".", "_")
        .replace("+", "p")
        .lower()
    )


def make_case(row: list[str], reads: list[str], tag: str, status: str) -> dict[str, Any]:
    raw_id = row[0]
    t1 = "" if row[9] == "*" else row[9]
    t2 = "" if row[10] == "*" else row[10]
    exact = sorted({t1, t2})
    c: dict[str, Any] = {
        "id": case_id_of(raw_id),
        "description": (
            f"vg call {tag}: {raw_id} "
            f"(span={int(row[3]) - int(row[2])}, d_called={row[12]}, d_vg={row[13]}, d_plegma={row[14]})"
        ),
        "status": status,
        "kind": "consensus",
        "source": f"dumpP6:{raw_id}",
        "input": {
            "sequences": reads,
            "options": {"pinned": False, "polish_rounds": 50, "likely_rounds": 20},
        },
        "expect": {
            "exact_any": exact,
            "min_parts": 1,
            "max_parts": 1,
            "allow_empty": ("" in exact),
            "must_be_deterministic": True,
        },
    }
    validate_case(c)
    return c


def load_reads(data_dir: Path, wanted: set[str] | None = None) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for name in ("vg_call_chr20.tsv.gz", "vg_call_chr21.tsv.gz"):
        path = data_dir / name
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if wanted is None or f[0] in wanted:
                    out[f[0]] = [("" if r == "*" else r) for r in f[11].split(",")]
    return out


def load_results(paths: list[Path]) -> list[list[str]]:
    rows: list[list[str]] = []
    for path in paths:
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 15:
                    rows.append(f)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", type=Path, default=Path.home() / "plegma-data" / "vg_call")
    ap.add_argument("--results", type=Path, nargs="+", required=True)
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "tests" / "cases" / "vg_call")
    ap.add_argument("--max-read-len", type=int, default=2200)
    ap.add_argument("--max-total-read-bytes", type=int, default=25000)
    args = ap.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # Deduplicate against baseline files that stay untouched
    seen_ids: set[str] = set()
    for base_name in ("controls_pass.json", "xfails_baseline.json"):
        p = out_dir / base_name
        if p.exists():
            data = json.loads(p.read_text(encoding="utf-8"))
            for c in data.get("cases", []):
                seen_ids.add(c["id"])

    rows = load_results(args.results)
    # Build metadata without loading huge read arrays twice
    # First read lengths for candidate filtering
    all_reads = load_reads(args.data_dir)

    def compact(raw_id: str) -> bool:
        rds = all_reads.get(raw_id)
        if not rds:
            return False
        mx = max(len(r) for r in rds)
        tot = sum(len(r) for r in rds)
        return mx <= args.max_read_len and tot <= args.max_total_read_bytes

    def is_pass(r: list[str]) -> bool:
        return int(r[14]) == 0

    def pick_unique(pool: list[list[str]], limit: int, key_fn, tag: str) -> list[dict[str, Any]]:
        selected: list[dict[str, Any]] = []
        pool_sorted = sorted(pool, key=key_fn)
        for r in pool_sorted:
            if len(selected) >= limit:
                break
            cid = case_id_of(r[0])
            if cid in seen_ids:
                continue
            if not compact(r[0]):
                continue
            status = "pass" if is_pass(r) else "xfail"
            selected.append(make_case(r, all_reads[r[0]], tag, status))
            seen_ids.add(cid)
        return selected

    def span(r: list[str]) -> int:
        return int(r[3]) - int(r[2])

    def hp(r: list[str]) -> int:
        return max(max_hp(r[9]), max_hp(r[10]))

    def strp(r: list[str]) -> int:
        return max(str_period(r[9]), str_period(r[10]))

    def t_len_diff(r: list[str]) -> int:
        l1 = 0 if r[9] == "*" else len(r[9])
        l2 = 0 if r[10] == "*" else len(r[10])
        return abs(l1 - l2)

    def has_empty(r: list[str]) -> bool:
        return any(len(x) == 0 for x in all_reads.get(r[0], ()))

    # Curate 7 dedicated, rich hard-site files (balanced pass locks + xfail targets)
    suites: list[tuple[str, str, list[dict[str, Any]]]] = []

    # 1. hard_insertion_span0.json (span == 0 insertion & empty-mix)
    s0_xf = [r for r in rows if span(r) == 0 and int(r[14]) > 0 and int(r[13]) == 0]
    s0_ok = [r for r in rows if span(r) == 0 and int(r[14]) == 0 and (int(r[12]) > 0 or int(r[13]) > 0)]
    c_s0 = (
        pick_unique(s0_ok, 14, lambda r: (-(int(r[12]) + int(r[13])), r[0]), "span0_hard_pass")
        + pick_unique(s0_xf, 14, lambda r: (-(int(r[14]) - int(r[13])), r[0]), "span0_hard_xfail")
    )
    suites.append(("hard_insertion_span0.json", "Hard `span == 0` insertion & empty-mix sites", c_s0))

    # 2. hard_tiny_span1_2.json (1-2 bp SNPs/indels/empty-mix)
    s12_ok = [r for r in rows if 1 <= span(r) <= 2 and int(r[14]) == 0 and (int(r[12]) > 0 or int(r[13]) > 0)]
    s12_xf = [r for r in rows if 1 <= span(r) <= 2 and int(r[14]) > 0 and int(r[13]) == 0]
    c_s12 = (
        pick_unique(s12_ok, 14, lambda r: (-(int(r[12]) + int(r[13])), r[0]), "span1_2_hard_pass")
        + pick_unique(s12_xf, 14, lambda r: (-(int(r[14]) - int(r[13])), r[0]), "span1_2_hard_xfail")
    )
    suites.append(("hard_tiny_span1_2.json", "Hard `1-2 bp` SNP, deletion, and empty-mix sites", c_s12))

    # 3. hard_short_span3_10.json (3-10 bp indels/repeats)
    s310_ok = [r for r in rows if 3 <= span(r) <= 10 and int(r[14]) == 0 and (int(r[12]) > 0 or int(r[13]) > 0)]
    s310_xf = [r for r in rows if 3 <= span(r) <= 10 and int(r[14]) > 0 and int(r[13]) == 0]
    c_s310 = (
        pick_unique(s310_ok, 12, lambda r: (-(int(r[12]) + int(r[13])), r[0]), "span3_10_hard_pass")
        + pick_unique(s310_xf, 12, lambda r: (-(int(r[14]) - int(r[13])), r[0]), "span3_10_hard_xfail")
    )
    suites.append(("hard_short_span3_10.json", "Hard `3-10 bp` indel, short repeat, and HP sites", c_s310))

    # 4. hard_mid_span11_100.json (11-100 bp indels/compound repeats)
    s11_ok = [r for r in rows if 11 <= span(r) <= 100 and int(r[14]) == 0 and (int(r[12]) > 0 or int(r[13]) > 0)]
    s11_xf = [r for r in rows if 11 <= span(r) <= 100 and int(r[14]) > 0 and int(r[13]) == 0]
    c_s11 = (
        pick_unique(s11_ok, 12, lambda r: (-(int(r[12]) + int(r[13])), r[0]), "span11_100_hard_pass")
        + pick_unique(s11_xf, 14, lambda r: (-(int(r[14]) - int(r[13])), r[0]), "span11_100_hard_xfail")
    )
    suites.append(("hard_mid_span11_100.json", "Hard `11-100 bp` indel and compound repeat sites", c_s11))

    # 5. hard_long_non_hp9.json (>100 bp windows with hp < 9 — non-HP9 errors & fixes)
    lnh_ok = [r for r in rows if span(r) > 100 and hp(r) < 9 and int(r[14]) == 0 and (int(r[12]) > 0 or int(r[13]) > 0)]
    lnh_xf = [r for r in rows if span(r) > 100 and hp(r) < 9 and int(r[14]) > 0 and int(r[13]) == 0]
    c_lnh = (
        pick_unique(lnh_ok, 10, lambda r: (-(int(r[12]) + int(r[13])), r[0]), "long_non_hp9_pass")
        + pick_unique(lnh_xf, 16, lambda r: (-(int(r[14]) - int(r[13])), r[0]), "long_non_hp9_xfail")
    )
    suites.append(("hard_long_non_hp9.json", "Hard `>100 bp` non-HP9 (`max_hp < 9`) sites", c_lnh))

    # 6. hard_long_str_vntr.json (>100 bp STR/VNTR tandem repeats & large fixes)
    lstr_ok = [r for r in rows if span(r) > 100 and strp(r) >= 2 and int(r[14]) == 0 and (int(r[12]) > 0 or int(r[13]) > 0)]
    lstr_xf = [r for r in rows if span(r) > 100 and strp(r) >= 2 and int(r[14]) > 0 and int(r[13]) == 0]
    c_lstr = (
        pick_unique(lstr_ok, 8, lambda r: (-(int(r[12]) + int(r[13])), r[0]), "long_str_pass")
        + pick_unique(lstr_xf, 10, lambda r: (-(int(r[14]) - int(r[13])), r[0]), "long_str_xfail")
    )
    suites.append(("hard_long_str_vntr.json", "Hard `>100 bp` STR/VNTR tandem repeat sites", c_lstr))

    # 7. hard_het_indels.json (heterozygous indel |len(h1) - len(h2)| >= 10)
    het_ok = [r for r in rows if t_len_diff(r) >= 10 and int(r[14]) == 0]
    het_xf = [r for r in rows if t_len_diff(r) >= 10 and int(r[14]) > 0 and int(r[13]) == 0]
    c_het = (
        pick_unique(het_ok, 10, lambda r: (-t_len_diff(r), -(int(r[12]) + int(r[13])), r[0]), "het_indel_pass")
        + pick_unique(het_xf, 8, lambda r: (-(int(r[14]) - int(r[13])), -t_len_diff(r), r[0]), "het_indel_xfail")
    )
    suites.append(("hard_het_indels.json", "Hard heterozygous indel (`|h1 - h2| >= 10 bp`) sites", c_het))

    summary_lines = [
        "# `vg call` Hard-Site Q100 Truth Test Suite",
        "",
        "Curated by `scripts/cases/curate_vg_call_hard.py` from all **46,762** benchmarked real `vg call`",
        "window strands (`chr20`: 30,270; `chr21`: 16,492; Q100 truth haplotypes, `pinned=False`,",
        "`polish_rounds=50`, `likely_rounds=20`).",
        "",
        "| File | Description | Pass | Xfail | Total | Size (KB) |",
        "|---|---|---:|---:|---:|---:|",
    ]
    total_bytes = 0
    total_pass = 0
    total_xfail = 0

    for fname, desc, cases in suites:
        path = out_dir / fname
        payload = {"category": "vg_call", "cases": cases}
        text = json.dumps(payload, indent=2) + "\n"
        path.write_text(text, encoding="utf-8")
        sz = path.stat().st_size
        n_p = sum(1 for c in cases if c["status"] == "pass")
        n_x = sum(1 for c in cases if c["status"] == "xfail")
        total_bytes += sz
        total_pass += n_p
        total_xfail += n_x
        summary_lines.append(f"| `{fname}` | {desc} | {n_p} | {n_x} | {len(cases)} | {sz / 1024:.1f} |")

    for base_name, desc in [
        ("controls_pass.json", "Wave 1 baseline passing controls (`plegma` beats `vg_vote`) + Wave 4 promotions"),
        ("xfails_baseline.json", "Wave 1 baseline `xfail` targets"),
    ]:
        p = out_dir / base_name
        if p.exists():
            d = json.loads(p.read_text(encoding="utf-8"))
            cases = d.get("cases", [])
            sz = p.stat().st_size
            n_p = sum(1 for c in cases if c["status"] == "pass")
            n_x = sum(1 for c in cases if c["status"] == "xfail")
            total_bytes += sz
            total_pass += n_p
            total_xfail += n_x
            summary_lines.append(f"| `{base_name}` | {desc} | {n_p} | {n_x} | {len(cases)} | {sz / 1024:.1f} |")

    summary_lines += [
        "",
        f"**Total `vg_call` registry**: **{total_pass + total_xfail}** unique real Q100-truth cases "
        f"(**{total_pass} pass**, **{total_xfail} xfail**), **{total_bytes / 1024:.1f} KB** on disk.",
        "",
        "Run with:",
        "```bash",
        "python3 -I scripts/cases/run_cases.py --categories vg_call --strict-xpass",
        "```",
    ]
    (out_dir / "SUMMARY.md").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    print("\n".join(summary_lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
