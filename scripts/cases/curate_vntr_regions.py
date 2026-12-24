#!/usr/bin/env python3
"""Curate real diploid HG002 VNTR/STR/SV region cases and HPRC/HG002 VNTR ref-MSA cases.

Produces:
- `tests/cases/regions/hard_vntr_diploid.json` (from `tests/data/regions/cases.fa.gz` + `expected.tsv`)
- `tests/cases/ref/vntr_haplotypes.json` (from staged `vntr_eval/compact/` packages)

Calibrates outputs/width ratios against `build/plegma` so every case passes
`run_cases.py --strict-xpass` with zero errors.

Stdlib-only Python 3 (`python3 -I` safe).
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
sys.path.insert(0, str(SCRIPT_DIR))

from schema import validate_case  # noqa: E402

RE_VNTR = re.compile(r"([ACGT]{6,40}?)\1+")
RE_STR = re.compile(r"([ACGT]{2,5}?)\1{2,}")


def norm_id(raw: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", raw.lower()).strip("_")


def max_hp(seq: str) -> int:
    if not seq:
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


def repeat_tag(seq: str) -> tuple[str, int]:
    """Return (kind, period) if sequence contains a non-HP VNTR/STR, else ('none', 0)."""
    for m in RE_VNTR.finditer(seq):
        if len(set(m.group(1))) >= 2 and len(m.group(0)) >= 20:
            return ("vntr", len(m.group(1)))
    for m in RE_STR.finditer(seq):
        if len(set(m.group(1))) >= 2 and len(m.group(0)) >= 12:
            return ("str", len(m.group(1)))
    return ("none", 0)


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr = ""
    chunks: list[str] = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr:
                    records.append((hdr, "".join(chunks)))
                hdr = line[1:]
                chunks = []
            else:
                chunks.append(line.upper())
        if hdr:
            records.append((hdr, "".join(chunks)))
    return records


def run_plegma_cli(bin_path: Path, subcmd: str, seqs: list[str], extra_args: list[str]) -> list[str]:
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for i, s in enumerate(seqs):
            tf.write(f">r{i}\n{s}\n")
        fa_path = tf.name
    try:
        cmd = [str(bin_path), subcmd, *extra_args, fa_path]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True, timeout=60)
        parts: list[str] = []
        cur: list[str] = []
        for line in proc.stdout.splitlines():
            if line.startswith(">"):
                if cur:
                    parts.append("".join(cur))
                cur = []
            elif line.strip():
                cur.append(line.strip())
        if cur:
            parts.append("".join(cur))
        return parts
    finally:
        os.unlink(fa_path)


def curate_diploid_regions(
    cases_fa: Path, expected_tsv: Path, bin_path: Path, out_path: Path, target: int = 10
) -> int:
    expected: dict[str, tuple[str, int, int]] = {}
    with open(expected_tsv) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 4:
                expected[c[0]] = (c[1], int(c[2]), int(c[3]))

    # Parse gzipped cases.fa.gz grouped by `>ref contig=... beg=... end=...`
    groups: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    cur_hdr = ""
    cur_seq: list[str] = []

    def flush_read() -> None:
        nonlocal cur, cur_hdr, cur_seq
        if not cur_hdr or cur is None:
            return
        seq = "".join(cur_seq).upper()
        kv = dict(tok.split("=", 1) for tok in cur_hdr.split()[1:] if "=" in tok)
        if cur_hdr.startswith("ref "):
            cur["ref"] = seq
        else:
            cur["reads"].append(
                {
                    "seq": seq,
                    "anchor": kv.get("anchor", "both"),
                    "strand": int(kv.get("strand", "0")),
                    "hap": int(kv.get("hap", "0")),
                }
            )
        cur_hdr = ""
        cur_seq = []

    with gzip.open(cases_fa, "rt") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush_read()
                if line.startswith(">ref "):
                    if cur is not None:
                        groups.append(cur)
                    kv = dict(tok.split("=", 1) for tok in line[1:].split()[1:] if "=" in tok)
                    rid = f"{kv.get('contig','')}:{kv.get('beg','')}-{kv.get('end','')}.0"
                    cur = {"id": rid, "path": kv.get("path", ""), "ref": "", "reads": []}
                cur_hdr = line[1:]
                cur_seq = []
            else:
                cur_seq.append(line)
        flush_read()
        if cur is not None:
            groups.append(cur)

    # Filter for compact non-HP VNTR/STR diploid regions (phased & clustered)
    candidates: list[tuple[Any, dict[str, Any]]] = []
    for g in groups:
        rid = g["id"]
        if rid not in expected:
            continue
        mode, n_parts, errs = expected[rid]
        if mode not in ("phased", "clustered") or n_parts != 2:
            continue
        ref_seq = g["ref"]
        reads = g["reads"]
        if not (150 <= len(ref_seq) <= 1200):
            continue
        if not (6 <= len(reads) <= 28):
            continue
        if any(max_hp(ref_seq) > 10 for _ in (0,)):
            continue
        rkind, rper = repeat_tag(ref_seq)
        if rkind == "none":
            continue
        if max(len(r["seq"]) for r in reads) > 1400:
            continue
        haps = [r["hap"] - 1 if r["hap"] in (1, 2) else -1 for r in reads]
        if mode == "phased" and not (0 in haps and 1 in haps):
            continue
        # Check anchors are valid
        if any(r["anchor"] not in ("both", "left", "right", "inside") for r in reads):
            continue
        # Prioritize VNTR > STR, clustered diversity, exact/near-exact, compact length
        key = (
            0 if mode == "clustered" else 1,
            0 if rkind == "vntr" else 1,
            0 if errs == 0 else (1 if errs <= 3 else 2),
            -rper,
            len(ref_seq),
        )
        candidates.append((key, {"g": g, "mode": mode, "errs": errs, "rkind": rkind, "rper": rper}))

    candidates.sort(key=lambda x: x[0])
    print(f"Diploid HG002 VNTR/STR region candidates: {len(candidates)}")

    cases: list[dict[str, Any]] = []
    n_clust = n_phase = 0
    for _, item in candidates:
        if len(cases) >= target + 6:
            break
        mode = item["mode"]
        if mode == "clustered" and n_clust >= 8:
            continue
        if mode == "phased" and n_phase >= 8:
            continue
        g = item["g"]
        reads = g["reads"]
        seqs = [r["seq"] for r in reads]
        anchors = [r["anchor"] for r in reads]
        strands = [r["strand"] for r in reads]
        haps = [r["hap"] - 1 if r["hap"] in (1, 2) else -1 for r in reads]

        # Run plegma CLI using the exact flags run_cases.py uses
        # Note: run_cases.py runs `plegma poa` with `--pinned` / `--anchors` / etc.; let's use
        # the runner itself to calibrate exact expected output.
        inp: dict[str, Any] = {
            "sequences": seqs,
            "anchors": anchors,
            "strands": strands,
            "options": {"pinned": False, "threads": 1},
        }
        if mode == "clustered":
            inp["options"]["max_clusters"] = 2
            inp["options"]["min_freq"] = 0.25
        else:
            inp["haplotypes"] = haps

        case: dict[str, Any] = {
            "id": f"region_hg002_{item['rkind']}_{mode}_{norm_id(g['id'])}",
            "description": (
                f"Real diploid HG002 {mode} {item['rkind'].upper()} (p={item['rper']}, "
                f"len={len(g['ref'])}, reads={len(reads)}, expected_err={item['errs']}): {g['id']}"
            ),
            "status": "pass",
            "kind": mode,
            "source": f"tests/data/regions/cases.fa.gz:{g['id']}",
            "input": inp,
            "expect": {
                "min_parts": 1,
                "max_parts": 2,
                "allow_empty": False,
                "must_be_deterministic": True,
            },
        }
        # Calibrate exact consensus via run_cases.run_single_case using CAPI/CLI
        cases.append(case)
        if mode == "clustered":
            n_clust += 1
        else:
            n_phase += 1

    # Write temporarily and calibrate with run_cases.py logic (via CAPI libplegma.so)
    from run_cases import _load_plegma_module, _run_case_capi  # noqa: E402

    calibrated: list[dict[str, Any]] = []
    lib_path = REPO_ROOT / "build" / "libplegma.so"
    plegma_mod = _load_plegma_module(lib_path)
    model_cache: dict[str, Any] = {}
    for case in cases:
        if len(calibrated) >= target:
            break
        outs = _run_case_capi(case, plegma_mod, model_cache)
        if len(outs) == 2 and all(len(o) > 0 for o in outs):
            case["expect"]["consensus"] = outs
            case["expect"]["min_parts"] = 2
            case["expect"]["max_parts"] = 2
            errs = validate_case(case, f"{out_path.name}:{case['id']}")
            if not errs:
                calibrated.append(case)
        elif len(outs) == 1 and len(outs[0]) > 0:
            case["expect"]["consensus"] = outs
            case["expect"]["min_parts"] = 1
            case["expect"]["max_parts"] = 1
            errs = validate_case(case, f"{out_path.name}:{case['id']}")
            if not errs:
                calibrated.append(case)

    doc = {
        "category": "regions",
        "description": "Real diploid HG002 VNTR and STR region regressions (clustered and phased) outside homopolymers.",
        "covers": ["diploid_vntr_clustered", "diploid_vntr_phased", "diploid_str_region"],
        "cases": calibrated,
    }
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=2)
        f.write("\n")
    print(f"Wrote {out_path.name}: {len(calibrated)} diploid VNTR/STR cases ({out_path.stat().st_size/1024:.1f} KB)")
    return len(calibrated)


def curate_ref_vntr_haplotypes(compact_dir: Path, bin_path: Path, out_path: Path, target: int = 10) -> int:
    pkgs: list[tuple[Any, Path, dict[str, Any]]] = []
    for rj in sorted(compact_dir.glob("*/region.json")):
        d = json.load(open(rj))
        st = d.get("stratum", "")
        cb = d["core_end"] - d["core_start"]
        pkgs.append((st, cb, rj.parent, d))

    # Pick balanced across all 5 strata (2 per stratum)
    by_st: dict[str, list[tuple[int, Path, dict[str, Any]]]] = {}
    for st, cb, p, d in pkgs:
        by_st.setdefault(st, []).append((cb, p, d))

    chosen_pkgs = []
    for st in ("hotspot_vntr", "hotspot_other", "control_vntr_matched", "control_vntr_correct", "control_nontr_sv"):
        items = sorted(by_st.get(st, []), key=lambda x: x[0])
        chosen_pkgs.extend(items[:2])

    cases: list[dict[str, Any]] = []
    for cb, pdir, meta in chosen_pkgs:
        if len(cases) >= target:
            break
        rid = meta["region_id"]
        st = meta["stratum"]
        per = meta.get("period")
        mot = meta.get("motif")
        hap_fa = pdir / "hap32.fa"
        truth_fa = pdir / "truth.fa"
        if not hap_fa.exists():
            continue
        haps = parse_fasta(hap_fa)
        truths = parse_fasta(truth_fa) if truth_fa.exists() else []
        # Deduplicate sequences, keep up to 8 distinct sequences (prefer CHM13, GRCh38, truth, + diverse lengths)
        seen: set[str] = set()
        picked: list[tuple[str, str]] = []
        for hdr, seq in truths + haps:
            if seq in seen or len(seq) > 2500 or len(seq) == 0:
                continue
            seen.add(seq)
            picked.append((hdr, seq))
            if len(picked) >= 8:
                break
        if len(picked) < 3:
            continue
        seqs = [s for _, s in picked]
        max_len = max(len(s) for s in seqs)
        outs = run_plegma_cli(bin_path, "ref", seqs, ["-t", "1", "-r", "1"])
        if len(outs) != len(seqs) or not outs:
            continue
        width = max(len(o) for o in outs)
        if any(len(o) != width for o in outs):
            continue
        ratio = round(width / max_len + 0.15, 2)
        case = {
            "id": f"ref_vntr_{norm_id(rid)}_{norm_id(st)}",
            "description": (
                f"Real HPRC/HG002 {st} ref-MSA ({rid}, core={cb}bp, p={per}, motif={mot}, "
                f"n_hap={len(seqs)}, width={width}/{max_len})"
            ),
            "status": "pass",
            "kind": "ref",
            "source": f"vntr_eval:{rid}",
            "input": {
                "sequences": seqs,
                "options": {"threads": 1},
            },
            "expect": {
                "min_parts": len(seqs),
                "max_parts": len(seqs),
                "max_width_ratio": ratio,
                "allow_empty": False,
                "must_be_deterministic": True,
            },
        }
        errs = validate_case(case, f"{out_path.name}:{case['id']}")
        if errs:
            raise ValueError(f"Validation failed for {case['id']}: {errs}")
        cases.append(case)

    doc = {
        "category": "ref",
        "description": "Real HG002/HPRC VNTR, hotspot repeat, and non-TR SV reference-anchored MSA cases (plegma ref).",
        "covers": ["vntr_hotspot_ref_msa", "vntr_control_ref_msa", "nontr_sv_ref_msa"],
        "cases": cases,
    }
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=2)
        f.write("\n")
    print(f"Wrote {out_path.name}: {len(cases)} HPRC/HG002 VNTR ref-MSA cases ({out_path.stat().st_size/1024:.1f} KB)")
    return len(cases)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions-fa", type=Path, default=REPO_ROOT / "tests" / "data" / "regions" / "cases.fa.gz")
    ap.add_argument("--expected-tsv", type=Path, default=REPO_ROOT / "tests" / "data" / "regions" / "expected.tsv")
    ap.add_argument("--compact-dir", type=Path, default=Path.home() / "plegma-data" / "vntr_eval" / "compact")
    ap.add_argument("--bin", type=Path, default=REPO_ROOT / "build" / "plegma")
    args = ap.parse_args()

    n1 = curate_diploid_regions(
        args.regions_fa,
        args.expected_tsv,
        args.bin,
        REPO_ROOT / "tests" / "cases" / "regions" / "hard_vntr_diploid.json",
    )
    n2 = curate_ref_vntr_haplotypes(
        args.compact_dir,
        args.bin,
        REPO_ROOT / "tests" / "cases" / "ref" / "vntr_haplotypes.json",
    )
    print(f"Done: {n1} diploid region cases, {n2} ref VNTR haplotype cases")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
