#!/usr/bin/env python3
"""Capture a failing vg_call row, HG002 region, or vntr-eval package into a JSON case."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.cases.schema import (  # noqa: E402
    VALID_CATEGORIES,
    VALID_KINDS,
    VALID_STATUSES,
    validate_case,
)


def _slugify(text: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")
    return slug or "captured_case"


def _read_fasta(path: Path) -> tuple[list[str], list[str], list[int | None]]:
    """Read sequences, anchors, and strands from a FASTA file."""
    seqs: list[str] = []
    anchors: list[str] = []
    strands: list[int | None] = []
    cur_header = ""
    cur_seq: list[str] = []

    def _flush() -> None:
        if not cur_header:
            return
        seqs.append("".join(cur_seq))
        anc_m = re.search(r"\banchor=(both|left|right|inside)\b", cur_header, re.I)
        anchors.append(anc_m.group(1).lower() if anc_m else "both")
        str_m = re.search(r"\bstrand=([01])\b", cur_header)
        strands.append(int(str_m.group(1)) if str_m else None)

    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            cur_header = line[1:]
            cur_seq = []
        else:
            cur_seq.append(line)
    _flush()
    return seqs, anchors, strands


def build_case_dict(
    case_id: str,
    description: str,
    sequences: list[str],
    *,
    kind: str = "consensus",
    status: str = "xfail",
    source: str | None = None,
    anchors: list[str] | None = None,
    strands: list[int | None] | None = None,
    flanks: list[str] | None = None,
    options: dict[str, Any] | None = None,
    expect: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build and validate a single case dictionary."""
    inp: dict[str, Any] = {"sequences": list(sequences)}
    if anchors is not None:
        inp["anchors"] = list(anchors)
    if strands is not None:
        inp["strands"] = list(strands)
    if flanks is not None:
        inp["flanks"] = list(flanks)
    if options:
        inp["options"] = dict(options)

    exp = dict(expect) if expect else {"allow_empty": False, "must_be_deterministic": True}
    case: dict[str, Any] = {
        "id": _slugify(case_id),
        "description": description.strip() or f"Captured {kind} case {case_id}",
        "status": status,
        "kind": kind,
        "input": inp,
        "expect": exp,
    }
    if source:
        case["source"] = source

    errors = validate_case(case, prefix=case["id"])
    if errors:
        raise ValueError("Invalid captured case:\n  " + "\n  ".join(errors))
    return case


def capture_from_fasta(
    fasta_path: Path,
    category: str,
    case_id: str,
    description: str,
    *,
    kind: str = "consensus",
    status: str = "xfail",
    source: str | None = None,
    expected_consensus: list[str] | None = None,
    flanks_path: Path | None = None,
    options: dict[str, Any] | None = None,
    out_dir: Path | None = None,
) -> Path:
    """Capture a FASTA file into tests/cases/<category>/<case_id>.json."""
    if category not in VALID_CATEGORIES:
        raise ValueError(f"Unknown category {category!r}; expected one of {VALID_CATEGORIES}")
    seqs, anchors, strands = _read_fasta(fasta_path)
    flanks = None
    if flanks_path is not None and flanks_path.is_file():
        f_seqs, _, _ = _read_fasta(flanks_path)
        if len(f_seqs) >= 2:
            flanks = f_seqs[:2]
    has_non_default_anchor = any(a != "both" for a in anchors)
    has_strand = any(s is not None for s in strands)
    expect: dict[str, Any] = {"must_be_deterministic": True}
    if expected_consensus is not None:
        expect["consensus"] = list(expected_consensus)
    else:
        expect["allow_empty"] = False
        expect["min_parts"] = 1

    case = build_case_dict(
        case_id=case_id,
        description=description,
        sequences=seqs,
        kind=kind,
        status=status,
        source=source or str(fasta_path),
        anchors=anchors if has_non_default_anchor else None,
        strands=strands if has_strand else None,
        flanks=flanks,
        options=options,
        expect=expect,
    )
    target_dir = (out_dir or (_REPO_ROOT / "tests" / "cases")) / category
    target_dir.mkdir(parents=True, exist_ok=True)
    out_path = target_dir / f"{case['id']}.json"
    out_path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")
    return out_path


def capture_from_vg_row(
    row: dict[str, Any],
    case_id: str | None = None,
    status: str = "xfail",
    out_dir: Path | None = None,
) -> Path:
    """Capture a failing vg_call row dict into tests/cases/vg_call/<id>.json."""
    cid = _slugify(case_id or str(row.get("locus") or row.get("id") or "vg_call_case"))
    raw_seqs = row.get("sequences") or row.get("reads") or []
    seqs = ["" if str(s) == "*" else str(s) for s in raw_seqs]
    anchors = row.get("anchors")
    strands = row.get("strands")
    desc = str(row.get("description") or f"Captured vg_call failure at {cid}")
    expect: dict[str, Any] = {"must_be_deterministic": True, "allow_empty": False}
    if row.get("expected_consensus"):
        ec = row["expected_consensus"]
        ec_list = ["" if str(x) == "*" else str(x) for x in (ec if isinstance(ec, list) else [ec])]
        expect["consensus"] = ec_list
        if any(x == "" for x in ec_list):
            expect["allow_empty"] = True
    case = build_case_dict(
        case_id=cid,
        description=desc,
        sequences=seqs,
        kind=str(row.get("kind") or "consensus"),
        status=status,
        source=str(row.get("source") or "vg_call"),
        anchors=anchors,
        strands=strands,
        options=row.get("options"),
        expect=expect,
    )
    target_dir = (out_dir or (_REPO_ROOT / "tests" / "cases")) / "vg_call"
    target_dir.mkdir(parents=True, exist_ok=True)
    out_path = target_dir / f"{case['id']}.json"
    out_path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")
    return out_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Capture a minimal regression case JSON.")
    parser.add_argument("--category", required=True, choices=VALID_CATEGORIES)
    parser.add_argument("--id", required=True, help="Case id (slugified to ^[a-z0-9_]+$)")
    parser.add_argument("--description", required=True, help="Human-readable case description")
    parser.add_argument("--kind", default="consensus", choices=VALID_KINDS)
    parser.add_argument("--status", default="xfail", choices=VALID_STATUSES)
    parser.add_argument("--source", default="", help="Optional provenance string")
    parser.add_argument("--fasta", default="", help="Input FASTA file")
    parser.add_argument("--flanks", default="", help="Optional 2-sequence flanks FASTA (for ref)")
    parser.add_argument("--row-json", default="", help="Optional vg_call row JSON string or file")
    parser.add_argument("--expect-consensus", action="append", default=None)
    parser.add_argument("--out-dir", default=str(_REPO_ROOT / "tests" / "cases"))
    args = parser.parse_args(argv)

    out_dir = Path(args.out_dir)
    if args.row_json:
        rp = Path(args.row_json)
        raw = json.loads(rp.read_text(encoding="utf-8") if rp.is_file() else args.row_json)
        out = capture_from_vg_row(raw, case_id=args.id, status=args.status, out_dir=out_dir)
    elif args.fasta:
        out = capture_from_fasta(
            Path(args.fasta),
            category=args.category,
            case_id=args.id,
            description=args.description,
            kind=args.kind,
            status=args.status,
            source=args.source or None,
            expected_consensus=args.expect_consensus,
            flanks_path=Path(args.flanks) if args.flanks else None,
            out_dir=out_dir,
        )
    else:
        parser.error("Provide either --fasta or --row-json")
        return 2

    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
