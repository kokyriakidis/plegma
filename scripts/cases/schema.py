"""Strict schema validation and expectation evaluation for plegma regression cases."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Iterable

VALID_CATEGORIES: tuple[str, ...] = (
    "vg_call",
    "regions",
    "poa",
    "ref",
    "clustered",
    "phased",
    "polish",
    "homopolymer",
    "capi",
)
VALID_STATUSES: tuple[str, ...] = ("pass", "xfail")
VALID_KINDS: tuple[str, ...] = (
    "consensus",
    "poa",
    "ref",
    "clustered",
    "phased",
)
VALID_ANCHORS: tuple[str, ...] = ("both", "left", "right", "inside")

ALLOWED_TOP_KEYS: frozenset[str] = frozenset(
    {"category", "cases", "description", "covers"}
)
ALLOWED_CASE_KEYS: frozenset[str] = frozenset(
    {"id", "description", "status", "kind", "source", "input", "expect"}
)
ALLOWED_EXPECT_KEYS: frozenset[str] = frozenset(
    {
        "consensus",
        "exact_any",
        "max_edit_distance",
        "max_width_ratio",
        "min_parts",
        "max_parts",
        "allow_empty",
        "must_be_deterministic",
        "allow_error",
    }
)
ALLOWED_INPUT_OPTIONS: frozenset[str] = frozenset(
    {
        "pinned",
        "polish_rounds",
        "likely_rounds",
        "max_clusters",
        "min_freq",
        "homopolymer_model",
        "min_cover",
        "match",
        "mismatch",
        "gap_open1",
        "gap_extend1",
        "gap_open2",
        "gap_extend2",
        "band_b",
        "band_f",
        "band_max",
        "noise_run",
        "two_lengths_db",
        "threads",
        "batch_size",
        "strand",
        "order",
        "mode",
        "backend",
        "output_mode",
        "include_consensus",
    }
)

CASE_ID_RE = re.compile(r"^[a-z0-9_]+$")

RESULT_VALUES: tuple[str, ...] = (
    "PASS",
    "FAIL",
    "XFAIL",
    "XPASS",
    "CALIBRATION_FAIL",
    "SKIP",
)


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_num(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _is_nonempty_str(value: Any) -> bool:
    return isinstance(value, str) and bool(value.strip())


def edit_distance(a: str, b: str) -> int:
    """Compute Levenshtein edit distance between two strings (stdlib-only)."""
    if a == b:
        return 0
    la, lb = len(a), len(b)
    if la == 0:
        return lb
    if lb == 0:
        return la
    if la < lb:
        a, b = b, a
        la, lb = lb, la
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        ca = a[i - 1]
        cur = [i] + [0] * lb
        for j in range(1, lb + 1):
            cost = 0 if ca == b[j - 1] else 1
            v = prev[j] + 1
            ins = cur[j - 1] + 1
            sub = prev[j - 1] + cost
            if ins < v:
                v = ins
            if sub < v:
                v = sub
            cur[j] = v
        prev = cur
    return prev[lb]


def _validate_case_input(case: dict[str, Any], prefix: str, errors: list[str]) -> None:
    kind = case.get("kind")
    inp = case.get("input")
    if not isinstance(inp, dict):
        errors.append(f"{prefix}.input must be an object")
        return

    seqs = inp.get("sequences")
    if not isinstance(seqs, list):
        errors.append(f"{prefix}.input.sequences must be a list of strings")
    else:
        for i, s in enumerate(seqs):
            if not isinstance(s, str):
                errors.append(f"{prefix}.input.sequences[{i}] must be a string")

    n_seqs = len(seqs) if isinstance(seqs, list) else None

    if "anchors" in inp and inp["anchors"] is not None:
        anchors = inp["anchors"]
        if not isinstance(anchors, list):
            errors.append(f"{prefix}.input.anchors must be a list")
        else:
            if n_seqs is not None and len(anchors) != n_seqs:
                errors.append(
                    f"{prefix}.input.anchors length {len(anchors)} != sequences length {n_seqs}"
                )
            for i, a in enumerate(anchors):
                if isinstance(a, str):
                    if a.lower() not in VALID_ANCHORS:
                        errors.append(
                            f"{prefix}.input.anchors[{i}] must be one of {VALID_ANCHORS}, got {a!r}"
                        )
                elif _is_int(a):
                    if not 0 <= a <= 3:
                        errors.append(
                            f"{prefix}.input.anchors[{i}] int must be in 0..3, got {a!r}"
                        )
                else:
                    errors.append(
                        f"{prefix}.input.anchors[{i}] must be anchor string or int 0..3"
                    )

    if "strands" in inp and inp["strands"] is not None:
        strands = inp["strands"]
        if not isinstance(strands, list):
            errors.append(f"{prefix}.input.strands must be a list")
        else:
            if n_seqs is not None and len(strands) != n_seqs:
                errors.append(
                    f"{prefix}.input.strands length {len(strands)} != sequences length {n_seqs}"
                )
            for i, st in enumerate(strands):
                if st is None:
                    continue
                if not _is_int(st) or st not in (0, 1, 2):
                    errors.append(
                        f"{prefix}.input.strands[{i}] must be 0, 1, 2, or null, got {st!r}"
                    )

    if "haplotypes" in inp and inp["haplotypes"] is not None:
        haps = inp["haplotypes"]
        if not isinstance(haps, list):
            errors.append(f"{prefix}.input.haplotypes must be a list")
        else:
            if n_seqs is not None and len(haps) != n_seqs:
                errors.append(
                    f"{prefix}.input.haplotypes length {len(haps)} != sequences length {n_seqs}"
                )
            for i, h in enumerate(haps):
                if h is None:
                    continue
                if not _is_int(h) or h not in (-1, 0, 1):
                    errors.append(
                        f"{prefix}.input.haplotypes[{i}] must be -1, 0, 1, or null, got {h!r}"
                    )
    elif kind == "phased":
        errors.append(f"{prefix}.input.haplotypes is required for kind 'phased'")

    if "flanks" in inp and inp["flanks"] is not None:
        flanks = inp["flanks"]
        if (
            not isinstance(flanks, list)
            or len(flanks) != 2
            or not all(isinstance(f, str) for f in flanks)
        ):
            errors.append(
                f"{prefix}.input.flanks must be a 2-element list of strings [left, right]"
            )

    if "options" in inp and inp["options"] is not None:
        opts = inp["options"]
        if not isinstance(opts, dict):
            errors.append(f"{prefix}.input.options must be an object")
        else:
            for k, v in opts.items():
                if k not in ALLOWED_INPUT_OPTIONS:
                    errors.append(f"{prefix}.input.options has unknown key {k!r}")
                elif k == "pinned" and not isinstance(v, bool) and not _is_int(v):
                    errors.append(f"{prefix}.input.options.pinned must be bool or int")
                elif k in (
                    "polish_rounds",
                    "likely_rounds",
                    "max_clusters",
                    "min_cover",
                    "threads",
                    "batch_size",
                ) and not _is_int(v):
                    errors.append(f"{prefix}.input.options.{k} must be an integer")
                elif k in ("min_freq", "band_f", "two_lengths_db") and not _is_num(v):
                    errors.append(f"{prefix}.input.options.{k} must be a number")
                elif k == "homopolymer_model" and v is not None and not isinstance(v, str):
                    errors.append(
                        f"{prefix}.input.options.homopolymer_model must be a string or null"
                    )
                elif k == "backend" and v not in ("capi", "cli"):
                    errors.append(
                        f"{prefix}.input.options.backend must be 'capi' or 'cli'"
                    )


def _validate_case_expect(expect: Any, prefix: str, errors: list[str]) -> None:
    if not isinstance(expect, dict):
        errors.append(f"{prefix}.expect must be an object")
        return
    if not expect:
        errors.append(f"{prefix}.expect must not be empty")
        return

    unknown = set(expect.keys()) - ALLOWED_EXPECT_KEYS
    if unknown:
        errors.append(f"{prefix}.expect has unknown keys: {sorted(unknown)}")

    if "consensus" in expect:
        val = expect["consensus"]
        if not isinstance(val, list) or not all(isinstance(x, str) for x in val):
            errors.append(f"{prefix}.expect.consensus must be a list of strings")

    if "exact_any" in expect:
        val = expect["exact_any"]
        if not isinstance(val, list) or not val or not all(isinstance(x, str) for x in val):
            errors.append(f"{prefix}.expect.exact_any must be a non-empty list of strings")

    if "max_edit_distance" in expect:
        val = expect["max_edit_distance"]
        if not _is_int(val) or val < 0:
            errors.append(f"{prefix}.expect.max_edit_distance must be an integer >= 0")

    if "max_width_ratio" in expect:
        val = expect["max_width_ratio"]
        if not _is_num(val) or val <= 0:
            errors.append(f"{prefix}.expect.max_width_ratio must be a number > 0")

    if "min_parts" in expect:
        val = expect["min_parts"]
        if not _is_int(val) or val < 0:
            errors.append(f"{prefix}.expect.min_parts must be an integer >= 0")

    if "max_parts" in expect:
        val = expect["max_parts"]
        if not _is_int(val) or val < 0:
            errors.append(f"{prefix}.expect.max_parts must be an integer >= 0")

    if (
        "min_parts" in expect
        and "max_parts" in expect
        and _is_int(expect["min_parts"])
        and _is_int(expect["max_parts"])
        and expect["min_parts"] > expect["max_parts"]
    ):
        errors.append(f"{prefix}.expect.min_parts must be <= max_parts")

    for bkey in ("allow_empty", "must_be_deterministic", "allow_error"):
        if bkey in expect and not isinstance(expect[bkey], bool):
            errors.append(f"{prefix}.expect.{bkey} must be a boolean")


def validate_case(case: Any, prefix: str = "case") -> list[str]:
    """Validate a single case dict and return a list of error messages."""
    errors: list[str] = []
    if not isinstance(case, dict):
        return [f"{prefix} must be an object"]

    unknown = set(case.keys()) - ALLOWED_CASE_KEYS
    if unknown:
        errors.append(f"{prefix} has unknown keys: {sorted(unknown)}")

    cid = case.get("id")
    if not isinstance(cid, str) or not CASE_ID_RE.match(cid):
        errors.append(f"{prefix}.id must match ^[a-z0-9_]+$, got {cid!r}")

    if not _is_nonempty_str(case.get("description")):
        errors.append(f"{prefix}.description must be a non-empty string")

    status = case.get("status")
    if status not in VALID_STATUSES:
        errors.append(f"{prefix}.status must be one of {VALID_STATUSES}, got {status!r}")

    kind = case.get("kind")
    if kind not in VALID_KINDS:
        errors.append(f"{prefix}.kind must be one of {VALID_KINDS}, got {kind!r}")

    if "source" in case and case["source"] is not None and not isinstance(case["source"], str):
        errors.append(f"{prefix}.source must be a string or null")

    _validate_case_input(case, prefix, errors)
    _validate_case_expect(case.get("expect"), prefix, errors)
    return errors


def validate_case_file_data(data: Any, path: Path | str | None = None) -> list[str]:
    """Validate a case file object (either a single-case dict or a collection dict)."""
    label = str(path) if path is not None else "<memory>"
    if not isinstance(data, dict):
        return [f"{label}: root must be an object"]

    # Support single-case files directly under tests/cases/<category>/<name>.json
    if "cases" not in data and "id" in data:
        return validate_case(data, prefix=label)

    errors: list[str] = []
    unknown = set(data.keys()) - ALLOWED_TOP_KEYS
    if unknown:
        errors.append(f"{label}: unknown top-level keys {sorted(unknown)}")

    cat = data.get("category")
    if cat is not None and cat not in VALID_CATEGORIES:
        errors.append(f"{label}: category must be one of {VALID_CATEGORIES}, got {cat!r}")

    if "description" in data and data["description"] is not None and not isinstance(data["description"], str):
        errors.append(f"{label}: description must be a string")

    if "covers" in data and data["covers"] is not None:
        if not isinstance(data["covers"], list) or not all(isinstance(x, str) for x in data["covers"]):
            errors.append(f"{label}: covers must be a list of strings")

    cases = data.get("cases")
    if not isinstance(cases, list) or not cases:
        errors.append(f"{label}: cases must be a non-empty list")
        return errors

    seen_ids: set[str] = set()
    for idx, case in enumerate(cases):
        prefix = f"{label}:cases[{idx}]"
        errors.extend(validate_case(case, prefix=prefix))
        if isinstance(case, dict):
            cid = case.get("id")
            if isinstance(cid, str):
                if cid in seen_ids:
                    errors.append(f"{prefix}: duplicate case id {cid!r}")
                seen_ids.add(cid)
    return errors


def load_case_file(path: Path) -> tuple[str, list[dict[str, Any]]]:
    """Load and validate a case JSON file. Returns (category, list_of_cases)."""
    raw = json.loads(path.read_text(encoding="utf-8"))
    errors = validate_case_file_data(raw, path=path)
    if errors:
        raise ValueError("Invalid case file:\n  " + "\n  ".join(errors))

    inferred_cat = path.parent.name if path.parent.name in VALID_CATEGORIES else ""
    if "cases" not in raw and "id" in raw:
        return inferred_cat, [raw]
    cat = raw.get("category") or inferred_cat
    return cat, list(raw["cases"])


def discover_case_files(
    cases_dir: Path,
    categories: Iterable[str] | None = None,
) -> list[tuple[str, Path]]:
    """Return sorted (category, path) pairs for all JSON case files under cases_dir."""
    want = set(categories) if categories else None
    found: list[tuple[str, Path]] = []
    if not cases_dir.is_dir():
        return found
    for cat_dir in sorted(cases_dir.iterdir()):
        if not cat_dir.is_dir():
            continue
        cat = cat_dir.name
        if cat not in VALID_CATEGORIES:
            continue
        if want is not None and cat not in want:
            continue
        for json_path in sorted(cat_dir.glob("*.json")):
            found.append((cat, json_path))
    return found


def check_expectations(expect: dict[str, Any], obs: dict[str, Any]) -> list[str]:
    """Check observed execution dictionary against case expect dict.

    Expected obs keys:
      - parts: list[str] (output sequences/rows)
      - error: str | None
      - deterministic: bool | None
      - input_width: int | None (e.g. max input sequence length)
    Returns list of failure reasons (empty means all expectations satisfied).
    """
    reasons: list[str] = []
    err = obs.get("error")
    allow_error = bool(expect.get("allow_error", False))
    if err:
        if not allow_error:
            reasons.append(f"unexpected error: {err}")
        return reasons

    parts = list(obs.get("parts") or [])
    allow_empty = bool(expect.get("allow_empty", False))
    nonempty_parts = [p for p in parts if p]

    if not allow_empty and (not parts or not nonempty_parts):
        reasons.append("output is empty but allow_empty is false")

    if "min_parts" in expect and len(parts) < expect["min_parts"]:
        reasons.append(f"parts count {len(parts)} < min_parts {expect[min_parts]}")

    if "max_parts" in expect and len(parts) > expect["max_parts"]:
        reasons.append(f"parts count {len(parts)} > max_parts {expect[max_parts]}")

    if "consensus" in expect:
        want_list = expect["consensus"]
        if "max_edit_distance" in expect:
            max_ed = expect["max_edit_distance"]
            if len(parts) != len(want_list):
                reasons.append(
                    f"consensus part count {len(parts)} != expected {len(want_list)}"
                )
            else:
                for idx, (got_p, want_p) in enumerate(zip(parts, want_list)):
                    ed = edit_distance(got_p, want_p)
                    if ed > max_ed:
                        reasons.append(
                            f"part[{idx}] edit_distance {ed} > max_edit_distance {max_ed}"
                        )
        elif parts != want_list:
            reasons.append(f"consensus mismatch: got {parts!r}, expected {want_list!r}")

    elif "max_edit_distance" in expect and "exact_any" not in expect:
        # max_edit_distance with exact_any handled below; without target list, nothing to compare
        pass

    if "exact_any" in expect:
        candidates = expect["exact_any"]
        joined = parts[0] if len(parts) == 1 else "|".join(parts)
        if "max_edit_distance" in expect:
            max_ed = expect["max_edit_distance"]
            best = min(edit_distance(joined, c) for c in candidates)
            if best > max_ed:
                reasons.append(
                    f"best edit_distance {best} to exact_any > max_edit_distance {max_ed}"
                )
        elif joined not in candidates and not any(p in candidates for p in parts):
            reasons.append(f"output {parts!r} not in exact_any {candidates!r}")

    if "max_width_ratio" in expect:
        max_ratio = float(expect["max_width_ratio"])
        input_width = obs.get("input_width")
        if input_width is not None and input_width > 0 and parts:
            out_width = max(len(p) for p in parts)
            ratio = out_width / float(input_width)
            if ratio > max_ratio:
                reasons.append(
                    f"width ratio {ratio:.3f} ({out_width}/{input_width}) > max_width_ratio {max_ratio}"
                )

    if expect.get("must_be_deterministic", False):
        det = obs.get("deterministic")
        if det is False:
            reasons.append("output was not deterministic across repeated runs")

    return reasons


def evaluate_case_result(case: dict[str, Any], obs: dict[str, Any]) -> str:
    """Evaluate a single case against observed results.

    Returns one of: PASS, FAIL, XFAIL, XPASS, CALIBRATION_FAIL, SKIP.
    """
    if obs.get("skip"):
        return "SKIP"

    expect = case.get("expect", {})
    reasons = check_expectations(expect, obs)
    matched = len(reasons) == 0
    status = case.get("status", "pass")

    if status == "pass":
        return "PASS" if matched else "FAIL"

    # status == "xfail"
    if matched:
        return "XPASS"

    err = obs.get("error")
    parts = list(obs.get("parts") or [])
    is_empty = (not parts) or (all(p == "" for p in parts) and not expect.get("allow_empty", False))
    if err or is_empty:
        return "CALIBRATION_FAIL"
    return "XFAIL"


def audit_coverage(cases_dir: Path) -> dict[str, Any]:
    """Check which VALID_CATEGORIES have at least one valid case file."""
    counts: dict[str, int] = {cat: 0 for cat in VALID_CATEGORIES}
    case_counts: dict[str, int] = {cat: 0 for cat in VALID_CATEGORIES}
    errors: list[str] = []

    if cases_dir.is_dir():
        for cat_dir in sorted(cases_dir.iterdir()):
            if not cat_dir.is_dir():
                continue
            cat = cat_dir.name
            if cat not in VALID_CATEGORIES:
                continue
            for json_path in sorted(cat_dir.glob("*.json")):
                try:
                    _, cases = load_case_file(json_path)
                    counts[cat] += 1
                    case_counts[cat] += len(cases)
                except Exception as exc:
                    errors.append(f"{json_path}: {exc}")

    covered = sorted(cat for cat, n in counts.items() if n > 0)
    uncovered = sorted(cat for cat, n in counts.items() if n == 0)
    return {
        "total_categories": len(VALID_CATEGORIES),
        "covered_count": len(covered),
        "covered": covered,
        "uncovered": uncovered,
        "files_per_category": counts,
        "cases_per_category": case_counts,
        "errors": errors,
    }
