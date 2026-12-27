#!/usr/bin/env python3
"""Real-world validation and optional abPOA QC benchmark suite for plegma ref mode (`pgrealign` adapter).

Usage:
    python3 tests/test_ref_pgrealign.py            # run all invariant & graph round-trip tests
    python3 tests/test_ref_pgrealign.py --bench    # also run head-to-head QC vs abPOA if installed
"""

import collections
import gzip
import json
import os
import shutil
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import plegma  # noqa: E402
import plegma_pgrealign  # noqa: E402

CORPUS = ROOT / "tests" / "data" / "ref_cases" / "cases.jsonl.gz"


def _induced_graph_roundtrip(rows: dict, members: dict) -> None:
    """Builds the column-wise induced DAG (matching pgrealign/induce.py) and verifies every member walk spells its input."""
    names = list(rows)
    if not names:
        return
    width = len(rows[names[0]])
    for name, row in rows.items():
        if len(row) != width:
            raise AssertionError(f"row {name} width {len(row)} != {width}")
    # Build nodes per column (one node per distinct base in that column).
    node_seq = {}
    col_nodes = {}
    edges = set()
    walks = {}
    next_id = 1
    for name in names:
        walks[name] = []
    for c in range(width):
        any_base = False
        for name in names:
            ch = rows[name][c]
            if ch == "-":
                continue
            any_base = True
            key = (c, ch)
            if key not in col_nodes:
                col_nodes[key] = next_id
                node_seq[next_id] = ch
                next_id += 1
            nid = col_nodes[key]
            w = walks[name]
            if w:
                edges.add((w[-1], nid))
            w.append(nid)
        if not any_base:
            raise AssertionError(f"all-gap column at {c}")
    for name, expected in members.items():
        spelled = "".join(node_seq[nid] for nid in walks[name])
        if spelled != expected:
            raise AssertionError(f"walk {name} spelled {len(spelled)} bp != expected {len(expected)} bp")


def _is_left_normalised(a: str, b: str) -> bool:
    """Checks that no gap run in `a` or `b` can shift left through a matched column without changing score."""
    for g, o in ((a, b), (b, a)):
        n = len(g)
        c = 0
        while c < n:
            if g[c] != "-" or o[c] == "-":
                c += 1
                continue
            e = c
            while e < n and g[e] == "-" and o[e] != "-":
                e += 1
            if c > 0 and g[c - 1] != "-" and o[c - 1] != "-" and o[c - 1] == o[e - 1]:
                return False
            c = e
    return True


def _induced_pair(ra: str, rb: str):
    ga, gb = [], []
    for x, y in zip(ra, rb):
        if x != "-" or y != "-":
            ga.append(x)
            gb.append(y)
    return "".join(ga), "".join(gb)


def _load_cases():
    with gzip.open(CORPUS, "rt") as f:
        return [json.loads(line) for line in f]


class TestRealWorldRefPgrealign(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = _load_cases()

    def test_corpus_covers_all_categories(self):
        cats = collections.Counter(c["category"] for c in self.cases)
        for req in (
            "standard_vntr",
            "high_divergence",
            "giant_vntr",
            "fragments",
            "boundary_flank_fragments",
            "empty_allele",
            "high_excess",
            "non_acgt_n",
            "not_homologous",
            "multi_chr_vntr",
        ):
            self.assertGreater(cats[req], 0, f"missing category {req}")

    def test_pgrealign_preset_invariants_and_determinism(self):
        for case in self.cases:
            with self.subTest(case=case["id"], category=case["category"]):
                res1 = plegma_pgrealign.realign_package(
                    case, preset="pgrealign", min_share=0.5, max_exact_cells=2_000_000, threads=1
                )
                res4 = plegma_pgrealign.realign_package(
                    case, preset="pgrealign", min_share=0.5, max_exact_cells=2_000_000, threads=4
                )
                if case.get("expect_not_homologous"):
                    self.assertEqual(res1["status"], "not_homologous")
                    self.assertEqual(res4["status"], "not_homologous")
                    # With min_share disabled, alignment must still succeed and round-trip cleanly.
                    res1 = plegma_pgrealign.realign_package(
                        case, preset="pgrealign", min_share=0.0, max_exact_cells=2_000_000, threads=1
                    )
                    res4 = plegma_pgrealign.realign_package(
                        case, preset="pgrealign", min_share=0.0, max_exact_cells=2_000_000, threads=4
                    )
                self.assertEqual(res1["status"], "ok", res1.get("message"))
                self.assertEqual(res4["status"], "ok", res4.get("message"))
                self.assertEqual(res1["rows"], res4["rows"], "T=1 and T=4 diverged")
                members = {a["id"]: a["seq"].upper() for a in case["alleles"]}
                members.update({fr["id"]: fr["seq"].upper() for fr in case.get("fragments", [])})
                _induced_graph_roundtrip(res1["rows"], members)
                # Left-normalization check on every allele vs centre.
                cid = res1["centre"]
                crow = res1["rows"][cid]
                for a in case["alleles"]:
                    if a["id"] == cid:
                        continue
                    pa, pb = _induced_pair(crow, res1["rows"][a["id"]])
                    self.assertTrue(_is_left_normalised(pa, pb), f"{case['id']} {a['id']} not left-normalised")

    def test_asm5_flanked_preset_invariants(self):
        for case in self.cases:
            if case["category"] == "not_homologous" or not case.get("flanks"):
                continue
            with self.subTest(case=case["id"], category=case["category"]):
                fl = tuple(case["flanks"])
                res = plegma_pgrealign.realign_package(case, preset="asm5", flanks=fl, min_share=0.0, threads=2)
                self.assertEqual(res["status"], "ok", res.get("message"))
                members = {a["id"]: a["seq"].upper() for a in case["alleles"]}
                members.update({fr["id"]: fr["seq"].upper() for fr in case.get("fragments", [])})
                _induced_graph_roundtrip(res["rows"], members)

    def test_plegma_aligner_contract(self):
        with plegma_pgrealign.PlegmaAligner(preset="pgrealign", threads=2) as align:
            rows = align(["ACGTACGTACGT", "ACGTTTACGTACGT"])
            self.assertEqual(len(rows), 2)
            self.assertEqual(len(rows[0]), len(rows[1]))
            self.assertEqual(rows[0].replace("-", ""), "ACGTACGTACGT")
            self.assertEqual(rows[1].replace("-", ""), "ACGTTTACGTACGT")
            groups = align.many([["AAAAACCCCC", "AAAACCCCC"], ["TTTTGGGG", "TTTAAAGGGG"]])
            self.assertEqual(len(groups), 2)
            self.assertEqual(groups[0][0].replace("-", ""), "AAAAACCCCC")
            self.assertEqual(groups[1][1].replace("-", ""), "TTTAAAGGGG")

    def test_iupac_and_lowercase_respelling(self):
        alleles = ["acgtNacgTacgt", "acgtRacgYacgt"]
        rows = plegma.ref_msa(alleles, preset="pgrealign")
        self.assertEqual(rows[0].replace("-", ""), "ACGTNACGTACGT")
        self.assertEqual(rows[1].replace("-", ""), "ACGTRACGYACGT")

    def test_centre_longest_and_max_excess(self):
        by_id = {c["id"]: c for c in self.cases}
        for rid, min_ratio in (("TR_chr20_66205689", 3.0), ("TR_chr20_0", 2.0), ("L012184", 1.5)):
            c = by_id[rid]
            r_ref = plegma_pgrealign.realign_package(
                c, preset="pgrealign", centre="ref", min_share=0.0, max_exact_cells=100_000_000, threads=2
            )
            r_lng = plegma_pgrealign.realign_package(
                c, preset="pgrealign", centre="longest", min_share=0.0, max_exact_cells=100_000_000, threads=2
            )
            self.assertEqual(r_lng["status"], "ok")
            longest_id = max(c["alleles"], key=lambda a: (len(a["seq"]), int(a.get("weight", 1))))["id"]
            self.assertEqual(r_lng["centre"], longest_id)
            self.assertGreaterEqual(r_ref["columns"] / r_lng["columns"], min_ratio)
            members = {a["id"]: a["seq"].upper() for a in c["alleles"]}
            members.update({fr["id"]: fr["seq"].upper() for fr in c.get("fragments", [])})
            _induced_graph_roundtrip(r_lng["rows"], members)
        # max_excess triggers medoid fallback when ref excess exceeds threshold.
        c_he = by_id["TR_chr20_25850981"]
        ex = plegma_pgrealign.excess(c_he, c_he["ref"])
        self.assertGreater(ex, 0.2)
        r_fb = plegma_pgrealign.realign_package(
            c_he,
            preset="pgrealign",
            centre="ref",
            max_excess=0.2,
            min_share=0.0,
            max_exact_cells=100_000_000,
            threads=2,
        )
        self.assertEqual(r_fb["status"], "ok")
        r_med = plegma_pgrealign.realign_package(
            c_he,
            preset="pgrealign",
            centre="medoid",
            min_share=0.0,
            max_exact_cells=100_000_000,
            threads=2,
        )
        self.assertEqual(r_fb["centre"], r_med["centre"])
        with self.assertRaises(ValueError):
            plegma_pgrealign.realign_package(c_he, centre="bogus")

    def test_self_pinned_coalescing_quality(self):
        by_id = {c["id"]: c for c in self.cases}
        c = by_id["TR_chr20_65507481"]
        r_cap = plegma_pgrealign.realign_package(
            c, preset="pgrealign", min_share=0.0, max_exact_cells=100_000_000, threads=4
        )
        r_unc = plegma_pgrealign.realign_package(
            c, preset="pgrealign", min_share=0.0, max_exact_cells=0, threads=4
        )
        self.assertEqual(r_cap["status"], "ok")
        self.assertEqual(r_unc["status"], "ok")
        self.assertLessEqual(abs(r_cap["columns"] - r_unc["columns"]), 100)
        c2 = by_id["L015347"]
        r2_cap = plegma_pgrealign.realign_package(
            c2, preset="pgrealign", min_share=0.0, max_exact_cells=100_000_000, threads=4
        )
        r2_unc = plegma_pgrealign.realign_package(
            c2, preset="pgrealign", min_share=0.0, max_exact_cells=0, threads=4
        )
        self.assertLessEqual(r2_cap["columns"] - r2_unc["columns"], 500)

    def test_chr4_adjacent_indel_and_long_n_regressions(self):
        by_id = {c["id"]: c for c in self.cases}
        # TR_chr4_49534417 (allele a333) caught the adjacent-opposite-indel left_normalise_pairing bug.
        c4 = by_id["TR_chr4_49534417"]
        r4 = plegma_pgrealign.realign_package(
            c4, preset="pgrealign", min_share=0.0, max_exact_cells=100_000_000, threads=4
        )
        self.assertEqual(r4["status"], "ok", r4.get("message"))
        self.assertIn("a333", r4["rows"])
        pa, pb = _induced_pair(r4["rows"][r4["centre"]], r4["rows"]["a333"])
        self.assertTrue(_is_left_normalised(pa, pb), "TR_chr4_49534417 a333 not left-normalised")
        # L012184_long_n contains a real 3,146-bp N run (recombination#29#chr4#0).
        cn = by_id["L012184_long_n"]
        rn = plegma_pgrealign.realign_package(
            cn, preset="pgrealign", min_share=0.0, max_exact_cells=100_000_000, threads=4
        )
        self.assertEqual(rn["status"], "ok", rn.get("message"))
        self.assertGreater(rn["rows"]["a2"].count("N"), 3000)
        members = {a["id"]: a["seq"].upper() for a in cn["alleles"]}
        _induced_graph_roundtrip(rn["rows"], members)



    def test_alignment_optimality_regressions(self):
        """Verifies N-neutral scoring and tandem-repeat detour/island pruning match optimal pgrealign scores."""
        def _pg_score(ra: str, rb: str) -> int:
            total, run, side = 0, 0, None
            for x, y in zip(ra, rb):
                if x == "-" and y == "-":
                    continue
                if x == "-" or y == "-":
                    s = x == "-"
                    if side is not None and s != side:
                        total -= min(16 + run * 8, 96 + run)
                        run = 0
                    side = s
                    run += 1
                    continue
                if run:
                    total -= min(16 + run * 8, 96 + run)
                    run, side = 0, None
                if x == "N" or y == "N":
                    continue
                total += 8 if x == y else -16
            if run:
                total -= min(16 + run * 8, 96 + run)
            return total

        by_id = {c["id"]: c for c in self.cases}
        # Gap A: N-neutral scoring (exact match to abPOA on all 3 non_acgt_n cases).
        for cid, aid, exp_score, max_cols in (
            ("TR_chr20_30937602", "a1", 2083, 522),
            ("TR_chr20_31170942", "a1", 5454, 2452),
            ("L012184_long_n", "a2", 12267, 17500),
        ):
            r = plegma_pgrealign.realign_package(
                by_id[cid], preset="pgrealign", min_share=0.0, max_exact_cells=100_000_000, threads=4
            )
            self.assertEqual(r["status"], "ok", cid)
            self.assertLessEqual(r["columns"], max_cols, cid)
            self.assertEqual(_pg_score(r["rows"][r["centre"]], r["rows"][aid]), exp_score, f"{cid}:{aid}")

        # Gap B: surgical detour/island pruning recovered exact scores.
        for cid, aid, exp_score in (
            ("TR_chr20_26294584", "a10", 336329),
            ("TR_chr20_26294584", "a89", 336217),
            ("TR_chr20_25856579", "a3", -25357),
            ("TR_chr20_25856579", "a86", -25372),
            ("L015347", "a4", 78735),
            ("L015347", "a5", 64222),
            ("L015347", "a6", 77561),
            ("L015347", "a8", 100976),
            ("TR_chr20_50269210", "a15", 115682),
            ("TR_chr20_50269210", "a25", 77307),
            ("TR_chr20_50269210", "a217", 104103),
            ("TR_chr3_199530613", "a161", 47201),
            ("TR_chr20_65507481", "a54", 109508),
            ("TR_chr20_65507481", "a325", 108735),
            ("TR_chr20_65507481", "a357", 100410),
        ):
            r = plegma_pgrealign.realign_package(
                by_id[cid], preset="pgrealign", min_share=0.0, max_exact_cells=100_000_000, threads=4
            )
            self.assertEqual(r["status"], "ok", cid)
            self.assertEqual(_pg_score(r["rows"][r["centre"]], r["rows"][aid]), exp_score, f"{cid}:{aid}")


def _run_bench():
    abpoa = shutil.which("abpoa")
    pg_path = os.environ.get("PGREALIGN_PATH", "/home/kokyriakidis/rivals-src/pgrealign")
    if not abpoa or not os.path.isdir(pg_path):
        print("Skipping --bench: abpoa or pgrealign checkout not found")
        return
    sys.path.insert(0, pg_path)
    from pgrealign import qc, star
    import time

    cases = [c for c in _load_cases() if c["category"] != "not_homologous"]
    t_ab = t_pl = 0.0
    ab_res, pl_res = [], []
    with star.Abpoa(abpoa, star.SCORES) as ab:
        for c in cases:
            alleles = [(a["id"], a["seq"], a["weight"]) for a in c["alleles"]]
            frags = [(f["id"], f["seq"], f["side"]) for f in c.get("fragments", [])]
            try:
                t0 = time.perf_counter()
                msa = star.star_msa(alleles, frags, align=ab, centre=c["ref"], max_cells=450_000_000)
                t_ab += time.perf_counter() - t0
                ab_rows = msa.rows
            except star.RealignError as e:
                print(f"abPOA failed on {c['id']}: {e}")
                continue
            t0 = time.perf_counter()
            pl = plegma_pgrealign.realign_package(c, preset="pgrealign", min_share=0.0, max_exact_cells=450_000_000, threads=1)
            t_pl += time.perf_counter() - t0
            ab_res.append(qc.region_qc(c, ab_rows, ab, pairs=10, refs=10, max_cells=450_000_000))
            pl_res.append(qc.region_qc(c, pl["rows"], ab, pairs=10, refs=10, max_cells=450_000_000))
    for lbl, dt, rs in [("abPOA_star", t_ab, ab_res), ("plegma_pgrealign", t_pl, pl_res)]:
        s = qc.summarise(rs)
        print(f"{lbl:18s}: regions={len(rs)} dt={dt:6.2f}s ref_f1={s['ref_f1']} pair_f1={s['pair_f1']} growth={s['growth']} forced={s['forced']}/{s['forced_opt']}")


if __name__ == "__main__":
    if "--bench" in sys.argv:
        sys.argv.remove("--bench")
        _run_bench()
    else:
        unittest.main()
