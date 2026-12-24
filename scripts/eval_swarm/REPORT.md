# plegma Eval Swarm Report

Generated: 2026-12-24T02:14:25+00:00

## Summary

- **ready_for_review**: 5

## Tasks

| ID | Status | Pattern | Owner | Verify | Title |
|---|---|---|---|---|---|
| eval-01 | ready_for_review | property_stress | mojo-vg-worker | pass | Add Mojo vg_call consensus unit & scratch-reuse stress suite (tests/test_vg_call_consensus.mojo) |
| eval-02 | ready_for_review | independent_source | cases-worker | pass | Populate all 9/9 regression case registry categories (100% coverage audit) |
| eval-03 | ready_for_review | public_surface | contracts-worker | pass | Harden CLI, C/C++ ABI, Python, and README output contracts (test_contracts.py & test_cli.py) |
| eval-04 | ready_for_review | property_stress | redteam-worker | pass | Harden Red-Team perturbation suite across all 9 categories with expected-empty calibration |
| eval-05 | ready_for_review | determinism_gate | gate-worker | pass | Run full xaros determinism, static-lib, fuzz, 5869 regions, and 46762 vg call verification gate |

### eval-01: Add Mojo vg_call consensus unit & scratch-reuse stress suite (tests/test_vg_call_consensus.mojo)
- Summary: Added tests/test_vg_call_consensus.mojo with 6 vg_call-style consensus tests (scratch reuse across 13 heterogeneous windows, empty majority/ties & MIN_OUTLIER_SPAN, short homopolymer no pair-HMM inflation & MIN_LIKELY_LEN, single-read & unanimous invariants, backbone weight monotonicity, and 24-window all-core consensus_batch determinism); formatted at 120 cols with 0 compiler warnings and 6/6 tests passing.
- Review (eval-reviewer, ready): Mojo 1.3.0 syntax clean, 0 compiler warnings, exact 120-col mojo format match, deterministic LCG seeds, portable hardware_threads(), 6/6 tests pass with real consensus/consensus_batch/polish assertions across scratch reuse, empty majority/ties, MIN_OUTLIER_SPAN, MIN_LIKELY_LEN, backbone monotonicity, and 24-window all-core determinism.

### eval-02: Populate all 9/9 regression case registry categories (100% coverage audit)
- Summary: Populated all 8 missing regression case categories (38 new pass cases across poa=6, ref=5, clustered=4, phased=4, polish=5, homopolymer=5, regions=4, capi=5) alongside existing vg_call=28 (total 66 cases: 49 PASS, 17 XFAIL, 0 FAIL, 0 XPASS). Coverage audit: 9/9 categories (100%, 0 errors).
- Review (eval-reviewer, ready): All 9/9 categories populated (66 cases: 49 PASS, 17 XFAIL, 0 FAIL, 0 XPASS under strict-xpass capi run; 0 schema errors). Fixtures are self-contained (tests/cases/homopolymer/model.csv verified, 0 build/ or absolute host paths). Note: acceptance_cmd combines --strict-xpass with --audit-coverage which exits after audit, so full capi execution was independently verified.

### eval-03: Harden CLI, C/C++ ABI, Python, and README output contracts (test_contracts.py & test_cli.py)
- Summary: Hardened stdlib-only tests/test_contracts.py (7 tests: __init__.mojo export coverage, CLI USAGE/README flag contract, 1-to-1 C API exports, plegma_options 84-byte layout across C/Mojo/C++/Python, 4-file version consistency, C++ wrapper and Python AST public surface) and tests/test_cli.py (10 tests: help/version, all 18 refusal paths, POA -r 0..4 / -d 2 / -t 1==4 determinism, ref -r 1 ungapped-exact MSA, and -o file output). Verified PASS via board.py.
- Review (eval-reviewer, ready): Stdlib-only and python3 -I safe (7/7 test_contracts.py, 10/10 test_cli.py pass). Strong bidirectional checks across __init__.mojo exports/submodules, cli/options.mojo USAGE/README flags, 1-to-1 C API exports (31 funcs), 84-byte plegma_options layout across C/Mojo/C++/Python AST, 4-file semver sync, C++/Python surfaces, and 18 CLI refusal + output/GFA/diploid/determinism/-o paths.

### eval-04: Harden Red-Team perturbation suite across all 9 categories with expected-empty calibration
- Summary: Hardened scripts/cases/redteam.py with EXPECTED_EMPTY vs CRASH_OR_EMPTY calibration (>50% empty BOTH spanning reads), flip_strand_50 strand=False vs strand=True A/B checks (with RC-equivalence for strand=True), full 5-kind support (consensus, poa, ref, clustered, phased) + clean skips for non-consensus output_mode/allow_error across all 9 categories (800 attacks, 1 skipped, 0 SILENT_CORRUPTION, 55/60 RESILIENT on flip_strand_50_strand_on), and --strict exit gate; expanded tests/test_perturb.py (21 tests) and tests/test_case_registry.py (21 tests).
- Review (eval-reviewer, ready): Stdlib-only and python3 -I safe (21/21 test_perturb.py, 21/21 test_case_registry.py pass). Sound EXPECTED_EMPTY (>50% empty BOTH spanning reads) vs CRASH_OR_EMPTY calibration, SILENT_CORRUPTION precedence over empty/expected_empty, --strict exit gate, 5-kind support + clean skips, and verified 800-attack sweep (0 SILENT_CORRUPTION; all 6 CRASH_OR_EMPTY are flip_strand_50_strand_off rescued by strand_on). Minor note: unused max_edit_ratio/edit_distance computation in classify_attack.

### eval-05: Run full xaros determinism, static-lib, fuzz, 5869 regions, and 46762 vg call verification gate
- Summary: Verified test_harness (7/7), test-static (all CAPI static + 50/50 parallel), fuzz 300 (1200 runs, 0 failures), all 36 Mojo suites + 5869 HG002 Aardvark regions (0 worse), CAPI, Python (55/55), harness (69/69), and 46,762 vg call strands (1t==10t byte-identical).
- Review (eval-reviewer, ready): Full xaros 91 GiB RAM verification gate: 36/36 Mojo suites (341 tests, 0 warnings), 5,869 HG002 Aardvark regions (0 worse), test-capi, test-static (50/50 parallel), test-python (55/55), test-harness (69/69), fuzz 300 (1,200 runs, 0 failures), and 46,762 vg call strands (1t==10t byte-identical, matching ARM64 18t).
