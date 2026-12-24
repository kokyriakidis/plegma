# plegma Eval Swarm Patterns

Canonical evaluation patterns for tasks tracked on `scripts/eval_swarm/board.py`.
Every task created on the board must declare one of these four patterns and supply
runnable acceptance commands verified by `board.py verify`.

## 1. `independent_source` — Independent-Source Validation

Compare `plegma`'s output against an independent reference implementation or truth set
that shares no code paths with the unit under test.

- **Examples in plegma**:
  - `experiments/validate/verify_kernel_graph_abpoa.py` (abPOA parity)
  - `experiments/validate/pins_parity.py` (minimap2 pin parity)
  - `tests/score_regions.py` (GIAB Q100 truth scored with Aardvark)
  - `experiments/validate/golden.py` (frozen reference outputs for CLI & C API)
- **Requirements**:
  - Pin exact reference tool version, input fixtures, and tolerance/exactness rule.
  - Assert that mismatches fail loudly with actionable diff output (exit code != 0).
  - Never compare a module only against a re-implementation copied from itself.

## 2. `property_stress` — Property & Synthetic Stress Tests

Exercise invariants across randomized, adversarial, or boundary inputs instead of only
hand-picked happy paths.

- **Examples in plegma**:
  - `experiments/validate/fuzz.py` (random sequences across option combinations)
  - `tests/test_empty_reads.mojo`, `tests/test_*_bugs.mojo` (edge & regression cases)
  - `tests/test_parallel_scratch.mojo` (scratch reuse, concurrent `spread`, bit-exactness)
- **Requirements**:
  - Use deterministic seeds so failures reproduce reliably.
  - Cover degenerate boundaries: empty inputs, single read, duplicate reads, extreme lengths,
    odd/1/all-core thread counts, invalid options raising errors.
  - Check conservation/ordering/bounds properties (e.g., every work item executed exactly once).

## 3. `public_surface` — Public Surface & Contract Tests

Verify every exported API surface (Mojo, CLI, C/C++ ABI, Python wrapper, static lib) honors
its documented signature, error handling, memory safety, and output format.

- **Examples in plegma**:
  - `python/test_plegma.py`, `python/test_surfaces.py`, `python/test_cover_surfaces.py`
  - `capi/test_capi.cpp`, `capi/test_static_parallel.c`
  - `tests/test_deps.mojo`
- **Requirements**:
  - Exercise both valid calls and error/invalid-argument paths.
  - Ensure all public tasks run cleanly with zero compiler warnings and portable core counts
    (no hardcoded machine-specific thread counts or GNU-only flags).
  - Keep Mojo code formatted to 120 columns (`pixi run format`).

## 4. `determinism_gate` — End-to-End Determinism & Regression Gates

Prove that refactors, optimizations, or threading changes produce bit-exact identical outputs
across thread counts and match the prior baseline byte-for-byte.

- **Examples in plegma**:
  - `experiments/validate/gate.sh` (golden + real HG002 region byte-for-byte gate)
  - `experiments/validate/timing.sh` (multi-round interleaved timing + output hash check)
  - `tests/test_parallel_scratch.mojo` (1t vs 4t vs `hardware_threads()` bit-exact assertions)
- **Requirements**:
  - Compare `threads=1` against `threads=hardware_threads()` (and intermediate counts where relevant).
  - Gate scripts must be portable across macOS (BSD) and Linux (GNU):
    use `nproc || sysctl -n hw.ncpu || echo 1`, `gzip -dc`, portable Python abspath/timing helpers,
    and `md5sum || shasum -a 256`.
  - Record exact hashes/timings and exit non-zero on any byte difference.

## Universal Review Checklist

Before setting `--verdict accepted` in `board.py review`:

- [ ] Task declares one of the 4 canonical patterns above.
- [ ] `board.py verify` passed on the exact commands recorded in `acceptance_cmds`.
- [ ] No compiler warnings in modified/added Mojo files; formatted to 120 cols (`pixi run format`).
- [ ] No hardcoded machine-specific core counts (e.g., `10`) or GNU-only shell assumptions.
- [ ] Changes stay strictly within the task's `target_files` (no unrequested edits or commits).
- [ ] Tests are stdlib-only where specified and fail clearly on regression.
- [ ] Diff reviewed for edge cases, resource cleanup, and clear error messages.
