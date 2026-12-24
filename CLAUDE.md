# plegma

Partial order alignment (POA) of DNA in Mojo: multiple sequence alignment and consensus. DNA only. The goal is to be
the fastest, the leanest in memory and the most accurate POA aligner; rivals are abPOA, SPOA, POASTA and Theseus
(Marco-Sola-Lab/theseus-lib). The first job is re-aligning the VNTRs the HPRC Minigraph-Cactus graph aligns wrongly
(test regions and scoring: github.com/benedictpaten/vntr-eval; the realignment pipeline it feeds, and plegma's closest
rival there: github.com/benedictpaten/pgrealign).

Two commands over one library: `plegma poa`, the general POA (each sequence aligned to the whole graph, abPOA's
modes and adaptive band, `plegma/kernel.mojo`; consensus polished, `plegma/polish.mojo`), and `plegma ref`, the MSA
anchored on a reference for pgrealign (`plegma/reference.mojo`: each sequence aligned to the reference alone at
minimap2's asm5 costs, pinned as minimap2 pins it with the reference's flanks, `plegma/pins.mojo`). `docs/design.md`
maps the code; `docs/research/` holds the rival tools' studies.

## Dependencies

`deps/karan` (exact pairwise alignment) and `deps/sporos` (FASTA/FASTQ reading) are git submodules of the user's
own libraries; every build puts both on the include path. Change them where plegma needs it: commit and push in
the library first (its own tests passing), then move the submodule here. All three pin the same Mojo version.

## Mojo skills

Modular's Mojo skills live in `.claude/skills` and correct pretrained Mojo, which is out of date. Hooks in
`.claude/settings.json` inject them: the full `mojo-syntax` skill and `references/idiomatic-mojo.md` at session
start (also after `/clear` and compaction) and into every subagent, and a reminder on every prompt
(`PLEGMA_SKILLS_EVERY_PROMPT=full` injects the full text on every prompt instead). Follow them over pretrained
habits:

- `mojo-syntax` before writing, editing or reviewing any Mojo, with `references/idiomatic-mojo.md`.
- `mojo-gpu-fundamentals` before touching GPU code; `mojo-python-interop` before Mojo-Python interop.
- `auto-optimize-code` before performance optimization iterations.
- Include the skills rule in every subagent prompt.

`pixi run sync-skills` refreshes them from upstream; `.claude/skills/UPSTREAM` records the commit.

## Working here

- The public API is what `plegma/__init__.mojo` exports; keep its docstring and the README in step when adding or
  renaming anything public.
- Primary development host: Apple M5 Pro (`macbook-pro-personal.tail2f508.ts.net`, 18 cores, `osx-arm64`, Pixi at
  `~/.pixi/bin/pixi`). Format with `pixi run format` (120 columns). Static Linux builds (`capi/build_static.sh`)
  remain supported on Linux hosts.
- Toolchain: Mojo `1.3.0` / MAX `26.8.0` (stable, pinned in `pixi.toml`, matching `deps/sporos` and `deps/karan`).
  Move it on purpose: change the pin, `pixi lock`, rebuild and run the full test suite.
- Verification & evaluation workflow (modeled on `panStar`):
  - `pixi run test` — all Mojo unit/verify/cover suites + 5,869 HG002 regions scored with Aardvark.
  - `pixi run test-capi` — C/C++ shared-library ABI & behavior tests.
  - `pixi run test-python` — Python bindings and surface contract tests.
  - `pixi run test-harness` — stdlib-only Python tests for `scripts/eval_swarm/`, `scripts/cases/`, `scripts/harness/`,
    CLI refusals, and README/API contracts.
  - `python3 -I scripts/harness/plgh.py` — unified portable harness (`quick`, `vg-call`, `regions`, `vntr`, `gate`,
    `explain`, `bench`) using staged datasets in `~/plegma-data/`.
  - `python3 -I scripts/cases/run_cases.py --strict-xpass` — per-category regression registry (`tests/cases/`).
- `plegma/alphabet.mojo` started as a copy of sporos's; the two may drift.
- Benchmark with min-of-N and median timings; keep 1t vs 18t bit-exact determinism.
- Finished work merges straight into `main` and is pushed; no pull requests.
