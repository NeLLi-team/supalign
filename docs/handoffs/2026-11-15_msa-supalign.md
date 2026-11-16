# Handoff: MSA - supalign built, reviewed and evaluated
**Date:** 2026-11-15
**Branch:** main
**HEAD:** fb30698

## Context & Status

Chef's task: study the MSA leaderboard in `../nelli-bio-bench`, the aligners
of the biocode-arena organization, the literature and the ongoing ARIES
benchmark, then build a multiple sequence aligner that is more accurate and
faster than the existing ones. Chef said that the arena rules do not apply
here and that the agent owns the codebase.

Done: `supalign` (Rust) exists, was reviewed three times by Astra through the
Codex CLI, and was evaluated on the 940-family cohort of the ARIES comparison
and on three external benchmarks. In teacher mode it has a higher mean SP
and TC than every other aligner with a complete result on BAliBASE, HOMSTRAD
and QuanTest2 (ten aligners; eight on QuanTest2) and is 13 to 179 times
faster than ARIES. The `--fast` no-model mode is the fastest
tool on every dataset. After a second round (no-model mode retuned on the dev
split, MSAProbs and ProbCons added), every other tool is beaten on every
cohort dataset (all families) by a supalign mode that is faster and has a
higher mean SP and TC; on the test split alone two near-ties remain
(PlaitMSA on BAliBASE, FAMSA on QuanTest2). The repository is local: nothing was pushed, published
or deployed.

Start reading at `doc/index.md` (results, limits, proposals), then
`tasks/METHODS.md` (every command, version and review).

## Technical Implementation

### Work Completed
- Survey of the leaderboard, 25 arena aligners, ARIES and the literature
  (`doc/survey.md`).
- Aligner: pair posteriors with exact fallbacks, coverage-weighted
  consistency, guide tree, progressive stage, core-and-add mode, native
  ESM-2 inference, embedding-server client (`supalign/src/`, 31 unit tests).
- Models: teacher head on frozen ESM-2 650M and distilled ESM-2 35M student
  (`ml/`, `train/`; files in `data/models/`, not in the repository).
- Harness: scorer, cohort runner, calibration (`bench/`); timed drivers,
  summary modules and executed notebooks
  (`results/2026-11-15_cohort-evaluation/`, `results/2026-11-15_external-sets/`).
- Docs: `README.md`, `doc/design.md`, `doc/index.md`, wiki build
  (`pixi run -e docs wiki`, output `work/site/`, not published).

### Outcomes
- **What worked:** learned residue scores inside a posterior-consistency
  pipeline; farthest-first core plus added sequences for families of 1,000
  sequences; native encoders in the binary; a dev split of 30% for every
  setting chosen with benchmark scores; cross-family reviews, which found two
  real numerical defects.
- **What didn't:** a small convolutional student and ESM-2 8M (too weak);
  low-rank fine-tuning of ESM-2 650M (no gain); calibration of the no-model
  settings on CATH pairs (worse on the dev split); tree-edge refinement (no
  gain). The no-model modes are below ProbCons and MAFFT on SABRE and
  PREFAB 4.

### File Map
| File | Change | Notes |
|------|--------|-------|
| `supalign/src/pairhmm.rs` | Added | Scaled forward-backward, row test, double-precision and log-space fallbacks |
| `supalign/src/consistency.rs`, `progressive.rs`, `pipeline.rs` | Added | Consistency, merge on active columns, core-and-add mode |
| `supalign/src/encoder.rs`, `kernels.rs`, `embed.rs` | Added | Native ESM-2 inference, AVX2 kernels, embedding files |
| `ml/*.py`, `train/*.py` | Added | Head training, distillation, exports, GPU embedding server |
| `bench/*.py`, `bench/*.sh` | Added | Scorer, runner, calibration, timing wrapper |
| `results/2026-11-15_*/` | Added | Drivers, summaries, executed notebooks |
| `doc/`, `README.md`, `mkdocs.yml`, `pixi.toml` | Added or modified | Survey, design, wiki landing page |
| `tasks/METHODS.md`, `tasks/methods-*.md` | Added | Commands, versions, data sources, reviews |

## Key Decisions

| Decision | Rationale |
|----------|-----------|
| Train a small head on frozen ESM-2 instead of using raw similarity | Raw similarity is not calibrated for alignment; the head is trained on structural alignments and gives pair F1 0.71 against 0.51 for BLOSUM62 on held-out CATH pairs |
| Keep posterior consistency | It is what the best BAliBASE tools share; ARIES lacks it and is behind them there |
| Exclude CATH superfamilies with a hit to any cohort sequence from training | Keeps the cohort unseen by supervised training |
| Votes of sequences that lack a region: full for inputs aligned as a whole, none in the core of large families | Dev split: BAliBASE SP 0.916 against 0.905; QuanTest2 SP 0.874 against 0.818 |
| Test every row for lost probability | Review 2 built a case that the earlier checks missed; alignments of compared families unchanged |
| Time all supalign modes with one binary (commit `8eb9a0f`) and add the input guards afterwards (`b6b09b5`) | The guards change no alignment (940 and 879 families compared), so a fourth timed rerun was not needed |
| No-model defaults differ by input size (commits `2de7bee`, `d346bc2`) | Dev split: costly short flanks help inputs aligned as a whole (BAliBASE SP 0.874 to 0.886) and hurt the core-and-add mode; a core of 24 with 14 core sequences per added sequence is faster than FAMSA on QuanTest2 at the same accuracy |
| Model modes keep their settings | The same changes gave no dev gain with teacher embeddings, so no rerun was needed |
| Report external results also on independent sets | Half of the external sets share a reference sequence with the cohort |

## Knowledge Capture

### Lessons Learned
- A user-level `~/.cargo/config.toml` with `target.<triple>.rustflags`
  overrides `build.rustflags` of the project; set flags per target
  (experience case EXP-2074).
- One scale factor per row is not enough for pairs with two likely
  alignments that cannot share a path; test the posterior mass of every row
  (EXP-2075).
- The scratch disk `/mnt/taskmaster1` can be saturated; time on a RAM disk
  (`TIMING_DIR`).
- `pgrep -f PATTERN` in a wait loop matches the loop's own shell; write the
  pattern with a bracket (`[c]odex ...`).

### Gotchas
- Never use cores 24-31, their siblings 56-63, or GPU 2: the ARIES benchmark
  of `nelli-bio-bench` runs there. That directory is read-only for this
  project.
- The drivers stage the binary from `supalign/target/release` at each call. A
  rebuild between two driver calls gives two binaries in one result set.
- The external student run was finished by hand: half of its PREFAB 4 sets
  ran on cores 8-15 through a second runner (`extbench.py run --reverse`),
  and its run record was written by hand (`tasks/METHODS.md`, "Guards added
  after the timed runs").
- A driver call with `FORCE=1` passes `--rerun` to its runner, which then
  repeats sets that a second runner has finished.
- Commits `66b5525` to `b6b09b5` hold the path `/home/<user>/dev/nelli-bio-bench`
  in `bench/evalmsa.py` and `ml/plm.py`; later commits use a relative path.
  Decide before any push whether that history may be published.
- `data/` and `work/` are links to the scratch disk and are not in git.

## Moving Forward

### Next Steps
1. Chef decides where the code goes (GitHub repository, push) and whether to
   submit the no-model mode to the arena.
2. If the work continues: close the gap of the no-model mode to ProbCons and
   MSAProbs on SABRE and PREFAB 4 (posteriors from several matrices or a
   partition function), and skip the row test for pairs without underflow
   (both in `doc/index.md`, "AI-proposed future work").
3. Embed only the core with the teacher for large families, to cut the GPU
   time of QuanTest2.

### Blockers
- None. Publishing and pushing wait for Chef's approval.
