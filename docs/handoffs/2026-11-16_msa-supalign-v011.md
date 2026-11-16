# Handoff: MSA - supalign 0.1.1, correction of an input-order artifact
**Date:** 2026-11-16
**Branch:** main
**HEAD:** 82f46ac

## Context & Status

Chef's task: build a multiple sequence aligner that is more accurate and
faster than the existing ones, after a survey of the arena leaderboard, the
arena aligners, ARIES and the literature; then publish it as a private
repository in the NeLLi-team organization with the arena-style workflow
figure, design card and code-overlap analysis.

Version 0.1.0 was published on 2026-11-16 (`NeLLi-team/supalign`, tag
`v0.1.0`). The same day an input-order artifact was found in its two
no-model modes and removed in version 0.1.1:

- Without a model, 0.1.0 chose the core of a large family as evenly spaced
  sequences in input order. QuanTest2 lists its three reference sequences
  first, so the first one was always in the core. With shuffled input the
  0.1.0 default scores SP 0.776 on QuanTest2, not the published 0.792
  (`--fast`: 0.761, not 0.766).
- 0.1.1 chooses the core from the sequences alone (representatives by greedy
  facility location without a model, farthest-first with embeddings) and
  lets added sequences vote for core columns directly. Scores are the same
  in original and shuffled order. No-model default on QuanTest2: SP 0.805,
  TC 0.708 in 61 s (FAMSA 0.787, 0.685 in 102 s). Teacher with GPU
  embeddings on QuanTest2: 0.866, 0.783 in 588 s (before 0.861, 0.776 in
  687 s).
- For every other tool and every cohort dataset with a complete result, one
  supalign mode now has a lower summed time and a higher mean SP and TC on
  all families and on the held-out test split.

Start reading at `README.md` (figures, results, correction note), then
`doc/index.md` and `tasks/METHODS.md` ("Input-order artifact in 0.1.0 and its
removal", "Fourth round of timed runs").

## Technical Implementation

### Work Completed
- `supalign/src/pipeline.rs`: `select_core` with `spread_picks` and
  `representative_picks`; direct votes in `align_large`; `relax_to_hubs`
  and the `table` field of `Core` removed; test
  `core_does_not_depend_on_input_order`.
- `supalign/src/params.rs`: `core_pick` (0 automatic, 1 farthest-first, 2
  representatives); `--fast` uses 8 core sequences per added sequence.
  Version 0.1.1 (`Cargo.toml`, `tests/cli.rs`).
- `bench/shuffled_run.sh`: runs supalign on a shuffled copy of the input,
  for order-independence checks through `bench/evalmsa.py run`.
- Timed reruns with 0.1.1: default, `--fast` and teacher with GPU
  embeddings on the cohort and the external sets; paired timings against
  FAMSA and a local PlaitMSA build. Student and teacher on CPU: see Gotchas.
- Arena-style figures and cards regenerated from commit `82f46ac`; code
  overlap recomputed; README, wiki page, design, methods and summary updated.

### Outcomes
- **What worked:** shuffling the input as a standard check; representatives
  as the core without a model; direct column votes when adding sequences
  (more accurate and faster in every mode).
- **What didn't:** the consistency step through the core for added
  sequences; farthest-first, most-central and centrality-spread cores
  without a model; representatives as the core with embeddings; half
  precision and another attention implementation for the GPU teacher (no
  gain: half precision was already in use).

### File Map
| File | Change | Notes |
|------|--------|-------|
| `supalign/src/pipeline.rs`, `params.rs` | Modified | Order-independent core, direct votes |
| `supalign/Cargo.toml`, `Cargo.lock`, `tests/cli.rs` | Modified | Version 0.1.1 |
| `bench/shuffled_run.sh` | Added | Shuffled-input wrapper |
| `docs/flow.*`, `docs/ontology.svg`, `docs/design_card.md`, `docs/figures.json`, `docs/model/*` | Regenerated | From commit `82f46ac` |
| `docs/code_overlap.json`, `tasks/code-overlap-methods.md` | Regenerated | 0.1.1 source |
| `README.md`, `doc/index.md`, `doc/design.md`, `SUMMARY.md`, `tasks/METHODS.md`, `results/lab_notebook.md` | Modified | Correction and new results |
| `results/2026-11-15_*/make_notebook.py`, notebooks | Modified | More paired tests, spread and time cells |

## Key Decisions

| Decision | Rationale |
|----------|-----------|
| Publish the artifact and its size in the README, the wiki page and the methods | The published claim that the no-model mode matched FAMSA on QuanTest2 rested on input order |
| Representatives (facility location) as the core without a model | Order-independent; QuanTest2 dev SP 0.805 against 0.775 for farthest-first and 0.761 for the most central sequences |
| Farthest-first stays for model modes | QuanTest2 dev SP 0.886 against 0.876 for representatives; order-independent already |
| Direct votes replace the consistency step for added sequences | QuanTest2 dev: 0.802 against 0.794 without a model in 39 s against 64 s; 0.886 against 0.877 with teacher embeddings |
| Default keeps 14 core sequences per added sequence and a whole-input limit of 150 | More hubs or a larger core gave SP 0.797 to 0.805 (flat); a lower limit halves the BAliBASE time but costs 0.003 TC |
| Push 0.1.1 before the student and CPU-teacher rows are re-timed | The correction should not wait two hours; the README names the binary of these rows |

## Knowledge Capture

### Lessons Learned
- A benchmark can leak through input order. QuanTest2 and PREFAB 4 list
  reference sequences first. Any choice by input position must be tested
  with shuffled input before a result is reported.
- A dev split on which a design was selected overstates an artifact: the
  inflation was 0.04 SP on the dev split and 0.016 on all families.
- The arena workflow-authoring session can fail its anchor check after two
  repair rounds; a second run usually passes.

### Gotchas
- Never use cores 24-31, their siblings 56-63, or GPU 2: the ARIES benchmark
  of `nelli-bio-bench` runs there. That directory is read-only for this
  project.
- The rows "supalign student (CPU)" and "supalign teacher (CPU)" of the
  cohort tables come from the binary of commit `8eb9a0f` until their reruns
  with 0.1.1 are copied into `work/runs/` (drivers started 09:50 UTC, logs
  `work/logs/rerun-v011-student.log` and `rerun-v011-teacher-cpu.log`; they
  ran side by side on cores 8-15 and 16-23). After they finish: run
  `evalsummary.py`, `extsummary.py`, both `make_notebook.py` and `nbconvert`,
  check the prose that quotes these rows, and update the provenance text.
- `bench/try.sh` uses cores 0-19 and must not run during a timed run.
- The design cards print the model id that the session reported ("gpt-6");
  the sessions were started with `-m gpt-6-astra`.
- `doc/` is the wiki source (MkDocs), `docs/` holds the arena-style figures
  and the handoffs.

## Moving Forward

### Next Steps
1. Copy in the reruns of the student and CPU-teacher rows (see Gotchas) and
   push the updated tables.
2. Chef decides whether to attach the model files to a GitHub release, which
   license applies, and whether to submit the no-model mode to the arena.
3. If the work continues: the no-model mode is still 0.01 to 0.03 below the
   shipped scores of the classical consistency tools on PREFAB 4; a
   partition-function or local pair model and a profile pass are untested.
   For the GPU teacher, `torch.compile` gave 1.46 times the throughput on one
   family and needs a test with varying batch shapes.

### Blockers
- None. A release with model files and an arena submission wait for Chef's
  decision.
