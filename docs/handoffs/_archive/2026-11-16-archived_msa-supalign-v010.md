# Handoff: MSA - supalign 0.1.0 published as a private repository
**Date:** 2026-11-16
**Branch:** main
**HEAD:** b069b19

## Context & Status

Chef's task: study the MSA leaderboard in `../nelli-bio-bench`, the aligners
of the biocode-arena organization, the literature and the ongoing ARIES
benchmark, then build a multiple sequence aligner that is more accurate and
faster than the existing ones. On 2026-11-16 Chef added: publish the tool as
a private repository in the NeLLi-team GitHub organization as version 0.1,
with the workflow figure, the algorithm analysis and the code-overlap
analysis that the biocode-arena tool repositories show.

Done in this round:

- Source audit of all 20 MSA repositories of the biocode-arena organization
  (`tasks/arena-audit/`, summary in `doc/survey.md`).
- A second pair model for the mode without a language model (Gonnet 250
  beside BLOSUM62, posteriors combined by root mean square), chosen on the
  dev split. On all families the no-model default now scores BAliBASE SP
  0.884 and TC 0.617, HOMSTRAD 0.859 and 0.797, QuanTest2 0.792 and 0.695.
  It is faster and more accurate than MSAProbs, PlaitMSA and Column Accord on
  BAliBASE, and level with MSAProbs and ProbCons on SABRE and OXBench.
- Version 0.1.0 (`supalign --version`), build and run wrappers with the arena
  contract (`supalign/build.sh`, `supalign/run.sh`).
- Arena-style pages: workflow figures and design cards for the run with a
  model and the default run (`docs/`, `docs/model/`), token and semantic code
  overlap (`docs/code_overlap.json`), README in the arena layout.
- Fifth review by Astra (no blocker; two minor defects fixed).
- Private repository `NeLLi-team/supalign`, branch `main`, tag `v0.1.0`.

Start reading at `README.md` (figures, results), then `doc/index.md`
(results, limits, proposals) and `tasks/METHODS.md` (every command, version
and review).

## Technical Implementation

### Work Completed
- Second pair model: `supalign/src/subst.rs` (`GONNET250`, `gonnet250_odds`),
  `supalign/src/sparse.rs` (`SparseMat::root_mean_square`),
  `supalign/src/pipeline.rs` (`Scorer::posterior(.., both_models)`),
  `supalign/src/params.rs` (`gonnet_temp`, default 0.8; `--fast` sets 0).
- `supalign/src/main.rs`: `--version`; `supalign/tests/cli.rs`.
- Timed reruns of the two no-model modes on the cohort and the external sets
  with the 0.1.0 binary (drivers under `results/`), regenerated tables and
  notebooks, back-to-back timings against FAMSA and a local build of PlaitMSA
  (`bench/rematch.py`).
- Docs: `README.md`, `doc/index.md`, `doc/design.md`, `doc/survey.md`,
  `SUMMARY.md`, `results/lab_notebook.md`, `tasks/METHODS.md`.

### Outcomes
- **What worked:** a second substitution matrix (Gonnet 250 at temperature
  0.8) for the pairs of every core alignment; restricting it to the core of
  large inputs (most of the gain for 5% more time); reusing the arena's own
  generators from outside nelli-bio-bench for the figures and cards.
- **What didn't:** a second BLOSUM62 model at another temperature; posteriors
  raised to a power; the second model for added sequences (58% more time for
  0.003 SP); the second model in `--fast` (TC lower, 41% more time). The
  token code-overlap measure says nothing for a Rust tool, because the five
  reference packages hold no Rust code; the semantic measure works across
  languages.

### File Map
| File | Change | Notes |
|------|--------|-------|
| `supalign/src/subst.rs`, `sparse.rs`, `pipeline.rs`, `params.rs`, `pairbench.rs` | Modified | Second pair model |
| `supalign/src/main.rs`, `supalign/tests/cli.rs` | Modified, added | `--version` |
| `supalign/build.sh`, `supalign/run.sh` | Added | Arena contract `run.sh <in> <out> <threads>`; `SUPALIGN_MODEL` selects a model |
| `docs/flow.*`, `docs/ontology.svg`, `docs/design_card.md`, `docs/figures.json` | Added | Default run, made by the arena generators |
| `docs/model/*` | Added | Run with a model |
| `docs/code_overlap.json`, `tasks/code-overlap-methods.md` | Added | Token and semantic overlap |
| `tasks/arena-audit/*.md` | Added | Source audit, one note per arena repository |
| `tasks/arena-style-recipe.md` | Added | How to run the arena generators for a tool outside the catalog |
| `README.md`, `doc/*.md`, `SUMMARY.md`, `tasks/METHODS.md` | Modified | Results, figures, methods |

## Key Decisions

| Decision | Rationale |
|----------|-----------|
| Second pair model on Gonnet 250, temperature 0.8, root-mean-square combination | Dev split: BAliBASE SP 0.886 to 0.890 and TC 0.632 to 0.644, HOMSTRAD SP 0.848 to 0.856; the strongest arena tools combine several pair models (source audit) |
| Second model only for the pairs of core alignments | QuanTest2 dev: SP 0.798 to 0.804 for 5% more time; for every pair 0.807 for 70% more time |
| `--fast` keeps one model | It is the speed mode; with the second model TC fell on BAliBASE and the time rose by 41% |
| Model modes not timed again | Their alignments are byte-identical with the 0.1.0 build (940 families with teacher embeddings, 98 with the student) |
| Two design analyses, one per run mode | The arena extraction prompt describes the run that `run.sh` executes; the default run has no model, and the learned scores are the main design choice |
| Figures show "No scored runs" for supalign | The tool was not run in the arena; no rank or arena score is claimed |
| Publish the full history | The scan found no secret and no e-mail address; two early lines hold the path `/home/<user>/dev/nelli-bio-bench` |
| Model files stay out of the repository | 133 MB and 2.6 GB; a release with assets is a separate action that needs Chef's approval |

## Knowledge Capture

### Lessons Learned
- The arena generators run for a tool outside the catalog from a scratch
  directory (`tasks/arena-style-recipe.md`): a one-entry inventory with
  `status: ready`, empty rank and scores, and the source hash of
  `nbb.audit.artifact_sha256` is enough.
- The extraction describes only the run that `run.sh` executes. A tool with
  two modes needs one analysis per mode.
- Timed runs must not share the machine with other heavy jobs, also on other
  cores: one timing pass of the final build ran beside a byte-identity check
  and a CPU embedding job and was up to 12% slower. It was repeated on a
  quiet machine.
- The semantic code-overlap pilot (`analysis/codesim`) exists only in a
  worktree of nelli-bio-bench; its package embeddings are cached there.

### Gotchas
- Never use cores 24-31, their siblings 56-63, or GPU 2: the ARIES benchmark
  of `nelli-bio-bench` runs there. That directory is read-only for this
  project.
- The drivers stage the binary from `supalign/target/release` at each call
  and record `supalign_source_dirty` from `git status -- supalign`; untracked
  files in `supalign/` set it to true.
- `bench/try.sh` uses cores 0-19 and must not run during a timed run.
- The design cards print the model id that the session reported ("gpt-6");
  the sessions were started with `-m gpt-6-astra`.
- `doc/` is the wiki source (MkDocs), `docs/` holds the arena-style figures
  and the handoffs.
- `data/` and `work/` are links to the scratch disk and are not in git.

## Moving Forward

### Next Steps
1. Chef decides whether to attach the model files to a GitHub release (the
   student is 133 MB; the teacher is rebuilt from ESM-2 650M and the head),
   which license applies, and whether to submit the no-model mode to the
   arena.
2. If the work continues: close the remaining gap of the no-model mode on
   PREFAB 4 (0.708 against 0.717 to 0.733 for the shipped scores of ProbCons,
   Probalign, MAFFT L-INS-i, MUMMALS and MUSCLE 4.0) with a partition-function
   or local pair model, the techniques of the audit that were not tested.
3. Embed only the core with the teacher for large families, to cut the GPU
   time on QuanTest2.

### Blockers
- None for the published state. A release with model files and an arena
  submission wait for Chef's decision.
