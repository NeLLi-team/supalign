# Lab notebook

Dated entries: goal, driver or command, QC result, interpretation, next check.
Commands and versions are in `tasks/METHODS.md`.

## 2026-11-15, survey

- Goal: learn which alignment methods work on the arena leaderboard and why.
- Did: read the MSA leaderboard and the ARIES comparison in `nelli-bio-bench`,
  the code of 25 aligners in the biocode-arena organization, ARIES, and the
  literature (`tasks/polars-dovmed-runs/20261115-msa-plm/`, `-msa-fast/`).
- Result: every strong tool uses posterior consistency with a substitution
  matrix; ARIES uses language-model similarity without consistency and is
  slow. No tool combines learned residue scores, consistency and compiled
  code (`doc/survey.md`).
- Next: build that combination.

## 2026-11-15, harness and engine

- Goal: a scorer and runner that reproduce the published numbers, and a
  posterior-consistency engine in Rust.
- Did: `bench/msascore.py`, `bench/evalmsa.py` (dev split 30%, test split
  70%), `supalign/` (pair model, consistency, guide tree, progressive stage,
  core-and-add mode for large inputs).
- QC: the scorer reproduces the upstream per-family table exactly for three
  tools. A build problem hid AVX2 and FMA; fixed in
  `supalign/.cargo/config.toml`.
- Result: without a model the engine is at the level of the best classical
  tools and several times faster.

## 2026-11-15, teacher and student

- Goal: residue scores trained for structural alignment.
- Did: 15,162 CATH domain pairs aligned by TM-align, without superfamilies
  that hit a benchmark sequence; teacher head on frozen ESM-2 650M; student
  ESM-2 35M distilled on 104,642 Swiss-Prot sequences; both run natively in
  the binary.
- QC: validation top-1 0.70 (teacher) and 0.59 (student) on held-out
  superfamilies; Rust and PyTorch embeddings agree (cosine 0.99995 and
  0.999998).
- Result: teacher scores raise dev-split accuracy on all three datasets.
  A 2.4M-parameter convolutional student and ESM-2 8M were too weak.

## 2026-11-15, two independent reviews

- Goal: find defects before the final measurement.
- Did: two read-only reviews by the other model family
  (`tasks/reviews/codex-review-1.result.txt`, `-2.result.txt`).
- Result, review 1: one scale factor per row lost an alignment that starts
  after another, non-collinear one (1.2% of BAliBASE pairs). Fixed with
  exact checks and fallbacks to double precision and log space. Exact
  posteriors changed domain-shuffled families in both directions; the vote of
  sequences that lack a region was then set per mode on the dev split.
- Result, review 2: the checks missed a symmetric case. Reproduced by a test
  and fixed with a test of every row. Eight smaller findings fixed.
- Interpretation: all timed runs made before the last fix are void and were
  repeated.

## 2026-11-16 UTC, final cohort evaluation

- Goal: measure every supalign mode with one reviewed binary.
- Driver: `results/2026-11-15_cohort-evaluation/runall` (commit `8eb9a0f`,
  binary SHA-256 `1a2e4c5e9f199183...`), three chains on separate 8-core
  groups; records in `work/runs/final-*/provenance.json`.
- QC: 940 of 940 families valid in every mode; no failure. The scores of the
  no-model and teacher modes equal those of the previous commit to four
  decimals, except QuanTest2 SP in teacher mode (0.8611 against 0.8602).
  The cause was not examined; the row test can send more pairs to the exact
  routines.
- Result: `evaluation.ipynb`. Teacher mode: highest mean SP and TC on all
  three datasets. `--fast`: fastest tool on all three. Student mode: above
  every tool without a language model in mean SP; slow on QuanTest2.
- Interpretation: learned residue scores inside the consistency pipeline give
  the gain; the pipeline alone is at the level of the classical tools.

## 2026-11-16 UTC, external benchmarks

- Goal: test the result on benchmarks that took no part in any setting.
- Driver: `results/2026-11-15_external-sets/runall`; SABRE 423 sets, OXBench
  395, PREFAB 4 1,681 (bench 1.0 collection, checksum in `tasks/METHODS.md`).
- QC: the scorer agrees with the shipped `qscore` values on 579 of 580 sets
  where MAFFT 7.526 and the shipped MAFFT 6.603 reach the same Q. 526 of
  2,499 sets have a detectable homolog among the training superfamilies and
  are reported separately.
- Result: `external.ipynb`. Teacher mode scores highest on all three
  benchmarks, also on the sets without a training homolog (SABRE Q 0.848
  against 0.682 for the best older tool). The default no-model mode is at
  the level of Clustal Omega and below MAFFT and ProbCons on SABRE and
  PREFAB 4.
- Interpretation: the gain of the teacher mode carries over. The no-model
  settings, chosen on the cohort, do not make the pipeline better than the
  classical consistency tools on trimmed, distantly related domains.
- Next check: none planned; proposals are in `doc/index.md`.

## 2026-11-16 UTC, third review and input guards

- Review 3 found that extreme inputs can underflow in the first, unscaled
  row. Commit `b6b09b5` bounds settings and embedding scores. The guarded
  build gives byte-identical alignments on all 940 families without a model
  and on 879 families with stored teacher embeddings.

## 2026-11-16 UTC, second round: no-model mode and stronger baselines

- Goal: close the gaps left by the first evaluation (FAMSA on the QuanTest2
  frontier, the no-model mode below classical tools on external benchmarks)
  and add the strongest classical consistency tools.
- Did: dev-split sweeps of the no-model settings (`bench/try.sh`, labels
  `nm-*`, `nmq-*`); new defaults in commits `2de7bee` and `d346bc2`;
  MSAProbs and ProbCons runs; paired timings (`bench/rematch.py`); overlap of
  external sets with the cohort (`extbench.py overlap`).
- QC: model-mode alignments byte-identical on 888 families; 31 unit tests.
- Result: no-model default on the test split BAliBASE 0.870 / 0.598 (before
  0.852 / 0.573), HOMSTRAD 0.852 / 0.794 (0.847 / 0.789), QuanTest2 0.784 /
  0.690 in 61 s (0.798 / 0.708 in 151 s). On all families every other tool
  is beaten on every dataset by a supalign mode that is faster and has a
  higher mean SP and TC. External: the no-model default is now above MAFFT,
  Clustal Omega and Kalign and about 0.02 below ProbCons and MSAProbs.
- Interpretation: costly short flanks help trimmed, distantly related
  sequences; the gain for large families from a smaller core was partly
  chance (lower on the test split) but halves the time.
- Next check: none planned; proposals are in `doc/index.md`.

## 2026-11-16 UTC, third round: source audit, second pair model, version 0.1.0

- Goal: check the source of every arena aligner, use what the strongest ones
  do to raise the accuracy without a language model, and publish version
  0.1.0 with the figures of the arena tool pages.
- Did: source audit of 20 repositories (`tasks/arena-audit/`); dev-split
  tests of a second pair model and of posterior flattening (`bench/try.sh`,
  labels `ens-*`); commits `939ce08`, `df0dfaf`, `b069b19`; timed reruns of
  the two no-model modes; design analysis with the arena generators for two
  run modes; token and semantic code overlap.
- QC: 36 unit tests and one command-line test; `--fast` and model-mode
  alignments byte-identical to the timed builds; fifth review, two minor
  defects fixed.
- Result: no-model default on all families BAliBASE 0.884 / 0.617 in 76 s
  (before 0.875 / 0.610 in 51 s), HOMSTRAD 0.859 / 0.797 (0.850 / 0.788),
  QuanTest2 0.792 / 0.695 in 93 s (0.789 / 0.693 in 87 s). External: SABRE Q
  0.604 (0.576), OXBench 0.904 (0.896), PREFAB 4 0.708 (0.698). On the test
  split one near-tie remains (FAMSA on QuanTest2).
- Interpretation: a second substitution matrix helps most where sequences are
  distant (BAliBASE RV11 dev SP 0.680 to 0.710; SABRE). For large families
  the core carries most of the gain. The gap to the classical consistency
  tools is closed on SABRE and OXBench and remains on PREFAB 4.
- Next check: none planned; proposals are in `doc/index.md`.

## 2026-11-16 UTC, fourth round: input-order artifact, version 0.1.1

- Goal: more speed for large families; it turned into a correction.
- Did: profiled the stage that adds sequences to the core; tested direct
  column votes against the consistency step; found that order-independent
  cores scored lower than the evenly spaced one, and that QuanTest2 lists its
  reference sequences first; shuffled-input runs of 0.1.0 and of the new
  design (`bench/shuffled_run.sh`); commit `82f46ac` (0.1.1); timed reruns.
- QC: 37 unit tests and one command-line test, among them a test that the
  core does not depend on input order; 789 whole-input alignments identical
  to 0.1.0; 120 random inputs in two modes.
- Result: with shuffled input, 0.1.0 scores SP 0.776 on QuanTest2 without a
  model (published: 0.792). 0.1.1 scores 0.805 in both orders (61 s; FAMSA
  0.787 in 102 s), `--fast` 0.796 in 39 s, the teacher with GPU embeddings
  0.866 in 588 s (0.861 in 687 s before). On the test split no tool remains
  that is not beaten in mean accuracy and summed time by a supalign mode.
- Interpretation: the evenly spaced core was selected on the dev split
  because it scored best there; it scored best because the first reference
  sequence was always a core member. The consistency step for added
  sequences blurred the votes; direct votes are better in every mode.
- Follow-up the same day: the student and the teacher on CPU were re-timed
  with 0.1.1 (student on QuanTest2 SP 0.821, TC 0.727 in 3,644 s; before
  0.812, 0.714 in 3,847 s). Every supalign row of the cohort tables now comes
  from the 0.1.1 binary.
- Next check: shuffled-order runs for the student mode and the external
  benchmarks.
