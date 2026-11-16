# Project status (2026-11-16 UTC)

`supalign` 0.1.1 is built, reviewed by the other model family, evaluated,
and published as the private repository `NeLLi-team/supalign`. Version
0.1.1 removes an input-order artifact of 0.1.0 in the two no-model modes
(`tasks/METHODS.md`, "Input-order artifact in 0.1.0 and its removal").
Details: `README.md` (figures and results), `doc/index.md` (wiki landing
page), the two executed notebooks under `results/`, and `tasks/METHODS.md`.

## Deliverables

| Item | Where | State |
| --- | --- | --- |
| Aligner 0.1.1 (Rust, 37 unit tests and one command-line test) | `supalign/` | done |
| Teacher and student models | `data/models/` (not in the repository), `ml/`, `train/` | done |
| Cohort evaluation, 940 families | `results/2026-11-15_cohort-evaluation/` | done |
| External check, 2,499 sets (939 independent of training and cohort) | `results/2026-11-15_external-sets/` | done |
| Survey with a source audit of the 20 arena MSA repositories, and design | `doc/survey.md`, `tasks/arena-audit/`, `doc/design.md` | done |
| Workflow figures, design cards, code overlap (arena style) | `README.md`, `docs/` | done |
| Wiki (local build, not published) | `pixi run -e docs wiki`, output in `work/site/` | done |
| Private GitHub repository, tags `v0.1.0` and `v0.1.1` | `NeLLi-team/supalign` | done |
| Download site for the model files (alpha testers, password-protected) | `supalign.newlineages.com`, `hosting/` | done |

## QC gates passed

- Scorer reproduces the upstream per-family table exactly for three tools.
- External scorer agrees with the `qscore` values shipped with the benchmark
  collection on 579 of 580 sets where the alignments appear identical.
- Rust encoder reproduces the PyTorch embeddings (cosine 0.99995 and
  0.999998).
- Random inputs give valid alignments (720 cases in 6 modes for the first
  build; 120 cases in the two no-model modes for 0.1.0 and for 0.1.1).
- Every supalign row of the cohort tables was timed with the 0.1.1 binary of
  commit `82f46ac`; the run records in the two notebooks name the binary of
  every row (`tasks/METHODS.md`, "Fourth round of timed runs").
- The core is no longer chosen by input position. With one fixed shuffled
  order, mean scores differ by at most 0.001 from the original order (both
  no-model modes on QuanTest2 and on the dev families of BAliBASE and
  HOMSTRAD; teacher mode on 49 QuanTest2 dev families); a unit test checks
  the choice of the core.
- For every other tool and every cohort dataset with a complete result, one
  supalign mode is faster and has a higher mean SP and TC, on all families
  and on the held-out test split.
- The figures and design cards were made by the arena generators from the
  published source; the anchors of both extractions were checked against it.

## Open points

- The model files are on the download site, not in the repository. Public
  hosting was deferred. No license has been chosen.
- The no-model mode is below the shipped scores of the classical consistency
  tools on PREFAB 4 (0.708 against 0.717 to 0.733).
- Residual review findings: `tasks/METHODS.md`, review sections.
