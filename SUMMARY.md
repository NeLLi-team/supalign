# Project status (2026-11-16 UTC)

`supalign` 0.1.0 is built, reviewed five times by the other model family,
evaluated, and published as the private repository `NeLLi-team/supalign`.
Details: `README.md` (figures and results), `doc/index.md` (wiki landing
page), the two executed notebooks under `results/`, and `tasks/METHODS.md`.

## Deliverables

| Item | Where | State |
| --- | --- | --- |
| Aligner 0.1.0 (Rust, 36 unit tests and one command-line test) | `supalign/` | done |
| Teacher and student models | `data/models/` (not in the repository), `ml/`, `train/` | done |
| Cohort evaluation, 940 families | `results/2026-11-15_cohort-evaluation/` | done |
| External check, 2,499 sets (939 independent of training and cohort) | `results/2026-11-15_external-sets/` | done |
| Survey with a source audit of the 20 arena MSA repositories, and design | `doc/survey.md`, `tasks/arena-audit/`, `doc/design.md` | done |
| Workflow figures, design cards, code overlap (arena style) | `README.md`, `docs/` | done |
| Wiki (local build, not published) | `pixi run -e docs wiki`, output in `work/site/` | done |
| Private GitHub repository, tag `v0.1.0` | `NeLLi-team/supalign` | done |

## QC gates passed

- Scorer reproduces the upstream per-family table exactly for three tools.
- External scorer agrees with the `qscore` values shipped with the benchmark
  collection on 579 of 580 sets where the alignments appear identical.
- Rust encoder reproduces the PyTorch embeddings (cosine 0.99995 and
  0.999998).
- Random inputs give valid alignments (720 cases in 6 modes for the first
  build; 120 cases in the two no-model modes for 0.1.0).
- Timed model-mode runs use the binary of commit `8eb9a0f`; the two no-model
  modes were timed with the 0.1.0 binary of commit `b069b19`. The 0.1.0
  binary gives byte-identical alignments in the model modes and in `--fast`
  (`tasks/METHODS.md`, "Third round of timed runs").
- For every other tool and every cohort dataset with a complete result, one
  supalign mode is faster and has a higher mean SP and TC (all families).
- The figures and design cards were made by the arena generators from the
  published source; the anchors of both extractions were checked against it.

## Open points

- Model files are not in the repository; a release with assets needs Chef's
  decision. No license has been chosen.
- The no-model mode is below the shipped scores of the classical consistency
  tools on PREFAB 4 (0.708 against 0.717 to 0.733).
- Residual review findings: `tasks/METHODS.md`, review sections.
