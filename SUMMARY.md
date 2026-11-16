# Project status (2026-11-16 UTC)

`supalign` is built, reviewed three times by the other model family and
evaluated. Details: `doc/index.md` (wiki landing page), the two executed
notebooks under `results/`, and `tasks/METHODS.md`.

## Deliverables

| Item | Where | State |
| --- | --- | --- |
| Aligner (Rust, 31 unit tests) | `supalign/` | done |
| Teacher and student models | `data/models/` (not in the repository), `ml/`, `train/` | done |
| Cohort evaluation, 940 families | `results/2026-11-15_cohort-evaluation/` | done |
| External check, 2,499 sets (939 independent of training and cohort) | `results/2026-11-15_external-sets/` | done |
| Survey and design | `doc/survey.md`, `doc/design.md` | done |
| Wiki (local build, not published) | `pixi run -e docs wiki`, output in `work/site/` | done |

## QC gates passed

- Scorer reproduces the upstream per-family table exactly for three tools.
- External scorer agrees with the `qscore` values shipped with the benchmark
  collection on 579 of 580 sets where the alignments appear identical.
- Rust encoder reproduces the PyTorch embeddings (cosine 0.99995 and
  0.999998).
- 720 random inputs in 6 modes give valid alignments.
- Timed model-mode runs use the binary of commit `8eb9a0f`, no-model runs
  that of `d346bc2`; the later commits leave model-mode alignments
  byte-identical (888 families).
- For every other tool and every cohort dataset with a complete result, one
  supalign mode is faster and has a higher mean SP and TC.

## Open points

- The repository is local; pushing or publishing needs Chef's decision.
- Residual review findings: `tasks/METHODS.md`, review sections.
