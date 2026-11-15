# supabiocode

## Objective

Build a protein multiple sequence aligner that is more accurate and faster than existing tools, and prove it on held-out structural benchmarks.

## Reproduce

1. Put immutable inputs under `data/raw/` and record their provenance in `data/README.md`.
2. Resolve the environment with `pixi install` and commit `pixi.lock`.
3. Fill `tasks/hypotheses.md` before exploratory analysis.
4. Add one dated `results/YYYY-MM-DD_topic/runall` driver per experiment.
