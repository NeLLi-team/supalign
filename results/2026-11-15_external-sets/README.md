# External check on SABRE, OXBench and PREFAB 4, 2026-11-15

What: every supalign mode except the CPU teacher, and MAFFT, Clustal Omega,
FAMSA and Kalign, on three benchmark sets from the bench 1.0 collection
(R. C. Edgar, <https://www.drive5.com/bench/>): SABRE (423 sets, built from
SABmark 1.65), OXBench (395 sets) and PREFAB 4 (1,681 sets). The collection
also ships per-set scores of 13 older aligners, which the notebook reads.

Why: no supalign setting was chosen on these sets, so they test whether the
result of the cohort evaluation carries over. The teacher's training data
were not filtered against these sets, so the notebook also reports the sets
without a detectable homolog among the training superfamilies.

| File | Role |
| --- | --- |
| `runall` | Driver: download and checksum, homolog flags, one process call per set at 8 threads |
| `extbench.py` | Runner, scorer (Q and TC on upper-case reference columns) and homolog flags |
| `test_extbench.py` | Tests of the scorer |
| `extsummary.py` | Tables and paired tests |
| `make_notebook.py` | Builds `external.ipynb` |
| `external.ipynb` | Executed report |

Reproduce:

```bash
TIMING_DIR=/dev/shm/supalign-timing ./runall
pixi run python make_notebook.py
pixi run jupyter nbconvert --to notebook --execute --inplace external.ipynb
uvx pytest -q test_extbench.py
```

Per-set outputs and score tables are in `work/runs-ext/<label>/`.
