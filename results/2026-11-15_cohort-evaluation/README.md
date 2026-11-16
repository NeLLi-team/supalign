# Cohort evaluation, 2026-11-15

What: timed runs of every supalign mode and of MAFFT, Clustal Omega, FAMSA,
Kalign and MSAProbs on the 940-family cohort of the ARIES comparison (BAliBASE
218, HOMSTRAD 571, QuanTest2 151), and the comparison with the tools measured
in nelli-bio-bench (ARIES, PlaitMSA, Column Accord, PosteriorWeaveGPU, pmsa,
MUSCLE).

Why: to test the claim that supalign is more accurate and faster than
existing aligners, with tuning confined to a 30% dev split.

| File | Role |
| --- | --- |
| `runall` | Driver: one process call per family, 8 threads, pinned cores, RAM disk |
| `evalsummary.py` | Tables, paired tests and the figure |
| `make_notebook.py` | Builds `evaluation.ipynb` |
| `evaluation.ipynb` | Executed report (tables, paired tests, figure) |
| `provenance.txt` | Revision and tool versions of the timed runs (generated) |

Reproduce:

```bash
TIMING_DIR=/dev/shm/supalign-timing ./runall
TIMING_DIR=/dev/shm/supalign-timing ./runall msaprobs
pixi run python make_notebook.py
pixi run jupyter nbconvert --to notebook --execute --inplace evaluation.ipynb
```

Per-family outputs and score tables are in `work/runs/<label>/`.
