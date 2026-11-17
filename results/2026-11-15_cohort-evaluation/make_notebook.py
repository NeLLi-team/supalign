#!/usr/bin/env python3
"""Build ``evaluation.ipynb``; execute it with ``jupyter nbconvert --execute``.

The logic lives in ``evalsummary.py``; the notebook shows its results.
"""

from pathlib import Path

import nbformat

HERE = Path(__file__).resolve().parent

INTRO = """# supalign: evaluation on the 940-family cohort

Question: is supalign more accurate and faster than existing aligners on
structural benchmarks? Cohort: BAliBASE (218 families), HOMSTRAD (571) and
QuanTest2 (151 families of 1000 sequences, 3 scored), the cohort of the ARIES
comparison in nelli-bio-bench. Metrics: sum-of-pairs score (SP) and strict
total-column score (TC) on reference core columns, means over families; a
failed or missing family scores zero. Wall time is summed over families, one
family per process call at 8 threads.

The supalign modes, MAFFT, Clustal Omega, FAMSA and Kalign were timed by
`runall` in this directory. The other tools come from the frozen table of the
nelli-bio-bench campaign (same host, 8 threads)."""

TEST = """## Held-out test split

Every supalign setting that was chosen by looking at benchmark scores (guide
distance, core size, number of core sequences per added sequence, which of two
calibrations to use, the vote of sequences that lack a region) was chosen on
the dev split, 30% of the families. The table below uses only the other 70%."""

RUNS_NOTE = """## Timed runs

One record per supalign run: start time, source revision, hash of the timed
binary and the cores it was pinned to. The four reference aligners were timed
earlier on 2026-11-15 with the same driver, before these records existed."""

CAPTION = """**Figure.** Mean sum-of-pairs score against summed wall time for each
dataset (BAliBASE 218 families, HOMSTRAD 571, QuanTest2 151). One numbered
point per tool with a complete result; the key is below the panels. Filled circles
in the accent colour are supalign modes; grey squares are other tools. Time
axis: log scale, seconds, one process call per family at 8 threads; ARIES,
PosteriorWeaveGPU and the GPU mode of supalign also use one GPU. Up and to the
left is better."""

SETUP = """import sys
from pathlib import Path

sys.path.insert(0, ".")
import evalsummary as ev
import polars as pl

pl.Config.set_tbl_rows(60)
pl.Config.set_tbl_cols(20)
pl.Config.set_tbl_width_chars(240)
pl.Config.set_fmt_str_lengths(60)
print(ev.provenance())
rows = ev.all_rows()
print("per-family rows:", rows.height, "| tools:", rows["tool"].n_unique())"""

PAIRED = """teacher = "supalign teacher (GPU embeddings)"
print("all families")
display(ev.paired(rows, teacher, "ARIES (GPU)"))
print("test split")
display(ev.paired(rows, teacher, "ARIES (GPU)", "test"))
print("teacher minus PlaitMSA, all families")
display(ev.paired(rows, teacher, "PlaitMSA"))"""

OTHERS = """plain = "supalign, no model"
student = "supalign student (CPU)"
for other in (
    "MSAProbs 0.9.7",
    "PlaitMSA",
    "Column Accord",
    "PosteriorWeaveGPU (GPU)",
    "FAMSA 2.4.1",
):
    print(plain, "minus", other, "| all families")
    display(ev.paired(rows, plain, other))
    print(plain, "minus", other, "| test split")
    display(ev.paired(rows, plain, other, "test"))
for other in ("PlaitMSA", "ARIES (GPU)"):
    print(student, "minus", other, "| test split")
    display(ev.paired(rows, student, other, "test"))"""

WHOLE = """## Whole cohort

Mean SP and TC per dataset, and summed wall time in seconds. Empty cells: no
complete result for that dataset."""

PAIRED_NOTE = """## Paired comparison with ARIES and PlaitMSA

Per family: supalign with teacher scores minus the other tool; two-sided
Wilcoxon signed-rank test."""

OTHERS_NOTE = """## No-model and student modes against other tools

Per family: the supalign mode minus the other tool; two-sided Wilcoxon
signed-rank test. A positive mean difference with more families "worse" than
"better" means that a few families with a large difference carry the mean."""

SPREAD_NOTE = """## QuanTest2: the no-model mode against PlaitMSA, family by family

The mean SP of the no-model mode is higher, but PlaitMSA scores higher in
most families. The cell gives the median of the per-family difference
(supalign minus PlaitMSA) and counts the families with a large difference in
either direction."""

SPREAD_CODE = """mine = rows.filter(
    (pl.col("dataset") == "QuanTest2") & (pl.col("tool") == "supalign, no model")
).select("key", mine="sp")
other = rows.filter(
    (pl.col("dataset") == "QuanTest2") & (pl.col("tool") == "PlaitMSA")
).select("key", other="sp")
diff = mine.join(other, on="key").with_columns(d=pl.col("mine") - pl.col("other"))
diff.select(
    families=pl.len(),
    mean_difference=pl.col("d").mean().round(4),
    median_difference=pl.col("d").median().round(4),
    supalign_higher_by_more_than_half=(pl.col("d") > 0.5).sum(),
    plaitmsa_higher_by_more_than_half=(pl.col("d") < -0.5).sum(),
)"""

FRONTIER_NOTE = """## Accuracy-time frontier

Tools for which no other tool with a complete result on the dataset is both
at least as fast and at least as accurate (first table: SP, second: TC)."""

DOMINANCE_NOTE = """## Which supalign mode beats each tool

For every other tool and dataset: the fastest supalign mode that is faster
and has a higher mean SP and a higher mean TC than that tool, or `none`.
First table: all families. Second table: the held-out test split."""

CELLS = [
    ("markdown", INTRO),
    ("code", SETUP),
    ("markdown", RUNS_NOTE),
    ("code", "ev.run_records()"),
    ("markdown", WHOLE),
    ("code", "ev.wide(ev.summary(rows))"),
    ("markdown", TEST),
    ("code", 'ev.wide(ev.summary(rows, "test"))'),
    ("markdown", PAIRED_NOTE),
    ("code", PAIRED),
    ("markdown", OTHERS_NOTE),
    ("code", OTHERS),
    ("markdown", SPREAD_NOTE),
    ("code", SPREAD_CODE),
    ("markdown", "## BAliBASE by reference set (all families)"),
    ("code", "ev.balibase_sets(rows)"),
    ("markdown", FRONTIER_NOTE),
    ("code", 'display(ev.frontier(rows, "SP"))\nev.frontier(rows, "TC")'),
    ("markdown", DOMINANCE_NOTE),
    ("code", 'display(ev.dominance(rows))\nev.dominance(rows, "test")'),
    ("markdown", "## Accuracy against wall time"),
    ("code", 'ev.pareto_figure(rows, Path("accuracy_vs_time"))'),
    ("markdown", CAPTION),
]


def main() -> int:
    """Write the notebook file."""
    notebook = nbformat.v4.new_notebook()
    for kind, source in CELLS:
        if kind == "markdown":
            notebook.cells.append(nbformat.v4.new_markdown_cell(source))
        else:
            notebook.cells.append(nbformat.v4.new_code_cell(source))
    nbformat.write(notebook, HERE / "evaluation.ipynb")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
