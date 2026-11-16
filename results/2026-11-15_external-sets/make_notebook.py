#!/usr/bin/env python3
"""Build ``external.ipynb``; execute it with ``jupyter nbconvert --execute``.

The logic lives in ``extsummary.py``; the notebook shows its results.
"""

from pathlib import Path

import nbformat

HERE = Path(__file__).resolve().parent

INTRO = """# supalign: external check on SABRE, OXBench and PREFAB 4

Question: does the accuracy of supalign hold on benchmark sets that took no
part in any setting? The three sets come from the bench 1.0 collection
(R. C. Edgar): SABRE, 423 sets built from SABmark 1.65; OXBench, 395 sets;
PREFAB 4, 1,681 sets of up to 50 sequences, of which two have a structural
reference alignment. Q is the fraction of reference residue pairs that the
test alignment reproduces and TC the fraction of reference columns, both on
the upper-case reference columns, means over sets. A failed set scores zero.

The supalign modes and four current aligners were run here by `runall`. The
rows marked "shipped scores" are the per-set scores of older aligners that
come with the collection."""

SETUP = """import sys

sys.path.insert(0, ".")
import extsummary as ev
import polars as pl

pl.Config.set_tbl_rows(40)
pl.Config.set_tbl_cols(20)
pl.Config.set_tbl_width_chars(240)
pl.Config.set_fmt_str_lengths(60)
rows = ev.all_rows()
print("per-set rows:", rows.height, "| tools:", rows["tool"].n_unique())
ev.run_records()"""

CHECK = """## Scorer check

The collection ships scores from its own program, `qscore`. MAFFT run here
(7.526, `--auto`) and the shipped MAFFT 6.603 L-INS-i give the same alignment
for many sets, and there the score computed here must equal the shipped one.
"same Q, other TC" counts sets where Q agrees and TC does not, which would
point to a different TC definition."""

ALL = """## All sets

Mean Q and TC per benchmark; summed wall time in seconds for the tools run
here (one process call per set, 8 threads)."""

UNSEEN = """## Subsets that are independent of training and of the cohort

Two things can favour supalign on these benchmarks. The teacher was trained
on CATH domain pairs, and the benchmarks were not excluded from that training
data. A set counts as *unseen* when none of its sequences hits (MMseqs2,
E-value at most 0.01) a CATH S40 domain of a superfamily that training could
use. And about half of the sets hold a reference sequence that is also in a
cohort family, on which the settings were chosen. A set counts as
*independent* when it is unseen and shares no reference sequence with the
cohort. The first table counts the sets; the second and third give the scores
on the unseen and on the independent sets."""

PAIRED = """## Paired comparisons

Per set: supalign minus the other tool, in Q; two-sided Wilcoxon signed-rank
test."""

PAIRED_CODE = """teacher = "supalign teacher (GPU embeddings)"
plain = "supalign, no model"
for mine, other in (
    (teacher, "MUMMALS (2008), shipped scores"),
    (teacher, "MAFFT 7.526 --auto"),
    (plain, "MAFFT 7.526 --auto"),
    (plain, "FAMSA 2.4.1"),
    (plain, "MSAProbs 0.9.7"),
    (plain, "ProbCons 1.12"),
    (plain, "ProbCons 1.12, shipped scores"),
    (plain, "MUSCLE 4.0, shipped scores"),
):
    print(mine, "minus", other)
    display(ev.paired(rows, mine, other))
independent = rows.filter(ev.SUBSETS["independent"])
for mine, other in (
    (teacher, "MUMMALS (2008), shipped scores"),
    (teacher, "MSAProbs 0.9.7"),
    (teacher, "ProbCons 1.12"),
    (teacher, "MUSCLE 4.0, shipped scores"),
    ("supalign student (CPU)", "MUMMALS (2008), shipped scores"),
    ("supalign student (CPU)", "MUSCLE 4.0, shipped scores"),
    (plain, "MAFFT 7.526 --auto"),
    (plain, "MSAProbs 0.9.7"),
    (plain, "ProbCons 1.12"),
):
    print(mine, "minus", other, "on the independent sets")
    display(ev.paired(independent, mine, other))"""

DOMINANCE_NOTE = """## Which supalign mode beats each tool

For every other tool run here and benchmark: the fastest supalign mode that is
faster and has a higher mean Q and a mean TC that is not lower, on all sets,
or `none`. On PREFAB 4 Q equals TC, because two sequences are scored."""

TIMES_NOTE = """## Summed wall time of the tools run here

Seconds per benchmark, all sets; one process call per set at 8 threads.
MSAProbs and ProbCons were not run on PREFAB 4."""

TIMES_CODE = """shipped = pl.col("tool").str.contains("shipped")
local = rows.filter(~shipped & ~pl.col("unfinished"))
(
    local.group_by("tool", "bench")
    .agg(pl.col("wall_s").sum().round(1))
    .pivot(on="bench", index="tool", values="wall_s")
    .sort("tool")
)"""

CELLS = [
    ("markdown", INTRO),
    ("code", SETUP),
    ("markdown", CHECK),
    ("code", "ev.scorer_check(rows)"),
    ("markdown", ALL),
    ("code", "ev.summary(rows)"),
    ("markdown", UNSEEN),
    ("code", "ev.set_counts(rows)"),
    ("code", 'ev.summary(rows, subset="unseen")'),
    ("code", 'ev.summary(rows, subset="independent")'),
    ("markdown", DOMINANCE_NOTE),
    ("code", "ev.dominance(rows)"),
    ("markdown", TIMES_NOTE),
    ("code", TIMES_CODE),
    ("markdown", PAIRED),
    ("code", PAIRED_CODE),
]


def main() -> int:
    """Write the notebook file."""
    notebook = nbformat.v4.new_notebook()
    for kind, source in CELLS:
        if kind == "markdown":
            notebook.cells.append(nbformat.v4.new_markdown_cell(source))
        else:
            notebook.cells.append(nbformat.v4.new_code_cell(source))
    nbformat.write(notebook, HERE / "external.ipynb")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
