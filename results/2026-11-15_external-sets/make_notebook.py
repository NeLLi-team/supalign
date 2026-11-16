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

UNSEEN = """## Sets without a training homolog

The teacher was trained on CATH domain pairs, and the three sets were not
excluded from that training data. A set counts as unseen when none of its
sequences hits (MMseqs2, E-value at most 0.01) a CATH S40 domain of a
superfamily that training could use. The table below uses only those sets."""

PAIRED = """## Paired comparisons

Per set: supalign minus the other tool, in Q; two-sided Wilcoxon signed-rank
test."""

PAIRED_CODE = """teacher = "supalign teacher (GPU embeddings)"
plain = "supalign, no model"
for mine, other in (
    (teacher, "MUMMALS (2008), shipped scores"),
    (teacher, "MAFFT 7.526 --auto"),
    (plain, "MAFFT 7.526 --auto"),
    (plain, "ProbCons 1.12, shipped scores"),
):
    print(mine, "minus", other)
    display(ev.paired(rows, mine, other))
unseen = rows.filter(pl.col("training_hits") == 0)
print(teacher, "minus MAFFT 7.526 --auto, sets without a training homolog")
display(ev.paired(unseen, teacher, "MAFFT 7.526 --auto"))"""

CELLS = [
    ("markdown", INTRO),
    ("code", SETUP),
    ("markdown", CHECK),
    ("code", "ev.scorer_check(rows)"),
    ("markdown", ALL),
    ("code", "ev.summary(rows)"),
    ("markdown", UNSEEN),
    ("code", "display(ev.set_counts(rows))\nev.summary(rows, unseen_only=True)"),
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
