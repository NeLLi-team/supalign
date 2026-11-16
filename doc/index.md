# supabiocode

**Question.** Can a new protein multiple sequence aligner be more accurate and
faster than the aligners on the biocode-arena leaderboard and than ARIES, the
language-model aligner that leads the current comparison?

**Outcome (2026-11-16 UTC).** In teacher mode, `supalign` has a higher mean
sum-of-pairs (SP) and total-column (TC) score than every other aligner with a
complete result on each of the three cohort datasets (eleven aligners; eight
on QuanTest2), and its summed wall time is 13 to 179 times shorter than that
of ARIES. Three external benchmarks, on which no setting was chosen, confirm
the accuracy. Over all families of each dataset, one supalign mode has a
lower summed time and a higher mean SP and TC than each other aligner, and
only supalign modes are on the accuracy-time frontier; on the held-out test
split alone one near-tie remains. Without a model, supalign has the highest
mean SP of the tools without a language model on each cohort dataset. On two
external benchmarks its mean Q is close to or above that of MSAProbs and
ProbCons at a fraction of their time; on the third, PREFAB 4, it is 0.01 to
0.03 below the shipped scores of such tools.
supalign 0.1.0 is published as the private repository `NeLLi-team/supalign`.

## Status

| Work item | State | Evidence |
| --- | --- | --- |
| Survey of the leaderboard, 25 arena aligners, ARIES and the literature | done | [Survey](survey.md) |
| Source audit of all 20 MSA repositories of the biocode-arena organization | done | [Survey](survey.md), `tasks/arena-audit/` |
| Aligner `supalign` 0.1.0 (Rust), 36 unit tests and one command-line test | done | `supalign/`, [design](design.md) |
| Teacher and student models; detectable benchmark homologs excluded from training | done | `tasks/METHODS.md` |
| Timed evaluation on 940 families, dev and test split | done | [notebook](results/evaluation.ipynb) |
| External check on SABRE, OXBench and PREFAB 4 | done | [notebook](results/external.ipynb) |
| Five reviews by the other model family | done, findings fixed or listed | `tasks/METHODS.md` |
| Second round: no-model mode retuned on the dev split; MSAProbs and ProbCons added as baselines | done | `tasks/METHODS.md` |
| Third round: second pair model (Gonnet 250) for the no-model mode, chosen on the dev split | done | `tasks/METHODS.md` |
| Workflow figures, design cards and code overlap in the style of the arena tool pages | done | `README.md`, `docs/` |
| Private repository `NeLLi-team/supalign`, version 0.1.0 | done | GitHub |
| Model files as release assets, arena submission | Chef's decision | not started |

## Method in brief

supalign scores residue pairs with a learned encoder and feeds the scores
into a posterior-consistency pipeline ([design](design.md)). It has three
kinds of mode. In teacher mode the encoder is the frozen ESM-2 650M language
model with a small head trained on 15,162 structurally aligned CATH domain
pairs. In student mode it is ESM-2 35M, distilled from the teacher. Without
a model the same pipeline scores residue pairs with substitution matrices:
the default combines the posteriors of a BLOSUM62 and a Gonnet 250 pair
model, and `--fast` uses BLOSUM62 alone.
Large families (above 64 sequences with a model, above 150 without) are
aligned as a core plus added sequences.

## Results on the cohort

The cohort is that of the ARIES comparison in `nelli-bio-bench`: BAliBASE
(218 families), HOMSTRAD (571) and QuanTest2 (151 families of 1,000
sequences). SP and TC are means over families on reference core columns; a
failed family scores zero. Time is the summed wall time at 8 threads, one
process call per family. Rows from "ARIES" down were measured by the
`nelli-bio-bench` campaign on the same host; the other rows were timed here.

<!-- results-all:start -->
| Tool | BAliBASE SP | TC | time (s) | HOMSTRAD SP | TC | time (s) | QuanTest2 SP | TC | time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.915 | 0.679 | 108 | 0.912 | 0.858 | 18 | 0.861 | 0.776 | 687 |
| supalign teacher (CPU) | 0.915 | 0.679 | 6357 | 0.912 | 0.858 | 1227 | n/a | n/a | n/a |
| supalign student (CPU) | 0.897 | 0.625 | 533 | 0.873 | 0.814 | 88 | 0.812 | 0.714 | 3847 |
| supalign, no model | 0.884 | 0.617 | 76 | 0.859 | 0.797 | 3 | 0.792 | 0.695 | 93 |
| supalign --fast, no model | 0.866 | 0.561 | 15 | 0.850 | 0.788 | 3 | 0.766 | 0.667 | 34 |
| MSAProbs 0.9.7 | 0.878 | 0.611 | 862 | 0.849 | 0.785 | 17 | n/a | n/a | n/a |
| MAFFT 7.526 --auto | 0.866 | 0.585 | 483 | 0.830 | 0.766 | 95 | 0.757 | 0.661 | 128 |
| Clustal Omega 1.2.4 | 0.840 | 0.559 | 217 | 0.841 | 0.778 | 12 | 0.764 | 0.666 | 2380 |
| FAMSA 2.4.1 | 0.834 | 0.516 | 65 | 0.844 | 0.780 | 14 | 0.787 | 0.685 | 102 |
| Kalign 3.6.0 | 0.788 | 0.439 | 26 | 0.789 | 0.726 | 4 | 0.582 | 0.473 | 74 |
| ARIES (GPU) | 0.874 | 0.590 | 2359 | 0.900 | 0.839 | 3280 | 0.811 | 0.714 | 8840 |
| PlaitMSA | 0.876 | 0.601 | 114 | 0.849 | 0.785 | 36 | 0.785 | 0.695 | 3839 |
| Column Accord | 0.878 | 0.598 | 634 | 0.859 | 0.797 | 41 | 0.723 | 0.620 | 9000 |
| PosteriorWeaveGPU (GPU) | 0.881 | 0.625 | 138 | 0.848 | 0.781 | 53 | 0.693 | 0.593 | 15560 |
| pmsa 0.1.0 | 0.866 | 0.579 | 262 | 0.850 | 0.784 | 29 | n/a | n/a | n/a |
| MUSCLE 5.3 | 0.870 | 0.581 | 1514 | 0.845 | 0.779 | 24 | n/a | n/a | n/a |
<!-- results-all:end -->

Every setting chosen with benchmark scores was chosen on a dev split of 30% of
the families. On the other 70%:

<!-- results-test:start -->
| Tool | BAliBASE SP | TC | time (s) | HOMSTRAD SP | TC | time (s) | QuanTest2 SP | TC | time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.915 | 0.682 | 64 | 0.917 | 0.868 | 13 | 0.853 | 0.768 | 479 |
| supalign teacher (CPU) | 0.915 | 0.682 | 3829 | 0.917 | 0.868 | 831 | n/a | n/a | n/a |
| supalign student (CPU) | 0.896 | 0.621 | 317 | 0.877 | 0.822 | 59 | 0.811 | 0.715 | 2666 |
| supalign, no model | 0.881 | 0.601 | 40 | 0.861 | 0.803 | 2 | 0.787 | 0.691 | 65 |
| supalign --fast, no model | 0.862 | 0.551 | 9 | 0.852 | 0.794 | 2 | 0.757 | 0.659 | 24 |
| MSAProbs 0.9.7 | 0.876 | 0.610 | 469 | 0.850 | 0.791 | 10 | n/a | n/a | n/a |
| MAFFT 7.526 --auto | 0.868 | 0.589 | 334 | 0.833 | 0.773 | 66 | 0.758 | 0.669 | 86 |
| Clustal Omega 1.2.4 | 0.837 | 0.557 | 131 | 0.842 | 0.784 | 7 | 0.765 | 0.669 | 1633 |
| FAMSA 2.4.1 | 0.832 | 0.514 | 37 | 0.846 | 0.788 | 10 | 0.787 | 0.687 | 70 |
| Kalign 3.6.0 | 0.787 | 0.432 | 16 | 0.795 | 0.736 | 3 | 0.581 | 0.476 | 53 |
| ARIES (GPU) | 0.881 | 0.607 | 1459 | 0.904 | 0.848 | 2314 | 0.814 | 0.716 | 6105 |
| PlaitMSA | 0.875 | 0.600 | 58 | 0.850 | 0.791 | 25 | 0.780 | 0.688 | 2723 |
| Column Accord | 0.874 | 0.590 | 356 | 0.859 | 0.803 | 27 | 0.710 | 0.609 | 5784 |
| PosteriorWeaveGPU (GPU) | 0.878 | 0.618 | 83 | 0.850 | 0.788 | 37 | 0.692 | 0.595 | 10738 |
| pmsa 0.1.0 | 0.865 | 0.569 | 141 | 0.851 | 0.790 | 20 | n/a | n/a | n/a |
| MUSCLE 5.3 | 0.868 | 0.574 | 725 | 0.847 | 0.785 | 14 | n/a | n/a | n/a |
<!-- results-test:end -->

In teacher mode supalign has the highest mean SP and TC on each dataset. The
nearest tool is PosteriorWeaveGPU on BAliBASE (SP 0.881 and TC 0.625, against
0.915 and 0.679) and ARIES on HOMSTRAD (0.900 and 0.839 against 0.912 and
0.858) and on QuanTest2 (0.811 and 0.714 against 0.861 and 0.776). On the test
split supalign exceeds ARIES in all six paired comparisons (Wilcoxon
signed-rank test, largest p-value 9.3e-10). On the whole cohort, teacher mode
takes 108 s on BAliBASE, 18 s on HOMSTRAD and 687 s on QuanTest2; ARIES takes
2,359 s, 3,280 s and 8,840 s.

The student mode runs on CPU alone. Its mean SP is higher than that of every
tool without a language model on all three datasets. On the test split its SP
is significantly lower than that of ARIES on HOMSTRAD (difference 0.027,
p = 3.4e-10); the differences on BAliBASE and QuanTest2 are not significant
(p = 0.12 and 0.56). The student mode is slow on large families: QuanTest2
takes 3,847 s, because the binary embeds 1,000 sequences per family on CPU.
The teacher also runs on CPU inside the binary. Its scores then equal those
of the GPU path to three decimals (BAliBASE SP 0.915 and TC 0.679, HOMSTRAD
0.912 and 0.858), but it takes 6,357 s on BAliBASE and 1,227 s on HOMSTRAD.

The default no-model mode combines two pair models (BLOSUM62 and Gonnet 250)
and has the highest mean SP of the tools without a language model on each
dataset. On BAliBASE (SP 0.884, TC 0.617, 76 s) it is above MSAProbs (0.878,
0.611; 862 s), Column Accord (0.878, 0.598; 634 s), PlaitMSA (0.876, 0.601;
114 s) and, in SP, PosteriorWeaveGPU (0.881; 138 s). The SP difference is
significant against PlaitMSA and PosteriorWeaveGPU (p = 0.037 and 0.019) and
not against MSAProbs or Column Accord (p = 0.053 and 0.15); PosteriorWeaveGPU
has the higher TC (0.625, p = 0.85). On HOMSTRAD its mean SP (0.859) equals
that of Column Accord to three decimals (the paired difference is not
significant, p = 0.72) and is above that of the other tools without a
language model. On QuanTest2 (0.792) it is above FAMSA (0.787), though not
significantly (p = 0.46), and it is faster than FAMSA (93 s against 102 s;
94 s against 105 s when the two are timed back to back; `tasks/METHODS.md`,
"Third round of timed runs"). PlaitMSA has a lower
mean SP on QuanTest2 (0.785) but the higher score in 109 of 151 families
(median difference 0.025, p = 2.0e-08): nine families in which it scores more
than 0.5 below supalign carry the mean ([notebook](results/evaluation.ipynb),
"QuanTest2: the no-model mode against PlaitMSA, family by family"). It takes 3,839 s. `--fast` uses
BLOSUM62 alone and is the fastest tool on each dataset (15 s, 3 s and 34 s;
Kalign takes 26 s, 4 s and 74 s).

On all families of each dataset only supalign modes are on the accuracy-time
frontier, for SP and for TC. For every other tool and every dataset with a
complete result, one supalign mode is faster and has a higher mean SP and a
higher mean TC ([notebook](results/evaluation.ipynb), "Which supalign mode
beats each tool"). On the held-out test split alone this fails for one pair
of tool and dataset. Against FAMSA on QuanTest2 the default no-model mode is
faster (65 s against 70 s) with a mean TC of 0.691 against 0.687 and the same
mean SP to three decimals (0.787); neither difference is significant
(p = 0.37 and 0.63). Against PlaitMSA on BAliBASE, the near-tie of the
previous round, the default no-model mode is now faster (40 s against 58 s)
with a higher mean SP (0.881 against 0.875) and TC (0.601 against 0.600);
these differences are not significant (p = 0.20 and 0.25). Timed back to
back on all BAliBASE families, supalign takes 74 s and PlaitMSA, built here
from its published source, 88 s (`tasks/METHODS.md`, "Third round of timed
runs").

These results fit two lines of earlier work that the [survey](survey.md)
describes. Language-model residue similarity improves the alignment of remote
homologs, in pairwise aligners (EBA, doi:10.1093/bioinformatics/btad786;
OTalign, doi:10.1093/bioinformatics/btag476) and in ARIES
(doi:10.64898/2026.01.02.697423). Posterior consistency is what the most
accurate substitution-matrix tools on BAliBASE share. ARIES has no consistency
step and is behind those tools on BAliBASE; supalign has both, and its margin
over ARIES in TC is largest there (0.090 on all families).

![Mean SP against summed wall time](results/accuracy_vs_time.png)

**Figure.** Mean SP against summed wall time for each dataset. One numbered
point per tool with a complete result; the key is on the right. Filled circles
are supalign modes, grey squares other tools. Time axis: log scale, seconds,
one process call per family at 8 threads; ARIES, PosteriorWeaveGPU and the GPU
mode of supalign also use one GPU.

## Results on external benchmarks

No supalign setting was chosen on SABRE (423 sets, from SABmark 1.65), OXBench
(395 sets) or PREFAB 4 (1,681 sets). Q is the fraction of reference residue
pairs that an alignment reproduces and TC the fraction of reference columns;
both are means over the sets of a benchmark. "Shipped scores" are per-set
scores of older aligners that come with the benchmark collection; MSAProbs and
ProbCons were run here on SABRE and OXBench only.

<!-- external-all:start -->
| Tool | SABRE Q | TC | OXBench Q | TC | PREFAB 4 Q | TC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.818 | 0.689 | 0.958 | 0.911 | 0.812 | 0.812 |
| supalign student (CPU) | 0.737 | 0.556 | 0.929 | 0.860 | 0.773 | 0.773 |
| supalign, no model | 0.604 | 0.402 | 0.904 | 0.823 | 0.708 | 0.708 |
| supalign --fast, no model | 0.577 | 0.380 | 0.896 | 0.807 | 0.669 | 0.669 |
| MSAProbs 0.9.7 | 0.603 | 0.400 | 0.901 | 0.817 | n/a | n/a |
| ProbCons 1.12 | 0.597 | 0.392 | 0.897 | 0.809 | n/a | n/a |
| MAFFT 7.526 --auto | 0.575 | 0.373 | 0.886 | 0.793 | 0.695 | 0.695 |
| Clustal Omega 1.2.4 | 0.550 | 0.355 | 0.889 | 0.800 | 0.670 | 0.670 |
| FAMSA 2.4.1 | 0.565 | 0.368 | 0.896 | 0.808 | 0.661 | 0.661 |
| Kalign 3.6.0 | 0.483 | 0.296 | 0.867 | 0.763 | 0.557 | 0.557 |
| MUMMALS (2008), shipped scores | 0.621 | 0.424 | 0.902 | 0.818 | 0.727 | 0.727 |
| MUSCLE 4.0, shipped scores | 0.594 | 0.389 | 0.901 | 0.813 | 0.733 | 0.733 |
| ProbCons 1.12, shipped scores | 0.597 | 0.392 | 0.897 | 0.809 | 0.717 | 0.717 |
| Probalign 1.0, shipped scores | 0.595 | 0.386 | 0.900 | 0.817 | 0.719 | 0.719 |
| MAFFT 6.603 L-INS-i, shipped scores | 0.579 | 0.368 | 0.890 | 0.798 | 0.723 | 0.723 |
| Kalign 2.03, shipped scores | 0.521 | 0.332 | 0.884 | 0.789 | 0.623 | 0.623 |
| ClustalW, shipped scores | 0.519 | 0.316 | 0.894 | 0.802 | 0.617 | 0.617 |
<!-- external-all:end -->

Two things can favour supalign here. The training data of the teacher were
not filtered against these benchmarks, and about half of the sets hold a
reference sequence that is also in a cohort family (270 of 423 SABRE sets,
186 of 395 OXBench sets and 768 of 1,681 PREFAB 4 sets). The next table uses
only the independent sets: no reference sequence in common with the cohort,
and no sequence with a detectable homolog (MMseqs2, E-value at most 0.01)
among the CATH superfamilies that training could use. These are 89 SABRE
sets, 197 OXBench sets and 653 PREFAB 4 sets.

<!-- external-independent:start -->
| Tool | SABRE Q | TC | OXBench Q | TC | PREFAB 4 Q | TC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.803 | 0.661 | 0.964 | 0.922 | 0.802 | 0.802 |
| supalign student (CPU) | 0.736 | 0.563 | 0.935 | 0.874 | 0.765 | 0.765 |
| supalign, no model | 0.656 | 0.478 | 0.916 | 0.849 | 0.694 | 0.694 |
| supalign --fast, no model | 0.645 | 0.469 | 0.911 | 0.842 | 0.653 | 0.653 |
| MSAProbs 0.9.7 | 0.657 | 0.474 | 0.914 | 0.846 | n/a | n/a |
| ProbCons 1.12 | 0.662 | 0.486 | 0.912 | 0.840 | n/a | n/a |
| MAFFT 7.526 --auto | 0.613 | 0.419 | 0.900 | 0.822 | 0.678 | 0.678 |
| Clustal Omega 1.2.4 | 0.622 | 0.425 | 0.900 | 0.821 | 0.656 | 0.656 |
| FAMSA 2.4.1 | 0.630 | 0.458 | 0.912 | 0.840 | 0.651 | 0.651 |
| Kalign 3.6.0 | 0.552 | 0.365 | 0.887 | 0.802 | 0.528 | 0.528 |
| MUMMALS (2008), shipped scores | 0.661 | 0.488 | 0.914 | 0.841 | 0.717 | 0.717 |
| MUSCLE 4.0, shipped scores | 0.637 | 0.445 | 0.916 | 0.847 | 0.721 | 0.721 |
| ProbCons 1.12, shipped scores | 0.662 | 0.481 | 0.912 | 0.840 | 0.695 | 0.695 |
| Probalign 1.0, shipped scores | 0.650 | 0.463 | 0.913 | 0.844 | 0.707 | 0.707 |
| MAFFT 6.603 L-INS-i, shipped scores | 0.629 | 0.429 | 0.904 | 0.828 | 0.705 | 0.705 |
| Kalign 2.03, shipped scores | 0.596 | 0.428 | 0.902 | 0.826 | 0.607 | 0.607 |
| ClustalW, shipped scores | 0.579 | 0.381 | 0.911 | 0.839 | 0.606 | 0.606 |
<!-- external-independent:end -->

In teacher mode supalign scores highest on all three benchmarks, also on the
independent sets. There Q is:

- SABRE: 0.803 against 0.662 for ProbCons, the best other tool (paired
  Wilcoxon signed-rank test on 89 sets, p = 3.9e-07);
- OXBench: 0.964 against 0.916 for MUSCLE 4.0 (197 sets, p = 1.6e-11);
- PREFAB 4: 0.802 against 0.721 for MUSCLE 4.0 (653 sets, p = 6.9e-33).

The student mode, on CPU alone, is second on the independent sets (Q 0.736,
0.935 and 0.765), above every tool outside supalign (against MUSCLE 4.0:
p = 4.1e-05, 0.038 and 3.7e-08). It takes 3,082 s for the 1,681 sets of
PREFAB 4.

On all sets, the default no-model mode has a higher mean Q than MAFFT,
Clustal Omega, FAMSA and Kalign on the three benchmarks. MSAProbs and
ProbCons were run here on SABRE and OXBench. Against MSAProbs the mean Q of
the no-model mode is close on SABRE (0.604 against 0.603; the paired
difference is not significant, p = 0.49) and higher on OXBench (0.904
against 0.901, p = 0.022). Against ProbCons it is higher on both
(0.597 and 0.897; p = 0.019 and 7.7e-12). It takes 4.6 s on SABRE and 7.3 s
on OXBench; MSAProbs takes 22.4 s and 29.7 s, ProbCons 73.6 s and 132.4 s
([notebook](results/external.ipynb), "Summed wall time of the tools run
here"). On the independent sets of SABRE the no-model mode (0.656) does not
differ significantly from MSAProbs (0.657, p = 0.23) or from ProbCons (0.662,
p = 0.85). On PREFAB 4 the no-model mode is below
the shipped scores of the classical consistency tools: 0.708 against 0.717
for ProbCons (p = 1.5e-06) and 0.733 for MUSCLE 4.0 (p = 2.7e-36). `--fast`
is the fastest tool on each benchmark (4 s, 3 s and 94 s; Kalign takes 6 s,
5 s and 122 s).

Every tool that was timed here is beaten, on every benchmark it was run on,
by a supalign mode that is faster and has a higher mean Q. For MSAProbs and
ProbCons that mode is the default no-model mode.

The scores follow the `qscore` program of the collection. ProbCons 1.12 run
here reproduces the shipped ProbCons 1.12 scores on all 395 OXBench sets and
on 336 of 423 SABRE sets, and wherever Q agrees TC agrees
([notebook](results/external.ipynb), scorer check).

## Limits

- The teacher mode needs a GPU for large inputs. On CPU the teacher costs
  about 2 ms per residue at 8 threads.
- The no-model settings for large families were chosen on 49 dev families
  with a response that was not smooth; on the test split the current default
  is 0.011 SP below the first one on QuanTest2 (0.787 against 0.798) and 2.3
  times faster (65 s against 151 s; earlier values in
  `results/lab_notebook.md`).
- The second pair model was chosen on the dev split. On the test split it
  raised the SP of the no-model mode from 0.870 to 0.881 on BAliBASE, from
  0.852 to 0.861 on HOMSTRAD and from 0.784 to 0.787 on QuanTest2; the TC on
  BAliBASE rose from 0.598 to 0.601 (earlier values in
  `results/lab_notebook.md`).
- supalign has no rank in the arena: it was not run in the arena harness. The
  design cards compare its design with five reference tools on a draft
  ontology that no domain expert has reviewed.
- The teacher was trained on CATH domain pairs. Superfamilies with a
  detectable homolog of a cohort sequence were removed (MMseqs2, E-value at
  most 0.01); homologs that sequence search does not detect can remain.
- Reference alignments of all six benchmarks are structure-based, as are the
  training labels. Agreement with a different kind of reference was not
  tested.
- ARIES, PlaitMSA, Column Accord, PosteriorWeaveGPU, pmsa and MUSCLE were not
  re-run here; their rows come from the frozen table of the other campaign.
  PlaitMSA was built here only for one paired timing on BAliBASE.
  MAFFT was run in both and agrees within 7% in time, with identical scores.
- The timed runs shared the host with other work, which may have increased
  wall times.

## Next decision for Chef

- Whether to attach the model files to a GitHub release. The repository
  `NeLLi-team/supalign` is private and holds the code at version 0.1.0; the
  model files (133 MB and 2.6 GB) are not in it.
- Which license applies.
- Whether to submit to the arena. The no-model mode fits the arena rules for
  the MSA task; the teacher mode (pretrained language model, GPU) does not.

## AI-proposed future work

These are proposals, not approved work. The numbers in this section come
from `tasks/METHODS.md` (profiling, timed rounds and model validation).

- **Cheaper teacher for large families.** In one profiled family of 1,000
  sequences, the GPU embedding took about half of the wall time. Embedding only the core with the
  teacher and the added sequences with the student would test whether the
  time can fall without a loss of accuracy.
- **Close the remaining gap of the no-model mode on PREFAB 4.** A second
  substitution matrix closed the gap to MSAProbs and ProbCons on SABRE and
  OXBench. On PREFAB 4 the no-model mode is still 0.01 to 0.03 below the
  shipped scores of ProbCons, Probalign, MAFFT L-INS-i, MUMMALS and MUSCLE
  4.0. The source audit of the arena tools names techniques that were not
  tested here: a partition-function pair model, a local-alignment model, and
  a second scoring pass against profiles for divergent pairs.
- **Skip the row test when no value underflowed.** In the two no-model timed
  runs, the commit with the test of every row took 6% and 11% more wall time
  than the commit before it. Pairs without any underflow need no test.
- **A stronger student.** On held-out CATH pairs, the structurally aligned
  partner of a residue is the top-scoring partner for 59% of the residues
  with the student and for 70% with the teacher. A larger student or more
  distillation data would test how much of the gap is capacity.
