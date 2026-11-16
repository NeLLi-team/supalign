# supabiocode

**Question.** Can a new protein multiple sequence aligner be more accurate and
faster than the aligners on the biocode-arena leaderboard and than ARIES, the
language-model aligner that leads the current comparison?

**Outcome (2026-11-16 UTC).** In teacher mode, `supalign` has a higher mean
sum-of-pairs (SP) and total-column (TC) score than every other aligner with a
complete result on each of the three cohort datasets (eleven aligners; eight
on QuanTest2), and it is 13 to 179 times faster than ARIES. Three external
benchmarks, on which no setting was chosen, confirm the accuracy. On all
families, one supalign mode is both faster and more accurate than each other
aligner on each dataset, and only supalign modes are on the accuracy-time
frontier; on the held-out test split alone two near-ties remain. Without
a model the accuracy is that of the classical consistency-based tools on the
cohort and about 0.02 below ProbCons on two external benchmarks, at a
fraction of their time.

## Status

| Work item | State | Evidence |
| --- | --- | --- |
| Survey of the leaderboard, 25 arena aligners, ARIES and the literature | done | [Survey](survey.md) |
| Aligner `supalign` (Rust), 31 unit tests | done | `supalign/`, [design](design.md) |
| Teacher and student models; detectable benchmark homologs excluded from training | done | `tasks/METHODS.md` |
| Timed evaluation on 940 families, dev and test split | done | [notebook](results/evaluation.ipynb) |
| External check on SABRE, OXBench and PREFAB 4 | done | [notebook](results/external.ipynb) |
| Three reviews by the other model family | done, findings fixed or listed | `tasks/METHODS.md` |
| Second round: no-model mode retuned on the dev split; MSAProbs and ProbCons added as baselines | done | `tasks/METHODS.md` |
| Remote repository, release, arena submission | Chef's decision | not started |

## Method in brief

supalign scores residue pairs with a learned encoder and feeds the scores
into a posterior-consistency pipeline ([design](design.md)). It has three
kinds of mode. In teacher mode the encoder is the frozen ESM-2 650M language
model with a small head trained on 15,162 structurally aligned CATH domain
pairs. In student mode it is ESM-2 35M, distilled from the teacher. The
no-model modes (the default and `--fast`) use BLOSUM62 in the same pipeline.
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
| supalign, no model | 0.875 | 0.610 | 51 | 0.850 | 0.788 | 3 | 0.789 | 0.693 | 87 |
| supalign --fast, no model | 0.866 | 0.561 | 16 | 0.850 | 0.788 | 3 | 0.766 | 0.667 | 33 |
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
| supalign, no model | 0.870 | 0.598 | 27 | 0.852 | 0.794 | 2 | 0.784 | 0.690 | 61 |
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
signed-rank test, largest p-value 4.3e-10). On the whole cohort, teacher mode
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

The default no-model mode is close to the consistency-based tools at a
fraction of their time. On BAliBASE its SP (0.875) does not differ
significantly from that of MSAProbs (0.878) or PlaitMSA (0.876) and is below
Column Accord (0.878) and PosteriorWeaveGPU (0.881); it takes 51 s, the four
others 114 s to 862 s. On HOMSTRAD (0.850) it is above MSAProbs, MAFFT and
FAMSA and below Column Accord (0.859). On QuanTest2 (0.789) it has the
highest mean SP of the tools without a language model, though not
significantly above FAMSA (0.787, p = 0.78), and it is faster than FAMSA
(87 s against 102 s; 86.5 s against 92.5 s when the two are timed back to
back). `--fast` is the fastest tool on each dataset (16 s, 3 s and 33 s;
Kalign takes 26 s, 4 s and 74 s).

On all families of each dataset only supalign modes are on the accuracy-time
frontier, for SP and for TC. For every other tool and every dataset with a
complete result, one supalign mode is faster and has a higher mean SP and a
higher mean TC ([notebook](results/evaluation.ipynb), "Which supalign mode
beats each tool"). On the held-out test split alone this fails for two pairs
of tool and dataset. Against PlaitMSA on BAliBASE the teacher mode is more
accurate (SP 0.915 against 0.875) but takes 64 s against 58 s. Against FAMSA
on QuanTest2 the default no-model mode is faster (61 s against 70 s) with an
SP of 0.784 against 0.787 and a TC of 0.690 against 0.687; neither difference
is significant (p = 0.74 and 0.25).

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
mode of supalign also use one GPU. On HOMSTRAD the two no-model modes of
supalign coincide.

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
| supalign, no model | 0.576 | 0.380 | 0.896 | 0.811 | 0.698 | 0.698 |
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
| supalign, no model | 0.645 | 0.469 | 0.911 | 0.842 | 0.683 | 0.683 |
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
  Wilcoxon signed-rank test on 89 sets, p = 1.8e-07);
- OXBench: 0.964 against 0.916 for MUSCLE 4.0 (197 sets, p = 1.6e-11);
- PREFAB 4: 0.802 against 0.721 for MUSCLE 4.0 (653 sets, p = 6.9e-33).

The student mode, on CPU alone, is second on the independent sets (Q 0.736,
0.935 and 0.765), above every tool outside supalign (against MUSCLE 4.0:
p = 4.1e-05, 0.038 and 3.7e-08). It takes 3,082 s for the 1,681 sets of
PREFAB 4.

On all sets, the default no-model mode has a higher mean Q than MAFFT,
Clustal Omega and Kalign on the three benchmarks and than FAMSA on SABRE and
PREFAB 4. It is below MSAProbs (0.576 against 0.603 on SABRE) and ProbCons
(0.576 against 0.597 on SABRE; 0.698 against the shipped ProbCons score of
0.717 on PREFAB 4). On SABRE and OXBench, where both were timed, MSAProbs and
ProbCons take 5 to 22 times longer. `--fast` is the fastest tool on
each benchmark (4 s, 3 s and 97 s; Kalign takes 6 s, 5 s and 122 s).

Every tool that was timed here is beaten, on every benchmark it was run on,
by a supalign mode that is faster and has a higher mean Q. Against MSAProbs on SABRE that
mode is the teacher mode, at equal time (22.3 s against 22.4 s; 14.7 s
against 15.3 s when timed back to back) and a Q of 0.818 against 0.603.

The scores follow the `qscore` program of the collection. ProbCons 1.12 run
here reproduces the shipped ProbCons 1.12 scores on all 395 OXBench sets and
on 336 of 423 SABRE sets, and wherever Q agrees TC agrees.

## Limits

- The teacher mode needs a GPU for large inputs. On CPU the teacher costs
  about 2 ms per residue at 8 threads.
- The no-model settings for large families were chosen on 49 dev families
  with a response that was not smooth; on the test split the new default is
  0.013 SP below the previous one on QuanTest2 and 2.5 times faster.
- The teacher was trained on CATH domain pairs. Superfamilies with a
  detectable homolog of a cohort sequence were removed (MMseqs2, E-value at
  most 0.01); homologs that sequence search does not detect can remain.
- Reference alignments of all six benchmarks are structure-based, as are the
  training labels. Agreement with a different kind of reference was not
  tested.
- ARIES, PlaitMSA, Column Accord, PosteriorWeaveGPU, pmsa and MUSCLE were not
  re-run here; their rows come from the frozen table of the other campaign.
  MAFFT was run in both and agrees within 7% in time, with identical scores.
- The timed runs shared the host with other work, which may have increased
  wall times.

## Next decision for Chef

- Where the code should live. The repository is local, without a remote.
  Creating a GitHub repository and pushing need approval.
- Whether to submit to the arena. The no-model mode fits the arena rules for
  the MSA task; the teacher mode (pretrained language model, GPU) does not.

## AI-proposed future work

These are proposals, not approved work.

- **Cheaper teacher for large families.** In one profiled family of 1,000
  sequences, the GPU embedding took about half of the wall time. Embedding only the core with the
  teacher and the added sequences with the student would test whether the
  time can fall without a loss of accuracy.
- **Close the gap of the no-model mode to ProbCons-type tools.** The no-model
  mode is about 0.02 below ProbCons on SABRE and PREFAB 4 and 0.03 below
  MSAProbs on SABRE. The
  strongest arena tools combine posteriors from several substitution matrices
  or from a partition function; that is the first thing to test.
- **Skip the row test when no value underflowed.** In the two no-model timed
  runs, the commit with the test of every row took 6% and 11% more wall time
  than the commit before it. Pairs without any underflow need no test.
- **A stronger student.** On held-out CATH pairs, the structurally aligned
  partner of a residue is the top-scoring partner for 59% of the residues
  with the student and for 70% with the teacher. A larger student or more
  distillation data would test how much of the gap is capacity.
