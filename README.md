# supalign

supalign aligns protein sequences with pair-model posterior probabilities,
weighted consistency and progressive alignment. It scores residue pairs with a
learned encoder trained on structural alignments or, without a model, with the
BLOSUM62 and Gonnet substitution matrices. One Rust binary runs the encoder,
computes the pair posteriors and builds the alignment on CPUs. For large
inputs the teacher encoder can run on a GPU server instead.

| Fact | Value |
| --- | --- |
| Category | msa |
| Version | 0.1.1 |
| Built by | Claude Fable 5.2 in Claude Code, with Claude Sonnet 5.5 reader agents and reviews by GPT-6 Astra (Codex CLI) |
| Source | Rust; 6,965 lines in `supalign/src` |

supalign has no rank in the biocode-arena msa Software Ranking, because it
was not submitted there. Its evaluation on the 940-family cohort of the ARIES
comparison and on three external benchmarks is under [Results](#results).

## How it works

![supalign, msa, run with a learned encoder, 12 stages: Encode protein residues; Set pair-HMM gap weights; Select a representative core; Score residue pairs; Infer pair match probabilities; Build the guide tree; Weight sequences by the tree; Propagate pair support; Match profile columns; Merge child alignments; Place remaining sequences; Assemble the final alignment](docs/model/flow.svg)

*Figure 1. How supalign works with a learned encoder (`SUPALIGN_MODEL` names
the teacher or the student). Steps of that run, summarised by a large
language model (LLM) from the source of version 0.1.1 with the figure generator of the biocode-arena tool
pages; each step is anchored to code lines. Tags name the ontology slot. The
orange diamond marks the step whose method no tool of the reference library
uses (Figure 2).*

- Embed each residue with a learned encoder (teacher: ESM-2 650M with a
  trained head; student: distilled ESM-2 35M), or score residue pairs with
  the BLOSUM62 and Gonnet 250 matrices when no model is given
- Compute sparse pair posteriors with a five-state pair model that scores
  unaligned flanks separately, with weights that depend on their length, and
  with exact fallbacks in double precision and log space
- Build an average-linkage (UPGMA) guide tree and tree-based sequence
  weights from the pair posteriors
- Apply two rounds of coverage-weighted consistency
- Merge profiles along the tree by maximum expected accuracy, without gap
  costs
- For large inputs, align a core subset and add every other sequence to its
  columns

[doc/design.md](doc/design.md) describes the stages and what was tried and
dropped. [doc/survey.md](doc/survey.md) records the survey that the design
rests on: the arena leaderboard, a source audit of the 20 AI-written
aligners of the biocode-arena organization, ARIES and the literature.

## Design compared with established tools

![supalign is not ranked in msa (no scored comparison). It uses 8 ontology methods; 1 is outside the reference library (1 published in field).](docs/model/ontology.svg)

*Figure 2. supalign with a learned encoder beside the established msa tools
of the biocode-arena reference library. Top: arena rank and scores (0–100) of
the established tools in the feed of 2026-11-11; a dark tick on each bar
marks the arena's baseline of leading established tools ("SOTA baseline").
supalign was not run in the arena and has no scores there. Below: the ontology methods each tool uses, mapped by an LLM onto a
draft ontology, and S, their method-level similarity to supalign. Shared
methods show design resemblance, not copying, quality or novelty; a method
outside the reference library can still be published or textbook.*

The evidence for each mapped component is in
[docs/model/design_card.md](docs/model/design_card.md).

At method level supalign is closest to MUSCLE 5 (S 0.81 with a model, 0.83
without). With a model, one of its eight mapped components lies outside the
reference library: residue scores from a learned encoder, which the prior-art
file of the arena records as published in the field (vcMSA, ARIES, DLPAlign).
Without a model, each of its seven mapped methods occurs in at least one
reference tool.
In each card two design choices have no ontology term and are not counted:
the guide-tree distance from the concentration of the pair posteriors and
the alignment of large inputs as a core plus added sequences. The cards
describe design resemblance on a draft ontology that no domain expert has
reviewed. They do not measure quality or novelty.

### The default run without a model

![supalign, msa, default run without a model, 12 stages: Prepare protein sequences; Choose a representative core; Infer pair-match posteriors; Measure pairwise distances; Build an average-linkage tree; Weight sequences by branches; Propagate match support; Choose profiles to merge; Align profile columns; Place remaining sequences; Allocate insertion columns; Restore rows and write FASTA](docs/flow.svg)

*Figure 3. How supalign works without a model, the default command. Made in
the same way as Figure 1.*

![supalign is not ranked in msa (no scored comparison). It uses 7 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 4. The comparison of Figure 2 for the default run without a model.
Evidence: [docs/design_card.md](docs/design_card.md).*

## Code overlap with established packages

supalign was compared with the five established msa packages of the arena
(Clustal Omega 1.2.4, FAMSA 2.4.1, Kalign 3.6.0, MAFFT 7.526, MUSCLE 5.3) by
the two code-overlap measures of the biocode-arena project
([docs/code_overlap.json](docs/code_overlap.json); methods in
`tasks/code-overlap-methods.md`).

| Measure | supalign | Established msa packages, each against the other four | Chance level (95th percentile) |
| --- | --- | --- | --- |
| Exact token overlap: tokens in a run of 40 tokens that a package also holds | 0.0% (0 of 55,566 tokens) | not measured here | 0.74% |
| Semantic function overlap: tokens in functions with a similar function in a package (cosine at least 0.82) | 0.2% (1 of 203 functions, 77 of 50,304 tokens) | 3.4% to 17.4%, median 8.6% | 1.25% |

- The token measure compares files of the same language family only, and
  none of the five packages holds Rust code. Its 0.0% therefore follows from
  the language and says nothing about reuse. Against the Rust packages of
  other arena categories the overlap is 0.0% (metaMDBG, myloasm) and 0.2%
  (strobealign).
- The semantic measure compares functions across languages. Outermost
  functions with at least 40 tokens are embedded with Qwen3-Embedding-0.6B.
  One supalign function has a similar function in a package:
  `horizontal_sum` in `src/kernels.rs`, the sum over an AVX register, with
  `hsum256_ps_avx` of Kalign (cosine 0.847). The next pair is below the
  threshold (`upgma` with Kalign's `upgma`, 0.818). The share is 1.2% at a
  threshold of 0.80 and 2.9% at 0.75.
- For comparison, the pilot report of the arena gives 20.3% for PlaitMSA and
  a median of 20.3% (0.0% to 58.6%) for 27 AI-written msa tools.
- A semantic match means similar code, not copied code. The semantic measure
  is a pilot of the arena project and not yet part of its published pipeline.

## Results

Cohort: the 940 families of the ARIES comparison in nelli-bio-bench
(BAliBASE 218, HOMSTRAD 571, QuanTest2 151). SP is the sum-of-pairs score and
TC the strict total-column score on reference core columns, as means over
families; a failed family scores zero. Time is the summed wall time, one
process call per family at 8 threads. Paired tests, the frontier tables and
the run records are in the
[executed notebook](results/2026-11-15_cohort-evaluation/evaluation.ipynb).

<!-- results-all:start -->
| Tool | BAliBASE SP | TC | time (s) | HOMSTRAD SP | TC | time (s) | QuanTest2 SP | TC | time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.915 | 0.679 | 97 | 0.912 | 0.858 | 17 | 0.866 | 0.783 | 588 |
| supalign teacher (CPU) | 0.915 | 0.679 | 5913 | 0.912 | 0.858 | 1180 | n/a | n/a | n/a |
| supalign student (CPU) | 0.897 | 0.625 | 542 | 0.873 | 0.814 | 90 | 0.821 | 0.727 | 3644 |
| supalign, no model | 0.884 | 0.617 | 75 | 0.859 | 0.797 | 3 | 0.805 | 0.708 | 61 |
| supalign --fast, no model | 0.871 | 0.582 | 15 | 0.851 | 0.789 | 3 | 0.796 | 0.700 | 39 |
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

Held-out test split (70% of the families; no setting was chosen on them):

<!-- results-test:start -->
| Tool | BAliBASE SP | TC | time (s) | HOMSTRAD SP | TC | time (s) | QuanTest2 SP | TC | time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.915 | 0.682 | 57 | 0.917 | 0.868 | 12 | 0.857 | 0.772 | 409 |
| supalign teacher (CPU) | 0.915 | 0.682 | 3533 | 0.917 | 0.868 | 799 | n/a | n/a | n/a |
| supalign student (CPU) | 0.896 | 0.622 | 326 | 0.877 | 0.822 | 61 | 0.820 | 0.728 | 2537 |
| supalign, no model | 0.881 | 0.601 | 40 | 0.861 | 0.803 | 2 | 0.806 | 0.713 | 43 |
| supalign --fast, no model | 0.867 | 0.568 | 9 | 0.852 | 0.794 | 2 | 0.798 | 0.705 | 28 |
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

- **Teacher mode** (ESM-2 650M with a trained head): higher mean SP and TC
  than every other aligner with a complete result on each dataset. On the
  whole cohort it takes 97 s, 17 s and 588 s; ARIES, the nearest tool on
  HOMSTRAD and QuanTest2, takes 2,359 s,
  3,280 s and 8,840 s. On the test split it exceeds ARIES in all six paired
  comparisons (Wilcoxon signed-rank test, largest p-value 1.3e-10).
- **Student mode** (ESM-2 35M, CPU only): higher mean SP than every tool
  without a language model on all three datasets. On the test split its SP is
  significantly lower than that of ARIES on HOMSTRAD; the differences on
  BAliBASE and QuanTest2 are not significant. Slow on large families
  (QuanTest2 3,644 s). On CPU the teacher gives the
  same scores as the GPU path to three decimals and takes 5,913 s on BAliBASE
  and 1,180 s on HOMSTRAD.
- **No-model modes**: the default combines two pair models (BLOSUM62 and
  Gonnet) and has the highest mean SP of the tools without a language model
  on each dataset (on HOMSTRAD 0.859, as Column Accord; the paired difference
  is not significant, p = 0.72). On BAliBASE (SP 0.884, TC 0.617, 75 s) it is
  above MSAProbs (0.878, 0.611; 862 s), Column Accord (0.878, 0.598; 634 s)
  and PlaitMSA (0.876, 0.601; 114 s). The SP difference is significant
  against PlaitMSA (p = 0.037) and not against MSAProbs (p = 0.053) or Column
  Accord (p = 0.15), and PosteriorWeaveGPU has a higher TC (0.625 against
  0.617, not significant). On QuanTest2 (0.805, 0.708; 61 s) it is above
  FAMSA (0.787, 0.685; 102 s; p = 0.006 for SP) at 60% of its time. PlaitMSA
  has a lower mean SP there (0.785) but the higher score in 92 of 151
  families, and takes 3,839 s. `--fast` uses BLOSUM62 alone and is the
  fastest tool on each dataset; on QuanTest2 it is also above FAMSA (0.796
  in 39 s).
- **Every other tool is beaten on each whole dataset**: for every other tool
  and every dataset with a complete result, one supalign mode has a lower
  summed time and a higher mean SP and TC, and only supalign modes are on the
  accuracy-time frontier. This compares means and summed times, not single
  families. It holds for all families and for the held-out test split.
- **No single mode is both the most accurate and the fastest.** The teacher
  encoder processes about 90,000 residues per second on the GPU used here.
  Its forward pass alone needs 287 s for the 25.8 million residues of
  QuanTest2 and 28 s for BAliBASE, before any alignment; FAMSA takes 102 s
  and 65 s for the whole run, Kalign 74 s and 26 s. The fast classical tools
  therefore stay faster than the teacher mode, and the no-model modes are
  the ones that beat them in speed.

**Correction in 0.1.1.** In 0.1.0 the two no-model modes chose the core of a
large family as evenly spaced sequences in input order. QuanTest2 lists its
reference sequences first, so these modes scored higher there than with the
same inputs in a shuffled order: the default SP 0.792 and TC 0.695 against
0.776 and 0.677, `--fast` 0.766 and 0.667 against 0.761 and 0.663 (all 151
families). The earlier statement that the no-model mode matched FAMSA on
QuanTest2 rested on that. The `--fast` score on PREFAB 4, which also lists
reference sequences first, was exposed to the same choice; that effect was
not measured. Version 0.1.1 no longer uses input positions to choose the
core. With one fixed shuffled order its QuanTest2 scores differ from those
in the original order by at most 0.001 (default: SP 0.8048 and TC 0.7084
against 0.8045 and 0.7080; `--fast`: 0.7958 and 0.7001 against 0.7962 and
0.7005). The teacher and student modes and inputs aligned as a whole did
not use that choice. Shuffled-order checks: both no-model modes on the 151
QuanTest2 families and on the dev families of BAliBASE (78) and HOMSTRAD
(167), and the teacher mode on the 49 QuanTest2 dev families; the student
mode and the external benchmarks were not run with shuffled input
(`tasks/METHODS.md`, "Input-order artifact").

Numbers in this section that the tables do not show come from the paired
tests of the notebooks; the back-to-back timings, the comparison of the two
MAFFT runs and the model loading time are recorded in `tasks/METHODS.md`
("Timed evaluation" and "Third round of timed runs").

All supalign rows come from the 0.1.1 binary. The student and the teacher
on CPU were timed side by side on two sets of eight cores, the other modes on
a machine without other jobs of this project.

Rows from "ARIES" down come from the nelli-bio-bench campaign on the same
host; the other rows were timed here. MAFFT was run in both: scores agree and
times differ by 7%. "GPU embeddings" means the teacher runs on one GPU in a
server that is started once (model loading, about 10 s, is not paid per
family); ARIES and PosteriorWeaveGPU also use one GPU.

![Mean SP against summed wall time per dataset](results/2026-11-15_cohort-evaluation/accuracy_vs_time.png)

### External benchmarks

No setting was chosen on SABRE (423 sets, from SABmark 1.65), OXBench (395)
or PREFAB 4 (1,681). Q is the fraction of reference residue pairs that an
alignment reproduces, TC the fraction of reference columns. "Shipped scores"
are per-set scores of older aligners that come with the benchmark collection.
The student row on SABRE and PREFAB 4 comes from the build of commit
`8eb9a0f`; no set there has more than 64 sequences, and for such inputs that
build and 0.1.1 give the same alignments in model modes (checked on 766
cohort families). OXBench was run again with 0.1.1.
Details: [executed notebook](results/2026-11-15_external-sets/external.ipynb).

<!-- external-all:start -->
| Tool | SABRE Q | TC | OXBench Q | TC | PREFAB 4 Q | TC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.818 | 0.689 | 0.958 | 0.911 | 0.812 | 0.812 |
| supalign student (CPU) | 0.737 | 0.556 | 0.929 | 0.860 | 0.773 | 0.773 |
| supalign, no model | 0.604 | 0.402 | 0.904 | 0.823 | 0.708 | 0.708 |
| supalign --fast, no model | 0.577 | 0.380 | 0.896 | 0.810 | 0.676 | 0.676 |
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

About half of the sets share a reference sequence with a cohort family, and
the training data of the teacher were not filtered against these benchmarks.
Independent sets (no shared sequence, no detectable homolog among the CATH
superfamilies that training could use; 89, 197 and 653 sets):

<!-- external-independent:start -->
| Tool | SABRE Q | TC | OXBench Q | TC | PREFAB 4 Q | TC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| supalign teacher (GPU embeddings) | 0.803 | 0.661 | 0.964 | 0.922 | 0.802 | 0.802 |
| supalign student (CPU) | 0.736 | 0.563 | 0.935 | 0.874 | 0.765 | 0.765 |
| supalign, no model | 0.656 | 0.478 | 0.916 | 0.849 | 0.694 | 0.694 |
| supalign --fast, no model | 0.645 | 0.469 | 0.911 | 0.842 | 0.664 | 0.664 |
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
independent sets; the student mode is second. The default no-model mode has a
higher mean Q than MAFFT, Clustal Omega, FAMSA and Kalign on all three
benchmarks. On SABRE and OXBench, where MSAProbs and ProbCons were run here,
its mean Q is close to that of MSAProbs on SABRE (0.604 against 0.603; the
paired difference is not significant, p = 0.49) and above it on OXBench
(0.904 against 0.901, p = 0.022), and above ProbCons on both (0.597 and
0.897; p = 0.019 and 7.7e-12), 4 to 18 times faster. On the independent sets
of SABRE the no-model mode (0.656) does not differ significantly from
MSAProbs (0.657, p = 0.23) or from ProbCons (0.662, p = 0.85). On PREFAB 4 the no-model mode is below the shipped scores
of the classical consistency tools (0.708 against 0.717 for ProbCons and
0.733 for MUSCLE 4.0). Every tool timed here is beaten, on every benchmark it
was run on, by a supalign mode that is faster and has a higher mean Q.

## Build and run

Requirements: Rust 1.82 or later and an x86-64 CPU with AVX2 and FMA.

```bash
bash supalign/build.sh                  # cargo build --release --locked
(cd supalign && cargo test --release)   # 37 unit tests and one command-line test
```

The binary is `supalign/target/release/supalign`. `supalign/run.sh` follows
the biocode-arena contract for msa tools: the input file, the output file and
the number of threads.

```bash
bash supalign/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
SUPALIGN_MODEL="$PWD/data/models/student-esm35.sesp" \
    bash supalign/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
```

`in.fasta` holds the unaligned protein sequences of one family. `out.afa` is
the alignment as FASTA text: each input sequence under its header, in input
order, with `-` for gaps and all rows of the same length. Without
`SUPALIGN_MODEL` the run uses the substitution matrices.

## Models

The model files are not in the repository. Alpha testers download them from
a password-protected site, `https://supalign.newlineages.com` (user `alpha`;
the owner of the project gives out the password). The page lists the files
with their SHA-256 checksums.

```bash
bash bin/fetch_models.sh student models   # student and its settings file, 127 MiB: CPU mode
bash bin/fetch_models.sh head models      # teacher head, 2.6 MiB: teacher with the GPU server
bash bin/fetch_models.sh teacher models   # packed teacher, 2.4 GiB: teacher on CPU
```

The script asks for the password, resumes a broken download and checks the
checksums. Then:

```bash
supalign in.fasta out.afa --threads 8 --model models/student-esm35.sesp
```

A file `<model>.params` beside a model holds its pair-model settings and is
read automatically. For the teacher with the GPU server, unpack the head
(`tar -xzf models/teacher-head-v2.tar.gz -C models`), pass
`--head models/head-v2-drop` to `ml/embed_server.py`, and point
`SUPALIGN_ESM2_650M` at a local copy of the public ESM-2 650M model
(`facebook/esm2_t33_650M_UR50D`).

### Build the model files from the training outputs

The training outputs under `data/train/` are not in the repository either
(`tasks/METHODS.md` records how they were produced). With them in place:

```bash
# student: ESM-2 35M, distilled (data/train/models/student-esm35-kd)
pixi run -e ml python -c "import sys; sys.path.insert(0, 'ml'); from pathlib import Path; \
from student import load_student; \
load_student(Path('data/train/models/student-esm35-kd')).export_weights(Path('data/models/student-esm35.sesm'))"
# teacher: ESM-2 650M plus the trained head
pixi run -e ml python ml/export_teacher.py --head data/train/models/head-v2-drop \
    --out data/models/teacher-esm650.sesm
# packed files are memory-mapped and load in milliseconds
supalign pack data/models/student-esm35.sesm data/models/student-esm35.sesp
supalign pack data/models/teacher-esm650.sesm data/models/teacher-esm650.sesp
```

## Command line

```bash
# substitution-matrix scores only: no model, fastest
supalign in.fasta out.afa --threads 8
supalign in.fasta out.afa --threads 8 --fast          # one matrix, smaller core for large families

# distilled student on CPU
supalign in.fasta out.afa --threads 8 --model data/models/student-esm35.sesp

# teacher on CPU: most accurate, about 2 ms per residue at 8 threads
supalign in.fasta out.afa --threads 8 --model data/models/teacher-esm650.sesp

# teacher on a GPU, for large inputs: start the server once, then align
pixi run -e ml python ml/embed_server.py --head data/train/models/head-v2-drop --socket /tmp/supalign.sock &
supalign in.fasta out.afa --threads 8 --embed-server /tmp/supalign.sock
```

`supalign embed in.fasta in.semb --model <model>` writes the residue vectors
of a model to a file, and `--emb in.semb` aligns with such a file.
`supalign --version` prints the version (0.1.1).

The output is aligned FASTA with the input headers, in input order. Every
setting can be changed with `--set name=value` (`supalign/src/params.rs`
lists them); `--set verbose=1` prints stage timings.

## Reproduce the evaluation

```bash
pixi install -e default -e ml
pixi run python bench/evalmsa.py prepare        # copies the 940-family cohort
TIMING_DIR=/dev/shm/supalign-timing results/2026-11-15_cohort-evaluation/runall
```

`tasks/METHODS.md` lists every command, version and data source, including
the training of the two models. The cohort and its reference alignments come
from the ARIES comparison in `nelli-bio-bench`.

The external check on SABRE, OXBench and PREFAB 4 downloads its data itself:

```bash
TIMING_DIR=/dev/shm/supalign-timing results/2026-11-15_external-sets/runall
```

## Repository

| Path | Contents |
| --- | --- |
| `supalign/` | The aligner (Rust), `build.sh` and `run.sh` |
| `docs/` | Workflow figures, design cards and code overlap (arena style); handoffs |
| `hosting/` | Download site for the model files: origin configuration, service units, helper scripts |
| `ml/` | Teacher head training, student distillation, weight export, GPU embedding server |
| `train/` | CATH structural-pair and Swiss-Prot corpus pipelines |
| `bench/` | Scorer, cohort runner, pair-model calibration, back-to-back timing |
| `bin/` | `fetch_models.sh`: download and verify the model files |
| `results/` | Evaluation drivers, executed notebooks and lab notebook |
| `doc/` | Design, survey and wiki landing page (`pixi run -e docs wiki`) |
| `tasks/` | Methods record, source audit of the arena aligners, code-overlap methods |

## Provenance

- Figures 1 to 4 and the design cards were made on 2026-11-16 from the
  tracked files of `supalign/` at commit `82f46ac` (version 0.1.1), with the
  generators of nelli-bio-bench (`analysis/algsim` and `analysis/toolrepo`,
  commit `805d294`). GPT-6 Astra ran the extraction, the mapping and the
  workflow summary through the Codex CLI (prompts `extraction_v2`,
  `mapping_v2`, `flow_v1`). The ontology is the draft `ontology_v1` (sha256
  `0f6b59f18406`) and the reference library is `msa_sota_v1`. The subtitle of
  the two workflow figures was changed by hand from the generator's fixed
  text to the run mode. Commands: `tasks/METHODS.md`, "Arena-style pages".
- The timed cohort results of every supalign mode come from the 0.1.1 binary
  of commit `82f46ac`, as do the external results of the two no-model modes
  and of the teacher mode. The run records in the two notebooks name the
  binary of every row.
- Read-only reviews by the other model family (Astra) are recorded in
  `tasks/METHODS.md`.

## License

No license has been chosen yet. The repository is private.
