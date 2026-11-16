# supabiocode

`supalign` is a protein multiple sequence aligner. It scores residue pairs with
a learned encoder trained on structural alignments and feeds those scores into
a posterior-consistency pipeline. One Rust binary runs the encoder, computes
pair posteriors and builds the alignment, all on CPU. For large inputs the
teacher encoder can run on a GPU server instead. Without a model, the same
pipeline uses the BLOSUM62 and Gonnet substitution matrices.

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

Held-out test split (70% of the families; no setting was chosen on them):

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

- **Teacher mode** (ESM-2 650M with a trained head): higher mean SP and TC
  than every other aligner with a complete result on each dataset. On the whole cohort it takes 108 s, 18 s
  and 687 s; ARIES, the nearest tool on HOMSTRAD and QuanTest2, takes 2,359 s,
  3,280 s and 8,840 s. On the test split it exceeds ARIES in all six paired
  comparisons (Wilcoxon signed-rank test, largest p-value 4.3e-10).
- **Student mode** (ESM-2 35M, CPU only): higher mean SP than every tool
  without a language model on all three datasets. On the test split its SP is
  significantly lower than that of ARIES on HOMSTRAD; the differences on
  BAliBASE and QuanTest2 are not significant. Slow on large families
  (QuanTest2 3,847 s). On CPU the teacher gives the
  same scores as the GPU path to three decimals and takes 6,357 s on BAliBASE
  and 1,227 s on HOMSTRAD.
- **No-model modes**: the default is close to the consistency-based tools
  at a fraction of their time. On BAliBASE its SP does not differ
  significantly from MSAProbs or PlaitMSA and is below Column Accord and
  PosteriorWeaveGPU; on QuanTest2 it has the highest mean SP of the tools
  without a language model and is faster than FAMSA. `--fast` is the fastest
  tool on each dataset.
- **Every other tool is beaten on all families**: for every other tool and
  every dataset with a complete result, one supalign mode is faster and has a
  higher mean SP and a higher mean TC, and only supalign modes are on the
  accuracy-time frontier. On the test split alone two near-ties remain:
  PlaitMSA on BAliBASE (teacher mode: SP 0.915 against 0.875, 64 s against
  58 s) and FAMSA on QuanTest2 (default no-model mode: 61 s against 70 s, SP
  0.784 against 0.787).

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
Details: [executed notebook](results/2026-11-15_external-sets/external.ipynb).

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

About half of the sets share a reference sequence with a cohort family, and
the training data of the teacher were not filtered against these benchmarks.
Independent sets (no shared sequence, no detectable homolog among the CATH
superfamilies that training could use; 89, 197 and 653 sets):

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
independent sets; the student mode is second. The default no-model mode has a
higher mean Q than MAFFT, Clustal Omega and Kalign on all three benchmarks. It
is about 0.02 below ProbCons on SABRE and PREFAB 4 (shipped score) and 0.03
below MSAProbs on SABRE; both take 5 to 22 times longer where they were
timed. Every tool timed here is beaten, on every benchmark it was run on, by
a supalign mode that is faster and has a higher mean Q. MSAProbs and ProbCons
were run on SABRE and OXBench only.

## Build

Requirements: Rust 1.82 or later and an x86-64 CPU with AVX2 and FMA.

```bash
cd supalign
cargo build --release      # binary: supalign/target/release/supalign
cargo test --release       # 31 tests
```

## Models

The model files are not in the repository (133 MB and 2.6 GB). Build them
from the training outputs:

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

A file `<model>.params` beside a model holds its pair-model settings and is
read automatically.

## Align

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
`supalign --version` prints the version (0.1.0).

The output is aligned FASTA with the input headers, in input order. Every
setting can be changed with `--set name=value` (`supalign/src/params.rs`
lists them); `--set verbose=1` prints stage timings.

## How it works

[doc/design.md](doc/design.md) describes the five stages and what was tried
and dropped. [doc/survey.md](doc/survey.md) records the survey of the arena
leaderboard, the AI-written aligners, ARIES and the literature that the design
rests on.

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
| `supalign/` | The aligner (Rust) |
| `ml/` | Teacher head training, student distillation, weight export, GPU embedding server |
| `train/` | CATH structural-pair and Swiss-Prot corpus pipelines |
| `bench/` | Scorer, cohort runner, pair-model calibration |
| `results/` | Evaluation drivers, executed notebooks and lab notebook |
| `doc/` | Design and survey |
