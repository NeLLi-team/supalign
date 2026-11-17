# supalign

supalign is a multiple sequence aligner for proteins, written in Rust. It
scores residue pairs with a learned encoder or, without a model file, with
the BLOSUM62 and Gonnet 250 substitution matrices. It builds the alignment
by weighted consistency and progressive merging.

| Fact | Value |
| --- | --- |
| Category | msa (protein multiple sequence alignment) |
| Version | 0.1.1, private alpha |
| Source | Rust; 6,965 lines in `supalign/src` |
| Built by | Claude Fable 5.2 in Claude Code, with Claude Sonnet 5.5 reader agents and reviews by GPT-6 Astra (Codex CLI) |
| Arena rank | none; not submitted to the biocode-arena msa ranking |

## Results

![Mean SP against summed wall time for 16 aligner runs on BAliBASE, HOMSTRAD and QuanTest2](results/2026-11-15_cohort-evaluation/accuracy_vs_time.png)

*Accuracy against run time on a cohort of 940 protein families. Orange
circles are the supalign modes, grey squares the other tools.*

The cohort is that of the ARIES comparison in nelli-bio-bench: BAliBASE (218
families), HOMSTRAD (571) and QuanTest2 (151). SP is the sum-of-pairs score
and TC the total-column score on the reference core columns, as means over
the families of a dataset; a failed family scores zero. Time is the summed
wall time, one run per family at 8 threads.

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

"GPU embeddings": the teacher encoder runs in a GPU server that is started
once. Rows from ARIES down were timed in the nelli-bio-bench campaign on the
same host, the other rows here. n/a: no complete result.

- **Teacher mode** (ESM-2 650M with a trained head): the highest mean SP and
  TC on each dataset. ARIES, the most accurate other tool on HOMSTRAD and
  QuanTest2, takes 15 to 190 times as long as the teacher mode with GPU
  embeddings, depending on the dataset.
- **Student mode** (ESM-2 35M, no GPU): a higher mean SP than every tool
  without a language model on each dataset. It is slow on large families
  (QuanTest2 3,644 s).
- **Without a model:** the default has the highest mean SP of the tools
  without a language model on each dataset (on HOMSTRAD 0.859, the same as
  Column Accord). `--fast` is the fastest tool on each dataset.
- **Every other tool:** on each dataset that the tool completed, one
  supalign mode has a lower summed time and a higher mean SP and TC. This
  also holds on the held-out 70% of the families, on which no setting was
  chosen.
- **External benchmarks** (SABRE, OXBench, PREFAB 4; no setting was chosen
  on them): the teacher mode reproduces the largest share of reference
  residue pairs (0.818, 0.958 and 0.812; tools other than supalign reach
  at most 0.621, 0.902 and 0.733). The training data of the teacher were not
  filtered against these benchmarks. The teacher mode also leads on the 939
  sets that share no reference sequence with the cohort and have no
  detectable homolog among the CATH superfamilies that training could use.
- **Limits:** no mode is both the most accurate and the fastest; the
  teacher mode is slower than FAMSA and Kalign on each dataset. On PREFAB 4
  the default without a model (0.708) is below the scores that ship with
  the benchmark for five older aligners (0.717 to 0.733). On QuanTest2,
  PlaitMSA has the lower mean SP (0.785 against 0.805) but the higher score
  in 92 of 151 families.

The no-model scores of version 0.1.0 on QuanTest2 depended on the input
order and are superseded ([tasks/METHODS.md](tasks/METHODS.md),
"Input-order artifact in 0.1.0 and its removal").

Held-out split, external tables, paired tests and run records:
[doc/index.md](doc/index.md) and the executed notebooks for the
[cohort](results/2026-11-15_cohort-evaluation/evaluation.ipynb) and the
[external benchmarks](results/2026-11-15_external-sets/external.ipynb).

## Install and run

Requirements: Rust 1.82 or later and an x86-64 CPU with AVX2 and FMA.

```bash
bash supalign/build.sh                    # builds supalign/target/release/supalign
(cd supalign && cargo test --release)     # 37 unit tests and one command-line test
export PATH="$PWD/supalign/target/release:$PATH"

supalign in.fasta out.afa --threads 8          # no model
supalign in.fasta out.afa --threads 8 --fast   # one matrix, fastest
```

`in.fasta` holds the unaligned protein sequences of one family. `out.afa` is
the alignment as FASTA, with the input headers in input order.

The model files are not in the repository. Alpha testers download them from
`https://supalign.newlineages.com` (user `alpha`; the project owner gives out
the password). `bin/fetch_models.sh` asks for the password, resumes a broken
download and checks the SHA-256 checksums.

```bash
bash bin/fetch_models.sh student models   # 127 MiB
supalign in.fasta out.afa --threads 8 --model models/student-esm35.sesp

bash bin/fetch_models.sh teacher models   # 2.4 GiB; about 2 ms per residue on 8 CPU threads
supalign in.fasta out.afa --threads 8 --model models/teacher-esm650.sesp

# teacher on a GPU, for large inputs: start the server once, then align
bash bin/fetch_models.sh head models && tar -xzf models/teacher-head-v2.tar.gz -C models
pixi run -e ml python ml/embed_server.py --head models/head-v2-drop --socket /tmp/supalign.sock &
# wait for the line "ready on /tmp/supalign.sock", then:
supalign in.fasta out.afa --threads 8 --embed-server /tmp/supalign.sock
```

The GPU server needs a local copy of the public ESM-2 650M model
(`facebook/esm2_t33_650M_UR50D`); `SUPALIGN_ESM2_650M` names its directory.
`supalign/run.sh <in> <out> <threads>` follows the biocode-arena contract
for msa tools and uses the model that `SUPALIGN_MODEL` names.
`--set name=value` changes any setting of `supalign/src/params.rs`.

## How it works

<p align="center">
  <img src="docs/model/flow.svg" width="44%" align="top" alt="Workflow of a supalign run with a learned encoder: 12 steps from encoding the residues to the final alignment">
  <img src="docs/model/ontology.svg" width="54%" align="top" alt="Ontology methods of supalign beside MAFFT, MUSCLE, Clustal Omega, FAMSA and Kalign, with the arena ranks and scores of the five">
</p>

*Figure 1 (left). The steps of a run with a learned encoder. Figure 2
(right). The methods of supalign beside the five established aligners of the
biocode-arena reference library, with their arena ranks and scores of
2026-11-11; supalign was not run in the arena. S is the method-level
similarity to supalign. A large language model made both figures from the
source of version 0.1.1 with the generators of the biocode-arena tool pages.*

At method level supalign is closest to MUSCLE 5 (S 0.805 with a model,
0.833 without). With a model, one of its eight mapped methods lies outside
the reference library: residue scores from a learned encoder, which is
published in the field (vcMSA, ARIES, DLPAlign). Without a model, each of
its seven mapped methods occurs in a reference tool. The mapping shows
design resemblance, not quality or novelty, and no domain expert has
reviewed the ontology.

Without a model, supalign scores residue pairs with the substitution
matrices instead of the encoder, and several settings differ
(`supalign/src/params.rs`). The figures for that run:
[workflow](docs/flow.svg) and [design comparison](docs/ontology.svg).
Evidence for each mapped method: design cards
[with a model](docs/model/design_card.md) and
[without](docs/design_card.md).

## Code overlap with established packages

| Measure | supalign | Established packages, each against the other four | Chance level (95th percentile) |
| --- | --- | --- | --- |
| Exact token overlap: share of tokens in a run of 40 tokens that a package also holds | 0.0% (0 of 55,566 tokens) | not measured here | 0.74% |
| Semantic function overlap: share of tokens in functions with a similar function in a package (cosine at least 0.82) | 0.2% (77 of 50,304 tokens; 1 of 203 functions) | 3.4% to 17.4%, median 8.6% | 1.25% |

The packages are Clustal Omega 1.2.4, FAMSA 2.4.1, Kalign 3.6.0, MAFFT 7.526
and MUSCLE 5.3. The token measure compares code of the same language family
only, and none of the five holds Rust, so its 0.0% says nothing about reuse.
The semantic measure compares functions across languages; it is a pilot of
the biocode-arena project, and a match means similar code, not copied code.
Methods and the one matching function:
[tasks/code-overlap-methods.md](tasks/code-overlap-methods.md).

## More

| Topic | Where |
| --- | --- |
| Design, and what was tried and dropped | [doc/design.md](doc/design.md) |
| Survey: arena leaderboard, source audit of 20 arena aligners, ARIES, literature | [doc/survey.md](doc/survey.md) |
| All results and limits | [doc/index.md](doc/index.md) |
| Every command, version and data source; training; reviews; figure provenance | [tasks/METHODS.md](tasks/METHODS.md) |
| Reproduce the evaluation | [cohort](results/2026-11-15_cohort-evaluation/README.md), [external benchmarks](results/2026-11-15_external-sets/README.md) |
| Download site for the model files | [hosting/](hosting/) |

## License

No license has been chosen yet. The repository is private.
