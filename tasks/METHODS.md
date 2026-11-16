# Methods

Exact commands, versions, parameters, seeds and data sources. Host: nelli-gpu
(Threadripper PRO 5975WX, 32 cores; RTX PRO 6000 GPU 0). All CPU work is pinned
away from cores 24-31 and 56-63, which a separate timing benchmark uses.

## Environment (2026-11-15)

- `pixi install -e default`: mafft 7.526, muscle 5.3, clustalo 1.2.4, famsa 2.4.1,
  kalign3 3.6.0, probcons 1.12, msaprobs 0.9.7, tmalign 20240303, mmseqs2 18.8cc5c,
  hmmer 3.4, python 3.12.16. Exact builds: `pixi.lock`.
- `pixi install -e ml`: pytorch-gpu 2.14.1 (CUDA 12.9), transformers. GPU runs
  need `CONDA_PREFIX=$PWD/.pixi/envs/ml` so that triton finds `ptxas`.
- Rust 1.96.0; `supalign/.cargo/config.toml` sets `target-cpu=x86-64-v3` per
  target (a user-level `target.<triple>.rustflags` overrides `build.rustflags`).

## Benchmark cohort

- `pixi run python bench/evalmsa.py prepare` copies the 940-family cohort of the
  nelli-bio-bench ARIES comparison (BAliBASE 218, HOMSTRAD 571, QuanTest2 151;
  upstream ARIES commit 891571bd) to `data/bench/paper940` and freezes its
  per-family baseline table (`data/bench/baselines-paper-families-20261115T210428Z.json`).
- Scorer check: `bench/msascore.py` reproduces `paper_sp`, `paper_tc` and
  `arena_tc` of that table for ARIES, MAFFT and PlaitMSA with maximum absolute
  difference 0 over 940, 938 and 940 families.
- Dev split: 30% of families by `sha1(key)[0] * 100 // 256 < 30`
  (78 BAliBASE, 167 HOMSTRAD, 45 QuanTest2). Tuning uses the dev split only.

## Training data

- CATH v4.3.0 S40 domains, TM-align pairs, benchmark-homolog flags:
  `tasks/methods-traindata.md` (commands, checksums, counts; seed 20261115).
- Exclusion rule used for training: a superfamily is excluded when any benchmark
  sequence hits one of its S40 domains with MMseqs2 (`-s 7.5`) E-value <= 0.01
  (1,064 of 6,453 superfamilies). 10% of the remaining superfamilies are held
  out for validation (seed 1).

## Teacher head

- `ml/train_head.py --out data/train/models/head-v2-drop --dim 128 --epochs 6
  --dropout 0.3` (seed 1): frozen ESM-2 650M (revision 08e4846e), learned mix
  of its 34 hidden layers, 1280-512-128 MLP, unit vectors; symmetric
  cross-entropy over the partner residues plus a null class; positives are
  TM-align pairs within 5 A. 15,162 training pairs, 1,310 validation pairs from
  198 held-out superfamilies; best validation top-1 0.7045 (epoch 5).
  Log: `work/logs/train-head-v2-drop.log`.
- Rejected: no dropout (top-1 peaks at epoch 1, then overfits), low-rank
  fine-tuning of ESM-2 (rank 8; top-1 0.706 against 0.704, 5 times slower).
- `ml/export_teacher.py --head data/train/models/head-v2-drop --out
  data/models/teacher-esm650.sesm`, then `supalign pack` to `.sesp`. The Rust
  encoder reproduces the PyTorch embeddings: mean cosine 0.999998 on
  BAliBASE-BB12020 and HOMSTRAD-QRPTase.
- GPU path: `ml/export_emb.py` (cohort), `ml/embed_fasta.py` (one file, cold
  start about 10 s), `ml/embed_server.py` plus `ml/embed_client.py` (warm).

## Student (distillation)

- Corpus: Swiss-Prot 2026_04, 50% clusters, benchmark homologs removed
  (104,642 sequences; `tasks/methods-corpus.md`). Homologous pairs for the
  pairwise loss: `mmseqs easy-search corpus corpus -s 5.7 -e 1e-3 --max-seqs 40`,
  kept when identity <= 0.6 and coverage >= 0.6 of the shorter sequence
  (677,680 pairs; `data/train/corpus/pairs/pairs.tsv`).
- Teacher targets: `ml/cache_teacher.py` for the corpus and for the CATH
  domains (`data/train/teacher-v2-drop/{sprot,cath}`).
- `ml/train_student.py --teacher data/train/teacher-v2-drop --esm
  data/train/hf/esm2_t12_35M_UR50D --epochs 4 --budget 16000` (regression and
  CATH alignment loss), then `--init` from it with `--homologs
  data/train/corpus/pairs/pairs.tsv --epochs 6 --budget 12000 --backbone-lr 6e-5
  --lr 5e-4 --kd-weight 0.2`. Validation top-1 0.578, then 0.590 (teacher 0.700).
  Logs: `work/logs/student-esm35.log`, `work/logs/student-esm35-kd.log`.
- Rejected students: 2.4M and 8.1M parameter dilated CNNs (top-1 0.47 and
  falling), ESM-2 8M (top-1 0.49).
- Export: `EsmStudent.export_weights` to `data/models/student-esm35.sesm`,
  `supalign pack` to `.sesp`. Rust against PyTorch: mean cosine 0.99995.

## Pair-model calibration (held-out CATH pairs, never the benchmarks)

- `ml/make_pairbench.py` writes the 1,310 validation pairs; `supalign pairbench`
  scores posteriors against TM-align; `bench/calibrate.py` searches the settings.
- Pair F1 on these pairs: BLOSUM62 0.508, student 0.646, teacher 0.714 to 0.719.
- Teacher: Powell from the defaults, metric F1: `emb_gain=0.33327
  emb_shift=-0.83949 d1=0.060135 e1=0.63823 d2=0.0075779 e2=0.995
  sub_mix=0.51004` (F1 0.7139). These are the built-in embedding defaults.
  A differential-evolution fit reached F1 0.7192 with almost no gaps
  (`work/logs/cal-teacher-de.log`) but was worse on the dev split
  (mean of SP and TC over three datasets 0.818 against 0.832), so it was rejected.
- Student: differential evolution, seed 1, 1,920 evaluations:
  `data/models/student-esm35.sesp.params` (F1 0.6461).
- Substitution-matrix mode: the fit (`work/logs/cal-classical-de.log`, F1 0.512)
  was worse on the dev split than the ProbCons-style defaults (0.754 against
  0.763), so the defaults stay.
- Fits by log loss or Brier score gave soft posteriors and lower dev accuracy.

## Dev-split choices (30% of families)

- Guide distance `1 - sum(P^2)/sum(P)`: BAliBASE TC 0.662 against 0.652.
- Large families with embeddings: farthest-first core (QuanTest2 SP 0.880
  against 0.854), core of 64 and 24 core sequences per added sequence
  (0.885; core sizes 40 to 160 are within 0.005). These values predate the
  posterior fix below; with it the chosen settings give 0.874.
- No refinement, 2 consistency rounds, direct weight 2, sequence weights on:
  all alternatives were equal or worse (`work/logs/dev_sweep1.log`).
- `--fast` (no model): core 24, 6 core sequences per added sequence.

## Independent review (2026-11-15)

- Astra through the Codex CLI, read-only, no builds or tests:
  `codex --ask-for-approval never exec --sandbox read-only --json "$(cat
  tasks/reviews/review-prompt-1.txt)"`; report in
  `tasks/reviews/codex-review-1.result.txt`. No blocker, seven major and two
  minor findings. All were checked and fixed:
  1. Row scaling loses a later non-collinear alignment. Confirmed on real data:
     59 of 218 BAliBASE families had affected pairs (1,868 of 160,693 pairs).
     Fix: two exact consistency checks, then double precision, then log space
     (`posterior`, `posterior_scaled_f64`, `posterior_log_space`); tests against
     brute-force enumeration and a crossed-block case. BAliBASE-BB12023 went from
     SP 0.697 to 0.893 (teacher) and from 0.572 to 0.944 (no model).
  2. Tile order differed between Rust and Python for sequences over 1,022
     residues. Fix: Python mixes layers per tile, then blends, as Rust does
     (`ResidueEncoder.hidden_states(reduce=...)`). Check: BAliBASE-BB40007
     (sequences up to 2,303 residues), mean cosine 0.999996, minimum 0.9997.
  3. Header validation of model and embedding files. 4. `pack` onto its own
     input. 5. Empty sequences, embedding mismatches and bad settings are
     errors, not panics (`Params::validate`). 6. Timeouts kill the process
     group. 7. A failed or timed-out run scores zero. 8. B, Z, U and O are read
     as X in both implementations. 9. Minimum Rust version 1.82.
- Consequence of fix 1: exact posteriors choose the strongest of two
  non-collinear domain alignments, which is not always the domain the whole
  family shares. On the dev split the vote of a third sequence that lacks the
  region was therefore set to full weight for inputs aligned as a whole
  (BAliBASE SP 0.916, TC 0.674 against 0.905, 0.656 with coverage weighting)
  and to zero for the core of large families (QuanTest2 SP 0.874 against 0.818).
- Residual, not fixed: the Swiss-Prot distillation corpus was not checked
  against the CATH validation superfamilies, so the student's validation
  top-1 (0.590) may be optimistic. Benchmark results are unaffected, because
  the corpus excludes benchmark homologs.

## Timed evaluation

- `results/2026-11-15_cohort-evaluation/runall`: one process call per family,
  8 threads, pinned cores, inputs and outputs on a RAM disk (the scratch disk
  was saturated; reading and writing there added about 0.4 s per family).
  Stages ran on separate 8-core groups that share no cache: baselines on 8-15,
  CPU teacher on 0-7, fast, GPU teacher and student on 16-23.
- GPU teacher: the embedding server (GPU 0, pinned to the same 8 cores) is
  started before the timer; each family pays one embedding request plus the
  alignment. Loading the model, about 10 s, is paid once, not per family.
- MAFFT here against the nelli-bio-bench table: BAliBASE 483 s against 451 s,
  HOMSTRAD 95 s against 92 s, identical scores. Timings of the two harnesses
  agree within 7%, so tools from that table (ARIES, PlaitMSA, Column Accord,
  PosteriorWeaveGPU, pmsa, MUSCLE) are compared without re-running them.

## Engine trials

- `bench/try.sh LABEL [DATASETS] -- <supalign arguments>` runs the dev split
  (5 families at a time, 4 threads each, cores 0-19) and prints mean SP and TC.
  Outputs: `work/runs/LABEL/`.

## Rejected so far (dev split evidence in `work/runs/`)

- Three consistency rounds with full-weight normalisation: BAliBASE SP 0.799
  versus 0.858 with two rounds (probability mass is lost).
- Consistency variant that repeats the direct estimate when a third sequence
  lacks the region: BAliBASE TC 0.554 versus 0.597.
- Farthest-first core selection for large families: QuanTest2 SP 0.757 versus
  0.766 for evenly spaced selection.
