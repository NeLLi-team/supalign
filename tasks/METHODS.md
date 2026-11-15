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

- `ml/train_head.py --out data/train/models/<run> --dim 128 --epochs N
  [--dropout P] [--lora-rank R]`: frozen ESM-2 650M (revision 08e4846e), learned
  layer mix, 1280-512-128 MLP, unit vectors; symmetric cross-entropy over the
  partner residues plus a null class; positives are TM-align pairs within 5 A.
- `ml/export_emb.py --head <run> --cohort data/bench/paper940 --datasets ...
  --out work/emb/<run>` writes one `.semb` file per family.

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
