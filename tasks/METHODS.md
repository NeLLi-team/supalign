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

## No-model settings, second round (2026-11-16 UTC, dev split only)

After the first full evaluation the no-model modes were the weak point (FAMSA
on the QuanTest2 frontier, Clustal Omega above the default on OXBench). All
choices below used the dev split of the cohort (`bench/try.sh`, labels
`nm-*`, `nmq-*`, `nm3-*`, `nm4-*`, `tf-*` in `work/runs/`); the external
benchmarks were not used. Commit `2de7bee`.

- Emission temperature 0.7 to 2.0: 1.0 stays best overall (mean of SP and TC
  0.7732); 0.85 is better on RV11 only.
- Flanks: `t_ext=0.9` with `t_long=0.01` raises BAliBASE from SP 0.874, TC
  0.614 to 0.886, 0.629 and HOMSTRAD from 0.838, 0.767 to 0.848, 0.775; RV11
  from 0.636, 0.404 to 0.680, 0.457. The optimum is flat (`t_ext` 0.85 to
  0.93, `t_long` 0.003 to 0.01 all within 0.001), so the round values were
  taken.
- The same flanks lower QuanTest2 in the core-and-add mode (SP 0.776 against
  0.786), so that mode keeps the cheap flanks (`large_t_ext`, `large_t_long`).
- Large families: a core of 24 with 16 core sequences per added sequence
  gives SP 0.800, TC 0.705 on QuanTest2 against 0.786, 0.688 for a core of 64
  with 24, in about half the time. The response to the core size is not
  smooth (core 16: 0.774; core 32: 0.787), so part of this gain can be chance.
  With a core of 24 the accuracy rises smoothly with the number of core
  sequences per added sequence (10: 0.791; 12: 0.795; 14: 0.798; 16: 0.800;
  20: 0.799). The default is 14: with 16 the timed run was 9% slower than
  FAMSA in a paired timing (102.6 s against 94.1 s, `bench/rematch.py`).
- Whole-input alignment up to 150 sequences instead of 64: BAliBASE TC 0.632
  against 0.628 (families of 65 to 142 sequences), at 1.5 times the time.
- With teacher embeddings none of these changes helps (flanks: mean of SP and
  TC 0.832 against 0.831; whole-input limit 150: identical scores), so the
  model modes keep their settings. Check: the new build gives byte-identical
  alignments to the timed build on 888 families with stored teacher
  embeddings and on 8 student and fast-with-embeddings runs.
- Rejected: posterior cutoff 0.002 with 30 entries per row (+0.002, slower),
  direct weight 1 or 4, three consistency rounds, refinement, softer or
  harder gap opening, `absent_vote=0`.
- Dev result of the final defaults (14 core sequences per added sequence):
  BAliBASE 0.886 / 0.632, HOMSTRAD 0.848 / 0.775, QuanTest2 0.798 / 0.700
  (before: 0.874 / 0.614, 0.838 / 0.767, 0.786 / 0.688). `--fast`: 0.872 /
  0.579, 0.848 / 0.775, 0.784 / 0.684.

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
     input. 5. Empty sequences become gap rows; embedding mismatches and bad
     settings are errors, not panics (`Params::validate`). 6. Timeouts kill the process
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

## Second independent review (2026-11-16 UTC)

- Same command with `tasks/reviews/review-prompt-2.txt`, scope: the changes of
  commits `409fb91` and `b0b1e95`; report in
  `tasks/reviews/codex-review-2.result.txt`. No blocker, seven major and two
  minor findings, from static reading. All were checked and fixed in commit
  `8eb9a0f`:
  1. Both posterior checks can pass after a loss: two equally likely
     alignments that cannot share a path, between anchors that both contain.
     Reproduced as a failing test (`shared_anchors_do_not_hide_a_lost_alternative`).
     Fix: the posterior probabilities of the four places of a residue
     (matched, in a gap, before the core, after it) must sum to one in every
     row within 2%, and the two partition functions must agree within 0.02.
     The gap term uses forward gap rows that the backward pass recomputes from
     stored rows, 8 rows at a time, only for rows that the other terms leave
     open. Cost on five families: 0 to 8% of wall time; alignments of 14
     compared runs (7 families, 2 modes) unchanged.
  2. Temporary files: `pack` and the server client now use names with the
     process id and refuse an existing file.
  3. The server client refuses paths with a tab or a line break.
  4. Settings are validated as stored: `direct` must be positive, values
     that are infinite in single precision are refused, and a consistency
     denominator of zero gives no entry.
  5. The embedding server keeps running when a client goes away (checked:
     three abandoned requests, then a normal one). Not fixed: the server
     finishes an abandoned request before it takes the next one.
  6. A run writes a `running` record before it starts; a run without an `ok`
     record scores zero; `bench/timed_run.sh` stops when the runner fails.
  7. Summaries and paired tests use the families of the cohort manifest; a
     result that is not `ok` scores zero; an unfinished dataset is not
     compared.
  8. The drivers hash the staged copy of the binary, not the build output,
     and record the hashes of the model files.
  9. Two statements corrected (core selection without a model; empty
     sequences).
- Third review (narrow: the row test and the fixes of `8eb9a0f`), report in
  `tasks/reviews/codex-review-3.result.txt`: no blocker, four major and two
  minor findings, from static reading; no defect found in the indexing,
  checkpoints, scale factors or buffers of the row test. Status:
  1. Absolute underflow in the first row with extreme inputs (emission odds
     near 2^-56 with a flank weight of 2^-70): fixed after the timed runs by
     bounding emission odds and settings (see "Guards added after the timed
     runs").
  2. A server-side temporary file could replace an input of that exact name:
     fixed, the file is created exclusively.
  3. A failed run without an output lost its recorded time in the score
     table: fixed. 5. An interrupted run counted as finished in summaries:
     fixed. 6. The external runner reused a record whose output was gone: fixed.
  4. Not fixed: the embedding server finishes an abandoned request before it
     takes the next one.
  Its residual concern about the hit limit of the homology searches
  (`--max-seqs 1000`) does not apply: no query reached the limit (at most 172
  hits per cohort query and 175 per external query).
- Residual from that review, not fixed: model and embedding files are not
  checked for non-finite values; the interpolation error of the log-space
  routine (at most 7.6e-6 per addition) can add up over long pairs.
- Literature check for the results context: `tasks/polars-dovmed-runs/
  20261115-msa-context/` (bioRxiv and PMC 2024 onward, query on SABmark,
  PREFAB, OXBench, HOMSTRAD, BAliBASE and QuanTest2 with language-model
  terms). The first 30 hits held no aligner evaluation that the survey
  (`doc/survey.md`) does not already cite.

## Result pages

- `doc/index.md` and the results section of `README.md` were written with the
  `academic-writing` and `stop-slop` skills (concise scientific prose; limits
  beside the results they qualify; proposals apart from results).
- Editorial review by Astra (Codex CLI, read-only; prompt
  `tasks/reviews/prose-review-prompt.txt`, report
  `tasks/reviews/prose-review.result.txt`): six findings, all applied
  ("not significant" in place of "equal"; "may have increased wall times" in
  place of "upper bounds"; the external comparison as a list with named
  comparators; the scope of the timing sentence; a definition for the
  validation measure; one name per mode).
- Tables in both files are written by `evalsummary.py` and `extsummary.py`
  (`python evalsummary.py`, `python extsummary.py`), not by hand. Numbers in
  the prose were checked against these tables and the notebooks.
- Render check: `pixi run -e docs wiki` (`mkdocs build --strict`) passes; the
  figure was viewed in colour and in greyscale.

## Timed evaluation

- `results/2026-11-15_cohort-evaluation/runall`: one process call per family,
  8 threads, pinned cores, inputs and outputs on a RAM disk (the scratch disk
  was saturated; reading and writing there added about 0.4 s per family).
- Final supalign runs (2026-11-16 03:38 UTC onward): binary built from commit
  `8eb9a0f` (SHA-256 `1a2e4c5e9f199183...`), copied to the RAM disk under a
  name that holds its hash. Three chains ran at the same time on separate
  8-core groups: no model, `--fast` and GPU teacher on cores 8-15; CPU teacher
  on 0-7; student on 16-23. Each run writes `work/runs/<label>/provenance.json`
  (start, revision, binary hash, cores); the notebook prints these records.
  Other work on the host ran at the same time (the two other chains, a
  separate benchmark on cores 24-31), which may have increased wall times.
- Reference aligners (MAFFT, Clustal Omega, FAMSA, Kalign): timed earlier on
  2026-11-15 with the same driver on cores 8-15, before the run records
  existed; versions are in `provenance.txt` and `pixi.lock`.
- GPU teacher: the embedding server (GPU 0, pinned to the same 8 cores) is
  started before the timer; the binary sends one request per family
  (`--embed-server`) and aligns. Loading the model, about 10 s, is paid once,
  not per family.
- MAFFT here against the nelli-bio-bench table: BAliBASE 483 s against 451 s,
  HOMSTRAD 95 s against 92 s, identical scores. Timings of the two harnesses
  agree within 7%, so tools from that table (ARIES, PlaitMSA, Column Accord,
  PosteriorWeaveGPU, pmsa, MUSCLE) are compared without re-running them.
- Earlier timed runs of the same day used binaries with the row-scaling
  defect (see the first review), without the server client, or without the
  row test of the second review; their numbers are not reported.
- Changes between commits `409fb91` and `b0b1e95` that touch outputs: the add stage of large
  families runs its dynamic programme on supported columns only. In 21
  compared runs (7 families, 3 modes) 20 outputs were byte-identical and one
  differed in the column of one residue with negligible support. Speed:
  the server client takes 4.0 s instead of 7.2 s for 100 small families;
  reading the embeddings of a 1,000-sequence family takes 0.11 s instead of
  0.55 s.
- Random-input check of the final binary (`8eb9a0f`): 120 generated inputs (1 to 130
  sequences, lengths 0 to about 400, non-standard and lower-case letters) in
  6 modes (no model, `--fast`, core of 4, student, server client, server
  client with core of 4): 720 valid alignments, no failure.

## Second round of timed runs (2026-11-16 UTC)

- No-model rows (default and `--fast`), cohort and external benchmarks:
  commit `d346bc2`, binary SHA-256 `6cd4d00fe009e2ad...`, cores 8-15, started
  06:40 UTC (`work/logs/chain3-x.log`). They replace the no-model rows of the
  first round. The model-mode rows (teacher GPU, teacher CPU, student) stay
  from commit `8eb9a0f`; the later commits leave their alignments
  byte-identical (888 families with stored teacher embeddings, 8 student and
  fast-with-embeddings runs).
- MSAProbs 0.9.7 (`msaprobs -num_threads 8 IN -o OUT`): cohort BAliBASE and
  HOMSTRAD (`runall msaprobs`; one failure, HOMSTRAD-igV), external SABRE and
  OXBench. ProbCons 1.12 (`probcons IN > OUT`, one thread): external SABRE
  and OXBench (`runall consistency-baselines`). Neither was run on QuanTest2
  or PREFAB 4 (cost).
- Paired timings (`bench/rematch.py`: both commands back to back on each
  input, alternating order, same cores):
  - QuanTest2, FAMSA against the no-model default: 92.5 s against 86.5 s
    (cores 8-15). With 16 core sequences per added sequence: 94.1 s against
    102.6 s.
  - SABRE, MSAProbs against the teacher mode with the GPU server: 15.3 s
    against 14.7 s (cores 0-7, while the no-model timed runs used cores 8-15).
  - HOMSTRAD, the same pair: 17.0 s (one failure) against 17.2 s.
- External sets and the cohort: `extbench.py overlap` flags a set when a
  reference sequence equals a sequence of a cohort family: 1,224 of 2,499
  sets (SABRE 270, OXBench 186, PREFAB 4 768). Independent sets (no shared
  sequence and no training homolog): 89, 197 and 653.
- Scorer check with the same tool and version: ProbCons 1.12 run here gives
  the shipped ProbCons 1.12 Q and TC on 395 of 395 OXBench sets and on 336 of
  423 SABRE sets; wherever Q agrees, TC agrees.
- Fourth review (narrow: the second-round changes and claims; prompt
  `tasks/reviews/review-prompt-4.txt`, report `codex-review-4.result.txt`):
  no blocker, three major and four minor findings, all applied. The overlap
  flags now read every family of the cohort manifest (flags unchanged); a
  benchmark enters a paired test only when both tools finished all its sets;
  `bench/rematch.py` uses a fresh output path per run and exits with status 1
  when a command failed; the "every other tool is beaten" claim is limited to
  all families, with the two exceptions on the test split named; the PREFAB 4
  statements separate shipped from measured scores; two stale descriptions
  corrected. Not changed in code: with `whole_max` below `core_max`, an input
  between the two is aligned as a core without added sequences (noted in
  `doc/design.md`).
- Survey coverage: `gh api --paginate "orgs/biocode-arena/repos?per_page=100"`
  lists 144 repositories, 20 of them MSA tools; their README design
  statements were read again (`gh api repos/biocode-arena/<name>/readme`) and
  are tabulated in `doc/survey.md`. nelli-bio-bench holds 25 MSA submissions.

## Guards added after the timed runs

- Commit `b6b09b5` bounds the inputs of the pair model (third review,
  finding 1): `t_open` at least 1e-6, `temp` at least 0.25, `sub_mix` at most
  4, match logits of an embedding model at most 20 in absolute value, and
  residue vectors read from a file must be finite unit vectors. With these
  bounds a flank weight times an emission stays above the smallest
  single-precision number in the first, unscaled row. 31 unit tests pass
  (release and debug build; the debug build asserts the emission range).
- The timed binary is that of commit `8eb9a0f` for every supalign run
  (SHA-256 `1a2e4c5e9f199183...` in every run record).
- External student run: PREFAB 4 on CPU was slow (about 2 s per set), so a
  second runner took the sets in reverse order on cores 8-15
  (`extbench.py run --reverse`, same binary and command). The driver's runner
  had the rerun flag and started to repeat finished sets; it was stopped, the
  one interrupted set was run again, and the copy, the scoring and the run
  record were done by hand (`work/runs-ext/supalign-student/provenance.json`:
  cores "16-23 and 8-15"). Every set has one finished run with its own wall
  time; 2,499 of 2,499 are valid.
- Check that the guards change no result: the guarded build (SHA-256
  `57a8b7c6237f4661...`, the same hash from two build directories) was run on
  all 940 cohort families without a model, and its alignments are
  byte-identical to those of the timed run. With stored teacher embeddings
  (`--emb`), the timed and the guarded build give byte-identical alignments
  on all 879 compared families (BAliBASE 218, HOMSTRAD 571, QuanTest2 90).
  All stored embedding files pass the new unit-vector test. Random-input
  check of the guarded build: 480 valid alignments in 4 modes.

## External sets

- Data: bench 1.0 collection, `https://www.drive5.com/bench/bench.tar.gz`,
  downloaded 2026-11-16 UTC, 21,414,017 bytes, SHA-256
  `0728653fd132b96a019c189f92a3fb8829fbb5971d43884199af0fe1b1afa436`, unpacked in
  `data/bench/external/drive5-bench/`. Used: `sabre` (423 sets), `ox` (395),
  `prefab4` (1,681). All reference sequences equal their input sequences and
  no reference column mixes upper and lower case (checked for every set).
- Driver: `results/2026-11-15_external-sets/runall` (same protocol as the
  cohort: one process call per set, 8 threads, pinned cores, RAM disk).
- Scores: Q and TC on upper-case reference columns (`extbench.score_set`,
  3 unit tests, `uvx pytest -q test_extbench.py`).
- Training-homolog flags: `extbench.py homologs` searches all 81,668 input
  sequences against the 31,675 CATH S40 domains (`mmseqs easy-search -s 7.5
  -e 0.01 --max-seqs 1000`) and flags a set when a sequence hits a domain of
  a superfamily that was not excluded from training.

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
