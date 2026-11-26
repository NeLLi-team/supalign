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

## Source audit of the arena aligners (2026-11-16 UTC)

- All 20 `msa-*` repositories of the biocode-arena organization were cloned
  (`gh repo clone biocode-arena/<name>`) into the session scratch directory.
  Four reader agents (Claude Sonnet 5.5, effort high, five repositories each)
  read every source file under `tool/` and any `NOTES.md`, and wrote one note
  per repository with a file and line for each statement:
  `tasks/arena-audit/<repository>.md` (44 to 62 lines each; ten sections:
  pair models, ensemble, consistency, guide tree, progressive stage,
  refinement, large inputs, special techniques, build and run, differences
  between README and code).
- Check by hand of six statements against the cited lines; all held: equal
  averaging of three models and unconditional refinement in Column Accord
  (`align.cpp:562`, `876`; posterior power 0.75 at `:69`), the flattening
  rule of PlaitMSA (`main.cpp:1363-1373`), the root-mean-square combination
  of PosteriorWeaveGPU (`main.cpp:243-247`, `307-311`), the temperature 0.85
  of pmsa (`msa.cpp:123`, `640`), and the five wrong BLOSUM62 cells of
  SparkAlign (`engine.c:38-58`: H-V -7, E-M and M-E -1, Y-W 7, Y-Y -1).
- The audit is summarised in `doc/survey.md`, "Coverage of the biocode-arena
  organization".

## Second pair model, Gonnet 250 (2026-11-16 UTC, dev split only)

The audit showed that the strongest arena tools combine several pair models.
Three variants were tested without a model on the dev split
(`bench/try.sh`, outputs `work/runs/ens-*`). Values: BAliBASE SP/TC and
summed wall time of the 5-at-a-time dev run, HOMSTRAD SP/TC.

| Variant | BAliBASE SP | TC | time (s) | HOMSTRAD SP | TC |
| --- | ---: | ---: | ---: | ---: | ---: |
| One model, BLOSUM62 (previous default) | 0.8855 | 0.6323 | 48 | 0.8475 | 0.7753 |
| Second BLOSUM62 model, temperature 0.6 | 0.8872 | 0.6270 | 79 | 0.8364 | 0.7632 |
| Second BLOSUM62 model, temperature 0.7 | 0.8840 | 0.6296 | 71 | 0.8394 | 0.7665 |
| Second BLOSUM62 model, temperature 0.8 | 0.8874 | 0.6305 | 69 | 0.8443 | 0.7718 |
| Second BLOSUM62 model, temperature 1.3 | 0.8839 | 0.6360 | 58 | 0.8509 | 0.7787 |
| BLOSUM62 at 1.2 and at 0.8 | 0.8872 | 0.6347 | 69 | 0.8464 | 0.7738 |
| Second model Gonnet 250, temperature 0.5 | 0.8887 | 0.6338 | 77 | 0.8490 | 0.7742 |
| Second model Gonnet 250, temperature 0.6 | 0.8906 | 0.6427 | 74 | 0.8520 | 0.7769 |
| Second model Gonnet 250, temperature 0.7 | 0.8897 | 0.6447 | 79 | 0.8549 | 0.7804 |
| **Second model Gonnet 250, temperature 0.8** | 0.8902 | 0.6441 | 73 | 0.8556 | 0.7814 |
| Second model Gonnet 250, temperature 1.0 | 0.8863 | 0.6303 | 73 | 0.8553 | 0.7809 |
| Second model Gonnet 250, temperature 1.3 | 0.8823 | 0.6180 | 69 | 0.8513 | 0.7767 |
| Gonnet 0.7 with BLOSUM62 at 0.9 | 0.8895 | 0.6348 | 75 | 0.8536 | 0.7794 |
| Posteriors to the power 0.8, one model | 0.8866 | 0.6366 | 60 | 0.8495 | 0.7766 |
| Posteriors to the power 0.6, one model | 0.8876 | 0.6329 | 79 | 0.8516 | 0.7777 |
| Gonnet 0.7 and power 0.8 | 0.8906 | 0.6433 | 86 | 0.8555 | 0.7810 |
| Gonnet 1.0 and power 0.8 | 0.8852 | 0.6282 | 94 | 0.8548 | 0.7797 |

- Combination rule: root mean square of the two posterior matrices, entry by
  entry (`SparseMat::root_mean_square`), then the usual cut-off and row cap.
- The Gonnet 250 table was copied from `msa-posteriorweave/tool/msa.cpp` and
  compared with the independent table of `msa-column-accord/tool/`
  (`gonnet_lower`): all 210 cells of the lower triangle agree. A unit test
  holds the sum of all cells (-2738) and of the diagonal (1062).
- Large inputs (QuanTest2 dev, 49 families): one model SP 0.7980, TC 0.7002,
  53 s; second model for every pair 0.8070, 0.7023, 90 s; second model for
  the pairs of the core only 0.8037, 0.7029, 57 s. Chosen: core only.
- `--fast` with the second model: BAliBASE 0.8772/0.5747 in 24 s against
  0.8723/0.5788 in 17 s; QuanTest2 0.7871/0.6825 in 23 s against
  0.7835/0.6841 in 20 s. Not adopted: `--fast` keeps one model.
- Adopted default (commit `939ce08`): `gonnet_temp` 0.8 for the pairs of
  every core alignment without a model. Dev split with the final build:
  BAliBASE 0.8902/0.6441, HOMSTRAD 0.8556/0.7814, QuanTest2 0.8037/0.7029.
- Unchanged modes: the 0.1.0 build gives byte-identical alignments to the
  timed builds in `--fast` (940 of 940 families, against
  `supalign-6cd4d00fe009e2ad`), with stored teacher embeddings (940 of 940,
  against `supalign-1a2e4c5e9f199183`) and with the student model (98 of 98
  compared families). Random-input check: 120 cases in the default and the
  `--fast` mode, no invalid output.
- Tests: 34 unit tests and one command-line test (`cargo test --release`),
  `cargo clippy --release --all-targets` without warnings.

## Third round of timed runs (2026-11-16 UTC)

- No-model rows (default and `--fast`), cohort and external benchmarks:
  commit `b069b19`, binary SHA-256 `53d73b70c2cb0d49...`, cores 8-15, started
  07:55 UTC (`work/logs/rerun-v010c-*.log`; run records in the notebooks).
  They replace the no-model rows of the second round. The model-mode rows
  (teacher GPU, teacher CPU, student) stay from commit `8eb9a0f`.
- Two earlier passes of the same stages are not used. The first (07:32 UTC)
  timed the build of commit `939ce08`, before the fix of review 5. The second
  (07:46 UTC) ran while a byte-identity check and a CPU embedding job loaded
  other cores, and its times were up to 12% higher (QuanTest2 default 98 s
  against 93 s, `--fast` 38 s against 34 s). The pass that is reported ran
  with no other job of this project on the machine except two idle Codex
  sessions; the ARIES benchmark of nelli-bio-bench ran on its own cores
  throughout, as in every round.
- Unchanged modes, checked with the build of commit `939ce08`: byte-identical
  alignments to the timed builds in `--fast` (940 of 940 families, against
  `supalign-6cd4d00fe009e2ad`), with stored teacher embeddings (940 of 940,
  against `supalign-1a2e4c5e9f199183`) and with the student model (98 of 98
  compared families). The fix of review 5 touches only the merge of two
  posterior matrices, which these modes do not call. Check of the final
  build (`53d73b70`) against the same builds and against the build of
  `939ce08` in the default mode: byte-identical in `--fast` (940 of 940),
  with stored teacher embeddings (940 of 940), with the student model (98 of
  98) and in the default mode (940 of 940); random-input check, 120 cases in
  the default and the `--fast` mode, no invalid output.
- Paired timings (`bench/rematch.py`, cores 8-15, both commands back to back
  on each input in alternating order):
  - QuanTest2 (151 families), FAMSA against the no-model default:
    105.1 s against 94.1 s.
  - BAliBASE (218 families), PlaitMSA against the no-model default:
    88.1 s against 74.2 s (the campaign of
    nelli-bio-bench recorded 114 s for PlaitMSA and its own harness). PlaitMSA was built here from its published source
    (`biocode-arena/msa-plaitmsa`, `tool/build.sh`, g++ with `-O3`, the
    AVX2 binary that its `run.sh` selects) and run as
    `sh tool/run.sh IN OUT 8`. Its scores in the tables stay those of the
    nelli-bio-bench campaign.
- Tables and notebooks were regenerated (`evalsummary.py`, `extsummary.py`,
  `make_notebook.py`, `jupyter nbconvert --execute`). The notebooks now hold
  every paired test that `README.md` and `doc/index.md` quote.

## Fifth independent review (2026-11-16 UTC)

- Astra through the Codex CLI, read-only, no builds or tests (prompt
  `tasks/reviews/review-prompt-5.txt`, report
  `tasks/reviews/codex-review-5.result.txt`), scope commit `939ce08`.
  No blocker. Two minor defects in `SparseMat::root_mean_square`, both fixed
  in commit `df0dfaf` with tests: a column equal to the `u32::MAX` sentinel
  beside an empty row indexed past the row (possible only for a matrix with
  2^32 columns), and single-precision squares dropped values below about
  1e-19. The merge now compares pending columns with explicit bounds, squares
  in double precision and asserts equal shapes.
- Recorded, not changed: the root mean square of two posterior matrices is
  not a probability distribution (a row can sum to at most the square root of
  two); the consistency step clips coverage and combined values at one
  (`consistency.rs:134`, `:289`). Residues outside the 20 amino acids have
  odds one in the Gonnet model and `2^(-1/2)` in the BLOSUM62 model. Both
  points are stated in `doc/design.md`, section 1.
- The review found no path on which a model mode, the add stage or `--fast`
  gets the second model, and no stale workspace state between the two models.

## Sixth review: claims and prose before publication (2026-11-16 UTC)

- Astra through the Codex CLI, read-only (prompt
  `tasks/reviews/review-prompt-6.txt`, report
  `tasks/reviews/codex-review-6.result.txt`), scope: `README.md`,
  `doc/index.md`, `doc/design.md`, `doc/survey.md`, `SUMMARY.md`, `docs/` and
  the code-overlap note, against the tables, the two notebooks and the audit
  notes. `README.md` and `doc/index.md` were written with the
  `academic-writing` and `stop-slop` skills.
- No blocker; seven major and two minor findings, all applied:
  1. The largest p-value of the six test-split comparisons with ARIES is
     9.3e-10 (QuanTest2 TC), not 4.3e-10.
  2. "Beaten on all families" could be read as a claim about single
     families. The text now says that means and summed times over all
     families of a dataset are compared.
  3. "Level with" replaced by the observed means and "the paired difference
     is not significant"; the comparison on the independent SABRE sets names
     the two tests that were run.
  4. Numbers without a table: the notebooks now hold the per-family spread of
     the no-model mode against PlaitMSA on QuanTest2 and the summed wall
     times of the external runs; the remaining numbers point to this file or
     to `results/lab_notebook.md`.
  5. The pair model does not leave flanks free; the README now says that it
     scores unaligned flanks separately with length-dependent weights.
  6. "A reference tool uses every one of its seven mapped methods" changed to
     "each of its seven mapped methods occurs in at least one reference tool".
  7. The byte-identity statement for the final build was written before its
     check had finished; the check is recorded under "Third round of timed
     runs".
  8. Survey: LatticeAlign is counted as a conditional ensemble (five default
     ensembles, one conditional, seven single-model tools, seven without
     posteriors).
  9. A cosine of 0.8185 was rounded to 0.819 (now 0.818); UPGMA, LLM and SOTA
     are explained at first use.
- The review found no credential, e-mail address or home path in the files
  that go to the repository.

## Arena-style pages: workflow figure, design card, code overlap (2026-11-16 UTC)

Generators: `analysis/algsim` and `analysis/toolrepo` of nelli-bio-bench
(commit `805d294`), read-only. They were run from a scratch directory with
`PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=<bench>:<bench>/analysis/toolrepo:<bench>/analysis/algsim
uv run --no-project --with numpy --with scipy --with pyyaml --with jsonschema
--with pygments python -B`, and every output path lies outside that
repository. Recipe and proofs: `tasks/arena-style-recipe.md` (the shipped
`flow.svg` of PlaitMSA re-renders byte-identically with this set-up).

- Analysed tree: the tracked files of `supalign/` at commit `b069b19`
  (`git archive b069b19 supalign`). Two run modes were analysed, because the
  extraction prompt describes the run that `run.sh` executes:
  the default run (`run.sh` as committed, no model) and the run with a model
  (the same tree with a `run.sh` that always passes
  `--model "$SUPALIGN_MODEL"`; copy in `docs/model/run.sh`).
- Steps for each mode (script `run_analysis.sh` in the session scratch
  directory; the commands are those of the recipe):
  1. `algsim/run.py pipeline --task msa --name supalign --source TREE --entry
     TREE/run.sh --out OUT --anonymize-name '(?<!\w)supalign(?!\w)' --exclude
     target --agent codex --extract-model gpt-6-astra --map-model gpt-6-astra`:
     extraction (prompt `extraction_v2`), anchor check, anonymisation,
     codebook, mapping (prompt `mapping_v2`), mapping check, score against the
     reference library `msa_sota_v1` (MUSCLE, FAMSA, MAFFT, Clustal Omega,
     Kalign) on the draft ontology `ontology_v1` (sha256 `0f6b59f18406`).
     The Codex sessions run at reasoning effort high. The card prints the
     model id that the session reported for itself ("gpt-6"); the sessions
     were started with `-m gpt-6-astra`.
  2. A one-entry inventory written by hand (`make_inventory.py`: rank and
     scores empty, source hash from `nbb.audit.artifact_sha256`), because the
     tool is not in the arena catalog.
  3. `toolrepo/run.py flow-author ... --agent codex-xhigh --model gpt-6-astra`
     (prompt `flow_v1`), then `flow-render` and `ontology-figure` (feed: the
     arena rankings preview of 2026-11-11, the one behind the published tool
     pages), and a copy of the scored `design_card.md`.
- The figures show "No scored runs" for supalign: it was not run in the
  arena, so it has no rank, Combined, Quality or Speed score.
- Version 0.1.1: the whole analysis was repeated on the tracked files of
  `supalign/` at commit `82f46ac`, for both run modes, and replaced the
  figures and cards of 0.1.0. The first workflow session for the default run
  ended with an anchor error after its two repair rounds ("snippet too
  short"); a second session passed all checks. Cards of 0.1.1: default run,
  7 methods, none outside the library, 146 anchors; run with a model, 8
  methods, one outside the library, 149 anchors.
- The generator writes the fixed subtitle "default run as benchmarked" into
  the workflow figure. In both figures it was replaced by the run mode
  (`sed` on the SVG text), because supalign was not benchmarked in the arena
  and one figure shows the run with a model.
- Code overlap: `tasks/code-overlap-methods.md` (token measure of
  `scripts/code_overlap.py`, k=40, D=8; pilot semantic measure of
  `analysis/codesim` in a worktree of nelli-bio-bench, Qwen3-Embedding-0.6B,
  cosine threshold 0.82), results `docs/code_overlap.json`. Both were rerun on
  the tree of commit `b069b19` and again on that of `82f46ac` (version 0.1.1).

## Input-order artifact in 0.1.0 and its removal (2026-11-16 UTC)

- Finding. Without a model, 0.1.0 chose the core of a large input as evenly
  spaced sequences in input order (`select_core`, pick 0). That list always
  starts with the first sequence that is long enough. QuanTest2 lists its
  three reference sequences first (`seq0001` to `seq0003` in the input and in
  the reference file), so the first reference sequence was a core member. In
  PREFAB 4 the first input is a reference sequence in all 1,681 sets, and
  1,570 sets hold more than 24 sequences, the size above which `--fast` uses
  a core. In SABRE and OXBench every sequence is a reference sequence.
- Check: the same inputs with the records in a fixed pseudo-random order
  (sorted by the SHA-1 of the header; `bench/shuffled_run.sh`, run through
  `bench/evalmsa.py run`). QuanTest2, SP / TC:

  | Build and mode | Families | Original order | Shuffled order |
  | --- | --- | --- | --- |
  | 0.1.0 default | dev, 49 | 0.8037 / 0.7029 | 0.7628 / 0.6559 |
  | 0.1.0 `--fast` | dev, 49 | 0.7835 / 0.6841 | 0.7569 / 0.6535 |
  | 0.1.0 default | all, 151 | 0.792 / 0.695 | 0.7758 / 0.6768 |
  | 0.1.0 `--fast` | all, 151 | 0.7659 / 0.6674 | 0.7611 / 0.6634 |
  | 0.1.0 default | test, 102 | 0.7866 / 0.6906 | 0.7821 / 0.6869 |
  | 0.1.0 `--fast` | test, 102 | 0.757 / 0.659 | 0.7631 / 0.6682 |
  | 0.1.1 default | dev, 49 | 0.8015 / 0.6990 | 0.8022 / 0.7003 |
  | 0.1.1 `--fast` | dev, 49 | 0.7915 / 0.6895 | 0.7918 / 0.6898 |
  | 0.1.1 default | all, 151 | timed run | 0.8045 / 0.7080 |
  | 0.1.1 `--fast` | all, 151 | timed run | 0.7962 / 0.7005 |
  | 0.1.1 default | test, 102 | timed run | 0.8056 / 0.7117 |
  | 0.1.1 `--fast` | test, 102 | timed run | 0.7983 / 0.7056 |

  The effect is largest on the dev split, on which the evenly spaced choice
  and the core size had been selected.
- Not affected. Model modes choose the core farthest-first on embeddings:
  teacher through the GPU server on the 49 QuanTest2 dev families, 0.8860 /
  0.8060 in original and 0.8861 / 0.8061 in shuffled order. Inputs aligned
  as a whole: default mode on the dev split of BAliBASE 0.8902 / 0.6441 and
  0.8901 / 0.6441, of HOMSTRAD 0.8556 / 0.7814 and 0.8556 / 0.7813.
- Fix, version 0.1.1 (commit `82f46ac`). The core never depends on input
  order: representatives by greedy facility location on dipeptide
  composition without a model, farthest-first with embeddings. Added
  sequences vote for core columns directly. A unit test permutes the input
  and compares the chosen core (`core_does_not_depend_on_input_order`).
- Dev sweeps behind the fix (QuanTest2 dev, 49 families; `bench/try.sh`,
  labels `r4-*`; SP / TC, summed wall time of the 5-at-a-time run):

  | Core choice | Added sequences | Core, hubs | SP / TC | time (s) |
  | --- | --- | --- | --- | --- |
  | evenly spaced in input order (0.1.0) | consistency step | 24, 14 | 0.8037 / 0.7029 | 58 |
  | evenly spaced in input order | direct votes | 24, 14 | 0.8151 / 0.7135 | 34 |
  | evenly spaced in input order | direct votes | 24, 24 | 0.8256 / 0.7268 | 55 |
  | representatives | consistency step | 24, 14 | 0.7940 / 0.6960 | 64 |
  | representatives | consistency step | 24, 24 | 0.7922 / 0.6933 | 126 |
  | **representatives** | **direct votes** | **24, 14** | 0.8015 / 0.6990 | 39 |
  | representatives | direct votes | 24, 24 | 0.8048 / 0.7024 | 62 |
  | representatives | direct votes | 16, 16 | 0.7984 / 0.6941 | 42 |
  | representatives | direct votes | 32, 32 | 0.8034 / 0.6974 | 82 |
  | representatives | direct votes | 48, 24 | 0.7974 / 0.6895 | 74 |
  | representatives | direct votes | 48, 48 | 0.8005 / 0.6943 | 122 |
  | spread by centrality | direct votes | 24, 24 | 0.8038 / 0.7040 | 56 |
  | most central | direct votes | 24, 24 | 0.7611 / 0.6533 | 57 |
  | farthest-first | direct votes | 24, 24 | 0.7751 / 0.6665 | 55 |

  The rows with the input-order choice are inflated by the artifact and
  were not used for the decision. `--fast` (one pair model, core 24):
  representatives and direct votes with 6 and 8 hubs give 0.7854 / 0.6855
  (21 s) and 0.7915 / 0.6895 (25 s); chosen: 8.
- Teacher embeddings (stored, QuanTest2 dev; core 64, 24 hubs):
  consistency step 0.8771 / 0.7931 (170 s), direct votes 0.8860 / 0.8060
  (133 s), direct votes with all 64 hubs 0.8823 / 0.8005 (310 s),
  representatives as the core 0.8758 / 0.7925. BAliBASE dev: identical with
  both variants (0.9157 / 0.6741; no dev family above 64 sequences).
- Whole-input limit without a model (BAliBASE dev, representatives, direct
  votes, 24 hubs): 150 (kept) 0.8902 / 0.6441 in 71 s; 100: 0.8909 / 0.6409
  in 42 s; 64: 0.8909 / 0.6407 in 32 s. The limit stays at 150.
- Other things measured in this round and not adopted: half precision on
  the GPU is already in use; scaled-dot-product attention gives the same
  speed; `torch.compile` raises the throughput of the teacher from 90,000 to
  131,000 residues per second on one family (not adopted: variable batch
  shapes would recompile). The row test of the pair model costs less than
  the add stage on large families, so it was left unchanged.

## Fourth round of timed runs (2026-11-16 UTC, version 0.1.1)

- Rows of the default no-model mode, `--fast` and the teacher mode with GPU
  embeddings, cohort and external benchmarks: commit `82f46ac`, binary
  SHA-256 `f9162b275033347d...`, cores 8-15, started 09:08 UTC on a machine
  without other jobs of this project except two Codex sessions for the design
  analysis (`work/logs/rerun-v011-*.log`; run records in the notebooks). They
  replace the rows of the third round. Inputs are in their original order;
  the shuffled-order check is under "Input-order artifact".
- Cohort, all families (SP / TC, summed wall time): default 0.884 / 0.617 in
  75 s, 0.859 / 0.797 in 3 s, 0.805 / 0.708 in 61 s; `--fast` 0.871 / 0.582
  in 15 s, 0.851 / 0.789 in 3 s, 0.796 / 0.700 in 39 s; teacher with GPU
  embeddings 0.915 / 0.679 in 97 s, 0.912 / 0.858 in 17 s, 0.866 / 0.783 in
  588 s (before: 108 s, 18 s, and 0.861 / 0.776 in 687 s).
- For every other tool and every dataset with a complete result, one
  supalign mode has a lower summed time and a higher mean SP and TC, on all
  families and on the test split (no exception; `evalsummary.dominance`).
- Paired timings (`bench/rematch.py`, cores 8-15):
  - QuanTest2 (151 families), FAMSA against the no-model default:
    94.8 s against 61.2 s.
  - BAliBASE (218 families), PlaitMSA (local build, see the third round)
    against the no-model default: 89.4 s against 76.5 s.
- Student and teacher on CPU: rerun with the same binary from 09:50 UTC,
  side by side on cores 8-15 (student, all three datasets, 72 minutes) and
  16-23 (teacher on CPU, BAliBASE and HOMSTRAD, 118 minutes), so each ran
  beside one other heavy job. Student 0.897 / 0.625 in 542 s, 0.873 / 0.814
  in 90 s, 0.821 / 0.727 in 3,644 s (QuanTest2 before: 0.812 / 0.714 in
  3,847 s). Teacher on CPU 0.915 / 0.679 in 5,913 s and 0.912 / 0.858 in
  1,180 s. With these, every supalign row of the cohort tables comes from
  the 0.1.1 binary. External student row: OXBench rerun with 0.1.1
  (`extbench.py run --benches ox --rerun`, 83 s; scores unchanged to three
  decimals); SABRE and PREFAB 4 keep the runs of commit `8eb9a0f`, because
  no set there exceeds 64 sequences and model modes align such inputs
  identically in both builds.
- Checks of the 0.1.1 build: 37 unit tests and one command-line test;
  `cargo clippy --release --all-targets` without warnings; random-input
  check, 120 cases in the default and the `--fast` mode, no invalid output;
  byte-identical alignments to the 0.1.0 build in the default mode on the
  789 BAliBASE and HOMSTRAD families, which are aligned as a whole. With
  stored teacher embeddings the two builds agree on all 766 of these families
  with at most 64 sequences and differ on 20 of the 23 larger ones, which
  model modes align as a core plus added sequences.
- Not adopted: full or half votes of core sequences that lack a region
  (`core_absent_vote` 1.0 and 0.5) with the representative core: QuanTest2
  dev SP 0.7873 and 0.7967 against 0.8015.
- Seventh review (Astra, read-only; prompt
  `tasks/reviews/review-prompt-7.txt`, report `codex-review-7.result.txt`):
  no blocker; five major and two minor findings, all applied. The texts now
  say that 0.1.1 does not use input positions but is not strictly invariant
  (ties, order of floating-point sums); they give the residual differences
  and the exact coverage of the shuffled-order checks; they give the size of
  the artifact on all families, on the test split and on the dev split, with
  TC, and name the unmeasured exposure of `--fast` on PREFAB 4; the rows from
  the earlier build are labelled beside every table; `bench/shuffled_run.sh`
  refuses `--emb`; one evidence link and two stale wordings were corrected.

## Fifth round: one more idea and the speed floor (2026-11-16 UTC)

- Second placement pass (prototype, not committed; `add_rounds=2`): after
  the first pass, every added sequence votes again through its nearest
  sequences of the whole input (dipeptide cosine) and the columns that these
  were given. QuanTest2 dev, no model (`bench/try.sh`, labels `r5-*`): first
  pass alone SP 0.8015, TC 0.6990 in 39 s; second pass with 14 neighbours
  0.8004 / 0.6973 in 72 s, with 8 neighbours 0.8004 / 0.7012 in 46 s, with
  24 neighbours 0.7971 / 0.6959 in 113 s. Not adopted; the prototype was
  removed (`git apply -R`), and the build is again the published binary
  (`f9162b275033347d`).
- Speed floor of the teacher mode. Residues in the cohort inputs: BAliBASE
  2,534,983 (218 families, 6,222 sequences), HOMSTRAD 388,519 (571 families,
  2,010 sequences), QuanTest2 25,803,358 (151 families, 151,000 sequences).
  Measured throughput of the teacher encoder on the GPU (ESM-2 650M, half
  precision): 81,000 to 90,000 residues per second, 131,000 with
  `torch.compile` on one family (fourth round). Forward pass alone at
  90,000: 28 s, 4 s and 287 s; at 131,000: 19 s, 3 s and 197 s. Whole runs
  of FAMSA: 65 s, 14 s, 102 s; of Kalign: 26 s, 4 s, 74 s. The teacher mode
  cannot be faster than these tools on QuanTest2 with this encoder on one
  GPU, whatever the aligner does.

## Download site for the model files (2026-11-16 UTC)

This section records the initial private alpha deployment. On 2026-11-26
the model download site opened to anonymous users (see below).

Chef's instruction: no Hugging Face upload for now; serve the model and its
associated files through the Cloudflare tunnel for the first alpha testers;
the GitHub repository stays private. Set up after
`controlcenter/docs/cloudflare-tunnels.md` (private static site: named tunnel
in front of an authenticated Caddy origin on loopback).

| Item | Value |
| --- | --- |
| Project root | this repository on `nelli-gpu` |
| Serving node | `nelli-gpu` |
| Public hostname | `supalign.newlineages.com` |
| Tunnel | `supalign-nelli`, id `9b7109d9-79de-4f3a-8a67-39476f69863c` |
| Tunnel configuration | `~/.cloudflared/supalign-nelli.yml` (from `hosting/supalign-nelli.yml.template`) |
| Origin | Caddy 2.11.7 (`~/.local/lib/supalign/caddy-2.11.7/caddy`), `http://127.0.0.1:8846`, `hosting/Caddyfile` |
| User units | `supalign-origin.service`, `supalign-tunnel.service` (copies of `hosting/*.service`, enabled) |
| Login | Basic authentication, user `alpha`; bcrypt hash in `~/.secrets/supalign-auth.env`, password in `~/.secrets/supalign-download-password.txt` (both mode 600, never printed) |
| Published tree | `work/published/current` -> `work/published/v0.1.1` (scratch disk) |

- Tree (`hosting/build_tree.sh 0.1.1`): `student-esm35.sesp` (133,304,236
  bytes), `student-esm35.sesp.params`, `teacher-esm650.sesp` (2,600,446,644
  bytes), `teacher-head-v2.tar.gz` (`head.json`, `head.pt` of
  `head-v2-drop`), `SHA256SUMS`, `index.html`. The model files are hard links
  to `data/models/`; their SHA-256 values equal those recorded for the timed
  runs. Nothing else of the project is in the tree.
- Password: generated at random by `hosting/set-password.sh --random`, which
  writes the two private files and shows nothing. `hosting/set-password.sh`
  without the option prompts for a new one; restart the origin unit after a
  change.
- Checks before routing (origin on loopback): bound to `127.0.0.1:8846` only;
  anonymous and wrong-password requests get 401 on `/`, `/SHA256SUMS`, the
  settings file, the teacher file and a missing nested path; the right login
  gets 200; responses carry `Cache-Control: private, no-store`.
- Mistake and repair. `cloudflared tunnel route dns supalign-nelli
  supalign.newlineages.com`, the command of the house document, created the
  CNAME for the tunnel named in the machine's default
  `~/.cloudflared/config.yml` (`nelli-notebooks`), not for `supalign-nelli`.
  For about one minute the hostname answered 404 from that tunnel's gateway;
  no content was exposed. Repair: the same command with this site's
  configuration and the tunnel id,
  `cloudflared tunnel --config ~/.cloudflared/supalign-nelli.yml route dns
  --overwrite-dns <id> supalign.newlineages.com`. The record that was
  overwritten was the wrong one created a minute before; the hostname had no
  record earlier. On Chef's instruction the house document was corrected the
  same day (controlcenter commit `e3a54ac`): its DNS step now passes the
  site's configuration and the tunnel id and has the reader compare the
  printed tunnel id, and it states that every site, download and transfer
  sites included, gets its own named tunnel.
- Checks over public HTTPS (`hosting/verify-login.sh`): 401 without login
  and with a wrong password, 200 with the login, on four paths. During the
  first 90 seconds after the repair some requests still got 404 from the old
  route; afterwards 79 of 80 anonymous requests returned 401 and one timed
  out. Downloads through the public address with `bin/fetch_models.sh`
  (password read from the private file): all four files pass
  `sha256sum --check`; the 2.4 GiB teacher file took 41 s; an alignment with
  the downloaded student model equals the reference run; the unpacked head
  equals the source file.
- Not done: the index page was not viewed in a browser (its markup was
  checked for balance and links). The software itself is not on the site.

## Public model downloads (2026-11-26 UTC)

The owner opened the existing download site to anyone with the URL. The
origin serves `work/published/current`, which contains the index, the
checksum manifest, two CPU models, student settings and the GPU teacher head.

After `bash hosting/build_tree.sh 0.1.1`, the updated systemd user unit
was installed and `supalign-origin.service` restarted. Run
`bash hosting/verify-downloads.sh` against public HTTPS or pass
`http://127.0.0.1:8846` to check the local origin. Before the change, the
public check failed with HTTP 401. After deployment, all six paths
returned HTTP 200 at both addresses. Fresh and resumed transfers using
`bash bin/fetch_models.sh head DIRECTORY </dev/null` passed SHA-256 checks.
Streaming the complete 2,600,446,644-byte `teacher-esm650.sesp` over
anonymous HTTPS through `sha256sum` reproduced the published digest.

## Shorter README (2026-11-17 UTC)

Chef found the GitHub page sloppy: Figures 1 and 2 were near copies of
Figures 3 and 4, and the page held too much text. Changes to `README.md`:

- One workflow figure and one design figure (the run with a learned encoder,
  `docs/model/`), side by side. The two figures of the run without a model
  are linked (`docs/flow.svg`, `docs/ontology.svg`).
- One results table (all families of the cohort). The table of the held-out
  split, the two tables of the external benchmarks and the detailed
  discussion stay in `doc/index.md`. `evalsummary.py` now writes only the
  block `results-all` into the README, and `extsummary.py` writes only into
  `doc/index.md`. Both were run afterwards; the tables did not change.
- The sections "Command line", "Build the model files", "Reproduce the
  evaluation", "Repository" and "Provenance" were cut. Their content is in
  this file, in the two `README.md` files under `results/` and in
  `tasks/code-overlap-methods.md`.
- Size: 474 lines and 4,778 words before, 190 lines and about 1,800 words
  after (about 350 of them in the table).
- The plot of accuracy against time now has its key below the three panels
  (`pareto_figure` in `evalsummary.py`; 10.5 by 4.9 inches, before 14.5 by
  4.4), so that panels and text are larger at the width of a GitHub page.
  The notebook was executed again for it (9 s); apart from the figure, the
  caption, the provenance lines and the order of two tied rows in one table,
  its outputs are the same as before.
- Preview: `gh api -X POST /markdown -f mode=markdown -F text=@README.md`
  returned the HTML that GitHub makes from the file; it keeps the `width`
  and `align` attributes of the two side-by-side images. The HTML was opened
  with a GitHub-like stylesheet in headless Chrome (`agent-browser` 0.33.1,
  viewport 1280 px) and the full-page screenshot was read. Page height 6,053
  px; all three images loaded; no table or code block is wider than the
  text column.
- Every link target of the README is a tracked file. The commands of
  "Install and run" were compared with `bin/fetch_models.sh`,
  `supalign/run.sh`, `ml/embed_server.py`, `ml/plm.py` and the content of the
  head archive.
- Review 8 (Astra through the Codex CLI, read-only; prompt
  `tasks/reviews/review-prompt-8.txt`, report `codex-review-8.result.txt`):
  no blocker, five major and four minor findings, all checked against the
  source and applied. Major: (1) the independent external sets were described
  too broadly; the text now says "no reference sequence in common with the
  cohort" and "CATH superfamilies that training could use", and it states
  again that the training data were not filtered against these benchmarks;
  (2) the time ratio to ARIES now names the teacher mode with GPU embeddings;
  (3) the commands assumed `supalign` on `PATH`, so an `export PATH` line was
  added; (4) the GPU example now tells the reader to wait for the server's
  "ready on" line; (5) the semantic overlap is a share of tokens (77 of
  50,304), and the 0.74% noise level of the token measure had no recorded
  source (now in `tasks/code-overlap-methods.md`). Minor: the scoring
  conditions (reference core columns, a failed family scores zero) are back;
  the sentence on the run without a model no longer claims that only two
  steps differ; "with a model" is back in the sentence on the method outside
  the reference library; `supalign/Cargo.toml` named BSD-3-Clause although
  no license has been chosen, so the field was removed.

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
  0.766 for evenly spaced selection. (This comparison was biased: the evenly
  spaced choice profited from the input order; see "Input-order artifact in
  0.1.0 and its removal".)
