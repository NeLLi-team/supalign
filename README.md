# supabiocode

`supalign` is a protein multiple sequence aligner. It scores residue pairs with
a learned encoder trained on structural alignments and feeds those scores into
a posterior-consistency pipeline. One Rust binary does everything, on CPU:
it runs the encoder, computes pair posteriors, and builds the alignment.

RESULTS_PLACEHOLDER

## Build

Requirements: Rust 1.82 or later and an x86-64 CPU with AVX2 and FMA.

```bash
cd supalign
cargo build --release      # binary: supalign/target/release/supalign
cargo test --release       # 21 tests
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
supalign in.fasta out.afa --threads 8 --fast          # smaller core for large families

# distilled student on CPU
supalign in.fasta out.afa --threads 8 --model data/models/student-esm35.sesp

# teacher on CPU: most accurate, about 2 ms per residue at 8 threads
supalign in.fasta out.afa --threads 8 --model data/models/teacher-esm650.sesp

# teacher on a GPU, for large inputs: start the server once, then align
pixi run -e ml python ml/embed_server.py --head data/train/models/head-v2-drop --socket /tmp/supalign.sock &
python ml/embed_client.py /tmp/supalign.sock in.fasta in.semb
supalign in.fasta out.afa --threads 8 --emb in.semb
```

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

## Repository

| Path | Contents |
| --- | --- |
| `supalign/` | The aligner (Rust) |
| `ml/` | Teacher head training, student distillation, weight export, GPU embedding server |
| `train/` | CATH structural-pair and Swiss-Prot corpus pipelines |
| `bench/` | Scorer, cohort runner, pair-model calibration |
| `results/` | Evaluation driver and lab notebook |
| `doc/` | Design and survey |
