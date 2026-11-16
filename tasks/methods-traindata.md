# Methods: structural-alignment training data from CATH S40

All numbers below were measured in this session (2026-11-15). Code is in `train/`. Data is in `data/train/` (scratch disk). Run every command from the project root.

## Source and versions

- CATH v4.3.0 (release date 2019-09-11). No SCOPe fallback was needed.
- S40 domain PDB set: `https://download.cathdb.info/cath/releases/all-releases/v4_3_0/non-redundant-data-sets/cath-dataset-nonredundant-S40-v4_3_0.pdb.tgz`, 772602413 bytes, sha256 `d143321209a6524f10a6d78f2aeca686ecda9585a4a8449d04920e4acda04be6`, downloaded 2026-11-15T21:09:47Z.
- Domain list: `https://download.cathdb.info/cath/releases/all-releases/v4_3_0/cath-classification-data/cath-domain-list-v4_3_0.txt`, 37121458 bytes, sha256 `39ba309f1ce007bebb3c0b1338b97f31c4638f0fce012a10acf8ef21ad5c607e`, downloaded 2026-11-15T21:09:51Z.
- The same facts are in `data/train/raw/README.md`. The archive holds 31885 PDB files (ATOM records only). It was only extracted (`tarfile` with `filter="data"`), never executed.
- Tools (pixi env `default`): TMalign 20240303, MMseqs2 18.8cc5c, Python 3.12.16, numpy 2.5.4, polars 2.1.0.

## Commands

```bash
pixi run -e default python train/download_cath.py        # download, sha256, extract
pixi run -e default python train/parse_domains.py        # FASTA, TSV, npz, CA-only PDBs
pixi run -e default python train/sample_pairs.py         # seed 20261115
taskset -c 0-19 pixi run -e default python train/run_tmalign.py --workers 20
pixi run -e default python train/flag_benchmark_homologs.py   # mmseqs pinned inside (taskset -c 0-19, 20 threads)
taskset -c 0-19 pixi run -e default python train/verify_pairs.py   # 20 random kept pairs
pixi run -e default python train/summarize.py            # writes data/train/summary.md
uvx --with numpy --with polars pytest -q train/tests     # parser unit tests (2 pass)
```

All scripts skip finished work and write outputs to a `.tmp` name, then rename. `run_tmalign.py` works in chunks of 500 pairs and resumes at the first missing chunk (`data/train/tm_chunks/`). Core pinning: all heavy work ran on cores 0-19 only. No GPU.

The mmseqs call inside `flag_benchmark_homologs.py` is:

```bash
taskset -c 0-19 mmseqs easy-search data/train/bench_queries.fasta data/train/domains.fasta \
  <out.tmp> data/train/mmseqs_tmp -s 7.5 -e 0.1 --max-seqs 1000 --threads 20 \
  --format-output query,target,evalue,bits,pident
```

## Parsing rules (`train/parse_domains.py`)

- One CA atom per residue, keyed by (chain, residue number, insertion code). The first altloc wins; later duplicates are dropped.
- Residues are in file order. Three-letter codes map to the 20 standard one-letter codes. Anything else (UNK, SEC, PYL, ASX) becomes `X`.
- Skip domains with fewer than 30 or more than 900 residues: 210 domains. No domain lacked a CATH classification.
- Chain breaks are kept, not skipped. CATH domains can be discontinuous, and the sequence is the concatenation of the CA residues. `n_breaks` in `domains.tsv` counts consecutive CA pairs more than 4.5 A apart or on different chains. 14895 of 31675 domains have at least one break. A consumer that needs gap-free segments must filter on `n_breaks`.
- Class 6 ("special") domains are kept (690 domains).
- TMalign reads CA-only PDB files that the script writes (`data/train/ca_pdb/<id>.pdb`, sequential numbering, residue names regenerated from the one-letter sequence, `X` as UNK). The sequence TMalign prints therefore equals `domains.fasta` by construction, and `run_tmalign.py` checks this for every aligned column.

Outputs: `domains.fasta`, `domains.tsv` (domain_id, cath_class, cath_architecture `C.A`, cath_topology `C.A.T`, cath_superfamily `C.A.T.H`, length, n_breaks), `ca_coords.npz` (`ids`, `offsets`, `coords` float32 (N,3); domain k owns `coords[offsets[k]:offsets[k+1]]`).

## Pair sampling (`train/sample_pairs.py`)

Seed 20261115 (`numpy.random.default_rng`). Domains and groups are processed in sorted order, so the result is deterministic (two runs gave the same md5, `4c67864f...`).

- (a) Per superfamily: all pairs if n(n-1)/2 is at most 200, else 200 random distinct pairs.
- (b) Per topology with at least 2 superfamilies: up to 40 random distinct pairs of domains from different superfamilies. All cross pairs are taken when there are 40 or fewer.
- Pair id is `<id1>_<id2>` with id1 < id2. Output: `pairs_sampled.tsv`.

## TMalign (`train/run_tmalign.py`)

`TMalign <ca_pdb1> <ca_pdb2>` with default options, structure 1 = id1. Parsed: both TM-scores (TM1 normalised by len1, TM2 by len2), aligned length, RMSD, Seq_ID (identity over aligned positions, as printed), and the three alignment rows. A pair is kept when max(TM1, TM2) >= 0.5. No TMalign run failed.

`data/train/pairs.jsonl.gz`: one JSON object per kept pair with keys `pair_id, id1, id2, kind, cath1, cath2` (superfamily codes `C.A.T.H`; the topology is the first three fields), `len1, len2, tm1, tm2, rmsd, seqid, aligned_len` and `ali = {"i": [...], "j": [...], "close": [...]}`. `i` and `j` are 0-based indices into the two domain sequences. `close` is 1 where TMalign printed ":" (CA distance below 5 A) and 0 where it printed ".". `pair_scores.tsv.gz` holds the scores of all sampled pairs, kept or not.

Checks: `run_tmalign.py` raises on any column where the printed residue differs from the sequence, and on a count mismatch with the "Aligned length" header (no raise occurred). `verify_pairs.py` re-ran TMalign on 20 random kept pairs (seed 1) and compared the (residue, residue, close) triples rebuilt from `ali` with the printed ones, and the stored TM-scores with the printed ones: 20 of 20 match.

## Benchmark-homolog flags (`train/flag_benchmark_homologs.py`)

- Queries: every `in.fasta` found recursively under `data/bench/` (940 files: BAliBASE 218, HOMSTRAD 571, QuanTest2 151): 159232 sequences, 155464 unique after deduplication on the exact sequence (upper case, letters only). The script recounts at each run, so new benchmark sets are included on a rerun. `bench_query_sources.tsv` maps query ids to `file:header` of the first occurrence.
- Search against `domains.fasta` with the mmseqs command above: 1471352 hits.
- A superfamily is benchmark-homologous if any of its S40 domains has a hit. A topology is flagged if it contains such a superfamily. `benchmark_hit_superfamilies.tsv`: superfamily, n_hit_domains, best_evalue, example_query. `benchmark_hit_topologies.tsv`: topology, n_hit_superfamilies, n_hit_domains, best_evalue, example_query.
- `pair_flags.tsv`: one row per kept pair. `sf_clean` = neither domain's superfamily is hit. `topo_clean` = neither domain's topology is flagged. `topo_clean` implies `sf_clean`.
- The e-value cut of 0.1 is permissive on purpose, so the flags err toward excluding. Only superfamilies with an S40 member that matches count; a benchmark family whose CATH superfamily has no S40 hit is not flagged.

## Summary

Wall time (measured): TMalign step 274.9 s for 92587 pairs (20 workers, cores 0-19; 4 min 36 s including start-up and merge). mmseqs easy-search 264.7 s (155464 queries, 31675 targets, 20 threads).

| quantity | value |
| --- | --- |
| domains in archive / parsed | 31885 / 31675 |
| superfamilies | 6453 |
| topologies | 1464 |
| architectures | 41 |
| superfamily pairs sampled / kept | 81015 / 72505 |
| topology pairs sampled / kept | 11572 / 4223 |
| all pairs sampled / kept | 92587 / 76728 (82.9 %) |
| benchmark-homologous superfamilies | 1869 of 6453 |
| benchmark-homologous topologies | 794 of 1464 |

Sequence identity of kept pairs (aligned positions), deciles (n = 76728):

| p0 | p10 | p20 | p30 | p40 | p50 | p60 | p70 | p80 | p90 | p100 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.000 | 0.082 | 0.103 | 0.121 | 0.139 | 0.159 | 0.181 | 0.207 | 0.241 | 0.293 | 1.000 |

max(TM1, TM2) of kept pairs, deciles:

| p0 | p10 | p20 | p30 | p40 | p50 | p60 | p70 | p80 | p90 | p100 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.500 | 0.554 | 0.598 | 0.636 | 0.670 | 0.702 | 0.735 | 0.770 | 0.808 | 0.855 | 1.000 |

max(TM1, TM2) of all 92587 sampled pairs, deciles:

| p0 | p10 | p20 | p30 | p40 | p50 | p60 | p70 | p80 | p90 | p100 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.172 | 0.439 | 0.520 | 0.579 | 0.627 | 0.669 | 0.708 | 0.747 | 0.792 | 0.844 | 1.000 |

Kept pairs and aligned residue pairs per group ("close" = marked ":"):

| group | pairs | fraction of kept | aligned residue pairs | close (<5 A) |
| --- | --- | --- | --- | --- |
| all kept | 76728 | 1.000 | 10123587 | 9221019 |
| superfamily kind | 72505 | 0.945 | 9629942 | 8804182 |
| topology kind | 4223 | 0.055 | 493645 | 416837 |
| sf_clean | 6213 | 0.081 | 569809 | 535170 |
| topo_clean | 1726 | 0.022 | 171869 | 159907 |
| sf_clean and superfamily kind | 5622 | 0.073 | 519474 | 491414 |
| topo_clean and topology kind | 278 | 0.004 | 23705 | 20616 |

## Caveats

- Only 8.1 % of kept pairs are `sf_clean` and 2.2 % are `topo_clean`: the benchmark sets cover 29 % of CATH superfamilies and 54 % of topologies by this search. Use `sf_clean` for a leak-free subset and `topo_clean` for a stricter one. The topology-kind pairs mostly fall in flagged topologies, so the strict subset is nearly all superfamily-kind.
- The pair sample is capped per superfamily (200) and per topology (40), so large superfamilies are under-represented relative to their size.
- 92 kept pairs have identity above 0.9 (measured). The shortest of them align 29, 33 and 34 residues. Filter on `aligned_len` or `seqid` if you do not want them.
- Cross-superfamily topology pairs were kept only when TM-score >= 0.5, which removes 63 % of them.
- Numbers in the summary come from `train/summarize.py` (`data/train/summary.md`).
