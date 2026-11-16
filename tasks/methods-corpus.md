# Methods: Swiss-Prot distillation corpus

Release: UniProtKB/Swiss-Prot 2026_04 (04-Nov-2026), downloaded 2026-11-15.
Input sha256 `ee99d69f61547d4730fb5e3f71fa574447fbf51f7e841704a3b0f18b98321ac5` (93867502 bytes); see `data/train/corpus/raw/README.md`.
Tools: MMseqs2 18.8cc5c (pixi env `default`), Python 3.12, polars, numpy.

## Commands

```bash
# from the project root
# download (URLs and checksums in data/train/corpus/raw/README.md)
curl -sSfLO https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz   # into data/train/corpus/raw/
pixi run -e default python train/build_sprot_corpus.py   # --cores 0-15 --threads 16 by default
```

The script runs, in order:

1. Filter: length 40 to 1000, residues only in the 20 standard amino acids plus X. Headers reduced to the accession.
2. `taskset -c 0-15 mmseqs easy-linclust sprot_filtered.fasta linclust tmp --min-seq-id 0.5 -c 0.8 --cov-mode 1 --threads 16`; representatives kept.
3. Benchmark queries: every `in.fasta` under `data/bench/` (940 files), non-letters removed, deduplicated by sequence.
4. `taskset -c 0-15 mmseqs easy-search bench_queries.fasta reps.fasta hits.tsv tmp -s 7.5 -e 0.01 --max-seqs 4000 --threads 16 --format-output query,target,evalue`. Every representative with at least one hit is removed.

## Counts

| Stage | Sequences |
| --- | --- |
| Downloaded (Swiss-Prot) | 576073 |
| After length/alphabet filter | 546623 |
| After 50% clustering (representatives) | 149455 |
| Unique benchmark query sequences | 155464 |
| Removed as benchmark homologs | 44813 |
| Final sequences | 104642 |

Final total residues: 33391967.
Final length quartiles: min 40, Q1 162, median 275, Q3 424, max 1000.

## Wall times

Clustering (easy-linclust): 6.2 s. Search (easy-search): 703.7 s. Both pinned to cores 0-15.

## Outputs (in data/train/corpus/)

- `sprot_clean.fasta` sha256 `235883b2f7b90ebddaa785afb9dde8d42feb3ca2df3eec46ec9d41d07bbde1dd`
- `sprot_removed.tsv` (accession, best_evalue, example_query as `<in.fasta path>:<header>`) sha256 `9fe92be349a9d90edbb312c9209e5bdf029d8b253706c69499eafe2913faf6fa`
- `counts.json`, `build.log`, `work/` (intermediates, mmseqs outputs)

## Notes

The search covers only the queries as written; no reverse (benchmark-to-corpus) filtering beyond this and no structure-based check.
