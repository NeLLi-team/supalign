"""Flag CATH superfamilies and topologies that are homologous to benchmark sequences.

Every sequence of every ``in.fasta`` under ``data/bench`` is searched against the
CATH S40 domain sequences with MMseqs2. A superfamily with at least one hit is
benchmark-homologous. A topology that contains such a superfamily is flagged
too. The script then flags each kept pair: ``sf_clean`` means neither domain's
superfamily is hit, ``topo_clean`` means neither domain's topology is hit.
Rerun it whenever benchmark sets are added.
"""

import argparse
import hashlib
import logging
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from common import (
    BENCH_DIR,
    DATA_DIR,
    DOMAINS_FASTA,
    DOMAINS_TSV,
    HIT_SUPERFAMILIES_TSV,
    HIT_TOPOLOGIES_TSV,
    PAIR_FLAGS_TSV,
    PAIR_SCORES_TSV,
    PAIRS_SAMPLED_TSV,
    atomic_path,
    configure_logging,
)

logger = logging.getLogger(__name__)

QUERIES_FASTA = DATA_DIR / "bench_queries.fasta"
QUERY_SOURCES_TSV = DATA_DIR / "bench_query_sources.tsv"
HITS_TSV = DATA_DIR / "bench_hits.tsv"
MMSEQS_TMP_DIR = DATA_DIR / "mmseqs_tmp"
HIT_COLUMNS = ("query", "target", "evalue", "bits", "pident")


@dataclass(frozen=True)
class QueryCollection:
    """Deduplicated benchmark sequences and where each first appeared."""

    sequences: dict[str, str]
    sources: dict[str, str]
    n_files: int
    n_total: int


def main() -> int:
    """Search benchmark sequences against CATH, then write flags and tables."""
    args = parse_args()
    configure_logging()
    queries = collect_queries(BENCH_DIR)
    write_queries(queries)
    run_search(args.cores, args.threads)
    domains = pl.read_csv(DOMAINS_TSV, separator="\t")
    hits = read_hits(HITS_TSV, queries.sources)
    write_hit_tables(hits, domains)
    write_pair_flags(domains)
    return 0


def parse_args() -> argparse.Namespace:
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cores", default="0-19", help="taskset core list")
    parser.add_argument("--threads", type=int, default=20)
    return parser.parse_args()


def collect_queries(bench_dir: Path) -> QueryCollection:
    """Read every in.fasta below ``bench_dir`` and deduplicate by sequence."""
    sequences: dict[str, str] = {}
    sources: dict[str, str] = {}
    paths = sorted(bench_dir.rglob("in.fasta"))
    n_total = 0
    for path in paths:
        for header, sequence in read_fasta(path):
            n_total += 1
            query_id = (
                "q" + hashlib.sha1(sequence.encode()).hexdigest()[:16]
            )  # dedupe key, not security
            if query_id not in sequences:
                sequences[query_id] = sequence
                sources[query_id] = f"{path.relative_to(bench_dir)}:{header}"
    logger.info(
        "%d in.fasta files, %d sequences, %d unique",
        len(paths),
        n_total,
        len(sequences),
    )
    return QueryCollection(sequences, sources, len(paths), n_total)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Return (header, upper-case letters-only sequence) records; skip empty ones."""
    records = []
    header = None
    chunks: list[str] = []
    for line in [*path.read_text(encoding="utf-8").splitlines(), ">"]:
        if not line.startswith(">"):
            chunks.append(line.strip())
            continue
        sequence = "".join(c for c in "".join(chunks).upper() if c.isalpha())
        if header is not None and sequence:
            records.append((header, sequence))
        header, chunks = line[1:].strip(), []
    return records


def write_queries(queries: QueryCollection) -> None:
    """Write the query FASTA and the query-to-source table."""
    with atomic_path(QUERIES_FASTA) as tmp_path:
        tmp_path.write_text(
            "".join(f">{q}\n{s}\n" for q, s in queries.sequences.items()),
            encoding="ascii",
        )
    with atomic_path(QUERY_SOURCES_TSV) as tmp_path:
        tmp_path.write_text(
            "query\tsource\n"
            + "".join(f"{q}\t{s}\n" for q, s in queries.sources.items()),
            encoding="utf-8",
        )


def run_search(cores: str, threads: int) -> None:
    """Run mmseqs easy-search of the queries against the CATH domains."""
    MMSEQS_TMP_DIR.mkdir(exist_ok=True)
    with atomic_path(HITS_TSV) as tmp_path:
        command = [
            "taskset", "-c", cores,
            "mmseqs", "easy-search",
            str(QUERIES_FASTA), str(DOMAINS_FASTA), str(tmp_path), str(MMSEQS_TMP_DIR),
            "-s", "7.5", "-e", "0.1", "--max-seqs", "1000",
            "--threads", str(threads),
            "--format-output", ",".join(HIT_COLUMNS),
        ]  # fmt: skip
        start = time.monotonic()
        subprocess.run(command, check=True)
        logger.info("mmseqs easy-search wall time %.1f s", time.monotonic() - start)


def read_hits(path: Path, sources: dict[str, str]) -> pl.DataFrame:
    """Read the hit table and attach each query's source label."""
    hits = pl.read_csv(
        path,
        separator="\t",
        has_header=False,
        new_columns=list(HIT_COLUMNS),
        schema_overrides={"evalue": pl.Float64},
    )
    source_frame = pl.DataFrame(
        {"query": list(sources), "example_query": list(sources.values())}
    )
    return hits.join(source_frame, on="query", how="left")


def write_hit_tables(hits: pl.DataFrame, domains: pl.DataFrame) -> None:
    """Write the benchmark-homologous superfamily and topology tables."""
    joined = hits.join(
        domains.select("domain_id", "cath_topology", "cath_superfamily"),
        left_on="target",
        right_on="domain_id",
    ).sort("evalue", "bits", descending=[False, True])
    by_superfamily = (
        joined.group_by("cath_superfamily")
        .agg(
            pl.col("target").n_unique().alias("n_hit_domains"),
            pl.col("evalue").first().alias("best_evalue"),
            pl.col("example_query").first(),
        )
        .sort("cath_superfamily")
        .rename({"cath_superfamily": "superfamily"})
    )
    by_topology = (
        joined.group_by("cath_topology")
        .agg(
            pl.col("cath_superfamily").n_unique().alias("n_hit_superfamilies"),
            pl.col("target").n_unique().alias("n_hit_domains"),
            pl.col("evalue").first().alias("best_evalue"),
            pl.col("example_query").first(),
        )
        .sort("cath_topology")
        .rename({"cath_topology": "topology"})
    )
    by_superfamily.write_csv(HIT_SUPERFAMILIES_TSV, separator="\t")
    by_topology.write_csv(HIT_TOPOLOGIES_TSV, separator="\t")
    logger.info(
        "%d hit superfamilies, %d hit topologies",
        by_superfamily.height,
        by_topology.height,
    )


def write_pair_flags(domains: pl.DataFrame) -> None:
    """Write ``sf_clean`` and ``topo_clean`` for every kept pair."""
    hit_superfamilies = set(
        pl.read_csv(HIT_SUPERFAMILIES_TSV, separator="\t")["superfamily"]
    )
    hit_topologies = set(pl.read_csv(HIT_TOPOLOGIES_TSV, separator="\t")["topology"])
    kept = pl.read_csv(PAIR_SCORES_TSV, separator="\t").filter(pl.col("kept") == 1)
    pairs = pl.read_csv(PAIRS_SAMPLED_TSV, separator="\t").join(
        kept.select("pair_id"), on="pair_id"
    )
    for side in ("1", "2"):
        pairs = pairs.join(
            domains.select(
                pl.col("domain_id").alias(f"id{side}"),
                pl.col("cath_superfamily").alias(f"sf{side}"),
                pl.col("cath_topology").alias(f"topology{side}"),
            ),
            on=f"id{side}",
        )
    flags = pairs.select(
        "pair_id",
        (
            ~pl.col("sf1").is_in(hit_superfamilies)
            & ~pl.col("sf2").is_in(hit_superfamilies)
        )
        .cast(pl.Int8)
        .alias("sf_clean"),
        (
            ~pl.col("topology1").is_in(hit_topologies)
            & ~pl.col("topology2").is_in(hit_topologies)
        )
        .cast(pl.Int8)
        .alias("topo_clean"),
    ).sort("pair_id")
    with atomic_path(PAIR_FLAGS_TSV) as tmp_path:
        flags.write_csv(tmp_path, separator="\t")
    logger.info(
        "%d pairs, %d sf_clean, %d topo_clean",
        flags.height,
        flags["sf_clean"].sum(),
        flags["topo_clean"].sum(),
    )


if __name__ == "__main__":
    raise SystemExit(main())
