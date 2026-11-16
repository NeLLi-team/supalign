"""Build a benchmark-clean Swiss-Prot corpus for model distillation.

Steps: filter Swiss-Prot by length and alphabet, cluster at 50% identity with
MMseqs2 easy-linclust, search every benchmark sequence against the cluster
representatives and drop each representative that has a hit. Rerunnable: every
output is written to a temporary name and renamed on success.
"""

import argparse
import gzip
import hashlib
import json
import logging
import subprocess
import time
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from common import BENCH_DIR, PROJECT_DIR, atomic_path, configure_logging

logger = logging.getLogger(__name__)

CORPUS_DIR = PROJECT_DIR / "data" / "train" / "corpus"
SPROT_GZ = CORPUS_DIR / "raw" / "uniprot_sprot.fasta.gz"
WORK_DIR = CORPUS_DIR / "work"
FILTERED_FASTA = WORK_DIR / "sprot_filtered.fasta"
REPS_FASTA = WORK_DIR / "sprot_rep_seq.fasta"
BENCH_FASTA = WORK_DIR / "bench_queries.fasta"
HITS_TSV = WORK_DIR / "bench_vs_reps_hits.tsv"
CLEAN_FASTA = CORPUS_DIR / "sprot_clean.fasta"
REMOVED_TSV = CORPUS_DIR / "sprot_removed.tsv"
COUNTS_JSON = CORPUS_DIR / "counts.json"

MIN_LENGTH = 40
MAX_LENGTH = 1000
ALLOWED_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYX")
HIT_COLUMNS = ("query", "target", "evalue")


@dataclass(frozen=True)
class Runtime:
    """Resource settings for the MMseqs2 calls."""

    cores: str
    threads: int


def main() -> int:
    """Run the full corpus build."""
    args = parse_args()
    configure_logging()
    runtime = Runtime(args.cores, args.threads)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    counts: dict[str, float] = {}

    counts["downloaded"], counts["filtered"] = filter_sprot()
    counts["cluster_wall_s"] = run_linclust(runtime)
    counts["clustered"] = count_records(REPS_FASTA)

    counts["benchmark_queries"] = write_benchmark_queries()
    counts["search_wall_s"] = run_search(runtime)
    removed = write_removed_table()
    counts["removed"] = removed.height

    counts.update(write_clean_fasta(set(removed["accession"])))
    COUNTS_JSON.write_text(json.dumps(counts, indent=2) + "\n", encoding="utf-8")
    logger.info("counts: %s", counts)
    return 0


def parse_args() -> argparse.Namespace:
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cores", default="0-15", help="taskset core list")
    parser.add_argument("--threads", type=int, default=16)
    return parser.parse_args()


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    """Yield (header without '>', upper-case sequence) from a FASTA, gzip or plain."""
    opener = gzip.open if path.suffix == ".gz" else open
    header = None
    chunks: list[str] = []
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                header, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks).upper()


def count_records(path: Path) -> int:
    """Count FASTA records."""
    return sum(1 for _ in read_fasta(path))


def accession_of(header: str) -> str:
    """Return the UniProt accession from ``sp|ACC|NAME ...``."""
    if "|" not in header:
        return header.split(maxsplit=1)[0]
    _, _, rest = header.partition("|")
    return rest.partition("|")[0]


def is_kept(sequence: str) -> bool:
    """Tell whether the sequence has an allowed length and alphabet."""
    return (
        MIN_LENGTH <= len(sequence) <= MAX_LENGTH and set(sequence) <= ALLOWED_RESIDUES
    )


def filter_sprot() -> tuple[int, int]:
    """Write the filtered FASTA with accession-only headers; return (total, kept)."""
    total = kept = 0
    with (
        atomic_path(FILTERED_FASTA) as tmp_path,
        tmp_path.open("w", encoding="ascii") as out,
    ):
        for header, sequence in read_fasta(SPROT_GZ):
            total += 1
            if is_kept(sequence):
                kept += 1
                out.write(f">{accession_of(header)}\n{sequence}\n")
    logger.info("Swiss-Prot records %d, kept %d", total, kept)
    return total, kept


def run_timed(command: list[str]) -> float:
    """Run a command and return its wall time in seconds."""
    logger.info("running: %s", " ".join(command))
    start = time.monotonic()
    subprocess.run(command, check=True)
    return time.monotonic() - start


def run_linclust(runtime: Runtime) -> float:
    """Cluster the filtered FASTA and keep the representative FASTA."""
    prefix = WORK_DIR / "linclust"
    command = [
        "taskset", "-c", runtime.cores,
        "mmseqs", "easy-linclust", str(FILTERED_FASTA), str(prefix),
        str(WORK_DIR / "tmp_linclust"),
        "--min-seq-id", "0.5", "-c", "0.8", "--cov-mode", "1",
        "--threads", str(runtime.threads),
    ]  # fmt: skip
    wall_s = run_timed(command)
    prefix.with_name("linclust_rep_seq.fasta").replace(REPS_FASTA)
    return wall_s


def write_benchmark_queries() -> int:
    """Collect and deduplicate every benchmark sequence; return how many are unique."""
    sequences: dict[str, str] = {}
    sources: dict[str, str] = {}
    for path in sorted(BENCH_DIR.rglob("in.fasta")):
        for header, sequence in read_fasta(path):
            letters = "".join(c for c in sequence if c.isalpha())
            if not letters:
                continue
            query_id = (
                "q" + hashlib.sha1(letters.encode()).hexdigest()[:16]
            )  # dedupe key
            if query_id not in sequences:
                sequences[query_id] = letters
                sources[query_id] = f"{path.relative_to(BENCH_DIR)}:{header}"
    with atomic_path(BENCH_FASTA) as tmp_path:
        tmp_path.write_text(
            "".join(f">{q}\n{s}\n" for q, s in sequences.items()), encoding="ascii"
        )
    pl.DataFrame(
        {"query": list(sources), "example_query": list(sources.values())}
    ).write_csv(WORK_DIR / "bench_query_sources.tsv", separator="\t")
    logger.info("%d unique benchmark sequences", len(sequences))
    return len(sequences)


def run_search(runtime: Runtime) -> float:
    """Search benchmark queries against the representatives."""
    with atomic_path(HITS_TSV) as tmp_path:
        command = [
            "taskset", "-c", runtime.cores,
            "mmseqs", "easy-search", str(BENCH_FASTA), str(REPS_FASTA),
            str(tmp_path), str(WORK_DIR / "tmp_search"),
            "-s", "7.5", "-e", "0.01", "--max-seqs", "4000",
            "--threads", str(runtime.threads),
            "--format-output", ",".join(HIT_COLUMNS),
        ]  # fmt: skip
        return run_timed(command)


def write_removed_table() -> pl.DataFrame:
    """Write one row per hit representative: best e-value and an example query."""
    hits = pl.read_csv(
        HITS_TSV,
        separator="\t",
        has_header=False,
        new_columns=list(HIT_COLUMNS),
        schema_overrides={"evalue": pl.Float64},
    )
    sources = pl.read_csv(WORK_DIR / "bench_query_sources.tsv", separator="\t")
    removed = (
        hits.sort("evalue")
        .group_by("target", maintain_order=True)
        .agg(pl.col("evalue").first().alias("best_evalue"), pl.col("query").first())
        .join(sources, on="query")
        .select(pl.col("target").alias("accession"), "best_evalue", "example_query")
        .sort("accession")
    )
    with atomic_path(REMOVED_TSV) as tmp_path:
        removed.write_csv(tmp_path, separator="\t")
    return removed


def write_clean_fasta(removed_accessions: set[str]) -> dict[str, float]:
    """Write representatives without benchmark hits; return size statistics."""
    lengths: list[int] = []
    with (
        atomic_path(CLEAN_FASTA) as tmp_path,
        tmp_path.open("w", encoding="ascii") as out,
    ):
        for header, sequence in read_fasta(REPS_FASTA):
            accession = accession_of(header)
            if accession in removed_accessions:
                continue
            lengths.append(len(sequence))
            out.write(f">{accession}\n{sequence}\n")
    q1, median, q3 = np.percentile(lengths, [25, 50, 75])
    return {
        "final": len(lengths),
        "final_residues": int(sum(lengths)),
        "length_min": min(lengths),
        "length_q1": float(q1),
        "length_median": float(median),
        "length_q3": float(q3),
        "length_max": max(lengths),
    }


if __name__ == "__main__":
    raise SystemExit(main())
