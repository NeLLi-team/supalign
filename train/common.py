"""Shared paths and small helpers for the training-data scripts."""

import logging
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_DIR / "data" / "train"
RAW_DIR = DATA_DIR / "raw"

DOMAINS_FASTA = DATA_DIR / "domains.fasta"
DOMAINS_TSV = DATA_DIR / "domains.tsv"
CA_COORDS_NPZ = DATA_DIR / "ca_coords.npz"
CA_PDB_DIR = DATA_DIR / "ca_pdb"
PAIRS_SAMPLED_TSV = DATA_DIR / "pairs_sampled.tsv"
PAIRS_JSONL = DATA_DIR / "pairs.jsonl.gz"
PAIR_SCORES_TSV = DATA_DIR / "pair_scores.tsv.gz"
PAIR_FLAGS_TSV = DATA_DIR / "pair_flags.tsv"
HIT_SUPERFAMILIES_TSV = DATA_DIR / "benchmark_hit_superfamilies.tsv"
HIT_TOPOLOGIES_TSV = DATA_DIR / "benchmark_hit_topologies.tsv"

BENCH_DIR = PROJECT_DIR / "data" / "bench"

SAMPLING_SEED = 20261115
TM_KEEP_THRESHOLD = 0.5


def configure_logging() -> None:
    """Log timestamped INFO messages to stderr."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )


@contextmanager
def atomic_path(path: Path) -> Iterator[Path]:
    """Yield a temporary sibling of ``path`` and rename it into place on success."""
    tmp_path = path.with_name(path.name + ".tmp")
    tmp_path.unlink(missing_ok=True)
    yield tmp_path
    tmp_path.replace(path)
