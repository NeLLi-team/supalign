"""Check stored alignments against a fresh TMalign run on random kept pairs.

For each sampled pair, the aligned (residue, residue, close-flag) triples
rebuilt from ``ali`` and the domain sequences must equal the triples printed
by TMalign, and the stored TM-scores must match the printed ones.
"""

import argparse
import gzip
import json
import logging
import subprocess
from pathlib import Path

import numpy as np

from common import CA_PDB_DIR, DOMAINS_FASTA, PAIRS_JSONL, configure_logging

logger = logging.getLogger(__name__)

Triple = tuple[str, str, int]


def main() -> int:
    """Verify ``--n`` random kept pairs; exit 1 on any mismatch."""
    args = parse_args()
    configure_logging()
    with gzip.open(PAIRS_JSONL, "rt") as handle:
        lines = handle.read().splitlines()
    rng = np.random.default_rng(args.seed)
    chosen = rng.choice(len(lines), args.n, replace=False).tolist()
    lookup = read_fasta(DOMAINS_FASTA)
    n_bad = 0
    for k in sorted(chosen):
        record = json.loads(lines[k])
        n_bad += not check_pair(record, lookup)
    logger.info("%d of %d pairs reproduce TMalign output", args.n - n_bad, args.n)
    return int(n_bad > 0)


def parse_args() -> argparse.Namespace:
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=20)
    parser.add_argument("--seed", type=int, default=1)
    return parser.parse_args()


def read_fasta(path: Path) -> dict[str, str]:
    """Read a one-line-per-sequence FASTA into a dict."""
    lines = path.read_text(encoding="ascii").splitlines()
    return {head[1:]: seq for head, seq in zip(lines[::2], lines[1::2], strict=True)}


def check_pair(record: dict, sequences: dict[str, str]) -> bool:
    """Re-run TMalign for one record and compare triples and scores."""
    stdout = subprocess.run(
        [
            "TMalign",
            str(CA_PDB_DIR / f"{record['id1']}.pdb"),
            str(CA_PDB_DIR / f"{record['id2']}.pdb"),
        ],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    lines = stdout.splitlines()
    start = next(n for n, line in enumerate(lines) if line.startswith('(":"'))
    printed = printed_triples(*lines[start + 1 : start + 4])
    ali = record["ali"]
    stored = [
        (sequences[record["id1"]][i], sequences[record["id2"]][j], c)
        for i, j, c in zip(ali["i"], ali["j"], ali["close"], strict=True)
    ]
    scores_ok = f"{record['tm1']:.5f}" in stdout and f"{record['tm2']:.5f}" in stdout
    is_ok = printed == stored and scores_ok
    logger.info(
        "%s: %d aligned, triples %s, scores %s",
        record["pair_id"],
        len(stored),
        "match" if printed == stored else "DIFFER",
        "match" if scores_ok else "DIFFER",
    )
    return is_ok


def printed_triples(row1: str, markers: str, row2: str) -> list[Triple]:
    """Return (residue1, residue2, close) for each aligned column."""
    markers = markers.ljust(len(row1))
    return [
        (a, b, int(m == ":"))
        for a, m, b in zip(row1, markers, row2, strict=True)
        if a != "-" and b != "-"
    ]


if __name__ == "__main__":
    raise SystemExit(main())
