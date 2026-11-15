"""Run TMalign on every sampled pair and keep pairs with max(TM1, TM2) >= 0.5.

Pairs are processed in chunks by a pool of worker processes. Each chunk writes
its own files, so an interrupted run resumes at the first missing chunk. The
chunks are merged into ``pairs.jsonl.gz`` and ``pair_scores.tsv.gz``. Start it
under ``taskset -c 0-19`` so the workers inherit the core pinning.
"""

import argparse
import gzip
import json
import logging
import re
import subprocess
import time
from collections.abc import Iterator
from dataclasses import dataclass
from multiprocessing import Pool
from pathlib import Path

import polars as pl

from common import (
    CA_PDB_DIR,
    DATA_DIR,
    DOMAINS_FASTA,
    DOMAINS_TSV,
    PAIR_SCORES_TSV,
    PAIRS_JSONL,
    PAIRS_SAMPLED_TSV,
    TM_KEEP_THRESHOLD,
    atomic_path,
    configure_logging,
)

logger = logging.getLogger(__name__)

CHUNK_DIR = DATA_DIR / "tm_chunks"
CHUNK_SIZE = 500
TMALIGN_TIMEOUT_S = 300
SCORE_COLUMNS = "pair_id\tkind\ttm1\ttm2\taligned_len\trmsd\tseqid\tkept"

_SUMMARY_RE = re.compile(
    r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+), "
    r"Seq_ID=n_identical/n_aligned=\s*([\d.]+)"
)
_TM_RE = re.compile(r"TM-score=\s*([\d.]+) \(normalized by length of Structure_([12])")

_sequences: dict[str, str] = {}
_superfamilies: dict[str, str] = {}


@dataclass(frozen=True)
class PairTask:
    """One sampled pair."""

    pair_id: str
    id1: str
    id2: str
    kind: str


@dataclass(frozen=True)
class TmAlignment:
    """Parsed TMalign result for one ordered pair."""

    tm1: float
    tm2: float
    rmsd: float
    seqid: float
    aligned_len: int
    index1: list[int]
    index2: list[int]
    close: list[int]


class TmAlignParseError(ValueError):
    """TMalign output does not match the expected layout or the sequences."""


def main() -> int:
    """Run all chunks (resuming), then merge them."""
    args = parse_args()
    configure_logging()
    sequences = read_fasta(DOMAINS_FASTA)
    domains = pl.read_csv(DOMAINS_TSV, separator="\t")
    superfamilies = dict(
        zip(domains["domain_id"], domains["cath_superfamily"], strict=True)
    )
    tasks = [PairTask(*row) for row in read_tasks()]
    chunks = [tasks[k : k + CHUNK_SIZE] for k in range(0, len(tasks), CHUNK_SIZE)]
    CHUNK_DIR.mkdir(exist_ok=True)
    pending = [(k, chunk) for k, chunk in enumerate(chunks) if not chunk_done(k)]
    logger.info(
        "%d pairs, %d chunks, %d pending", len(tasks), len(chunks), len(pending)
    )
    start = time.monotonic()
    with Pool(
        args.workers, initializer=init_worker, initargs=(sequences, superfamilies)
    ) as pool:
        for done, k in enumerate(pool.imap_unordered(run_chunk, pending), start=1):
            logger.info("chunk %d done (%d/%d)", k, done, len(pending))
    logger.info("TMalign wall time %.1f s", time.monotonic() - start)
    merge_chunks(len(chunks))
    return 0


def parse_args() -> argparse.Namespace:
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=20)
    return parser.parse_args()


def read_tasks() -> Iterator[tuple[str, str, str, str]]:
    """Yield (pair_id, id1, id2, kind) rows of the sampled pairs."""
    frame = pl.read_csv(PAIRS_SAMPLED_TSV, separator="\t")
    yield from frame.iter_rows()


def read_fasta(path: Path) -> dict[str, str]:
    """Read a one-line-per-sequence FASTA into a dict."""
    lines = path.read_text(encoding="ascii").splitlines()
    return {head[1:]: seq for head, seq in zip(lines[::2], lines[1::2], strict=True)}


def init_worker(sequences: dict[str, str], superfamilies: dict[str, str]) -> None:
    """Give each worker process the domain sequences and superfamily codes."""
    _sequences.update(sequences)
    _superfamilies.update(superfamilies)


def chunk_paths(k: int) -> tuple[Path, Path]:
    """Return the kept-pairs and the scores file of chunk ``k``."""
    return CHUNK_DIR / f"chunk_{k:05d}.jsonl.gz", CHUNK_DIR / f"chunk_{k:05d}.tsv"


def chunk_done(k: int) -> bool:
    """Say whether chunk ``k`` finished; the scores file is renamed last."""
    return chunk_paths(k)[1].exists()


def run_chunk(job: tuple[int, list[PairTask]]) -> int:
    """Align every pair of a chunk and write its two files; return the index."""
    k, tasks = job
    kept_path, scores_path = chunk_paths(k)
    kept_lines = []
    score_lines = []
    for task in tasks:
        alignment = run_tmalign(task)
        is_kept = max(alignment.tm1, alignment.tm2) >= TM_KEEP_THRESHOLD
        score_lines.append(
            f"{task.pair_id}\t{task.kind}\t{alignment.tm1}\t{alignment.tm2}\t"
            f"{alignment.aligned_len}\t{alignment.rmsd}\t{alignment.seqid}\t"
            f"{int(is_kept)}"
        )
        if is_kept:
            kept_lines.append(json.dumps(pair_record(task, alignment)))
    with atomic_path(kept_path) as tmp_path, gzip.open(tmp_path, "wt") as handle:
        handle.write("".join(line + "\n" for line in kept_lines))
    with atomic_path(scores_path) as tmp_path:
        tmp_path.write_text("".join(line + "\n" for line in score_lines))
    return k


def run_tmalign(task: PairTask) -> TmAlignment:
    """Run TMalign on one pair of CA-only PDB files and parse the output."""
    completed = subprocess.run(
        [
            "TMalign",
            str(CA_PDB_DIR / f"{task.id1}.pdb"),
            str(CA_PDB_DIR / f"{task.id2}.pdb"),
        ],
        check=True,
        capture_output=True,
        text=True,
        timeout=TMALIGN_TIMEOUT_S,
    )
    try:
        return parse_tmalign(
            completed.stdout, _sequences[task.id1], _sequences[task.id2]
        )
    except TmAlignParseError as err:
        raise TmAlignParseError(f"{task.pair_id}: {err}") from err


def parse_tmalign(stdout: str, sequence1: str, sequence2: str) -> TmAlignment:
    """Parse TMalign stdout and check the alignment against both sequences."""
    summary = _SUMMARY_RE.search(stdout)
    scores = {which: value for value, which in _TM_RE.findall(stdout)}
    lines = stdout.splitlines()
    if summary is None or len(scores) != 2:
        raise TmAlignParseError("no summary or TM-score lines")
    marker_at = next(
        n for n, line in enumerate(lines) if line.startswith('(":" denotes')
    )
    row1, markers, row2 = lines[marker_at + 1 : marker_at + 4]
    markers = markers.ljust(len(row1))
    index1, index2, close = align_columns(row1, markers, row2, sequence1, sequence2)
    aligned_len = int(summary[1])
    if len(index1) != aligned_len:
        raise TmAlignParseError(f"aligned {len(index1)} columns, header {aligned_len}")
    return TmAlignment(
        tm1=float(scores["1"]),
        tm2=float(scores["2"]),
        rmsd=float(summary[2]),
        seqid=float(summary[3]),
        aligned_len=aligned_len,
        index1=index1,
        index2=index2,
        close=close,
    )


def align_columns(
    row1: str, markers: str, row2: str, sequence1: str, sequence2: str
) -> tuple[list[int], list[int], list[int]]:
    """Walk the three alignment rows; return 0-based indices and close flags."""
    position1 = position2 = 0
    index1, index2, close = [], [], []
    for char1, marker, char2 in zip(row1, markers, row2, strict=True):
        if char1 != "-" and char2 != "-":
            if sequence1[position1] != char1 or sequence2[position2] != char2:
                raise TmAlignParseError(
                    f"residue mismatch at {position1}/{position2}: "
                    f"printed {char1}/{char2}"
                )
            index1.append(position1)
            index2.append(position2)
            close.append(int(marker == ":"))
        position1 += char1 != "-"
        position2 += char2 != "-"
    if position1 != len(sequence1) or position2 != len(sequence2):
        raise TmAlignParseError(
            f"printed {position1}/{position2} residues, "
            f"expected {len(sequence1)}/{len(sequence2)}"
        )
    return index1, index2, close


def pair_record(task: PairTask, alignment: TmAlignment) -> dict:
    """Build the JSON object stored for a kept pair."""
    return {
        "pair_id": task.pair_id,
        "id1": task.id1,
        "id2": task.id2,
        "kind": task.kind,
        "cath1": _superfamilies[task.id1],
        "cath2": _superfamilies[task.id2],
        "len1": len(_sequences[task.id1]),
        "len2": len(_sequences[task.id2]),
        "tm1": alignment.tm1,
        "tm2": alignment.tm2,
        "rmsd": alignment.rmsd,
        "seqid": alignment.seqid,
        "aligned_len": alignment.aligned_len,
        "ali": {
            "i": alignment.index1,
            "j": alignment.index2,
            "close": alignment.close,
        },
    }


def merge_chunks(n_chunks: int) -> None:
    """Concatenate chunk files into the two final outputs."""
    with atomic_path(PAIRS_JSONL) as tmp_path, tmp_path.open("wb") as out:
        for k in range(n_chunks):
            out.write(chunk_paths(k)[0].read_bytes())
    with atomic_path(PAIR_SCORES_TSV) as tmp_path, gzip.open(tmp_path, "wt") as out:
        out.write(SCORE_COLUMNS + "\n")
        for k in range(n_chunks):
            out.write(chunk_paths(k)[1].read_text())
    logger.info("merged %d chunks", n_chunks)


if __name__ == "__main__":
    raise SystemExit(main())
