#!/usr/bin/env python3
"""Cache teacher residue embeddings of a FASTA file for student distillation.

Writes three files to the output directory: ``emb.f16`` (float16, all residues
of all sequences, row-major ``total_residues x dim``), ``index.tsv`` (id,
offset in residues, length) and ``meta.json`` (dimension, scale, null).
"""

import argparse
import json
import logging
import random
import sys
import time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from head import Head
from plm import ResidueEncoder

logger = logging.getLogger("cache_teacher")
RESIDUE_BUDGET = 16000


def main() -> int:
    """Embed up to ``--max-seqs`` sequences in random order and write the cache."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--head", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-seqs", type=int, default=0, help="0 means all")
    parser.add_argument("--max-len", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    records = [r for r in read_fasta(args.fasta) if len(r[1]) <= args.max_len]
    random.Random(args.seed).shuffle(records)
    if args.max_seqs:
        records = records[: args.max_seqs]
    encoder = ResidueEncoder()
    head = Head.load(args.head)
    dim = head.config["dim"]
    total = sum(len(seq) for _, seq in records)
    args.out.mkdir(parents=True, exist_ok=True)
    store = np.lib.format.open_memmap(
        args.out / "emb.partial.npy", mode="w+", dtype=np.float16, shape=(total, dim)
    )
    offsets = {}
    offset = 0
    for name, seq in records:
        offsets[name] = offset
        offset += len(seq)
    started = time.perf_counter()
    done = 0
    for batch in length_batches(records):
        with torch.no_grad():
            states = encoder.hidden_states(
                [seq for _, seq in batch], reduce=head.mix_layers
            )
            for (name, seq), state in zip(batch, states, strict=True):
                start = offsets[name]
                store[start : start + len(seq)] = head.project(state).cpu().numpy()
        done += sum(len(seq) for _, seq in batch)
        if done % (RESIDUE_BUDGET * 50) < RESIDUE_BUDGET:
            rate = done / (time.perf_counter() - started)
            logger.info("%d of %d residues, %.0f residues/s", done, total, rate)
    store.flush()
    (args.out / "emb.partial.npy").rename(args.out / "emb.npy")
    with (args.out / "index.tsv").open("w", encoding="utf-8") as handle:
        for name, seq in records:
            handle.write(f"{name}\t{offsets[name]}\t{len(seq)}\t{seq}\n")
    meta = {"dim": dim, "scale": head.scale().item(), "null": head.null.item()}
    (args.out / "meta.json").write_text(json.dumps(meta), encoding="utf-8")
    logger.info(
        "%d sequences, %d residues written to %s", len(records), total, args.out
    )
    return 0


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Read a FASTA file as (id, sequence) records."""
    records: list[tuple[str, list[str]]] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                records.append((line[1:].split()[0], []))
            elif records:
                records[-1][1].append(line.strip())
    return [(name, "".join(parts)) for name, parts in records]


def length_batches(records: list[tuple[str, str]]) -> list[list[tuple[str, str]]]:
    """Group records of similar length into batches of about RESIDUE_BUDGET residues."""
    ordered = sorted(records, key=lambda record: len(record[1]))
    batches: list[list[tuple[str, str]]] = []
    batch: list[tuple[str, str]] = []
    longest = 0
    for record in ordered:
        longest = max(longest, len(record[1]))
        if batch and longest * (len(batch) + 1) > RESIDUE_BUDGET:
            batches.append(batch)
            batch, longest = [], len(record[1])
        batch.append(record)
    if batch:
        batches.append(batch)
    return batches


if __name__ == "__main__":
    raise SystemExit(main())
