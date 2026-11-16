#!/usr/bin/env python3
r"""Write residue embeddings of benchmark families for the supalign engine.

One binary file per family, sequences in FASTA order:

    8 bytes   magic  b"SEMB\x01\0\0\0"
    u32       number of sequences
    u32       embedding dimension
    f32       scale (multiplies the dot product)
    f32       null (subtracted from the scaled dot product)
    per sequence: u32 length, then length * dimension float16 values

All integers and floats are little-endian.
"""

import argparse
import json
import logging
import struct
import sys
import time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from head import Head
from plm import ResidueEncoder

logger = logging.getLogger("export_emb")
MAGIC = b"SEMB\x01\x00\x00\x00"
RESIDUE_BUDGET = 6000


def main() -> int:
    """Embed every selected family and write one file each."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--head", type=Path, help="teacher head directory")
    parser.add_argument("--student", type=Path, help="student directory, instead")
    parser.add_argument("--cohort", type=Path, required=True)
    parser.add_argument("--datasets", default="BAliBASE,HOMSTRAD")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads((args.cohort / "manifest.json").read_text(encoding="utf-8"))
    wanted = set(args.datasets.split(","))
    families = [row for row in manifest["families"] if row["dataset"] in wanted]
    if args.student:
        from student import load_student  # noqa: PLC0415  # needed only for students

        student = load_student(args.student)
        scale, null = student.scale().item(), student.null.item()
    else:
        encoder = ResidueEncoder()
        head = Head.load(args.head)
        scale, null = head.scale().item(), head.null.item()
    args.out.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    n_residues = 0
    for row in families:
        target = args.out / f"{row['key']}.semb"
        if target.exists():
            continue
        fasta = args.cohort / "inputs" / row["key"] / row["family"] / "in.fasta"
        sequences = read_sequences(fasta)
        if args.student:
            vectors = student.embed_sequences(sequences)
        else:
            vectors = embed_family(encoder, head, sequences)
        write_family(target, vectors, scale, null)
        n_residues += sum(len(seq) for seq in sequences)
    logger.info(
        "%d families, %d residues, %.1f s",
        len(families),
        n_residues,
        time.perf_counter() - started,
    )
    return 0


def read_sequences(path: Path) -> list[str]:
    """Read the sequences of a FASTA file in order, without gap characters."""
    sequences: list[list[str]] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                sequences.append([])
            elif sequences:
                sequences[-1].append(line.strip())
    gaps = str.maketrans("", "", "-.~ \t")
    return ["".join(parts).translate(gaps) for parts in sequences]


@torch.no_grad()
def embed_family(
    encoder: ResidueEncoder, head: Head, sequences: list[str]
) -> list[np.ndarray]:
    """Return one float16 array (length, dim) per sequence, in input order."""
    order = sorted(range(len(sequences)), key=lambda index: len(sequences[index]))
    vectors: list[np.ndarray | None] = [None] * len(sequences)
    batch: list[int] = []
    budget = 0
    for index in [*order, None]:
        size = len(sequences[index]) if index is not None else 0
        if batch and (index is None or budget + size > RESIDUE_BUDGET):
            states = encoder.hidden_states(
                [sequences[i] for i in batch], reduce=head.mix_layers
            )
            for i, state in zip(batch, states, strict=True):
                vectors[i] = head.project(state).cpu().numpy().astype("<f2")
            batch, budget = [], 0
        if index is not None:
            batch.append(index)
            budget += size
    return [vector for vector in vectors if vector is not None]


def write_family(
    path: Path, vectors: list[np.ndarray], scale: float, null: float
) -> None:
    """Write the embeddings of one family; the file appears only when complete."""
    partial = path.with_name(path.name + ".partial")
    # Exclusive creation: an existing file of that name is never replaced.
    with partial.open("xb") as handle:
        handle.write(MAGIC)
        handle.write(
            struct.pack("<IIff", len(vectors), vectors[0].shape[1], scale, null)
        )
        for vector in vectors:
            handle.write(struct.pack("<I", vector.shape[0]))
            handle.write(vector.tobytes())
    partial.rename(path)


if __name__ == "__main__":
    raise SystemExit(main())
