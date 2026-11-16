#!/usr/bin/env python3
"""Write held-out CATH validation pairs in the format of `supalign pairbench`.

Outputs in the target directory: ``pairs.fasta`` (two sequences per pair, in
pair order), ``pairs.semb`` (their residue embeddings, same order) and
``pairs.ref.tsv`` (one line per pair: aligned residue index lists ``i``, ``j``
and the 0/1 flags of pairs within 5 A, each comma-separated).

The validation split is the one of ``train_head.py`` with the same seed, so the
pairs come from superfamilies that the teacher head never saw.
"""

import argparse
import json
import logging
import random
import struct
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from train_head import load_split

logger = logging.getLogger("make_pairbench")
MAGIC = b"SEMB\x01\x00\x00\x00"


def main() -> int:
    """Select validation pairs and write the three files."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cache", type=Path, help="cache_teacher output")
    parser.add_argument("--student", type=Path, help="student directory, instead")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-pairs", type=int, default=1500)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--max-hit-evalue", type=float, default=1e-2)
    parser.add_argument("--val-fraction", type=float, default=0.1)
    args = parser.parse_args()

    random.seed(args.seed)
    _, val_pairs = load_split(args.max_hit_evalue, args.val_fraction)
    random.Random(args.seed).shuffle(val_pairs)
    val_pairs = val_pairs[: args.max_pairs]
    lookup, meta = embedding_lookup(args, val_pairs)
    args.out.mkdir(parents=True, exist_ok=True)
    vectors = []
    with (
        (args.out / "pairs.fasta").open("w", encoding="utf-8") as fasta,
        (args.out / "pairs.ref.tsv").open("w", encoding="utf-8") as ref,
    ):
        for index, pair in enumerate(val_pairs):
            for tag, seq in (("a", pair.seq1), ("b", pair.seq2)):
                fasta.write(f">p{index}_{tag}\n{seq}\n")
                vectors.append(lookup[seq])
            fields = (pair.ali_i, pair.ali_j, pair.close)
            ref.write("\t".join(",".join(map(str, field)) for field in fields) + "\n")
    with (args.out / "pairs.semb").open("wb") as handle:
        handle.write(MAGIC)
        handle.write(
            struct.pack("<IIff", len(vectors), meta["dim"], meta["scale"], meta["null"])
        )
        for vector in vectors:
            handle.write(struct.pack("<I", vector.shape[0]))
            handle.write(vector.tobytes())
    logger.info("%d pairs written to %s", len(val_pairs), args.out)
    return 0


def embedding_lookup(
    args: argparse.Namespace, pairs: list
) -> tuple[dict[str, np.ndarray], dict[str, float]]:
    """Return sequence -> float16 vectors, and the dimension, scale and null."""
    wanted = sorted({seq for pair in pairs for seq in (pair.seq1, pair.seq2)})
    if args.student:
        from student import load_student  # noqa: PLC0415  # torch is needed only here

        model = load_student(args.student)
        vectors = model.embed_sequences(wanted)
        meta = {
            "dim": model.config["dim"],
            "scale": model.scale().item(),
            "null": model.null.item(),
        }
        return dict(zip(wanted, vectors, strict=True)), meta
    meta = json.loads((args.cache / "meta.json").read_text(encoding="utf-8"))
    store = np.load(args.cache / "emb.npy", mmap_mode="r")
    lookup = {}
    wanted_set = set(wanted)
    with (args.cache / "index.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            _, offset, length, seq = line.rstrip("\n").split("\t")
            if seq in wanted_set:
                start = int(offset)
                lookup[seq] = np.asarray(
                    store[start : start + int(length)], dtype="<f2"
                )
    return lookup, meta


if __name__ == "__main__":
    raise SystemExit(main())
