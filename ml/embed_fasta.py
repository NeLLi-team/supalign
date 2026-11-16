#!/usr/bin/env python3
"""Write teacher residue embeddings of one FASTA file for ``supalign --emb``.

The teacher is the frozen ESM-2 650M model plus the trained head. This is the
top-accuracy path; it needs a GPU to be fast. The file format is described in
``export_emb.py``.
"""

import argparse
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from export_emb import embed_family, read_sequences, write_family
from head import Head
from plm import ResidueEncoder


def main() -> int:
    """Embed the sequences of one FASTA file."""
    logging.basicConfig(level=logging.WARNING, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("fasta", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--head", type=Path, required=True, help="teacher head directory"
    )
    parser.add_argument("--device", default="cuda")
    args = parser.parse_args()
    encoder = ResidueEncoder(device=args.device)
    head = Head.load(args.head, device=args.device)
    vectors = embed_family(encoder, head, read_sequences(args.fasta))
    write_family(args.out, vectors, head.scale().item(), head.null.item())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
