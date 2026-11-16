#!/usr/bin/env python3
r"""Write the teacher (ESM-2 650M plus head) as one weight file for supalign.

The file lets the Rust engine run the teacher on CPU without Python. Layout,
all little-endian: magic ``SESM\x02\0\0\0``; u32 values (layers, width, heads,
feed-forward width, output dimension, head hidden width, mixed layers); f32
scale and null; the token table (20 amino acids in the engine's order, X, cls,
eos, scaled by the ESM-2 token-dropout factor 0.88); per layer the attention
layer norm, query, key, value and output projections, the feed-forward layer
norm and the two feed-forward layers (weight, then bias); the final layer
norm; the softmax weights of the layer mix; the head's layer norm and its two
linear layers.
"""

import argparse
import struct
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from transformers import EsmModel

from head import Head
from plm import ESM2_650M
from student import ALPHABET

LAYER_PARTS = (
    "attention.LayerNorm",
    "attention.self.query",
    "attention.self.key",
    "attention.self.value",
    "attention.output.dense",
    "LayerNorm",
    "intermediate.dense",
    "output.dense",
)


def main() -> int:
    """Export the weights."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--head", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    model = EsmModel.from_pretrained(ESM2_650M, add_pooling_layer=False)
    head = Head.load(args.head, device="cpu")
    state = {k: v.float().numpy() for k, v in model.state_dict().items()}
    vocab = (ESM2_650M / "vocab.txt").read_text(encoding="utf-8").split()
    rows = [vocab.index(c) for c in ALPHABET]
    rows += [vocab.index("X"), vocab.index("<cls>"), vocab.index("<eos>")]
    tensors = [state["embeddings.word_embeddings.weight"][rows] * 0.88]
    config = model.config
    for index in range(config.num_hidden_layers):
        for part in LAYER_PARTS:
            prefix = f"encoder.layer.{index}.{part}"
            tensors += [state[f"{prefix}.weight"], state[f"{prefix}.bias"]]
    tensors += [
        state["encoder.emb_layer_norm_after.weight"],
        state["encoder.emb_layer_norm_after.bias"],
    ]
    mix = torch.softmax(head.mix.detach(), 0).numpy()
    norm, first, _, last = head.net
    tensors += [mix]
    for layer in (norm, first, last):
        tensors += [layer.weight.detach().numpy(), layer.bias.detach().numpy()]
    header = struct.pack(
        "<7Iff",
        config.num_hidden_layers,
        config.hidden_size,
        config.num_attention_heads,
        config.intermediate_size,
        head.config["dim"],
        head.config["hidden"],
        len(mix),
        head.scale().item(),
        head.null.item(),
    )
    with args.out.open("wb") as handle:
        handle.write(b"SESM\x02\x00\x00\x00")
        handle.write(header)
        for tensor in tensors:
            handle.write(np.ascontiguousarray(tensor, dtype="<f4").tobytes())
    top = np.argsort(mix)[::-1][:6]
    sys.stderr.write(
        "layer mix, largest weights: "
        + ", ".join(f"layer {i}: {mix[i]:.3f}" for i in top)
        + "\n"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
