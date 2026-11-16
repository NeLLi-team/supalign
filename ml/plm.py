"""Frozen protein language model: per-residue hidden states for whole sequences.

Sequences longer than the model window are embedded in overlapping tiles and
blended with weights that fall off towards the tile edges.
"""

import os
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import torch
from torch import nn
from transformers import AutoTokenizer, EsmModel

# ESM-2 650M weights (revision 08e4846e): by default the copy of the sibling
# benchmark checkout; SUPALIGN_ESM2_650M names another directory.
ESM2_650M = Path(
    os.environ.get(
        "SUPALIGN_ESM2_650M",
        Path(__file__).resolve().parents[2]
        / "nelli-bio-bench/data/models/aries/esm2-650M-08e4846e",
    )
)
# Every other letter is read as X, as in the Rust encoder.
STANDARD = frozenset("ACDEFGHIKLMNPQRSTVWYX")
WINDOW = 1022
STRIDE = 700


@dataclass(frozen=True)
class Tile:
    """A window of one sequence: its index in the batch list, start and residues."""

    seq_index: int
    start: int
    residues: str


class LoraLinear(nn.Module):
    """A frozen linear layer plus a trainable low-rank update."""

    def __init__(self, base: nn.Linear, rank: int) -> None:
        """Wrap ``base``; the update starts at zero."""
        super().__init__()
        self.base = base
        self.down = nn.Linear(base.in_features, rank, bias=False)
        self.up = nn.Linear(rank, base.out_features, bias=False)
        nn.init.normal_(self.down.weight, std=1.0 / rank)
        nn.init.zeros_(self.up.weight)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """Apply the base layer and add the low-rank update."""
        return self.base(x) + self.up(self.down(x))


class ResidueEncoder:
    """ESM-2 with all hidden states returned as one tensor per sequence."""

    def __init__(
        self, model_dir: Path = ESM2_650M, device: str = "cuda", lora_rank: int = 0
    ) -> None:
        """Load the tokenizer and the frozen model.

        With ``lora_rank`` above zero, the query and value projections of every
        layer get a trainable low-rank update and the model stays in single
        precision; otherwise the model is half precision and fully frozen.
        """
        self.device = device
        self.lora_rank = lora_rank
        self.tokenizer = AutoTokenizer.from_pretrained(model_dir)
        self.model = EsmModel.from_pretrained(model_dir, add_pooling_layer=False)
        for parameter in self.model.parameters():
            parameter.requires_grad_(requires_grad=False)
        if lora_rank > 0:
            for layer in self.model.encoder.layer:
                attention = layer.attention.self
                attention.query = LoraLinear(attention.query, lora_rank)
                attention.value = LoraLinear(attention.value, lora_rank)
            self.model = self.model.to(device).eval()
        else:
            self.model = self.model.to(device).half().eval()
        self.n_layers = self.model.config.num_hidden_layers + 1
        self.width = self.model.config.hidden_size

    def lora_parameters(self) -> list[nn.Parameter]:
        """Trainable parameters of the low-rank updates."""
        return [p for p in self.model.parameters() if p.requires_grad]

    def lora_state(self) -> dict[str, torch.Tensor]:
        """State of the low-rank updates only."""
        keep = {name for name, p in self.model.named_parameters() if p.requires_grad}
        return {k: v for k, v in self.model.state_dict().items() if k in keep}

    def hidden_states(
        self,
        sequences: list[str],
        reduce: Callable[[torch.Tensor], torch.Tensor] | None = None,
    ) -> list[torch.Tensor]:
        """Return the hidden states of every sequence.

        Without ``reduce``, each tensor has shape (layers, length, width).
        With ``reduce``, each tile's states go through it first (for example
        the layer mix of the head, giving (length, width)), and overlapping
        tiles are blended afterwards. The Rust encoder uses this order, so
        long sequences get the same vectors in both implementations.

        Tensors live on the model device. Letters outside the 20 amino acids
        are read as X. Gradients flow only into low-rank updates, when present.
        """
        cleaned = [
            "".join(c if c in STANDARD else "X" for c in s.upper()) for s in sequences
        ]
        tiles = [
            tile for index, seq in enumerate(cleaned) for tile in make_tiles(index, seq)
        ]
        states = self._embed_tiles([tile.residues for tile in tiles])
        if reduce is not None:
            states = [reduce(state) for state in states]
        outputs = []
        for index, seq in enumerate(cleaned):
            own = [
                (tile, state)
                for tile, state in zip(tiles, states, strict=True)
                if tile.seq_index == index
            ]
            outputs.append(blend_tiles(own, len(seq)))
        return outputs

    def _embed_tiles(self, tiles: list[str]) -> list[torch.Tensor]:
        """Embed tiles of at most WINDOW residues in one padded batch."""
        batch = self.tokenizer(tiles, return_tensors="pt", padding=True)
        batch = {key: value.to(self.device) for key, value in batch.items()}
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=self.lora_rank > 0):
            result = self.model(**batch, output_hidden_states=True)
        stacked = torch.stack(result.hidden_states)  # layers, batch, tokens, width
        return [stacked[:, row, 1 : len(tile) + 1] for row, tile in enumerate(tiles)]


def make_tiles(seq_index: int, residues: str) -> list[Tile]:
    """Cut a sequence into windows of WINDOW residues with stride STRIDE."""
    if len(residues) <= WINDOW:
        return [Tile(seq_index, 0, residues)]
    last = len(residues) - WINDOW
    starts = [*range(0, last, STRIDE), last]
    return [
        Tile(seq_index, start, residues[start : start + WINDOW]) for start in starts
    ]


def blend_tiles(tiles: list[tuple[Tile, torch.Tensor]], length: int) -> torch.Tensor:
    """Average overlapping tiles with weights that grow away from tile edges.

    The residue axis is the second to last one, so both (layers, length,
    width) and (length, width) tensors work.
    """
    if len(tiles) == 1:
        return tiles[0][1]
    first = tiles[0][1]
    shape = (*first.shape[:-2], length, first.shape[-1])
    total = torch.zeros(shape, device=first.device)
    weight_sum = torch.zeros(length, device=first.device)
    for tile, state in tiles:
        size = state.shape[-2]
        position = torch.arange(size, device=first.device, dtype=torch.float32)
        weight = torch.minimum(position + 1, size - position).clamp(max=WINDOW - STRIDE)
        total[..., tile.start : tile.start + size, :] += state.float() * weight[:, None]
        weight_sum[tile.start : tile.start + size] += weight
    return (total / weight_sum[:, None]).to(first.dtype)
