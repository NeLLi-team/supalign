"""Residue-embedding head on top of language-model hidden states.

The head mixes the hidden layers with learned weights and projects each
residue to a unit vector. The scaled dot product of two residue vectors,
minus the ``null`` logit, is a log-odds score that the residues are aligned.
"""

import json
import math
from pathlib import Path

import torch
from torch import nn
from torch.nn import functional


class Head(nn.Module):
    """Layer mix, one hidden layer and a projection to ``dim`` unit vectors."""

    def __init__(
        self,
        n_layers: int,
        width: int,
        dim: int,
        hidden: int = 512,
        dropout: float = 0.0,
    ) -> None:
        """Create the head for hidden states of shape (n_layers, length, width)."""
        super().__init__()
        self.config = {
            "n_layers": n_layers,
            "width": width,
            "dim": dim,
            "hidden": hidden,
            "dropout": dropout,
        }
        self.dropout = dropout
        self.mix = nn.Parameter(torch.zeros(n_layers))
        self.net = nn.Sequential(
            nn.LayerNorm(width),
            nn.Linear(width, hidden),
            nn.GELU(),
            nn.Linear(hidden, dim),
        )
        self.log_scale = nn.Parameter(torch.tensor(math.log(10.0)))
        self.null = nn.Parameter(torch.tensor(0.0))

    def mix_layers(self, states: torch.Tensor) -> torch.Tensor:
        """Mix hidden states (layers, length, width) into (length, width)."""
        states = functional.layer_norm(states.float(), states.shape[-1:])
        return torch.einsum("l,lnw->nw", torch.softmax(self.mix, 0), states)

    def project(self, mixed: torch.Tensor) -> torch.Tensor:
        """Map mixed states (length, width) to unit vectors (length, dim)."""
        norm, first, activation, last = self.net
        hidden = functional.dropout(norm(mixed.float()), self.dropout, self.training)
        hidden = functional.dropout(
            activation(first(hidden)), self.dropout, self.training
        )
        return functional.normalize(last(hidden), dim=-1)

    def forward(self, states: torch.Tensor) -> torch.Tensor:
        """Map hidden states (layers, length, width) to unit vectors (length, dim)."""
        return self.project(self.mix_layers(states))

    def scale(self) -> torch.Tensor:
        """Multiplier that turns a cosine into a logit."""
        return self.log_scale.exp()

    def save(self, directory: Path) -> None:
        """Write the weights and the configuration."""
        directory.mkdir(parents=True, exist_ok=True)
        torch.save(self.state_dict(), directory / "head.pt")
        (directory / "head.json").write_text(json.dumps(self.config), encoding="utf-8")

    @classmethod
    def load(cls, directory: Path, device: str = "cuda") -> "Head":
        """Read a head written by ``save``."""
        config = json.loads((directory / "head.json").read_text(encoding="utf-8"))
        head = cls(**config)
        state = torch.load(
            directory / "head.pt", map_location=device, weights_only=True
        )
        head.load_state_dict(state)
        return head.to(device).eval()
