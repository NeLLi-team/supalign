"""Small convolutional residue encoder that imitates the teacher embeddings.

The network uses only operations that are cheap on a CPU and simple to port:
an embedding table, layer normalisation, ReLU, linear layers and dilated
convolutions with zero padding. The Rust engine re-implements the forward pass
from the exported weights (see ``export_weights``).
"""

import json
import math
import struct
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional

ALPHABET = "ARNDCQEGHILKMFPSTWYV"
UNKNOWN = len(ALPHABET)
PAD = UNKNOWN + 1
WEIGHTS_MAGIC = b"SENC\x01\x00\x00\x00"


def encode(sequence: str) -> list[int]:
    """Map residue letters to class indices; unknown letters share one class."""
    return [
        ALPHABET.find(letter) if letter in ALPHABET else UNKNOWN for letter in sequence
    ]


class Block(nn.Module):
    """Bottleneck residual block: narrow, dilated convolution, widen."""

    def __init__(self, channels: int, kernel: int, dilation: int) -> None:
        """Create a block that keeps the sequence length."""
        super().__init__()
        inner = channels // 2
        self.norm1 = nn.LayerNorm(channels)
        self.reduce = nn.Linear(channels, inner)
        self.norm2 = nn.LayerNorm(inner)
        self.conv = nn.Conv1d(
            inner,
            inner,
            kernel,
            dilation=dilation,
            padding=dilation * (kernel - 1) // 2,
        )
        self.norm3 = nn.LayerNorm(inner)
        self.expand = nn.Linear(inner, channels)

    def forward(self, x: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
        """Apply the block to ``x`` (batch, length, channels).

        ``mask`` is 1 for residues and 0 for padding.
        """
        hidden = self.reduce(functional.relu(self.norm1(x)))
        hidden = functional.relu(self.norm2(hidden)) * mask
        hidden = self.conv(hidden.transpose(1, 2)).transpose(1, 2)
        hidden = self.expand(functional.relu(self.norm3(hidden)))
        return x + hidden


class Student(nn.Module):
    """Residue encoder: tokens to unit vectors of ``dim`` values."""

    def __init__(
        self,
        channels: int = 256,
        blocks: int = 16,
        kernel: int = 5,
        dim: int = 128,
        max_dilation: int = 64,
    ) -> None:
        """Create the encoder; dilations cycle 1, 2, 4, ... up to ``max_dilation``."""
        super().__init__()
        cycle = int(math.log2(max_dilation)) + 1
        self.config = {
            "channels": channels,
            "blocks": blocks,
            "kernel": kernel,
            "dim": dim,
            "max_dilation": max_dilation,
        }
        self.embed = nn.Embedding(PAD + 1, channels, padding_idx=PAD)
        self.blocks = nn.ModuleList(
            Block(channels, kernel, 2 ** (index % cycle)) for index in range(blocks)
        )
        self.norm = nn.LayerNorm(channels)
        self.project = nn.Linear(channels, dim)
        self.log_scale = nn.Parameter(torch.tensor(math.log(12.0)))
        self.null = nn.Parameter(torch.tensor(2.5))

    def forward(self, tokens: torch.Tensor) -> torch.Tensor:
        """Map tokens (batch, length) to unit vectors (batch, length, dim)."""
        mask = (tokens != PAD).unsqueeze(-1).to(self.embed.weight.dtype)
        x = self.embed(tokens)
        for block in self.blocks:
            x = block(x, mask)
        return functional.normalize(self.project(self.norm(x)), dim=-1)

    def scale(self) -> torch.Tensor:
        """Multiplier that turns a cosine into a logit."""
        return self.log_scale.exp()

    @torch.no_grad()
    def embed_sequences(
        self, sequences: list[str], budget: int = 60000
    ) -> list[np.ndarray]:
        """Return one float16 array (length, dim) per sequence, in input order."""
        device = self.log_scale.device
        order = sorted(range(len(sequences)), key=lambda index: len(sequences[index]))
        out: list[np.ndarray | None] = [None] * len(sequences)
        start = 0
        while start < len(order):
            end = start + 1
            while (
                end < len(order)
                and len(sequences[order[end]]) * (end - start + 1) <= budget
            ):
                end += 1
            chunk = order[start:end]
            longest = len(sequences[chunk[-1]])
            tokens = torch.full((len(chunk), longest), PAD, device=device)
            for row, index in enumerate(chunk):
                codes = encode(sequences[index].upper())
                tokens[row, : len(codes)] = torch.tensor(codes, device=device)
            vectors = self(tokens).float().cpu().numpy()
            for row, index in enumerate(chunk):
                out[index] = vectors[row, : len(sequences[index])].astype("<f2")
            start = end
        return [vector for vector in out if vector is not None]

    def save(self, directory: Path) -> None:
        """Write the weights and the configuration."""
        directory.mkdir(parents=True, exist_ok=True)
        torch.save(self.state_dict(), directory / "student.pt")
        (directory / "student.json").write_text(
            json.dumps(self.config), encoding="utf-8"
        )

    @classmethod
    def load(cls, directory: Path, device: str = "cuda") -> "Student":
        """Read a student written by ``save``."""
        config = json.loads((directory / "student.json").read_text(encoding="utf-8"))
        model = cls(**config)
        state = torch.load(
            directory / "student.pt", map_location=device, weights_only=True
        )
        model.load_state_dict(state)
        return model.to(device).eval()

    def export_weights(self, path: Path) -> None:
        """Write the weights as one little-endian float32 file for the Rust engine.

        Layout: magic, then u32 values (channels, blocks, kernel, dim,
        max_dilation), f32 scale, f32 null, then every tensor of
        ``state_dict`` in order, flattened row-major, except the two scalars.
        """
        config = self.config
        with path.open("wb") as handle:
            handle.write(WEIGHTS_MAGIC)
            handle.write(
                struct.pack(
                    "<5Iff",
                    config["channels"],
                    config["blocks"],
                    config["kernel"],
                    config["dim"],
                    config["max_dilation"],
                    self.scale().item(),
                    self.null.item(),
                )
            )
            for name, tensor in self.state_dict().items():
                if name in ("log_scale", "null"):
                    continue
                handle.write(
                    tensor.detach().float().cpu().numpy().astype("<f4").tobytes()
                )


class EsmStudent(nn.Module):
    """A small pretrained ESM-2 model, fine-tuned to emit the teacher vectors.

    It takes the same tokens as ``Student`` and maps them to the ESM
    vocabulary itself, so both students share the training and export code.
    """

    def __init__(self, model_dir: Path, dim: int = 128) -> None:
        """Load the pretrained model and add a projection to ``dim`` values."""
        super().__init__()
        from transformers import EsmModel  # noqa: PLC0415  # only this class needs it

        self.config = {"model_dir": str(model_dir), "dim": dim}
        self.model = EsmModel.from_pretrained(model_dir, add_pooling_layer=False)
        vocab = Path(model_dir, "vocab.txt").read_text(encoding="utf-8").split()
        table = [vocab.index(letter) for letter in ALPHABET]
        table += [vocab.index("X"), vocab.index("<pad>")]
        self.register_buffer("table", torch.tensor(table))
        self.cls_id = vocab.index("<cls>")
        self.eos_id = vocab.index("<eos>")
        self.pad_id = vocab.index("<pad>")
        self.project = nn.Linear(self.model.config.hidden_size, dim)
        self.log_scale = nn.Parameter(torch.tensor(math.log(12.0)))
        self.null = nn.Parameter(torch.tensor(2.5))

    def forward(self, tokens: torch.Tensor) -> torch.Tensor:
        """Map tokens (batch, length) to unit vectors (batch, length, dim)."""
        batch, length = tokens.shape
        lengths = (tokens != PAD).sum(1)
        ids = torch.full((batch, length + 2), self.pad_id, device=tokens.device)
        ids[:, 0] = self.cls_id
        ids[:, 1 : length + 1] = self.table[tokens]
        ids[torch.arange(batch, device=tokens.device), lengths + 1] = self.eos_id
        with torch.autocast("cuda", dtype=torch.bfloat16):
            hidden = self.model(input_ids=ids, attention_mask=ids != self.pad_id)
        states = hidden.last_hidden_state[:, 1 : length + 1].float()
        return functional.normalize(self.project(states), dim=-1)

    def scale(self) -> torch.Tensor:
        """Multiplier that turns a cosine into a logit."""
        return self.log_scale.exp()

    embed_sequences = Student.embed_sequences

    def save(self, directory: Path) -> None:
        """Write the weights and the configuration."""
        directory.mkdir(parents=True, exist_ok=True)
        torch.save(self.state_dict(), directory / "student.pt")
        (directory / "student.json").write_text(
            json.dumps(self.config), encoding="utf-8"
        )

    def export_weights(self, path: Path) -> None:
        """Write the weights as one little-endian float32 file for the Rust engine.

        Layout: magic, u32 values (layers, width, heads, feed-forward width,
        output dimension, head hidden width 0, mixed layers 0), f32 scale, f32
        null, then the token table (20 amino
        acids in ``ALPHABET`` order, X, cls, eos; already scaled by the ESM-2
        token-dropout factor 0.88), then per layer: attention layer norm,
        query, key, value and output projections, feed-forward layer norm and
        the two feed-forward layers (weight then bias each, weights row-major
        ``out x in``), then the final layer norm and the projection.
        """
        config = self.model.config
        state = {
            k: v.detach().float().cpu().numpy() for k, v in self.state_dict().items()
        }
        rows = [*self.table[: UNKNOWN + 1].tolist(), self.cls_id, self.eos_id]
        tensors = [state["model.embeddings.word_embeddings.weight"][rows] * 0.88]
        names = (
            "attention.LayerNorm",
            "attention.self.query",
            "attention.self.key",
            "attention.self.value",
            "attention.output.dense",
            "LayerNorm",
            "intermediate.dense",
            "output.dense",
        )
        for index in range(config.num_hidden_layers):
            prefix = f"model.encoder.layer.{index}."
            for name in names:
                tensors += [
                    state[f"{prefix}{name}.weight"],
                    state[f"{prefix}{name}.bias"],
                ]
        for name in ("model.encoder.emb_layer_norm_after", "project"):
            tensors += [state[f"{name}.weight"], state[f"{name}.bias"]]
        header = struct.pack(
            "<7Iff",
            config.num_hidden_layers,
            config.hidden_size,
            config.num_attention_heads,
            config.intermediate_size,
            self.config["dim"],
            0,
            0,
            self.scale().item(),
            self.null.item(),
        )
        with path.open("wb") as handle:
            handle.write(b"SESM\x02\x00\x00\x00")
            handle.write(header)
            for tensor in tensors:
                handle.write(np.ascontiguousarray(tensor, dtype="<f4").tobytes())

    @classmethod
    def load(cls, directory: Path, device: str = "cuda") -> "EsmStudent":
        """Read a student written by ``save``."""
        config = json.loads((directory / "student.json").read_text(encoding="utf-8"))
        model = cls(Path(config["model_dir"]), config["dim"])
        state = torch.load(
            directory / "student.pt", map_location=device, weights_only=True
        )
        model.load_state_dict(state)
        return model.to(device).eval()


def load_student(directory: Path, device: str = "cuda") -> Student | EsmStudent:
    """Load either kind of student from its directory."""
    config = json.loads((directory / "student.json").read_text(encoding="utf-8"))
    kind = EsmStudent if "model_dir" in config else Student
    return kind.load(directory, device)
