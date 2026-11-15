#!/usr/bin/env python3
"""Train the residue-embedding head on structural alignments of CATH domains.

Positives are residue pairs that TM-align superposes within 5 A. Each residue
is classified over the residues of the partner sequence plus a ``null`` class
for residues without a partner, in both directions. Pairs from superfamilies
with a benchmark homolog (MMseqs2 E-value at or below ``--max-hit-evalue``) are
never used, and a share of the remaining superfamilies is held out for
validation.
"""

import argparse
import csv
import gzip
import json
import logging
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import torch
from torch.nn import functional

sys.path.insert(0, str(Path(__file__).resolve().parent))
from head import Head
from plm import ResidueEncoder

logger = logging.getLogger("train_head")
DATA = Path(__file__).resolve().parent.parent / "data" / "train"
IGNORE = -100


@dataclass(frozen=True)
class Pair:
    """One structural alignment of two domains."""

    seq1: str
    seq2: str
    ali_i: tuple[int, ...]
    ali_j: tuple[int, ...]
    close: tuple[int, ...]
    superfamilies: tuple[str, str]


def main() -> int:
    """Train, validate each epoch and keep the best head."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    args = parse_args()
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    train_pairs, val_pairs = load_split(args.max_hit_evalue, args.val_fraction)
    logger.info("train pairs %d, validation pairs %d", len(train_pairs), len(val_pairs))
    encoder = ResidueEncoder(lora_rank=args.lora_rank)
    head = Head(encoder.n_layers, encoder.width, args.dim, dropout=args.dropout).to(
        "cuda"
    )
    groups = [{"params": list(head.parameters()), "lr": args.lr}]
    if args.lora_rank > 0:
        groups.append({"params": encoder.lora_parameters(), "lr": args.lora_lr})
    optimizer = torch.optim.AdamW(groups, weight_decay=0.01)
    steps = args.epochs * (len(train_pairs) // args.batch)
    schedule = torch.optim.lr_scheduler.OneCycleLR(
        optimizer, args.lr, total_steps=steps
    )
    best = 0.0
    for epoch in range(args.epochs):
        started = time.perf_counter()
        loss = train_epoch(encoder, head, optimizer, schedule, train_pairs, args.batch)
        metrics = validate(encoder, head, val_pairs, args.batch)
        logger.info(
            "epoch %d loss %.4f val_loss %.4f top1 %.4f null_acc %.4f scale %.2f "
            "null %.2f (%.0f s)",
            epoch,
            loss,
            metrics["loss"],
            metrics["top1"],
            metrics["null_acc"],
            head.scale().item(),
            head.null.item(),
            time.perf_counter() - started,
        )
        if metrics["top1"] > best:
            best = metrics["top1"]
            head.save(args.out)
            if args.lora_rank > 0:
                torch.save(encoder.lora_state(), args.out / "lora.pt")
            (args.out / "metrics.json").write_text(
                json.dumps(
                    {"epoch": epoch, **metrics, "args": vars(args)}, default=str
                ),
                encoding="utf-8",
            )
    logger.info("best validation top1 %.4f; head saved to %s", best, args.out)
    return 0


def parse_args() -> argparse.Namespace:
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--dim", type=int, default=128)
    parser.add_argument("--epochs", type=int, default=8)
    parser.add_argument("--batch", type=int, default=16, help="pairs per step")
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--dropout", type=float, default=0.0)
    parser.add_argument("--lora-rank", type=int, default=0)
    parser.add_argument("--lora-lr", type=float, default=1e-4)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--max-hit-evalue", type=float, default=1e-2)
    parser.add_argument("--val-fraction", type=float, default=0.1)
    return parser.parse_args()


def load_split(
    max_hit_evalue: float, val_fraction: float
) -> tuple[list[Pair], list[Pair]]:
    """Load clean pairs and split them by superfamily into train and validation."""
    excluded = set()
    with (DATA / "benchmark_hit_superfamilies.tsv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if float(row["best_evalue"]) <= max_hit_evalue:
                excluded.add(row["superfamily"])
    sequences = read_fasta(DATA / "domains.fasta")
    pairs = []
    with gzip.open(DATA / "pairs.jsonl.gz", "rt", encoding="utf-8") as handle:
        for line in handle:
            row = json.loads(line)
            if row["cath1"] in excluded or row["cath2"] in excluded:
                continue
            pairs.append(
                Pair(
                    seq1=sequences[row["id1"]],
                    seq2=sequences[row["id2"]],
                    ali_i=tuple(row["ali"]["i"]),
                    ali_j=tuple(row["ali"]["j"]),
                    close=tuple(row["ali"]["close"]),
                    superfamilies=(row["cath1"], row["cath2"]),
                )
            )
    superfamilies = sorted({s for pair in pairs for s in pair.superfamilies})
    random.shuffle(superfamilies)
    held_out = set(superfamilies[: int(len(superfamilies) * val_fraction)])
    logger.info(
        "excluded superfamilies %d, clean superfamilies %d, held out %d",
        len(excluded),
        len(superfamilies),
        len(held_out),
    )
    train = [p for p in pairs if not held_out.intersection(p.superfamilies)]
    val = [p for p in pairs if held_out.issuperset(p.superfamilies)]
    return train, val


def read_fasta(path: Path) -> dict[str, str]:
    """Read a FASTA file as id -> sequence."""
    sequences: dict[str, list[str]] = {}
    current: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                current = sequences.setdefault(line[1:].split()[0], [])
            else:
                current.append(line.strip())
    return {name: "".join(parts) for name, parts in sequences.items()}


def pair_loss(head: Head, z1: torch.Tensor, z2: torch.Tensor, pair: Pair) -> dict:
    """Cross-entropy of both directions and the counts behind the accuracies."""
    logits = head.scale() * z1 @ z2.T
    len1, len2 = logits.shape
    row_target = torch.full((len1,), len2, device=logits.device)
    col_target = torch.full((len2,), len1, device=logits.device)
    index_i = torch.tensor(pair.ali_i, device=logits.device)
    index_j = torch.tensor(pair.ali_j, device=logits.device)
    close = torch.tensor(pair.close, device=logits.device, dtype=torch.bool)
    row_target[index_i] = torch.where(close, index_j, IGNORE)
    col_target[index_j] = torch.where(close, index_i, IGNORE)
    null_col = head.null.expand(len1, 1)
    null_row = head.null.expand(len2, 1)
    row_logits = torch.cat([logits, null_col], dim=1)
    col_logits = torch.cat([logits.T, null_row], dim=1)
    loss = functional.cross_entropy(row_logits, row_target, ignore_index=IGNORE)
    loss = loss + functional.cross_entropy(col_logits, col_target, ignore_index=IGNORE)
    with torch.no_grad():
        positive = (row_target != IGNORE) & (row_target != len2)
        is_null = row_target == len2
        top1 = (logits.argmax(1) == row_target)[positive].sum()
        null_ok = (row_logits.argmax(1) == len2)[is_null].sum()
    return {
        "loss": loss,
        "top1": top1.item(),
        "positives": positive.sum().item(),
        "null_ok": null_ok.item(),
        "nulls": is_null.sum().item(),
    }


def batches(pairs: list[Pair], size: int, *, shuffle: bool) -> list[list[Pair]]:
    """Group pairs of similar length so that padding stays small."""
    order = list(pairs)
    if shuffle:
        random.shuffle(order)
        chunks = [order[i : i + size * 50] for i in range(0, len(order), size * 50)]
        order = [
            p for chunk in chunks for p in sorted(chunk, key=lambda p: len(p.seq1))
        ]
    else:
        order.sort(key=lambda p: len(p.seq1))
    grouped = [order[i : i + size] for i in range(0, len(order) - size + 1, size)]
    if shuffle:
        random.shuffle(grouped)
    return grouped


def embed_batch(
    encoder: ResidueEncoder, head: Head, batch: list[Pair]
) -> list[torch.Tensor]:
    """Embed both sequences of every pair; returns 2 * len(batch) tensors."""
    sequences = [seq for pair in batch for seq in (pair.seq1, pair.seq2)]
    with torch.set_grad_enabled(head.training and encoder.lora_rank > 0):
        states = encoder.hidden_states(sequences)
    return [head(state) for state in states]


def train_epoch(
    encoder: ResidueEncoder,
    head: Head,
    optimizer: torch.optim.Optimizer,
    schedule: torch.optim.lr_scheduler.LRScheduler,
    pairs: list[Pair],
    batch_size: int,
) -> float:
    """Run one pass over the training pairs; returns the mean loss per pair."""
    head.train()
    total = 0.0
    grouped = batches(pairs, batch_size, shuffle=True)
    for batch in grouped:
        vectors = embed_batch(encoder, head, batch)
        loss = sum(
            pair_loss(head, vectors[2 * k], vectors[2 * k + 1], pair)["loss"]
            for k, pair in enumerate(batch)
        ) / len(batch)
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        schedule.step()
        total += loss.item()
    return total / max(1, len(grouped))


@torch.no_grad()
def validate(
    encoder: ResidueEncoder, head: Head, pairs: list[Pair], batch_size: int
) -> dict[str, float]:
    """Mean loss, top-1 accuracy of positives and accuracy of the null class."""
    head.eval()
    sums = {"loss": 0.0, "top1": 0, "positives": 0, "null_ok": 0, "nulls": 0}
    count = 0
    for batch in batches(pairs, batch_size, shuffle=False):
        vectors = embed_batch(encoder, head, batch)
        for k, pair in enumerate(batch):
            result = pair_loss(head, vectors[2 * k], vectors[2 * k + 1], pair)
            sums["loss"] += result["loss"].item()
            for key in ("top1", "positives", "null_ok", "nulls"):
                sums[key] += result[key]
            count += 1
    return {
        "loss": sums["loss"] / max(1, count),
        "top1": sums["top1"] / max(1, sums["positives"]),
        "null_acc": sums["null_ok"] / max(1, sums["nulls"]),
    }


if __name__ == "__main__":
    raise SystemExit(main())
