#!/usr/bin/env python3
"""Distil the teacher residue embeddings into the small student encoder.

Two losses per step. Regression: one minus the cosine between student and
cached teacher vectors, on Swiss-Prot sequences (benchmark homologs removed)
and on CATH training domains. Alignment: the cross-entropy of the teacher head
training (partner residue or null), on CATH structural pairs from the training
superfamilies. Validation uses the held-out superfamilies of ``train_head.py``.
"""

import argparse
import json
import logging
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch
from torch.nn import functional

sys.path.insert(0, str(Path(__file__).resolve().parent))
from student import PAD, EsmStudent, Student, encode
from train_head import IGNORE, Pair, load_split

logger = logging.getLogger("train_student")


@dataclass(frozen=True)
class Cache:
    """Teacher embeddings of a sequence set, memory-mapped."""

    store: np.ndarray
    ids: list[str]
    sequences: list[str]
    offsets: list[int]
    scale: float
    null: float

    @classmethod
    def open(cls, directory: Path) -> "Cache":
        """Open a cache written by ``cache_teacher.py``."""
        ids, sequences, offsets = [], [], []
        with (directory / "index.tsv").open(encoding="utf-8") as handle:
            for line in handle:
                name, offset, _, seq = line.rstrip("\n").split("\t")
                ids.append(name)
                sequences.append(seq)
                offsets.append(int(offset))
        store = np.load(directory / "emb.npy", mmap_mode="r")
        meta = json.loads((directory / "meta.json").read_text(encoding="utf-8"))
        return cls(store, ids, sequences, offsets, meta["scale"], meta["null"])

    def batch(
        self, indices: list[int], device: str
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Return padded tokens and teacher vectors of the sequences ``indices``.

        Shapes: tokens (batch, length), vectors (batch, length, dim).
        """
        longest = max(len(self.sequences[i]) for i in indices)
        tokens = torch.full((len(indices), longest), PAD)
        target = np.zeros(
            (len(indices), longest, self.store.shape[1]), dtype=np.float16
        )
        for row, index in enumerate(indices):
            seq = self.sequences[index]
            tokens[row, : len(seq)] = torch.tensor(encode(seq))
            start = self.offsets[index]
            target[row, : len(seq)] = self.store[start : start + len(seq)]
        return tokens.to(device), torch.from_numpy(target).to(device).float()


@dataclass(frozen=True)
class PairSource:
    """Where the sequences of CATH pairs and their teacher vectors come from."""

    cache: Cache
    index: dict[str, int]
    device: str


def main() -> int:
    """Train, validate each epoch, keep the best student and export its weights."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    args = parse_args()
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    device = "cuda"
    corpus = Cache.open(args.teacher / "sprot")
    cath = Cache.open(args.teacher / "cath")
    source = PairSource(cath, {seq: i for i, seq in enumerate(cath.sequences)}, device)
    train_pairs, val_pairs = load_split(args.max_hit_evalue, args.val_fraction)
    random.Random(0).shuffle(val_pairs)
    val_pairs = val_pairs[: args.val_pairs]
    n_val = 500
    train_ids = list(range(len(corpus.sequences) - n_val))
    val_ids = list(range(len(corpus.sequences) - n_val, len(corpus.sequences)))
    logger.info(
        "corpus %d train, %d validation; pairs %d train, %d validation",
        len(train_ids),
        n_val,
        len(train_pairs),
        len(val_pairs),
    )
    homolog_pairs = load_homolog_pairs(
        args.homologs, corpus, len(train_ids), args.kd_max_len
    )
    logger.info("homologous corpus pairs for distillation: %d", len(homolog_pairs))
    model, groups = build_student(args, corpus.store.shape[1], device)
    if args.init:
        state = torch.load(
            args.init / "student.pt", map_location=device, weights_only=True
        )
        model.load_state_dict(state)
    n_params = sum(p.numel() for p in model.parameters())
    logger.info("student: %s, %.2f M parameters", model.config, n_params / 1e6)
    optimizer = torch.optim.AdamW(groups, weight_decay=0.01)
    steps_per_epoch = sum(len(corpus.sequences[i]) for i in train_ids) // args.budget
    schedule = torch.optim.lr_scheduler.OneCycleLR(
        optimizer,
        [group["lr"] for group in groups],
        total_steps=args.epochs * steps_per_epoch,
        pct_start=0.05,
    )
    data = TrainData(corpus, train_ids, train_pairs, homolog_pairs, source)
    best = 0.0
    for epoch in range(args.epochs):
        started = time.perf_counter()
        sums, n_batches = train_epoch(
            model, optimizer, schedule, data, args, steps_per_epoch
        )
        metrics = validate(model, corpus, val_ids, val_pairs, source)
        logger.info(
            "epoch %d reg %.4f pair %.4f kd %.4f | val cos %.4f top1 %.4f "
            "teacher_top1 %.4f scale %.2f null %.2f (%.0f s)",
            epoch,
            sums["reg"] / n_batches,
            sums["pair"] / n_batches,
            sums["kd"] / n_batches,
            metrics["cos"],
            metrics["top1"],
            metrics["teacher_top1"],
            model.scale().item(),
            model.null.item(),
            time.perf_counter() - started,
        )
        if metrics["top1"] > best:
            best = metrics["top1"]
            model.save(args.out)
            if not args.esm:
                model.export_weights(args.out / "student.senc")
            (args.out / "metrics.json").write_text(
                json.dumps(
                    {"epoch": epoch, **metrics, "args": vars(args)}, default=str
                ),
                encoding="utf-8",
            )
    logger.info("best validation top1 %.4f; student saved to %s", best, args.out)
    return 0


@dataclass(frozen=True)
class TrainData:
    """Everything one training epoch reads."""

    corpus: Cache
    train_ids: list[int]
    train_pairs: list[Pair]
    homolog_pairs: list[tuple[int, int]]
    source: PairSource


def train_epoch(
    model: Student | EsmStudent,
    optimizer: torch.optim.Optimizer,
    schedule: torch.optim.lr_scheduler.LRScheduler,
    data: TrainData,
    args: argparse.Namespace,
    steps: int,
) -> tuple[dict[str, float], int]:
    """Run one pass over the corpus; returns summed losses and the step count."""
    device = data.source.device
    model.train()
    sums = {"reg": 0.0, "pair": 0.0, "kd": 0.0}
    batches = length_batches(data.corpus, data.train_ids, args.budget)[:steps]
    for batch_ids in batches:
        tokens, target = data.corpus.batch(batch_ids, device)
        loss_reg = regression_loss(model(tokens), target, tokens)
        pairs = random.sample(data.train_pairs, args.pairs)
        loss_pair, loss_pair_reg = pair_losses(model, pairs, data.source)
        loss = loss_reg + loss_pair_reg + args.pair_weight * loss_pair
        if data.homolog_pairs:
            chosen = random.sample(data.homolog_pairs, args.kd_pairs)
            loss_kd, loss_kd_reg = distillation_loss(model, data.corpus, chosen, device)
            loss = loss + loss_kd_reg + args.kd_weight * loss_kd
            sums["kd"] += loss_kd.item()
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        optimizer.step()
        schedule.step()
        sums["reg"] += loss_reg.item()
        sums["pair"] += loss_pair.item()
    return sums, len(batches)


def build_student(
    args: argparse.Namespace, dim: int, device: str
) -> tuple[Student | EsmStudent, list[dict]]:
    """Create the student and its optimizer parameter groups."""
    if args.esm:
        model = EsmStudent(args.esm, dim).to(device)
        backbone = list(model.model.parameters())
        backbone_ids = {id(p) for p in backbone}
        rest = [p for p in model.parameters() if id(p) not in backbone_ids]
        return model, [
            {"params": backbone, "lr": args.backbone_lr},
            {"params": rest, "lr": args.lr},
        ]
    model = Student(args.channels, args.blocks, args.kernel, dim).to(device)
    return model, [{"params": list(model.parameters()), "lr": args.lr}]


def parse_args() -> argparse.Namespace:
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--teacher", type=Path, required=True, help="cache root")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--esm", type=Path, help="pretrained ESM-2 directory to fine-tune"
    )
    parser.add_argument("--backbone-lr", type=float, default=1e-4)
    parser.add_argument("--val-pairs", type=int, default=400)
    parser.add_argument("--init", type=Path, help="student directory to start from")
    parser.add_argument("--homologs", type=Path, help="TSV of homologous corpus pairs")
    parser.add_argument(
        "--kd-pairs", type=int, default=12, help="corpus pairs per step"
    )
    parser.add_argument("--kd-weight", type=float, default=0.1)
    parser.add_argument("--kd-max-len", type=int, default=500)
    parser.add_argument("--channels", type=int, default=256)
    parser.add_argument("--blocks", type=int, default=16)
    parser.add_argument("--kernel", type=int, default=5)
    parser.add_argument("--epochs", type=int, default=20)
    parser.add_argument("--budget", type=int, default=24000, help="residues per step")
    parser.add_argument("--pairs", type=int, default=8, help="CATH pairs per step")
    parser.add_argument("--pair-weight", type=float, default=0.02)
    parser.add_argument("--lr", type=float, default=2e-3)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--max-hit-evalue", type=float, default=1e-2)
    parser.add_argument("--val-fraction", type=float, default=0.1)
    return parser.parse_args()


def load_homolog_pairs(
    path: Path | None, corpus: Cache, n_train: int, max_len: int
) -> list[tuple[int, int]]:
    """Read homologous pairs of training sequences no longer than ``max_len``."""
    if path is None:
        return []
    index = {name: i for i, name in enumerate(corpus.ids)}
    pairs = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            first, second, _ = line.split("\t")
            a, b = index.get(first), index.get(second)
            if a is None or b is None or a >= n_train or b >= n_train:
                continue
            if max(len(corpus.sequences[a]), len(corpus.sequences[b])) <= max_len:
                pairs.append((a, b))
    return pairs


def distillation_loss(
    model: Student | EsmStudent,
    corpus: Cache,
    pairs: list[tuple[int, int]],
    device: str,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Match the teacher's soft alignment of homologous sequence pairs.

    For each residue, the teacher's distribution over the residues of the
    partner sequence plus the null class is the target of the student's
    distribution (Kullback-Leibler divergence, both directions). Also returns
    the regression loss over the same sequences.
    """
    ids = [index for pair in pairs for index in pair]
    tokens, target = corpus.batch(ids, device)
    vectors = model(tokens)
    target = functional.normalize(target, dim=-1)
    total = torch.zeros((), device=device)
    for k in range(len(pairs)):
        len1 = len(corpus.sequences[ids[2 * k]])
        len2 = len(corpus.sequences[ids[2 * k + 1]])
        student = model.scale() * vectors[2 * k, :len1] @ vectors[2 * k + 1, :len2].T
        teacher = corpus.scale * target[2 * k, :len1] @ target[2 * k + 1, :len2].T
        for s_logits, t_logits in ((student, teacher), (student.T, teacher.T)):
            rows = s_logits.shape[0]
            s_full = torch.cat([s_logits, model.null.expand(rows, 1)], dim=1)
            t_full = torch.cat(
                [t_logits, torch.full((rows, 1), corpus.null, device=device)], dim=1
            )
            total = total + functional.kl_div(
                functional.log_softmax(s_full, dim=1),
                functional.softmax(t_full, dim=1),
                reduction="batchmean",
            )
    return total / len(pairs), regression_loss(vectors, target, tokens)


def length_batches(cache: Cache, ids: list[int], budget: int) -> list[list[int]]:
    """Shuffle ids, then batch sequences of similar length up to ``budget`` residues."""
    order = list(ids)
    random.shuffle(order)
    batches: list[list[int]] = []
    for start in range(0, len(order), 4000):
        chunk = sorted(
            order[start : start + 4000], key=lambda i: len(cache.sequences[i])
        )
        batch: list[int] = []
        for index in chunk:
            if batch and len(cache.sequences[index]) * (len(batch) + 1) > budget:
                batches.append(batch)
                batch = []
            batch.append(index)
        if batch:
            batches.append(batch)
    random.shuffle(batches)
    return batches


def regression_loss(
    vectors: torch.Tensor, target: torch.Tensor, tokens: torch.Tensor
) -> torch.Tensor:
    """Mean of one minus the cosine to the teacher vector, over real residues."""
    mask = tokens != PAD
    cosine = (vectors * functional.normalize(target, dim=-1)).sum(-1)
    return (1.0 - cosine)[mask].mean()


def pair_logits(
    model: Student, pairs: list[Pair], source: PairSource
) -> tuple[list[torch.Tensor], list[torch.Tensor], torch.Tensor]:
    """Embed both sequences of every pair.

    Returns the student vectors, the teacher vectors (two per pair, in pair
    order) and the regression loss over these sequences.
    """
    cache = source.cache
    ids = [source.index[seq] for pair in pairs for seq in (pair.seq1, pair.seq2)]
    tokens, target = cache.batch(ids, source.device)
    vectors = model(tokens)
    lengths = [len(cache.sequences[i]) for i in ids]
    student = [vectors[row, :length] for row, length in enumerate(lengths)]
    teacher = [target[row, :length] for row, length in enumerate(lengths)]
    return student, teacher, regression_loss(vectors, target, tokens)


def alignment_loss(
    logits: torch.Tensor, null: torch.Tensor, pair: Pair
) -> tuple[torch.Tensor, int, int]:
    """Cross-entropy in both directions; also top-1 hits and the positive count."""
    len1, len2 = logits.shape
    row_target = torch.full((len1,), len2, device=logits.device)
    col_target = torch.full((len2,), len1, device=logits.device)
    index_i = torch.tensor(pair.ali_i, device=logits.device)
    index_j = torch.tensor(pair.ali_j, device=logits.device)
    close = torch.tensor(pair.close, device=logits.device, dtype=torch.bool)
    row_target[index_i] = torch.where(close, index_j, IGNORE)
    col_target[index_j] = torch.where(close, index_i, IGNORE)
    row_logits = torch.cat([logits, null.expand(len1, 1)], dim=1)
    col_logits = torch.cat([logits.T, null.expand(len2, 1)], dim=1)
    loss = functional.cross_entropy(row_logits, row_target, ignore_index=IGNORE)
    loss = loss + functional.cross_entropy(col_logits, col_target, ignore_index=IGNORE)
    positive = (row_target != IGNORE) & (row_target != len2)
    hits = (logits.argmax(1) == row_target)[positive].sum().item()
    return loss, hits, positive.sum().item()


def pair_losses(
    model: Student, pairs: list[Pair], source: PairSource
) -> tuple[torch.Tensor, torch.Tensor]:
    """Mean alignment loss of the pairs and the regression loss of their sequences."""
    student, _, loss_reg = pair_logits(model, pairs, source)
    total = torch.zeros((), device=source.device)
    for k, pair in enumerate(pairs):
        logits = model.scale() * student[2 * k] @ student[2 * k + 1].T
        total = total + alignment_loss(logits, model.null, pair)[0]
    return total / len(pairs), loss_reg


@torch.no_grad()
def validate(
    model: Student,
    corpus: Cache,
    val_ids: list[int],
    val_pairs: list[Pair],
    source: PairSource,
) -> dict[str, float]:
    """Cosine to the teacher on held-out sequences; top-1 on held-out pairs."""
    model.eval()
    cos_sum, cos_count = 0.0, 0
    ordered = sorted(val_ids, key=lambda i: len(corpus.sequences[i]))
    for start in range(0, len(ordered), 64):
        tokens, target = corpus.batch(ordered[start : start + 64], source.device)
        mask = tokens != PAD
        cosine = (model(tokens) * functional.normalize(target, dim=-1)).sum(-1)
        cos_sum += cosine[mask].sum().item()
        cos_count += mask.sum().item()
    hits = positives = teacher_hits = 0
    ordered_pairs = sorted(val_pairs, key=lambda p: len(p.seq1))
    for start in range(0, len(ordered_pairs), 16):
        batch = ordered_pairs[start : start + 16]
        student, teacher, _ = pair_logits(model, batch, source)
        for k, pair in enumerate(batch):
            logits = student[2 * k] @ student[2 * k + 1].T
            _, pair_hits, pair_positives = alignment_loss(logits, model.null, pair)
            first = functional.normalize(teacher[2 * k], dim=-1)
            second = functional.normalize(teacher[2 * k + 1], dim=-1)
            teacher_hits += alignment_loss(first @ second.T, model.null, pair)[1]
            hits += pair_hits
            positives += pair_positives
    return {
        "cos": cos_sum / max(1, cos_count),
        "top1": hits / max(1, positives),
        "teacher_top1": teacher_hits / max(1, positives),
    }


if __name__ == "__main__":
    raise SystemExit(main())
