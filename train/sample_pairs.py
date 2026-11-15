"""Sample domain pairs within superfamilies and across superfamilies of a topology.

(a) Per superfamily: all pairs if at most 200, else 200 random distinct pairs.
(b) Per topology with two or more superfamilies: up to 40 random pairs of
    domains from different superfamilies.
The seed is ``SAMPLING_SEED`` from ``common``.
"""

import logging
from itertools import combinations

import numpy as np
import polars as pl

from common import (
    DOMAINS_TSV,
    PAIRS_SAMPLED_TSV,
    SAMPLING_SEED,
    atomic_path,
    configure_logging,
)

logger = logging.getLogger(__name__)

MAX_PAIRS_PER_SUPERFAMILY = 200
MAX_PAIRS_PER_TOPOLOGY = 40

Pair = tuple[str, str]


def main() -> int:
    """Sample pairs and write ``pairs_sampled.tsv``; rerunnable."""
    configure_logging()
    domains = pl.read_csv(DOMAINS_TSV, separator="\t").sort("domain_id")
    rng = np.random.default_rng(SAMPLING_SEED)
    superfamily_pairs = sample_within_superfamilies(domains, rng)
    topology_pairs = sample_across_superfamilies(domains, rng)
    logger.info(
        "seed=%d superfamily pairs=%d topology pairs=%d",
        SAMPLING_SEED,
        len(superfamily_pairs),
        len(topology_pairs),
    )
    with (
        atomic_path(PAIRS_SAMPLED_TSV) as tmp_path,
        tmp_path.open("w", encoding="ascii") as handle,
    ):
        handle.write("pair_id\tid1\tid2\tkind\n")
        for kind, pairs in (
            ("superfamily", superfamily_pairs),
            ("topology", topology_pairs),
        ):
            for id1, id2 in pairs:
                handle.write(f"{id1}_{id2}\t{id1}\t{id2}\t{kind}\n")
    return 0


def sample_within_superfamilies(
    domains: pl.DataFrame, rng: np.random.Generator
) -> list[Pair]:
    """Return pairs of domains that share a superfamily."""
    pairs = []
    for _, members in sorted(domains.group_by("cath_superfamily")):
        group = members.sort("domain_id")
        ids = group["domain_id"].to_list()
        n_total = len(ids) * (len(ids) - 1) // 2
        if n_total <= MAX_PAIRS_PER_SUPERFAMILY:
            pairs += list(combinations(ids, 2))
            continue
        rows, cols = np.triu_indices(len(ids), k=1)
        chosen = rng.choice(n_total, MAX_PAIRS_PER_SUPERFAMILY, replace=False)
        pairs += [(ids[rows[k]], ids[cols[k]]) for k in sorted(chosen.tolist())]
    return pairs


def sample_across_superfamilies(
    domains: pl.DataFrame, rng: np.random.Generator
) -> list[Pair]:
    """Return pairs of domains from different superfamilies of one topology."""
    pairs = []
    for _, members in sorted(domains.group_by("cath_topology")):
        group = members.sort("domain_id")
        ids = group["domain_id"].to_list()
        superfamilies = group["cath_superfamily"].to_list()
        if len(set(superfamilies)) < 2:
            continue
        pairs += sample_topology(ids, superfamilies, rng)
    return pairs


def sample_topology(
    ids: list[str], superfamilies: list[str], rng: np.random.Generator
) -> list[Pair]:
    """Pick up to ``MAX_PAIRS_PER_TOPOLOGY`` cross-superfamily pairs."""
    sizes = np.unique(superfamilies, return_counts=True)[1]
    n_cross = (len(ids) ** 2 - int(np.sum(sizes**2))) // 2
    if n_cross <= MAX_PAIRS_PER_TOPOLOGY:
        return [
            (ids[i], ids[j])
            for i, j in combinations(range(len(ids)), 2)
            if superfamilies[i] != superfamilies[j]
        ]
    chosen: set[tuple[int, int]] = set()
    while len(chosen) < MAX_PAIRS_PER_TOPOLOGY:
        i, j = sorted(rng.choice(len(ids), 2, replace=False).tolist())
        if superfamilies[i] != superfamilies[j]:
            chosen.add((i, j))
    return [(ids[i], ids[j]) for i, j in sorted(chosen)]


if __name__ == "__main__":
    raise SystemExit(main())
