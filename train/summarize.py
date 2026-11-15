"""Print the summary tables for the training-data methods note as Markdown."""

import gzip
import json

import numpy as np
import polars as pl

from common import (
    DATA_DIR,
    DOMAINS_TSV,
    HIT_SUPERFAMILIES_TSV,
    HIT_TOPOLOGIES_TSV,
    PAIR_FLAGS_TSV,
    PAIR_SCORES_TSV,
    PAIRS_JSONL,
)

SUMMARY_MD = DATA_DIR / "summary.md"
DECILES = np.arange(0, 101, 10)


def main() -> int:
    """Compute all summary numbers and write them to ``summary.md``."""
    domains = pl.read_csv(DOMAINS_TSV, separator="\t")
    scores = pl.read_csv(PAIR_SCORES_TSV, separator="\t")
    flags = pl.read_csv(PAIR_FLAGS_TSV, separator="\t")
    kept = scores.filter(pl.col("kept") == 1).join(
        flags.join(close_counts(), on="pair_id"), on="pair_id"
    )
    sections = [
        counts_table(domains, scores, kept),
        quantile_table("Sequence identity of kept pairs (aligned)", kept, "seqid"),
        quantile_table("max(TM1, TM2) of kept pairs", kept.with_columns(
            pl.max_horizontal("tm1", "tm2").alias("tm_max")), "tm_max"),
        quantile_table("max(TM1, TM2) of all sampled pairs", scores.with_columns(
            pl.max_horizontal("tm1", "tm2").alias("tm_max")), "tm_max"),
        group_table(kept),
        hit_table(domains),
    ]  # fmt: skip
    text = "\n\n".join(sections) + "\n"
    SUMMARY_MD.write_text(text, encoding="utf-8")
    print(text)
    return 0


def close_counts() -> pl.DataFrame:
    """Count aligned residue pairs that TMalign marked close, per kept pair."""
    rows = []
    with gzip.open(PAIRS_JSONL, "rt") as handle:
        for line in handle:
            record = json.loads(line)
            rows.append((record["pair_id"], sum(record["ali"]["close"])))
    return pl.DataFrame(rows, schema=["pair_id", "n_close"], orient="row")


def counts_table(
    domains: pl.DataFrame, scores: pl.DataFrame, kept: pl.DataFrame
) -> str:
    """Return domain and pair counts as a Markdown table."""
    lines = ["| quantity | value |", "| --- | --- |"]
    lines += [
        f"| domains parsed | {domains.height} |",
        f"| superfamilies | {domains['cath_superfamily'].n_unique()} |",
        f"| topologies | {domains['cath_topology'].n_unique()} |",
        f"| architectures | {domains['cath_architecture'].n_unique()} |",
    ]
    for kind in ("superfamily", "topology"):
        sampled = scores.filter(pl.col("kind") == kind).height
        n_kept = kept.filter(pl.col("kind") == kind).height
        lines.append(f"| {kind} pairs sampled / kept | {sampled} / {n_kept} |")
    lines.append(f"| all pairs sampled / kept | {scores.height} / {kept.height} |")
    return "\n".join(lines)


def quantile_table(title: str, frame: pl.DataFrame, column: str) -> str:
    """Return min, deciles and max of a column as a Markdown table."""
    values = np.percentile(frame[column].to_numpy(), DECILES)
    header = "| " + " | ".join(f"p{p}" for p in DECILES) + " |"
    row = "| " + " | ".join(f"{v:.3f}" for v in values) + " |"
    divider = "| " + " | ".join("---" for _ in DECILES) + " |"
    return f"{title} (n={frame.height})\n\n{header}\n{divider}\n{row}"


def group_table(kept: pl.DataFrame) -> str:
    """Return pair counts and aligned-residue totals per flag group."""
    groups = {
        "all kept": kept,
        "superfamily kind": kept.filter(pl.col("kind") == "superfamily"),
        "topology kind": kept.filter(pl.col("kind") == "topology"),
        "sf_clean": kept.filter(pl.col("sf_clean") == 1),
        "topo_clean": kept.filter(pl.col("topo_clean") == 1),
        "sf_clean and superfamily kind": kept.filter(
            (pl.col("sf_clean") == 1) & (pl.col("kind") == "superfamily")
        ),
        "topo_clean and topology kind": kept.filter(
            (pl.col("topo_clean") == 1) & (pl.col("kind") == "topology")
        ),
    }
    lines = [
        "| group | pairs | fraction of kept | aligned residue pairs | close (<5 A) |",
        "| --- | --- | --- | --- | --- |",
    ]
    lines += [
        f"| {name} | {g.height} | {g.height / kept.height:.3f} | "
        f"{g['aligned_len'].sum()} | {g['n_close'].sum()} |"
        for name, g in groups.items()
    ]
    return "\n".join(lines)


def hit_table(domains: pl.DataFrame) -> str:
    """Return how many superfamilies and topologies the benchmarks hit."""
    hit_sf = pl.read_csv(HIT_SUPERFAMILIES_TSV, separator="\t")
    hit_topology = pl.read_csv(HIT_TOPOLOGIES_TSV, separator="\t")
    n_sf = domains["cath_superfamily"].n_unique()
    n_topology = domains["cath_topology"].n_unique()
    return "\n".join([
        "| benchmark-homologous | count | of total |",
        "| --- | --- | --- |",
        f"| superfamilies | {hit_sf.height} | {n_sf} |",
        f"| topologies | {hit_topology.height} | {n_topology} |",
    ])  # fmt: skip


if __name__ == "__main__":
    raise SystemExit(main())
