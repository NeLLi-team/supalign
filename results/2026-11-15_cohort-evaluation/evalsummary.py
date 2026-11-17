"""Tables and figures of the cohort evaluation, shared by the notebook.

Reads the per-family score tables of the tools run here (``work/runs/*``) and
the frozen per-family table of the ARIES comparison in nelli-bio-bench. A
family that a tool failed on, or did not finish, scores zero.
"""

import hashlib
import json
from pathlib import Path

import polars as pl

PROJECT = Path(__file__).resolve().parents[2]
RUNS = PROJECT / "work" / "runs"
DATASETS = ("BAliBASE", "HOMSTRAD", "QuanTest2")
N_FAMILIES = {"BAliBASE": 218, "HOMSTRAD": 571, "QuanTest2": 151}

# Statuses of a family that a tool has not finished: not run, interrupted, or
# without a record. A dataset with such a family is not reported or compared.
UNFINISHED = ("pending", "running", "missing")

# Runs made here: label -> display name.
LOCAL_TOOLS = {
    "final-teacher-gpu": "supalign teacher (GPU embeddings)",
    "final-teacher-cpu": "supalign teacher (CPU)",
    "final-student": "supalign student (CPU)",
    "final-classical": "supalign, no model",
    "final-fast": "supalign --fast, no model",
    "base-msaprobs": "MSAProbs 0.9.7",
    "base-mafft": "MAFFT 7.526 --auto",
    "base-clustalo": "Clustal Omega 1.2.4",
    "base-famsa": "FAMSA 2.4.1",
    "base-kalign": "Kalign 3.6.0",
}
# Tools taken from the nelli-bio-bench table (same host, 8 threads).
FROZEN_TOOLS = {
    "aries": "ARIES (GPU)",
    "PlaitMSA": "PlaitMSA",
    "Column Accord": "Column Accord",
    "PosteriorWeaveGPU": "PosteriorWeaveGPU (GPU)",
    "pmsa 0.1.0": "pmsa 0.1.0",
    "muscle": "MUSCLE 5.3",
}


def split_of(key: str) -> str:
    """Dev or test split of a family, as in ``bench/evalmsa.py``."""
    digest = hashlib.sha1(key.encode(), usedforsecurity=False).digest()
    return "dev" if digest[0] * 100 // 256 < 30 else "test"


def frozen_table() -> pl.DataFrame:
    """Per-family rows of the tools measured in nelli-bio-bench."""
    path = max((PROJECT / "data" / "bench").glob("baselines-paper-families-*.json"))
    rows = []
    for row in json.loads(path.read_text(encoding="utf-8")):
        if row["tool"] not in FROZEN_TOOLS:
            continue
        key = f"{row['dataset']}-{row['family']}"
        rows.append(
            {
                "tool": FROZEN_TOOLS[row["tool"]],
                "dataset": row["dataset"],
                "key": key,
                "split": split_of(key),
                "status": row["status"],
                "sp": float(row["paper_sp"]),
                "tc": float(row["paper_tc"]),
                "wall_s": float(row["wall_s"] or 0.0),
            }
        )
    return pl.DataFrame(rows)


def local_table() -> pl.DataFrame:
    """Per-family rows of the tools run in this project."""
    frames = []
    for label, name in LOCAL_TOOLS.items():
        path = RUNS / label / "scores-all.tsv"
        if not path.exists():
            continue
        frame = pl.read_csv(path, separator="\t").select(
            pl.lit(name).alias("tool"),
            "dataset",
            "key",
            "split",
            "status",
            pl.col("sp").cast(pl.Float64),
            pl.col("tc_strict").cast(pl.Float64).alias("tc"),
            pl.col("wall_s").cast(pl.Float64),
        )
        frames.append(frame)
    return pl.concat(frames)


def cohort() -> pl.DataFrame:
    """The families of the cohort, from its manifest: dataset, key and split."""
    path = PROJECT / "data" / "bench" / "paper940" / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    return pl.DataFrame(
        [
            {
                "dataset": row["dataset"],
                "key": row["key"],
                "split": split_of(row["key"]),
            }
            for row in manifest["families"]
        ]
    )


def all_rows() -> pl.DataFrame:
    """Per-family rows of every tool, on the grid of cohort families.

    A tool gets one row for every family of each dataset it has results for.
    A family without a result is added with status ``pending``, and a result
    whose status is not ``ok`` scores zero, whatever the source table holds.
    """
    rows = pl.concat([local_table(), frozen_table()])
    if rows.select("tool", "key").is_duplicated().any():
        raise ValueError("a tool has two rows for one family")
    grid = rows.select("tool", "dataset").unique().join(cohort(), on="dataset")
    scored = pl.col("status") == "ok"
    return grid.join(
        rows.drop("dataset", "split"), on=["tool", "key"], how="left"
    ).with_columns(
        pl.col("status").fill_null("pending"),
        pl.when(scored).then(pl.col("sp")).otherwise(0.0).alias("sp"),
        pl.when(scored).then(pl.col("tc")).otherwise(0.0).alias("tc"),
        pl.col("wall_s").fill_null(0.0),
    )


def summary(rows: pl.DataFrame, split: str | None = None) -> pl.DataFrame:
    """Mean SP and TC and summed wall time per tool and dataset.

    Means divide by the number of families of the dataset (or of the split),
    so a missing or failed family counts as zero. ``complete`` is false when
    a tool has no terminal result for some family.
    """
    if split is not None:
        rows = rows.filter(pl.col("split") == split)
    families = cohort()
    if split is not None:
        families = families.filter(pl.col("split") == split)
    sizes = families.group_by("dataset").agg(pl.len().alias("n_families"))
    return (
        rows.group_by("tool", "dataset")
        .agg(
            pl.col("sp").sum().alias("sp_sum"),
            pl.col("tc").sum().alias("tc_sum"),
            pl.col("wall_s").sum().alias("wall_s"),
            (pl.col("status") == "ok").sum().alias("n_ok"),
            (~pl.col("status").is_in(UNFINISHED)).sum().alias("n_terminal"),
        )
        .join(sizes, on="dataset")
        .with_columns(
            (pl.col("sp_sum") / pl.col("n_families")).alias("SP"),
            (pl.col("tc_sum") / pl.col("n_families")).alias("TC"),
            (pl.col("n_terminal") == pl.col("n_families")).alias("complete"),
        )
        .select(
            "tool", "dataset", "SP", "TC", "wall_s", "n_ok", "n_families", "complete"
        )
    )


def wide(table: pl.DataFrame) -> pl.DataFrame:
    """One row per tool: SP, TC and wall time of each dataset side by side.

    Results of incomplete tool and dataset combinations are left empty.
    """
    table = table.filter(pl.col("complete"))
    frames = None
    for dataset in DATASETS:
        part = table.filter(pl.col("dataset") == dataset).select(
            "tool",
            pl.col("SP").round(4).alias(f"{dataset} SP"),
            pl.col("TC").round(4).alias(f"{dataset} TC"),
            pl.col("wall_s").round(0).cast(pl.Int64).alias(f"{dataset} s"),
        )
        frames = (
            part
            if frames is None
            else frames.join(part, on="tool", how="full", coalesce=True)
        )
    order = {
        name: i
        for i, name in enumerate([*LOCAL_TOOLS.values(), *FROZEN_TOOLS.values()])
    }
    return frames.sort(pl.col("tool").replace_strict(order, default=99))


def provenance() -> str:
    """Execution time, source revision, versions and the run provenance file."""
    import datetime  # noqa: PLC0415  # used by this report function only
    import subprocess  # noqa: PLC0415  # used by this report function only
    import sys  # noqa: PLC0415  # used by this report function only

    def git(*args: str) -> str:
        done = subprocess.run(
            ["git", *args], capture_output=True, text=True, check=True, cwd=PROJECT
        )
        return done.stdout.strip()

    here = Path(__file__).resolve().parent
    now = datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds")
    dirty = bool(git("status", "--porcelain", "--untracked-files=no"))
    lines = [
        f"executed (UTC): {now}",
        f"git revision: {git('rev-parse', 'HEAD')} (uncommitted changes: {dirty})",
        f"python {sys.version.split()[0]}, polars {pl.__version__}",
        "command: jupyter nbconvert --to notebook --execute --inplace evaluation.ipynb",
        "--- tool versions (provenance.txt of the last driver call) ---",
        (here / "provenance.txt").read_text(encoding="utf-8").strip(),
    ]
    return "\n".join(lines)


def frontier(rows: pl.DataFrame, metric: str = "SP") -> pl.DataFrame:
    """Tools on the accuracy-time frontier of each dataset.

    A tool is on the frontier when no other tool with a complete result on
    that dataset is at least as fast and at least as accurate, and better in
    one of the two. One row per frontier tool, fastest first.
    """
    table = summary(rows).filter(pl.col("complete"))
    out = []
    for dataset in DATASETS:
        part = table.filter(pl.col("dataset") == dataset).to_dicts()
        for tool in sorted(part, key=lambda row: row["wall_s"]):
            dominated = any(
                other["wall_s"] <= tool["wall_s"]
                and other[metric] >= tool[metric]
                and (other["wall_s"] < tool["wall_s"] or other[metric] > tool[metric])
                for other in part
            )
            if not dominated:
                out.append(
                    {
                        "dataset": dataset,
                        "tool": tool["tool"],
                        "time (s)": round(tool["wall_s"]),
                        metric: round(tool[metric], 4),
                    }
                )
    return pl.DataFrame(out)


def dominance(rows: pl.DataFrame, split: str | None = None) -> pl.DataFrame:
    """For every other tool and dataset: the supalign mode that beats it.

    A supalign mode beats a tool on a dataset when it is faster and has a
    higher mean SP and a higher mean TC, on all families or on one split. The
    cell names the fastest such mode, or ``none``. Datasets that the other
    tool did not finish are left empty.
    """
    table = summary(rows, split).filter(pl.col("complete")).to_dicts()
    mine = [row for row in table if row["tool"].startswith("supalign")]
    others = sorted({row["tool"] for row in table} - {row["tool"] for row in mine})
    out = []
    for tool in others:
        line = {"tool": tool}
        for dataset in DATASETS:
            theirs = [r for r in table if r["tool"] == tool and r["dataset"] == dataset]
            if not theirs:
                line[dataset] = None
                continue
            better = [
                r
                for r in mine
                if r["dataset"] == dataset
                and r["wall_s"] < theirs[0]["wall_s"]
                and r["SP"] > theirs[0]["SP"]
                and r["TC"] > theirs[0]["TC"]
            ]
            fastest = min(better, key=lambda r: r["wall_s"], default=None)
            line[dataset] = (
                fastest["tool"].removeprefix("supalign") if fastest else "none"
            )
        out.append(line)
    return pl.DataFrame(out)


def run_records() -> pl.DataFrame:
    """One row per timed run made here: start, source revision, binary, cores."""
    records = []
    for label, name in LOCAL_TOOLS.items():
        path = RUNS / label / "provenance.json"
        if path.exists():
            record = json.loads(path.read_text(encoding="utf-8"))
            record["supalign_binary_sha256"] = record["supalign_binary_sha256"][:16]
            record["git_revision"] = record["git_revision"][:12]
            records.append({"tool": name, **record})
    return pl.DataFrame(records).drop("label")


def paired(
    rows: pl.DataFrame, tool_a: str, tool_b: str, split: str | None = None
) -> pl.DataFrame:
    """Per-family differences ``tool_a - tool_b`` with a Wilcoxon signed-rank test.

    One row per dataset and metric: the mean difference, the number of
    families where ``tool_a`` is better, worse or equal, and the two-sided
    p-value. ``rows`` comes from ``all_rows``, so both tools have a row for
    every family of a dataset, and a failed family counts as zero.
    """
    from scipy.stats import wilcoxon  # noqa: PLC0415  # only this function needs scipy

    if split is not None:
        rows = rows.filter(pl.col("split") == split)
    pending = pl.col("status").is_in(UNFINISHED)
    first = rows.filter(pl.col("tool") == tool_a).select(
        "dataset",
        "key",
        pl.col("sp").alias("sp_a"),
        pl.col("tc").alias("tc_a"),
        pending.alias("pending_a"),
    )
    second = rows.filter(pl.col("tool") == tool_b).select(
        "key",
        pl.col("sp").alias("sp_b"),
        pl.col("tc").alias("tc_b"),
        pending.alias("pending_b"),
    )
    joined = first.join(second, on="key")
    out = []
    for dataset in DATASETS:
        part = joined.filter(pl.col("dataset") == dataset)
        # A dataset that one of the tools did not finish is not compared.
        if part.height == 0 or (part["pending_a"] | part["pending_b"]).any():
            continue
        for metric in ("sp", "tc"):
            diff = (part[f"{metric}_a"] - part[f"{metric}_b"]).to_numpy()
            p_value = wilcoxon(diff).pvalue if (diff != 0).any() else 1.0
            out.append(
                {
                    "dataset": dataset,
                    "metric": metric.upper(),
                    "families": part.height,
                    "mean difference": round(float(diff.mean()), 4),
                    "better": int((diff > 1e-9).sum()),
                    "worse": int((diff < -1e-9).sum()),
                    "equal": int((abs(diff) <= 1e-9).sum()),
                    "p": f"{p_value:.1e}",
                }
            )
    return pl.DataFrame(out)


def balibase_sets(rows: pl.DataFrame) -> pl.DataFrame:
    """Mean SP and TC per BAliBASE reference set, for tools with every family."""
    bali = rows.filter(pl.col("dataset") == "BAliBASE").with_columns(
        ("RV" + pl.col("key").str.slice(11, 2)).alias("set")
    )
    by_set = bali.group_by("tool", "set").agg(
        pl.col("sp").mean().round(3).alias("SP"),
        pl.col("tc").mean().round(3).alias("TC"),
        pl.len().alias("n"),
    )
    complete = by_set.filter(pl.col("n") == pl.col("n").max().over("set"))
    table = complete.sort("set").pivot(on="set", index="tool", values=["SP", "TC"])
    return table.sort("SP_RV11", descending=True)


def pareto_figure(rows: pl.DataFrame, stem: Path) -> None:
    """Draw mean SP against summed wall time, one panel per dataset.

    Writes ``<stem>.png`` and ``<stem>.svg``. Points carry numbers; the key
    is below the panels. supalign modes are circles in the accent colour;
    other tools are grey squares.
    """
    import sys  # noqa: PLC0415  # path setup for the style module

    import matplotlib.pyplot as plt  # noqa: PLC0415  # only the figure needs it

    sys.path.insert(0, str(Path.home() / ".agents/skills/beautiful-data-viz/assets"))
    from beautiful_style import set_beautiful_style  # noqa: PLC0415  # house style

    cfg = set_beautiful_style(medium="paper")
    table = summary(rows).filter(pl.col("complete"))
    names = [*LOCAL_TOOLS.values(), *FROZEN_TOOLS.values()]
    present = set(table["tool"].to_list())
    number = {name: i + 1 for i, name in enumerate(n for n in names if n in present)}
    key_columns = 4
    key_rows = -(-len(number) // key_columns)
    fig = plt.figure(figsize=(10.5, 3.9 + 0.25 * key_rows))
    grid = fig.add_gridspec(2, 3, height_ratios=[3.9, 0.25 * key_rows])
    axes = [fig.add_subplot(grid[0, column]) for column in range(3)]
    for ax, dataset in zip(axes, DATASETS, strict=True):
        for row in table.filter(pl.col("dataset") == dataset).iter_rows(named=True):
            mine = row["tool"].startswith("supalign")
            ax.scatter(
                row["wall_s"],
                row["SP"],
                s=130,
                marker="o" if mine else "s",
                facecolor=cfg.accent if mine else "0.88",
                edgecolor=cfg.accent if mine else "0.45",
                linewidth=0.8,
                zorder=3 if mine else 2,
            )
            ax.annotate(
                str(number[row["tool"]]),
                (row["wall_s"], row["SP"]),
                ha="center",
                va="center",
                fontsize=7,
                color="white" if mine else "0.15",
                zorder=4,
            )
        ax.set_xscale("log")
        ax.set_xlabel("summed wall time, 8 threads (s)")
        ax.set_ylabel("mean SP")
        ax.text(
            0.98,
            0.03,
            dataset,
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=10,
        )
    key = fig.add_subplot(grid[1, :])
    key.axis("off")
    for name, index in number.items():
        mine = name.startswith("supalign")
        column, row = divmod(index - 1, key_rows)
        key.text(
            column / key_columns,
            1.0 - (row + 0.5) / key_rows,
            f"{index:>2}  {name}",
            transform=key.transAxes,
            va="center",
            fontsize=8,
            color=cfg.accent if mine else "0.25",
        )
    fig.tight_layout()
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    fig.savefig(stem.with_suffix(".svg"))
    plt.show()


def markdown_table(rows: pl.DataFrame, split: str | None = None) -> str:
    """The wide summary as a Markdown table, for the README and the wiki."""
    table = wide(summary(rows, split))
    header = ["Tool"]
    for dataset in DATASETS:
        header += [f"{dataset} SP", "TC", "time (s)"]
    lines = [
        "| " + " | ".join(header) + " |",
        "| --- |" + " ---: |" * (len(header) - 1),
    ]
    for row in table.iter_rows(named=True):
        cells = [row["tool"]]
        for dataset in DATASETS:
            sp, tc, wall = (row[f"{dataset} {key}"] for key in ("SP", "TC", "s"))
            if sp is None:
                cells += ["n/a", "n/a", "n/a"]
            else:
                cells += [f"{sp:.3f}", f"{tc:.3f}", f"{wall:d}"]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def update_marked_block(path: Path, name: str, content: str) -> None:
    """Replace the text between ``<!-- name:start -->`` and ``<!-- name:end -->``."""
    start, end = f"<!-- {name}:start -->", f"<!-- {name}:end -->"
    text = path.read_text(encoding="utf-8")
    head, _, rest = text.partition(start)
    _, _, tail = rest.partition(end)
    if not rest or not tail:
        raise ValueError(f"{path}: markers of block {name!r} not found")
    path.write_text(f"{head}{start}\n{content}\n{end}{tail}", encoding="utf-8")


def main() -> int:
    """Write the result tables into the README and the wiki landing page.

    The README shows the table of all families; the wiki page also shows the
    table of the held-out test split.
    """
    rows = all_rows()
    wiki = PROJECT / "doc" / "index.md"
    for path in (PROJECT / "README.md", wiki):
        update_marked_block(path, "results-all", markdown_table(rows))
    update_marked_block(wiki, "results-test", markdown_table(rows, "test"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
