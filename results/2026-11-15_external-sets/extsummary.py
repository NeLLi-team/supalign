"""Tables of the external-set evaluation, shared by the notebook.

Reads the per-set score tables written by ``extbench.py`` (``work/runs-ext``)
and the per-set scores of older aligners that ship with the bench 1.0
collection (``<benchmark>/qscore/<method>``).
"""

import json
from pathlib import Path

import polars as pl

PROJECT = Path(__file__).resolve().parents[2]
RUNS = PROJECT / "work" / "runs-ext"
COLLECTION = PROJECT / "data" / "bench" / "external" / "drive5-bench" / "bench1.0"
BENCHES = {"sabre": "SABRE", "ox": "OXBench", "prefab4": "PREFAB 4"}

COLUMNS = ["tool", "bench", "set", "q", "tc", "wall_s", "failed", "unfinished"]

# Runs made here: label -> display name.
LOCAL_TOOLS = {
    "supalign-teacher-gpu": "supalign teacher (GPU embeddings)",
    "supalign-student": "supalign student (CPU)",
    "supalign": "supalign, no model",
    "supalign-fast": "supalign --fast, no model",
    "msaprobs": "MSAProbs 0.9.7",
    "probcons": "ProbCons 1.12",
    "mafft": "MAFFT 7.526 --auto",
    "clustalo": "Clustal Omega 1.2.4",
    "famsa": "FAMSA 2.4.1",
    "kalign": "Kalign 3.6.0",
}
# Scores shipped with the collection: file name -> display name.
PUBLISHED_TOOLS = {
    "mummals": "MUMMALS (2008), shipped scores",
    "mus4": "MUSCLE 4.0, shipped scores",
    "pc1.12": "ProbCons 1.12, shipped scores",
    "probalign": "Probalign 1.0, shipped scores",
    "mafft6.603linsi": "MAFFT 6.603 L-INS-i, shipped scores",
    "kalign2": "Kalign 2.03, shipped scores",
    "clw": "ClustalW, shipped scores",
}


def local_rows() -> pl.DataFrame:
    """Per-set rows of the tools run here."""
    frames = []
    for label, name in LOCAL_TOOLS.items():
        path = RUNS / label / "scores.tsv"
        if path.exists():
            table = pl.read_csv(
                path, separator="\t", schema_overrides={"set": pl.String}
            )
            frames.append(
                table.with_columns(
                    tool=pl.lit(name),
                    failed=pl.col("status") != "ok",
                    unfinished=pl.col("status").is_in(["missing", "running"]),
                )
            )
    return pl.concat(frames).select(COLUMNS)


def published_rows() -> pl.DataFrame:
    """Per-set rows of the older tools, for the sets that have a reference."""
    rows = []
    for bench in BENCHES:
        known = {path.name for path in (COLLECTION / bench / "ref").iterdir()}
        for method, name in PUBLISHED_TOOLS.items():
            text = (COLLECTION / bench / "qscore" / method).read_text(encoding="utf-8")
            for line in text.splitlines():
                fields = dict(part.split("=", 1) for part in line.split(";"))
                # The reference path names the set; test file names vary.
                set_id = fields["Ref"].rsplit("/", 1)[1]
                if set_id in known:
                    q, tc = float(fields["Q"]), float(fields["TC"])
                    rows.append((name, bench, set_id, q, tc, None, False, False))
    return pl.DataFrame(rows, schema=COLUMNS, orient="row").unique(
        ["tool", "bench", "set"]
    )


# Subsets of the sets of a benchmark. ``unseen``: no sequence has a detectable
# homolog among the superfamilies that training could use. ``independent``:
# unseen, and no reference sequence equals a sequence of a cohort family.
SUBSETS = {
    "all": pl.lit(value=True),
    "unseen": pl.col("training_hits") == 0,
    "independent": (pl.col("training_hits") == 0) & (pl.col("cohort_overlap") == 0),
}


def all_rows() -> pl.DataFrame:
    """Rows of every tool, with the two flags of each set (see ``SUBSETS``)."""
    rows = pl.concat([local_rows(), published_rows()], how="vertical_relaxed")
    for name in ("training_homologs.tsv", "cohort_overlap.tsv"):
        flags = pl.read_csv(
            RUNS / name, separator="\t", schema_overrides={"set": pl.String}
        )
        rows = rows.join(flags, on=["bench", "set"], how="left")
    return rows


def summary(rows: pl.DataFrame, *, subset: str = "all") -> pl.DataFrame:
    """Mean Q and TC per benchmark and tool, one row per tool.

    A set that a tool run here failed on scores zero; a benchmark that a tool
    has not finished is left empty. ``subset`` is a key of ``SUBSETS``.
    """
    rows = rows.filter(SUBSETS[subset])
    table = rows.group_by("tool", "bench").agg(
        pl.len().alias("sets"),
        pl.col("q").mean().round(4),
        pl.col("tc").mean().round(4),
        pl.col("wall_s").sum().round(0).cast(pl.Int64).alias("s"),
        pl.col("failed").sum().alias("failures"),
        pl.col("unfinished").any().alias("unfinished"),
    )
    # A benchmark that a tool has not finished is left empty.
    table = table.filter(~pl.col("unfinished"))
    order = {
        name: i
        for i, name in enumerate([*LOCAL_TOOLS.values(), *PUBLISHED_TOOLS.values()])
    }
    out = pl.DataFrame({"tool": [name for name in order if name in set(table["tool"])]})
    for bench, title in BENCHES.items():
        part = table.filter(pl.col("bench") == bench).select(
            "tool",
            pl.col("q").alias(f"{title} Q"),
            pl.col("tc").alias(f"{title} TC"),
            pl.when(pl.col("s") > 0).then(pl.col("s")).alias(f"{title} s"),
        )
        out = out.join(part, on="tool", how="left")
    return out


def set_counts(rows: pl.DataFrame) -> pl.DataFrame:
    """Number of sets per benchmark in each subset of ``SUBSETS``."""
    one_tool = rows.filter(pl.col("tool") == LOCAL_TOOLS["supalign"])
    return (
        one_tool.group_by("bench")
        .agg(
            pl.len().alias("sets"),
            (pl.col("cohort_overlap") > 0).sum().alias("share a cohort sequence"),
            SUBSETS["unseen"].sum().alias("unseen"),
            SUBSETS["independent"].sum().alias("independent"),
        )
        .with_columns(pl.col("bench").replace(BENCHES))
        .sort("bench")
    )


def paired(rows: pl.DataFrame, tool_a: str, tool_b: str) -> pl.DataFrame:
    """Per-set differences ``tool_a - tool_b`` in Q, with a Wilcoxon test."""
    from scipy.stats import wilcoxon  # noqa: PLC0415  # only this report needs scipy

    both = rows.filter(pl.col("tool").is_in([tool_a, tool_b]))
    wide = both.pivot(on="tool", index=["bench", "set"], values="q")
    out = []
    for bench, title in BENCHES.items():
        # A benchmark is compared only when both tools finished every set of
        # it that is in ``rows``: a partial run can hold the easier sets.
        selected = both.filter(pl.col("bench") == bench)
        part = wide.filter(pl.col("bench") == bench)
        complete = part.drop_nulls().height == part.height and part.height > 0
        if not complete or selected["unfinished"].any():
            continue
        delta = (part[tool_a] - part[tool_b]).to_numpy()
        test = wilcoxon(delta) if (delta != 0).any() else None
        out.append(
            {
                "benchmark": title,
                "sets": len(delta),
                "mean difference in Q": round(float(delta.mean()), 4),
                "better": int((delta > 0).sum()),
                "worse": int((delta < 0).sum()),
                "equal": int((delta == 0).sum()),
                "p": f"{test.pvalue:.1e}" if test else "n/a",
            }
        )
    return pl.DataFrame(out)


def scorer_check(rows: pl.DataFrame) -> pl.DataFrame:
    """Compare MAFFT run here with the shipped MAFFT 6.603 L-INS-i scores.

    The two MAFFT versions give the same alignment for many sets. Where they
    do, the score computed here must equal the shipped ``qscore`` value, which
    is printed with three digits.
    """
    mine, shipped = LOCAL_TOOLS["mafft"], PUBLISHED_TOOLS["mafft6.603linsi"]
    wide = (
        rows.filter(pl.col("tool").is_in([mine, shipped]))
        .pivot(on="tool", index=["bench", "set"], values=["q", "tc"])
        .drop_nulls()
    )
    same_q = (pl.col(f"q_{mine}") - pl.col(f"q_{shipped}")).abs() < 0.0006
    same_tc = (pl.col(f"tc_{mine}") - pl.col(f"tc_{shipped}")).abs() < 0.0006
    return (
        wide.group_by("bench")
        .agg(
            pl.len().alias("sets"),
            same_q.sum().alias("same Q"),
            (same_q & same_tc).sum().alias("same Q and TC"),
            (same_q & ~same_tc).sum().alias("same Q, other TC"),
        )
        .with_columns(pl.col("bench").replace(BENCHES))
        .sort("bench")
    )


def dominance(rows: pl.DataFrame, *, subset: str = "all") -> pl.DataFrame:
    """For every other tool run here and benchmark: the supalign mode that beats it.

    A supalign mode beats a tool on a benchmark when it is faster and has a
    higher mean Q and a mean TC that is not lower. The cell names the fastest
    such mode, or ``none``. Shipped scores have no times and are left out, as
    are benchmarks that a tool did not finish.
    """
    table = (
        rows.filter(SUBSETS[subset] & pl.col("wall_s").is_not_null())
        .group_by("tool", "bench")
        .agg(
            pl.col("q").mean(),
            pl.col("tc").mean(),
            pl.col("wall_s").sum(),
            pl.col("unfinished").any(),
        )
        .filter(~pl.col("unfinished"))
        .to_dicts()
    )
    mine = [row for row in table if row["tool"].startswith("supalign")]
    others = [name for name in LOCAL_TOOLS.values() if not name.startswith("supalign")]
    out = []
    for tool in others:
        line = {"tool": tool}
        for bench, title in BENCHES.items():
            theirs = [r for r in table if r["tool"] == tool and r["bench"] == bench]
            if not theirs:
                line[title] = None
                continue
            better = [
                r
                for r in mine
                if r["bench"] == bench
                and r["wall_s"] < theirs[0]["wall_s"]
                and r["q"] > theirs[0]["q"]
                and r["tc"] >= theirs[0]["tc"]
            ]
            fastest = min(better, key=lambda r: r["wall_s"], default=None)
            line[title] = (
                fastest["tool"].removeprefix("supalign") if fastest else "none"
            )
        out.append(line)
    return pl.DataFrame(out)


def run_records() -> pl.DataFrame:
    """One row per run made here: start, source revision, binary, cores."""
    records = []
    for label, name in LOCAL_TOOLS.items():
        path = RUNS / label / "provenance.json"
        if path.exists():
            record = json.loads(path.read_text(encoding="utf-8"))
            record["supalign_binary_sha256"] = record["supalign_binary_sha256"][:16]
            record["git_revision"] = record["git_revision"][:12]
            records.append({"tool": name, **record})
    return pl.DataFrame(records).drop("label")


def markdown_table(rows: pl.DataFrame, *, subset: str = "all") -> str:
    """The summary as a Markdown table, for the README and the wiki."""
    table = summary(rows, subset=subset)
    header = ["Tool"]
    for title in BENCHES.values():
        header += [f"{title} Q", "TC"]
    lines = [
        "| " + " | ".join(header) + " |",
        "| --- |" + " ---: |" * (len(header) - 1),
    ]
    for row in table.iter_rows(named=True):
        cells = [row["tool"]]
        for title in BENCHES.values():
            q, tc = row[f"{title} Q"], row[f"{title} TC"]
            cells += ["n/a", "n/a"] if q is None else [f"{q:.3f}", f"{tc:.3f}"]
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
    """Write the result tables into the README and the wiki landing page."""
    rows = all_rows()
    for path in (PROJECT / "README.md", PROJECT / "doc" / "index.md"):
        update_marked_block(path, "external-all", markdown_table(rows))
        independent = markdown_table(rows, subset="independent")
        update_marked_block(path, "external-independent", independent)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
