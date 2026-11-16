#!/usr/bin/env python3
"""Run and score aligners on the 940-family cohort of the ARIES comparison.

Subcommands:

* ``prepare``: copy inputs, references and the manifest from the read-only
  nelli-bio-bench data directory, and freeze its per-family baseline table.
* ``run``: call a tool once per family (``{in}``, ``{out}``, ``{threads}`` in the
  command template), pinned to given cores, and record wall time and status.
* ``score``: score a tool's outputs and print dataset means per split.

The dev split (30% of families, by a hash of the family key) is the only data
used for tuning. The test split and the full cohort are for reporting.
"""

import argparse
import hashlib
import json
import logging
import os
import shlex
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import msascore

logger = logging.getLogger("evalmsa")

PROJECT = Path(__file__).resolve().parent.parent
# Timed runs point both directories at a RAM disk, so that file access on the
# slow scratch disk does not enter the wall times.
COHORT = Path(
    os.environ.get("SUPALIGN_COHORT", PROJECT / "data" / "bench" / "paper940")
)
RUNS = Path(os.environ.get("SUPALIGN_RUNS", PROJECT / "work" / "runs"))
# The benchmark campaign whose cohort is copied: a sibling checkout by default.
SOURCE = Path(os.environ.get("NELLI_BIO_BENCH", PROJECT.parent / "nelli-bio-bench"))
SOURCE_DATA = SOURCE / "data" / "aries-paper-20261114"
SOURCE_BASELINES = (
    SOURCE / "work" / "aries-benchmark-20261114" / "paper" / "paper-families.json"
)
DATASETS = ("BAliBASE", "HOMSTRAD", "QuanTest2")
DEV_PERCENT = 30


@dataclass(frozen=True)
class Family:
    """One benchmark family and the files that belong to it."""

    key: str
    dataset: str
    name: str
    n_sequences: int
    cap_s: int
    core: tuple[bool, ...]
    arena_comparable: bool

    @property
    def input_path(self) -> Path:
        """Unaligned input FASTA."""
        return COHORT / "inputs" / self.key / self.name / "in.fasta"

    @property
    def reference_path(self) -> Path:
        """Reference alignment that pairs with the ``core`` mask."""
        return COHORT / "private" / self.key / self.name / "paper.fasta"

    @property
    def split(self) -> str:
        """``dev`` or ``test``, fixed by a hash of the family key."""
        digest = hashlib.sha1(self.key.encode(), usedforsecurity=False).digest()
        return "dev" if digest[0] * 100 // 256 < DEV_PERCENT else "test"

    @property
    def subset(self) -> str:
        """BAliBASE reference set (RV11 ... RV50) or the dataset name."""
        return f"RV{self.name[2:4]}" if self.dataset == "BAliBASE" else self.dataset


def main() -> int:
    """Parse the command line and run one subcommand."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("prepare", help="copy the cohort and freeze baselines")

    run = commands.add_parser("run", help="run a tool once per family")
    run.add_argument("--tool", required=True, help="label; outputs go to work/runs/")
    run.add_argument("--cmd", required=True, help="template with {in} {out} {threads}")
    run.add_argument("--threads", type=int, default=8)
    run.add_argument("--jobs", type=int, default=1, help="families run at once")
    run.add_argument("--cores", default="", help="taskset core list for all jobs")
    add_selection(run)
    run.add_argument("--rerun", action="store_true", help="ignore finished outputs")

    score = commands.add_parser("score", help="score a tool's outputs")
    score.add_argument("--tool", required=True)
    add_selection(score)

    args = parser.parse_args()
    if args.command == "prepare":
        prepare()
    elif args.command == "run":
        run_tool(args)
    else:
        score_tool(args)
    return 0


def add_selection(parser: argparse.ArgumentParser) -> None:
    """Add the family-selection options shared by ``run`` and ``score``."""
    parser.add_argument("--datasets", default=",".join(DATASETS))
    parser.add_argument("--split", choices=("dev", "test", "all"), default="all")
    parser.add_argument("--max-seqs", type=int, default=0, help="skip larger families")


def prepare() -> None:
    """Copy the cohort and the baseline table out of nelli-bio-bench, read-only."""
    COHORT.mkdir(parents=True, exist_ok=True)
    for part in ("inputs", "private"):
        if not (COHORT / part).exists():
            shutil.copytree(SOURCE_DATA / part, COHORT / part)
    shutil.copy2(SOURCE_DATA / "manifest.json", COHORT / "manifest.json")
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    frozen = COHORT.parent / f"baselines-paper-families-{stamp}.json"
    shutil.copy2(SOURCE_BASELINES, frozen)
    logger.info("cohort: %s (%d families)", COHORT, len(load_families()))
    logger.info("baselines frozen: %s", frozen)


def load_families() -> list[Family]:
    """Read the cohort manifest."""
    manifest = json.loads((COHORT / "manifest.json").read_text(encoding="utf-8"))
    return [
        Family(
            key=row["key"],
            dataset=row["dataset"],
            name=row["family"],
            n_sequences=row["n_sequences"],
            cap_s=row["cap_s"],
            core=tuple(row["core"]),
            arena_comparable=not row["arena_excluded_columns_zero_based"],
        )
        for row in manifest["families"]
    ]


def select_families(args: argparse.Namespace) -> list[Family]:
    """Apply the dataset, split and size filters of the command line."""
    wanted = set(args.datasets.split(","))
    return [
        family
        for family in load_families()
        if family.dataset in wanted
        and args.split in ("all", family.split)
        and (not args.max_seqs or family.n_sequences <= args.max_seqs)
    ]


def run_tool(args: argparse.Namespace) -> None:
    """Run the tool on every selected family and write ``runs.jsonl``."""
    families = select_families(args)
    out_root = RUNS / args.tool
    out_root.mkdir(parents=True, exist_ok=True)

    def run_one(family: Family) -> dict:
        return run_family(family, out_root, args)

    started = time.perf_counter()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        records = list(pool.map(run_one, families))
    failed = [record["key"] for record in records if record["status"] != "ok"]
    with (out_root / "runs.jsonl").open("a", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record) + "\n")
    total = sum(record["wall_s"] for record in records)
    logger.info(
        "%s: %d families, %d failed, summed wall %.1f s, elapsed %.1f s",
        args.tool,
        len(records),
        len(failed),
        total,
        time.perf_counter() - started,
    )
    if failed:
        logger.info("failed: %s", " ".join(failed[:20]))


def run_family(family: Family, out_root: Path, args: argparse.Namespace) -> dict:
    """Run the tool on one family; a finished output is reused unless --rerun."""
    work = out_root / family.key
    out = work / "out.afa"
    record = {"key": family.key, "status": "ok", "wall_s": 0.0, "reused": True}
    previous = work / "run.json"
    finished = previous.exists() and json.loads(previous.read_text())["status"] == "ok"
    if finished and out.exists() and out.stat().st_size > 0 and not args.rerun:
        return record
    work.mkdir(parents=True, exist_ok=True)
    out.unlink(missing_ok=True)
    # An interrupted run leaves this record, so its output is never scored.
    previous.write_text(json.dumps({**record, "status": "running"}), encoding="utf-8")
    command = args.cmd.format(
        **{"in": shlex.quote(str(family.input_path)), "out": shlex.quote(str(out))},
        threads=args.threads,
    )
    argv = ["bash", "-c", command]
    if args.cores:
        argv = ["taskset", "-c", args.cores, *argv]
    started = time.perf_counter()
    # The command runs in its own process group, so that a timeout stops every
    # process it started and none of them disturbs the next family.
    with subprocess.Popen(
        argv,
        cwd=work,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=True,
    ) as process:
        try:
            _, stderr = process.communicate(timeout=family.cap_s)
            status = "ok" if process.returncode == 0 and out.exists() else "failed"
            (work / "stderr.txt").write_text(stderr[-20000:], encoding="utf-8")
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.communicate()
            status = "timeout"
    record.update(
        status=status, wall_s=round(time.perf_counter() - started, 4), reused=False
    )
    (work / "run.json").write_text(json.dumps(record), encoding="utf-8")
    return record


def score_tool(args: argparse.Namespace) -> None:
    """Score every selected family; a missing or invalid output scores zero."""
    families = select_families(args)
    out_root = RUNS / args.tool
    with ThreadPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(lambda family: score_output(family, out_root), families))
    table = out_root / f"scores-{args.split}.tsv"
    columns = list(rows[0])
    lines = ["\t".join(columns)]
    lines += ["\t".join(str(row[column]) for column in columns) for row in rows]
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print_summary(args.tool, rows)


def score_output(family: Family, out_root: Path) -> dict:
    """Return the score row of one family for one tool."""
    row = {
        "key": family.key,
        "dataset": family.dataset,
        "subset": family.subset,
        "split": family.split,
        "n_sequences": family.n_sequences,
        "status": "missing",
        "wall_s": 0.0,
        **asdict(msascore.FamilyScore(0.0, 0.0, 0.0, 0, 0)),
    }
    out = out_root / family.key / "out.afa"
    run_json = out.with_name("run.json")
    if not run_json.exists():
        return row
    # The recorded time counts also when the run failed or wrote nothing.
    run = json.loads(run_json.read_text(encoding="utf-8"))
    row["wall_s"] = run["wall_s"]
    if run["status"] != "ok":
        # A run that failed, timed out or was interrupted scores zero,
        # whatever it wrote.
        row["status"] = run["status"]
        return row
    if not out.exists():
        return row
    try:
        test = {name: seq.upper() for name, seq in msascore.read_fasta(out).items()}
        msascore.validate_alignment(test, msascore.read_fasta(family.input_path))
    except msascore.AlignmentError as err:
        row["status"] = f"invalid: {err}"
        return row
    reference = {
        name: seq.upper().replace(".", "-")
        for name, seq in msascore.read_fasta(family.reference_path).items()
    }
    row.update(asdict(msascore.score_family(reference, test, list(family.core))))
    row["status"] = "ok"
    return row


def print_summary(tool: str, rows: list[dict]) -> None:
    """Print mean SP and TC per dataset and BAliBASE reference set."""
    groups: dict[str, list[dict]] = {}
    for row in rows:
        groups.setdefault(row["dataset"], []).append(row)
        if row["dataset"] == "BAliBASE":
            groups.setdefault(row["subset"], []).append(row)
    print("tool\tgroup\tn\tok\tSP\tTC_strict\tTC_arena\twall_s")
    for group in sorted(groups):
        members = groups[group]
        count = len(members)
        n_ok = sum(row["status"] == "ok" for row in members)
        means = [
            sum(row[metric] for row in members) / count
            for metric in ("sp", "tc_strict", "tc_arena")
        ]
        wall = sum(row["wall_s"] for row in members)
        print(
            f"{tool}\t{group}\t{count}\t{n_ok}\t{means[0]:.4f}\t{means[1]:.4f}"
            f"\t{means[2]:.4f}\t{wall:.1f}"
        )


if __name__ == "__main__":
    raise SystemExit(main())
