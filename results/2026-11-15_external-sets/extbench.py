#!/usr/bin/env python3
"""Run and score aligners on three external benchmark sets.

The sets come from the ``bench`` 1.0 collection of R. C. Edgar: SABRE (built
from SABmark 1.65), OXBench and PREFAB 4. ``in/<id>`` holds the unaligned
sequences of a set and ``ref/<id>`` its reference alignment, in which
upper-case letters mark the columns meant for assessment. No supalign setting
was chosen on these sets.

Subcommands:

* ``run``: call a tool once per set (``{in}``, ``{out}``, ``{threads}`` in the
  command template), pinned to given cores, and record wall time and status.
* ``score``: write the per-set Q and TC scores of a tool.
* ``homologs``: flag the sets with a detectable homolog among the CATH
  superfamilies that the supalign models were trained on.
* ``overlap``: flag the sets that share a reference sequence with a family of
  the cohort on which the supalign settings were chosen.
"""

import argparse
import json
import logging
import os
import shlex
import signal
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bench"))
import msascore

PROJECT = Path(__file__).resolve().parents[2]

logger = logging.getLogger("extbench")

# Timed runs point both directories at a RAM disk (see ``runall``).
COLLECTION = Path(
    os.environ.get(
        "SUPALIGN_EXT_COLLECTION",
        PROJECT / "data" / "bench" / "external" / "drive5-bench" / "bench1.0",
    )
)
RUNS = Path(os.environ.get("SUPALIGN_EXT_RUNS", PROJECT / "work" / "runs-ext"))
TRAIN = PROJECT / "data" / "train"
SETS = ("sabre", "ox", "prefab4")
CAP_S = 600
# The E-value at which a benchmark hit removed a superfamily from training.
MAX_HIT_EVALUE = 0.01


def main() -> int:
    """Parse the command line and run one subcommand."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="run a tool once per set")
    run.add_argument(
        "--tool", required=True, help="label; outputs go to work/runs-ext/"
    )
    run.add_argument("--cmd", required=True, help="template with {in} {out} {threads}")
    run.add_argument("--threads", type=int, default=8)
    run.add_argument("--cores", default="", help="taskset core list")
    run.add_argument("--rerun", action="store_true", help="ignore finished outputs")
    run.add_argument("--benches", default=",".join(SETS), help="benchmarks to run")
    run.add_argument(
        "--reverse",
        action="store_true",
        help="take the sets in reverse order (a second runner on other cores)",
    )
    score = commands.add_parser("score", help="score a tool's outputs")
    score.add_argument("--tool", required=True)
    homologs = commands.add_parser("homologs", help="flag sets with training homologs")
    homologs.add_argument("--threads", type=int, default=8)
    homologs.add_argument("--cores", default="", help="taskset core list")
    commands.add_parser(
        "overlap", help="flag sets that share a sequence with the cohort"
    )
    args = parser.parse_args()
    if args.command == "run":
        run_tool(args)
    elif args.command == "score":
        score_tool(args.tool)
    elif args.command == "overlap":
        flag_cohort_overlap()
    else:
        flag_homologs(args.threads, args.cores)
    return 0


def set_ids() -> list[tuple[str, str]]:
    """Every (benchmark, set id) pair, in a fixed order."""
    return [
        (bench, path.name)
        for bench in SETS
        for path in sorted((COLLECTION / bench / "ref").iterdir())
    ]


def run_tool(args: argparse.Namespace) -> None:
    """Run the tool on every set, one at a time; finished outputs are kept."""
    total = 0.0
    failed = 0
    wanted = set(args.benches.split(","))
    ids = [(bench, set_id) for bench, set_id in set_ids() if bench in wanted]
    if args.reverse:
        ids.reverse()
    for bench, set_id in ids:
        work = RUNS / args.tool / bench / set_id
        record_path = work / "run.json"
        record = {"status": "missing"}
        if record_path.exists() and not args.rerun:
            record = json.loads(record_path.read_text(encoding="utf-8"))
        # A finished set is reused only while its alignment exists.
        if record["status"] != "ok" or not (work / "out.afa").exists():
            fasta = COLLECTION / bench / "in" / set_id
            record = run_set(fasta, work, args.cmd, args.threads, args.cores)
            record_path.write_text(json.dumps(record), encoding="utf-8")
        total += record["wall_s"]
        failed += record["status"] != "ok"
    logger.info("%s: %d sets failed, summed wall %.1f s", args.tool, failed, total)


def run_set(fasta: Path, work: Path, template: str, threads: int, cores: str) -> dict:
    """Run the command on one set and return its status and wall time."""
    work.mkdir(parents=True, exist_ok=True)
    out = work / "out.afa"
    out.unlink(missing_ok=True)
    # An interrupted run leaves this record, so its output is never scored.
    running = json.dumps({"status": "running", "wall_s": 0.0})
    (work / "run.json").write_text(running, encoding="utf-8")
    command = template.format(
        **{"in": shlex.quote(str(fasta)), "out": shlex.quote(str(out))}, threads=threads
    )
    argv = ["bash", "-c", command]
    if cores:
        argv = ["taskset", "-c", cores, *argv]
    started = time.perf_counter()
    # Own process group, so that a timeout stops every process of the command.
    with subprocess.Popen(
        argv,
        cwd=work,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    ) as process:
        try:
            process.communicate(timeout=CAP_S)
            status = "ok" if process.returncode == 0 and out.exists() else "failed"
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.communicate()
            status = "timeout"
    return {"status": status, "wall_s": round(time.perf_counter() - started, 4)}


def score_tool(tool: str) -> None:
    """Write ``scores.tsv`` of a tool; a failed or invalid output scores zero."""
    lines = ["bench\tset\tn_seqs\tstatus\twall_s\tq\ttc"]
    for bench, set_id in set_ids():
        inputs = msascore.read_fasta(COLLECTION / bench / "in" / set_id)
        reference = msascore.read_fasta(COLLECTION / bench / "ref" / set_id)
        work = RUNS / tool / bench / set_id
        record = {"status": "missing", "wall_s": 0.0}
        if (work / "run.json").exists():
            record = json.loads((work / "run.json").read_text(encoding="utf-8"))
        q = tc = 0.0
        if record["status"] == "ok" and not (work / "out.afa").exists():
            record["status"] = "missing"
        if record["status"] == "ok":
            try:
                test = msascore.read_fasta(work / "out.afa")
                msascore.validate_alignment(test, inputs)
                q, tc = score_set(reference, test)
            except msascore.AlignmentError as err:
                record["status"] = f"invalid: {err}"
        lines.append(
            f"{bench}\t{set_id}\t{len(inputs)}\t{record['status']}"
            f"\t{record['wall_s']}\t{q:.6f}\t{tc:.6f}"
        )
    (RUNS / tool / "scores.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("%s: scored %d sets", tool, len(lines) - 1)


def score_set(reference: dict[str, str], test: dict[str, str]) -> tuple[float, float]:
    """Return (Q, TC) of a test alignment on the upper-case reference columns.

    Q is the fraction of residue pairs that share an upper-case reference
    column and also share a test column. TC is the fraction of upper-case
    reference columns, with at least two residues, whose residues all share
    one test column. Both follow the ``qscore`` program of the collection.
    """
    test_columns = {name: msascore.residue_columns(test[name]) for name in reference}
    cursor = dict.fromkeys(reference, 0)
    pairs = correct_pairs = columns = correct_columns = 0
    for column in zip(*reference.values(), strict=True):
        placed = []
        for name, char in zip(reference, column, strict=True):
            if not char.isalpha():
                continue
            if char.isupper():
                placed.append(test_columns[name][cursor[name]])
            cursor[name] += 1
        if len(placed) < 2:
            continue
        total = len(placed) * (len(placed) - 1) // 2
        same = sum(count * (count - 1) // 2 for count in Counter(placed).values())
        pairs += total
        correct_pairs += same
        columns += 1
        correct_columns += same == total
    if not pairs:
        return 0.0, 0.0
    return correct_pairs / pairs, correct_columns / columns


def flag_homologs(threads: int, cores: str) -> None:
    """Write ``training_homologs.tsv``: sets that hit a training superfamily.

    Every input sequence is searched with MMseqs2 against the CATH S40 domains.
    A set is flagged when a sequence hits, at the E-value used for the training
    exclusion, a domain of a superfamily that was not excluded from training.
    """
    RUNS.mkdir(parents=True, exist_ok=True)
    queries = RUNS / "homolog_queries.fasta"
    with queries.open("w", encoding="utf-8") as handle:
        for bench, set_id in set_ids():
            inputs = msascore.read_fasta(COLLECTION / bench / "in" / set_id)
            for index, sequence in enumerate(inputs.values()):
                handle.write(f">{bench}|{set_id}|{index}\n{sequence}\n")
    hits = RUNS / "homolog_hits.tsv"
    argv = [
        str(PROJECT / ".pixi" / "envs" / "default" / "bin" / "mmseqs"),
        "easy-search",
        str(queries),
        str(TRAIN / "domains.fasta"),
        str(hits),
        str(RUNS / "mmseqs_tmp"),
        *("-s", "7.5", "-e", str(MAX_HIT_EVALUE), "--max-seqs", "1000"),
        *("--threads", str(threads), "--format-output", "query,target,evalue"),
    ]
    if cores:
        argv = ["taskset", "-c", cores, *argv]
    subprocess.run(argv, check=True, capture_output=True, text=True)
    training = training_domains()
    hit_sets: Counter[tuple[str, str]] = Counter()
    for line in hits.read_text(encoding="utf-8").splitlines():
        query, target, _ = line.split("\t")
        if target in training:
            bench, set_id, _ = query.split("|")
            hit_sets[bench, set_id] += 1
    lines = ["bench\tset\ttraining_hits"]
    lines += [
        f"{bench}\t{set_id}\t{hit_sets[bench, set_id]}" for bench, set_id in set_ids()
    ]
    (RUNS / "training_homologs.tsv").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    logger.info("sets with a training homolog: %d of %d", len(hit_sets), len(lines) - 1)


def flag_cohort_overlap() -> None:
    """Write ``cohort_overlap.tsv``: sets that share a sequence with the cohort.

    The count is the number of reference sequences of a set that equal, letter
    for letter, a sequence of a cohort family. Such a set is not independent
    of the families on which the supalign settings were chosen.
    """
    cohort: set[str] = set()
    root = PROJECT / "data" / "bench" / "paper940"
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    # Every family of the manifest must be there: a missing input would turn
    # shared sequences into "independent" sets without a trace.
    for family in manifest["families"]:
        path = root / "inputs" / family["key"] / family["family"] / "in.fasta"
        cohort.update(msascore.ungap(row) for row in msascore.read_fasta(path).values())
    lines = ["bench\tset\tcohort_overlap"]
    flagged = 0
    for bench, set_id in set_ids():
        reference = msascore.read_fasta(COLLECTION / bench / "ref" / set_id)
        shared = sum(msascore.ungap(row) in cohort for row in reference.values())
        flagged += shared > 0
        lines.append(f"{bench}\t{set_id}\t{shared}")
    RUNS.mkdir(parents=True, exist_ok=True)
    (RUNS / "cohort_overlap.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info(
        "sets that share a sequence with the cohort: %d of %d", flagged, len(lines) - 1
    )


def training_domains() -> set[str]:
    """CATH S40 domains whose superfamily was not excluded from training."""
    excluded = set()
    table = (TRAIN / "benchmark_hit_superfamilies.tsv").read_text(encoding="utf-8")
    for line in table.splitlines()[1:]:
        superfamily, _, best_evalue, _ = line.split("\t")
        if float(best_evalue) <= MAX_HIT_EVALUE:
            excluded.add(superfamily)
    domains = set()
    for line in (TRAIN / "domains.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        fields = line.split("\t")
        if fields[4] not in excluded:
            domains.add(fields[0])
    return domains


if __name__ == "__main__":
    raise SystemExit(main())
