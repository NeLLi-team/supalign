#!/usr/bin/env python3
"""Time two aligner commands back to back on the same inputs and cores.

For each input the two commands run one after the other, in alternating
order, so that both see the same machine state. The summed wall times answer
which of two tools with similar times in the main tables is faster. The
exit status is 1 when a command failed on an input; the sums then do not
compare like with like.

Usage: ``rematch.py --cores 8-15 --a 'CMD' --b 'CMD' INPUT...``; the commands
hold ``{in}`` and ``{out}``.
"""

import argparse
import shlex
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def main() -> int:
    """Parse the command line, run both commands on every input, print the sums."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--a", required=True, help="first command template")
    parser.add_argument("--b", required=True, help="second command template")
    parser.add_argument("--cores", required=True, help="taskset core list")
    parser.add_argument("--work", type=Path, help="directory for outputs (a RAM disk)")
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    totals = {"a": 0.0, "b": 0.0}
    failed = {"a": 0, "b": 0}
    with tempfile.TemporaryDirectory(dir=args.work) as scratch:
        for index, fasta in enumerate(args.inputs):
            order = ("a", "b") if index % 2 == 0 else ("b", "a")
            for which in order:
                # A fresh path per run: an old output must not pass for a new one.
                out = Path(scratch) / f"{index}.{which}.afa"
                template = args.a if which == "a" else args.b
                seconds, ok = timed(template, fasta, out, args.cores)
                totals[which] += seconds
                failed[which] += not ok
                out.unlink(missing_ok=True)
    for which in ("a", "b"):
        template = args.a if which == "a" else args.b
        sys.stdout.write(
            f"{which}: {totals[which]:.1f} s, {failed[which]} failed, "
            f"{len(args.inputs)} inputs | {template[:70]}\n"
        )
    # The sums compare the two commands only when both finished every input.
    return 1 if failed["a"] or failed["b"] else 0


def timed(template: str, fasta: Path, out: Path, cores: str) -> tuple[float, bool]:
    """Run one command pinned to ``cores``; return its wall time and success."""
    command = template.format(
        **{"in": shlex.quote(str(fasta)), "out": shlex.quote(str(out))}
    )
    started = time.perf_counter()
    done = subprocess.run(
        ["taskset", "-c", cores, "bash", "-c", command],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    seconds = time.perf_counter() - started
    return seconds, done.returncode == 0 and out.exists() and out.stat().st_size > 0


if __name__ == "__main__":
    raise SystemExit(main())
