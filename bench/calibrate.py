#!/usr/bin/env python3
"""Fit pair-model settings of supalign on held-out structural pairs.

Minimises the log loss printed by ``supalign pairbench`` with Powell's method.
Each ``--param`` is ``name:start:low:high``; append ``:log`` to search the
parameter on a log scale. Settings passed with ``--fixed name=value`` stay
constant. The benchmark families play no part in this fit.
"""

import argparse
import logging
import math
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from scipy.optimize import differential_evolution, minimize

logger = logging.getLogger("calibrate")
PROJECT = Path(__file__).resolve().parent.parent
BINARY = PROJECT / "supalign" / "target" / "release" / "supalign"


@dataclass(frozen=True)
class Param:
    """One searched setting and its bounds."""

    name: str
    start: float
    low: float
    high: float
    log_scale: bool

    def encode(self, value: float) -> float:
        """Map a setting value to the search coordinate."""
        return math.log(value) if self.log_scale else value

    def decode(self, coordinate: float) -> float:
        """Map a search coordinate to a setting value inside the bounds."""
        value = math.exp(coordinate) if self.log_scale else coordinate
        return min(self.high, max(self.low, value))


def main() -> int:
    """Run the search and print the best settings."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bench", type=Path, required=True, help="make_pairbench dir")
    parser.add_argument("--param", action="append", default=[], type=parse_param)
    parser.add_argument("--fixed", action="append", default=[])
    parser.add_argument(
        "--metric", default="logloss", choices=("logloss", "f1", "brier")
    )
    parser.add_argument(
        "--no-emb", action="store_true", help="substitution matrix only"
    )
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--cores", default="0-15")
    parser.add_argument("--max-evals", type=int, default=400)
    parser.add_argument(
        "--method",
        default="powell",
        choices=("powell", "de"),
        help="de = differential evolution over the bounds (global, slower)",
    )
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    evaluations = 0

    def objective(coordinates: list[float]) -> float:
        nonlocal evaluations
        evaluations += 1
        values = {
            p.name: p.decode(c) for p, c in zip(args.param, coordinates, strict=True)
        }
        metrics = run_pairbench(args, values)
        score = -metrics["f1"] if args.metric == "f1" else metrics[args.metric]
        shown = " ".join(f"{name}={value:.5g}" for name, value in values.items())
        logger.info(
            "%4d %s -> brier %.5f logloss %.5f f1 %.4f",
            evaluations,
            shown,
            metrics["brier"],
            metrics["logloss"],
            metrics["f1"],
        )
        return score

    if args.method == "de":
        bounds = [(p.encode(p.low), p.encode(p.high)) for p in args.param]
        population = 6
        result = differential_evolution(
            objective,
            bounds,
            x0=[p.encode(p.start) for p in args.param],
            popsize=population,
            maxiter=max(1, args.max_evals // (population * len(bounds)) - 1),
            tol=1e-4,
            seed=args.seed,
            polish=False,
            init="sobol",
        )
    else:
        result = minimize(
            objective,
            [p.encode(p.start) for p in args.param],
            method="Powell",
            options={"maxfev": args.max_evals, "xtol": 1e-2, "ftol": 1e-4},
        )
    best = {p.name: p.decode(c) for p, c in zip(args.param, result.x, strict=True)}
    print(" ".join(f"--set {name}={value:.5g}" for name, value in best.items()))
    print(f"best {args.metric} {result.fun:.5f} after {evaluations} evaluations")
    return 0


def parse_param(text: str) -> Param:
    """Parse ``name:start:low:high[:log]``."""
    fields = text.split(":")
    if len(fields) not in (4, 5):
        raise argparse.ArgumentTypeError(
            f"expected name:start:low:high[:log], got {text!r}"
        )
    return Param(
        name=fields[0],
        start=float(fields[1]),
        low=float(fields[2]),
        high=float(fields[3]),
        log_scale=len(fields) == 5 and fields[4] == "log",
    )


def run_pairbench(
    args: argparse.Namespace, values: dict[str, float]
) -> dict[str, float]:
    """Run ``supalign pairbench`` once and parse its metrics line."""
    command = [
        "taskset",
        "-c",
        args.cores,
        str(BINARY),
        "pairbench",
        str(args.bench / "pairs.fasta"),
        str(args.bench / "pairs.ref.tsv"),
        "--threads",
        str(args.threads),
    ]
    if not args.no_emb:
        command += ["--emb", str(args.bench / "pairs.semb")]
    for assignment in args.fixed:
        command += ["--set", assignment]
    for name, value in values.items():
        command += ["--set", f"{name}={value:.8g}"]
    done = subprocess.run(command, capture_output=True, text=True, check=True)
    return {
        key: float(value)
        for key, value in re.findall(r"(\w+)=([-\d.eE]+)", done.stdout)
    }


if __name__ == "__main__":
    raise SystemExit(main())
