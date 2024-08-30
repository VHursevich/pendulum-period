"""Generate synthetic pendulum observations or fit a trace from stdin."""

import argparse
import csv
import json
import random
import sys
from dataclasses import asdict
from math import degrees, isfinite

from fit import fit
from motion import track


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    simulate = commands.add_parser("simulate")
    solve = commands.add_parser("fit")
    for p in (simulate, solve):
        p.add_argument(
            "--angle", type=float, required=True, help="release angle, degrees"
        )
        p.add_argument("--gravity", type=float, default=9.81)
    simulate.add_argument("--length", type=float, default=0.85)
    simulate.add_argument("--damping", type=float, default=0.08)
    simulate.add_argument(
        "--noise", type=float, default=0.2, help="standard deviation in degrees"
    )
    simulate.add_argument("--seed", type=int, default=9)
    solve.add_argument("--initial", type=float, help="initial guess for length, metres")
    a = parser.parse_args()
    try:
        if a.action == "simulate":
            if not (isfinite(a.noise) and a.noise >= 0):
                parser.error("invalid noise")
            rng = random.Random(a.seed)
            times = [0] + [(i + rng.uniform(-0.3, 0.3)) / 20 for i in range(1, 161)]
            writer = csv.writer(sys.stdout)
            writer.writerow(["time_s", "angle_deg"])
            for t, p in zip(
                times, track(times, a.angle, a.length, a.damping, a.gravity)
            ):
                writer.writerow(
                    [f"{t:.7f}", f"{degrees(p.angle) + rng.gauss(0, a.noise):.7f}"]
                )
        else:
            samples = [
                (float(row["time_s"]), float(row["angle_deg"]))
                for row in csv.DictReader(sys.stdin)
            ]
            estimate = fit(samples, a.angle, a.gravity, a.initial)
            print(json.dumps(asdict(estimate), indent=2, allow_nan=False))
            if not estimate.converged:
                sys.exit(1)
    except (ValueError, TypeError, ArithmeticError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
