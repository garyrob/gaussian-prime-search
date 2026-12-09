#!/usr/bin/env python3
"""Forecast wall time for exact-size, noncentral Gaussian-prime components.

Each run dedicates the specified aggregate throughput to one target at a time.
The accompanying JSON stores the precomputed Bateman–Horn coefficients and the
small-prime wheel for each selected family. Coefficients account for overlapping
shapes and exclude larger components. The first-hit quantile additionally
assumes Poisson arrivals. No prime search is run by this example.

Run: python3 examples/cluster_times.py --million-per-second 500
"""

import argparse
import json
import math
from pathlib import Path

BLOCK_SIZE = 32768
MODEL_PATH = Path(__file__).with_name("cluster_time_model.json")


def density(inverse_log, coefficients):
    return math.fsum(c * inverse_log ** degree for degree, c in coefficients)


def diagonal_count(bound, coefficients):
    """Integrated rate conditional on surviving the diagonal wheel."""
    lower = 1e6
    if bound <= lower:
        return 0.
    steps = 420
    log_step = math.log(bound / lower) / steps
    factor = math.exp(log_step)
    terms = []
    for j in range(steps):
        log_mid = math.log(lower) + (j + 0.5) * log_step
        inverse_log = 1 / (math.log(2) + 2 * log_mid)
        width = lower * factor ** j * math.expm1(log_step)
        terms.append(width * density(inverse_log, coefficients))
    return math.fsum(terms)


def axial_count(bound, coefficients):
    """Integrated rate per raw real-axis coordinate, using Simpson quadrature."""
    lower = 1e10
    if bound <= lower:
        return 0.
    log_bound = math.log(bound)
    span = min(70, math.log(bound / lower))
    steps = max(4, 2 * int(span * 3 + 1))
    width = span / steps
    terms = []
    for j in range(steps + 1):
        u = j * width
        weight = 1 if j in (0, steps) else (4 if j % 2 else 2)
        terms.append(weight * math.exp(-u) * density(1 / (log_bound - u), coefficients))
    return bound * width * math.fsum(terms) / 3


def selected_placements(model, probability):
    modulus = model["modulus"]
    classes = model["residue_classes"]
    coefficients = [(int(d), c) for d, c in model["coefficients"].items()]
    band_width = BLOCK_SIZE * modulus
    slots_per_band = BLOCK_SIZE * classes

    def expected_after(bands):
        bound = bands * band_width
        if model["family"] == "diagonal":
            return diagonal_count(bound, coefficients) * classes / modulus
        return axial_count(bound, coefficients)

    target_count = -math.log1p(-probability)
    upper = 1
    while expected_after(upper) < target_count:
        upper *= 2
    lower = upper // 2
    while upper - lower > 1:
        mid = (lower + upper) // 2
        if expected_after(mid) < target_count:
            lower = mid
        else:
            upper = mid
    if lower >= 10**13:
        # One whole band's width is already below our numerical precision goal.
        return upper * slots_per_band
    start_count = expected_after(lower)
    end_count = expected_after(upper)
    fraction = (target_count - start_count) / (end_count - start_count)
    return (lower + fraction) * slots_per_band


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--million-per-second", type=float, default=500,
                        help="aggregate wheel-selected placements per second in millions")
    parser.add_argument("--probability", type=float, default=0.5,
                        help="first-hit probability between 0 and 1, default 0.5")
    args = parser.parse_args()
    if not math.isfinite(args.million_per_second) or args.million_per_second <= 0:
        parser.error("throughput must be positive and finite")
    if not 0 < args.probability < 1:
        parser.error("probability must be strictly between 0 and 1")
    model = json.loads(MODEL_PATH.read_text())
    print("size  family     wheel      placements           days          years")
    for size, row in model.items():
        placements = selected_placements(row, args.probability)
        days = placements / (args.million_per_second * 1e6 * 86400)
        print(f"{size:>4}  {row['family']:<10} {row['wheel']:>4}   "
              f"{placements:>13.5g}  {days:>13.5g}  {days / 365.25:>13.5g}")


if __name__ == "__main__":
    main()
