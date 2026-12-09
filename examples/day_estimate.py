#!/usr/bin/env python3
"""Estimate first-band hit counts for the Rust compact diagonal search; no search is run."""

import argparse
from collections import Counter
from math import exp, fsum, isfinite, log, log1p
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import kernel

WHEEL_CUTOFF = 73
BLOCK_SIZE = 32_768


def inclusion_exclusion(groups):
    """Weights for unions of site masks whose prime events overlap."""
    weights = Counter()
    for group in groups:
        changes = Counter({group: 1})
        for prior, coefficient in weights.items():
            changes[prior | group] -= coefficient
        weights.update(changes)
        weights = Counter({mask: c for mask, c in weights.items() if c})
    return weights


def collision_bound(sites):
    """Above this bound no two roots of distinct quadratic forms coincide."""
    max_b = max(2 * k + 1 for _, k in sites)
    return max(
        max_b,
        max(
            (2 * (a - c)) ** 2 + ((2 * k + 1) + (2 * m + 1)) ** 2
            for a, k in sites
            for c, m in sites
        ),
    )


def density_coefficients(target, primes, wheel_primes):
    groups = kernel.connected_subsets(target // 2)
    weights = inclusion_exclusion(groups)
    # A root collision forces p to divide a squared difference plus a squared
    # sum or difference of the imaginary offsets. Beyond that bound, each
    # quadratic contributes two roots at split primes and none at inert primes.
    bound = collision_bound(kernel.SITES)
    small = {p: kernel.modular_roots(p) for p in primes if p <= bound}
    large = [p for p in primes if p > bound]
    tails = {}
    grouped = Counter()
    for mask, weight in weights.items():
        indices = list(kernel.index_bits(mask))
        d = len(indices)
        if d not in tails:
            tails[d] = fsum(
                log1p(-(2 * d if p % 4 == 1 else 0) / p) - d * log1p(-1 / p) for p in large
            )
        log_constant = tails[d]
        for p, roots in small.items():
            # For a wheel prime every CRT-eligible anchor already passes.
            nu = 0 if p in wheel_primes else len(set().union(*(roots[i] for i in indices)))
            log_constant += log1p(-nu / p) - d * log1p(-1 / p)
        grouped[d] += weight * exp(log_constant)
    return grouped, len(groups), len(weights)


def first_band_mean(coefficients, upper_bound):
    # Approximate log(each norm) by log(2 n^2), and average uniformly over
    # the band. Ignore anchors below 10^6, where the asymptotic is unsuitable.
    lower = 1e6
    intervals = 1500
    ratio = exp(log(upper_bound / lower) / intervals)
    parts = []
    for i in range(intervals):
        upper = upper_bound if i + 1 == intervals else lower * ratio
        n = (lower + upper) / 2
        z = 1 / (log(2) + 2 * log(n))
        parts.append((upper - lower) * fsum(c * z**d for d, c in coefficients.items()))
        lower = upper
    return fsum(parts) / upper_bound


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--million-per-second", type=float, default=100)
    parser.add_argument("--hours", type=float, default=24)
    parser.add_argument("--prime-cutoff", type=int, default=1_000_000)
    args = parser.parse_args()
    if any(not isfinite(x) or x <= 0 for x in (args.million_per_second, args.hours)):
        parser.error("rate and duration must be finite and positive")
    if not WHEEL_CUTOFF <= args.prime_cutoff <= 5_000_000:
        parser.error("choose a prime cutoff from 73 to 5000000")
    factors, modulus = kernel.build_wheel(WHEEL_CUTOFF)
    placements = args.million_per_second * 1e6 * args.hours * 3600
    capacity = kernel.wheel_class_count(WHEEL_CUTOFF) * BLOCK_SIZE
    if placements > capacity:
        parser.error(f"the first-band model covers at most {capacity:,} placements")
    print(f"First band contains {capacity:,} placements. Requested work: {placements:,.0f}.")
    primes = kernel.primes_through(args.prime_cutoff)
    wheel_primes = {p for p, *_ in factors}
    for target in (24, 26):
        coefficients, groups, terms = density_coefficients(target, primes, wheel_primes)
        rate = first_band_mean(coefficients, modulus * BLOCK_SIZE)
        print(
            f">={target}: {groups} connected subsets, {terms} union terms; "
            f"{rate * 1e12:.4g} hits/trillion; {rate * placements:.4g} expected hits."
        )


if __name__ == "__main__":
    main()
