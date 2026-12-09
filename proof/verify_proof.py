#!/usr/bin/env python3
"""Verify an entire Gaussian prime component with Python's standard library (3.9+)."""
import argparse
import json
import math
import re
from pathlib import Path

FORMAT = "gaussian-checker-component-v1"
DECIMAL = re.compile(r"0|-?[1-9][0-9]*")
STEPS = ((-1, -1), (-1, 1), (1, -1), (1, 1))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_object)


def number(value):
    require(isinstance(value, str) and DECIMAL.fullmatch(value),
            "coordinates and proof integers must be canonical decimal strings")
    return int(value)


def point(value):
    require(isinstance(value, list) and len(value) == 2, "expected a coordinate pair")
    return number(value[0]), number(value[1])


def point_set(values):
    require(isinstance(values, list), "expected a list of coordinate pairs")
    result = {point(v) for v in values}
    require(len(result) == len(values), "duplicate lattice point")
    return result


def geometry(data):
    seed = point(data["seed"])
    members = point_set(data["members"])
    require(type(data["size"]) is int and data["size"] == len(members), "incorrect size")
    require(seed in members, "seed missing from component")
    visited, queue, outside = {seed}, [seed], set()
    for x, y in queue:
        for dx, dy in STEPS:
            p = (x + dx, y + dy)
            if p not in members:
                outside.add(p)
            elif p not in visited:
                visited.add(p)
                queue.append(p)
    require(visited == members, "disconnected component")
    require(outside == point_set(data["boundary"]), "incorrect exterior boundary")
    return members, outside


def required_prime(site):
    x, y = site
    if x and y:
        return x*x + y*y
    n = abs(x or y)
    return n if n % 4 == 3 else 0


def strong_compositeness_witness(n, a):
    """A failed strong probable-prime test proves the odd input composite."""
    if n < 5 or n % 2 == 0 or not 2 <= a <= n-2:
        return False
    d = n - 1
    while d % 2 == 0:
        d //= 2
    value = pow(a, d, n)
    if value in (1, n-1):
        return False
    while d < (n-1)//2:
        value = value*value % n
        if value == n-1:
            return False
        d *= 2
    return True


def verify(data):
    require(isinstance(data, dict) and set(data) == {
        "format", "seed", "size", "members", "boundary", "prime_proofs", "composite_proofs"
    } and data["format"] == FORMAT, "invalid proof format")
    members, outside = geometry(data)
    prime_proofs, composite = data["prime_proofs"], data["composite_proofs"]
    require(isinstance(prime_proofs, dict) and isinstance(composite, dict), "invalid proof tables")
    proven = {2}

    # For each prime divisor p of n, the conditions below make the order of a
    # modulo p exactly n-1. Then n-1 divides p-1, so p=n and n is prime.
    def prove(n):
        if n in proven:
            return
        require(n >= 3 and n % 2 == 1, f"cannot certify {n} as prime")
        item = prime_proofs.get(str(n))
        require(isinstance(item, dict) and set(item) == {"a", "factors"}, f"missing/bad proof of {n}")
        a, factors = number(item["a"]), item["factors"]
        require(2 <= a < n and isinstance(factors, list) and factors, f"bad Lucas proof for {n}")
        require(pow(a, n-1, n) == 1, f"base fails Fermat condition at {n}")
        remaining, seen = n-1, set()
        for factor in factors:
            require(isinstance(factor, list) and len(factor) == 2, "invalid prime-power entry")
            q, e = number(factor[0]), factor[1]
            require(2 <= q < n and q not in seen and type(e) is int
                    and 1 <= e <= remaining.bit_length(), f"invalid factor of {n}-1")
            for _ in range(e):
                remaining, rem = divmod(remaining, q)
                require(rem == 0, f"incorrect factorization of {n}-1")
            prove(q)
            require(math.gcd(pow(a, (n-1)//q, n) - 1, n) == 1, f"Lucas condition fails at {n}")
            seen.add(q)
        require(remaining == 1, f"incomplete factorization of {n}-1")
        proven.add(n)

    for n in {required_prime(p) for p in members}:
        prove(n)
    require(set(prime_proofs) == {str(n) for n in proven if n != 2}, "unused prime proof")
    targets = {required_prime(p) for p in outside} - {0}
    require(set(composite) == {str(n) for n in targets}, "wrong composite proof table")
    for n in targets:
        item = composite[str(n)]
        require(isinstance(item, dict), "invalid compositeness proof")
        if set(item) == {"factor"}:
            f = number(item["factor"])
            require(1 < f < n and n % f == 0, f"invalid proper factor of {n}")
        elif set(item) == {"mr_base"}:
            require(strong_compositeness_witness(n, number(item["mr_base"])),
                    f"invalid compositeness witness for {n}")
        else:
            raise ValueError(f"unknown compositeness proof for {n}")
    return len(members), len(outside)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proof", type=Path)
    args = parser.parse_args()
    try:
        size, boundary = verify(read_json(args.proof))
    except (KeyError, OSError, TypeError, ValueError, RecursionError) as err:
        parser.exit(1, f"Invalid proof: {err}\n")
    print(f"Verified {size} connected Gaussian primes and all {boundary} exterior neighbors.")


if __name__ == "__main__":
    main()
