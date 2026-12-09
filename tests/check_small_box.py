#!/usr/bin/env python3
"""Compare the entire Rust box result with a small trial-division oracle, including all five tetrominoes."""

import argparse
from collections import Counter
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path
import subprocess


@lru_cache(None)
def prime(n):
    if n < 2:
        return False
    return all(n % d for d in range(2, isqrt(n) + 1))


def gaussian(x, y):
    if x and y:
        return prime(x * x + y * y)
    a = abs(x or y)
    return a % 4 == 3 and prime(a)


def neighbors(point):
    x, y = point
    return {(x + 1, y + 1), (x + 1, y - 1), (x - 1, y + 1), (x - 1, y - 1)}


def closure(seed):
    # No clipping to the box: genuine components may continue outside it.
    points = {seed}
    todo = [seed]
    while todo:
        for p in neighbors(todo.pop()) - points:
            if gaussian(*p):
                points.add(p)
                todo.append(p)
    return frozenset(points)


def exterior(members):
    return set().union(*(neighbors(p) for p in members)) - members


def oracle(box, target=4):
    x0, x1, y0, y1 = box
    found = set()
    visited = set()
    for x in range(x0, x1 + 1):
        for y in range(y0, y1 + 1):
            if (x, y) in visited or not gaussian(x, y):
                continue
            members = closure((x, y))
            visited.update(members)
            if (2, 1) not in members and len(members) >= target:
                found.add(members)
    return found


def canonical(points):
    variants = []
    for swap in (False, True):
        for sx in (1, -1):
            for sy in (1, -1):
                transformed = [
                    (sx * (y if swap else x), sy * (x if swap else y)) for x, y in points
                ]
                min_x = min(x for x, y in transformed)
                min_y = min(y for x, y in transformed)
                variants.append(tuple(sorted((x - min_x, y - min_y) for x, y in transformed)))
    return min(variants)


SHAPES = {
    canonical(s): k
    for k, s in {
        "I": [(0, 0), (0, 1), (0, 2), (0, 3)],
        "L": [(0, 0), (0, 1), (0, 2), (1, 2)],
        "O": [(0, 0), (0, 1), (1, 0), (1, 1)],
        "S": [(1, 1), (2, 1), (0, 0), (1, 0)],
        "T": [(0, 0), (1, 0), (2, 0), (1, 1)],
    }.items()
}


def name(members):
    a, b = min(members)
    # These are integers after choosing any common point as reference.
    grid = [((x - a + y - b) // 2, (x - a - y + b) // 2) for x, y in members]
    return SHAPES[canonical(grid)]


def rust(binary, box, target):
    run = subprocess.run(
        [str(binary), "box", *map(str, box), "--target", str(target)],
        capture_output=True,
        text=True,
        check=True,
    )
    results = set()
    for line in run.stdout.splitlines():
        data = json.loads(line)
        members = frozenset((int(x), int(y)) for x, y in data["members"])
        exact_boundary = exterior(members)
        reported_boundary = {(int(x), int(y)) for x, y in data["boundary"]}
        if (
            members in results
            or data["size"] != len(members)
            or not all(gaussian(*p) for p in members)
            or reported_boundary != exact_boundary
            or any(gaussian(*p) for p in exact_boundary)
        ):
            raise AssertionError(f"Incorrect, duplicate or incomplete cluster at {min(members)}")
        results.add(members)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parents[1] / "target/release/gauss-hunt"
    parser.add_argument("--binary", type=Path, default=default)
    args = parser.parse_args()
    small_box = (2, 16, 7, 22)
    small = oracle(small_box, target=1)
    for cutoff in (1, 2, 3):
        reference = {c for c in small if len(c) >= cutoff}
        if rust(args.binary.resolve(), small_box, cutoff) != reference:
            raise AssertionError(f"Disagreement in {small_box} at cutoff {cutoff}")
        print(f"box {small_box}; {len(reference)} exact components of size >={cutoff}")
    box = (-2, 49, -2, 49)
    expected = oracle(box)
    observed = rust(args.binary.resolve(), box, 4)
    if observed != expected:
        raise AssertionError(
            f"{len(expected - observed)} missing clusters, {len(observed - expected)} extras"
        )
    sizes = Counter(map(len, expected))
    fours = sorted((min(c), name(c)) for c in expected if len(c) == 4)
    shapes = Counter(k for p, k in fours)
    if set(shapes) != set(SHAPES.values()):
        raise AssertionError(f"Not all five free tetrominoes appeared: {shapes}")
    x0, x1, y0, y1 = box
    crossings = sum(any(not (x0 <= x <= x1 and y0 <= y <= y1) for x, y in c) for c in expected)
    if not crossings:
        raise AssertionError("Missing box-edge coverage")
    print(f"box {box}; {len(expected)} exact components of size >=4; {crossings} cross an edge")
    print("components by size:", dict(sorted(sizes.items())))
    print("tetromino counts:", dict(sorted(shapes.items())))
    for shape in sorted(shapes):
        p = min(
            min(c)
            for c in expected
            if len(c) == 4 and name(c) == shape and all(0 < x <= x1 and 0 < y <= y1 for x, y in c)
        )
        print(shape, "anchor", p, "members", sorted(closure(p)))


if __name__ == "__main__":
    main()
