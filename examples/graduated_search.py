#!/usr/bin/env python3
"""Search from four sites upward within a time budget, with one checkpoint per stage."""
import argparse
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from certify import certify_component

# Threshold, wheel bound, secondary sieve bound, positions/block, first job size.
STAGES = [
    (4, 5, 97, 16, 1), (6, 5, 97, 256, 1), (8, 13, 257, 1024, 1),
    (10, 17, 257, 1024, 1), (12, 29, 997, 4096, 1),
    (14, 37, 1997, 8192, 2), (16, 41, 5003, 16384, 8),
    (18, 53, 12000, 32768, 32), (20, 53, 20000, 32768, 128),
    (22, 53, 20000, 32768, 256),
    *((target, 61, 20000, 32768, 100_000_000) for target in range(24, 33, 2)),
]


def best_hit(db):
    con = sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True)
    try:
        row = con.execute("SELECT record FROM results ORDER BY size DESC LIMIT 1").fetchone()
        next_block, = con.execute("SELECT next_block FROM run").fetchone()
        return (json.loads(row[0]) if row else None), next_block
    finally:
        con.close()


def crosscheck(hit):
    exact = certify_component(*map(int, hit["seed"]))
    if exact is None or any(sorted(exact[key]) != sorted(hit[key]) for key in ("members", "boundary")):
        raise RuntimeError("Independent verification disagreed on the members or boundary.")
    return exact


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minutes", type=int, default=30)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--dir", type=Path, required=True, help="directory for this campaign")
    args = parser.parse_args()
    if args.minutes <= 0 or not 1 <= args.threads <= 256:
        parser.error("give a positive number of minutes and 1–256 threads")
    exe = ROOT / "target" / "release" / "gauss-hunt"
    if not exe.is_file():
        parser.error("first run cargo build --release --locked in the source directory")
    args.dir.mkdir(parents=True, exist_ok=True)
    deadline = time.monotonic() + args.minutes * 60
    starts = {}
    max_size = 0
    for target, wheel, sieve, block_size, jobs in STAGES:
        db = args.dir / f"level{target}.db"
        while True:
            if db.exists():
                hit, next_block = best_hit(db)
                if hit:
                    exact = crosscheck(hit)
                    print(f"Threshold {target}: certified {exact['size']} primes through {exact['seed']}", flush=True)
                    starts[(wheel, block_size)] = next_block
                    if exact["size"] > max_size:
                        max_size = exact["size"]
                        temp = args.dir / "best.tmp"
                        temp.write_text(json.dumps(exact, indent=2) + "\n")
                        temp.replace(args.dir / "best.json")
                    break
            seconds = min(15, int(deadline - time.monotonic()))
            if seconds <= 0:
                print(f"Time budget reached at threshold {target}. Largest verified size: {max_size}.")
                return
            cmd = [str(exe), "search", "--threads", str(1 if target <= 14 else args.threads),
                   "--seconds", str(seconds), "--blocks", str(jobs), "--block-size", str(block_size),
                   "--wheel", str(wheel), "--sieve", str(sieve), "--target", str(target), "--db", str(db)]
            first = starts.get((wheel, block_size), 0)
            if not db.exists() and first:
                cmd.extend(["--start-block", str(first)])
            subprocess.run(cmd, check=True)
            jobs = min(100_000_000, jobs * 4)


if __name__ == "__main__":
    main()
