#!/usr/bin/env python3
"""Search, resume and inspect diagonal Gaussian-prime cluster runs."""

import argparse
import fcntl
import json
import math
import multiprocessing
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import closing, contextmanager

from certify import ProbablePrime, certify_component

_worker = None
_target = None


def worker_init(target, sieve_bound, block_size, wheel):
    from kernel import make_worker

    global _worker, _target
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    _worker = make_worker(target, sieve_bound, block_size, wheel)
    _target = target


def work(job):
    stats = _worker.run(job)
    certified = []
    for x, y in stats["hits"]:
        result = certify_component(int(x), int(y))
        if result is None or result["size"] < _target:
            continue
        if result["size"] == 96 and ["2", "1"] in result["members"]:
            continue  # The known central component is outside this record hunt.
        certified.append(result)
    return job, stats["placements"], stats["screen_survivors"], stats["primality_tests"], certified


SCHEMA = """
CREATE TABLE IF NOT EXISTS run (
  id INTEGER PRIMARY KEY CHECK(id=1), config TEXT NOT NULL, frontier INTEGER NOT NULL,
  jobs INTEGER NOT NULL, placements INTEGER NOT NULL, survivors INTEGER NOT NULL, tests INTEGER NOT NULL
);
CREATE TABLE IF NOT EXISTS finished_ahead (job INTEGER PRIMARY KEY);
CREATE TABLE IF NOT EXISTS found (
  min_x TEXT NOT NULL, min_y TEXT NOT NULL, size INTEGER NOT NULL, certificate TEXT NOT NULL,
  PRIMARY KEY(min_x, min_y)
);
"""


@contextmanager
def writer(path):
    # Advisory lock only for competing writers. SQLite allows readers during a search.
    with open(str(path.resolve()) + ".lock", "ab") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"another search is writing {path}") from None
        with closing(sqlite3.connect(path)) as db:
            db.execute("PRAGMA journal_mode=WAL")
            db.execute("PRAGMA synchronous=FULL")
            db.executescript(SCHEMA)
            yield db


def load_run(db, requested, version):
    row = db.execute("SELECT config FROM run WHERE id=1").fetchone()
    config = {
        "version": version,
        "target": 24,
        "sieve_bound": 12000,
        "block_size": 262144,
        "wheel": 61,
    }
    if row:
        config = json.loads(row[0])
        if config["version"] != version:
            raise ValueError("saved search uses a different kernel version; use a new database")
    for key, value in requested.items():
        if value is None:
            continue
        if row and value != config[key]:
            raise ValueError(
                f"saved {key}={config[key]} differs from requested {value}; use a new database"
            )
        config[key] = value
    if not 2 <= config["target"] <= 32:
        raise ValueError("target must be between 2 and 32")
    if not 2 <= config["wheel"] <= min(config["sieve_bound"], 127):
        raise ValueError("wheel must be between 2 and 127 and at most the sieve bound")
    if not 2 <= config["sieve_bound"] <= 1000000:
        raise ValueError("sieve bound must be between 2 and 1000000")
    if not 1 <= config["block_size"] < 2**63:
        raise ValueError("block size must be a positive signed 64-bit integer")
    with db:
        db.execute("INSERT OR IGNORE INTO run VALUES (1,?,0,0,0,0,0)", (json.dumps(config),))
    return config


def commit_block(db, payload):
    """Caller owns the transaction. Commit a certificate and progress together."""
    job, placements, survivors, tests, hits = payload
    (frontier,) = db.execute("SELECT frontier FROM run WHERE id=1").fetchone()
    if job < frontier or db.execute("SELECT 1 FROM finished_ahead WHERE job=?", (job,)).fetchone():
        return []
    if job == frontier:
        frontier += 1
        while db.execute("DELETE FROM finished_ahead WHERE job=?", (frontier,)).rowcount:
            frontier += 1
    else:
        db.execute("INSERT INTO finished_ahead VALUES (?)", (job,))
    saved = []
    for hit in hits:
        x, y = min((int(x), int(y)) for x, y in hit["members"])
        change = db.execute(
            "INSERT OR IGNORE INTO found VALUES (?,?,?,?)",
            (str(x), str(y), hit["size"], json.dumps(hit, separators=(",", ":"))),
        )
        if change.rowcount:
            saved.append(hit)
    db.execute(
        "UPDATE run SET frontier=?, jobs=jobs+1, placements=placements+?, "
        "survivors=survivors+?, tests=tests+? WHERE id=1",
        (frontier, placements, survivors, tests),
    )
    return saved


def flush_blocks(db, buffered):
    """Commit completed jobs and their certificates atomically, then announce new finds."""
    if not buffered:
        return
    new = []
    with db:
        for payload in sorted(buffered, key=lambda b: b[0]):
            new.extend(commit_block(db, payload))
    buffered.clear()
    for hit in new:
        print(f"Found {hit['size']} primes, seed {hit['seed']}", flush=True)


def totals(db):
    row = db.execute(
        "SELECT jobs,placements,survivors,tests,(SELECT count(*) FROM found) FROM run WHERE id=1"
    ).fetchone()
    if row is None:
        raise ValueError("database contains no initialized search")
    return dict(
        zip(("jobs", "placements", "sieve_survivors", "primality_tests", "components"), row)
    )


def search(args):
    from kernel import KERNEL_VERSION

    if shutil.which("gp") is None:
        raise ValueError("PARI/GP executable gp is required to certify search results")

    # Report missing or incompatible GMP before it would be hidden by a worker startup failure.
    ProbablePrime().test(3)
    if args.workers <= 0 or (args.blocks is not None and args.blocks < 0):
        raise ValueError("workers must be positive and blocks must be nonnegative")
    seconds = args.seconds
    if seconds is None and args.blocks is None:
        seconds = 60.0
    if seconds is not None and (not math.isfinite(seconds) or seconds < 0):
        raise ValueError("seconds must be finite and nonnegative")
    with writer(args.db) as db:
        config = load_run(
            db,
            {k: getattr(args, k) for k in ("target", "sieve_bound", "block_size", "wheel")},
            KERNEL_VERSION,
        )
        # SQLite counters are signed 64-bit. Every complete job consumes block_size placements.
        job_limit = (2**63 - 1) // config["block_size"]
        (job,) = db.execute("SELECT frontier FROM run WHERE id=1").fetchone()
        ahead = {j for (j,) in db.execute("SELECT job FROM finished_ahead")}
        before = totals(db)
        pending = set()
        buffered = []
        scheduled = 0
        start = last = time.monotonic()
        interrupted = False
        next_flush = start + 1.0
        with ProcessPoolExecutor(
            max_workers=args.workers,
            mp_context=multiprocessing.get_context("spawn"),
            initializer=worker_init,
            initargs=(
                config["target"],
                config["sieve_bound"],
                config["block_size"],
                config["wheel"],
            ),
        ) as pool:
            try:
                while True:
                    while (
                        len(pending) < args.workers
                        and (args.blocks is None or scheduled < args.blocks)
                        and (seconds is None or time.monotonic() - start < seconds)
                    ):
                        while job in ahead:
                            ahead.remove(job)
                            job += 1
                        if job >= job_limit:
                            break
                        pending.add(pool.submit(work, job))
                        job += 1
                        scheduled += 1
                    if not pending:
                        break
                    timeout = max(0, next_flush - time.monotonic()) if buffered else None
                    done, _ = wait(pending, timeout=timeout, return_when=FIRST_COMPLETED)
                    has_hit = False
                    for future in done:
                        result = future.result()
                        buffered.append(result)
                        pending.discard(future)
                        has_hit = has_hit or bool(result[-1])
                    if has_hit or time.monotonic() >= next_flush:
                        flush_blocks(db, buffered)
                        next_flush = time.monotonic() + 1.0
                    if time.monotonic() - last >= 30:
                        print(json.dumps(totals(db)), file=sys.stderr, flush=True)
                        last = time.monotonic()
            except KeyboardInterrupt:
                interrupted = True
                print(
                    "Stopped scheduling. Saving completed and already-running blocks.",
                    file=sys.stderr,
                )
                flush_blocks(db, buffered)
                active = {f for f in pending if not f.cancel()}
                while active:
                    done, active = wait(active, return_when=FIRST_COMPLETED)
                    for future in done:
                        buffered.append(future.result())
                    flush_blocks(db, buffered)
            finally:
                flush_blocks(db, buffered)
        after = totals(db)
        elapsed = time.monotonic() - start
        print(
            json.dumps(
                {
                    "config": config,
                    "total": after,
                    "elapsed_seconds": round(elapsed, 3),
                    "placements_per_second": round(
                        (after["placements"] - before["placements"]) / elapsed, 1
                    )
                    if elapsed
                    else 0,
                },
                ensure_ascii=True,
            )
        )
        return 130 if interrupted else 0


def results(args):
    if args.limit < 0:
        raise ValueError("limit must be nonnegative")
    uri = args.db.resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        print(json.dumps({"totals": totals(db)}))
        for (cert,) in db.execute(
            "SELECT certificate FROM found ORDER BY size DESC,min_x,min_y LIMIT ?", (args.limit,)
        ):
            hit = json.loads(cert)
            print(cert if args.json else f"{hit['size']} primes, seed {hit['seed']}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    run = commands.add_parser("search", help="start or resume a CRT search")
    run.add_argument("--db", type=Path, required=True)
    run.add_argument("--target", type=int, help="minimum template-connected size (default 24)")
    run.add_argument(
        "--sieve-bound", type=int, help="largest sieving prime to consider (default 12000)"
    )
    run.add_argument("--wheel", type=int, help="small-prime CRT cutoff (default 61)")
    run.add_argument(
        "--block-size", type=int, help="placements tested in each CRT class (default 262144)"
    )
    run.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    run.add_argument(
        "--seconds",
        type=float,
        help="stop submitting blocks after this duration; finish active blocks",
    )
    run.add_argument("--blocks", type=int, help="maximum new blocks this invocation")
    run.set_defaults(action=search)
    view = commands.add_parser("results", help="show saved certified results")
    view.add_argument("--db", type=Path, required=True)
    view.add_argument("--limit", type=int, default=10)
    view.add_argument(
        "--json", action="store_true", help="include full member and boundary coordinates"
    )
    view.set_defaults(action=results)
    ver = commands.add_parser(
        "verify", help="certify the complete checker component through seed x y"
    )
    ver.add_argument("x", type=int)
    ver.add_argument("y", type=int)

    def verify(args):
        hit = certify_component(args.x, args.y)
        if hit is None:
            print("The seed is not a Gaussian prime.")
            return 1
        print(json.dumps(hit))
        return 0

    ver.set_defaults(action=verify)
    args = parser.parse_args(argv)
    try:
        return args.action(args) or 0
    except (ValueError, OSError, sqlite3.Error, RuntimeError, OverflowError) as e:
        parser.exit(1, f"{parser.prog}: {e}\n")


if __name__ == "__main__":
    raise SystemExit(main())
