"""Regression tests for crash recovery, result identity and immutable search settings."""

import tempfile
import unittest
from pathlib import Path

from gauss_hunt import commit_block, flush_blocks, load_run, totals, writer


def record(job, seed):
    return (
        job,
        10,
        3,
        2,
        [{"size": 2, "seed": seed, "members": [["10", "15"], ["11", "14"]], "boundary": []}],
    )


class JournalTest(unittest.TestCase):
    def test_out_of_order_atomic_replay(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "hunt.db"
            with writer(path) as db:
                load_run(db, {"target": 24}, "test-v1")
                with db:
                    self.assertEqual(len(commit_block(db, record(2, ["11", "14"]))), 1)
                with self.assertRaises(RuntimeError):
                    with db:
                        commit_block(db, record(1, ["10", "15"]))
                        raise RuntimeError("simulate interrupted transaction")
            with writer(path) as db:
                load_run(db, {}, "test-v1")
                with self.assertRaises(ValueError):
                    load_run(db, {"target": 26}, "test-v1")
                with self.assertRaises(ValueError):
                    load_run(db, {}, "test-v2")
                self.assertEqual(db.execute("select frontier from run").fetchone(), (0,))
                self.assertEqual(list(db.execute("select job from finished_ahead")), [(2,)])
                with db:
                    for job in (2, 0, 1, 0):
                        self.assertEqual(commit_block(db, record(job, ["10", "15"])), [])
                self.assertEqual(db.execute("select frontier from run").fetchone(), (3,))
                self.assertEqual(list(db.execute("select job from finished_ahead")), [])
                self.assertEqual(
                    totals(db),
                    {
                        "jobs": 3,
                        "placements": 30,
                        "sieve_survivors": 9,
                        "primality_tests": 6,
                        "components": 1,
                    },
                )

    def test_batch_rolls_back_and_replays_all_jobs(self):
        with tempfile.TemporaryDirectory() as folder:
            with writer(Path(folder) / "hunt.db") as db:
                load_run(db, {}, "test-v1")
                good = (0, 10, 3, 2, [])
                invalid = (1, 10, 3, 2, [{"members": []}])
                queued = [invalid, good]
                with self.assertRaises(ValueError):
                    flush_blocks(db, queued)
                self.assertEqual(queued, [invalid, good])
                self.assertEqual(totals(db)["jobs"], 0)
                queued[0] = (1, 10, 3, 2, [])
                flush_blocks(db, queued)
                self.assertEqual(queued, [])
                self.assertEqual(totals(db)["placements"], 20)
                self.assertEqual(db.execute("select frontier from run").fetchone(), (2,))

    def test_competing_writer_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "hunt.db"
            with writer(path):
                with self.assertRaisesRegex(ValueError, "another search"):
                    with writer(path):
                        pass


if __name__ == "__main__":
    unittest.main()
