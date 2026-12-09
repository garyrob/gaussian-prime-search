"""Run with a native Python that can load GMP: python -m unittest test_kernel."""

import unittest
from math import isqrt

import kernel
from certify import ProbablePrime


def explicit_size(n, is_prime):
    """Construct the actual 32-site graph and traverse it in x,y coordinates."""
    points = set()
    for a, k in kernel.SITES:
        x, y = n + a + k + 1, n + a - k
        if x == 0 or y == 0:
            axis = abs(x or y)
            prime = axis % 4 == 3 and is_prime(axis)
        else:
            prime = is_prime(x * x + y * y)
        if prime:
            points.update(((x, y), (y, x)))
    seed = (n + 1, n)
    seen = set()
    pending = [seed] if seed in points else []
    while pending:
        x, y = pending.pop()
        if (x, y) not in seen:
            seen.add((x, y))
            for dx, dy in ((-1, -1), (-1, 1), (1, -1), (1, 1)):
                q = x + dx, y + dy
                if q in points and q not in seen:
                    pending.append(q)
    return len(seen)


class KernelTests(unittest.TestCase):
    def test_quadratic_roots(self):
        for p in (2, 3, 5, 7, 13, 17, 29, 41, 73, 97, 127):
            found = list(map(set, kernel.modular_roots(p)))
            for idx, (a, k) in enumerate(kernel.SITES):
                expected = {
                    n
                    for n in range(p)
                    if ((n + a + k + 1) ** 2 + (n + a - k) ** 2) % p == 0
                }
                self.assertEqual(expected, found[idx])

    def test_crt_bijection_samples(self):
        factors, modulus = kernel.build_wheel()
        classes = kernel.wheel_class_count()
        ids = (0, 1, 2, 81, 993, classes - 1)
        residues = {kernel.class_residue(j) for j in ids}
        self.assertEqual(len(ids), len(residues))
        for n in residues:
            self.assertTrue(0 <= n < modulus)
            for p, allowed, _, _ in factors:
                self.assertIn(n % p, allowed)
                for a, k in kernel.SITES:
                    self.assertNotEqual(
                        ((n + a + k + 1) ** 2 + (n + a - k) ** 2) % p, 0
                    )
        with self.assertRaises(ValueError):
            kernel.class_residue(classes)

    def test_small_anchors(self):
        def exact(v):
            return v >= 2 and all(v % d for d in range(2, isqrt(v) + 1))

        for target in (2, 8, 12, 26, 32):
            worker = kernel.make_worker(target, 89, 100)
            for n in range(50):
                self.assertEqual(
                    worker.matches(n, kernel.ALL)[0], explicit_size(n, exact) >= target
                )

    def test_bulk_vs_individual_primality(self):
        test = ProbablePrime().test
        for target in (5, 12, 26, 32):
            worker = kernel.make_worker(target, 251, 83)
            for job in (0, 2, 99):
                anchor = kernel.class_residue(job)
                expected = []
                for offset in range(worker.block_size):
                    n = anchor + worker.modulus * offset
                    if explicit_size(n, test) >= target:
                        expected.append((n + 1, n))
                self.assertEqual(worker.run(job)["hits"], expected)

    def test_new_band_continues_past_previous_endpoint(self):
        # A two-prime cutoff gives one class, so every job advances a band.
        worker = kernel.make_worker(6, 89, 20, wheel=2)
        self.assertEqual(worker.classes, 1)
        for job in (0, 1, 2):
            expected = [
                (n + 1, n)
                for n in range(20 * job, 20 * job + 20)
                if explicit_size(n, worker.primes.test) >= 6
            ]
            self.assertEqual(worker.run(job)["hits"], expected)

    def test_partial_last_segment(self):
        old = kernel.SEGMENT_SIZE
        try:
            kernel.SEGMENT_SIZE = 7
            worker = kernel.make_worker(6, 131, 83)
            segment7 = worker.run(11)
            kernel.SEGMENT_SIZE = 83
            self.assertEqual(worker.run(11), segment7)
        finally:
            kernel.SEGMENT_SIZE = old


if __name__ == "__main__":
    unittest.main()
