"""Bulk CPython sieve for checker-connected Gaussian primes symmetric about y=x.

At anchor n, upper site (a,k) stands for (n+a+k+1, n+a-k). Swapping
coordinates supplies its equally prime partner. The template has one site
(k=0) whose checker move crosses the symmetry line. A connected component of
h upper sites containing that site therefore gives 2*h connected primes.
"""

from functools import lru_cache, reduce
from itertools import combinations
from math import isqrt, prod
from operator import and_, or_

from certify import ProbablePrime

KERNEL_VERSION = "compact32-v2"
DEFAULT_WHEEL = 61
# Cap the transient work area independently of the scheduling block size.
SEGMENT_SIZE = 1 << 20
SITES = (
    (-1, 3),
    (-1, 6),
    (0, 0),
    (0, 1),
    (0, 3),
    (0, 4),
    (0, 5),
    (0, 6),
    (1, 1),
    (1, 2),
    (1, 3),
    (1, 6),
    (2, 2),
    (3, 2),
    (4, 1),
    (4, 2),
)
SEAM = SITES.index((0, 0))
ALL = (1 << len(SITES)) - 1


def primes_through(bound):
    alive = bytearray([1]) * (bound + 1)
    for p in range(2, isqrt(bound) + 1):
        if alive[p]:
            alive[p * p :: p] = bytes((bound - p * p) // p + 1)
    return [p for p in range(2, bound + 1) if alive[p]]


def index_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def neighbors():
    return [
        sum(
            1 << j
            for j, (other_a, other_k) in enumerate(SITES)
            if abs(a - other_a) + abs(k - other_k) == 1
        )
        for a, k in SITES
    ]


ADJACENT = neighbors()


def seam_component(mask):
    frontier = mask & (1 << SEAM)
    visited = frontier
    while frontier:
        reachable = 0
        for j in index_bits(frontier):
            reachable |= ADJACENT[j]
        frontier = (reachable & mask) & ~visited
        visited |= frontier
    return visited


def connected_subsets(size):
    # A component of at least size contains a connected subset of exactly size
    # through the seam (remove leaves of a rooted spanning tree).
    groups = []
    other = [i for i in range(len(SITES)) if i != SEAM]
    for indices in combinations(other, size - 1):
        mask = (1 << SEAM) | sum(1 << j for j in indices)
        if seam_component(mask) == mask:
            groups.append(mask)
    return groups


def modular_roots(p):
    """For each site, residue(s) of n for which p divides its squared norm.

    Twice the norm is (2*n + 2*a + 1)^2 + (2*k+1)^2. The norm itself
    is always odd. For p=3 mod 4, both squares must vanish individually.
    """
    if p == 2:
        return [() for _ in SITES]
    half = (p + 1) // 2
    sqrt_minus_one = None
    if p % 4 == 1:
        nonresidue = 2
        while pow(nonresidue, (p - 1) // 2, p) == 1:
            nonresidue += 1
        sqrt_minus_one = pow(nonresidue, (p - 1) // 4, p)
    result = []
    for a, k in SITES:
        offset = -(2 * a + 1)
        b = 2 * k + 1
        if b % p == 0:
            roots = (offset * half % p,)
        elif sqrt_minus_one is not None:
            delta = sqrt_minus_one * b
            roots = ((offset - delta) * half % p, (offset + delta) * half % p)
        else:
            roots = ()
        result.append(roots)
    return result


@lru_cache(maxsize=16)
def build_wheel(wheel_limit=DEFAULT_WHEEL):
    if not 2 <= wheel_limit <= 127:
        raise ValueError("wheel limit must be between 2 and 127")
    period = 1
    factors = []
    for p in primes_through(wheel_limit):
        forbidden = {r for roots in modular_roots(p) for r in roots}
        if not forbidden or len(forbidden) == p:
            continue
        allowed = tuple(r for r in range(p) if r not in forbidden)
        factors.append((p, allowed, period, pow(period, -1, p)))
        period *= p
    return factors, period


def wheel_class_count(wheel=DEFAULT_WHEEL):
    factors, _ = build_wheel(wheel)
    return prod(len(allowed) for _, allowed, _, _ in factors)


def class_residue(class_id, wheel=DEFAULT_WHEEL):
    factors, _ = build_wheel(wheel)
    classes = wheel_class_count(wheel)
    if not 0 <= class_id < classes:
        raise ValueError(f"class ID must be in [0, {classes})")
    residue = 0
    for p, allowed, period, inverse in factors:
        class_id, digit = divmod(class_id, len(allowed))
        residue += period * ((allowed[digit] - residue) * inverse % p)
    return residue


def coordinates(n, index):
    a, k = SITES[index]
    return n + a + k + 1, n + a - k


class Worker:
    def __init__(self, target, sieve_bound, block_size, wheel=DEFAULT_WHEEL):
        if not 2 <= target <= 32:
            raise ValueError("target must be between 2 and 32")
        if not wheel <= sieve_bound <= 1_000_000:
            raise ValueError(
                "sieve bound must be at least the wheel limit and at most 1000000"
            )
        self.wheel = wheel
        self.factors, self.modulus = build_wheel(wheel)
        self.classes = wheel_class_count(wheel)
        if block_size < 1:
            raise ValueError("block size must be positive")
        self.block_size = block_size
        self.primes = ProbablePrime()
        # At smaller anchors a sieving prime may equal the norm, or a site may
        # lie on a coordinate axis. Handle these individually by the exact rule.
        max_offset = max(abs(a) + k + 1 for a, k in SITES)
        self.direct_end = isqrt(sieve_bound) + max_offset + 1
        self.groups = connected_subsets((target + 1) // 2)
        self.required = reduce(and_, self.groups)
        self.required_order = tuple(index_bits(self.required))
        self.optional = tuple(index_bits(reduce(or_, self.groups) ^ self.required))
        self.terms = [tuple(index_bits(group ^ self.required)) for group in self.groups]
        self.rules = []
        for p in primes_through(sieve_bound):
            if self.modulus % p == 0:
                continue
            roots = modular_roots(p)
            if not any(roots):
                continue
            inverse = pow(self.modulus, -1, p)
            required_roots = {r for j in self.required_order for r in roots[j]}
            groups = [required_roots, *(roots[j] for j in self.optional)]
            for bank, points in enumerate(groups):
                if points:
                    self.rules.append(
                        (bank, p, inverse, tuple(r * inverse % p for r in points))
                    )

    def site_is_prime(self, n, index):
        x, y = coordinates(n, index)
        if x == 0 or y == 0:
            axis = abs(x or y)
            return axis % 4 == 3 and self.primes.test(axis)
        return self.primes.test(x * x + y * y)

    def matches(self, n, screened_mask):
        if screened_mask & self.required != self.required:
            return False, 0
        tests = 0
        for j in self.required_order:
            tests += 1
            if not self.site_is_prime(n, j):
                return False, tests
        possible = screened_mask
        known = self.required
        # A passing group can be returned as soon as every member is known.
        for j in self.optional:
            if any(known & group == group for group in self.groups):
                return True, tests
            bit = 1 << j
            if possible & bit:
                tests += 1
                if self.site_is_prime(n, j):
                    known |= bit
                else:
                    possible ^= bit
                    if not any(possible & g == g for g in self.groups):
                        return False, tests
        return any(known & group == group for group in self.groups), tests

    def patterns(self, anchor):
        """Write sieve progressions once per class; group by destination bank."""
        lists = [[] for _ in range(1 + len(self.optional))]
        for bank, p, inverse, roots in self.rules:
            shift = anchor % p * inverse % p
            lists[bank].extend((p, (r - shift) % p) for r in roots)
        return lists

    def run(self, job):
        if job < 0:
            raise ValueError("job ID must be nonnegative")
        band, class_id = divmod(job, self.classes)
        base = (
            class_residue(class_id, self.wheel) + band * self.block_size * self.modulus
        )
        return self.scan(base, self.block_size)

    def scan(self, base, count):
        """Test exactly n=base+k*modulus for k=0,...,count-1.

        Caller supplies a wheel-eligible base. This check on the public method
        prevents silent false positives in the sieve if a custom base is used.
        """
        if count < 0 or base < 0:
            raise ValueError("negative coordinate or count")
        if any(base % p not in allowed for p, allowed, _, _ in self.factors):
            raise ValueError("base must belong to the selected CRT wheel")
        result = {
            "placements": count,
            "screen_survivors": 0,
            "primality_tests": 0,
            "hits": [],
        }

        def test(n, mask):
            result["screen_survivors"] += 1
            passed, tests = self.matches(n, mask)
            result["primality_tests"] += tests
            if passed:
                result["hits"].append(coordinates(n, SEAM))

        k = 0
        while k < count and base + k * self.modulus < self.direct_end:
            test(base + k * self.modulus, ALL)
            k += 1
        if k == count:
            return result
        progressions = self.patterns(base)
        while k < count:
            length = min(SEGMENT_SIZE, count - k)
            zeros = memoryview(bytes(length))
            ones = bytearray([1]) * length
            banks = []
            for marks in progressions:
                bank = ones.copy()
                for p, r in marks:
                    start = (r - k) % p
                    if start < length:
                        bank[start::p] = zeros[: 1 + (length - 1 - start) // p]
                banks.append(bank)
            # One byte per candidate. Arbitrary-precision AND/OR use CPython's
            # compiled loops to evaluate all conditions across the whole batch.
            candidates = int.from_bytes(banks[0], "little")
            if self.optional:
                big = {
                    j: int.from_bytes(bank, "little")
                    for j, bank in zip(self.optional, banks[1:])
                }
                candidates &= reduce(
                    or_, (reduce(and_, (big[j] for j in term)) for term in self.terms)
                )
            flags = candidates.to_bytes(length, "little")
            pos = flags.find(b"\x01")
            while pos >= 0:
                mask = self.required
                for j, bank in zip(self.optional, banks[1:]):
                    if bank[pos]:
                        mask |= 1 << j
                test(base + (k + pos) * self.modulus, mask)
                pos = flags.find(b"\x01", pos + 1)
            k += length
        return result


def make_worker(target, sieve_bound, block_size, wheel=DEFAULT_WHEEL):
    return Worker(target, sieve_bound, block_size, wheel)
