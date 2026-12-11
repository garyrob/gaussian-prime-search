#!/usr/bin/env python3
"""Rebuild the 52 "lions" of The Gaussian Zoo and find the longest checker-move
route in each.

Renze, Wagon and Wick, "The Gaussian Zoo", Experimental Mathematics 10 (2001),
catalog every maximal admissible checker-connected set of Gaussian integers
(they call these lions): every set that could consist entirely of Gaussian
primes is congruent to part of one of the 52. The paper draws them but does
not discuss routes. This script rebuilds the catalog by the paper's method
(section 2), stops if the sizes differ from its Figure 4, then searches every
lion exhaustively for the longest route of checker moves that visits no point
twice, the kind of walk the Gaussian moat problem is about.

1. The Gaussian integers coprime to 390 = 2*3*5*13 repeat with period 390 in
   both coordinates. By the Chinese remainder theorem, every admissible set can
   be moved into one connected component of them.
2. A set that is not admissible has a blocking prime p: its points fill every
   residue class mod p. An admissible subset misses some class, so remove each
   class in turn, split what is left into components, and repeat.
3. The admissible sets left over, less those congruent to part of a larger
   one, are the lions.

Run: python3 examples/zoo_routes.py
"""

import sys
from math import isqrt

STEPS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
PERIOD = 390

# Sizes of the 52 lions in the Zoo's Figure 4.
ZOO_SIZES = ([48] * 7 + [47, 46, 45, 44, 43, 42, 42] + [41] * 4 + [39] * 3
             + [36, 36, 34, 34] + [33] * 3 + [32] * 5 + [31, 30] + [29] * 3 + [28]
             + [27] * 4 + [25, 25, 24, 23, 20, 19, 17, 12, 4])

# The Great Bird of Jordan and Rabung (1976), as in src/bird.rs: the center and
# the upper half of the 22 conjugate pairs, as (real offset, imaginary part).
GREAT_BIRD_UPPER = [(0, 0), (-1, 1), (-2, 2), (0, 2), (1, 3), (3, 3), (2, 4), (4, 4),
                    (5, 5), (4, 6), (3, 7), (5, 7), (6, 8), (7, 9), (6, 10), (7, 11),
                    (0, 12), (6, 12), (1, 13), (3, 13), (5, 13), (2, 14), (4, 14)]

# Rotations by the units and reflection in the real axis: the symmetries that
# take Gaussian primes to Gaussian primes.
SYMMETRIES = [lambda x, y: (x, y), lambda x, y: (-y, x), lambda x, y: (-x, -y),
              lambda x, y: (y, -x), lambda x, y: (x, -y), lambda x, y: (-y, -x),
              lambda x, y: (-x, y), lambda x, y: (y, x)]


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def gaussian_primes(max_norm):
    """One Gaussian prime a+bi from each associate class, as (a, b), in order
    of norm, up to max_norm."""
    found = [(1, 1)]
    for n in range(3, max_norm + 1):
        if is_prime(n) and n % 4 == 1:  # n = a^2 + b^2 splits into a+bi and a-bi
            a = next(a for a in range(1, n) if isqrt(n - a * a) ** 2 == n - a * a)
            b = isqrt(n - a * a)
            found += [(a, b), (a, -b)]
        root = isqrt(n)
        if root * root == n and is_prime(root) and root % 4 == 3:  # q = 3 mod 4 stays prime
            found.append((root, 0))
    return found


def residue_function(p):
    """A function giving the class of x+yi modulo the Gaussian prime p."""
    a, b = p
    if b == 0:
        return lambda x, y: (x % a, y % a)
    n = a * a + b * b
    i_mod = (-a * pow(b, -1, n)) % n  # a + b*i = 0 (mod p) makes i = -a/b
    return lambda x, y: (x + y * i_mod) % n


def class_count(p):
    return p[0] * p[0] + p[1] * p[1]


def components(points):
    """The checker-connected pieces of a set of points."""
    points = set(points)
    pieces = []
    while points:
        start = points.pop()
        piece, todo = [start], [start]
        while todo:
            x, y = todo.pop()
            for dx, dy in STEPS:
                neighbor = (x + dx, y + dy)
                if neighbor in points:
                    points.remove(neighbor)
                    piece.append(neighbor)
                    todo.append(neighbor)
        pieces.append(piece)
    return pieces


def canonical(points):
    """A form that is the same for any two congruent sets: equal up to the
    symmetries above and a shift."""
    forms = []
    for g in SYMMETRIES:
        moved = [g(x, y) for x, y in points]
        min_x = min(x for x, _ in moved)
        min_y = min(y for _, y in moved)
        forms.append(tuple(sorted((x - min_x, y - min_y) for x, y in moved)))
    return min(forms)


def starting_shapes():
    """Step 1: the components of the Gaussian integers coprime to 390."""
    residue = {p: residue_function(p) for p in [(2, 1), (2, -1), (3, 0), (3, 2), (3, -2)]}

    def coprime(x, y):  # odd, so not divisible by 1+i, and no other factor of 390
        return (x + y) % 2 == 1 and all(f(x, y) not in (0, (0, 0)) for f in residue.values())

    covered, shapes = set(), set()
    for start in ((x, y) for x in range(PERIOD) for y in range(PERIOD)):
        if start in covered or not coprime(*start):
            continue
        piece, todo, members = [start], [start], {start}
        while todo:
            x, y = todo.pop()
            for dx, dy in STEPS:
                neighbor = (x + dx, y + dy)
                if neighbor not in members and coprime(*neighbor):
                    members.add(neighbor)
                    piece.append(neighbor)
                    todo.append(neighbor)
                    if len(piece) > PERIOD:
                        sys.exit("A component of the integers coprime to 390 does not end; "
                                 "the method assumes they all do.")
        covered.update((x % PERIOD, y % PERIOD) for x, y in piece)
        shapes.add(canonical(piece))
    return shapes


def admissible_pieces(shapes):
    """Step 2: split each shape by its blocking primes until all pieces are
    admissible."""
    primes = gaussian_primes(max(len(s) for s in shapes))
    residue = {p: residue_function(p) for p in primes}

    def blocking_prime(shape):
        for p in primes:  # in order of norm; a prime with more classes than points cannot block
            if class_count(p) > len(shape):
                return None
            if len({residue[p](x, y) for x, y in shape}) == class_count(p):
                return p
        return None

    todo, seen, admissible = list(shapes), set(shapes), []
    while todo:
        shape = todo.pop()
        p = blocking_prime(shape)
        if p is None:
            admissible.append(shape)
            continue
        f = residue[p]
        for c in {f(x, y) for x, y in shape}:
            for piece in components(pt for pt in shape if f(*pt) != c):
                form = canonical(piece)
                if form not in seen:
                    seen.add(form)
                    todo.append(form)
    return admissible


def lions_from(admissible):
    """Step 3: drop each admissible set congruent to part of a larger one."""
    lions = []  # (shape, its eight orientations)
    for shape in sorted(admissible, key=len, reverse=True):
        ax, ay = shape[0]
        inside = any(
            all((x + bx - ax, y + by - ay) in orientation for x, y in shape)
            for lion, orientations in lions if len(lion) >= len(shape)
            for orientation in orientations
            for bx, by in orientation)
        if not inside:
            lions.append((shape, [{g(x, y) for x, y in shape} for g in SYMMETRIES]))
    return [shape for shape, _ in lions]


def longest_route(points):
    """The most points on a checker-move route that visits none twice, found by
    trying every route."""
    points = list(points)
    index = {p: k for k, p in enumerate(points)}
    neighbors = [[index[(x + dx, y + dy)] for dx, dy in STEPS if (x + dx, y + dy) in index]
                 for x, y in points]
    best = 0

    def walk(k, used, length):
        nonlocal best
        best = max(best, length)
        for m in neighbors[k]:
            if not used >> m & 1:
                walk(m, used | 1 << m, length + 1)

    for k in range(len(points)):
        walk(k, 1 << k, 1)
    return best


def main():
    lions = lions_from(admissible_pieces(starting_shapes()))
    sizes = sorted((len(lion) for lion in lions), reverse=True)
    if sizes != sorted(ZOO_SIZES, reverse=True):
        sys.exit(f"The rebuilt catalog does not match the Zoo's Figure 4: sizes {sizes}")
    print(f"Rebuilt the Zoo's {len(lions)} lions; their sizes match its Figure 4.\n")

    great_bird = canonical({(x, s * y) for x, y in GREAT_BIRD_UPPER for s in (1, -1)})
    results = []
    print("Lion size  Longest route")
    for lion in lions:
        points = longest_route(lion)
        results.append((points, lion))
        name = "  (the Great Bird)" if canonical(lion) == great_bird else ""
        print(f"{len(lion):9d}  {points - 1:2d} moves, {points:2d} points{name}")

    points, lion = max(results)
    runners_up = sorted((p for p, other in results if other is not lion), reverse=True)
    print(f"\nLongest route in any lion: {points - 1} moves through {points} points, "
          f"in the {len(lion)}-point lion"
          f"{', the Great Bird' if canonical(lion) == great_bird else ''}. "
          f"The next longest is {runners_up[0] - 1} moves.")


if __name__ == "__main__":
    main()
