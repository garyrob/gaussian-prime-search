# An admissible isolated 23-prime shape

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/my-trivial-but-fun-new-finding-in-number-theory/>.

An odd number of sites can be reached by centering the shape on a Gaussian prime on the real axis. Here is a connected 23-site example for which every local divisibility condition can be satisfied and all 34 exterior checker neighbors can simultaneously be forced composite. Finding an actual all-prime placement of this particular shape is a separate computational problem.

Place the center at the real integer \(t\). Add the following offsets \((a,b)\) as Gaussian integers \(a+bi\), together with their reflections \((a,-b)\).

```text
(-6,4) (-5,3) (-5,5) (-4,2) (-3,1) (-2,2)
(-1,1)  (0,0)  (0,2)  (1,3)  (1,5)  (2,4)
```

There is one center and eleven reflected pairs. The center requires \(t\) prime with \(t\equiv3\pmod4\). Each pair requires one ordinary prime of the form \((t+a)^2+b^2\). Take

\[
t=12{,}547+22{,}620k,\qquad k\ge0,\qquad 22{,}620=4\cdot3\cdot5\cdot13\cdot29.
\]

At \(k=0\), all twelve required values avoid every prime up to 23 and also 29. For any larger prime \(p\ne29\), the product of the twelve polynomials in \(k\) has degree 23 and nonzero leading coefficient modulo \(p\). It therefore has at most 23 roots, leaving at least one allowable residue. This proves admissibility in the given progression.

Every exterior checker neighbor has an ordinary primality requirement divisible by at least one of 3, 5, 13, or 29 throughout the progression. For an exterior point on the real axis we test its positive real coordinate directly. For every other exterior point we test its squared norm. All those values exceed 29 for \(k\ge0\), so each neighbor is Gaussian composite. Consequently, any successful placement gives a component of exactly 23 primes. The twelve required polynomials are distinct and irreducible over the rationals. The Bateman–Horn conjecture would imply infinitely many such placements.

The following Python 3.9+ check uses only the standard library.

```python
from math import gcd, prod

half = {(-6,4), (-5,3), (-5,5), (-4,2), (-3,1), (-2,2),
        (-1,1), (0,0), (0,2), (1,3), (1,5), (2,4)}
shape = half | {(a, -b) for a, b in half}
R, M = 12547, 22620

def value(t, site):
    a, b = site
    return t + a if b == 0 else (t + a)**2 + b*b

def neighbors(site):
    a, b = site
    return {(a+i, b+j) for i in (-1, 1) for j in (-1, 1)}

reached = {(0, 0)}
queue = [(0, 0)]
for site in queue:
    new = (neighbors(site) & shape) - reached
    reached.update(new)
    queue.extend(new)
outside = set().union(*(neighbors(site) for site in shape)) - shape

assert reached == shape and len(shape) == 23 and len(outside) == 34
assert R % 4 == 3 and M == 4*3*5*13*29
small_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
assert all(gcd(value(R, s), prod(small_primes)) == 1 for s in half)
assert all(value(R, s) > 29 and gcd(value(R, s), M) > 1 for s in outside)
print("23 connected sites, 34 forced-composite neighbors, all finite checks passed")
```
