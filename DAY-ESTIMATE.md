# What a day of the diagonal search might find

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/my-trivial-but-fun-new-finding-in-number-theory/>.

If the Rust compact diagonal search sustains **100 million selected placements per second** for 24 hours on a fresh database, a prime-pattern heuristic predicts **about 17 placements with at least 24 connected primes, including about 1.2 with at least 26**. This assumes a wheel cutoff of 73 and 32,768 placements per block. The rate counts placements handed to the segmented sieve. A single placement contains up to 16 distinct norms.

| Assumed sustained rate | Placements in 24 hours | Expected hits ≥24 | Expected hits ≥26 |
|---|---:|---:|---:|
| 50 million/s | 4.32 trillion | 8.3 | 0.58 |
| 100 million/s | 8.64 trillion | 16.6 | 1.17 |
| 200 million/s | 17.28 trillion | 33.2 | 2.33 |

These are counts of successful placements, and a search can finish with zero. Several anchors can in principle lead the certification routine to the same complete component. The search database counts each distinct physical component once. A measured short-run throughput or an expected count alone gives no measured probability of a one-day discovery.

## Reproduce the calculation

From the source directory, using Python 3.9 or later, run

```sh
python3 examples/day_estimate.py
python3 examples/day_estimate.py --million-per-second 200 --hours 24
python3 examples/day_estimate.py --prime-cutoff 100000
```

The script imports the release's 16-site half-template and residue rules and runs the estimate without launching a prime search. Reflection across the main diagonal supplies a second prime for each prime norm. A connected patch across that line with at least 24 sites contains one of 11 connected 12-site half-templates through the seam. For at least 26 the corresponding number is 9 connected 13-site half-templates.

For each such subset, the Bateman–Horn heuristic estimates the chance that its norm polynomials are simultaneously prime. Inclusion–exclusion handles overlaps among subsets at the same anchor. After combining identical unions there are 26 terms for the 24-site target and 21 for the 26-site target. For a union with \(d\) different norms and \(\nu(p)\) distinct root residues modulo \(p\), its density near an anchor \(n\) is approximated by

\[
\frac{1}{[\log(2n^2)]^d}
\prod_p\frac{1-\nu(p)/p}{(1-1/p)^d}.
\]

For a prime included in the wheel, replace the numerator with 1 because every tested placement has already passed that prime. Above the finite bound on collisions between roots of these quadratics, the number of roots is exactly \(2d\) for primes congruent to 1 modulo 4 and zero for those congruent to 3 modulo 4. The implementation truncates the product at one million. Lowering the cutoff to 100,000 changes the two default 24-hour counts from 16.61 and 1.166 to 16.55 and 1.162. That comparison checks numerical sensitivity to the cutoff, not the accuracy of the conjecture. [Bateman–Horn survey](https://doi.org/10.1016/j.exmath.2019.04.005)

The first band contains **34,628,173,824,000 placements**, one block for each eligible CRT class. The estimate averages densities over the first band's coordinate range, treating offsets in a large partial set of classes as representative. It approximates each norm by \(2n^2\) inside the logarithm, uses logarithmically spaced integration intervals, and omits anchors below one million where the large-coordinate approximation is unsuitable. Later bands, other cutoffs or block sizes, odd-sized axial searches and the Great Bird require their own estimates. The extrapolation also assumes that the specified throughput continues for the full duration.
