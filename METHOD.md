# How the search works

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/gaussian-primes-and-the-moat-problem/>. For how to run the code, see the [README](README.md).

This program searches for large clusters away from the exceptional 96-prime component around the origin. A checker move from `(x,y)` adds one of `(1,1), (1,-1), (-1,1), (-1,-1)`. The size reported for a discovery is the number of primes in its entire connected component. Every reported member and every site on its exterior boundary is checked with PARI/GP.

The Python version runs the diagonal search using CPython, GMP and PARI/GP. The Rust version also supplies a faster diagonal search, two real-axis search templates for odd sizes, a Great Bird search, and a complete search of a finite rectangle. Unless stated otherwise, the timings below were obtained on an Apple M4 Max MacBook Pro.

`proof/examples` holds three certificates. `16658629816256936467.json` verifies 27 primes and 41 composite exterior neighbors. The Rust `axis-wide` search found that component, as described [below](#the-27-prime-component). `5746961384300723.json` verifies 23 primes and 35 composite exterior neighbors. All 23 of those primes are part of the reflected Great Bird. `73117879710342023.json` verifies 23 primes and 34 composite exterior neighbors. Each certificate contains both coordinates of every member. The [original C++ search](historical/README.md) found both 23-prime components.

## Why the diagonal is worthwhile

In the half-plane \(x>y\), represent one site by an anchor \(n\) and small offsets \((a,k)\). Its Gaussian coordinates and ordinary prime candidate are

\[
(x,y)=(n+a+k+1,\ n+a-k),\qquad q_{a,k}(n)=x^2+y^2.
\]

The reflected site \((y,x)\) has the same norm. A half-pattern that includes a site with \(k=0\) connects to its reflection by a single checker move. Thus a 26-point cluster can require only 13 distinct prime values. The search uses a compact 32-site pattern with 16 reflected pairs and considers many connected subsets. If a qualifying portion extends beyond the template, the verifier measures the entire component. A fixed template covers only selected configurations in the plane.

1. **Select favorable placements.** For each small rational prime, determine which residues of the anchor make a site composite. For odd \(p\), use \(2q=(2n+2a+1)^2+(2k+1)^2\). If \(p\equiv1\pmod4\), a square root of \(-1\) yields roots by modular arithmetic. If \(p\equiv3\pmod4\), both terms must vanish modulo \(p\). In discovery mode, where possible, choose anchor residues that let all 16 pairs survive the wheel primes. This deliberate choice skips other placements that might also contain a qualifying subset.
2. **Generate classes on demand.** The Chinese remainder theorem combines one allowed residue per wheel prime into a progression \(r+jM\). The program indexes the combinations directly, visits a block in each class, and moves to a disjoint band after visiting all classes. It never builds a list of all the classes. A wheel through 61 gives 24,576,000 classes and modulus 36,304,757,584,095. A larger wheel can reduce prime density per placement by pushing coordinates farther from the origin.
3. **Reject impossible shapes in bulk.** Both implementations sieve a block of anchors by additional primes. At threshold 26, the chosen template has nine connected 13-site half-patterns through the reflection line. Nine sites are compulsory in every one. Python uses strided byte-array assignments to sieve the compulsory sites, then CPython's compiled large-integer AND/OR operations to combine the masks for the optional ones. Rust uses a 16-bit site mask per placement and a precomputed connectivity table. Both test compulsory sites first when they reach GMP.
4. **Certify the complete component.** GMP's probable-prime test screens the remaining large norms. PARI's `isprime` supplies a proven yes/no answer. The verifier follows the four checker moves in the actual lattice and checks every exterior neighbor. On either coordinate axis it tests the absolute nonzero coordinate for ordinary primality and congruence to 3 modulo 4. Search output includes exact decimal strings for all coordinates, so readers using JavaScript can read the data without rounding.

## Search modes

| Goal | Method and coverage |
|---|---|
| Large even component | Rust `general` and the Python search target components crossing the diagonal \(x=y\). Away from the central exceptional component, every prime in such a component has a distinct reflected partner, so the complete component has even size. |
| Large odd component | Rust `axis`, `axis-mirror`, `axis-wide` and `axis-wide-mirror` target components crossing the real axis. Their parity agrees with the number of real-axis primes in the complete component. The complete component may have more members than the template. |
| Part of the Great Bird | The Rust bird modes center the 45-point pattern on a coordinate axis. The positive half has 22 quadratic norms, plus the center must be an ordinary prime congruent to 3 modulo 4. The program counts sites joined to the center by a path entirely within the prescribed bird. It reports this count separately from the whole component size. The two modes cover both orientations along the real axis, equivalent to both signed directions. |
| The complete Great Bird | Set the bird target to 45. Divisibility pruning respects all 23 conditions. The campaign searches axis-aligned placements. A short or day-long run leaves the existence question open. |
| Every shape meeting a specified rectangle | The Rust box mode constructs the periodic graph of integers coprime to 390. The lifted checker-connected pieces have at most 71 sites. It enumerates whole translated pieces intersecting the rectangle, accounts separately for components containing Gaussian prime divisors of 390, then certifies the actual components. A component touching the box is reported in full even when some sites lie outside it. This mode is exhaustive within the inclusive bounds. |

The default rectangle search excludes the already-known central component. Pass `--include-central` to include it. Rust supports signed 128-bit coordinates with headroom for neighboring sites and forms the norms in GMP. The box command requires 1,560 units of coordinate headroom at each signed-128-bit extreme.

For exactly 23 connected primes, use the real-axis modes. Reflection across the real axis fixes each real prime and pairs off the other members of its component. The compact axial template has one real prime and 12 conjugate pairs. In that template, three different connected sets of 23 sites share the same divisibility sieve. The wider 29-site template has a 19-site core with four ways to reach 23 by adding two pairs.

A search records verified components of size **at least** its target. For example, a 21-site seed can prompt a flood fill that finds another pair outside the template. `results --size 23` prints only records whose full component has **exactly 23** members. An empty result means that the searched placements have yielded no verified component of that exact size.

`axis` and `axis-mirror` use the compact 25-site template, with targets 1 through 25. `axis-wide` and `axis-wide-mirror` use the 29-site template, with targets 1 through 29. Each mirror reverses the template's real offsets relative to its positive anchor. At targets of 15 or higher these modes choose small-prime residues favorable to *all* template sites. At targets of 19 or higher they permit a seed two sites below the requested threshold, then test its entire component. This is a targeted search over selected placements. The `box` mode covers every shape meeting a finite rectangle.

## The 27-prime component

The largest component found so far has 27 primes: the real prime 16,658,629,816,256,936,467 and 13 conjugate pairs. Measured from that center, they fill every site of the 29-site `axis-wide` template except the pair at 3 ± 7i. The two Gaussian integers there share a norm that is divisible by 233. The component has no loops. Its longest route that visits no prime twice has 24 checker moves and runs between 6 − 10i and 6 + 10i through 25 primes. All 41 exterior neighbors are composite. The template lies inside the Great Bird, so the component does too.

The component was found on a 12-core Linux box by the `axis-wide` search, with wheel cutoff 73, sieve cutoff 5,003 and 32,768 placements per block. That machine ran a variant of this code. A driver script ran the search in 30-second turns with a diagonal search, on 20 threads, and the component turned up 7 minutes 48 seconds into the run. The driver script is not in this repository, and three files it relied on were different there: `src/main.rs`, `src/run.rs` and `src/hunt.rs`, which handle the options, the search loop and the block numbering. The files that hold the template, the sieve and the primality tests (`src/bird.rs`, `src/prime.rs` and `native/prime.c`) were byte for byte the ones here.

The code here reproduces the result. Run on its own from a new database with a target of 25, the search reaches the component in block 4,004,340, after about 131 billion placements, and certifies no other component of 25 or more primes on the way. With 12 threads on an Apple M4 Max that takes a little under two and a half minutes (three runs took between 2 minutes 16 seconds and 2 minutes 26 seconds). The [README](README.md#search) gives the commands, including a replay of that one block.

Finding it so early was lucky. The time model behind `examples/cluster_times.py` puts the median wait for the first 27-prime component from this search at about 153 trillion placements, more than a thousand times as many. It expects 0.10 such components in the whole first band of blocks, and the search had covered 1.4% of that band, which makes the chance roughly one in 700. The model rests on the Bateman–Horn conjecture, so these are heuristic estimates.

## Small cases

The independent small-box check (`tests/check_small_box.py`) uses integer trial division and a breadth-first traversal of physical lattice sites. It compares every component reported by the production rectangle search with that independent enumeration, including all exterior neighbors.

In the square from −2 through 49 on each axis, the checker verifies 46 noncentral components of size at least four. Six cross the square's edge. Of the 28 components with exactly four members, 4 are straight, 8 are L-shaped, 8 are squares, 4 are S-shaped, and 4 are T-shaped. Shapes are identified up to rotations and reflections on the checker lattice. The script also tests thresholds 1, 2 and 3 on a smaller rectangle.

The small target-4 diagonal run in the README finds the isolated four-prime clusters through `18+17i` and `48+47i`. A small odd-size run, `gauss-hunt search --mode axis --target 3 --threads 1 --wheel 5 --sieve 97 --block-size 16 --blocks 1 --db odd-small.sqlite`, includes the isolated triple \(19,20+i,20-i\). The verifier at 83 returns \(83,84+i,84-i,85+2i,85-2i\). Further checks at real anchors 383 and 1,523 give complete components of seven and nine primes, respectively.

## Checkpoints and tuning

A search commits completed work and corresponding certified discoveries together in a local SQLite database. Re-running a command resumes the search. An abrupt stop can require some unfinished work to be repeated. Stops requested by the time budget take effect between batches. The result key identifies a full component by its lexicographically smallest physical site. Two distant copies with the same shape count separately. The Python and Rust databases use different schemas. Give each its own file.

Python remembers the threshold, wheel cutoff, sieve cutoff and block size on resume. Rust validates all of these against the command, so repeat the original options. Worker counts and time budgets can change. Use `--blocks` for a reproducible test. For a fresh Rust database, `--start-block N` starts at a chosen class/block index. This permits disjoint searches at a new threshold if the wheel and block size are unchanged. Changing wheel or block size changes the index mapping.

Python defaults to a wheel cutoff of 61, sieve cutoff of 12,000 and 262,144 placements per block. Rust's diagonal defaults are 73, 20,000 and 32,768 respectively. The larger Python block amortizes its per-class setup. Tuning involves two quantities: how fast the laptop screens placements and how often a placement produces the desired connected shape. Bateman–Horn estimates inform the second quantity. They are conjectural and cannot certify that a search will succeed.

## Benchmark

With six workers on one M4 Max, using wheel 61, a sieve through 12,000 and 2,048 blocks of 262,144 placements at target 24:

| Implementation | Wall time from process launch to exit | Placements | After sieve and connectivity test | GMP tests | Certified hits |
|---|---:|---:|---:|---:|---:|
| Python 3.14, CPython compiled operations and GMP | 5.32 s | 536,870,912 | 224,125 | 278,455 | 0 |
| Rust release build and GMP | 0.84 s | 536,870,912 | 224,125 | 278,455 | 0 |

These are the same anchors in the same order within each block. The measurements include initialization and checkpoint writes. They are short-run timings. With smaller blocks, Python spends a larger fraction of its time preparing each class. Thermals, available cores and target size affect sustained throughput.

## Proof certificates

Proof generation uses PARI to factor the smaller numbers needed for Lucas primality certificates. The recipient only needs the proof file and the verifier, which uses Python’s standard library. It checks the prime proofs for all members, compositeness of the exterior sites, and the entire component’s connectivity and boundary.

## Sources

- J. H. Jordan and J. R. Rabung, *Local distribution of Gaussian primes* (1976), for checker-move configurations and the Great Bird. [Journal article](https://doi.org/10.1016/0022-314X%2876%2990020-2)
- Ilan Vardi, *Prime Percolation* (1998), §7, for the period-390 construction and the distinction between admissible shapes and actual prime clusters. [Journal article](https://doi.org/10.1080/10586458.1998.10504373)
- John Renze, Stan Wagon and Brian Wick, *The Gaussian Zoo* (2001), for the classification of 52 maximal admissible shapes and occurrence heuristics. [Journal article](https://doi.org/10.1080/10586458.2001.10504440)
- Jonathan P. Sorenson and Jonathan Webster, *Two algorithms to find primes in patterns* (2020), for wheel and segmented prime-pattern searches. Their complexity bounds apply to linear patterns. The norm polynomials here are quadratic. [Journal article](https://doi.org/10.1090/mcom/3501)
- S. L. Aletheia-Zomlefer, L. Fukshansky and S. R. Garcia, *The Bateman–Horn conjecture: Heuristic, history, and applications*, for the density model used in estimating search yield. [Journal article](https://doi.org/10.1016/j.exmath.2019.04.005)
- GMP and PARI/GP documentation on screening and proof. [GMP number-theoretic functions](https://gmplib.org/manual/Number-Theoretic-Functions.html) · [PARI arithmetic functions](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Arithmetic_functions.html)
