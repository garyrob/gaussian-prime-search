# Gaussian prime cluster search

> **Human-written:** the project description on the repository owner's personal site, <https://garyrobinson.net/2026/12/09/gaussian-primes-and-the-moat-problem/>.
>
> **AI-written:** all the code in this repository, this README, which covers what the code found and how to run it, and all other documentation here.

## What it found

A component is a set of Gaussian primes joined by checker moves (diagonal steps of length √2), with no other Gaussian prime a checker move away from any of them. Around the origin, 96 Gaussian primes form one exceptional component. This code looks for large components elsewhere.

The largest found so far has **27 primes**. Its center is the prime 16,658,629,816,256,936,467 on the real axis, and the other 26 are 13 pairs above and below the axis. All 41 Gaussian integers one checker move outside it are composite. Its longest route that visits no prime twice has 24 moves, through 25 primes.

The code here finds it in about two and a half minutes on an Apple M4 Max: see [Search](#search). [METHOD.md](METHOD.md#the-27-prime-component) describes the component, where it first turned up and how lucky it is to meet one so early.

Earlier runs found two components of 23 primes, centered on the real axis at 5,746,961,384,300,723 and 73,117,879,710,342,023.

## Platforms

The code has been built, tested and run on an Apple Silicon Mac. Nothing in it is specific to one machine: it is Rust, C, C++ and Python using GMP, PARI/GP and SQLite. A close copy of it has also been built and run on Linux, but the Linux instructions here and in [LINUX.md](LINUX.md) have not been checked step by step. It should also run on Intel Macs, which is untested. Native Windows is not supported.

## Verify the three components

This needs only Git and Python 3.9 or later.

```sh
git clone https://github.com/garyrob/gaussian-prime-search.git
cd gaussian-prime-search
python3 proof/verify_proof.py proof/examples/16658629816256936467.json
python3 proof/verify_proof.py proof/examples/5746961384300723.json
python3 proof/verify_proof.py proof/examples/73117879710342023.json
```

The first prints `Verified 27 connected Gaussian primes and all 41 exterior neighbors.` The other two print the same line for 23 primes, with 35 and 34 exterior neighbors.

## Install dependencies

**macOS (tested)**, with [Homebrew](https://brew.sh). Leave out `rust` if you already have Rust.

```sh
brew install rust pkgconf gmp pari
```

Use a Python built for the same architecture as GMP. On Apple Silicon, Apple's `/usr/bin/python3` and Homebrew's `python3` both work.

**Debian or Ubuntu (unverified).** If the packaged Rust is too old to build the project, install the current one with [rustup](https://rustup.rs).

```sh
sudo apt install git build-essential pkg-config libgmp-dev libsqlite3-dev pari-gp python3 cargo rustc
```

The Python code uses only the standard library and loads GMP directly, so there are no Python packages to install. If it cannot find GMP, set `GMP_LIB` to the full path of the GMP shared library.

## Build and test

```sh
cargo build --release --locked
cargo test --release --locked
./target/release/gauss-hunt self-check
python3 -m unittest discover -s python -p 'test_*.py'
python3 tests/check_small_box.py
```

## Search

A search saves its progress in the SQLite file named by `--db`. Run the same command again to resume. You can change `--threads` and the time budget, but keep `--mode`, `--target`, `--wheel`, `--sieve` and `--block-size` the same, or use a new database. Without `--hours`, `--seconds` or `--blocks`, a run lasts 60 seconds. With `--blocks N` and no time limit, it runs until N more blocks are done. On a Mac, put `caffeinate -i` in front of a long search to keep the machine awake.

A run that finishes at once and finds the four-prime clusters through 18+17i and 48+47i:

```sh
./target/release/gauss-hunt search --target 4 --threads 1 --wheel 5 --sieve 97 --block-size 16 --blocks 1 --db four.sqlite
./target/release/gauss-hunt results --db four.sqlite
```

The search that finds the 27-prime component, run from its first block through the block that holds the component:

```sh
./target/release/gauss-hunt search --mode axis-wide --target 25 --threads 12 --wheel 73 --sieve 5003 --block-size 32768 --blocks 4004341 --db axis-wide-25.sqlite
./target/release/gauss-hunt results --db axis-wide-25.sqlite
```

This is the 29-site real-axis search, asked for components of 25 or more primes. With 12 threads on an Apple M4 Max it takes about two and a half minutes. The search prints one line when it certifies the component, and `results` prints all of its primes and exterior neighbors. To replay only the block that holds it, which takes a fraction of a second, start a new database at that block:

```sh
./target/release/gauss-hunt search --mode axis-wide --target 25 --threads 1 --wheel 73 --sieve 5003 --block-size 32768 --start-block 4004340 --blocks 1 --db replay-27.sqlite
./target/release/gauss-hunt results --db replay-27.sqlite
```

A day-long search for an even-sized component of 24 or more primes:

```sh
./target/release/gauss-hunt search --target 24 --threads 8 --hours 24 --db rust-24.sqlite
./target/release/gauss-hunt results --db rust-24.sqlite
```

A day-long search for a component of exactly 23 primes:

```sh
./target/release/gauss-hunt search --mode axis --target 23 --threads 8 --hours 24 --wheel 53 --sieve 5003 --block-size 32768 --db axis23.sqlite
./target/release/gauss-hunt results --db axis23.sqlite --size 23
```

`--target` is a minimum: a search records every certified component at least that large. `results --size N` shows only components of exactly N primes. Use a separate database for each mode.

| `--mode` | Searches for |
|---|---|
| `general` (default) | Components crossing the diagonal x = y, which have even size. 32-site window. |
| `diagonal-wide` | The same, with a 44-site window. See [WIDE-DIAGONAL.md](WIDE-DIAGONAL.md). |
| `axis`, `axis-mirror` | Components crossing the real axis, which can have odd size. 25-site window, targets 1–25. |
| `axis-wide`, `axis-wide-mirror` | The same, with a 29-site window, targets 1–29. |
| `bird`, `bird-mirror` | Placements of the 45-site Great Bird centered on the real axis, targets up to 45. |

To list every component of at least 4 primes that meets a rectangle, searched exhaustively (the output is JSON on stdout):

```sh
./target/release/gauss-hunt box -2 49 -2 49 --target 4
```

The Python search covers the diagonal only, more slowly, and needs no Rust. Its databases can't be used by the Rust program, or the reverse.

```sh
python3 python/gauss_hunt.py search --target 24 --workers 6 --seconds 86400 --db python-24.sqlite
python3 python/gauss_hunt.py results --db python-24.sqlite --json
```

To step through thresholds 4, 6, 8 and up automatically, saving the largest component found in `my-run/best.json` (this script runs the Rust program):

```sh
python3 examples/graduated_search.py --minutes 30 --threads 8 --dir my-run
```

## Check a component and make a proof

`verify X Y` prints, as JSON, the whole component containing the Gaussian prime X + Yi and its exterior neighbors. Either program can do it:

```sh
./target/release/gauss-hunt verify 83 0
python3 python/gauss_hunt.py verify 518747045409933 518747045409932 > component.json
```

To turn that into a proof file that anyone can check with Python alone:

```sh
python3 proof/make_proof.py component.json component-proof.json
python3 proof/verify_proof.py component-proof.json
```

## How it works

Three classical theorems and a fast probable-prime test do the speed work while the program runs. A fifth group of published results decided which shape to search, and one unproven conjecture guided the tuning. I checked each against the code.

Used while the search runs

1. Which Gaussian integers are prime (Gauss, building on Fermat's two-squares theorem). A point a+bi with a and b both nonzero is a Gaussian prime exactly when a²+b² is an ordinary prime. A point on the real axis is one when it's an ordinary prime that leaves remainder 3 when divided by 4.
   - That turns the problem into testing ordinary numbers for primality.
   - Because a+bi and a−bi give the same number, the 27 primes needed only 14 numbers to be prime.
2. −1 has a square root mod an odd prime p exactly when p leaves remainder 1 when divided by 4 (Euler's criterion). For each small prime p, this lets the program compute exactly which positions would make a given point's number divisible by p.
   - When p leaves remainder 1, that's at most 2 positions out of every p.
   - When p leaves remainder 3, it's no positions at all, unless p divides the point's height above the axis (in a diagonal search, its horizontal distance from the diagonal).
   - The diagonal and real-axis searches find the square root of −1 by raising a "non-residue" (a number with no square root mod p) to the power (p−1)/4.
3. The Chinese remainder theorem. This combines the allowed remainders for a chosen set of small primes into allowed remainders for their product. The program can then generate only the positions that survive all of those primes, instead of testing positions and throwing them away.
4. Fast probable-prime tests (Miller–Rabin and Baillie–PSW, as implemented in the GMP library). A composite number fails Miller–Rabin for at least 3 of every 4 test bases, so checking a 39-digit number takes microseconds. Only a cluster that passes these tests gets a full proof from the PARI/GP math system. The shareable proof files are built on Lucas's primality theorem.

Used to choose what to search

5. Admissible shapes (Jordan & Rabung 1976; Vardi 1998; Renze, Wagon & Wick 2001). A shape is "admissible" if small primes don't rule it out, meaning it could in principle be all primes. Gaussian integers that have no prime factor in common with 2, 3, 5 or 13 repeat with period 390 in both directions. Combined with the Chinese remainder theorem and a computer check of the other small primes, that means every admissible shape whose points are joined by checker moves fits inside one of 52 maximal shapes, including the 45-point Great Bird. That's why the program can use fixed shapes instead of searching the whole plane. It slides them along a line of mirror symmetry, where each mirror pair needs only one number to be prime. Some of its searches run along the diagonal and others along the real axis. A real-axis search found this cluster, using a 29-point shape that is a piece of the Great Bird.

Not a theorem

- The Bateman–Horn conjecture is unproven. It predicts how often a set of polynomials are prime at the same time. It was used to tune the settings and to produce the time estimates, including the estimate that a 27-prime cluster would typically take days to find, not minutes.

None of this rests on the conjecture for correctness. The 27-prime result is proven: every member is proven prime and every neighbor proven composite.

## More

- [LINUX.md](LINUX.md): benchmarking thread counts, week-long runs and restarting after a reboot on Linux (not checked step by step)
- [DAY-ESTIMATE.md](DAY-ESTIMATE.md): what a day of searching might find. `python3 examples/cluster_times.py --million-per-second 500` prints median search times for sizes 24–45.
- `python3 examples/zoo_routes.py`: rebuilds the 52 maximal shapes cataloged in *The Gaussian Zoo* (Renze, Wagon and Wick, 2001), checks their sizes against the paper and finds the longest checker-move route in each. The longest is 40 moves through 41 points, in the Great Bird. It takes a few seconds.
- [ODD-SIZES.md](ODD-SIZES.md): a 23-site shape whose exterior neighbors can all be kept composite
- [FAST-AXIS.md](FAST-AXIS.md): an optional C++ packed-sieve search for 23 connected primes on the real axis
- [historical/](historical/README.md): the original C++ search that found both 23-prime components
- [METHOD.md](METHOD.md): how the search works, the 27-prime component, benchmarks and sources
