# Fast search for 23 connected primes on the real axis

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/my-trivial-but-fun-new-finding-in-number-theory/>.

This optional C++17 program implements the packed sieve that first found the 23-prime component centered at **5,746,961,384,300,723**. It scans four specific connected shapes. Each has a central rational prime congruent to 3 modulo 4 and eleven pairs of Gaussian primes exchanged by conjugation. A hit requires twelve distinct prime values. The general diagonal search and the Great Bird search use separate programs.

## Build and replay

On Debian or Ubuntu, install `g++`, `pkg-config`, `libgmp-dev` and `pari-gp`. On macOS, use the Xcode Command Line Tools and Homebrew packages `pkg-config`, `gmp` and `pari`. From the unpacked source directory:

```sh
c++ -O3 -std=c++17 native/odd_replay.cpp $(pkg-config --cflags --libs gmp) -o odd_replay
./odd_replay --start-block 2735168 --blocks 1
python3 python/gauss_hunt.py verify 5746961384300723 0
```

The replay prints a candidate with `target_mask: 2`. The following summary reports 8,192 placements, 20 survivors of the packed sieve, 42 GMP tests and one candidate. The independent Python verifier invokes PARI/GP to prove primality, to grow the component through all four checker moves, and to check every exterior neighbor. Its exact component size is 23.

## Running additional blocks

Each block covers 8,192 distinct positive real centers. `--start-block` is inclusive and `--blocks` is a count. The next block after a completed run is `start-block + blocks`. Choose disjoint intervals to run several copies at once. For example:

```sh
./odd_replay --start-block 10000000 --blocks 1000000 > axis-10m.jsonl &
./odd_replay --start-block 11000000 --blocks 1000000 > axis-11m.jsonl &
wait
```

Candidate lines are flushed immediately. A summary line confirms completion of an interval. After an interruption, rerun any interval that lacks a summary. Each worker builds its own sieve tables. For a long search use chunks large enough to amortize initialization, keeping separate output files for each interval. To verify another reported candidate, pass its decimal `x` and `0` to the verification command above.

The CRT wheel retains positive centers where at least two target shapes avoid all selected small divisors, using 34,939,328 residue classes modulo 13,201,730,030,580. It gives classes where more target shapes survive higher priority. The packed sieve tests 64 consecutive members of a class in each machine word. GMP tests the surviving centers. This is a targeted search and can miss examples at other residues and other shapes. The program accepts complete coordinate bands fitting in unsigned 64 bits (block IDs 0 through 5,939,685,759). All squared norms use GMP integers.
