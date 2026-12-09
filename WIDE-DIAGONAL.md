# Wide diagonal search

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/my-trivial-but-fun-new-finding-in-number-theory/>.

The Rust mode `diagonal-wide` searches the 44-site window used for the even-size time forecasts. The window has 22 sites on each side of the line x = y. Its two possible crossings of that line are ten diagonal steps apart. The code checks both crossings and follows each qualifying seed across the entire Gaussian-prime lattice to certify its component. The `general` mode uses the original 32-site window.

Start a one-minute search for a component of at least 24 Gaussian primes with a separate checkpoint.

```sh
cargo build --release --locked
./target/release/gauss-hunt search --mode diagonal-wide --target 24 --wheel 73 --sieve 20000 --block-size 32768 --threads 4 --seconds 60 --db diagonal-wide-24.sqlite
./target/release/gauss-hunt results --db diagonal-wide-24.sqlite --size 24
```

Repeat the same search command to resume. Change the worker count or duration as needed. Use a separate database for each mode, threshold, wheel, sieve cutoff, or block size. Search thresholds are inclusive. The results command above selects complete components of exactly 24 primes. For the wheel cutoffs for the other target sizes, run `python3 examples/cluster_times.py`. Hardware rates and waiting times vary by target.

The wheel selects favorable translations of this particular window. A run ending without a hit establishes no global bound on cluster size. The current search uses signed 128-bit lattice coordinates and bounded checkpoint counters.
