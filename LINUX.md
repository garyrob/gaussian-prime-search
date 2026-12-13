# Continue the Gaussian-prime search on Debian

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/gaussian-primes-and-the-moat-problem/>.

**Not checked step by step.** A variant of this code ran on a Linux box and found the 27-prime component there ([METHOD.md](METHOD.md#the-27-prime-component) says how it differed). These instructions were written on an Apple Silicon Mac, though, and have not been checked on Linux one step at a time. They should work on Debian or Ubuntu.

This repository is sufficient to start a fresh search on Debian. To resume the original diagonal run, you also need its SQLite checkpoints. They are not in the repository but in the separate `Gaussian-Prime-Run.zip` archive. Extract it in your home directory, next to the clone. The examples below assume the clone and any saved run are in your home directory.

## Build and test

```sh
cd ~
sudo apt update
sudo apt install git build-essential pkg-config libgmp-dev libsqlite3-dev pari-gp python3 cargo rustc
git clone https://github.com/garyrob/gaussian-prime-search.git
cd ~/gaussian-prime-search
rustc --version
cargo build --release --locked
cargo test --release --locked
./target/release/gauss-hunt self-check
python3 tests/check_small_box.py
python3 proof/verify_proof.py proof/examples/16658629816256936467.json
python3 proof/verify_proof.py proof/examples/5746961384300723.json
python3 proof/verify_proof.py proof/examples/73117879710342023.json
```

If you extracted `Gaussian-Prime-Run.zip`, also check the proof of its largest component:

```sh
python3 ../Gaussian-Prime-Run/verify_proof.py ../Gaussian-Prime-Run/largest-component-proof.json
```

Debian 13 lists Rust 1.85.1 and PARI/GP 2.17.2. Machines with an older compiler can install the current stable Rust toolchain through rustup. The first build needs internet access to fetch the crates named in Cargo.lock. The search itself runs locally. The benchmark in [METHOD.md](METHOD.md) used Apple Silicon. The commands above provide a build check, three known search witnesses and an independent small-box comparison on the Linux CPU. [Debian Rust package](https://packages.debian.org/trixie/rustc) · [Debian PARI package](https://packages.debian.org/trixie/pari-gp) · [Official Rust installer](https://rust-lang.org/tools/install/)

## Measure sustained performance

To see the available hardware:

```sh
lscpu
lscpu -p=SOCKET,CORE | sed '/^#/d' | sort -u | wc -l
```

The second command counts distinct physical cores. On a nominal 12-core system, test 6, 8 and 12 worker threads. Each trial below gets a separate database and an equal ten-minute budget. Compare **placements per second** by dividing the placements on the last line by elapsed seconds. Compare the runs at the same target, wheel and sieve settings. Record the data from the actual box before converting a week of runtime into a trial count.

```sh
cd ~/gaussian-prime-search
mkdir -p ~/gauss-bench
for t in 6 8 12; do
  ./target/release/gauss-hunt search --mode general --target 26 --wheel 61 --sieve 20000 \
    --block-size 32768 --threads "$t" --seconds 600 --db "$HOME/gauss-bench/bench-$t.sqlite"
done
```

If the box settles at 100 million selected placements per second, a week provides about 60.5 trillion placements. At 300 million per second, it provides about 181 trillion. These examples convert throughput into work. They make no distributional assumption about the number of discoveries.

## Search for an exact size of 23

The diagonal driver below pursues even sizes. For 23, use a real-axis run. The axially symmetric search combines one real prime with conjugate pairs. A 23-site portion can therefore depend on just 12 distinct prime values. Exact verification follows all four checker moves in the full plane, so it also counts primes outside the search template.

On a machine available for a week, this command gives the compact axial search seven days. Adjust `--threads` to the count that works well on the Linux box.

```sh
cd ~/gaussian-prime-search
mkdir -p ~/gauss-odd
./target/release/gauss-hunt search --mode axis --target 23 --threads 8 --hours 168 \
  --wheel 53 --sieve 5003 --block-size 32768 --db "$HOME/gauss-odd/axis23.sqlite"
./target/release/gauss-hunt results --db "$HOME/gauss-odd/axis23.sqlite" --size 23
```

The search saves complete components of size 23 or larger. `results --size 23` displays those with exactly 23 members. To see everything found, omit the size filter. Restart the same search command to continue its checkpoint. The weekly runtime is a budget, and success in that period is uncertain.

| Mode | Search family |
|---|---|
| `axis`, `axis-mirror` | A compact 25-site template and its reverse orientation, with three ways to make a connected 23-site seed. |
| `axis-wide`, `axis-wide-mirror` | A 29-site template and its reverse orientation. A shared 19-site core extends to 23 in four ways. |

To start an independent search, substitute one of the other modes and a different database filename. A target of 23 triggers a full-component check when the selected template contains a connected seed of at least 21 sites. The saved size always comes from the complete component. The wheel favors selected congruence classes, so these searches sample several promising families of placements. The rectangular `box` command covers every shape meeting the specified box.

A small first run exercises the same real-axis mode:

```sh
./target/release/gauss-hunt search --mode axis --target 3 --threads 1 --wheel 5 --sieve 97 \
  --block-size 16 --blocks 1 --db "$HOME/gauss-odd/small.sqlite"
./target/release/gauss-hunt results --db "$HOME/gauss-odd/small.sqlite" --size 3
./target/release/gauss-hunt verify 83 0
```

The triple through 19 has seven exterior neighbors. The component through 83 has five primes and eleven exterior neighbors. Exact checks at `383 0` and `1523 0` give sizes seven and nine.

## Search for 25 or more

The 27-prime component came from the wider real-axis template. This command gives that search seven days. A new database starts at the first block, so the search meets the known 27-prime component early, in block 4,004,340, and then carries on past it.

```sh
cd ~/gaussian-prime-search
mkdir -p ~/gauss-odd
./target/release/gauss-hunt search --mode axis-wide --target 25 --threads 8 --hours 168 \
  --wheel 73 --sieve 5003 --block-size 32768 --db "$HOME/gauss-odd/axis-wide-25.sqlite"
./target/release/gauss-hunt results --db "$HOME/gauss-odd/axis-wide-25.sqlite"
```

## Resume and graduate automatically

The graduated driver tests progressively higher thresholds. When it sees the checkpoint for an already-successful stage, it verifies that result and advances. At an incomplete stage it resumes the first unfinished block. It independently checks new sizes, writes its best result into `best.json`, and switches to the next even target after a success. Exact odd sizes also have a separate axis search. Use the same database on one machine at a time.

```sh
cd ~/gaussian-prime-search
python3 examples/graduated_search.py --minutes 10080 --threads 12 --dir ~/Gaussian-Prime-Run
```

This requests one week. Set the thread count to the value that performed best on the box. Each restart with the same directory adds the newly requested time budget. For an individual threshold, use the exact resume command at the end of the computation report. The wheel, sieve bound and block size identify which coordinates are being searched and must match the checkpoint.

Different machines can search separate templates or continue disjoint work in the same family using distinct checkpoints. Each database records its mode and search settings.

## Optional automatic restart after reboot

For a continuously available machine, create `~/.config/systemd/user/gauss-search.service` with the following contents. Adjust the thread count after benchmarking.

```ini
[Unit]
Description=Gaussian prime cluster search

[Service]
Type=simple
WorkingDirectory=%h/gaussian-prime-search
ExecStart=/usr/bin/python3 %h/gaussian-prime-search/examples/graduated_search.py --minutes 525600 --threads 12 --dir %h/Gaussian-Prime-Run
Restart=on-failure
RestartSec=30

[Install]
WantedBy=default.target
```

The service above runs the even-size ladder. To have this service pursue 23 instead, replace its `ExecStart` line with the following line, after creating `~/gauss-odd`:

```ini
ExecStart=%h/gaussian-prime-search/target/release/gauss-hunt search --mode axis --target 23 --wheel 53 --sieve 5003 --block-size 32768 --threads 8 --hours 8760 --db %h/gauss-odd/axis23.sqlite
```

To start the selected search now and at future boots:

```sh
systemctl --user daemon-reload
systemctl --user enable --now gauss-search.service
sudo loginctl enable-linger "$USER"
journalctl --user -u gauss-search.service -f
```

The service uses the existing checkpoint. A successful one-year run or completion of the implemented search ladder ends the service normally. To pause the work and later resume it, use `systemctl --user stop gauss-search` and `systemctl --user start gauss-search`. Stop any manually started driver before starting the service. [systemd service documentation](https://www.freedesktop.org/software/systemd/man/latest/systemd.service.html) · [User lingering](https://www.freedesktop.org/software/systemd/man/latest/loginctl.html)
