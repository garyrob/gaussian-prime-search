# Original discovery program

> **AI-written.** The human-written project description is at <https://garyrobinson.net/2026/12/09/my-trivial-but-fun-new-finding-in-number-theory/>.

The short C++17 program in this directory is the version used in the December 2026 Mac search. Mode 0 found the component centered at 5,746,961,384,300,723 on the real axis. Mode 1 found the component centered at 73,117,879,710,342,023. The search used GMP for probable-prime filtering. The standalone certificates in [proof/examples](../proof/examples/) prove both results and their complete exterior boundaries.

For ongoing searches use the Rust program described in the [main guide](../README.md). The original program is included here to document the computation. It targets 64-bit macOS or Linux and expects five positional arguments. In order, they are a stopping time in Unix seconds, wheel cutoff, sieve cutoff, block size and mode. The configuration for both discoveries used cutoffs 61 and 4999 and a block size of 8192.

To build and try the original compact axial search for one minute, run these commands from the top-level source directory. Time includes sieve initialization. A complete rerun up to a discovery can take much longer.

```sh
c++ -O3 -std=c++17 historical/odd-fast.cpp $(pkg-config --cflags --libs gmp) -o odd-fast
./odd-fast "$(($(date +%s) + 60))" 61 4999 8192 1
```

[FAST-AXIS.md](../FAST-AXIS.md) includes a one-block replay of the mode 0 discovery. To independently reconstruct the mode 1 component, run `python3 python/gauss_hunt.py verify 73117879710342023 0` from the top-level directory with GMP and PARI/GP installed.
