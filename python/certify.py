"""GMP primality screening and exact Gaussian component verification using PARI/GP."""
from __future__ import annotations

import ctypes
import ctypes.util
import os
import operator
import platform
import subprocess
import sys
import weakref
from typing import Iterable

Point = tuple[int, int]


class _MPZ(ctypes.Structure):
    # Public mpz_t layout from gmp.h; only GMP reads or changes the fields.
    _fields_ = [("alloc", ctypes.c_int), ("size", ctypes.c_int), ("limbs", ctypes.c_void_p)]


def _load_gmp():
    override = os.environ.get("GMP_LIB")
    if override:
        names = [override]
    else:
        names = [ctypes.util.find_library("gmp")]
        if sys.platform == "darwin":
            names += ["/opt/homebrew/opt/gmp/lib/libgmp.dylib",
                      "/usr/local/opt/gmp/lib/libgmp.dylib", "libgmp.dylib"]
        else:
            names += ["libgmp.so.10", "libgmp.so"]
    errors = []
    for name in filter(None, names):
        try:
            return ctypes.CDLL(name)
        except OSError as error:
            errors.append(str(error))
    if any("incompatible architecture" in error for error in errors):
        raise RuntimeError(
            f"This Python is {platform.machine()} and the installed GMP has a different architecture. "
            "Run the Python interpreter matching GMP or set GMP_LIB to a matching library."
        )
    raise RuntimeError("Cannot load GNU GMP. Install GMP or set GMP_LIB to its shared library path.")


def _fn(library, name, result, *arguments):
    func = getattr(library, "__gmpz_" + name)
    func.argtypes = arguments
    func.restype = result
    return func


class ProbablePrime:
    """One reusable GMP integer per worker; share an instance only within one thread."""

    def __init__(self):
        self._lib = _load_gmp()
        ptr = ctypes.POINTER(_MPZ)
        init = _fn(self._lib, "init", None, ptr)
        clear = _fn(self._lib, "clear", None, ptr)
        self._set_ui = _fn(self._lib, "set_ui", None, ptr, ctypes.c_ulong)
        self._import = _fn(self._lib, "import", None, ptr, ctypes.c_size_t,
                           ctypes.c_int, ctypes.c_size_t, ctypes.c_int,
                           ctypes.c_size_t, ctypes.c_void_p)
        self._prp = _fn(self._lib, "probab_prime_p", ctypes.c_int, ptr, ctypes.c_int)
        self._ulong_bits = 8 * ctypes.sizeof(ctypes.c_ulong)
        self._z = ctypes.pointer(_MPZ())
        init(self._z)
        weakref.finalize(self, clear, self._z)

    def test(self, n: int) -> bool:
        """A False is definitive. Use PARI isprime to certify a positive hit."""
        n = operator.index(n)
        if n < 2:
            return False
        bits = n.bit_length()
        if bits <= self._ulong_bits:
            self._set_ui(self._z, n)
        else:
            data = n.to_bytes((bits + 7) // 8, "little")
            self._import(self._z, len(data), -1, 1, 0, 0, data)
        return self._prp(self._z, 30) != 0


def _prime_argument(point: Point) -> int:
    x, y = point
    if x and y:
        return x * x + y * y
    n = abs(x or y)
    return n if n % 4 == 3 else 0


def _exact(norms: set[int], gp: str) -> dict[int, bool]:
    if not norms:
        return {}
    values = sorted(norms)
    script = "".join(f"print(isprime({n}))\n" for n in values)
    try:
        out = subprocess.run([gp, "-f", "-q"], input=script, capture_output=True,
                             text=True, check=False)
    except OSError as error:
        raise RuntimeError(f"Cannot start PARI/GP ({gp}). Install PARI/GP and check PATH.") from error
    if out.returncode or out.stderr.strip():
        raise RuntimeError(f"PARI/GP failed verification ({out.returncode}): {out.stderr.strip()}")
    flags = out.stdout.split()
    if len(flags) != len(values) or any(flag not in ("0", "1") for flag in flags):
        raise RuntimeError("PARI/GP returned an incomplete or invalid primality batch.")
    return {n: flag == "1" for n, flag in zip(values, flags)}


def _check_sites(points: Iterable[Point], cache: dict[int, bool], gp: str) -> set[Point]:
    arguments = {p: _prime_argument(p) for p in points}
    cache.update(_exact(set(arguments.values()) - cache.keys(), gp))
    return {p for p, n in arguments.items() if cache[n]}


def prime_sites(points: Iterable[Point], *, gp: str = "gp") -> set[Point]:
    """Exactly classify an arbitrary batch of lattice sites."""
    return _check_sites(points, {0: False}, gp)


def certify_component(x: int | Point, y: int | None = None, *, gp: str = "gp") -> dict | None:
    """Return a certified checker component and closed boundary, or None for a composite seed.

    Both coordinates are signed arbitrary-precision integers. Each BFS layer is sent
    to PARI in one batch. Repeated norms are proved once. JSON coordinate strings
    preserve exact values for consumers using binary64 numbers.
    """
    if y is None:
        if not isinstance(x, tuple) or len(x) != 2:
            raise TypeError("give a coordinate pair, or separate integer x and y")
        seed = x
    else:
        seed = (x, y)
    if not all(isinstance(n, int) for n in seed):
        raise TypeError("coordinates must be integers")
    cache = {0: False}
    frontier = _check_sites([seed], cache, gp)
    if not frontier:
        return None
    members = {seed}
    boundary = set()
    moves = ((-1, -1), (-1, 1), (1, -1), (1, 1))
    while frontier:
        neighbors = {(a + da, b + db) for a, b in frontier for da, db in moves}
        unchecked = neighbors - members - boundary
        frontier = _check_sites(unchecked, cache, gp)
        members.update(frontier)
        boundary.update(unchecked - frontier)

    def encode(points):
        return [[str(a), str(b)] for a, b in sorted(points)]

    return {"seed": [str(n) for n in seed], "size": len(members),
            "members": encode(members), "boundary": encode(boundary)}
