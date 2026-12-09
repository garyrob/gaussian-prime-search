#!/usr/bin/env python3
"""Convert one search-result JSON object into a portable exact component proof. Requires PARI/GP."""
import argparse
import json
import math
import subprocess
from pathlib import Path
from verify_proof import (FORMAT, geometry, read_json, required_prime,
                          strong_compositeness_witness, verify)


def gp_value(expr):
    result = subprocess.run(["gp", "-f", "-q"], input=expr + "\n", text=True, capture_output=True)
    if result.returncode or result.stderr.strip():
        raise ValueError(f"PARI/GP failed: {result.stderr.strip()}")
    return json.loads(result.stdout)


def prove_primes(targets):
    proofs = {}

    def prove(n):
        if n == 2 or str(n) in proofs:
            return
        if n < 2:
            raise ValueError(f"invalid prime value {n}")
        # GP works on integers interpolated from arithmetic, never unparsed input.
        factors = gp_value(f"n={n}; if(!isprime(n), print(0), my(f=factor(n-1)); "
                           "print(vector(matsize(f)[1], i, [f[i,1],f[i,2]])))")
        if not factors:
            raise ValueError(f"member argument {n} is composite")
        for q, e in factors:
            prove(q)
        for a in range(2, n):
            if pow(a, n-1, n) == 1 and all(math.gcd(pow(a, (n-1)//q, n)-1, n) == 1
                                            for q, _ in factors):
                proofs[str(n)] = {"a": str(a), "factors": [[str(q), e] for q, e in factors]}
                return
        raise ValueError(f"no Lucas witness for claimed prime {n}")

    for n in sorted(targets):
        prove(n)
    return proofs


def compositeness(n):
    if n > 2 and n % 2 == 0:
        return {"factor": "2"}
    for a in range(2, min(n-1, 128)):
        if strong_compositeness_witness(n, a):
            return {"mr_base": str(a)}
    f = gp_value(f"n={n}; if(isprime(n), print(0), print(factor(n)[1,1]))")
    if not 1 < f < n:
        raise ValueError(f"boundary value {n} is prime")
    return {"factor": str(f)}


def make(data):
    members, outside = geometry(data)
    proof = {k: data[k] for k in ("seed", "size", "members", "boundary")}
    proof["format"] = FORMAT
    proof["prime_proofs"] = prove_primes({required_prime(p) for p in members})
    targets = {required_prime(p) for p in outside} - {0}
    proof["composite_proofs"] = {str(n): compositeness(n) for n in sorted(targets)}
    verify(proof)
    return proof


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path, help="one JSON component from the verifier or search")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        proof = make(read_json(args.result))
        # Never overwrite an existing certificate, including the input file.
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(proof, stream, separators=(",", ":"))
            stream.write("\n")
    except (KeyError, OSError, TypeError, ValueError, RecursionError) as err:
        parser.exit(1, f"Could not create proof: {err}\n")
    print(f"Wrote a verified {proof['size']}-prime proof to {args.output}")


if __name__ == "__main__":
    main()
