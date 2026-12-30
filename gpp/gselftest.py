#!/usr/bin/env python3
"""Quick test of gpp2 as built on this machine.

    python3 gselftest.py [--threads T] [--exact] [--show]

Runs six short ranges of primes for position 10^13 (small primes; long cofactor sums in the exact and in the
fast routines; mid-size primes; the top of the range) and compares each result with a fingerprint of what
the exact-arithmetic build gives: the SHA-256 of the leading 80 bits of the eight sums. The fast build
differs from the exact one only far below those bits, so both must give the same fingerprints.
Takes well under a minute. --show prints the fingerprints instead of comparing them.
"""
import argparse
import hashlib
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))    # gfar.py lies beside this file
import gfar

N = 10 ** 13 - 1
TESTS = [
    (2, 60, "89e419bfa61c"),
    (3000000, 3002000, "504c491ab4c2"),
    (3200000, 3202000, "fa7c7ac2f3f7"),
    (100000000, 100100000, "f47c614f8a64"),
    (5000000000000, 5000001000000, "9a7d80392c1e"),
    (9999990000000, 10000000000000, "9bf690f7cb50"),
]


def fingerprint(fields):
    return hashlib.sha256(" ".join(v[:20] for v in fields[3:11]).encode()).hexdigest()[:12]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--exact", action="store_true")
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args()
    exe = gfar.build(os.path.dirname(os.path.abspath(__file__)), a.exact)
    ok = True
    for lo, hi, ref in TESTS:
        t0 = time.time()
        f = subprocess.run([exe, str(N), str(a.threads), str(lo), str(hi)], capture_output=True, text=True, check=True).stdout.split()
        fp = fingerprint(f)
        good = fp == ref
        ok &= good
        print("primes %14d .. %14d: %9s prime powers, %5.1f s, %s  %s  [%s]"
              % (lo, hi, format(int(f[11]), ","), time.time() - t0, fp,
                 "" if a.show else ("ok" if good else "DIFFERS from " + ref), f[14]), flush=True)
    if not a.show:
        print("SELF-TEST PASSED" if ok else "SELF-TEST FAILED")
        sys.exit(0 if ok else 1)
