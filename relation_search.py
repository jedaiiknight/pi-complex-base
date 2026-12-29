#!/usr/bin/env python3
"""Search for relations among the logarithms behind BBP-type formulas of degree 1, in any base.

For a base b, a root degree n and an order M, put Y = b^(1/n) and L_t = log(1 - theta_t / Y) with
theta_t = exp(2 pi i t / M), t = 0 .. M - 1.  A *relation* is a set of integers e_t, k with

    sum_t e_t L_t + k * (2 pi i / G) = 0 ,        G = 2 * lcm(M, n, 4 b).

Some non-zero algebraic multiple of pi has a degree-1 formula with these building blocks exactly when a relation
with k != 0 exists (Baker's theorem); a relation with k = 0 is a formula for 0.

Method: lattice reduction (LLL, python-flint) on the real and imaginary parts to D = 9 (M + 1) digits.  Every
short vector found is tested again at twice the digits.  The Gram-Schmidt lengths of the reduced basis give a
length below which no other relation exists; that bound is computed in floating point and is not rigorous to
the last digit.  A search that finds nothing proves nothing: this is a check against a wrong theorem.

    python3 relation_search.py selftest          known relations in bases 2 and 3, none in a few other cases
    python3 relation_search.py b n M [M ...]     one base and root degree, one or more orders
    python3 relation_search.py whole-steps       a short version of the check in WHOLE_STEPS.md (a few minutes)

Needs python-flint, mpmath and numpy.  Unreviewed; see BASE10.md and WHOLE_STEPS.md.
"""
import math
import sys
import time

import mpmath as mp
import numpy as np
from flint import fmpz_mat


def relation_lattice(b, n, M, digits=None, small=10 ** 6):
    """Return (relations, G, bound): the relations found as (e, k), and the length below which no other exists."""
    D = digits or 9 * (M + 1)
    mp.mp.dps = D + 40
    Y = mp.mpf(b) ** (mp.mpf(1) / n)
    G = 2 * math.lcm(M, n, 4 * b)
    C = mp.mpf(10) ** D
    re, im = [], []
    for t in range(M):
        L = mp.log(1 - mp.expjpi(mp.mpf(2 * t) / M) / Y)
        re.append(int(mp.nint(C * L.real)))
        im.append(int(mp.nint(C * L.imag)))
    re.append(0)
    im.append(int(mp.nint(C * 2 * mp.pi / G)))
    d = M + 1
    B = fmpz_mat([[1 if j == i else 0 for j in range(d)] + [re[i], im[i]] for i in range(d)]).lll()
    R = [[int(x) for x in row] for row in B.tolist()]
    cand = [row for row in R if max(abs(x) for x in row) < small]
    mp.mp.dps = 2 * D + 60                                             # test each candidate at twice the digits
    Y2 = mp.mpf(b) ** (mp.mpf(1) / n)
    Ls = [mp.log(1 - mp.expjpi(mp.mpf(2 * t) / M) / Y2) for t in range(M)]
    rels = []
    for row in cand:
        e, k = row[:M], row[M]
        S = mp.fsum(e[t] * Ls[t] for t in range(M) if e[t]) + k * 2j * mp.pi / G
        if abs(S) < mp.mpf(10) ** (-(2 * D - 20)):
            rels.append((e, k))
    r = len(rels)
    F = np.array([[float(x) for x in row] for row in R])
    gs = np.abs(np.diag(np.linalg.qr(F.T, mode="r")))                  # lengths of the Gram-Schmidt vectors
    bound = float(gs[r:].min() / (1 + math.sqrt(d))) if r < d else float("inf")
    return rels, G, bound


def show(e, k, M, G):
    terms = [f"{'+' if c > 0 else '-'}{abs(c) if abs(c) != 1 else ''}L[{t}/{M}]" for t, c in enumerate(e) if c]
    return " ".join(terms) + (f" = {-k} * 2 pi i / {G}" if k else " = 0")


def report(b, n, M, verbose=True):
    t0 = time.time()
    rels, G, bound = relation_lattice(b, n, M)
    npi = sum(1 for e, k in rels if k)
    print(f"base {b}, root degree {n}, roots of unity of order {M}: {len(rels)} relations ({npi} with pi); "
          f"no other shorter than {bound:.1e}   [{time.time() - t0:.1f} s]", flush=True)
    if verbose and M <= 24:
        for e, k in rels:
            print("     ", show(e, k, M, G))
    return len(rels), npi, bound


def selftest():
    ok = True
    for (b, n, M), want in (((2, 1, 6), (2, 1)), ((2, 2, 8), (2, 1)), ((3, 2, 12), (3, 1)),
                            ((3, 1, 24), (0, 0)), ((10, 1, 24), (0, 0)), ((10, 2, 40), (0, 0)), ((5, 2, 20), (0, 0)),
                            ((7, 2, 28), (0, 0)), ((4, 1, 24), (0, 0))):
        got = report(b, n, M)
        ok &= got[:2] == want
    print("RESULT:", "SELF-TEST PASSED" if ok else "SELF-TEST FAILED")
    return ok


def whole_steps():
    """Root degree 1.  Theorem A of WHOLE_STEPS.md says: relations in base 2 only."""
    ok, cases = True, 0
    for b in range(2, 51):
        for M in (24, 36, 48):
            nrel, npi, bound = report(b, 1, M, verbose=False)
            cases += 1
            ok &= (nrel > 0) == (b == 2 and M % 6 == 0)
    for b in (63, 127, 255, 1000):
        for M in (24, 36, 48):
            nrel, npi, bound = report(b, 1, M, verbose=False)
            cases += 1
            ok &= nrel == 0
    print(f"RESULT: {cases} cases;", "AS THE THEOREM SAYS (relations in base 2 only, when 6 divides M)" if ok else "DISAGREES WITH THE THEOREM")
    return ok


if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    if a == ["whole-steps"]:
        sys.exit(0 if whole_steps() else 1)
    if len(a) >= 3:
        for M in map(int, a[2:]):
            report(int(a[0]), int(a[1]), M)
    else:
        print(__doc__)
