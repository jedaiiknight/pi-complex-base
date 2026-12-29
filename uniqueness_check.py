#!/usr/bin/env python3
"""Computer checks for the uniqueness theorem (UNIQUENESS.md).

beta = -2 + i.  For a root of unity z put alpha_z = 1 - z/beta = (beta - z)/beta.
Claim: the only multiplicative relation among the alpha_z (z over ALL roots of unity),
up to roots of unity, is  alpha_{-1} * alpha_{-i} = -i * alpha_i^2,  the one behind the
formula for pi.

The proof needs, for every "level" except three, a Gaussian prime that divides the level's
value and whose residue characteristic does not divide the level's order d ("primitive prime").
Levels: the irreducible factors over Q(i) of the cyclotomic polynomials.  For d = 2^e * m, m odd:
    e = 0:  Phi_m(beta)            e = 1:  Phi_m(-beta)
    e = 2:  Phi_m(i beta), Phi_m(-i beta)           (two levels)
    e >= 3: Phi_m(i B), Phi_m(-i B),  B = beta^(2^(e-2))   (two levels)
This script
  1. checks that mapping against Phi_d(beta) itself for d <= 120;
  2. prints the 20 values the proof needs by hand (m = 3, 5, 7, 11, 13; four units);
  3. confirms by brute force that every level with d <= DMAX has a primitive prime, except 2, 4, 4';
  4. solves for the relations among the three exceptional levels;
  5. looks for further relations numerically with PSLQ (a sanity check, not part of the proof).
Only the standard library is needed (step 5 needs mpmath and is skipped without it).

    python3 uniqueness_check.py [DMAX] [--no-search]        DMAX: largest order in step 3 (default 600)
"""
import sys
from math import gcd

BETA = (-2, 1)
UNITS = {"1": (1, 0), "-1": (-1, 0), "i": (0, 1), "-i": (0, -1)}


def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gpow(a, e):
    r = (1, 0)
    while e:
        if e & 1:
            r = gmul(r, a)
        a = gmul(a, a)
        e >>= 1
    return r


def norm(a):
    return a[0] * a[0] + a[1] * a[1]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def pdiv(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        q[i] = a[i + len(b) - 1] // b[-1]
        for j, y in enumerate(b):
            a[i + j] -= q[i] * y
    assert not any(a), "inexact polynomial division"
    return q


_PHI = {}


def cyclotomic(n):
    """Coefficients of Phi_n, lowest degree first."""
    if n not in _PHI:
        p = [-1] + [0] * (n - 1) + [1]            # x^n - 1
        for d in range(1, n):
            if n % d == 0:
                p = pdiv(p, cyclotomic(d))
        _PHI[n] = p
    return _PHI[n]


def peval(coeffs, a):
    r = (0, 0)
    for c in reversed(coeffs):
        r = gmul(r, a)
        r = (r[0] + c, r[1])
    return r


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def factor(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def levels(d):
    """[(name, value)] for the one or two levels of order d."""
    e, m = 0, d
    while m % 2 == 0:
        m //= 2
        e += 1
    phi = cyclotomic(m)
    if e == 0:
        return [(str(d), peval(phi, BETA))]
    if e == 1:
        return [(str(d), peval(phi, gmul((-1, 0), BETA)))]
    b = gpow(BETA, 2 ** (e - 2))
    return [(str(d), peval(phi, gmul((0, 1), b))), (str(d) + "'", peval(phi, gmul((0, -1), b)))]


def stripped_norm(value, d):
    """Norm of the value with every prime factor of d removed."""
    n = norm(value)
    for p in prime_factors(d):
        while n % p == 0:
            n //= p
    return n


def main():
    nums = [a for a in sys.argv[1:] if a.isdigit()]
    dmax = int(nums[0]) if nums else 600
    search = "--no-search" not in sys.argv          # step 5 takes about five minutes
    ok = True

    # 1. the mapping of levels
    bad = 0
    for d in range(1, 121):
        direct = norm(peval(cyclotomic(d), BETA))
        prod = 1
        for _, v in levels(d):
            prod *= norm(v)
        if direct != prod:
            bad += 1
    print("1. level values multiply to Phi_d(beta) for d = 1..120:", "yes" if bad == 0 else "NO (%d fail)" % bad)
    ok &= bad == 0

    # 2. the finite list in the proof
    print("2. the cases the size argument leaves open: N(Phi_m(u*beta)) must exceed m^2")
    for m in (3, 5, 7, 11, 13):
        for name, u in UNITS.items():
            v = peval(cyclotomic(m), gmul(u, BETA))
            n = norm(v)
            f = factor(n)
            good = n > m * m
            ok &= good
            print("   m = %2d  u = %2s  value = %s  norm = %d = %s  %s"
                  % (m, name, "%d%+di" % v, n, " * ".join(map(str, f)), "> m^2" if good else "NOT > m^2"))
    # the general bound, for the record: which odd m does (sqrt5 - 1)^phi(m) > P(m) leave open?
    left = []
    for m in range(3, 2001, 2):
        ph = sum(1 for t in range(1, m) if gcd(t, m) == 1)
        if (5 ** 0.5 - 1) ** ph <= max(prime_factors(m)):
            left.append(m)
    print("   odd m <= 2000 where (sqrt(5)-1)^phi(m) <= largest prime factor of m:", left)
    ok &= left == [3, 5, 7, 11, 13]

    # 3. brute force over all levels up to dmax
    without = []
    count = 0
    for d in range(1, dmax + 1):
        for name, v in levels(d):
            count += 1
            if stripped_norm(v, d) == 1:
                without.append((name, "%d%+di" % v))
    print("3. levels of order <= %d checked: %d; without a primitive prime: %s" % (dmax, count, without))
    ok &= [w[0] for w in without] == ["2", "4", "4'"]
    v1 = peval(cyclotomic(1), BETA)
    print("   level 1: beta - 1 = %d%+di, norm %d (primes above 2 and 5; the one above 5 is used)" % (v1 + (norm(v1),)))

    # 4. relations among the exceptional levels
    #    beta+1 = i(1+i), beta-i = i(1+i)^2, beta+i = (1+i)^3, and beta is prime to 1+i
    one_i = (1, 1)
    facts = {"-1": ((BETA[0] + 1, BETA[1]), 1), "i": ((BETA[0], BETA[1] - 1), 2), "-i": ((BETA[0], BETA[1] + 1), 3)}
    for z, (val, k) in facts.items():
        p = gpow(one_i, k)
        q = None
        for u in UNITS.values():
            if gmul(u, p) == val:
                q = u
        ok &= q is not None
        print("4. beta - (%s) = %d%+di = unit * (1+i)^%d: %s" % (z, val[0], val[1], k, "yes" if q else "NO"))
    # exponents (a, b, c) on alpha_{-1}, alpha_i, alpha_{-i}:  a + 2b + 3c = 0 (power of 1+i), a + b + c = 0 (power of beta)
    sols = [(a, b, c) for a in range(-3, 4) for b in range(-3, 4) for c in range(-3, 4)
            if a + 2 * b + 3 * c == 0 and a + b + c == 0 and (a, b, c) != (0, 0, 0)]
    print("   integer solutions of a+2b+3c = 0, a+b+c = 0 with entries in -3..3:", sols)
    ok &= all(s[0] * (-2) == s[1] and s[0] == s[2] for s in sols)
    lhs = gmul((BETA[0] + 1, BETA[1]), (BETA[0], BETA[1] + 1))          # (beta+1)(beta+i)
    rhs = gmul((0, -1), gmul((BETA[0], BETA[1] - 1), (BETA[0], BETA[1] - 1)))   # -i (beta-i)^2
    print("   (beta+1)(beta+i) = %d%+di,  -i(beta-i)^2 = %d%+di" % (lhs + rhs))
    ok &= lhs == rhs

    # 4b. the four formulas of period 4 (pi, log 2, log 5, 2 arctan(1/2)) are independent:
    #     determinant of their numerators c_k, k = 0, 1, 2, 3 mod 4
    rows = [[(0, 0), (-6, 2), (0, -4), (6, 2)], [(0, 0), (-1, 1), (2, 0), (-1, -1)],
            [(1, 0), (-3, 2), (1, 0), (-3, -2)], [(0, 1), (-2, 1), (0, 1), (2, 1)]]

    def gdet(mat):
        if len(mat) == 1:
            return mat[0][0]
        tot = (0, 0)
        for j, x in enumerate(mat[0]):
            sub = gdet([r[:j] + r[j + 1:] for r in mat[1:]])
            term = gmul(x, sub)
            tot = (tot[0] + term[0], tot[1] + term[1]) if j % 2 == 0 else (tot[0] - term[0], tot[1] - term[1])
        return tot

    det = gdet(rows)
    print("   determinant of the numerators of the formulas for pi, log 2, log 5, 2 arctan(1/2): %d%+di" % det)
    ok &= det != (0, 0)

    # 5. numerical search for other relations (sanity check)
    mp = None
    if not search:
        print("5. numerical search skipped (--no-search)")
    else:
        try:
            import mpmath as mp
        except ImportError:
            print("5. mpmath not installed: numerical search skipped")
    if mp is not None:
        # A product of the alpha_z is a root of unity exactly when the sum of log|alpha| is 0 AND the sum
        # of the arguments is a multiple of 2 pi / w (w = number of roots of unity in the field).  Both at
        # once: one PSLQ on  log|alpha_z| + t * arg(alpha_z)  with the extra entry  t * 2 pi / w,  t = sqrt(2).
        # (|alpha| alone is not enough: alpha_1 alpha_i / alpha_{-i} = conj(beta)/beta has absolute value 1
        # and is not a root of unity.)
        mp.mp.dps = 400
        beta = mp.mpc(-2, 1)
        t = mp.sqrt(2)
        for n in (8, 12, 16, 20, 24, 28, 32):
            w = 2 * n if n % 4 == 0 else 4 * n
            vals, names = [], []
            for k in range(n):
                a = 1 - mp.expjpi(mp.mpf(2 * k) / n) / beta
                vals.append(mp.log(abs(a)) + t * mp.arg(a))
                names.append(k)
            vals.append(t * 2 * mp.pi / w)
            names.append("pi")
            rel = mp.pslq(vals, maxcoeff=10 ** 6, maxsteps=10 ** 6)
            got = None if rel is None else {names[j]: c for j, c in enumerate(rel) if c}
            alpha_part = None if got is None else {k: c for k, c in got.items() if k != "pi"}
            expect = {n // 2: 1, n // 4: -2, 3 * n // 4: 1}
            same = alpha_part in (expect, {k: -c for k, c in expect.items()})
            # drop z = i and look again: anything found now would be a second relation
            keep = [j for j, k in enumerate(names) if k != n // 4]
            rel2 = mp.pslq([vals[j] for j in keep], maxcoeff=10 ** 6, maxsteps=10 ** 6)
            print("5. roots of unity of order dividing %2d: relation found: %s (%s); "
                  "a second one with coefficients up to 10^6: %s"
                  % (n, got, "the known one" if same else "NOT the known one", "none" if rel2 is None else rel2))
            ok &= same and rel2 is None
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
