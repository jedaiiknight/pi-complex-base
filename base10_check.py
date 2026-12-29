#!/usr/bin/env python3
"""Computer checks for BASE10.md (formulas of BBP type for pi in base 10).

  python3 base10_check.py [a] [b] [c] [d] [e]      (no argument: all five parts)

a  primitive prime divisors of 10^d - 1, the primes that are "bad" for a root degree n, blocked orders, n <= 100
b  the valuation lemma, tested through units: is (Y - z1)/(Y - z2) a unit of Q(zeta_N, 10^(1/n))?
c  integer-relation searches (PSLQ) with two positive controls (bases 2 and sqrt 2) and base-10 cases
d  the finite checks for n = 37, 74, 91, 99 and the positivity used for "pure" base 10
e  the dominance criterion of section 8 for every n up to 10^6, and a numerical cross-check for n <= 400
Needs sympy and mpmath.  Everything printed is computed here.
"""
import sys
from math import gcd
from sympy import factorint, cyclotomic_poly, n_order, primerange, divisors
import mpmath as mp


# ---------------------------------------------------------------- part a
def kappa(p):                      # v_p(10^(p-1) - 1)
    k, x = 0, pow(10, p - 1, p ** 6) - 1
    while x % p == 0:
        x //= p
        k += 1
    return k


def primitive_primes(d):           # primes p with ord_p(10) = d  (all prime factors of Phi_d(10) not dividing d)
    f = factorint(int(cyclotomic_poly(d, 10)))
    return sorted(p for p in f if n_order(10, p) == d)


def part_a():
    print("== a. primitive prime divisors of 10^d - 1 ==")
    for d in range(1, 25):
        print(f"  d = {d:2d}: Phi_d(10) = {int(cyclotomic_poly(d, 10))}: primitive primes {primitive_primes(d)}")
    print("  kappa_p = v_p(10^(p-1) - 1) for p < 1000 with kappa > 1:",
          [(p, kappa(p)) for p in primerange(3, 1000) if p != 5 and kappa(p) > 1])
    print("  root degrees n <= 100 with a blocked order (every primitive prime p of 10^d - 1 has v_p(n) >= kappa_p):")
    out = {}
    for n in range(1, 101):
        f = factorint(n)
        bad = [p for p in f if p not in (2, 5) and f[p] >= kappa(p)]
        blocked = sorted({n_order(10, p) for p in bad
                          if all(q in bad for q in primitive_primes(n_order(10, p)))})
        if blocked:
            out[n] = blocked
    for n, b in out.items():
        print(f"    n = {n:3d}: blocked orders {b}")
    print(f"  {100 - len(out)} of the 100 root degrees have none")
    print("  primes below 100 whose order is 20 mod 40:", [p for p in primerange(3, 100) if p != 5 and n_order(10, p) % 40 == 20])
    return out


# ---------------------------------------------------------------- part b
def charpoly_integrality(n, N, t1, t2, dps=120):
    """u = (Y - z^t1)/(Y - z^t2), z = exp(2 pi i/N), Y = 10^(1/n).  Returns the largest distance from an integer
    among the coefficients of prod (X - s(u)) over all embeddings s, for u and for 1/u."""
    mp.mp.dps = dps
    Y = mp.mpf(10) ** (mp.mpf(1) / n)
    z = lambda t: mp.expjpi(mp.mpf(2 * t) / N)
    res = []
    for num, den in ((t1, t2), (t2, t1)):
        roots = [(Y * z(c * (N // n)) - z(a * num)) / (Y * z(c * (N // n)) - z(a * den))
                 for a in range(1, N) if gcd(a, N) == 1 for c in range(n)]
        poly = [mp.mpc(1)]
        for r in roots:
            poly = [(poly[i] if i < len(poly) else 0) - r * (poly[i - 1] if i else 0) for i in range(len(poly) + 1)]
        res.append(max(max(abs(c.real - mp.nint(c.real)), abs(c.imag)) for c in poly))
    return res


def part_b():
    print("== b. units (tests the valuation lemma of section 3) ==")
    cases = [(3, 3, 0, 1, "not a unit (3 divides n once: valuations differ)"),
             (9, 9, 0, 3, "a unit (9 | n: same coset of mu_3)"),
             (9, 9, 0, 1, "not a unit (different cosets of mu_3)"),
             (11, 22, 11, 13, "a unit (11 | n: Y + 1 over Y + xi)"),
             (7, 7, 0, 1, "not a unit (7 alone is harmless: the prime 3 separates)")]
    ok = True
    for n, N, t1, t2, expect in cases:
        d1, d2 = charpoly_integrality(n, N, t1, t2)
        unit = d1 < mp.mpf(10) ** -40 and d2 < mp.mpf(10) ** -40
        good = unit == expect.startswith("a unit")
        ok &= good
        print(f"  n = {n:2d}, N = {N:2d}, (Y - z^{t1})/(Y - z^{t2}): u integral to {mp.nstr(d1, 3)}, 1/u to {mp.nstr(d2, 3)}"
              f" -> {'unit' if unit else 'not a unit'}; predicted {expect}  {'ok' if good else 'MISMATCH'}")
    return ok


# ---------------------------------------------------------------- part c
def pslq_args(Y, N, maxcoeff):       # pi and arg(1 - z/Y), z = exp(2 pi i t/N) in the upper half plane
    v = [mp.pi] + [mp.arg(1 - mp.expjpi(mp.mpf(2 * t) / N) / Y) for t in range(1, (N + 1) // 2)]
    return mp.pslq(v, maxcoeff=maxcoeff, maxsteps=200000)


def pslq_logs(Y, N, maxcoeff):       # log|1 - z/Y|, t = 0 .. N/2
    v = [mp.log(abs(1 - mp.expjpi(mp.mpf(2 * t) / N) / Y)) for t in range(0, N // 2 + 1)]
    return mp.pslq(v, maxcoeff=maxcoeff, maxsteps=200000)


def part_c():
    print("== c. integer-relation searches ==")
    mp.mp.dps = 250
    ok = True
    for name, Y, N in (("2", mp.mpf(2), 6), ("sqrt 2", mp.sqrt(2), 8)):
        r, s = pslq_args(Y, N, 1000), pslq_logs(Y, N, 1000)
        ok &= r is not None
        print(f"  control, base {name}, roots of unity of order {N}: angles {r}, sizes {s}")
    print("  base 10^(1/n) with roots of unity of order N (coefficients up to 10^4):")
    for n, N in ((1, 4), (1, 8), (1, 12), (1, 20), (1, 24), (2, 8), (2, 24), (2, 40), (3, 12), (3, 18), (4, 16),
                 (5, 20), (6, 24), (9, 18), (11, 22)):
        Y = mp.mpf(10) ** (mp.mpf(1) / n)
        r, s = pslq_args(Y, N, 10 ** 4), pslq_logs(Y, N, 10 ** 4)
        ok &= r is None and s is None
        print(f"    n = {n:2d}, N = {N:2d}: relation among pi and the angles: {r}; among the sizes: {s}")
    return ok


# ---------------------------------------------------------------- part d
def gam(n, j, w, K=70):              # sum over k = j mod n, k != 0, |k| <= K n, of w(k)/(|k| Y^|k|); tail < 10^-K
    s = mp.mpc(0)
    for q in range(-K, K + 1):
        k = j % n + q * n
        if k:
            s += w(k) / (abs(k) * mp.mpf(10) ** (mp.mpf(abs(k)) / n))
    return s


def part_d():
    print("== d. finite checks (truncation error below 1e-69 in every sum) ==")
    mp.mp.dps = 90
    ok = True
    leg = lambda k: (0, 1, -1)[k % 3]
    s3 = lambda k: 1 if k % 3 == 0 else -1
    for n in (37, 74):
        A = [(abs(gam(n, j, leg).real), j) for j in range(n) if j % 37]
        B = [(abs(gam(n, j, s3).real), j) for j in range(n) if j % 37]
        ok &= min(A)[0] > 1e-30 and min(B)[0] > 1e-30
        print(f"  n = {n}: smallest |A_j| = {mp.nstr(min(A)[0], 6)} (j = {min(A)[1]}), smallest |B_j| = "
              f"{mp.nstr(min(B)[0], 6)} (j = {min(B)[1]}), over {len(A)} classes j")
    rho = lambda k: mp.expjpi(mp.mpf(k) / 3)
    G = [(gam(91, j, rho), j) for j in range(91) if gcd(j, 91) == 1]
    re, im = min((abs(g.real), j) for g, j in G), min((abs(g.imag), j) for g, j in G)
    ok &= re[0] > 1e-30 and im[0] > 1e-30
    print(f"  n = 91: smallest |Re| = {mp.nstr(re[0], 6)} (j = {re[1]}), smallest |Im| = {mp.nstr(im[0], 6)} (j = {im[1]}),"
          f" over {len(G)} classes j")
    one, alt = (lambda k: 1), (lambda k: -1 if k % 2 else 1)
    det = (gam(99, 1, one) * gam(99, 2, alt) - gam(99, 2, one) * gam(99, 1, alt)).real
    ok &= abs(det) > 1e-30
    print(f"  n = 99: determinant = {mp.nstr(det, 8)}")
    for n in (11, 22, 33):               # the coset z^n = -1: c_t proportional to sum (-1)^m-type series
        zeta = lambda k, n=n: mp.expjpi(mp.mpf(k) / n)
        c = [(abs(gam(n, t, zeta)), t) for t in range(n)]
        zero = [t for v, t in c if v < 1e-60]
        ok &= zero == ([n // 2] if n % 2 == 0 else [])
        print(f"  n = {n}: Fourier coefficients of the coset z^n = -1: smallest nonzero "
              f"{mp.nstr(min(v for v, t in c if v > 1e-60), 6)}; zero at t = {zero}")
    return ok


# ---------------------------------------------------------------- part e
def phistar(d):                      # product of p^v over the primes p with ord_p(10) = d
    P = int(cyclotomic_poly(d, 10))
    for r in factorint(d):
        while P % r == 0:
            P //= r
    return P


def aurifeuille(d):                  # the two factors of Phi_d(10) for d = 20 mod 40 (norms of sqrt(10) -+ w)
    mp.mp.dps = max(60, 2 * len(str(int(cyclotomic_poly(d, 10)))) + 30)
    chi = lambda a: {1: 1, 3: 1, 9: 1, 13: 1, 27: 1, 31: 1, 37: 1, 39: 1}.get(a % 40, -1)   # Kronecker symbol (40/a)
    out = []
    for sign in (1, -1):
        v = mp.mpc(1)
        for a in range(1, 2 * d):
            if gcd(a, 2 * d) == 1 and chi(a) == sign:
                v *= mp.sqrt(10) - mp.expjpi(mp.mpf(a) / d)
        out.append(int(mp.nint(v.real)))
    assert out[0] * out[1] == int(cyclotomic_poly(d, 10)), d
    return out


def entangled(n, table, halves):     # the set D(n) of section 8: blocked orders and the orders linked to them
    f = factorint(n)
    good = lambda p: not (p in f and f[p] >= kappa(p))
    D = {d for d, ps in table if n % ps == 0}
    if n % 2 == 0:
        D |= {d for d, hs in halves.items() if any(n % x == 0 for x in hs)}
    grew = True
    while grew:
        grew = False
        for big in list(D):
            for p, v in factorint(big).items():
                if p in (2, 5):
                    continue
                for t in range(1, v + 1):
                    d = big // p ** t
                    if d not in D and n_order(10, p) == d and good(p):
                        D.add(d); grew = True
    return D


def criterion(n, D):                 # left side of (C) or (C') divided by its bound: below 1 means the dominance argument applies
    from math import lcm, sqrt
    from sympy import totient
    L, om = lcm(*D), sum(int(totient(d)) for d in D)
    Y = 10.0 ** (1.0 / n)
    if n % 2 == 0 and (n * L) % 40 == 0:
        h = max(x for x in divisors(2 * L) if gcd(x, n // 2) == 1)
        if 2 * h >= n:
            return float("inf"), "A"
        return sqrt(2 * om) * h * Y ** h * 0.46248 * (Y ** h / (n / 2 - h) + Y ** -h / (n / 2 + h)), "A"
    h = max(x for x in divisors(L) if gcd(x, n) == 1)
    if h >= n:
        return float("inf"), "F"
    return sqrt(om) * h * (Y ** (2 * h) / (n - h) + 1.0 / (n + h)) / 9.0, "F"


def rank_check(n, D, js, rng):       # numerical cross-check: the equations of Lemma A leave no solution for faithful j
    import numpy as np
    from math import lcm
    L = lcm(*D)
    W = sorted({(u * (L // d)) % L for d in D for u in range(d) if gcd(u, d) == 1})      # omega = exp(2 pi i w / L)
    mod = n * L
    units = [a for a in rng.sample(range(1, mod), min(mod - 1, 40 * len(W) + 400)) if gcd(a, mod) == 1][:6 * len(W) + 12]
    t = np.arange(-14, 15)
    worst = 1.0
    for j in js:
        rows = []
        for a in units:
            r = (j * pow(a, -1, n)) % n
            k = r + n * t
            k = k[k != 0]
            wt = 1.0 / (np.abs(k) * 10.0 ** (np.abs(k) / n))
            ph = np.exp(2j * np.pi * ((a * k[:, None] * np.array(W)[None, :]) % mod) / mod)    # zeta_w^(a k), zeta_w = exp(2 pi i w/(n L))
            rows.append((wt[:, None] * ph).sum(axis=0))
        sv = np.linalg.svd(np.array(rows), compute_uv=False)
        worst = min(worst, sv[-1] / sv[0])
    return worst, len(W)


def rank_check_aur(n, D, js, rng):   # the same when sqrt(10) lies in the field: classes mod n/2, automorphisms (a, c) with (-1)^c = chi(a)
    import numpy as np
    from math import lcm
    L = lcm(*D)
    W = sorted({(u * (L // d)) % L for d in D for u in range(d) if gcd(u, d) == 1})
    W2 = sorted(set(W) | {w + L for w in W})            # square roots of the members of Omega: exp(2 pi i w'/(2L))
    mod, half = n * L, n // 2
    chi = lambda a: 1 if a % 40 in (1, 3, 9, 13, 27, 31, 37, 39) else -1
    units = [a for a in rng.sample(range(1, mod), min(mod - 1, 60 * len(W2) + 600)) if gcd(a, mod) == 1][:8 * len(W2) + 16]
    t = np.arange(-28, 29)
    worst = 1.0
    for j in js:
        rows = []
        for a in units:
            r = (j * pow(a, -1, half)) % half
            k = r + half * t
            k = k[k != 0]
            wt = 1.0 / (np.abs(k) * 10.0 ** (np.abs(k) / n))
            tw = np.exp(-2j * np.pi * (k % n) / n) if chi(a) == -1 else np.ones(len(k))
            ph = np.exp(2j * np.pi * ((a * k[:, None] * np.array(W2)[None, :]) % mod) / mod)
            rows.append(((wt * tw)[:, None] * ph).sum(axis=0))
        sv = np.linalg.svd(np.array(rows), compute_uv=False)
        worst = min(worst, sv[-1] / sv[0])
    return worst, len(W2)


def part_e(nmax=1000000, nrank=400):
    import random
    from sympy import totient
    print("== e. every root degree: the dominance criterion of section 8 ==")
    ok = True
    table, d = [], 1
    while d <= 400:
        if int(totient(d)) * 2.1972245773 - mp.log(d) <= mp.log(nmax):      # 9^phi(d) / d <= nmax
            ps = phistar(d)
            if ps <= nmax:
                table.append((d, ps))
        d += 1
    print("  orders d whose primes can all be bad for some n <=", nmax, ":", table)
    worstL = min((ps / (d * (1 + d) ** 0.5), d) for d in range(1, 61) for ps in [phistar(d)])
    print(f"  smallest value of Phi*_d(10) / (d sqrt(1 + d)) for d <= 60: {worstL[0]:.4f} at d = {worstL[1]}")
    ok &= worstL[0] >= 3.17
    worst5 = min((phistar(d) / (d * (1 + d) ** 0.5), d) for d in range(5, 61, 5))
    print(f"  the same over the d divisible by 5: {worst5[0]:.1f} at d = {worst5[1]}")
    ok &= worst5[0] >= 6
    halves = {}
    for d in range(20, 141, 40):
        hs = aurifeuille(d)
        st = []
        for x in hs:
            for r in factorint(d):
                while x % r == 0:
                    x //= r
            st.append(x)
        halves[d] = st
        ok &= min(st) / (d * (1 + d) ** 0.5) >= 6
        print(f"  Aurifeuillean factors of Phi_{d}(10): {hs[0]} x {hs[1]}; smaller one / (d sqrt(1 + d)) = {min(st) / (d * (1 + d) ** 0.5):.3g}")
    print("  orders that can be blocked through an Aurifeuillean factor (even n) for some n <=", nmax, ":",
          [(d, [x for x in st if x <= nmax]) for d, st in halves.items() if min(st) <= nmax])
    halves = {d: [x for x in st if x <= nmax] for d, st in halves.items()}
    cand = sorted({m for d, ps in table for m in range(ps, nmax + 1, ps)} |
                  {m for d, st in halves.items() for x in st for m in range(x, nmax + 1, x) if m % 2 == 0})
    worst, kinds, sets = (0.0, 0, None), {"F": 0, "A": 0}, {}
    for n in cand:
        D = entangled(n, table, halves)
        c, kind = criterion(n, D)
        kinds[kind] += 1
        sets[tuple(sorted(D))] = sets.get(tuple(sorted(D)), 0) + 1
        if c > worst[0]:
            worst = (c, n, sorted(D))
    ok &= worst[0] < 1
    print(f"  root degrees n <= {nmax} with a blocked or linked order: {len(cand)} ({kinds['F']} ordinary, {kinds['A']} with sqrt(10) in the cyclotomic field)")
    print(f"  largest value of the criterion (must be below 1): {worst[0]:.4f} at n = {worst[1]}, orders {worst[2]}")
    print("  sets of orders that occur:", dict(sorted(sets.items(), key=lambda kv: -kv[1])[:12]))
    rng = random.Random(20261229)
    low, cnt, wn = 1.0, 0, None
    for n in [m for m in cand if m <= nrank]:
        D = entangled(n, table, halves)
        from math import lcm
        if n % 2 == 0 and (n * lcm(*D)) % 40 == 0:
            continue                                       # that case is cross-checked separately below
        js = [j for j in range(1, n) if gcd(j, n) == 1]
        w, m = rank_check(n, D, js, rng)
        cnt += len(js)
        if w < low:
            low, wn = w, n
    ok &= low > 1e-6
    print(f"  cross-check for n <= {nrank}: {cnt} systems (one per faithful j); smallest ratio of singular values {low:.3e} (n = {wn}); all of full rank: {low > 1e-6}")
    lowa, cnta, wna = 1.0, 0, None
    for n in [m for m in cand if m <= 1000]:
        D = entangled(n, table, halves)
        from math import lcm
        if not (n % 2 == 0 and (n * lcm(*D)) % 40 == 0):
            continue
        js = [j for j in range(1, n // 2) if gcd(j, n // 2) == 1]
        js = js if len(js) <= 40 else rng.sample(js, 40)
        w, m = rank_check_aur(n, D, js, rng)
        cnta += len(js)
        if w < lowa:
            lowa, wna = w, n
    ok &= lowa > 1e-6
    print(f"  the same when sqrt(10) lies in the field, n <= 1000: {cnta} systems; smallest ratio of singular values {lowa:.3e} (n = {wna}); all of full rank: {lowa > 1e-6}")
    return ok


if __name__ == "__main__":
    which = sys.argv[1:] or list("abcde")
    res = {}
    if "a" in which:
        part_a()
    for key, fn in (("b", part_b), ("c", part_c), ("d", part_d), ("e", part_e)):
        if key in which:
            res[key] = fn()
    print("RESULT:", "ALL CHECKS PASSED" if all(res.values()) else f"FAILED: {[k for k, v in res.items() if not v]}")
