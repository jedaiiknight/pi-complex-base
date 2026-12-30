#!/usr/bin/env python3
"""Compare two runs of gfar.py at positions P and P + s, piece by piece, and read the digits of both.

    python3 gcompare.py P STATE1 P+s STATE2

With n = P - 1 and beta = -2 + i, every piece (a range of primes) of the second run must equal beta^s times the
same piece of the first run, plus the few terms n < k <= n + s that only the second run has; those are added
here directly. The second run must have been made with  --like P  so that both use the same pieces.
Then the digits that both runs certify must agree where they overlap. Exit status 0 if everything agrees.

What this does not test: a prime p contributes beta^(n mod p) * S / p, and the cofactor sum S depends only on p
and n div p, which is the same in both runs for almost every prime. So two runs of the fast build check each
other's powers, and each other's one-off faults, but not their cofactor sums. Those are tested in one of two
ways: by a program that checks itself as it goes (builds from fp-j on: a sample of primes, and every table
entry at its first use, recomputed in exact arithmetic; the number of checks is the 16th field of each line
of the state file and is reported here), or by making the second run with  gfar.py --exact  (other code for
S). Without either, do not call a result confirmed (see ERROR_BOUNDS.md, section 6).
"""
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gfar

M128 = gfar.M128


def factor(k):
    out, p = [], 2
    while p * p <= k:
        if k % p == 0:
            q = 1
            while k % p == 0:
                k //= p
                q *= p
            out.append((p, q))
        p += 1 if p == 2 else 2
    if k > 1:
        out.append((k, k))
    return out


def gpow(e):
    x, y = 1, 0
    for _ in range(e):
        x, y = -2 * x - y, x - 2 * y
    return x, y


def dist(a, b):
    d = (a - b) % 1
    return min(d, 1 - d)


def checks(state, n):
    """Of a run's state file: its pieces, those made by a program that checked itself as it went, the number
    of checks made, and the build tags."""
    pieces = checked = total = 0
    builds = set()
    for line in open(state):
        f = line.split()
        if len(f) >= 15 and int(f[0]) == n:
            pieces += 1
            builds.add(f[14])
            if len(f) >= 16 and int(f[15]) > 0:
                checked += 1
                total += int(f[15])
    return pieces, checked, total, " ".join(sorted(builds))


def main():
    p1, s1, p2, s2 = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4]
    n1, n2, s = p1 - 1, p2 - 1, p2 - p1
    if not 0 < s <= 64:
        sys.exit("the second position must be 1 to 64 after the first")
    d1, d2 = gfar.read_state(s1, n1), gfar.read_state(s2, n2)
    t1, t2 = gfar.tiling(d1, n1), gfar.tiling(d2, n2)
    if t1 and t2:                                   # both runs are complete: take the pieces from the files
        if [k[0] for k in t1] != [k[0] for k in t2]:
            sys.exit("the two runs were not cut into the same pieces (make the second one with --like P)")
        pairs = list(zip(t1, t2))
    else:                                           # otherwise the pieces this machine would cut
        c1, c2 = gfar.cuts(n1), gfar.cuts(n2, like=n1)
        if c1[:-1] != c2[:-1]:
            sys.exit("the two positions do not share their pieces")
        pairs = [((c1[i], c1[i + 1]), (c2[i], c2[i + 1])) for i in range(len(c1) - 1)]
    bx, by = gpow(s)
    # the terms n1 < k <= n2 of the second run, split over the prime powers of k: (class, prime, x/q, y/q)
    extra = []
    for k in range(n1 + 1, n2 + 1):
        ex, ey = gpow(n2 - k)
        for p, q in factor(k):
            inv = pow(k // q, -1, q) if q > 1 else 0
            extra.append((k & 3, p, Fr(ex * inv % q, q), Fr(ey * inv % q, q)))
    worst, wrel, missing, bad, npieces = Fr(0), Fr(0), 0, 0, len(pairs)
    tot1, tot2, cnt1, cnt2, sec1, sec2 = [0] * 8, [0] * 8, 0, 0, 0.0, 0.0
    for k1, k2 in pairs:
        if k1 not in d1 or k2 not in d2:
            missing += 1
            continue
        (g1, n_1, t1), (g2, n_2, t2) = d1[k1], d2[k2]
        tot1 = [(a + b) % M128 for a, b in zip(tot1, g1)]
        tot2 = [(a + b) % M128 for a, b in zip(tot2, g2)]
        cnt1, cnt2, sec1, sec2 = cnt1 + n_1, cnt2 + n_2, sec1 + t1, sec2 + t2
        for r in range(4):
            x1, y1 = Fr(g1[2 * r], M128), Fr(g1[2 * r + 1], M128)
            ex = (bx * x1 - by * y1 + sum(e[2] for e in extra if e[0] == r and k2[0] <= e[1] < k2[1]))
            ey = (bx * y1 + by * x1 + sum(e[3] for e in extra if e[0] == r and k2[0] <= e[1] < k2[1]))
            d = max(dist(ex, Fr(g2[2 * r], M128)), dist(ey, Fr(g2[2 * r + 1], M128)))
            # what rounding alone can explain: the error bound of piece 1, grown by beta^s, plus that of piece 2
            tol = Fr(((abs(bx) + abs(by)) * n_1 + n_2) * gfar.ERR_UNITS + 2, M128)
            worst, wrel = max(worst, d), max(wrel, d / tol)
            if d > tol:
                bad += 1
    print("pieces: %d; compared: %d; missing in one of the runs: %d" % (npieces, npieces - missing, missing))
    print("largest difference between a piece of run 2 and beta^%d times the piece of run 1: %.2e (%.3f of what rounding allows)"
          % (s, float(worst), float(wrel)))
    ok = bad == 0 and missing == 0
    if bad:
        print("PIECES THAT DISAGREE: %d" % bad)
    covered = []
    for i, (st, n) in enumerate(((s1, n1), (s2, n2))):
        pieces, checked, total, builds = checks(st, n)
        exact = "exact" in builds and "fp" not in builds
        covered.append(exact or (pieces > 0 and checked == pieces))
        print("run %d: build %s; %s" % (i + 1, builds, "whole-number arithmetic throughout" if exact else
              "%s checks against exact arithmetic made on the way, in %d of %d pieces" % (format(total, ","), checked, pieces)))
    if not missing:
        print("prime powers counted: run 1 %s, run 2 %s" % (format(cnt1, ","), format(cnt2, ",")))
        print("computing time: run 1 %.0f s, run 2 %.0f s (added over the pieces)" % (sec1, sec2))
        r1, r2 = gfar.digits(tot1, cnt1, n1), gfar.digits(tot2, cnt2, n2)
        for name in gfar.CONSTANTS:
            a, b = r1[name][0], r2[name][0]
            m = min(len(a) - s, len(b))
            same = m > 0 and a[s:s + m] == b[:m]
            ok = ok and same
            print("%-14s from position %s: %s" % (name, format(p1, ","), "".join(map(str, a))))
            print("%-14s from position %s: %s%s   overlap of %d digits: %s"
                  % ("", format(p2, ","), " " * s, "".join(map(str, b)), max(m, 0), "agrees" if same else "DIFFERS"))
    if covered[0] or covered[1]:
        print("cofactor sums: tested against exact arithmetic in %s" % ("both runs" if covered[0] and covered[1] else
              "run 1" if covered[0] else "run 2"))
    else:
        print("cofactor sums: NOT tested by these two runs (see the note at the top of gcompare.py)")
    print("RESULT: %s" % ("both runs agree" if ok else "NOT CONFIRMED"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
