#!/usr/bin/env python3
"""
Compare two far-position runs of complex_base_far.py piece by piece (pi in base -2+i).

A state file holds, for each range of k, the sum  H1 = sum of [c_k * beta^(d-1-k) mod k] / k  (mod Z[i])
for d = POSITION - 1. If a second run is made for POSITION + s, every one of its pieces must equal
beta^s times the same piece of the first run. The two runs use different exponents for every k, so
this is an independent check of each piece of the long sum, not only of the final digits.

Usage:  python3 compare_runs.py STATE1 POSITION1 STATE2 POSITION2       (POSITION2 > POSITION1)

Pieces are matched by their k range; ranges that are split differently in the two files are joined
until they line up. The few extra values of k at the end of the second run are added directly.
"""
import sys

M = 1 << 128
C = [(0, 0), (-6, 2), (0, -4), (6, 2)]                    # numerators of the series for pi


def load(path, d):
    rows = {}
    for line in open(path):
        f = line.split()
        if len(f) >= 10 and int(f[0]) == d and f[2] == "pi":
            rows[(int(f[3]), int(f[4]))] = (int(f[7], 16), int(f[8], 16))      # H1 real, H1 imaginary
    return rows


def times_beta(x, y, n):
    for _ in range(n):
        x, y = (-2 * x - y) % M, (x - 2 * y) % M
    return x, y


def direct_term(k, d):
    """[c_k * beta^(d-1-k) mod k] / k as a pair of 128-bit fractions, by plain arithmetic."""
    cx, cy = C[k & 3]
    if k < 2 or (cx, cy) == (0, 0):
        return 0, 0
    x, y, bx, by, e = 1, 0, -2 % k, 1 % k, d - 1 - k
    while e:                                               # square and multiply on Gaussian integers mod k
        if e & 1:
            x, y = (x * bx - y * by) % k, (x * by + y * bx) % k
        bx, by = (bx * bx - by * by) % k, (2 * bx * by) % k
        e >>= 1
    return ((cx * x - cy * y) % k * M) // k, ((cy * x + cx * y) % k * M) // k


def dist(a, b):
    return max(min((u - v) % M, (v - u) % M) for u, v in zip(a, b)) / M


def main():
    s1, p1, s2, p2 = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    d1, d2, shift = p1 - 1, p2 - 1, p2 - p1
    assert shift > 0
    a, b = load(s1, d1), load(s2, d2)
    ka, kb = sorted(a), sorted(b)
    extra = [0, 0]                                         # terms k = d1 .. d2-1, present only in run 2
    for k in range(d1, d2):
        t = direct_term(k, d2)
        extra = [(extra[0] + t[0]) % M, (extra[1] + t[1]) % M]
    for name, keys, d in ((s1, ka, d1), (s2, kb, d2)):     # each file must tile k = 1 .. d-1 without gaps
        if not keys or keys[0][0] != 1 or keys[-1][1] != d or any(u[1] != v[0] for u, v in zip(keys, keys[1:])):
            sys.exit("%s does not cover k = 1 .. %d in consecutive ranges (run not finished?)" % (name, d - 1))
    # cut points that both files share; the end of run 1 (d1) corresponds to the end of run 2 (d2)
    cuts = sorted(({k[0] for k in ka} | {d1}) & ({k[0] for k in kb if k[0] <= d1} | {d1}))
    pieces, worst, covered = 0, 0.0, 0
    for lo, hi in zip(cuts, cuts[1:]):
        last = hi == d1
        sa = [sum(a[k][c] for k in ka if lo <= k[0] < hi) % M for c in (0, 1)]
        sb = [sum(b[k][c] for k in kb if lo <= k[0] and (k[0] < hi or last)) % M for c in (0, 1)]
        x, y = times_beta(sa[0], sa[1], shift)
        if last:
            x, y = (x + extra[0]) % M, (y + extra[1]) % M
        diff = dist((x, y), sb)
        worst = max(worst, diff); pieces += 1; covered += (d2 if last else hi) - lo
        if diff > 1e-15:
            print("MISMATCH in k = %d .. %d: difference %.3e" % (lo, hi, diff))
    print("pieces compared: %d, covering %.4f%% of the sum" % (pieces, 100.0 * covered / (d2 - 1)))
    print("largest difference: %.2e  (an error in any piece would show as a difference of order 0.1)" % worst)
    sys.exit(0 if worst < 1e-15 and covered == d2 - 1 else 1)


if __name__ == "__main__":
    main()
