#!/usr/bin/env python3
"""
Digit extraction in Gaussian-integer bases for pi and two related constants.

    pi                         =  sum_{k>=1} c_k / (k B^k),  c_k = 0, -6+2i, -4i, 6+2i  (k mod 4 = 0,1,2,3),  B = -2 + i
    -log(2)/2        - i*pi/4  =  sum_{k>=1} (  i^k - (-1)^k) / (k B^k),                                     B = -2 + i
    log(5*sqrt(2)/9) - i*pi/4  =  sum_{k>=1} (2 i^k - (-1)^k) / (k B^k),                                     B = -3 + i

Base -n+i with digits 0..n^2 is a canonical number system (Katai and Szabo, 1975): -2+i uses digits 0..4,
-3+i uses digits 0..9. Digit j of x is the coefficient a_j in  x = (integer part) + sum_{j>=1} a_j B^-j.

The first formula follows from (1 + 1/B)(1 + i/B) = -i (1 - i/B)^2 for B = -2+i, which is
arctan(1/2) + arctan(1/3) = pi/4 with the moduli cancelling exactly.

What this script does
  1. checks the three series against their closed forms to 55 digits;
  2. tests the routine that reads base-B digits off a point of C/Z[i];
  3. compares the digit-jumper with a direct high-precision calculation at several positions;
  4. shows why the jumper does not give ordinary base-5 digits of pi;
  5. optionally jumps to a far position with the C program gbbp.c (needs gcc).

Usage
  python3 complex_base_pi_check.py              # steps 1-4, a few seconds
  python3 complex_base_pi_check.py 10000000     # also step 5 at that position (must be below 2^30)

Needs Python 3 with mpmath (pip install mpmath).
"""
import os
import random
import shutil
import subprocess
import sys
from fractions import Fraction

from mpmath import mp, mpc, log, floor as mfloor

# name: (n for base -n+i, numerators c_k by k mod 4 as (re, im), closed form, extra argument for gbbp)
CASES = {
    "pi in base -2+i": (2, [(0, 0), (-6, 2), (0, -4), (6, 2)], lambda: mpc(mp.pi), ["pi"]),
    "-log(2)/2 - i*pi/4 in base -2+i": (2, [(0, 0), (1, 1), (-2, 0), (1, -1)], lambda: log(mpc(1, -1) / 2), []),
    "log(5*sqrt(2)/9) - i*pi/4 in base -3+i": (3, [(1, 0), (1, 2), (-3, 0), (1, -2)], lambda: log(mpc(5, -5) / 9), []),
}
results = []


def record(label, ok):
    results.append((label, ok))
    print(("PASS  " if ok else "FAIL  ") + label)


def expand_int(x, y, n):
    """Digits, least significant first, of the Gaussian integer x+iy in base -n+i (digit set 0..n^2)."""
    N = n * n + 1
    digits = []
    while x or y:
        a = (x + n * y) % N               # i = n (mod -n+i), so x+iy = x+ny (mod base)
        digits.append(a)
        X = x - a
        x, y = (-n * X + y) // N, (-X - n * y) // N     # exact division by -n+i
    return digits


def gpow(n, m):
    """(-n+i)^m as an exact Gaussian integer."""
    x, y = 1, 0
    for _ in range(m):
        x, y = -n * x - y, x - n * y
    return x, y


def digits_from_point(tx, ty, n, m):
    """First m base-(-n+i) fractional digits of the class of tx + i*ty in C/Z[i] (tx, ty are Fractions).

    The last digits returned can be wrong: rounding acts like a carry, and carries spread further in
    these bases than in base 10. Callers discard a tail."""
    bx, by = gpow(n, m)
    ds = expand_int(round(bx * tx - by * ty), round(bx * ty + by * tx), n)[:m]
    return (ds + [0] * (m - len(ds)))[::-1]


def tail(case, d, terms=220):
    """sum_{k>d} c_k B^(d-k) / k, which converges like |B|^-(k-d)."""
    n, tab = CASES[case][0], CASES[case][1]
    mp.dps = 70
    t, p, beta = mpc(0), mpc(1), mpc(-n, 1)
    for k in range(d + 1, d + terms + 1):
        p /= beta
        cx, cy = tab[k & 3]
        t += mpc(cx, cy) * p / k
    sc = 10 ** 60
    return Fraction(int(mfloor(t.real * sc)), sc), Fraction(int(mfloor(t.imag * sc)), sc)


def point_by_jumping(case, d):
    """B^d * S mod Z[i], using only arithmetic modulo k for the terms k <= d (the BBP idea, in Z[i])."""
    n, tab = CASES[case][0], CASES[case][1]
    SC = 1 << 128
    sx = sy = 0
    for k in range(1, d + 1):
        a, b = 1 % k, 0
        if d > k:
            for bit in bin(d - k)[2:]:                      # B^(d-k) mod k by square-and-multiply
                a, b = (a * a - b * b) % k, (2 * a * b) % k
                if bit == "1":
                    a, b = (-n * a - b) % k, (a - n * b) % k
        cx, cy = tab[k & 3]
        sx += (((a * cx - b * cy) % k) * SC) // k
        sy += (((a * cy + b * cx) % k) * SC) // k
    tx, ty = tail(case, d)
    return (Fraction(sx % SC, SC) + tx) % 1, (Fraction(sy % SC, SC) + ty) % 1


def point_directly(case, d, m):
    """B^d * S mod Z[i] from the closed form at high precision (no shortcut)."""
    n = CASES[case][0]
    mp.dps = d // 2 + m + 80
    bx, by = gpow(n, d)
    w = mpc(bx, by) * CASES[case][2]()
    sc = 10 ** (m + 40)
    return (Fraction(int(mfloor((w.real - mfloor(w.real)) * sc)), sc),
            Fraction(int(mfloor((w.imag - mfloor(w.imag)) * sc)), sc))


def step1_series():
    print("\n1. Series against closed forms")
    for case, (n, tab, closed, _) in CASES.items():
        mp.dps = 60
        s, p, beta = mpc(0), mpc(1), mpc(-n, 1)
        for k in range(1, 401):
            p *= beta
            cx, cy = tab[k & 3]
            s += mpc(cx, cy) / (k * p)
        diff = abs(s - closed())
        print("   %s: series %s, difference %s" % (case, mp.nstr(s, 30), mp.nstr(diff, 3)))
        record("series equals closed form to 55 digits: " + case, diff < mp.mpf(10) ** -55)
    mp.dps = 60
    b, i = mpc(-2, 1), mpc(0, 1)
    record("(1+1/B)(1+i/B) = -i (1-i/B)^2 for B = -2+i", abs((1 + 1 / b) * (1 + i / b) + i * (1 - i / b) ** 2) < mp.mpf(10) ** -55)


def step2_reader():
    print("\n2. Digit reader on numbers with known digits")
    random.seed(3)
    good = 0
    for _ in range(200):
        n = random.choice([2, 3])
        N = n * n + 1
        a = [random.randrange(N) for _ in range(70)]
        x = y = Fraction(0)
        px, py = Fraction(1), Fraction(0)
        ix, iy = Fraction(-n, N), Fraction(-1, N)             # 1/(-n+i)
        for aj in a:
            px, py = px * ix - py * iy, px * iy + py * ix
            x += aj * px
            y += aj * py
        got = digits_from_point(x % 1, y % 1, n, 60)
        good += got[:40] == a[:40]
    record("digit reader recovers the first 40 of 60 digits in %d of 200 random cases" % good, good == 200)


def step3_jumper():
    print("\n3. Digit-jumper against direct calculation")
    for case, (n, tab, closed, _) in CASES.items():
        mp.dps = 150
        bx, by = gpow(n, 90)
        w = mpc(bx, by) * closed()
        ds = expand_int(int(mp.nint(w.real)), int(mp.nint(w.imag)), n)
        print("   %s = %s.%s..." % (case, "".join(map(str, ds[90:][::-1])) or "0", "".join(map(str, ds[:90][::-1][:50]))))
        for d in (0, 1, 50, 1000, 5000):
            jump = digits_from_point(*point_by_jumping(case, d), n, 80)[:40]
            direct = digits_from_point(*point_directly(case, d, 80), n, 80)[:40]
            print("      digits %d.. : %s" % (d + 1, "".join(map(str, jump))))
            record("jumper matches direct calculation, 40 digits from position %d: %s" % (d + 1, case), jump == direct)


def step4_base5_wall():
    print("\n4. Why this does not give ordinary base-5 digits of pi")
    print("   With X = B^d * pi mod Z[i] and B = -2+i:  frac(5^d * pi) = frac(Re(conj(B)^d * X)).")
    print("   Multiplying by conj(B)^d magnifies the error in X by 5^(d/2). X below is good to about 36 decimal digits.")
    case = "pi in base -2+i"
    good_at = {}
    for d in (10, 40, 70, 100, 130):
        xx, xy = point_by_jumping(case, d)
        bx, by = gpow(2, d)
        v = (bx * xx + by * xy) % 1                             # Re((bx - i by)(xx + i xy))
        mp.dps = 200
        t = 5 ** d * mp.pi
        true = Fraction(int(mfloor((t - mfloor(t)) * 10 ** 120)), 10 ** 120)
        good = 0
        for _ in range(40):                                     # compare base-5 digits of the two fractions
            v, true = v * 5, true * 5
            if int(v) != int(true):
                break
            v, true = v - int(v), true - int(true)
            good += 1
        good_at[d] = good
        print("      base-5 position %3d: %2d correct base-5 digits of pi recovered" % (d, good))
    record("base-5 digits of pi are recovered at position 10 and lost by position 130", good_at[10] >= 30 and good_at[130] == 0)


def step5_far(d):
    print("\n5. Far position with the C program")
    here = os.path.dirname(os.path.abspath(__file__))
    exe = os.path.join(here, "gbbp")
    if not os.path.exists(exe):
        if not shutil.which("gcc"):
            print("   gcc not found; skipping.")
            return
        subprocess.run(["gcc", "-O3", "-pthread", "-o", exe, os.path.join(here, "gbbp.c")], check=True)
    threads = str(os.cpu_count() or 2)
    for case, (n, tab, closed, extra) in CASES.items():
        runs = {}
        for dd in (d - 1, d - 2):                             # digits from position d, and from d-1 as a check
            out = subprocess.run([exe, str(dd), str(n), threads] + extra, capture_output=True, text=True, check=True).stdout.split()
            tx, ty = tail(case, dd)
            fx = (Fraction(int(out[2], 16), 1 << 128) + tx) % 1
            fy = (Fraction(int(out[3], 16), 1 << 128) + ty) % 1
            runs[dd] = (digits_from_point(fx, fy, n, 48), float(out[4]))    # 48 read, the last 17 never used
        a, b = runs[d - 2][0], runs[d - 1][0]
        agree = next((i for i in range(30) if a[i + 1] != b[i]), 30)
        print("   %s, digits from position %d: %s   (%.1f s)" % (case, d, "".join(map(str, b[:24])), runs[d - 1][1]))
        record("two runs one position apart agree on 30 of 30 overlapping digits: " + case, agree == 30)


if __name__ == "__main__":
    step1_series()
    step2_reader()
    step3_jumper()
    step4_base5_wall()
    if len(sys.argv) > 1:
        step5_far(int(sys.argv[1]))
    failed = [label for label, ok in results if not ok]
    print("\n%d checks, %d failed" % (len(results), len(failed)))
    sys.exit(1 if failed else 0)
