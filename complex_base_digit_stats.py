#!/usr/bin/env python3
"""
Digit statistics for  S = log(5*sqrt(2)/9) - i*pi/4  written in the complex base B = -3 + i (digits 0..9),
with the same number of decimal digits of pi as a benchmark.

The digits are computed directly from the closed form (no digit extraction):
  * S is evaluated in fixed point to about 1.661 bits per digit;
  * the class of S in C/Z[i] is split in halves: the right half is the class of B^h * S, and so on down to
    blocks of 800 digits, each read off by rounding B^880 * (block value) to a Gaussian integer and expanding
    it in base B. The last 80 digits of each block are discarded, because rounding spoils a short tail.

Usage
  python3 complex_base_digit_stats.py [K] [--save digits.npy]

  N = 800 * 2^K digits.  K = 11 (1,638,400 digits, the default) takes seconds;
  K = 17 (104,857,600 digits) takes about 20 minutes and a few GB of memory.

Needs Python 3 with gmpy2, numpy and scipy.
"""
import math
import sys
import time

import gmpy2
import numpy as np
from gmpy2 import mpfr, mpz
from scipy import stats

L0, EXTRA = 800, 80
FIRST_50 = "38067184801972771775886797184491733717341138081063"


def pbits(length):
    """Working precision, in bits, for a block of this many digits."""
    return int((length + EXTRA) * 1.66097) + 200


def gsq(a):
    return ((a[0] + a[1]) * (a[0] - a[1]), 2 * a[0] * a[1])


def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gpow(e):
    """(-3+i)^e as an exact Gaussian integer."""
    r, b = (mpz(1), mpz(0)), (mpz(-3), mpz(1))
    while e:
        if e & 1:
            r = gmul(r, b)
        b = gsq(b)
        e >>= 1
    return r


def complex_base_digits(K):
    n = L0 << K
    p = pbits(n)
    with gmpy2.context(gmpy2.get_context(), precision=p + 128):
        two = mpz(1) << p
        tx = mpz(gmpy2.floor(gmpy2.log(mpfr(50) / 81) / 2 * two)) & (two - 1)      # Re S = log(50/81)/2
        ty = mpz(gmpy2.floor(-gmpy2.const_pi() / 4 * two)) & (two - 1)             # Im S = -pi/4
    pw = {L0: gpow(L0)}
    for j in range(1, K):
        pw[L0 << j] = gsq(pw[L0 << (j - 1)])
    m = L0 + EXTRA
    mx, my = (int(v) for v in gpow(m))
    digits = np.zeros(n, dtype=np.uint8)

    def leaf(off, tx, ty, pc):
        tx, ty = int(tx), int(ty)
        half = 1 << (pc - 1)
        zx, zy = (mx * tx - my * ty + half) >> pc, (mx * ty + my * tx + half) >> pc
        buf = bytearray(m)
        for i in range(m - 1, -1, -1):
            a = (zx + 3 * zy) % 10              # i = 3 (mod -3+i)
            buf[i] = a
            x = zx - a
            zx, zy = (-3 * x + zy) // 10, (-x - 3 * zy) // 10      # exact division by -3+i
        digits[off:off + L0] = np.frombuffer(bytes(buf[:L0]), dtype=np.uint8)

    def rec(off, length, tx, ty, pc):
        if length == L0:
            leaf(off, tx, ty, pc)
            return
        h = length >> 1
        ph = pbits(h)
        sh = pc - ph
        bx, by = pw[h]
        mask = (mpz(1) << pc) - 1
        rx, ry = ((bx * tx - by * ty) & mask) >> sh, ((bx * ty + by * tx) & mask) >> sh
        lx, ly = tx >> sh, ty >> sh
        del tx, ty
        rec(off, h, lx, ly, ph)
        del lx, ly
        rec(off + h, h, rx, ry, ph)

    rec(0, n, tx, ty, p)
    return digits


def pi_decimal_digits(n):
    with gmpy2.context(gmpy2.get_context(), precision=int(n * 3.3219281) + 256):
        s = gmpy2.const_pi().digits(10, n + 20)[0]
    return np.frombuffer(s[1:n + 1].encode(), dtype=np.uint8) - 48


def report(name, d):
    n = len(d)
    print("\n%s  (%s digits)" % (name, format(n, ",")))
    c1 = np.bincount(d, minlength=10)
    print("   digit counts 0-9: %s" % c1.tolist())
    print("   single digits: largest deviation from 10%%: %.3f%%, chi-square p %.3f"
          % (100 * np.abs(c1 / (n / 10) - 1).max(), stats.chisquare(c1).pvalue))
    d32 = d.astype(np.int32)
    c2 = np.bincount(d32[:n // 2 * 2].reshape(-1, 2) @ np.array([10, 1]), minlength=100)
    c3 = np.bincount(d32[:n // 3 * 3].reshape(-1, 3) @ np.array([100, 10, 1]), minlength=1000)
    print("   pairs: chi-square p %.3f | triples: chi-square p %.3f" % (stats.chisquare(c2).pvalue, stats.chisquare(c3).pvalue))
    c6 = np.zeros(10 ** 6, np.int64)
    c7 = np.zeros(10 ** 7, np.int64)
    chunk = 20_000_000
    for a in range(0, n, chunk):
        y = d[a:min(a + chunk + 6, n)].astype(np.int64)
        w = np.zeros(len(y) - 5, np.int64)
        for i in range(6):
            w = w * 10 + y[i:len(y) - 5 + i]
        c6 += np.bincount(w[:chunk], minlength=10 ** 6)
        w7 = w[:-1] * 10 + y[6:]
        c7 += np.bincount(w7[:chunk], minlength=10 ** 7)
    for k, c in ((6, c6), (7, c7)):
        lam = (n - k + 1) / 10 ** k
        mean = 10 ** k * math.exp(-lam)
        sd = math.sqrt(max(10 ** k * math.exp(-lam) * (1 - (1 + lam) * math.exp(-lam)), 0))
        print("   %d-digit strings missing: %d (random: %.0f +/- %.0f); rarest / commonest count %d / %d"
              % (k, int((c == 0).sum()), mean, sd, int(c.min()), int(c.max())))
    gaps = []
    for k in range(10):
        pos = np.flatnonzero(d == k)
        gaps.append(int((np.diff(np.concatenate(([-1], pos))) - 1).max()))
    print("   longest absence of each digit 0-9: %s (random: about %d)" % (gaps, round(math.log(n / 10) / math.log(10 / 9))))
    ch = np.flatnonzero(d[1:] != d[:-1])
    b = np.concatenate(([-1], ch, [n - 1]))
    r = np.diff(b)
    i = r.argmax()
    print("   longest run of one digit: %d x digit %d, starting at position %s" % (int(r[i]), int(d[b[i] + 1]), format(int(b[i] + 2), ",")))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    K = int(args[0]) if args else 11
    save = sys.argv[sys.argv.index("--save") + 1] if "--save" in sys.argv else None
    t0 = time.time()
    D = complex_base_digits(K)
    print("%s digits in base -3+i computed in %.0f s" % (format(len(D), ","), time.time() - t0))
    ok = "".join(map(str, D[:50])) == FIRST_50
    print(("PASS" if ok else "FAIL") + "  first 50 digits match the known expansion")
    if save:
        np.save(save, D)
    report("log(5*sqrt(2)/9) - i*pi/4 in base -3+i", D)
    report("pi in base 10, for comparison", pi_decimal_digits(len(D)))
    sys.exit(0 if ok else 1)
