#!/usr/bin/env python3
"""Checks a file of deep check points (written by sfgen.c) against the definition, with separate arithmetic.

The file claims, for each check point c and each class s = 0 .. 3, eight whole numbers N and a denominator L with

    T(c, s)  =  sum over j <= c, j = s mod 4, of beta^(j' - j) / j  =  (N[2s] + i N[2s+1]) / L,   beta = -2 + i,

where j' is the last j of the class up to c, and L = lcm(1 .. c). This script computes the left-hand side
modulo a product q of two random 61-bit primes by the recurrence T <- beta^4 T + 1/j in Python's whole
numbers, one pass over j = 1 .. the deepest check point, reads the file's numbers modulo q, and compares.
It also recomputes lcm(1 .. c) modulo q from the primes and compares it with the file's L, and it tests every
stored checksum. A wrong number in the file passes with a chance of about 2^-61 per check point.

    python3 sfcheck.py sf_deep.bin          (needs numpy; about half a minute for a 200 MB file)
"""
import random
import struct
import sys

import numpy as np


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):      # enough for every n below 3.3 * 10^24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def random_prime(rng):
    while True:
        n = rng.randrange(1 << 60, 1 << 61) | 1
        if is_prime(n):
            return n


def fnv(words):
    """The checksum sfgen stores: FNV-1a over 64-bit words."""
    h = 0xcbf29ce484222325
    for w in words:
        h = ((h ^ w) * 0x100000001b3) & 0xffffffffffffffff
    return h


def to_int(limbs_top_first):
    """48-bit pieces, top piece first, as doubles -> one whole number."""
    a = np.ascontiguousarray(limbs_top_first[::-1]).astype(np.uint64)
    return int.from_bytes(a.view(np.uint8).reshape(-1, 8)[:, :6].tobytes(), 'little')


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else 'sf_deep.bin'
    raw = np.memmap(path, dtype='<u8', mode='r')
    dbl = np.memmap(path, dtype='<f8', mode='r')
    if raw[0].tobytes() != b'GPPSFDK1':
        sys.exit('not a file of check points')
    nck, doff = int(raw[1]), int(raw[2])
    first, last_asked, shift = int(raw[3]), int(raw[4]), int(raw[5])
    d = raw[doff // 8: doff // 8 + 14 * nck].reshape(nck, 14)
    cks = [int(x) for x in d[:, 0]]
    if cks != sorted(set(cks)) or cks[0] != first:
        sys.exit('check points out of order')
    c, want = first, []
    while c <= last_asked:                    # sfgen's rule: 1/32 below 65,536, 1/2^shift from there on
        want.append(c)
        c += max(1, c >> (5 if c < 65536 else shift))
    if want != cks:
        sys.exit('the check points are not the ones the header announces')
    last = cks[-1]
    rng = random.SystemRandom()
    q1, q2 = random_prime(rng), random_prime(rng)
    while q2 == q1:
        q2 = random_prime(rng)
    q = q1 * q2
    print('%s: %d check points from %d to %d, spacing 1/%d from 65,536 on' % (path, nck, first, last, 1 << shift))
    print('checking modulo the product of the random primes %d and %d' % (q1, q2))
    # mult[j] = p where j is a power of the prime p (then lcm(1..j) = p * lcm(1..j-1)), else 0
    sieve = np.ones(last + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, int(last ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    mult = np.zeros(last + 1, dtype=np.int64)
    primes = np.nonzero(sieve)[0]
    mult[primes] = primes
    for p in primes[primes <= int(last ** 0.5) + 1]:
        p = int(p)
        x = p * p
        while x <= last:
            mult[x] = p
            x *= p
    mult = mult.tolist()
    T = [[0, 0] for _ in range(4)]
    L = 1
    idx, bad, pos = 0, 0, 0
    for j in range(1, last + 1):
        m = mult[j]
        if m:
            L = L * m % q
        t = T[j & 3]
        x, y = t
        t[0] = (-7 * x + 24 * y + pow(j, -1, q)) % q
        t[1] = (-24 * x - 7 * y) % q
        if j != cks[idx]:
            continue
        M, K, KD, ol, od, hsum = (int(v) for v in d[idx, :6])
        sgn = d[idx, 6:14].view('<f8')
        num = dbl[ol // 8: ol // 8 + 8 * K].reshape(K, 8)
        den = dbl[od // 8: od // 8 + KD]
        ok = od == ol + 64 * K and od + 8 * KD <= doff and ol >= max(pos, 64)
        pos = od + 8 * KD
        for a in (num, den):
            ok = ok and bool((a >= 0).all() and (a < 2.0 ** 48).all() and (a == np.floor(a)).all())
        ok = ok and bool(np.isin(sgn, (-1.0, 0.0, 1.0)).all()) and num[0].max() > 0 and den[0] > 0
        words = [M, K, KD] + d[idx, 6:14].tolist() + raw[ol // 8: ol // 8 + 8 * K].tolist() + raw[od // 8: od // 8 + KD].tolist()
        ok = ok and fnv(words) == hsum
        Lf = to_int(den) % q
        ok = ok and Lf == L
        for s in range(4):
            for part in range(2):
                col = 2 * s + part
                n = int(sgn[col]) * to_int(num[:, col]) % q
                ok = ok and n == T[s][part] * Lf % q
        if not ok:
            bad += 1
            print('WRONG: check point at', M)
        idx += 1
        if idx == nck:
            break
    if bad or idx != nck:
        print('RESULT: FAILED (%d of %d check points wrong)' % (bad, nck))
        sys.exit(1)
    print('RESULT: all %d check points agree with the definition (deepest %d, file of %d bytes)' % (nck, last, raw.size * 8))


if __name__ == '__main__':
    main()
