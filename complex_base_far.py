#!/usr/bin/env python3
"""
Jump to a far digit of pi in base -2+i (or of the two related constants).

The sum over k is done by gbbp4.c (base -2+i; fastest on a processor with AVX-512 IFMA, and with a 64-bit
build for other processors such as Apple silicon) or gbbp3.c (base -3+i). The work is split into chunks
of k and each finished chunk is written to a state file, so an interrupted run continues where it stopped.

Checks
  * The digits are read twice, from the sum for the position and from the sum for the position before it,
    and the overlap is compared. The second sum is the first one times the base, so this checks the reading
    of the digits and the short tail of the series, not the long sum itself.
  * --spot N recomputes N random stretches of k with a separate, slow routine (plain arithmetic modulo k,
    one k at a time) and compares the sums.
  * A second full run at another position (for example POSITION + 13) is the independent check of the
    long sum: its digits must overlap the first run's, and compare_runs.py compares the two state files
    piece by piece.

Usage
  python3 complex_base_far.py POSITION [--case pi|mix2|mix3] [--chunk 2000000000] [--threads N]
                                       [--state FILE] [--spot N] [--spot-len 100000]

  POSITION is the digit position wanted (digits POSITION, POSITION+1, ... are printed).
  --case pi    pi in base -2+i (default)
  --case mix2  -log(2)/2 - i*pi/4 in base -2+i
  --case mix3  log(5*sqrt(2)/9) - i*pi/4 in base -3+i

Needs Python 3 with mpmath, a C compiler, and gbbp4.c and gbbp3.c in the same folder.
"""
import argparse
import os
import random
import subprocess
import sys
import time
from fractions import Fraction

from mpmath import mp, mpc, floor as mfloor

M128 = 1 << 128
CASES = {
    "pi": (2, "pi", [(0, 0), (-6, 2), (0, -4), (6, 2)], "pi in base -2+i"),
    "mix2": (2, "mix", [(0, 0), (1, 1), (-2, 0), (1, -1)], "-log(2)/2 - i*pi/4 in base -2+i"),
    "mix3": (3, "mix", [(1, 0), (1, 2), (-3, 0), (1, -2)], "log(5*sqrt(2)/9) - i*pi/4 in base -3+i"),
}


def expand_int(x, y, n):
    N = n * n + 1
    digits = []
    while x or y:
        a = (x + n * y) % N
        digits.append(a)
        X = x - a
        x, y = (-n * X + y) // N, (-X - n * y) // N
    return digits


def gpow(n, m):
    x, y = 1, 0
    for _ in range(m):
        x, y = -n * x - y, x - n * y
    return x, y


def digits_from_point(tx, ty, n, m):
    bx, by = gpow(n, m)
    ds = expand_int(round(bx * tx - by * ty), round(bx * ty + by * tx), n)[:m]
    return (ds + [0] * (m - len(ds)))[::-1]


def tail(n, tab, d, terms=220):
    """sum over k > d of c_k B^(d-k) / k."""
    mp.dps = 70
    t, p, beta = mpc(0), mpc(1), mpc(-n, 1)
    for k in range(d + 1, d + terms + 1):
        p /= beta
        cx, cy = tab[k & 3]
        t += mpc(cx, cy) * p / k
    sc = 10 ** 60
    return Fraction(int(mfloor(t.real * sc)), sc), Fraction(int(mfloor(t.imag * sc)), sc)


def build(here, name, scalar=False):
    exe = os.path.join(here, name + ("s" if scalar else ""))
    src = os.path.join(here, name + ".c")
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        cc = os.environ.get("CC", "cc")
        extra = ["-DGBBP_SCALAR"] if scalar else []
        for flags in (["-O3", "-march=native"], ["-O3", "-mcpu=native"], ["-O3"]):
            if subprocess.run([cc] + flags + extra + ["-pthread", "-o", exe, src], capture_output=True).returncode == 0:
                break
        else:
            sys.exit("could not compile %s.c" % name)
    return exe


def run_range(exe, d, n, mode, threads, lo, hi, extra=()):
    out = subprocess.run([exe, str(d), str(n), str(threads), mode, str(lo), str(hi)] + list(extra),
                         capture_output=True, text=True, check=True).stdout
    f = out.split()
    return out, [int(v, 16) for v in f[5:9]], float(f[9])


def heads(exe, d, n, mode, threads, chunk, state):
    """Sums over k = 1..d-1 for positions d and d-1, chunk by chunk, resuming from the state file."""
    done = {}
    if os.path.exists(state):
        for line in open(state):
            f = line.split()
            if len(f) >= 10 and int(f[0]) == d and int(f[1]) == n and f[2] == mode:
                done[(int(f[3]), int(f[4]))] = ([int(v, 16) for v in f[5:9]], float(f[9]))
    total = [0, 0, 0, 0]
    secs = 0.0
    lo = 1
    t0 = time.time()
    while lo < d:
        hi = min(lo + chunk, d)
        if (lo, hi) not in done:
            out, sums, s = run_range(exe, d, n, mode, threads, lo, hi)
            with open(state, "a") as fh:
                fh.write(out)
            done[(lo, hi)] = (sums, s)
            print("   %5.1f%% of the sum done, %.0f s this session" % (100 * (hi - 1) / (d - 1), time.time() - t0), flush=True)
        sums, s = done[(lo, hi)]
        total = [(a + b) % M128 for a, b in zip(total, sums)]
        secs += s
        lo = hi
    return total, secs


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("position", type=int)
    ap.add_argument("--case", default="pi", choices=sorted(CASES))
    ap.add_argument("--chunk", type=int, default=2_000_000_000)
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--state", default=None)
    ap.add_argument("--spot", type=int, default=0, help="number of random stretches of k to recompute with the slow routine")
    ap.add_argument("--spot-len", type=int, default=100_000)
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    n, mode, tab, label = CASES[a.case]
    state = a.state or os.path.join(here, "far_%s_%d.state" % (a.case, a.position))
    prog = "gbbp4" if n == 2 else "gbbp3"
    exe = build(here, prog)
    d = a.position - 1                                   # digits after position d start at a.position
    (h0x, h0y, h1x, h1y), secs = heads(exe, d, n, mode, a.threads, a.chunk, state)
    cx, cy = tab[d & 3]                                  # the term k = d of position d
    p0 = ((Fraction(h0x, M128) + Fraction(cx, d) + tail(n, tab, d)[0]) % 1, (Fraction(h0y, M128) + Fraction(cy, d) + tail(n, tab, d)[1]) % 1)
    p1 = ((Fraction(h1x, M128) + tail(n, tab, d - 1)[0]) % 1, (Fraction(h1y, M128) + tail(n, tab, d - 1)[1]) % 1)
    first = digits_from_point(p0[0], p0[1], n, 48)       # digits a.position ...      (48 read, the last 17 never used)
    second = digits_from_point(p1[0], p1[1], n, 48)      # digits a.position - 1 ...
    agree = next((i for i in range(30) if second[i + 1] != first[i]), 30)
    print(label)
    print("digits from position %s: %s" % (format(a.position, ","), "".join(map(str, first[:24]))))
    print("digit at position %s: %d" % (format(a.position, ","), first[0]))
    print("neighbouring position agrees on %d of 30 overlapping digits" % agree)
    print("computing time: %.0f s with %d threads" % (secs, a.threads))
    ok = agree == 30
    if a.spot:
        if prog == "gbbp4":
            ref, extra = exe, ["ref"]                    # the reference routine inside gbbp4
        else:
            ref, extra = build(here, prog, scalar=True), []
        rng = random.Random(d)
        worst = 0.0
        for _ in range(a.spot):
            lo = rng.randrange(1, max(2, d - a.spot_len))
            hi = min(lo + a.spot_len, d)
            fast = run_range(exe, d, n, mode, a.threads, lo, hi)[1]
            slow = run_range(ref, d, n, mode, a.threads, lo, hi, extra)[1]
            for u, v in zip(fast, slow):
                x = (u - v) % M128
                worst = max(worst, min(x, M128 - x) / M128)
        print("spot check: %d random stretches of %s values of k recomputed with the slow routine; largest difference %.1e"
              % (a.spot, format(a.spot_len, ","), worst))
        ok = ok and worst < 1e-25                        # an arithmetic fault would show as a difference of order 0.1
    sys.exit(0 if ok else 1)
