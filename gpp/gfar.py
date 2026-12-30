#!/usr/bin/env python3
"""Far digits of pi, log 2, log 5 and 2 arctan(1/2) in the complex base -2 + i, all from one run of gpp2.

    python3 gfar.py POSITION [--threads T] [--state FILE] [--like POSITION] [--exact] [--sums-only]

For each constant it prints the digits from POSITION on that are certain, given the program's error bound
(certified_reader.py). gpp2 adds up, over the prime powers q up to POSITION - 1, the parts of the four class sums
    G_r = sum over k = r mod 4 of beta^(n-k) / k        (n = POSITION - 1, beta = -2 + i, modulo Z[i]);
every series sum c_(k mod 4) / (k beta^k) is a combination of them, so one run serves all four constants.
The primes are cut into pieces; each finished piece is appended to the state file, so a run can be stopped
(kill it, or create the file STATE.stop to stop after the current piece) and resumed. --like P takes the cuts from position P, so that two runs can be compared piece by piece
(gcompare.py). --exact uses the build without floating point (slower; same pieces).
"""
import argparse
import os
import subprocess
import sys
import time
from fractions import Fraction
from math import isqrt, log

M128 = 1 << 128
CONSTANTS = {                                   # numerators c_k for k mod 4 = 0, 1, 2, 3
    "pi": [(0, 0), (-6, 2), (0, -4), (6, 2)],
    "log 2": [(0, 0), (-1, 1), (2, 0), (-1, -1)],
    "log 5": [(1, 0), (-3, 2), (1, 0), (-3, -2)],
    "2 arctan(1/2)": [(0, 1), (-2, 1), (0, 1), (2, 1)],
}
ERR_UNITS = 2340                                # bound on the error of one fraction x/p, in units of 2^-128
C_PRIME, C_STEP = 100.0, 3.0                    # rough cost of one prime and of one cofactor step (for the cuts only)


def build(here, exact=False):
    exe = os.path.join(here, "gpp2x" if exact else "gpp2")
    src = os.path.join(here, "gpp2.c")
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        cc = os.environ.get("CC", "cc")
        extra = ["-DGPP_NOFP"] if exact else []
        for flags in (["-O3", "-march=native", "-mprefer-vector-width=512"], ["-O3", "-march=native"],
                      ["-O3", "-mcpu=native"], ["-O3"]):
            if subprocess.run([cc] + flags + extra + ["-o", exe, src, "-lm", "-pthread"], capture_output=True).returncode == 0:
                break
        else:
            sys.exit("could not compile gpp2.c")
    return exe


def cuts(n, like=None, target=2e11):
    """Boundaries of the pieces: ranges of primes [c0, c1), [c1, c2), ... that cover 2 .. n."""
    m = like if like else n
    ref = m if m < 10**9 else (m + 500_000) // 1_000_000 * 1_000_000
    s = isqrt(ref) + 1
    out = [2] + [max(3, int(s * f)) for f in (0.2, 0.35, 0.5, 0.65, 0.8, 0.9)] + [s]
    p, acc, top = float(s), 0.0, ref + 1
    while p < top:
        q = min(float(top), p * (1 + 1 / 256) + 1)
        dens = (C_PRIME + C_STEP * ref / p) / log(p)
        w = dens * (q - p)
        while acc + w >= target:
            p += (target - acc) / dens
            out.append(int(p))
            w, acc = dens * (q - p), 0.0
        acc += w
        p = q
    out = sorted(set(c for c in out if 2 <= c <= ref - (ref // 4096 + 2)))   # no sliver at the top
    if not out or out[0] != 2:
        out = [2] + out
    return out + [n + 1]


def tail(tab, d, terms=220):
    """sum over k > d of c_k beta^(d-k) / k, each part rounded down to 60 decimals.
    Exact arithmetic; the terms left out are below 5^-110."""
    tx, ty = Fraction(0), Fraction(0)
    px, py, pw = 1, 0, 1                                    # beta^-j = conj(beta)^j / 5^j
    for k in range(d + 1, d + terms + 1):
        px, py, pw = -2 * px + py, -px - 2 * py, pw * 5     # times conj(beta) = -2 - i
        cx, cy = tab[k & 3]
        tx += Fraction(cx * px - cy * py, pw * k)
        ty += Fraction(cx * py + cy * px, pw * k)
    sc = 10 ** 60
    return Fraction((tx * sc) // 1, sc), Fraction((ty * sc) // 1, sc)


def read_state(state, n):
    done = {}
    if os.path.exists(state):
        for line in open(state):
            f = line.split()
            if len(f) >= 15 and int(f[0]) == n:
                done[(int(f[1]), int(f[2]))] = ([int(v, 16) for v in f[3:11]], int(f[11]), float(f[13]))
    return done


def tiling(done, n):
    """The pieces of a finished run in order; None if they do not cover the primes 2 .. n exactly once."""
    keys = sorted(done)
    if not keys or keys[0][0] != 2 or keys[-1][1] != n + 1 or any(a[1] != b[0] for a, b in zip(keys, keys[1:])):
        return None
    return keys


def class_sums(exe, n, threads, state, like=None, quiet=False):
    """The eight sums (G_0 .. G_3, real and imaginary parts, as integers mod 2^128), the number of prime powers
    and the computing time, piece by piece, resuming from the state file."""
    done = read_state(state, n)
    keys = tiling(done, n)
    if keys:                                    # a finished run (perhaps cut on another machine): just add it up
        c = [k[0] for k in keys] + [n + 1]
    else:
        c = cuts(n, like)
    total, count, secs, t0 = [0] * 8, 0, 0.0, time.time()
    for i in range(len(c) - 1):
        key = (c[i], c[i + 1])
        if key not in done:
            if os.path.exists(state + ".stop"):             # touch this file to stop a run after the current piece
                sys.exit("stopped: %s exists (%d of %d pieces done)" % (state + ".stop", len(done), len(c) - 1))
            r = subprocess.run([exe, str(n), str(threads), str(key[0]), str(key[1])], capture_output=True, text=True)
            if r.returncode:                                # 4: the program's own check as it goes found a disagreement
                sys.exit("piece %d of %d (primes %d to %d) stopped with exit code %d: %s"
                         % (i + 1, len(c) - 1, key[0], key[1], r.returncode, r.stderr.strip()))
            out = r.stdout
            with open(state, "a") as fh:
                fh.write(out)
            f = out.split()
            done[key] = ([int(v, 16) for v in f[3:11]], int(f[11]), float(f[13]))
            if not quiet:
                print("   piece %d of %d done, %.0f s this session" % (i + 1, len(c) - 1, time.time() - t0), flush=True)
        sums, cnt, s = done[key]
        total = [(a + b) % M128 for a, b in zip(total, sums)]
        count += cnt
        secs += s
    return total, count, secs


def point(total, tab, n):
    """beta^n * (the constant) modulo Z[i]: the combination of the class sums plus the terms k > n."""
    hx = sum(tab[r][0] * total[2 * r] - tab[r][1] * total[2 * r + 1] for r in range(4)) % M128
    hy = sum(tab[r][1] * total[2 * r] + tab[r][0] * total[2 * r + 1] for r in range(4)) % M128
    tx, ty = tail(tab, n)
    return (Fraction(hx, M128) + tx) % 1, (Fraction(hy, M128) + ty) % 1


def radius(tab, count):
    """Error radius of the point: every fraction of every prime power is off by at most ERR_UNITS / 2^128."""
    w = sum(abs(a) + abs(b) for a, b in tab)
    return Fraction(3 * w * count * ERR_UNITS, 2 * M128) + Fraction(3, 10 ** 60)


def digits(total, count, n):
    """name -> (certified digits from position n + 1 on, error radius)."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # certified_reader.py lies beside this file
    from certified_reader import certified_digits
    res = {}
    for name, tab in CONSTANTS.items():
        x, y = point(total, tab, n)
        eps = radius(tab, count)
        res[name] = (certified_digits(x, y, eps)[0], eps)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("position", type=int)
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--state", default=None)
    ap.add_argument("--like", type=int, default=None)
    ap.add_argument("--exact", action="store_true")
    ap.add_argument("--sums-only", action="store_true", help="compute and save the pieces, do not read digits")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    n = a.position - 1
    state = a.state or os.path.join(here, "gfar_%d.state" % a.position)
    exe = build(here, a.exact)
    total, count, secs = class_sums(exe, n, a.threads, state, a.like - 1 if a.like else None)
    print("position %s in base -2+i: %s prime powers, computing time %.0f s with %d threads"
          % (format(a.position, ","), format(count, ","), secs, a.threads))
    if not a.exact:                                     # builds from fp-j on count their own checks in a 16th field
        rows = [f for f in (line.split() for line in open(state)) if len(f) >= 15 and int(f[0]) == n]
        chk = [int(f[15]) if len(f) >= 16 else 0 for f in rows]
        print("checks against exact arithmetic made on the way: %s, in %d of %d pieces"
              % (format(sum(chk), ","), sum(c > 0 for c in chk), len(rows)))
    if a.sums_only:
        sys.exit(0)
    for name, (ds, eps) in digits(total, count, n).items():
        print("%-14s digits from position %s: %s   (%d certain)" % (name, format(a.position, ","), "".join(map(str, ds)), len(ds)))
