#!/usr/bin/env python3
"""
pi_bench: a speed benchmark and hardware check built on the far-digit program for pi in base -2+i.

It compiles gbbp4.c, checks the fast code against the slow reference routine on three short ranges,
then recomputes pieces of the sum for position 10^12 and compares each one with the sum published in
results/pi_1e12_run1_sums.txt. A piece is 2,000,000,000 terms. One wrong term anywhere in a piece
changes its sum by at least 10^-12, so a faulty processor or memory chip shows up as a mismatch.

Usage
  python3 pi_bench.py                 one fixed piece, the same on every machine, for comparing speeds
  python3 pi_bench.py --pieces 5      the fixed piece, then four random ones
  python3 pi_bench.py --minutes 30    keep testing random pieces for 30 minutes (a burn-in test)
  python3 pi_bench.py --threads 4     use 4 threads (default: all processors)

Needs Python 3 and a C compiler (gcc or clang). No Python packages.
Exit code 0 if every check passed, 1 otherwise.
"""
import argparse
import os
import platform
import random
import subprocess
import sys
import time

M128 = 1 << 128
D = 999_999_999_999                       # position 10^12: the published run
FIXED_PIECE = 500_000_000_001             # first term of the piece every machine runs first
TOLERANCE = 1e-20                         # builds differ by rounding near 1e-27; one wrong term is 1e-12 or more


def build(here):
    exe = os.path.join(here, "gbbp4")
    src = os.path.join(here, "gbbp4.c")
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        cc = os.environ.get("CC", "cc")
        for flags in (["-O3", "-march=native"], ["-O3", "-mcpu=native"], ["-O3"]):
            if subprocess.run([cc] + flags + ["-pthread", "-o", exe, src, "-lm"], capture_output=True).returncode == 0:
                break
        else:
            sys.exit("could not compile gbbp4.c: is a C compiler (gcc or clang) installed?")
    return exe


def run(exe, threads, lo, hi, ref=False):
    t0 = time.perf_counter()
    out = subprocess.run([exe, str(D), "2", str(threads), "pi", str(lo), str(hi)] + (["ref"] if ref else []),
                         capture_output=True, text=True, check=True).stdout.split()
    return [int(v, 16) for v in out[5:9]], out[10], time.perf_counter() - t0


def dist(a, b):
    return max(min((u - v) % M128, (v - u) % M128) for u, v in zip(a, b)) / M128


def cpu_name():
    try:
        if sys.platform == "darwin":
            return subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
        for line in open("/proc/cpuinfo"):
            if line.lower().startswith(("model name", "hardware")):
                return line.split(":", 1)[1].strip()
    except Exception:
        pass
    return platform.processor() or platform.machine()


def published(here):
    rows = {}
    for line in open(os.path.join(here, "results", "pi_1e12_run1_sums.txt")):
        f = line.split()
        if len(f) >= 10 and f[0] == str(D) and f[2] == "pi":
            rows[int(f[3])] = (int(f[4]), [int(v, 16) for v in f[5:9]])
    return rows


def main():
    ap = argparse.ArgumentParser(description="Speed benchmark and hardware check (pi in base -2+i).")
    ap.add_argument("--pieces", type=int, default=1, help="number of pieces to test (default 1)")
    ap.add_argument("--minutes", type=float, default=0, help="keep testing random pieces for this many minutes")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--seed", type=int, default=None, help="seed for the choice of random pieces")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    exe = build(here)
    rows = published(here)
    rng = random.Random(a.seed)

    print("pi_bench: speed benchmark and hardware check (pi in base -2+i)")
    print("processor: %s; %d threads used" % (cpu_name(), a.threads))
    ok = True

    worst = 0.0
    for lo in (1, D // 2, D - 200_001):                   # fast code against the slow routine, 100,000 terms each
        fast, tag, _ = run(exe, a.threads, lo, lo + 100_000)
        slow, _, _ = run(exe, a.threads, lo, lo + 100_000, ref=True)
        worst = max(worst, dist(fast, slow))
    good = worst < 1e-25
    ok = ok and good
    print("program build: %s" % tag)
    print("self-test against the slow reference routine: %s (largest difference %.1e)" % ("passed" if good else "FAILED", worst))

    speeds, n, t_end = [], 0, time.time() + 60 * a.minutes
    while n < a.pieces or time.time() < t_end:
        lo = FIXED_PIECE if n == 0 else rng.choice(sorted(rows))
        hi, want = rows[lo]
        got, _, secs = run(exe, a.threads, lo, hi)
        diff = dist(got, want)
        good = diff < TOLERANCE
        ok = ok and good
        speed = (hi - lo) / secs / 1e6
        speeds.append(speed)
        n += 1
        print("piece %d: terms %s to %s: %.1f s, %.0f million terms per second, %s (difference %.1e)"
              % (n, format(lo, ","), format(hi - 1, ","), secs, speed,
                 "matches the published sum" if good else "DOES NOT MATCH the published sum", diff), flush=True)

    speeds.sort()
    print("RESULT: %s. %.0f million terms per second on %d threads (%s); %d piece%s tested."
          % ("PASS" if ok else "FAIL", speeds[len(speeds) // 2], a.threads, tag, n, "" if n == 1 else "s"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
