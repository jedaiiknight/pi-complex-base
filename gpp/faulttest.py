#!/usr/bin/env python3
"""How small a fault can pass the checks? Faults planted at set rates, with gpp2 as built on this machine.

    python3 faulttest.py [--trials T] [--threads N]

About one minute with the default 60 trials a level and 2 threads; --trials 200 makes the 1,500 trials quoted
in README.md (about three minutes). Needs a C compiler and numpy.

The faults are planted by a build with -DGPP_FAULTS (never the build that computes):

 E1  The sample. GPP_FAULT=3 gives every prime p = 1 (mod 1009) a wrong sum over its multiples. Ranges of
     primes are sized to hold about 1, 10, 100, 300, 700, 1,500, 3,000 and 7,000 such primes. The share of runs
     that the checks as it goes stop (exit code 4) is set against the sampling formula: the chance that at
     least one of the c primes that a run checks, drawn from its N primes, is one of the F planted ones.
 E2  The misses. A run that is not stopped must end with sums far outside what rounding allows.
 E3  A fault that repeats. GPP_FAULT=4 makes one single prime wrong. Two whole runs at positions 10^9 and
     10^9 + 13 are made with that same fault and compared by gcompare.py; then the faulty first run is compared
     with a clean second run.

What is expected, and what was found on 30 December 2026: E1 follows the formula. In E3 the two faulty runs
AGREE, with wrong digits: the planted fault changes a sum over the multiples, which is the same at both
positions, so its error passes from one run to the other like a correct term. The faulty run against the clean
one is reported as a piece that disagrees. So this script shows a limit of the confirmation by two runs
(README.md, "How a result is confirmed"); its exit status is 0 when the checks behave as described there.
"""
import argparse
import concurrent.futures
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gfar  # noqa: E402
import tests  # noqa: E402

MOD = 1009                                      # GPP_FAULT=3 and 4 plant their faults at primes p = 1 (mod 1009)
LEVELS = (1, 10, 100, 300, 700, 1500, 3000, 7000)
N1 = 10 ** 12                                   # E1: positions n = N1 + 13 t ...
P1 = 10 ** 10                                   # ... and primes from here upwards (100 cofactors and fewer)
M128 = gfar.M128


def small_primes(limit):
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    for i in range(2, math.isqrt(limit) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(q) for q in np.flatnonzero(s)]


def planted(lo, hi, small):
    """Number of primes p in [lo, hi) with p = 1 (mod MOD): a sieve over the numbers 1 + MOD k."""
    k0, k1 = (lo - 1 + MOD - 1) // MOD, (hi - 2) // MOD
    if k1 < k0:
        return 0
    alive = np.ones(k1 - k0 + 1, dtype=bool)
    for q in small:
        if q * q >= hi:
            break
        if q != MOD:
            alive[((-pow(MOD, -1, q)) % q - k0) % q::q] = False
    return int(alive.sum())


def p_miss(n, f, c):
    """Chance that c primes drawn from n, without putting any back, hold none of f planted ones."""
    if f == 0:
        return 1.0
    if c > n - f:
        return 0.0
    return math.exp(math.lgamma(n - f + 1) - math.lgamma(n - f - c + 1) - math.lgamma(n + 1) + math.lgamma(n - c + 1))


def e1(faulty, trials, threads):
    jobs, cursor, t = [], P1, 0
    for target in LEVELS:
        for _ in range(trials if target < LEVELS[-1] else max(1, trials // 2)):
            width = int(target * (MOD - 1) * math.log(cursor))
            jobs.append((target, N1 + 13 * t, cursor, cursor + width))
            cursor += width
            t += 1
    small = small_primes(math.isqrt(cursor) + 2)

    def one(job):
        target, n, lo, hi = job
        k0, x0, _, _ = tests.run(faulty, lo, hi, 1, n=n)
        k1, x1, err, _ = tests.run(faulty, lo, hi, 1, {"GPP_FAULT": "3"}, n=n)
        row = dict(target=target, clean=k0, exit=k1, N=int(x0[11]), c=int(x0[15]), F=planted(lo, hi, small))
        row["pmiss"] = p_miss(row["N"], row["F"], row["c"])
        if k1 == 0:
            row["ratio"] = tests.apart(x1, x0) / (row["N"] * tests.UNITS)
            row["count"] = x1[11] == x0[11]
        elif k1 == 4:
            m = re.search(r"disagree at p = (\d+)", err)
            row["named"] = bool(m) and int(m.group(1)) % MOD == 1
        return row

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, threads)) as ex:
        rows = list(ex.map(one, jobs))
    print("    %d trials: positions %d + 13 t, primes from 10^10 to %.3g (%d down to %d cofactors a prime)"
          % (len(rows), N1, cursor, N1 // P1, N1 // cursor))
    print("    %14s %7s %10s %10s %7s" % ("planted primes", "trials", "predicted", "stopped", "z"))
    exp_all = obs_all = var_all = 0.0
    for target in LEVELS:
        rs = [r for r in rows if r["target"] == target]
        exp = sum(1 - r["pmiss"] for r in rs)
        var = sum(r["pmiss"] * (1 - r["pmiss"]) for r in rs)
        obs = sum(1 for r in rs if r["exit"] == 4)
        exp_all, obs_all, var_all = exp_all + exp, obs_all + obs, var_all + var
        print("    %14.1f %7d %9.1f%% %9.1f%% %7.2f" % (sum(r["F"] for r in rs) / len(rs), len(rs), 100 * exp / len(rs), 100 * obs / len(rs),
                                                     (obs - exp) / math.sqrt(var) if var > 0 else 0.0))
    z = (obs_all - exp_all) / math.sqrt(var_all) if var_all > 0 else 0.0
    odd = sum(1 for r in rows if r["clean"] != 0 or r["exit"] not in (0, 4))
    stops = [r for r in rows if r["exit"] == 4]
    named = sum(1 for r in stops if r.get("named"))
    share = sum(r["N"] for r in rows) / max(1, sum(r["c"] for r in rows))
    good1 = odd == 0 and named == len(stops) and abs(z) < 4
    detail1 = ("%.1f stops expected by the sampling formula, %d observed (z = %.2f); 1 prime in %.1f is checked; "
               "%d of %d stops name a planted prime; %d runs ended in another way" % (exp_all, obs_all, z, share, named, len(stops), odd))
    miss = [r for r in rows if r["exit"] == 0 and r["F"] > 0]
    good2 = all(r["ratio"] > 1000 and r["count"] for r in miss)
    detail2 = ("%d runs with planted primes were not stopped (up to %d planted primes in one of them); the sums of every one are off by at least "
               "%.2g times what rounding allows, and the count of primes is unchanged" % (len(miss), max(r["F"] for r in miss), min(r["ratio"] for r in miss))
               if miss else "no run with planted primes got through")
    return good1, detail1, good2, detail2


def whole(exe, n, state, like=None, fault=None):
    """One whole run with one thread through gfar.py's pieces. False if a piece stopped itself."""
    os.environ.pop("GPP_FAULT", None)
    if fault:
        os.environ["GPP_FAULT"] = str(fault)
    try:
        gfar.class_sums(exe, n, 1, state, like=like, quiet=True)
        return True
    except SystemExit:
        return False
    finally:
        os.environ.pop("GPP_FAULT", None)


def wrong_pieces(state, ref, n):
    a, b = gfar.read_state(state, n), gfar.read_state(ref, n)
    bad = 0
    for key, (sums, count, _) in b.items():
        d = max(min((x - y) % M128, (y - x) % M128) for x, y in zip(a[key][0], sums)) if key in a else M128
        bad += d > 2 * count * gfar.ERR_UNITS
    return bad


def compare(p, sa, sb):
    r = subprocess.run([sys.executable, os.path.join(HERE, "gcompare.py"), str(p), sa, str(p + 13), sb], capture_output=True, text=True)
    lines = r.stdout.strip().splitlines()
    digits = next((ln.split(":", 1)[1].strip() for ln in lines if ln.startswith("pi ")), "")
    return r.returncode, lines[-1] if lines else r.stderr.strip()[:200], digits, any(ln.startswith("PIECES THAT DISAGREE") for ln in lines)


def e3(fast, faulty):
    work = tempfile.mkdtemp(prefix="gpp_faulttest_")
    try:
        for shift in (0, 1000, 2000):               # another position if the sample happens to hold the wrong prime
            p = 10 ** 9 + shift
            n1, n2 = p - 1, p + 12
            s = {k: os.path.join(work, "%s_%d.state" % (k, shift)) for k in ("clean_a", "clean_b", "fault_a", "fault_b")}
            if not (whole(fast, n1, s["clean_a"]) and whole(fast, n2, s["clean_b"], like=n1)):
                return False, "a clean run stopped itself at position %d" % p
            if not (whole(faulty, n1, s["fault_a"], fault=4) and whole(faulty, n2, s["fault_b"], like=n1, fault=4)):
                print("    position %d: the sample held the planted prime and stopped a faulty run; trying another position" % p)
                continue
            wa, wb = wrong_pieces(s["fault_a"], s["clean_a"], n1), wrong_pieces(s["fault_b"], s["clean_b"], n2)
            if not (wa and wb):
                print("    position %d: the planted fault changed nothing; trying another position" % p)
                continue
            c0, last0, dig0, _ = compare(p, s["clean_a"], s["clean_b"])
            c1, last1, dig1, _ = compare(p, s["fault_a"], s["fault_b"])
            c2, last2, _, dis2 = compare(p, s["fault_a"], s["clean_b"])
            print("    position %d, one thread: %d piece(s) of each faulty run hold a wrong prime" % (p, wa))
            print("    clean with clean  : %s; pi from this position: %s" % (last0, dig0[:40]))
            print("    faulty with faulty: %s; pi from this position: %s" % (last1, dig1[:40]))
            print("    faulty with clean : %s%s" % (last2, "; a piece that disagrees is reported" if dis2 else ""))
            clean_ok = c0 == 0 and last0 == "RESULT: both runs agree"
            oneoff_caught = c2 != 0 and last2 == "RESULT: NOT CONFIRMED" and dis2
            repeat_passes = c1 == 0 and last1 == "RESULT: both runs agree" and dig1 != dig0
            detail = ("a wrong prime in one run only is %s; the same wrong prime in both runs %s"
                      % ("caught" if oneoff_caught else "NOT caught",
                         "passes the comparison with wrong digits, as README.md says it does" if repeat_passes else
                         "does not pass the comparison, which is not what README.md describes"))
            return clean_ok and oneoff_caught and repeat_passes, detail
        return False, "no position gave two faulty runs that finished with wrong sums"
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trials", type=int, default=60, help="trials for each level of E1 (half as many for the last level)")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    for k in ("GPP_FAULT", "GPP_FAULT_M", "GPP_CHECK"):
        os.environ.pop(k, None)
    os.environ["GPP_SFDEEP"] = "0"                  # no file of check points: these ranges do not need one
    results = []

    def verdict(name, good, detail):
        results.append(good)
        print("%s  %s: %s" % ("ok    " if good else "FAILED", name, detail), flush=True)

    fast = gfar.build(HERE)
    faulty = tests.cc("gpp2f", "gpp2.c", ["-DGPP_FAULTS"])
    print("builds: %s, %s" % tuple(tests.run(x, 2, 1001, 1, n=1000)[1][14] for x in (fast, faulty)), flush=True)
    good1, detail1, good2, detail2 = e1(faulty, max(2, a.trials), a.threads)
    verdict("E1 the sample", good1, detail1)
    verdict("E2 the misses", good2, detail2)
    good3, detail3 = e3(fast, faulty)
    verdict("E3 a fault that repeats", good3, detail3)
    print("RESULT: %s" % ("the checks behave as README.md describes" if all(results) else "something differs from what README.md describes"))
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
