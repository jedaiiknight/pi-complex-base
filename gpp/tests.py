#!/usr/bin/env python3
"""Tests of gpp2 as built on this machine, from the files in this folder alone.

    python3 tests.py [--threads T]

About two minutes with 2 threads. Needs a C compiler, and numpy for sfcheck.py.

 1. the self-test: six short ranges at position 10^13 against stored fingerprints (gselftest.py)
 2. a small file of check points (sfgen.c, up to 400,000 cofactors) and its test against the definition
    (sfcheck.py)
 3. primes below sqrt(n), n = 10^11 - 1: the routines that use the table and the faster loops, the plain
    routines (GPP_NOTAIL, GPP_NOPWM) and the build without floating point must give the same bits
 4. primes above sqrt(n): the checks must change nothing; without the file of check points, and with 1 and 3
    threads, the sums must agree within rounding (they are usually the same bits); and the build without
    floating point must agree within rounding
 5. faults put in on purpose, with a build that has -DGPP_FAULTS: each must stop the run with exit code 4,
    and without the checks each must run through with wrong sums
 6. one single wrong prime: the sample is expected to miss it, and the sums must be far outside rounding
    (a second run at a shifted position catches such a fault when it is a one-off; a fault that repeats in
    both runs passes the comparison: see README.md, "How a result is confirmed")
 7. two whole runs at positions 10^9 and 10^9 + 13 with gfar.py, compared by gcompare.py
"""
import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gfar  # noqa: E402

N = 10 ** 11 - 1
M128 = 1 << 128
UNITS = gfar.ERR_UNITS
FLAGS = (["-O3", "-march=native", "-mprefer-vector-width=512"], ["-O3", "-march=native"], ["-O3", "-mcpu=native"], ["-O3"])


def cc(out, src, extra=(), libs=("-lm", "-pthread")):
    exe = os.path.join(HERE, out)
    for flags in FLAGS:
        if subprocess.run([os.environ.get("CC", "cc")] + list(flags) + list(extra) + ["-o", exe, os.path.join(HERE, src)] + list(libs),
                          capture_output=True).returncode == 0:
            return exe
    sys.exit("could not compile " + src)


def run(exe, lo, hi, threads, env=None, n=N):
    e = dict(os.environ)
    e.update(env or {})
    t0 = time.time()
    r = subprocess.run([exe, str(n), str(threads), str(lo), str(hi)], capture_output=True, text=True, env=e)
    return r.returncode, r.stdout.split(), r.stderr.strip(), time.time() - t0


def apart(a, b):
    """Largest difference between the eight sums of two result lines, in units of 2^-128."""
    return max(min((int(x, 16) - int(y, 16)) % M128, (int(y, 16) - int(x, 16)) % M128) for x, y in zip(a[3:11], b[3:11]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    th = a.threads
    results = []

    def verdict(name, good, detail):
        results.append(good)
        print("%s  %s: %s" % ("ok    " if good else "FAILED", name, detail), flush=True)

    fast, exact = gfar.build(HERE), gfar.build(HERE, True)
    faulty = cc("gpp2f", "gpp2.c", ["-DGPP_FAULTS"])
    sfgen = cc("sfgen", "sfgen.c", libs=())
    tags = [run(x, 2, 1001, 1, n=1000)[1][14] for x in (fast, exact, faulty)]
    print("builds: %s, %s, %s" % tuple(tags), flush=True)

    # 1
    r = subprocess.run([sys.executable, os.path.join(HERE, "gselftest.py"), "--threads", str(th)], capture_output=True, text=True,
                       env=dict(os.environ, GPP_SFDEEP="0"))
    verdict("1 self-test", r.returncode == 0, r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr.strip()[:200])

    # 2
    work = tempfile.mkdtemp(prefix="gpp_tests_")
    table = os.path.join(work, "sf_test.bin")
    t0 = time.time()
    r1 = subprocess.run([sfgen, "4224", "400000", "4", table], capture_output=True, text=True)
    r2 = subprocess.run([sys.executable, os.path.join(HERE, "sfcheck.py"), table], capture_output=True, text=True)
    last = r2.stdout.strip().splitlines()[-1] if r2.stdout.strip() else r2.stderr.strip()[:200]
    verdict("2 table file", r1.returncode == 0 and r2.returncode == 0,
            "%d MB built and tested in %.0f s: %s" % (os.path.getsize(table) >> 20 if os.path.exists(table) else 0, time.time() - t0, last))
    T = {"GPP_SFDEEP": table}
    ladder, c = [4096], 4224                                # the check points: the last built-in one, then the file's
    while c <= 400000:
        ladder.append(c)
        c += c >> (5 if c < 65536 else 4)
    gsq = math.isqrt(N) + 1

    # 3
    same = diff = checks = 0
    for lo, hi in ((2, 60), (60, 700), (700, 1500), (9000, 9300), (20000, 20200), (70000, 70300), (150000, 150300), (300000, 300400)):
        c1, x, _, _ = run(fast, lo, hi, th, T)
        c2, y, _, _ = run(fast, lo, hi, th, dict(T, GPP_NOTAIL="1", GPP_NOPWM="1", GPP_CHECK="0"))
        c3, z, _, _ = run(exact, lo, hi, th)
        good = c1 == c2 == c3 == 0 and x[3:12] == y[3:12] == z[3:12]
        same += good
        diff += not good
        checks += int(x[15]) if len(x) > 15 else 0
    verdict("3 below sqrt(n)", diff == 0, "table and faster loops = plain routines = build without floating point: same %d, different %d (%d checks made)"
            % (same, diff, checks))

    # 4
    ranges = [(gsq + 60, gsq + 1800), (10 ** 6, 10 ** 6 + 30000), (10 ** 7, 10 ** 7 + 2 * 10 ** 5), (10 ** 8, 10 ** 8 + 2 * 10 ** 6),
              (10 ** 9, 10 ** 9 + 10 ** 7), (2 * 10 ** 10, 2 * 10 ** 10 + 2 * 10 ** 7), (6 * 10 ** 10, 6 * 10 ** 10 + 2 * 10 ** 7),
              (10 ** 11 - 2 * 10 ** 7, 10 ** 11)]
    bad = ident = total = primes = checks = 0
    worst = 0.0
    for lo, hi in ranges:
        c0, x, e0, _ = run(fast, lo, hi, th, T)
        if c0 or len(x) < 16:
            bad += 1
            print("        primes %d to %d: stopped: %s" % (lo, hi, e0[:200]))
            continue
        cnt = int(x[11])
        primes += cnt
        checks += int(x[15])
        c1, y, _, _ = run(fast, lo, hi, th, dict(T, GPP_CHECK="0"))
        if c1 or y[3:12] != x[3:12] or int(y[15]) != 0:
            bad += 1
            print("        primes %d to %d: the checks changed the sums" % (lo, hi))
        for what, env, t in (("without the file", {"GPP_SFDEEP": "0"}, th), ("1 thread", T, 1), ("3 threads", T, 3)):
            c2, y, _, _ = run(fast, lo, hi, t, env)
            d = apart(x, y) if c2 == 0 else M128
            total += 1
            ident += d == 0
            if c2 or y[11] != x[11] or d > 2 * UNITS * cnt:
                bad += 1
                print("        primes %d to %d: outside rounding (%s)" % (lo, hi, what))
        c3, z, _, _ = run(exact, lo, hi, th)
        d = apart(x, z) if c3 == 0 else M128
        worst = max(worst, d / ((UNITS + 1) * cnt))
        if c3 or z[11] != x[11] or d > (UNITS + 1) * cnt:
            bad += 1
            print("        primes %d to %d: outside rounding against the build without floating point" % (lo, hi))
    verdict("4 above sqrt(n)", bad == 0, "%s primes, %s checked; no file / 1 thread / 3 threads: identical in %d of %d, the rest within rounding; "
            "against the build without floating point at most %.2g of what rounding allows" % (format(primes, ","), format(checks, ","), ident, total, worst))

    # 5
    c1 = max(x for x in ladder if x <= 100000)
    c2 = max(x for x in ladder if x <= 280000)
    n2 = ladder[ladder.index(c2) + 1]
    tests = [("1", {"GPP_FAULT_M": "100"}, N // 101 + 1, N // 101 + 1 + 4 * 10 ** 6, "a wrong sign in the table entry for 100 cofactors"),
             ("1", {"GPP_FAULT_M": "4000"}, N // 4001 + 1, N // 4000 + 1, "a wrong sign in the table entry for 4,000 cofactors"),
             ("2", {"GPP_FAULT_M": "100000"}, N // (c1 + 301) + 1, N // c1 + 1, "a wrong sign in the check point at %s cofactors" % format(c1, ",")),
             ("2", {"GPP_FAULT_M": "280000"}, max(gsq + 1, N // n2 + 1), N // c2 + 1, "a wrong sign in the check point at %s cofactors" % format(c2, ",")),
             ("3", {"GPP_CHECK": "64"}, 10 ** 9, 10 ** 9 + 5 * 10 ** 7, "one prime in about a thousand off by one (one prime in 64 checked)"),
             ("5", {}, 300000, 300400, "the tails that small primes take from the table off by one"),
             ("6", {}, 2, 200, "the sums of the faster loops for prime powers off by one")]
    caught = 0
    for kind, extra, lo, hi, what in tests:
        env = dict(T, GPP_FAULT=kind, **extra)
        k1, _, err, t1 = run(faulty, lo, hi, th, env)
        k0, y, _, _ = run(faulty, lo, hi, th, dict(env, GPP_CHECK="0"))
        kc, z, _, _ = run(fast, lo, hi, th, T)
        wrong = k0 == 0 and kc == 0 and y[3:11] != z[3:11]
        hit = k1 == 4 and "disagree" in err
        caught += hit and wrong
        print("        %s: with the checks exit code %d after %.1f s; without them exit code %d and %s sums" % (what, k1, t1, k0, "wrong" if wrong else "THE RIGHT"))
    verdict("5 faults on purpose", caught == len(tests), "%d of %d stopped the run" % (caught, len(tests)))

    # 6
    lo, hi = 10 ** 9, 10 ** 9 + 2 * 10 ** 6
    k1, x, err, _ = run(faulty, lo, hi, 1, dict(T, GPP_FAULT="4"))
    kc, z, _, _ = run(fast, lo, hi, 1, T)
    if k1 == 0:
        d = apart(x, z)
        allow = int(z[11]) * UNITS
        verdict("6 one wrong prime", d > 1000 * allow, "among %s primes the sample (%s of them) missed it, as expected; the sums are off by %.2g times what rounding allows"
                % (format(int(z[11]), ","), x[15], d / allow))
    else:
        verdict("6 one wrong prime", k1 == 4, "the sample happened to hold it: the run stopped with exit code %d" % k1)

    # 7
    env = dict(os.environ, GPP_SFDEEP="0")
    sa, sb = os.path.join(work, "a.state"), os.path.join(work, "b.state")
    p = 10 ** 9
    ra = subprocess.run([sys.executable, os.path.join(HERE, "gfar.py"), str(p), "--threads", str(th), "--state", sa, "--sums-only"], capture_output=True, text=True, env=env)
    rb = subprocess.run([sys.executable, os.path.join(HERE, "gfar.py"), str(p + 13), "--like", str(p), "--threads", str(th), "--state", sb, "--sums-only"],
                        capture_output=True, text=True, env=env)
    rc = subprocess.run([sys.executable, os.path.join(HERE, "gcompare.py"), str(p), sa, str(p + 13), sb], capture_output=True, text=True, env=env)
    lines = rc.stdout.strip().splitlines()
    good = ra.returncode == rb.returncode == rc.returncode == 0 and lines[-1] == "RESULT: both runs agree" and "both runs" in lines[-2]
    verdict("7 a pair of runs", good, " / ".join(lines[-2:]) if len(lines) > 1 else rc.stderr.strip()[:200])
    for line in lines:
        if line.startswith("pi "):
            print("        " + " ".join(line.split()))
    shutil.rmtree(work, ignore_errors=True)
    print("RESULT: %s" % ("all %d tests passed" % len(results) if all(results) else "%d of %d tests FAILED" % (results.count(False), len(results))))
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
