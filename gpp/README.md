# gpp2: the prime-power program for far digits of π in base −2 + i

**Unreviewed.** These programs were written and tested between 28 and 30 December 2026 and have not been read
by anyone else. The mathematics, code and computations were produced by Claude, an AI model made by Anthropic,
under David Layton's direction.

The term-by-term program in the main folder (`gbbp4.c`) does one modular power for every term of the series.
`gpp2` splits 1/k over the prime powers that divide k, so that it needs one long power for every prime power
instead. That idea is not ours: it is Robert Smith's and Prajay Basu's method (2026) for binary BBP-type series
(see [PRIOR_WORK.md](../PRIOR_WORK.md)). This folder carries it to the Gaussian integers, where the Frobenius map
takes the place of their Euler-criterion step, and adds the pieces described below. Nothing here has been
checked against the literature beyond what PRIOR_WORK.md records, so none of it is claimed to be new.

One sweep gives four sums, from which the digits of any series Σ c(k mod 4) / (k βᵏ) with Gaussian-integer
numerators follow; π is one of them.

## Files

| File | What it does |
| --- | --- |
| `gpp2.c` | The program. Usage: `gpp2 n [threads [p_lo p_hi]]`. Prints the eight 128-bit sums for the primes in a range, the number of prime powers, and the number of checks it made on the way. `-DGPP_NOFP` builds the version in whole-number arithmetic only. |
| `kgen_pow.h`, `kgen.py` | The power loops (`kgen_pow.h` must lie beside `gpp2.c` when it is compiled) and the small generator that writes them and checks their value ranges: `python3 kgen.py > kgen_pow.h`. |
| `sfgen.c` | Builds the file of check points of the shared fractions (below). |
| `sfcheck.py` | Tests such a file against the definition, with separate arithmetic (needs numpy). |
| `gfar.py` | Driver: compiles `gpp2.c`, cuts a run into pieces, keeps a state file so that a run can stop and resume, reads the digits with a certified error radius. |
| `certified_reader.py` | The digit reader: the digits that every point within the error radius shares. |
| `gcompare.py` | Compares two runs at positions P and P + s piece by piece and digit by digit. |
| `runpair.sh` | Runs such a pair from start to finish; can be interrupted and started again. |
| `gselftest.py` | Six short ranges at position 10^13 against stored fingerprints (well under a minute). |
| `tests.py` | All the tests that need only this folder (about two minutes): see its heading. |
| `faulttest.py` | Plants faults at set rates (about one minute; `--trials 200` for the 1,500 trials quoted below): how often the sample stops a run, and what a pair of runs cannot see. |

## How to run it

```
python3 gselftest.py                      # compiles gpp2 and tries it
python3 tests.py                          # the full tests
python3 faulttest.py                      # faults planted on purpose: what the checks catch and what they miss
cc -O3 -o sfgen sfgen.c
./sfgen 4224 3300000 4 sf_deep.bin        # check points for positions up to about 10^13: 209 MB, 16 to 25 minutes
python3 sfcheck.py sf_deep.bin            # test the file against the definition
GPP_SFDEEP=sf_deep.bin python3 gfar.py 10000000000000 --threads 8 --state run.state
bash runpair.sh 10000000000000 8 sf_deep.bin        # or: a checked pair at 10^13 and 10^13 + 13
```

The file of check points is not in the repository (it is too large). `sfgen` wrote the same bytes on both
machines it was run on (Intel with gcc 13, Apple silicon with gcc 11; sha256 3b8121f7b59d03d5… for the command
above). Without the file the program still works; primes just above √n then take much longer. The file helps
up to √n of the position: this one reaches 3.25 million cofactors, enough for 10^13, and beyond its last check
point the program goes on step by step.

Needs a 64-bit little-endian machine and a compiler with `__int128` and fused multiply-add (gcc or clang).
The power loops have forms for AVX-512 and for ARM NEON and a portable one. Positions up to 2^47
(about 1.4 × 10^14).

## What is in the program

- **Primes above √n** go 64 at a time through double-precision arithmetic in which every product is reduced
  exactly (two fused multiply-adds per product); only the last step, the 128-bit fraction x/p, is rounded, and
  its error is bounded ([ERROR_BOUNDS.md](../ERROR_BOUNDS.md)).
- **Shared fractions.** For a prime p with M = ⌊n/p⌋ multiples up to n, the sum over those multiples is, modulo
  p, the reduction of a fixed Gaussian fraction that depends on M alone, not on n or p. The program keeps a
  table of these fractions for every M up to 4,096 and check points beyond; `sfgen` extends the check points
  to √n. A prime then costs one power and one table reduction instead of M steps.
- **Primes below √n and prime powers** use whole-number arithmetic throughout: a closed form for the whole
  blocks of p multiples, the table again for the rest, and Montgomery loops for prime powers.
- **A packed sieve** finds the primes.
- **Checks as it goes.** While it runs, the program computes a sample a second time with the plain
  whole-number routines: one prime in about 1,024 above √n, every table entry the first time a thread uses it,
  one table tail in 256 and one prime power in 64. If the two ways disagree it stops with exit code 4.

## How a result is confirmed

Two runs at positions P and P + 13, each with the checks on (`runpair.sh`), compared by `gcompare.py`: every
piece of the second run must equal β¹³ times the same piece of the first plus the thirteen new terms, within
rounding, and the digits must agree where they overlap. The two runs check each other's powers, and they catch
a one-off fault: one that does not repeat in the other run, such as a fault of the machine, even if it hits a
single prime. They cannot check each other's sums over the multiples, because those are the same in both runs:
a fault of the program in such a sum repeats in the second run and passes the comparison. That is what the
checks as it goes and `sfcheck.py` are for. The number of prime powers found must equal the known count. For a
new version of the program, one run with `gfar.py --exact` (whole-number arithmetic for every prime, several
times slower) is the stronger test, and the only one that tests every sum.

What the checks do not find: a fault in a single prime that is not in the sample, unless it is a one-off, which
the second run finds; and anything that is wrong in the plain whole-number routines themselves, which are the
reference. Those were compared with exact rational arithmetic and with the term-by-term program at smaller
positions ([ERROR_BOUNDS.md](../ERROR_BOUNDS.md), section 7), and `gselftest.py`'s fingerprints come from them.

How small a fault the sample can miss was measured on 30 December 2026 by `faulttest.py --trials 200`, with
the build that plants faults (`-DGPP_FAULTS`). In 1,500 trial runs with about 1 to 7,000 wrong primes planted, the share of runs that the
sample stopped followed the sampling formula: 51% with about 700 wrong primes, 95% with about 3,000 and every
run with about 7,000. One wrong prime planted in both runs of a pair at position 10^9 passed everything: both
runs finished, `gcompare.py` printed "both runs agree", and the digits were wrong. The same fault in one run
only was reported as a piece that disagrees. So a fault of the program in the sums that touches F primes
passes a pair with probability about (1 − 1/1024)^(2F): 50% near F = 355 and 5% near F = 1,530. The result at
10^13 below does not rest on the sample, because a whole run in exact arithmetic was compared with it piece by
piece.

## What was run (30 December 2026, a Mac mini with an M4 chip)

Two whole runs with this very file (`gpp2.c`, sha256 aa4bab06902c…), both with the checks on:

| Position | Threads | Seconds inside the program | Checks made on the way |
| --- | --- | --- | --- |
| 10^13 | 10 | 2,736 | 337,983,477 |
| 10^13 + 13 | 8 | 3,178 | 337,981,417 |

No check disagreed. `gcompare.py` on the two: all 285 pieces agree, the largest difference being 0.002 of what
rounding allows, and the digits agree where they overlap. Both runs counted 346,065,767,406 prime powers: the
346,065,536,839 primes below 10^13 plus 230,567 higher prime powers. The digits of π from position 10^13 are
those in the main README.

The run at 10^13 + 13 was also compared piece by piece with a run in whole-number arithmetic by the first
version of this program (26,243 s on 8 threads): 7 pieces identical, 278 within rounding, none outside, the
largest difference 0.0036 of the allowance.

A trial at position 10^14 on the same day: in six ranges below √n the sums equal those of the whole-number
build of this file on two machines, and above √n 113,076 of 7,222,195 primes in 14 ranges were computed a second
time in exact arithmetic, all in agreement. No whole run at 10^14 has finished yet.

For comparison, the term-by-term program in the main folder took 10 h 48 min for position 10^13 on the same
Mac with 10 threads.

## Switches (environment)

| Variable | Effect |
| --- | --- |
| `GPP_SFDEEP=file` | The file of check points (default: `sf_deep.bin` in the working folder if it is there; `0`: none). |
| `GPP_CHECK=k` | Check one prime in k above √n (default 1,024). `0`: no checks at all. |
| `GPP_NOSF=1`, `GPP_NOPAD=1`, `GPP_NOCF=1`, `GPP_NOTAIL=1`, `GPP_NOPWM=1`, `GPP_NOPACK=1` | Turn off, in this order: the shared fractions; the filling of a chunk's last batch; the closed form below √n; the table for small primes; the faster loops for prime powers; the packed sieve. For tests: the results must agree. |
| `GPP_STATS=1` | Print a line of counts on stderr. |
| `GPP_WSEG`, `GPP_WQS`, `GPP_WBLK`, `GPP_WQM` | Sizes used by the packed sieve (defaults 18, 8192, 24, 262144). Other values were not faster in our tests. |
| `GPP_WIDE=1` | Use the loops for positions from 2^44 up at any position. For tests. |
| `GPP_SFLO`, `GPP_SFMAX`, `GPP_SFCK` | Move the limits of the built-in table of shared fractions. For tests: the results must agree. |

A build with `-DGPP_FAULTS` can make its fast arithmetic wrong on purpose (`GPP_FAULT`, see `gpp2.c`); it is
for `tests.py` only.

## What is missing

- A written account of the later additions (shared fractions, the table file, the checks). ERROR_BOUNDS.md
  covers the first version of this program: the additions change how the exact residues are found, not the
  rounding step, and they are tested here rather than proven there.
- A review by someone else.
