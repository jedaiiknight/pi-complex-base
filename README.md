# Digits of π in the complex base −2 + i

**David Layton** · first published 28 December 2026

π has a BBP-type series in the single Gaussian-integer base β = −2 + i:

```math
\pi = \sum_{k \ge 1} \frac{c_k}{k\,\beta^{k}}, \qquad (c_1, c_2, c_3, c_4) = (-6+2i,\; -4i,\; 6+2i,\; 0), \quad c_{k+4} = c_k, \qquad \beta = -2 + i
```

It follows from (1 + 1/β)(1 + i/β) = −i (1 − i/β)², which is arctan(1/2) + arctan(1/3) = π/4 with the moduli cancelling.

Base −2 + i with the digits 0 to 4 is a canonical number system (Kátai and Szabó, 1975). So the BBP method, carried out in the Gaussian integers, gives the digits of π in that base at a far position without computing the earlier ones.

This repository holds the programs, the saved sums of the far runs, and a write-up with the proof, the checks and the related work: [WRITEUP.md](WRITEUP.md).

## Results

| Position | Digits from that position | Confirmed by |
| --- | --- | --- |
| 10,000,000 | 011210032142423440423004 | run started one position earlier |
| 1,000,000,000 | 431324421314242212022104 | run started one position earlier |
| 10,000,000,000 | 200323100132422333444134 | run started one position earlier |
| 100,000,000,000 | 140412020204434204111140 | run started 13 positions later, different program |
| 1,000,000,000,000 | 012111041433322320044002 | run started 13 positions later on two machines, compared piece by piece |
| 10,000,000,000,000 | 311143321042203123343213 | run started 13 positions later on two machines, compared piece by piece |

The expansion begins 4.33043222224133123311233324222…

## Status

- **Not known to be new.** The closest work found is Zudilin's 2024 note [A BBP-style computation for π in base 5](https://arxiv.org/abs/2409.10097), which has a single-base series for 2 log 2 + iπ in powers of 1/(1 − 2i). A literature search found neither this logarithm-free series for π nor digit extraction in a Gaussian-integer base, but that does not establish novelty.
- **Not expert-checked.** The write-up argues that this series is the only one of its kind in base −2 + i for every period up to 1,000. That argument has not been checked by an expert. A separate note, `UNIQUENESS.md`, gives a proof for every period; no expert has checked it either.
- **No ordinary digits.** None of this gives base-5 or decimal digits of π. The write-up explains why.
- **Base 10: a claim, not a result.** `BASE10.md` argues that π has no formula of this kind (BBP type, degree 1) in any power-of-ten base, with any period. Its first four theorems were checked case by case; its general theorem was found on 29 December 2026 and no expert has read it. An independent check by a second AI instance the same day found no error in the proofs and seven small slips, which are corrected. That is not an expert's reading.
- **Whole-digit steps, every base: a short claimed theorem.** `WHOLE_STEPS.md` argues that with whole-digit steps no base from 3 up has a formula of this kind for π, or for π times any algebraic number. The proof is half a page and uses the tool of the 2004 paper of Borwein, Galway and Borwein. It is unreviewed and may well be known.

Corrections and pointers to earlier work are welcome: please open an issue.

## Files

| File | What it does |
| --- | --- |
| `WRITEUP.md` | The formulas, the proof, the method, every check, related work and open questions. |
| `UNIQUENESS.md` | Unreviewed note: a proof that the formula for π is the only one of its kind in base −2 + i, for numerators of any period. |
| `ERROR_BOUNDS.md` | Unreviewed note: why the printed digits are right. Error bounds for the programs, including the faster ones in `gpp/`. |
| `PRIOR_WORK.md` | Unreviewed note: the earlier work that was found, what is new here and what is not. |
| `BASE10.md` | Unreviewed note: why π has no BBP-type formula of degree 1 in base 10 with period up to 100, and a claimed proof for every period. |
| `base10_check.py` | Computer checks for `BASE10.md` (needs sympy, mpmath and numpy; a minute or two). |
| `WHOLE_STEPS.md` | Unreviewed note: with whole-digit steps, no base from 3 up has a BBP-type formula of degree 1 for π or for an algebraic multiple of π. |
| `relation_search.py` | Search by lattice reduction for relations among the logarithms behind such formulas, in any base. The check quoted in `WHOLE_STEPS.md` and at the end of `BASE10.md` (needs python-flint, mpmath and numpy). |
| `uniqueness_check.py` | Computer checks for `UNIQUENESS.md`. |
| `complex_base_far.py` | Driver for far positions. Compiles the C program, splits the sum into pieces, keeps a state file so a run can resume, prints the digits. |
| `gbbp4.c` | The fast program for base −2 + i. Three builds from one file: AVX-512 IFMA; ARM (Apple silicon) in double precision with fused multiply-adds; any other 64-bit machine. Includes a slow reference routine (`ref`). |
| `gbbp3.c` | The program for base −3 + i, and an older path for base −2 + i. |
| `gpp/` | Unreviewed: the faster program `gpp2.c`, which needs one long power for every prime power instead of one for every term, with its drivers, table builder, checker and tests. Position 10^13 took it 46 minutes on a Mac mini (M4, 10 threads), where `gbbp4.c` took 10 h 48 min. See [gpp/README.md](gpp/README.md). |
| `compare_runs.py` | Compares two runs at shifted positions piece by piece. |
| `pi_bench.py` | Speed benchmark and hardware check: recomputes published pieces and compares the sums. |
| `complex_base_pi_check.py`, `gbbp.c` | The original checks of the formulas and of the extraction at positions below 2^30. |
| `complex_base_digit_stats.py` | Digit statistics for a related constant in base −3 + i. |
| `results/pi_1e13_run1_sums.txt` | Sums of the run for position 10,000,000,000,000 (an Apple-silicon Mac), in groups of twenty pieces of 10^10 terms. |
| `results/pi_1e13_run2_sums.txt` | Sums of the run for position 10,000,000,000,013: single pieces from the cloud machine below k = 4,200,000,000,001, groups of twenty pieces from the Mac above. |
| `results/pi_1e12_run1_sums.txt` | Per-piece sums of the run for position 1,000,000,000,000. |
| `results/pi_1e12_run2_sums.txt` | Sums of the run for position 1,000,000,000,013: single pieces from the cloud machine below k = 466,000,000,001, groups of ten pieces from a Mac above. |
| `results/pi_1e11_run1_sums.txt`, `results/pi_1e11_run2_sums.txt` | The same for positions 100,000,000,000 and 100,000,000,013. |

## How to run

Needs Python 3 with mpmath and a C compiler (gcc or clang).

```
python3 complex_base_far.py 1000000000 --spot 20
python3 complex_base_far.py 1000000000013 --state run2.state
python3 compare_runs.py results/pi_1e12_run1_sums.txt 1000000000000 results/pi_1e12_run2_sums.txt 1000000000013
python3 compare_runs.py results/pi_1e13_run1_sums.txt 10000000000000 results/pi_1e13_run2_sums.txt 10000000000013
```

The first line takes a few seconds and prints the digits from position 1,000,000,000 with a spot check. The second is a full run at 10^12, about 2 hours on two cores with AVX-512 IFMA; it can be stopped and restarted. The third and fourth repeat the piece-by-piece confirmation of the 10^12 and 10^13 results from the saved sums; each takes a second.

Positions must be below 2^44 for the fast program.

The faster program in `gpp/` has its own instructions and tests: [gpp/README.md](gpp/README.md). It takes positions below 2^47.

## Benchmark and hardware check

```
python3 pi_bench.py
```

This compiles the program, checks the fast code against the slow reference routine, then recomputes one piece of the 10^12 run (2,000,000,000 terms) and compares it with the published sum. It prints the speed in million terms per second and PASS or FAIL. One wrong term changes a piece's sum by at least 10^-12, so a faulty processor or memory chip shows up as a mismatch.

`python3 pi_bench.py --minutes 30` keeps testing random pieces for half an hour, as a burn-in test. `--threads N` sets the number of threads. It needs Python 3 and a C compiler, and no Python packages. The first piece is the same on every machine, so speeds can be compared.

## Credit

By David Layton. The mathematics, code and computations were produced by Claude, an AI model made by Anthropic, under his direction.

## License

MIT. See [LICENSE](LICENSE).
