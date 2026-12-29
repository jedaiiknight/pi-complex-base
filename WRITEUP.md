# Digit extraction for pi in the complex base −2 + i

28 December 2026 · David Layton, with Claude (an AI model made by Anthropic)

## Summary

π has a BBP-type series in the single Gaussian-integer base β = −2 + i, with Gaussian-integer numerators of period 4. Base −2 + i is a canonical number system with the digits 0 to 4, so the digits of π in that base can be computed at a far position without computing the earlier ones. The digit at position 10,000,000,000,000 after the radix point is 3, confirmed by a second run started 13 positions later on two different machines.

Two related constants have series of the same kind. One is −½ log 2 − iπ/4 in base −2 + i, which is close to a series already in Zudilin’s 2024 note. The other is log(5√2/9) − iπ/4 in base −3 + i, which uses the digits 0 to 9; its first 104,857,600 digits pass the same frequency tests as the decimal digits of π.

None of this gives base-5 or decimal digits of π. The identities are elementary, and a brief literature search does not establish whether the series for π itself is new.

## The formulas

All three series have Gaussian-integer numerators with period 4 in k and a single Gaussian-integer base. The first is for π itself.

```math
\pi = \sum_{k \ge 1} \frac{c_k}{k\,\beta^{k}}, \qquad (c_1, c_2, c_3, c_4) = (-6+2i,\; -4i,\; 6+2i,\; 0), \quad c_{k+4} = c_k, \qquad \beta = -2 + i
```

```math
-\frac{1}{2}\log 2 - \frac{i\pi}{4} = \sum_{k \ge 1} \frac{i^{k} - (-1)^{k}}{k\,\beta^{k}}, \qquad \beta = -2 + i
```

```math
\log\frac{5\sqrt{2}}{9} - \frac{i\pi}{4} = \sum_{k \ge 1} \frac{2i^{k} - (-1)^{k}}{k\,\beta^{k}}, \qquad \beta = -3 + i
```

In the first series c\_k = −2i((−1)^k + (−i)^k − 2i^k). In the same base, log 2 is the sum of ((−1)^k − (−i)^k) / (k β^k).

By a theorem of Kátai and Szabó (Acta Sci. Math. (Szeged) 37, 1975, 255–260), −n + i with digits 0 to n² represents every Gaussian integer uniquely and every complex number by an infinite expansion. Base −2 + i therefore uses the digits 0 to 4, and base −3 + i the digits 0 to 9.

Zudilin’s note [A BBP-style computation for π in base 5](https://arxiv.org/pdf/2409.10097) (2024) already gives a single-base series for ξ = 2 log 2 + iπ in powers of 1/(1 − 2i), which is i times the conjugate of β = −2 + i. The second series above equals a quarter of the conjugate of ξ, minus log 2. The first series removes the logarithm by also using the factor 1 + 1/β.

## Proof

Each identity follows from the logarithm series and one factorization. For |z| < 1, the sum of z^k / k over k ≥ 1 equals −log(1 − z) on the principal branch.

For β = −2 + i we have β + 1 = −1 + i, β + i = −2 + 2i and β − i = −2, so

```math
\Bigl(1 + \frac{1}{\beta}\Bigr)\Bigl(1 + \frac{i}{\beta}\Bigr) = \frac{(-1+i)(-2+2i)}{\beta^{2}} = \frac{-4i}{\beta^{2}} = -i\,\Bigl(1 - \frac{i}{\beta}\Bigr)^{2}
```

Taking principal logarithms gives log(1 + 1/β) + log(1 + i/β) − 2 log(1 − i/β) = −iπ/2. Expanding each logarithm and multiplying by 2i gives the series for π. In real terms this is arctan(1/2) + arctan(1/3) = π/4, with the moduli of the three factors cancelling exactly.

In the same base, β + i = 2(β + 1) gives the series for log 2, and (β + 1)/(β − i) = (1 − i)/2 gives the second series:

```math
-\log\Bigl(1 - \frac{i}{\beta}\Bigr) + \log\Bigl(1 + \frac{1}{\beta}\Bigr) = \log\frac{\beta + 1}{\beta - i} = \log\frac{1 - i}{2}
```

For β = −3 + i, β − i = −3 and β(β + 1) = (−3 + i)(−2 + i) = 5 − 5i give the third series:

```math
-2\log\Bigl(1 - \frac{i}{\beta}\Bigr) + \log\Bigl(1 + \frac{1}{\beta}\Bigr) = \log\frac{\beta(\beta+1)}{(\beta - i)^{2}} = \log\frac{5 - 5i}{9}
```

No multiple of 2πi enters. Each factor 1 − z lies within 1/|β| of 1, so each principal logarithm has imaginary part below arcsin(1/|β|), which is 0.47 for β = −2 + i. The weighted sums stay below π in every case; the largest is 4 × 0.47 for the series for π.

## Digit-extraction method

The method is the BBP algorithm carried out in Z\[i\]. Write S for the constant and c\_k for its numerators. Digit j of S is the coefficient of β^(−j) in its expansion, so the digits after position d are those of β^d S modulo Z\[i\].

```math
\beta^{d} S \equiv \sum_{k=1}^{d} \frac{c_k\,\beta^{d-k} \bmod k}{k} + \sum_{k>d} \frac{c_k}{k\,\beta^{k-d}} \pmod{\mathbb{Z}[i]}
```

1. First sum: each β^(d−k) mod k comes from square-and-multiply on pairs of integers below k. The fractions are added in 128-bit fixed point.
2. Second sum: the terms shrink like |β|^(−(k−d)), so 140 terms in ordinary high precision suffice.
3. Reading digits: multiply the resulting point by β^m, round to the nearest Gaussian integer, and expand it in base β. Its lowest m digits are digits d+1 to d+m of S.

Rounding in step 3 acts like a carry, and carries spread further here than in base 10. In 2,000 random trials the spoiled tail was 8 digits at the 99th percentile and 15 at worst. The runs below compute 48 digits and report 24.

The far runs use a faster program, gbbp4.c. It groups k by k mod 4: for odd k the modulus is k, for k = 2 mod 4 it is k/2 because c\_k is even there, and c\_k = 0 when 4 divides k. Each group is an arithmetic progression of odd moduli, handled eight at a time in 52-bit Montgomery arithmetic on a processor with AVX-512 IFMA, and c\_k is applied once, to the three group totals. The leading five or six bits of each exponent come from a table of exact powers of β. Each fraction is added straight from the Montgomery residue, using a 104-bit reciprocal of the modulus. On ARM processors such as Apple silicon the same file builds a version that keeps residues as signed double-precision numbers and reduces every product exactly with fused multiply-adds. A separate routine in the same file takes one k at a time in plain arithmetic modulo k and serves only as a check.

## Checks and results

Every check passed for all three constants. Each far position was confirmed by a second run started at another position, which shares no modular powers with the first.

| Check | Result |
| --- | --- |
| Series against closed form, 400 terms | Agree to 60 digits |
| Digit reader on 200 random numbers with known digits | First 40 of 60 digits recovered in all 200 |
| Extraction against direct high-precision calculation, from positions 1, 2, 51, 1,001 and 5,001 | 40 of 40 digits each |
| The same for π in base −2 + i from position 20,001 | 40 of 40 digits |
| C program against the Python reference, positions up to 5,000 | First 30 digits identical |
| Position 1,000,000,000 against a run started one position earlier | All overlapping digits compared agree (30 for π, 40 for the other two) |
| gbbp4.c against gbbp3.c and against its own slow routine, 54 ranges of k at positions up to 2^44 | Sums agree to 27 decimal places or better |
| π at position 100,000,000,000 (gbbp3.c) against a run started 13 positions later (gbbp4.c) | 30 of 30 overlapping digits agree |
| 100 random stretches of 100,000 values of k in that second run, recomputed by the slow routine | Largest difference 8.8 × 10^−32 |
| π at position 1,000,000,000,000 against a run started 13 positions later, split between the cloud machine and an Apple-silicon Mac | 30 of 30 overlapping digits agree |
| The same two runs piece by piece: each range of k in the second run must equal β^13 times that range in the first | All 266 pieces agree, covering the whole sum; largest difference 1.7 × 10^−20 |
| Five pieces of that second run computed on both machines, by the integer build and the floating-point build | Agree to 3.3 × 10^−27 |
| 200 random stretches of 100,000 values of k in the first of those runs, recomputed by the slow routine | Largest difference 6.6 × 10^−30 |
| π at position 10,000,000,000,000 (an Apple-silicon Mac) against a run started 13 positions later (the cloud machine for k below 4.2 × 10^12, the Mac above) | 30 of 30 overlapping digits agree |
| The same two runs piece by piece | All 50 pieces agree, covering the whole sum; largest difference 2.9 × 10^−24 |
| Thirteen stretches of 2 × 10^11 values of k in that second run computed on both machines, by the integer build and the floating-point build | Agree to 1.1 × 10^−23 |
| 200 random stretches of 100,000 values of k at each of those two positions, recomputed by the slow routine | Largest difference 9.3 × 10^−33 on the Mac and 8.2 × 10^−30 on the cloud machine |

The expansions begin as follows, with the integer part before the point.

| Constant and base | Expansion | Digits from position 1,000,000,000 |
| --- | --- | --- |
| π in base −2 + i | 4.33043222224133123311233324222… | 431324421314242212022104 |
| −½ log 2 − iπ/4 in base −2 + i | 133.24121013104133012021444100202… | 330324341241101133221422 |
| log(5√2/9) − iπ/4 in base −3 + i | 157.38067184801972771775886797184… | 996668443839753488870337 |

On two cores of a cloud machine (Intel Xeon at 2.6 GHz with AVX-512 IFMA), the sum for position 1,000,000,000 took 4 to 5 minutes with the first program, gbbp.c, and takes 5 seconds with gbbp4.c. Position 100,000,000,000 took 11 minutes and position 1,000,000,000,000 took 1 hour 56 minutes. The confirmation run for the latter took 62 minutes, shared between the cloud machine and four cores of an Apple-silicon Mac. Position 10,000,000,000,000 took 10 hours 48 minutes on an Apple-silicon Mac mini; its confirmation run took about 9 hours on the cloud machine for k below 4.2 × 10^12 and about 6 hours on the Mac for the rest. gbbp.c is limited to positions below 2^30 and gbbp4.c to positions below 2^44.

For π in base −2 + i the far positions computed so far are these.

| Position | Digits from that position | Confirmed by |
| --- | --- | --- |
| 10,000,000 | 011210032142423440423004 | Run started one position earlier; rerun with gbbp4.c |
| 1,000,000,000 | 431324421314242212022104 | Run started one position earlier; rerun with gbbp4.c |
| 10,000,000,000 | 200323100132422333444134 | Run started one position earlier |
| 100,000,000,000 | 140412020204434204111140 | Run started 13 positions later with a different program |
| 1,000,000,000,000 | 012111041433322320044002 | Run started 13 positions later on two machines, compared piece by piece |
| 10,000,000,000,000 | 311143321042203123343213 | Run started 13 positions later on two machines, compared piece by piece |

## Digit statistics

The first 104,857,600 digits of log(5√2/9) − iπ/4 in base −3 + i pass the same frequency tests as the same number of decimal digits of π. The digits were computed directly from the closed form, without digit extraction, and agree with the extraction program at positions 1,000,001, 10,000,000 and 104,000,001.

| Test | Constant in base −3 + i | π in base 10 | If uniform and independent |
| --- | --- | --- | --- |
| Largest deviation of a digit’s frequency from 10% | 0.045% | 0.058% | small |
| Single digits, chi-square p | 0.913 | 0.627 | not near 0 |
| Pairs, chi-square p | 0.202 | 0.726 | not near 0 |
| Triples, chi-square p | 0.670 | 0.784 | not near 0 |
| Six-digit strings missing, of 1,000,000 | 0 | 0 | 0 |
| Seven-digit strings missing, of 10,000,000 | 267 | 323 | 279 ± 17 |
| Longest absence of any one digit | 210 places | 195 places | about 153 |
| Longest run of one digit | ten 0s | nine 7s |  |

Two values stand out, and neither is unusual across this many tests. The digit 5 is absent for 210 places ending at position 66,801,013; a gap that long for any of the ten digits has probability about 1 in 39. The count of 323 missing seven-digit strings for π is 2.6 standard deviations high.

The comparison assumes that the digits of a typical complex number in this base are uniform and independent, as in an ordinary base.

## Why this does not give base-5 or decimal digits of π

Recovering base-5 digit d of π from the base −2 + i method needs about d/2 base-5 digits of working precision, so nothing is saved. Let X be β^d π modulo Z\[i\] for β = −2 + i. Because β times its conjugate is 5 and π is real:

```math
\operatorname{frac}\bigl(5^{d}\,\pi\bigr) = \operatorname{frac}\bigl(\operatorname{Re}(\bar\beta^{\,d} X)\bigr)
```

The factor on X has absolute value 5^(d/2), so any error in X is magnified by that amount. With X accurate to about 36 decimal digits, the number of correct base-5 digits of π recovered was at least 40 at position 10, then 31 at 40, 18 at 70, 1 at 100 and 0 at 130.

The same holds for decimal digits in base −3 + i, where β times its conjugate is 10. From the third constant, the number of correct decimal digits of π recovered was 30 at position 10, 21 at 30, 11 at 50, 5 at 60, 1 at 70 and 0 at 80.

Reading ordinary digits requires the conjugate base as well. Zudilin reports a related flaw in his base-5 attempt in the note cited above.

## Status and open questions

Novelty is not established. Zudilin’s note has the single-base series for 2 log 2 + iπ; a brief web search found neither the logarithm-free series for π in base −2 + i nor digit extraction in a canonical number system of the Gaussian integers. An expert opinion is needed before calling either new.

- **Known limits.** Borwein, Borwein and Galway showed that π has no Machin-type BBP arctangent formula in an integer base that is not a power of 2 ([Canad. J. Math. 56, 2004](https://doi.org/10.4153/CJM-2004-041-2)). Bailey’s [compendium of BBP-type formulas](https://www.davidhbailey.com//dhbpapers/bbp-formulas.pdf) lists the known formulas.
- **Related work.** Barsky, Muñoz and Pérez-Marco ([On the genesis of BBP formulas](https://arxiv.org/abs/1906.09629)) obtain BBP formulas for log 2 and π as the real and imaginary parts of one complex formula, which returns to an integer base. Kristensen and Mathiasen ([BBP-type formulas — an elementary approach](https://arxiv.org/abs/2208.07696)) search irrational real bases, report a formula for π in base 1 + √3, and leave digit extraction from such expansions open. Adegoke ([The golden ratio, Fibonacci numbers and BBP-type formulas](https://arxiv.org/abs/1603.06307)) gives formulas in base φ and notes that a non-integer base yields no digit extraction. In a Gaussian-integer base the extraction works because Z\[i\] is a lattice in the plane, so reducing modulo Z\[i\] keeps the digits. Searches on 28 December 2026 found no paper that extracts digits in such a base.
- **Search over Gaussian bases.** A lattice-reduction search looked for π as a Gaussian-rational combination of 1 and the sums of 1/(k β^k) over each residue class of k, for periods dividing 16, 20 or 24. Among 58 bases a + bi with a ≥ b ≥ 1 and norm up to 150, each standing for its associates and conjugates, π appeared only for norm 2 and norm 5. For −n + i with n from 3 to 10 there was none at any period up to 24.
- **Uniqueness in base −2 + i.** By Baker’s theorem on linear forms in logarithms, a series for π with Gaussian-rational numerators of period p comes from a multiplicative relation among the numbers β − ζ, where ζ runs over the p-th roots of unity. Exact arithmetic shows that for every order d up to 1,000 except 2 and 4, each β − ζ with ζ of order d has a prime factor of its own, which keeps it out of any relation. The three remaining numbers β + 1, β + i and β − i satisfy exactly one relation, the one in the proof above. So for every period up to 1,000 the series for π is unique up to a Gaussian-rational factor, and no sparser variant of Bellard’s kind exists in this base. A lattice-reduction search at periods up to 48 agrees. This argument has not been checked by an expert.
- **π².** The same search with 1/(k² β^k) found π² only in base −1 + i among −n + i with n up to 10, for periods up to 24.
- **Integer bases.** A search of the classical form found no BBP formula in bases 10^m, m ≤ 6, for π (degree 1, periods up to 120) or π² (degree 2, periods up to 144). It recovered a planted formula with coefficients up to 10^5.
- **Why bounded numerators do not help.** A bounded integer sequence satisfying a linear recurrence is eventually periodic, so such numerators lead back to the classical form.
- **Open.** Whether π has a series of this kind in base −3 + i, at a period above 24 or in a more general form. That would give digit extraction for π with the digits 0 to 9.
- **Open.** Whether π itself has any formula that allows extraction of ordinary base-5 or base-10 digits, as Zudilin asks for base 5.

## How to reproduce

Seven files reproduce every number above. `complex_base_pi_check.py` (Python 3 with mpmath) and `gbbp.c` (any C compiler with 128-bit integers, such as gcc) cover the formulas and the extraction at positions below 2^30. `complex_base_far.py` with `gbbp4.c` and `gbbp3.c` does the far positions, and compare\_runs.py checks two such runs against each other piece by piece. gbbp4.c has builds for AVX-512 IFMA, for ARM processors such as Apple silicon, and for any other 64-bit machine. `complex_base_digit_stats.py` (Python 3 with gmpy2, numpy and scipy) recomputes the digit statistics: `python3 complex_base_digit_stats.py 17` gives all 104,857,600 digits in about 20 minutes. pi\_bench.py uses the saved sums as a speed benchmark and hardware check.

1. `python3 complex_base_pi_check.py` runs the series, digit-reader, extraction and base-5 precision checks for all three constants in a few seconds.
2. `python3 complex_base_pi_check.py 10000000` also compiles `gbbp.c` and extracts digits from position 10,000,000 for each constant, with the one-position overlap check. That run printed 24 checks, 0 failed.
3. `./gbbp D n threads` prints the first sum for position D in base −n + i as two 128-bit hexadecimal fractions, for the second constant when n = 2 and the third when n = 3. `./gbbp D 2 threads pi` does the same for π. D = 999999999 and 999999998 give the billionth-position digits.
4. `python3 complex_base_far.py 100000000000 --spot 100` compiles `gbbp4.c`, prints the digits of π from position 100,000,000,000 and recomputes 100 random stretches of k with the slow routine. Progress is kept in a state file, so an interrupted run resumes. A second run at another position, such as 100000000013, is the independent check, and compare\_runs.py compares the two state files piece by piece.
