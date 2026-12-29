# Prior work: what is new here and what is not

Written 29 December 2026. Sources searched on 28 and 29 December: OpenAlex (several keyword sweeps and the
lists of works citing three key papers), SciSpace, Consensus and the web. Papers marked "(not read in full)" were
read as abstracts or catalogue records only.

Status: unreviewed. This review was made with automatic search tools and has not been checked by anyone other
than its author. It can have missed work (section 7 says where it did not look).

## The short version

1. **Far digits of π in a complex base: nothing found.** No paper, preprint or program extracts digits of any
   constant in a Gaussian-integer base. A web search for it returns this project's repository first.
2. **The idea of a Gaussian-integer base was on the table.** Borwein, Borwein and Galway suggested it in 2004
   as an open direction, without an example, and Zudilin's 2024 note comes within one step of the formula.
3. **The fast method is not ours.** Grouping a digit-extraction sum by prime powers was published in November
   2026 for binary formulas. We arrived at it independently a month later; the Gaussian-integer version is new.
4. **Uniqueness of the formula appears to be new**, and is proved with the 2004 paper's own method.
5. **Base 10.** The 2004 paper's theorem on π covers one family of formulas, and its last-but-one research
   problem is the general case. BASE10.md proves several cases for base 10 and claims the general one. That
   claim is one day old and unreviewed (section 6).

## 1. Digit extraction and complex bases

- [Zudilin 2024](https://doi.org/10.48550/arXiv.2409.10097) gives a series for 2 log 2 + iπ in powers of
  1/(1 − 2i), computes with Gaussian integers modulo m, and asks whether π allows digit extraction in bases
  that are not powers of 2. It has no series for π alone in one Gaussian base and reads no digits in the
  complex base itself. No later work cites it in OpenAlex.
- [Borwein 2004](https://doi.org/10.4153/CJM-2004-041-2) (Borwein, Borwein and Galway) proves that π has no
  Machin-type BBP arctangent formula in a whole-number base that is not a power of 2. Among its closing
  questions, one proposes BBP-type sums whose base is a Gaussian integer and asks whether that would give
  cleaner results; another asks for a Zsigmondy-type exclusion criterion over the Gaussian integers. Neither
  comes with a formula or with digits. Judging by their titles, none of the 29 works that cite the paper in
  OpenAlex computes digits in such a base.
- Kátai and Szabó (Acta Sci. Math. (Szeged) 37, 1975, 255–260) is the theorem that −n + i with digits 0 to n²
  is a number system. [Palmer 2026](https://doi.org/10.5281/zenodo.19563061) (not read in full) builds a
  numeral system and its arithmetic on base −2 + i; it is about representing numbers, not about far digits.
- Formulas in other unusual bases exist, without digit extraction in the base itself:
  [Kristensen 2023](https://doi.org/10.1016/j.jnt.2022.09.001) (Kristensen and Mathiasen; π in base 1 + √3;
  not read in full) and [Barsky 2021](https://doi.org/10.4064/aa200619-28-9) (a general way of producing BBP
  formulas, including complex ones whose real and imaginary parts are then taken; not read in full).

## 2. Which formulas exist, and how many

- Borwein, Borwein and Galway decide existence by looking at the prime factors of b^m − 1 (Bang's and
  Zsigmondy's theorems) and of Gaussian integers. They also discuss formulas for 0 in base 2 and ask how many
  independent ones there are.
- `UNIQUENESS.md` in this package applies the same idea to base −2 + i and gets a complete answer: the
  logarithms −log(1 − ζ/β), ζ any root of unity, satisfy exactly one relation, the one that gives π. So every
  number has at most one formula in this base, there is no formula for 0, and the formula for π is the only
  one. I found no statement of this kind for any Gaussian base. It needs an expert's check.
- Related, on arctangent identities and Gaussian integers but not on BBP formulas in a complex base:
  [Calcut 2009](https://doi.org/10.1080/00029890.2009.11920967) (not read in full). On binary formulas for
  logarithms via Gaussian-Mersenne primes: Chamberland, Journal of Integer Sequences 6 (2003) (not read in
  full).

## 3. Faster extraction

- Robert Smith, [Faster digit extraction](https://www.stylewarning.com/posts/faster-digit-extraction/)
  (24 November 2026): split 1/k over the prime powers dividing k, so that one modular power per prime power
  replaces one per term; measured 5.56 times faster at the 10^12-th hexadecimal digit. For the largest primes
  he already uses one shared coefficient per group of primes.
- Prajay Basu, [github.com/prajaybasu/math](https://github.com/prajaybasu/math) (last change 26 November
  2026): the same method with machine-checked proofs (Lean 4) of the regrouping, certified enclosures and an
  optimal cutoff for the Gaussian case of binary formulas. Its own profile puts about 29% of the time into
  preparing the per-prime coefficient sums. Its README credits an earlier 2026 repository (jbabcanec, decimal
  digits) for the split over prime powers.
- What this project adds: the method in Z[i] for a base that is not a power of 1 + i. The step that makes one
  power per prime enough is the Frobenius map (β^p is β or its conjugate modulo p) instead of their
  Euler-criterion step, and one run yields four constants. Two engineering changes on 29 December (a proper
  prime sieve; more primes per batch) about halved the time in the upper part of the range, where most primes
  lie; a whole run at 10^13 is being timed. One idea goes beyond the published method: the cofactor sum of a
  prime p depends on p only through a fixed Gaussian rational R(M, s), M = ⌊n/p⌋, so it can be kept as exact
  integers, updated as M grows and reduced modulo each prime, for every M and not only for the largest primes.
  A first version (29 December, not released) gives the same sums and is 2 to 10 times faster on the cofactor
  sums it replaces, about 12% over a whole run at 10^13. Neither Smith's post nor Basu's code has this, which
  does not show that it is new.
- [Dagli 2026](https://doi.org/10.5281/zenodo.24655506) (not read in full): six logarithms from one sweep on a
  laptop GPU, with a shifted second pass as the check. GPU extraction and "several constants in one sweep" are
  therefore not new for binary bases.

## 4. Arithmetic, records and verification

- Records in base 2 are far beyond ours: the 10^17-th hexadecimal digit
  ([Takahashi 2018](https://doi.org/10.1016/j.parco.2018.02.002), not read in full); earlier the two
  quadrillionth bit ([Sze 2010](https://doi.org/10.48550/arXiv.1008.3171), not read in full). Position 10^13 in
  base −2 + i corresponds to about 1.16 × 10^13 bits.
- Checking by a second run at a shifted position is the standard; using two formulas instead saves work in
  base 2 ([Takahashi 2019](https://doi.org/10.1007/s11139-018-0104-x), not read in full), which uniqueness
  rules out here. For the prime-power method the shifted run is a weaker check than for term-by-term
  extraction: it re-tests each prime's power but not its cofactor sum, which is the same number at both
  positions (`ERROR_BOUNDS.md`, section 6). Whether the published implementations guard against this was not
  checked.
- The modular arithmetic we use is known technique:
  [Takahashi 2021](https://doi.org/10.1007/s11139-021-00475-y), [Takahashi 2025](https://doi.org/10.1007/978-3-031-81244-6_32),
  [Takahashi 2020](https://doi.org/10.1007/978-3-030-58814-4_52), [Didier 2024](https://doi.org/10.62056/a3txl86bm),
  [Buhrow 2021](https://doi.org/10.1007/s13389-021-00256-9) (none read in full).
- Machine-checked correctness exists for binary extraction:
  [Bertot 2017](https://doi.org/10.1007/s10817-017-9444-2) and [Taylor 2026](https://doi.org/10.5281/zenodo.23867087)
  (neither read in full). For base −2 + i there is only the written argument in `ERROR_BOUNDS.md`.

## 5. Other digit algorithms

- [Kim 2026](https://doi.org/10.5281/zenodo.23931335) (not read in full) improves the Plouffe–Bellard scheme,
  which works in any base but needs about n^(3/2) to n^2 time. Nothing found computes a far digit of π in
  less than about n steps.

## 6. Base 10: what is proved and what is open

Added 29 December 2026, after a second sweep (OpenAlex with ten wordings, the 29 works citing the 2004 paper,
Consensus, SciSpace, the web).

- What [Borwein 2004](https://doi.org/10.4153/CJM-2004-041-2) proves is narrower than it is usually quoted.
  Its Theorem 7 says that for a whole-number base b > 2 that is not a proper power there is no Q-linear b-ary
  Machin-type BBP arctangent formula for π, that is, π is not a rational combination of the numbers
  Im ln(b^m − i). Its closing research problems leave open the general case: problem (10) asks whether the
  techniques can decide when a constant is a linear combination of the numbers L(1, b^m, n, j), which involve
  roots of unity and b^(1/n) together; problem (9) asks about bases in Z[i]; problem (7) points to Zsigmondy's
  theorem for number fields as a tool. (Read in the paper itself on 29 December.)
- Later surveys state the result more broadly. Bailey's compendium of BBP-type formulas (edition of 8 April
  2023, [davidhbailey.com](https://www.davidhbailey.com//dhbpapers/bbp-formulas.pdf)) says in its introduction
  that the 2004 paper showed there are no degree-1 BBP-type formulas for π other than those whose base is a
  power of two. [Mendonça 2012](https://doi.org/10.48550/arxiv.1209.2348) (not read in full) is similar.
  MathWorld keeps the restriction to Machin-type formulas.
- The sweep found no proof of the general degree-1 statement since 2004. The nearest item is a self-published
  2026 note by D. Kulik, which describes the zero relations of a "frame" (b, N) through multiplicative
  relations among the numbers 1 − 1/α, α a root of x^N − b, and reports excluding frames by factoring
  ([SciSpace record](https://scispace.com/papers/the-reader-and-the-frame-the-annihilator-lattice-of-the-lvnka6r6uc2c?utm_source=claude&utm_medium=tool);
  not read in full; the record has since been removed from the repository where it was posted).
- What this project's method gives is written out in BASE10.md (29 December 2026, unreviewed). Proved there
  with full details and checked case by case: for base 10, π has no formula of BBP type with denominators k
  (any period), none with denominators nk + j in base 10 itself (any n), and none in base 10^m with period up
  to 100. Claimed there, with a proof found the same day and not yet read by anyone else: none for any power
  of ten and any period, which would settle problem (10) of the 2004 paper for b = 10 and the constant π.
- Related: Zudilin's 2024 note began as a version for bases 5 and 10 and was revised to base 5 alone
  ([Zudilin 2024](https://doi.org/10.48550/arXiv.2409.10097)).

## 7. What was not done

- No search of MathSciNet (subscription) or of zbMATH's own index (its search page could not be reached from
  here on 29 December), and none of mailing lists or forums beyond what a web search returns.
- Two Zenodo items were found but not opened: the full text of Dagli 2026 and a record titled "Nest, Run, Fold:
  The Form of the BBP Digit Machine" (October 2026).
- Smith's post was read through an automatic summary of the page, so exact wording and numbers from it should
  be checked against the original before they are quoted. Basu's repository, the 2004 paper and Bailey's
  compendium were read directly.
