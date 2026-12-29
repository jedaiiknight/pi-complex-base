# Whole-digit steps: no formula for π in any base from 3 up

Status: unreviewed. Written on 29 December 2026. The proof is short and uses two classical theorems (Bang's
theorem on primitive prime divisors, and Baker's theorem). It is Theorem 1 of `BASE10.md` with 10 replaced by
any base b ≥ 3, and its tool is the one the 2004 paper of Borwein, Galway and Borwein used for arctangent
formulas. It may well be known; no statement of it was found in the searches of 28 and 29 December 2026.
Nobody qualified has read this note.

## 1. Statement

Let b ≥ 2 be a whole number. A *whole-step formula in base b* for a number κ is

    κ = Σ_{k≥1} c_k / (k b^k),   c_k algebraic numbers, periodic in k.                          (1)

In the notation of Bailey's compendium these are the formulas P(1, b^m, n, A) in which the period n divides m:

    κ = Σ_{k≥0} b^(−mk) Σ_{j=1..n} a_j / (nk + j),   n | m,

because b^(−mk)/(nk + j) = b^(mj/n) · (b^(m/n))^(−(nk+j)) / (nk + j) and b^(m/n) is a power of b.

Writing c_k = Σ_ζ a_ζ ζ^k over the roots of unity ζ of order dividing the period, the right side of (1) is
−Σ_ζ a_ζ L_ζ with L_ζ = log(1 − ζ/b) (principal logarithm).

**Theorem A.** Let b ≥ 3 be a whole number. Then πi and the numbers L_ζ = log(1 − ζ/b), ζ running over all
roots of unity, are linearly independent over the algebraic numbers. So

- no number απ with α algebraic and not zero has a whole-step formula in base b: not π, not π√3, not π√2;
- a whole-step formula in base b for any number has only one set of numerators.

The base may be a perfect power. For b = 2 the theorem is false: −6 arg(1 − ζ_6/2) = π, which gives a
whole-step formula in base 2 for π√3.

## 2. Proof

**Lemma 0 (Baker).** It is enough to show: if e is a function from roots of unity to the integers, zero
outside a finite set S, and Π_ζ (1 − ζ/b)^(e_ζ) is a root of unity, then e = 0.

Proof. πi = log(−1) and the L_ζ are logarithms of non-zero algebraic numbers. By Baker's theorem such
numbers are linearly independent over the algebraic numbers as soon as they are linearly independent over Q.
A dependence m_0 πi + Σ m_ζ L_ζ = 0 with integers gives (−1)^(m_0) Π (1 − ζ/b)^(m_ζ) = 1 on exponentiating. ∎

**Proof of Theorem A.** Suppose e is not zero, let S be its support, and let ζ_0 be a member of S of the
largest order D. Let N be a common multiple of the orders of the members of S and K = Q(ζ_N).

*Case 1: b^D − 1 has a primitive prime p*, that is, a prime that divides b^D − 1 and no b^d − 1 with d < D.
By Bang's theorem (in Zsigmondy's form) this holds unless D = 2 and b + 1 is a power of 2; the other
exceptions have b = 2. Then p does not divide b, ord_p(b) = D, and p ≡ 1 mod D, so p does not divide D. Since
p divides Φ_D(b) = Π (b − ζ') over the ζ' of order D, some prime of K above p divides some b − ζ', and an
automorphism of K carries it to a prime 𝔓 above p that divides b − ζ_0.

At 𝔓, b and all roots of unity are units, and two roots of unity are congruent mod 𝔓 exactly when their
quotient has p-power order. So v_𝔓(b − ζ) > 0 exactly for ζ = ζ_0 ξ with ξ of p-power order, and such a ζ
other than ζ_0 has order D · p^i > D, so it is not in S. Taking the valuation of the product,

    0 = Σ_ζ e_ζ v_𝔓(b − ζ) − (Σ_ζ e_ζ) v_𝔓(b) = e(ζ_0) v_𝔓(b − ζ_0),

so e(ζ_0) = 0, against the choice of ζ_0.

*Case 2: D = 2 and b + 1 is a power of 2.* Then S lies in {1, −1}, and (1 − 1/b)^(e_1) (1 + 1/b)^(e_(−1)) is a
positive real root of unity, so it is 1: (b − 1)^(e_1) (b + 1)^(e_(−1)) = b^(e_1 + e_(−1)). As b > 1 is prime to
b − 1 and b + 1, e_1 + e_(−1) = 0, and then ((b − 1)/(b + 1))^(e_1) = 1 gives e_1 = 0. Again a contradiction. ∎

## 3. What this covers, and what it does not

- **Covers** every formula of BBP type and degree 1 whose base is b^m and whose period divides m, for every
  b ≥ 3. Example: π has no formula Σ c_k / (k · 16^k). The classical formula for π has base 16 and period 8,
  that is, steps of one eighth of a base-16 digit, which is not a whole step.
- **Earlier work.** Theorem 7 of Borwein, Galway and Borwein (2004) excludes, for b > 2 not a proper power,
  the formulas for π built from the arctangents Im ln(b^m − i). Those are whole-step formulas in base b with
  ζ of order dividing 4m. Theorem A allows every periodic numerator sequence, algebraic numerators, algebraic
  multiples of π and bases that are proper powers. The tool, Bang's theorem, is theirs.
- **Does not cover** fractional steps: base b^m with a period n that does not divide m. There formulas exist
  in base 2 (for π) and in base 3: π√3 = 6 Σ_{k≥0} 9^(−k) (1/(4k + 1) − 1/(12k + 9)) has base 9 and period 4.
  For base 10, fractional steps are the subject of `BASE10.md`. For other bases they are open here.

## 4. Check by computer

A search by lattice reduction for integer relations among πi and the numbers L_ζ with ζ^M = 1 (real and
imaginary parts to 9(M + 1) digits; any relation missed would need a coefficient vector longer than about
10^15). It is a check against a wrong theorem, not a proof of a right one.

- Bases 3 to 50 that are not perfect powers (39 bases, 823 cases: every M from 33 to 64 for b ≤ 30, seven
  values of M from 36 to 64 for the larger ones): no relation.
- Base 2, the control (32 cases): relations in exactly the five cases where 6 divides M, as the theorem's
  exception predicts.
- Bases 4, 8, 9, 16, 25, 27, 32, 36, 49 (perfect powers), 63, 127, 255 (one less than a power of 2) and 1000,
  each with M = 36, 40, 42, 48 and 60 (65 cases): no relation.

The search program is `relation_search.py`. `python3 relation_search.py whole-steps` repeats a short version of
this check (every base from 2 to 50, and 63, 127, 255 and 1000, with M = 24, 36 and 48; about a minute).
