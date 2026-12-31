# The formula for π in base −2 + i is the only one of its kind

Status: worked out and written down on 29 December 2026. The proof is elementary apart from one classical
theorem (Baker's). Its ingredients were checked by computer (`uniqueness_check.py`, section 5). It has not been
read by anyone other than its author.

The method is the one Borwein, Borwein and Galway used for whole-number bases: look at the prime factors of
the numbers b^m − ζ and find, for each, a prime that occurs nowhere else. Their paper closes with a list of
open questions; two of them are whether a criterion of this kind can be had for Gaussian integers, and whether
allowing a Gaussian-integer base would give cleaner results. In the base −2 + i both work out, as shown here.
(These are its research problems (7) and (9).)

## 1. Statement

Let β = −2 + i. A *formula in base β* means a series

    S(c) = Σ_{k ≥ 1} c_k / (k β^k)

whose numerators c_k are algebraic numbers that repeat with some period n. Written the usual way this is
Σ_{K ≥ 0} β^(−nK) Σ_{j=1..n} a_j / (nK + j) with a_j = c_j β^(−j): a BBP-type formula of degree 1 whose base is
β^n and whose length is n. For a root of unity ζ put

    λ_ζ = Σ_{k ≥ 1} ζ^k / (k β^k) = −log(1 − ζ/β).

Every formula is a combination of these: if c_k = Σ_ζ a_ζ ζ^k (the sum over the n-th roots of unity; the a_ζ
are again algebraic and are determined by c), then S(c) = Σ_ζ a_ζ λ_ζ.

**Theorem.**

(a) The numbers λ_ζ, ζ running over all roots of unity, are linearly independent over the algebraic numbers.

(b) So a number has at most one formula in base β: if S(c) = S(c') then c_k = c'_k for all k. In particular
    no formula with numerators not all zero has the value 0.

(c) π = −2i (λ_{−1} + λ_{−i} − 2 λ_i), that is, π = S(c) with c_k = 0, −6+2i, −4i, 6+2i for k ≡ 0, 1, 2, 3 (mod 4).
    If S(c') = r π with r algebraic, then c' = r c. Up to a constant factor, this is the only formula in base β
    for π.

(d) The numbers that have a formula of period 4 are exactly a π + b log 2 + c log 5 + d arctan(1/2) with
    algebraic a, b, c, d, and those four constants are linearly independent over the algebraic numbers.

For comparison: in base 2 the formula for π is not unique. The original paper of Bailey, Borwein and Plouffe
already gives a one-parameter family, because base 2 has a formula for 0.

**What the theorem does not cover.** Series in which the power of β and the denominator are out of step (for
example β^(−K) over 2K + 1, which leads to logarithms of 1 ± β^(−1/2)), and formulas of higher degree
(denominators k^2, k^3, …). The Machin-type formulas of Borwein, Borwein and Galway, carried over to this base,
are covered.

## 2. Reduction to a statement about products

Put α_ζ = 1 − ζ/β = (β − ζ)/β, so that λ_ζ = −log α_ζ.

**Proposition.** Let S be a finite set of roots of unity and m_ζ (ζ ∈ S) integers, none of them 0, such that
Π_{ζ ∈ S} α_ζ^(m_ζ) is a root of unity. Then S = {−1, i, −i} and (m_{−1}, m_i, m_{−i}) = t · (1, −2, 1) for an
integer t. For t = 1 the product is α_{−1} α_{−i} / α_i^2 = −i.

*Proof of the theorem from the proposition.* (a) Suppose some λ_ζ (ζ in a finite set) were linearly dependent
over the algebraic numbers. They are logarithms of algebraic numbers, so by Baker's theorem they would be
linearly dependent over the rationals: Σ m_ζ λ_ζ = 0 with integers m_ζ, not all 0. Then Π α_ζ^(m_ζ) = 1. By the
proposition the relation is t (λ_{−1} − 2 λ_i + λ_{−i}) = 0 with t ≠ 0. But exp(−(λ_{−1} − 2 λ_i + λ_{−i})) = −i,
so λ_{−1} − 2 λ_i + λ_{−i} is one of the numbers iπ/2 + 2πiN, none of which is 0. (It is iπ/2.)
(b) S(c) − S(c') = Σ (a_ζ − a'_ζ) λ_ζ, so by (a) a = a' and therefore c = c'. (c) The identity is the case t = 1
of the proposition, multiplied by −2i; uniqueness is (b) applied to c' and r c. (d) By (a) the four numbers
λ_1, λ_{−1}, λ_i, λ_{−i} are a basis of the numbers with a formula of period 4. The four constants have the
formulas with numerators (for k ≡ 0, 1, 2, 3 mod 4)

    π: 0, −6+2i, −4i, 6+2i      log 2: 0, −1+i, 2, −1−i      log 5: 1, −3+2i, 1, −3−2i      2 arctan(1/2): i, −2+i, i, 2+i

and the determinant of these four rows is not 0 (section 5), so they are a basis as well. ∎

## 3. Proof of the proposition

Work in a cyclotomic field K that contains i and all ζ ∈ S; "prime" means prime ideal of its ring of integers,
and the *characteristic* of a prime is the rational prime it divides.

**Lemma A.** If a prime 𝔓 of characteristic p divides both β − ζ and β − ζ' for two different roots of unity,
then ζ'/ζ has order a power of p.

*Proof.* 𝔓 divides ζ − ζ', hence 1 − ζ'/ζ. For a root of unity η ≠ 1, the number 1 − η is a unit unless the
order of η is a power of a prime q, and then 1 − η divides q. So the order of ζ'/ζ is a power of p. ∎

Call a prime 𝔓 *primitive for ζ* if it divides β − ζ and its characteristic does not divide the order d of ζ.
By Lemma A such a prime divides β − ζ' for no other ζ' except those of order d·p^k with k ≥ 1.

**Lemma B.** Every root of unity other than −1, i and −i has a primitive prime. For ζ = 1 there is one of
characteristic 5.

*Proof of the proposition from the lemmas.* Suppose S contains a root of unity other than −1, i, −i, and let
ζ_0 be one of largest order d. Take 𝔓 primitive for ζ_0, of characteristic 5 if ζ_0 = 1. Any other ζ' ∈ S with
𝔓 | β − ζ' has order d·p^k > d, so it is one of −1, i, −i; then d·p^k is 2 or 4, so p = 2 and d is 1 or 2.
d = 2 means ζ_0 = −1, which was excluded, and for d = 1 the characteristic is 5, not 2. So 𝔓 divides β − ζ for
exactly one ζ ∈ S, namely ζ_0. It does not divide β (β ≡ ζ_0 modulo 𝔓). Hence the product Π ((β − ζ)/β)^(m_ζ)
contains 𝔓 to the power m_{ζ_0} · v_𝔓(β − ζ_0) ≠ 0, and cannot be a root of unity. So S ⊆ {−1, i, −i}.

Now β + 1 = i (1+i), β − i = i (1+i)^2, β + i = (1+i)^3, and β is a Gaussian prime of norm 5. The product is
therefore a unit times (1+i)^(m_{−1} + 2 m_i + 3 m_{−i}) · β^(−(m_{−1} + m_i + m_{−i})). It is a root of unity only if
both exponents vanish, which gives (m_{−1}, m_i, m_{−i}) = t (1, −2, 1). ∎

## 4. Proof of Lemma B

Let ζ have order d = 2^e · m with m odd. Let P be the minimal polynomial of ζ over Q(i). If a Gaussian prime π
whose characteristic does not divide d divides P(β), then some prime of K above π divides β − ζ' for a root ζ'
of P, and applying an automorphism of K over Q(i) that sends ζ' to ζ gives one that divides β − ζ. So it is
enough to find such a π for every P.

*The values P(β).* Up to units they are Φ_m(A), Φ_m the m-th cyclotomic polynomial, with

    e = 0: A = β        e = 1: A = −β        e = 2: A = iβ or −iβ        e ≥ 3: A = iB or −iB, B = β^(2^(e−2)).

(For e ≥ 2 the number ζ^(2^(e−2)) has order 4m, so it is ±i times a primitive m-th root of unity; hence ζ is a
root of Φ_m(i x^(2^(e−2))) or of Φ_m(−i x^(2^(e−2))), and the degrees add up to that of Φ_d.) Note A ≡ 1 modulo
1 + i in every case.

*Case m = 1.* The values are A − 1. For d = 1: β − 1 = −i (1+i)(−2−i), and −2 − i has characteristic 5. The
orders 2 and 4 are the three exceptions. For e ≥ 3: β^2 = 3 − 4i ≡ −1 and β^4 ≡ 1 modulo 4, so B ≡ ±1 and
±iB − 1 ≡ −1 ± i modulo 4, which is divisible by 1 + i exactly once. Since |±iB − 1| ≥ |B| − 1 ≥ 4, the
value has a prime factor other than 1 + i; its characteristic is odd, so it does not divide d = 2^e.

*Case m ≥ 3.* Let 𝔭 be a Gaussian prime dividing Φ_m(A) whose characteristic p divides d.
- p is not 2: A ≡ 1 modulo 1 + i gives Φ_m(A) ≡ Φ_m(1), and Φ_m(1) is 1 or an odd prime.
- So p is an odd prime factor of m. Let r be the order of A modulo 𝔭; then r divides m. If a prime q ≠ p
  divided m/r, then A^(m/q) ≡ 1 and Φ_m(A), which divides 1 + A^(m/q) + … + A^((q−1)m/q) ≡ q, would not be
  divisible by 𝔭. So m = r p^k, and k ≥ 1 because p divides m but not r. Put y = A^(m/p) = 1 + t with t ∈ 𝔭. Φ_m(A) divides
  (y^p − 1)/(y − 1) = p + (p(p−1)/2) t + … + t^(p−1), which is ≡ p modulo 𝔭^2, and p is not divisible by 𝔭^2.
  So 𝔭 divides Φ_m(A) exactly once. Finally r divides the order p − 1 or p^2 − 1 of the residue field's
  group, all of whose prime factors are smaller than p; so p is the largest prime factor of m.

Consequently the primes of Φ_m(A) that are *not* primitive multiply to a divisor of P(m), the largest prime
factor of m, and Φ_m(A) has a primitive prime as soon as |Φ_m(A)| > P(m).

Now |Φ_m(A)| ≥ (|A| − 1)^φ(m), and φ(m) ≥ P(m) − 1.
- e ≥ 3: |A| ≥ 5, and 4^(P−1) > P.
- e ≤ 2: |A| = √5. The inequality (√5 − 1)^φ(m) > P(m) holds for every odd m ≥ 3 except m = 3, 5, 7, 11, 13.
  (If P(m) ≥ 17 then (√5 − 1)^(P−1) > P. If P(m) ≤ 13 it holds once φ(m) ≥ 13, and of the remaining
  m = 3, 5, 7, 9, 11, 13, 15, 21 it fails only for the five named.) For those five and the four values of A,
  the norms of Φ_m(A) are

      m = 3:   13, 61, 13, 37             m = 5:   305, 1601, 401, 761        m = 7:   7757, 39341, 9773, 19517
      m = 11:  4883341, 24411421, 6105133, 12203797        m = 13:  122077073, 610317761, 152585681, 305180201

  (for A = β, −β, iβ, −iβ), each larger than m^2 = P(m)^2. ∎

## 5. Checks by computer

`python3 uniqueness_check.py` (standard library; the last step uses mpmath):

1. the values Φ_m(A) above multiply to Φ_d(β) for all d ≤ 120;
2. the twenty norms in the table, with their factorisations, and the list of exceptional m (all odd m ≤ 2000);
3. by brute force: of the 750 minimal polynomials for d ≤ 600, exactly three have no primitive prime (the ones
   for −1, i and −i);
4. the factorisations of β + 1, β − i, β + i, the identity (β + 1)(β + i) = −i (β − i)^2, and the determinant
   of the numerators of the four formulas in (d);
5. a numerical search (PSLQ, 400 digits) for integer relations among the logarithms of the α_ζ and π, for
   the roots of unity of order dividing 8, 12, 16, 20, 24, 28 and 32: it finds the known relation each time,
   and no second one with coefficients up to 10^6.

**Lean check.** The folder [`lean/`](lean/) holds a machine-checked proof, in Lean 4 with Mathlib, of the
formula in (c) (the series really sums to π, exactly), the closing step of section 3, the factorisations
above, the twenty norms of section 4 and the determinant in (d). Baker's theorem and Lemmas A and B are not
formalised there; see [`lean/README.md`](lean/README.md).

One trap, for anyone repeating step 5: the absolute values alone satisfy more relations, for example
|α_1| |α_i| = |α_{−i}|. These are not relations between the numbers themselves:
α_1 α_i / α_{−i} = (−2 − i)/(−2 + i) has absolute value 1 and is not a root of unity.

## 6. References

- J. M. Borwein, D. Borwein, W. F. Galway, Finding and excluding b-ary Machin-type individual digit formulae,
  Canadian Journal of Mathematics 56 (2004), 897–925. https://doi.org/10.4153/CJM-2004-041-2
- A. Baker, Linear forms in the logarithms of algebraic numbers, Mathematika 13 (1966), 204–216.
  https://doi.org/10.1112/S0025579300003971
- D. Bailey, P. Borwein, S. Plouffe, On the rapid computation of various polylogarithmic constants,
  Mathematics of Computation 66 (1997), 903–913. https://doi.org/10.1090/S0025-5718-97-00856-9
- K. Zsigmondy, Zur Theorie der Potenzreste, Monatshefte für Mathematik und Physik 3 (1892), 265–284 (the
  whole-number statement that Lemma B imitates). https://doi.org/10.1007/BF01692444
