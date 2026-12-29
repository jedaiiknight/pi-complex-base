# Formulas of BBP type for π in base 10: what can be proved

Status: worked out and written down on 29 December 2026. The proofs use three classical theorems (Baker,
Bang, Kummer theory) and are otherwise elementary. Their ingredients were checked by computer
(`base10_check.py`, section 6). No mathematician has read this note. Its last theorem, which claims the general
case, was found on the afternoon the note was written and is its least checked part: until someone qualified has
read section 8, treat that theorem as a claim.

Revised later the same day after an independent check by a second AI instance, which was given only this note
and told to find the error. It went through every lemma, re-tested them with programs of its own, found no error
in any step of the proofs, and found seven slips and gaps in the wording, corrected here (end of section 6).
That check is not a substitute for a qualified reader.

## 1. The question and the results

Every known way of computing a far digit of π without the digits before it starts from a formula

    π = Σ_{k≥0} b^(−k) Σ_{j=1..n} a_j / (nk + j)                                              (1)

with a whole-number base b and numerators a_j that do not depend on k (a "BBP-type formula of degree 1",
P(1, b, n, A) in Bailey's notation). Such formulas are known when b is a power of 2. For decimal digits one
needs b = 10^m. Put Y = 10^(m/n). Since 1/((nk + j) b^k) = Y^j · Y^(−(nk+j)) / (nk + j), formula (1) is a
special case of

    π = Σ_{k≥1} c_k / (k Y^k),   c_k algebraic numbers, periodic in k,                         (2)

and Y = (10^(1/n'))^(m') with m/n = m'/n' in lowest terms, so it is enough to study the bases Y = 10^(1/n),
n ≥ 1, with numerators of any period. Writing c_k = Σ_ζ a_ζ ζ^k over the roots of unity ζ of order dividing
the period, the right side of (2) is −Σ_ζ a_ζ log(1 − ζ/Y). So everything is a question about the numbers

    L_ζ = log(1 − ζ/Y),   ζ a root of unity,   Y = 10^(1/n)   (principal logarithm).

**Definition.** The root degree n is *settled* if πi and all the L_ζ are linearly independent over the
algebraic numbers. Then π has no formula (2) with Y = 10^(1/n), and no number has two.

**Theorem 1 (whole steps).** n = 1 is settled: π has no formula Σ c_k / (k · 10^k) with periodic algebraic
numerators. This covers (1) with b = 10^m whenever n divides m.

**Theorem 2 (base ten itself, any period).** For every n, πi and the n numbers L_ζ with ζ^n = 1 are linearly
independent over the algebraic numbers. So π has no formula (1) with b = 10, whatever n and whatever algebraic
numerators, and for b = 10 the numerators of a formula (1) for any number are unique.

**Theorem 3 (roots of the base, all roots of unity).** Call a prime p *bad for n* if p ∤ 10 and p^κ divides n,
where κ = κ_p is the exponent of p in 10^(p−1) − 1 (κ_3 = 2, κ_487 = 2, otherwise κ_p = 1 for p < 1000). Call
an order d *blocked for n* if every prime p with ord_p(10) = d is bad for n. If no order is blocked for n,
then n is settled. (For even n and d ≡ 20 mod 40, d also counts as blocked when one of the two Aurifeuillean
factors of Φ_d(10), with the prime factors of d removed, divides n; see the end of section 4.)
Examples: every n = 2^a 5^b; every n prime to 3 · 11 · 37 · 101 · 9091 · 9901 · … that is not divisible by
a whole "period class" such as 7 · 13, 41 · 271 or 73 · 137; and such n times 3.

**Theorem 4.** Every n ≤ 100 is settled. So π has no formula (1) with b a power of ten and period n ≤ 100, and
more generally none with n / gcd(m, n) ≤ 100.

Of the hundred root degrees, 78 fall under Theorem 3, 18 have only the order 1 or only the order 2 blocked and
are handled by a general argument, and four (37, 74, 91, 99) need a finite computation each.

**Theorem 5 (every root degree).** Every n is settled. So π has no formula (1) with b a power of ten, whatever
the period and whatever algebraic numerators, and for every n the numbers L_ζ are linearly independent over the
algebraic numbers. For b = 10 and the constant π this would answer the tenth of the research problems that
close the 2004 paper of Borwein, Borwein and Galway (section 7).

Theorems 1 to 4 do not depend on Theorem 5. They are kept as first written because their proofs are simpler
and were checked case by case. None of this says anything about formulas of other kinds.

## 2. From formulas to products

Fix n and Y = 10^(1/n) > 0. A *relation* is a function e from roots of unity to the integers, zero outside
a finite set S (its support), such that Π_ζ (1 − ζ/Y)^(e_ζ) is a root of unity.

**Lemma 0.** If the only relation is e = 0, then n is settled.

Proof. The numbers πi = log(−1) and L_ζ are logarithms of non-zero algebraic numbers. By Baker's theorem
such numbers are linearly independent over the algebraic numbers as soon as they are linearly independent over
Q. A dependence m_0 πi + Σ m_ζ L_ζ = 0 with integers gives, on exponentiating, (−1)^(m_0) Π (1 − ζ/Y)^(m_ζ) = 1,
a relation; so all m_ζ = 0 and then m_0 = 0. ∎

Throughout, N is a multiple of n and of the orders of all ζ in play, K = Q(ζ_N), L = K(Y), and μ_d is the
group of d-th roots of unity.

**Lemma K (Kummer).** σ ↦ σ(Y)/Y maps Gal(L/K) isomorphically onto a subgroup H of μ_n, and H = μ_n unless
n is even and 40 divides N, in which case H = μ_(n/2). The automorphisms of L over Q are the pairs (a, ξ) with
ζ_N ↦ ζ_N^a, Y ↦ ξY that agree on K ∩ Q(Y).

Proof. By Kummer theory H has the order of 10 in K^× modulo n-th powers. If 10^k = γ^n with γ in K then
10^(k/n) lies in K, an abelian field, so Q(10^(k/n)) is a real Galois extension of Q; since x^d − 10 is
irreducible (Eisenstein) and for d > 2 has a root that is not real, k/n is a multiple of 1/2. And √10 lies in
Q(ζ_N) exactly when 40 divides N. ∎

## 3. Three tools

In this section e is a relation with support S. Valuations are at primes 𝔓 of L that do not lie above 2 or 5;
p is the prime number below 𝔓. At such a prime Y and all roots of unity are units.

**Lemma V (one prime, one factor).** Σ_ζ e_ζ v_𝔓(Y − ζ) = 0, and v_𝔓(Y − ζ) > 0 exactly when ζ ≡ Y mod 𝔓.
If ζ_1 is one such ζ, the others are the ζ_1 ξ with ξ of p-power order. In particular, if ζ_1 is the only
member of S congruent to Y, then e_(ζ_1) = 0.

Proof. 1 − ζ/Y = (Y − ζ)/Y and a root of unity has valuation 0. Two roots of unity are congruent mod 𝔓
exactly when their quotient has p-power order. ∎

**Lemma P (the primes of Y − ζ).** Let ζ_0 have order D and let D' be the order of ζ_0^n. Then Y − ζ_0
divides 10 − ζ_0^n, every prime number below a prime factor of Y − ζ_0 divides Φ_(D')(10), and at least one
of them, p, has ord_p(10) = D' (so p ≡ 1 mod D'). If H = μ_n, every prime p with ord_p(10) = D' occurs, and
then, for every ξ in μ_n, below a prime factor of Y − ζ_0 ξ as well.

Proof. Π_(ξ in μ_n) (Y − ζ_0 ξ) = 10 − ζ_0^n, whose norm to Q is a power of Φ_(D')(10). A prime factor p of
Φ_(D')(10) either has ord_p(10) = D' or is the largest prime factor r of D', and then (for D' ≥ 3) r² does
not divide Φ_(D')(10). By Bang's theorem a prime with ord_p(10) = D' exists for every D'. If H = μ_n, the
norm of Y − ζ_0 to K is ±(10 − ζ_0^n) and the factors Y − ζ_0 ξ are conjugate over K up to roots of unity,
which gives the last statement. If H = μ_(n/2), the norm of Y − ζ_0 to K is ±(√10 − ω) with ω² = ζ_0^n; its
norm to Q has absolute value at least (√10 − 1)^φ(N) and divides Φ_(D')(10)^(φ(N)/φ(D')), in which r occurs
at most φ(N)/φ(D') times. Since (√10 − 1)^φ(D') > r (because φ(D') ≥ r − 1 and 2.16^(r−1) > r), some other
prime occurs. ∎

**Lemma W (primes that divide n).** Let p be odd, p ∤ 10, s = v_p(n) ≥ 1, κ = κ_p, and let 𝔓 lie above p.
Let τ be the root of unity of order prime to p with τ ≡ Y mod 𝔓 (in every use below it is the part of order
prime to p of a member of S, so it lies in K), and for ξ in μ_(p^s) put
f(ξ) = v_𝔓(Y − τξ) / v_𝔓(p). Write λ_i = 1/(p^(i−1)(p − 1)), the valuation of 1 − η for η of order p^i.

(a) If s < κ, there is ξ_0 with f(ξ_0) = κ − s and f(ξ) = λ_i when ξ/ξ_0 has order p^i, i ≥ 1. The sums
Σ_ξ f(ξ) χ(ξ) over the characters χ of μ_(p^s) are κ for χ = 1 and κ − s + v − 1/(p − 1) for χ of order
p^(s−v), 0 ≤ v < s (for ξ_0 = 1; in general each is multiplied by χ(ξ_0)). None of them is zero.

(b) If s ≥ κ, put m = s − κ + 1. There is ξ_0 with f(ξ) = p^(−m) for ξ in ξ_0 μ_(p^m) and f(ξ) = λ_i when
ξ/ξ_0 has order p^i, i > m. The sum Σ_ξ f(ξ) χ(ξ) is zero exactly when χ is not trivial on μ_(p^m).

(c) Suppose every member of S congruent to Y mod 𝔓 lies in τ μ_(p^s). In case (a), e vanishes on τ μ_(p^s).
In case (b), the sum of e over each coset of μ_(p^m) in τ μ_(p^s) is zero.

Proof. In the completion at 𝔓 put w = Y/τ, a unit congruent to 1. Then τ^n is the Teichmüller representative
of 10, g = 10/τ^n lies in 1 + p^κ Z_p and not in 1 + p^(κ+1) Z_p, and w^(p^s) = g_1, the n/p^s-th root of g
congruent to 1, with the same property. If the valuation t of x − 1 exceeds 1/(p − 1), that of x^p − 1 is
t + 1; if it is smaller, p t. (a) g_1 is a p^s-th power in Z_p, of an element w_* with v(w_* − 1) = κ − s ≥ 1,
and w = w_* ξ_0 for some ξ_0 in μ_(p^s); so v(w − ξ) = v(w_* − ξ/ξ_0), which is κ − s for ξ = ξ_0 and
v(1 − ξ/ξ_0) otherwise. (b) g_1 = g_2^(p^(κ−1)) with g_2 in Z_p and v(g_2 − 1) = 1. Since w^(p^s) = g_1,
w^(p^m) = g_2 θ with θ in μ_(p^(κ−1)); choose ξ_0 in μ_(p^s) with ξ_0^(p^m) = θ and put w_0 = w/ξ_0, a p^m-th
root of g_2 congruent to 1. By descending the rule just stated, v(w_0 − 1) = p^(−m). So w = w_0 ξ_0 and
v(w − ξ) = v(w_0 − η) with η = ξ/ξ_0, which is p^(−m) for η = 1 and min(p^(−m), λ_i) for η of order p^i,
i ≥ 1, where λ_i > p^(−m) exactly for i ≤ m and equality never holds. The character sums follow from the Ramanujan sums
Σ_(η of order p^i) χ(η), equal to p^(i−1)(p − 1), −p^(i−1) or 0. They are not zero in (a) because 1/(p − 1) is
not an integer. (c) For ξ' in μ_(p^s), which lies in H, let σ be the automorphism over K with σ(Y) = ξ'Y.
Lemma V at σ^(−1)𝔓 reads Σ_ξ e(τξ) f(ξ/ξ') = 0. These p^s equations say that the convolution of e with f
on μ_(p^s) vanishes, that is, ê(χ) f̂(χ̄) = 0 for every character. ∎

**Lemma A (absolute values).** Let G(θ) = log|1 − θ/Y| for |θ| = 1. For every automorphism (a, ξ) of L,

    Σ_ζ e_ζ G(ζ^a / ξ) = 0.                                                                    (3)

Let h(r) = Σ_(k ≡ r mod n, k ≠ 0) 1/(|k| Y^|k|) > 0, and for a root of unity ρ let
γ_j(ρ) = Σ_(k ≡ j mod n, k ≠ 0) ρ^k / (|k| Y^|k|).

(i) If S lies in μ_n, then e = 0.

(ii) If S lies in the coset {ζ : ζ^n = −1} = ζ_0 μ_n and H = μ_n for N = 2n, then Σ_ξ e(ζ_0 ξ) ξ^t = 0 for
every t mod n, except possibly t = n/2 when n is even.

Proof. (3) is the absolute value of the image of the relation under the automorphism. The Fourier expansion
G(θ) = −½ Σ_(k≠0) θ^k / (|k| Y^|k|) turns (3), for a = 1 and all ξ in μ_n, into ê(t) c_t = 0 for all t, where
ê(t) = Σ_ξ e(ζ_0 ξ) ξ^t and c_t = Σ_(k ≡ t, k≠0) ζ_0^k / (|k| Y^|k|). (i) Here ζ_0 = 1 and c_t = h(t) > 0; this
needs H = μ_n. If H = μ_(n/2) (n even, 40 | n), the automorphisms are the (a, ζ_n^c) with (−1)^c = χ(a), χ the
quadratic character of Q(√10), and (3) becomes: ê(k) h(k/a) + χ(a) ê(k + n/2) h(k/a + n/2) = 0 for all k and
a. Taking a = 1 and an a with χ(a) = −1 gives two equations in ê(k), ê(k + n/2) with determinant
−h(k) h(k/a + n/2) − h(k + n/2) h(k/a) < 0. (ii) c_0 = −(2/n) log(11/10), and for 0 < t < n,
c_t = ζ_0^t (F(t) − F(n − t)) with F(x) = Σ_(m≥0) (−1)^m / ((x + nm) Y^(x+nm)), a strictly decreasing function
of x (alternating series with decreasing terms, also after differentiating). So c_t = 0 only for t = n/2. ∎

## 4. Proofs of Theorems 1, 2 and 3

By Lemma 0 it is enough to show that a relation e is zero. Suppose not, and let S be its support.

**Theorem 2** is Lemma A (i).

**Theorem 3 (and Theorem 1, the case n = 1, where no prime is bad).** Let ζ_0 be a member of S of the largest
order D, and D' the order of ζ_0^n. By Lemma P and the hypothesis there is a prime 𝔓 dividing Y − ζ_0 above a
prime number p with ord_p(10) = D' that is not bad for n. Since p ≡ 1 mod D', p does not divide D'. By
Lemma V the members of S congruent to Y mod 𝔓 are of the form ζ_0 ξ, ξ of p-power order.

- If p does not divide D, then ζ_0 ξ has order larger than D unless ξ = 1. So ζ_0 is the only member of S
  congruent to Y, and e(ζ_0) = 0 by Lemma V, a contradiction.
- If p divides D, write ζ_0 = τ ξ_0 with τ of order prime to p and ξ_0 of order p^j. Since p ∤ D', j ≤ s =
  v_p(n). The members of S congruent to Y are τξ with ξ of order p^i, and i ≤ j ≤ s because D is the largest
  order. As p divides n and is not bad, 1 ≤ s < κ_p, so Lemma W (c), case (a), gives e(ζ_0) = 0, a
  contradiction. ∎

The hypothesis is used only to find, for each ζ_0, a prime below Y − ζ_0 that has ord_p(10) = D' and is not
bad. When H = μ_n every prime with ord_p(10) = D' is available (Lemma P). When n is even and 40 | N, so that
H = μ_(n/2), the norm of Y − ζ_0 to K is ±(√10 − ω) with ω = ζ_0^(n/2), and the available primes are those
below √10 − ω. Its conjugates over Q are the numbers χ(a)√10 − ω^a, χ the quadratic character of Q(√10).

- If √10 does not lie in Q(ω), some automorphism fixes ω and sends √10 to −√10. So √10 + ω is, up to sign, a
  conjugate of √10 − ω and the two have the same norm. Their product is 10 − ω², whose norm is a power of
  Φ_(D')(10), so every prime with ord_p(10) = D' is available.
- If √10 lies in Q(ω), then 40 divides the order of ω. That order is then even, so it is 2D', and 20 | D'. If
  40 | D', the automorphisms with a ≡ 1 + D' mod 2D' send ω to −ω and fix √10, because a ≡ 1 mod 40; the
  conclusion is the same.
- If D' ≡ 20 mod 40, the automorphisms that send ω to −ω have a ≡ 21 mod 40 and χ(21) = −1, and those that fix
  ω fix √10. So √10 + ω is not conjugate to √10 − ω. Pairing a with a + D' shows that the norms of √10 − ω and
  √10 + ω are A² and B², where A is the product of the √10 − ω^a over the a mod 2D' with χ(a) = 1, B the
  product over those with χ(a) = −1, and AB = Φ_(D')(10). These are the two Aurifeuillean factors (for
  D' = 20: 3541 and 27961).

So only D' ≡ 20 mod 40 needs care, and there "blocked" must be read as: A or B, with the prime factors of D'
removed, divides n. If neither does, each of A and B has a prime p, not dividing D' and so with
ord_p(10) = D', whose exact power in it does not divide n; that power is at most p^(κ_p), so p is not bad, and
it is available for whichever factor belongs to ζ_0. For
even n and D' ≡ 20 mod 40 the order 2D' of ω divides N, so 40 | N and this reading is always the right one.
If n = 2^a 5^b no prime is bad and nothing needs checking.

## 5. Proof of Theorem 4

`base10_check.py a` lists, for n ≤ 100, the blocked orders: none for 78 values of n; the order 1 alone when
9 | n (n ≠ 99); the order 2 alone when 11 | n (n ≠ 99); the order 3 for n = 37, 74; the order 6 for n = 91;
the orders 1 and 2 for n = 99. The only prime below 100 whose order is ≡ 20 mod 40 is 61 (order 60), and no
even n ≤ 100 is divisible by it, so the remark at the end of section 4 does not come into play.

Let E be the set of ζ whose n-th power has order in 𝒟, where 𝒟 = {1}, {2}, {1, 3}, {6}, {1, 2} in the five
cases (for n = 37, 74 the order 1 is added because its only prime, 3, links it to the order 3: ζ and ζ·ω are
congruent modulo primes above 3).

**Step 1: S lies in E.** Otherwise take ζ_0 in S outside E of the largest order among those, and p, 𝔓 as in
the proof of Theorem 3; this is possible because D' is not blocked, and p is then neither bad nor, in the
cases n = 37, 74, equal to 3. A member ζ_0 ξ of S congruent to Y cannot lie in E unless ξ = 1. Write
ζ_0^n = θη with θ = (ζ_0 ξ)^n of order d in 𝒟 and η = ξ^(−n) of p-power order. If p ∤ d, then D' = d·p^t, and
p ≡ 1 mod D' forces t = 0, so D' = d lies in 𝒟, which is excluded. If p | d, then p = 3, so D' = ord_3(10) = 1
and θ = η^(−1) has 3-power order; so d = 3 and n is 37 or 74, where the order 1 lies in 𝒟: excluded again.
So the members congruent to Y lie outside E, have order at most D, and the two cases of the proof of Theorem 3
apply.

**Step 2: e vanishes on E.**

- 𝒟 = {1}: E = μ_n, and Lemma A (i) applies.
- 𝒟 = {2}: E is the coset ζ^n = −1. By Lemma A (ii), e(ζ_0 ξ) = c · ξ^(n/2) with c = 0 unless n is even.
  Let p = 11, s = v_11(n), so m = s in Lemma W (b). For τ of order prime to 11 with τ^n = −1 the number Y − τ
  divides 11 and is not a unit, so there is a prime 𝔓 above 11 with Y ≡ τ, and Lemma W (c) says that the sum
  of e over τ μ_(11^s) is zero. On that set ξ^(n/2) is constant, so c = 0. (Here N = 2n ≤ 176 is not
  divisible by 40.)
- n = 37, 74 (𝒟 = {1, 3}): E = {ρξ : ρ³ = 1, ξ^n = 1}. For j mod n put x_ρ = Σ_ξ e(ρξ) ξ^j. Above 3, for
  each ξ there is a prime with Y ≡ ξ, where v(Y − ξ) = 2 and v(Y − ξω) = v(Y − ξω²) = ½ (in units of v(3));
  Lemma V gives 2 x_1 + ½ x_ω + ½ x_(ω²) = 0. Above 37, Lemma W (b) with m = 1 gives x_ω = x_(ω²) = 0 when
  37 | j. Lemma A with a ≡ 1 mod n, a ≡ ±1 mod 3 gives Σ_ρ x_ρ γ_j(ρ^(±1)) = 0. Together: x = 0 if
  A_j = Σ_(k ≡ j, k≠0) (k/3) / (|k| Y^|k|) and B_j = Σ_(k ≡ j, k≠0) s(k) / (|k| Y^|k|) are not zero, where
  (k/3) is the Legendre symbol and s(k) = 1 if 3 | k, −1 otherwise. For 37 ∤ j they are not zero
  (`base10_check.py d`: at least 3.4 · 10^(−4) in absolute value, computed with error below 10^(−69)). For
  37 | j, x_ω = x_(ω²) = 0 and the first equation gives x_1 = 0.
- n = 91 (𝒟 = {6}): E = {ρξ : ρ = e^(±iπ/3), ξ^91 = 1}, x_ρ as before. Above 7 and above 13, Lemma W (b) with
  m = 1 gives x_ρ = 0 when 7 | j or 13 | j. Lemma A with a ≡ 1 mod 91, a ≡ ±1 mod 6 gives two equations with
  determinant γ_j(ρ)² − γ_j(ρ̄)² = 4i · Re γ_j(ρ) · Im γ_j(ρ), not zero for j prime to 91 (computed: both parts
  at least 2.1 · 10^(−4) in absolute value).
- n = 99 (𝒟 = {1, 2}): E = {±ξ : ξ^99 = 1}, x_± = Σ_ξ e(±ξ) ξ^j. Above 3 (m = 1), x_+ = 0 when 3 | j; above
  11 (m = 1), x_− = 0 when 11 | j. Lemma A for all a gives x_+ γ_r(1) + x_− γ_r(−1) = 0 for every r in the
  class of j modulo units. For j prime to 99, r = 1 and r = 2 have determinant 0.9329, not zero. For the other
  j one unknown is already zero and γ_r(1) > 0, γ_r(−1) ≠ 0 (as in Lemma A (ii)) give the other. ∎

## 6. Checks by computer

`python3 base10_check.py` (sympy, mpmath and numpy; a minute or two) prints:

- a: the primes p with ord_p(10) = d for d ≤ 24, the exponents κ_p, and the blocked orders for n ≤ 100;
- b: five tests of Lemma W through units. (Y − ζ)/(Y − ζ') is a unit exactly when the lemma says the two
  factors have the same valuations everywhere: not for n = 3 (ζ = 1, ζ' = ω), yes for n = 9 with the same
  pair, no for n = 9 with ζ' of order 9, yes for n = 11 with ζ = −1, ζ' = −ζ_11, no for n = 7. All five agree;
- c: integer-relation searches (PSLQ, 250 digits, coefficients up to 10^4). Two controls: in base 2 with
  sixth roots of unity it finds π = −6 arg(1 − ζ_6/2), the relation that Bang's theorem allows because 2^6 − 1
  has no primitive prime; in base √2 with eighth roots it finds π = −4 arg(1 − ζ_8/√2), the classical binary
  formula. In base 10^(1/n) it finds nothing in fifteen cases with n = 1, 2, 3, 4, 5, 6, 9, 11;
- d: the numbers A_j, B_j, γ_j and the determinant used in section 5;
- e: for section 8. The orders that can be blocked for some n ≤ 10^6 (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 14, 18,
  and 20 for even n, through its Aurifeuillean factors 3541 and 27961); the sizes used in Lemma L; the criteria
  (C) and (C') for all 230,536 root degrees n ≤ 10^6 that have a blocked or linked order (the largest value, in
  units of the bound, is 0.074, at n = 11); and two numerical cross-checks that do not use Lemmas D and D'. For
  n ≤ 400 and each of 9,222 pairs (n, j) with j prime to n, the equations of Lemma A, set up for a few dozen
  automorphisms, have no solution but zero (smallest ratio of singular values 0.006). For the even n ≤ 1000
  with √10 in the field, the same holds for 240 pairs (n, j) with j prime to n/2 (smallest ratio 0.025).

A search that finds nothing proves nothing; part c is there to catch a wrong theorem, not to support a right
one. Parts a, b and d check the statements the proofs rest on, and part e checks the conclusion of Lemma D by
other means.

**Independent check, 29 December 2026.** A second AI instance was given this note without its history and
asked to find the error. Working with programs of its own (it did not use `base10_check.py`), it reported no
error in any step. Among the things it confirmed: Lemma W, through Newton polygons, for p = 3, 7, 11, 13, 37
and 487; the two Aurifeuillean factors at d = 20, 60, 100 and 140, from the Galois action; the counts and the
largest values of (C) and (C') up to n = 10^6; and, from the full systems of equations of Lemma A rather than
a sample, that the only solution is zero in every part with j prime to |H|, for all n ≤ 400 that have a
blocked order and for n = 220, 360, 440, 720 and 880. It also checked that the argument does not prove too
much. In base 2 and base 3, where relations exist, it fails at a named hypothesis each time: 2^6 − 1 has no
primitive prime; √2 − ζ_8 is a unit; Φ_2(3) = 4 has only the prime 2, and (C) is false there.

Its corrections, made in this version: the range of the inequality φ(d) ≥ d^(2/3) in Lemma L (d > 42, not
d > 30); the argument at the end of section 4, which had only been asserted; the order 20, missing from the
list in part e; two steps of Lemma W and two of Lemmas D and L, spelled out; "five lemmas" in section 8; and a
wrong remark in section 7, which said that relations exist for all bases 2^s − 1 (they are known only for
2 and 3). The statement of Theorem 3 now spells out its extra condition for d ≡ 20 mod 40; no theorem claims
more or less than before.

## 7. What is left, and earlier work

**What is left.** A qualified referee, first of all. Theorem 5 rests on Lemmas S, I, D, D' and L of section 8,
each of them short; an error in any one would bring the result back to Theorem 4. Beyond that: other bases.
The method needs a base that is not a proper power (Lemma K); Bang's theorem without exceptions, which fails
for base 2 and, at order 2, for the bases 2^s − 1; every prime it uses to be odd, which holds here only because
2 divides 10; and the sizes in Lemmas P and L, which are specific to 10. Relations do exist in base 2 and in
base 3, where √2 − ζ_8 and √3 − ζ_12 are roots of unity. Whether any other base has one is not settled here.
Also left: other constants, such as log 2 and log 5, added to the independent set; and formulas of higher
degree, about which nothing is said here.

**Earlier work.**

- Borwein, Borwein and Galway (2004), Theorem 7: for b > 2 not a proper power there is no Q-linear b-ary
  Machin-type BBP arctangent formula for π, that is, π is not a rational combination of the numbers
  Im ln(b^m − i). In the notation here those are combinations of the L_ζ with n = 1 and ζ of order dividing
  4m. Theorem 1 is the same statement for b = 10 with all roots of unity and algebraic coefficients, proved by
  their method (Bang's theorem) plus Baker's theorem. Their research problem (10) writes L(1, b, n, j) as a
  combination of the numbers ln(1 − ζ_n^r b^(−1/n)), which is the passage from (1) to (2) above, asks whether
  their techniques can decide when a constant is a linear combination of the L(1, b^m, n, j) with b, and
  perhaps n, fixed, and remarks that this would probably need a good understanding of the fields
  Q[ζ_n, b^(1/n)]. Theorems 2 to 5 concern that problem for b = 10. Their problem (7) points to Schinzel's
  generalisation of Zsigmondy's theorem as the tool; Lemma W is where that tool stops working here, and
  Lemma D is what replaces it.
- Bailey's compendium of BBP-type formulas (edition of 8 April 2023) says in its introduction that the 2004
  paper showed there are no degree-1 BBP-type formulas for π other than those whose base is a power of two.
  The paper's Theorem 7 is narrower: it is about Machin-type arctangent formulas. For base 10, Theorem 5
  would supply the broader statement.
- D. Kulik (2026, self-published) reduces the zero relations of the "frame" (b, N), that is of formula (1)
  with base b and period N, to products of the numbers 1 − 1/α over the roots α of x^N − b, the same
  reduction as Lemma 0, and reports a sieve that excludes most frames with b ≤ 320 and N ≤ 9. He states
  that this does not answer problem (10). Only a catalogue copy of the abstract and opening pages was read;
  the record has since been removed from the repository where it was posted (seen 29 December 2026).
- Schinzel (1974) proved that A^k − B^k has a primitive prime divisor in a number field for all k beyond a
  bound depending on the degree. Lemma W describes, for A = 10^(1/n) and B = 1, where the exceptions are.
- Searches on 28 and 29 December 2026 (OpenAlex, SciSpace, Consensus, the web; zbMATH's own search could not
  be reached, MathSciNet needs a subscription) found no statement of Theorems 2 to 5 or of Lemmas W and D.
  The tools are standard, and an expert may well know them. Until someone qualified has read this note, none
  of it should be called new or proved.

## 8. Every root degree (Theorem 5)

The proof is by induction on n. It uses sections 2 to 4 and five lemmas (S, I, D, D' and L). Relations are now allowed complex
values: e is a *complex relation* if Σ_ζ e_ζ ⊗ (1 − ζ/Y) = 0 in the multiplicative group of the algebraic
numbers tensored with C. Complex relations form the complex span of the integer ones, and Lemmas V, W and A,
being linear, hold for them. n is settled exactly when 0 is the only complex relation.

**8.1 The orders that valuations cannot separate.** Let Φ*_d be Φ_d(10) with the prime factors of d removed.
It is the product of p^(κ_p) over the primes p with ord_p(10) = d, so d is blocked for n exactly when Φ*_d
divides n. For even n and d ≡ 20 mod 40 call d blocked also when one of the two Aurifeuillean factors of
Φ_d(10), with the prime factors of d removed, divides n. Let 𝒟(n) be the smallest set of orders that contains
the blocked ones and, with each member d', every d = d'/p^t (t ≥ 1) for which p is a prime with ord_p(10) = d
that is not bad for n. Every member of 𝒟(n) divides a blocked order. Let Ω be the set of roots of unity whose
order lies in 𝒟(n), D the least common multiple of 𝒟(n), and E(n) the set of ζ with ζ^n in Ω: a union of |Ω|
cosets of μ_n, contained in μ_(nD).

**Lemma S.** The support of every relation lies in E(n).

Proof. Otherwise let ζ_0 be a member of the support outside E(n) of the largest order among those, and D'
the order of ζ_0^n. As D' is not in 𝒟(n), it is not blocked, so by Lemma P (and the end of section 4) some
prime 𝔓 dividing Y − ζ_0 lies above a prime p with ord_p(10) = D' that is not bad; and by the definition of
𝒟(n), no D'p^t with t ≥ 1 lies in 𝒟(n). A member of the support congruent to Y mod 𝔓 is ζ_0 ξ with ξ of
p-power order, and (ζ_0 ξ)^n has order D'p^t for some t ≥ 0, since p ∤ D'. So it lies outside E(n) and has
order at most that of ζ_0, and the two cases in the proof of Theorem 3 give e(ζ_0) = 0. ∎

**8.2 Splitting by characters.** Take N = nD from now on. Translation by ξ in H (replace e(ζ) by e(ζξ)) maps
complex relations to complex relations, because it is the action of an element of Gal(L/K). So every complex
relation is the sum of its parts e_j, j modulo |H|, where e_j(ζξ) = ξ^(−j) e_j(ζ) for ξ in H, each part is a
complex relation, and each is supported in E(n) if e is.

**Lemma I.** Let e be a complex relation with e(ζξ) = ξ^(−j) e(ζ) for all ξ in H, and let g > 1 be a common
divisor of j and |H|. If the root degree n/g is settled, then e = 0.

Proof. e is constant on the cosets of μ_g, and Π_(ξ in μ_g) (1 − ζξ/Y) = 1 − ζ^g/Y^g with Y^g = 10^(g/n).
So the values of e on these cosets form a complex relation for the root degree n/g, and different cosets
give different ζ^g. ∎

**8.3 Dominance.** For a complex relation e put ê(k) = Σ_ζ e_ζ ζ^k.

**Lemma D.** Let H = μ_n, let j be prime to n, and let e be a complex relation supported in E(n) with
e(ζξ) = ξ^(−j) e(ζ) for ξ in μ_n. Let h be the largest divisor of D that is prime to n. If h < n and

    √|Ω| · h · ( Y^(2h)/(n − h) + 1/(n + h) ) < 9,                                           (C)

then e = 0.

Proof. By (3) and the Fourier expansion of G, for every a prime to nD and every r mod n,

    Σ_(k ≡ r mod n, k ≠ 0) ê(ak) / (|k| Y^|k|) = 0.                                           (4)

For each ω in Ω fix ζ_ω with ζ_ω^n = ω and put y_ω = n·e(ζ_ω), ‖y‖ = Σ|y_ω|. Then ê(k) = 0 unless
k ≡ j mod n, and for k ≡ j mod n, ê(k) = X(k) := Σ_ω y_ω ζ_ω^k. So |ê(k)| ≤ ‖y‖ for every k, and X has
period nD. For k = j + nt, X(k) = Σ_ω (y_ω ζ_ω^j) ω^t is a combination of |Ω| different characters of Z/D, so
by Parseval the mean of |X(j + nt)|² over t is Σ|y_ω|² ≥ ‖y‖²/|Ω|. Choose t_0 with |X(M)| ≥ ‖y‖/√|Ω|,
M = j + nt_0. Since M is prime to n, g = gcd(M, nD) divides D and is prime to n, so g ≤ h, and there is an
a prime to nD with ag ≡ M mod nD (M/g is a unit modulo nD/g, and units lift to units modulo nD). In (4) with this a and r = g, the term k = g equals X(M)/(g Y^g). The
other terms have |k| = nt − g or nt + g with t ≥ 1, and each is at most ‖y‖/(|k| Y^|k|) in absolute value;
since Y^n = 10, their sum is at most ‖y‖ (Y^g/(n − g) + Y^(−g)/(n + g))/9. Hence

    ‖y‖ / (√|Ω| g Y^g)  ≤  ‖y‖ ( Y^g/(n − g) + Y^(−g)/(n + g) ) / 9,

which contradicts (C), whose left side increases with h, unless y = 0. ∎

**Lemma D' (when √10 lies in the field).** Let n be even and 40 | nD, so that H = μ_(n/2). Let j be prime to
n/2, e a complex relation supported in E(n) with e(ζξ) = ξ^(−j) e(ζ) for ξ in μ_(n/2), and h the largest
divisor of 2D prime to n/2. If h < n/2 and

    √(2|Ω|) · h · Y^h · ( Y^h/(n/2 − h) + Y^(−h)/(n/2 + h) ) < √10 − 1,                        (C')

then e = 0.

Proof. The automorphisms are the (a, ζ_n^c) with (−1)^c = χ(a). For fixed a, (3) holds for all c of one
parity, which gives (4) with the classes taken modulo n/2 and each term multiplied by a number of absolute
value 1. E(n) is a union of 2|Ω| cosets of μ_(n/2), X has period nD, Parseval over Z/2D gives
|X(M)| ≥ ‖y‖/√(2|Ω|) for some M = j + (n/2)t_0, and g = gcd(M, nD) divides 2D and is prime to n/2. The other
terms now have |k| = (n/2)t ∓ g, and their sum is at most ‖y‖ (Y^g/(n/2 − g) + Y^(−g)/(n/2 + g))/(√10 − 1). ∎

**8.4 Sizes.**

**Lemma L.** (i) Φ*_d ≥ 3.17 · d √(1 + d) for every d ≥ 1. (ii) If 5 | d, then Φ*_d ≥ 6 d √(1 + d), and the
same holds for each Aurifeuillean factor of Φ_d(10), freed of the prime factors of d, when d ≡ 20 mod 40.
(iii) (C) and (C') hold for every n for which 𝒟(n) is not empty.

Proof. (i), (ii): for d ≤ 60, and for the Aurifeuillean factors with d = 20 and 60, by computation
(`base10_check.py e`; the smallest value in (i) is 11/(2√3) = 3.175, at d = 2). For larger d use
Φ_d(10) ≥ 9^φ(d), each Aurifeuillean factor ≥ (√10 − 1)^φ(d), Φ*_d ≥ Φ_d(10)/d and φ(d) ≥ d^(2/3) (true
for d > 42; the exceptions are 2, 3, 4, 6, 10, 12, 18, 24, 30 and 42, because φ(d)/d^(2/3) is multiplicative
and only its factors at 2, 4 and 3 are below 1). (iii): let B_1, …, B_m be the blocked orders. The numbers Φ*_(B_i), or the Aurifeuillean factors
in their place, are pairwise coprime and divide n, D divides Π B_i, and |Ω| ≤ Σ_i Σ_(d | B_i) φ(d) = Σ B_i
≤ Π (1 + B_i). So n ≥ 3.17 · D √|Ω| by (i). In (C), h ≤ D gives h/n ≤ 1/3.17, so h < n, Y^(2h) ≤ 10^(0.631)
< 4.28 and n − h ≥ 0.684 n, and the left side is at most 7.26 · √|Ω| h/n ≤ 2.29 < 9. In (C') put
v = 2h/n ≤ 4D/n; the left side is √(2|Ω|) · v · (10^v/(1 − v) + 1/(1 + v)). For n ≥ 12 D√|Ω| we have v ≤ 1/3,
so h < n/2, and the left side is at most (5.66/12) · 3.98 = 1.88 < √10 − 1 = 2.16. And n ≥ 12 D√|Ω| holds there: n is even and nD is divisible by 5; if
5 | n then 10 Π Φ*_(B_i) divides n and n ≥ 31.7 D√|Ω|; if not, 5 divides some B_i, and by (ii)
n ≥ 2 · 6 · D√|Ω|. ∎

**Proof of Theorem 5.** Suppose every root degree below n is settled, and let e be a relation for n. By
Lemma S its support lies in E(n). If 𝒟(n) is empty, e = 0. If not, split e into its parts e_j (8.2). The parts
with j not prime to |H| vanish by Lemma I and the induction hypothesis. The others vanish by Lemma D or D',
whose hypotheses hold by Lemma L. So e = 0, and n is settled by Lemma 0. ∎

Checks of this section by computer: section 6, part e. In addition, a search for integer relations among π
and the angles arg(1 − ζ/Y), with coefficients up to 1000, found none for n = 9 with ζ of order dividing 36
and for n = 11 with ζ of order dividing 44, two cases in which valuations alone do not decide.

A later search by lattice reduction (LLL on the real and imaginary parts of πi and of all the L_ζ with
ζ^M = 1, to 9(M + 1) digits) found no relation for (n, M) = (9, 36), (11, 44), (18, 36), (22, 44), (27, 54),
(33, 66), (36, 72), (37, 111) and (45, 90), in each of which the roots of unity of order dividing M include
all of E(n), nor for (n, M) = (2, 80), (2, 120), (4, 80), (6, 120), (8, 40), (10, 40), (20, 80) and (40, 40),
where √10 lies in the field. A relation that it missed would need a coefficient vector longer than 7 · 10^15.
The search program is not yet in this repository.

## 9. References

- J. M. Borwein, D. Borwein, W. F. Galway, Finding and excluding b-ary Machin-type individual digit formulae,
  Canadian Journal of Mathematics 56 (2004), 897–925. https://doi.org/10.4153/CJM-2004-041-2
- A. Baker, Linear forms in the logarithms of algebraic numbers, Mathematika 13 (1966), 204–216.
  https://doi.org/10.1112/S0025579300003971
- K. Zsigmondy, Zur Theorie der Potenzreste, Monatshefte für Mathematik und Physik 3 (1892), 265–284
  (contains Bang's theorem of 1886). https://doi.org/10.1007/BF01692444
- A. Schinzel, Primitive divisors of the expression A^n − B^n in algebraic number fields, Journal für die
  reine und angewandte Mathematik 268/269 (1974), 27–33. https://doi.org/10.1515/crll.1974.268-269.27
- D. H. Bailey, A compendium of BBP-type formulas for mathematical constants (edition of April 2023).
  https://www.davidhbailey.com//dhbpapers/bbp-formulas.pdf
- D. A. Kulik, The Reader and the Frame (August 2026, self-published; removed from Zenodo since). Catalogue copy:
  https://scispace.com/papers/the-reader-and-the-frame-the-annihilator-lattice-of-the-lvnka6r6uc2c?utm_source=claude&utm_medium=tool
