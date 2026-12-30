# Why the printed digits are right: error bounds

Status: written out in full on 29 December 2026. It has been checked by computer where a check is possible
(section 7) but has not been read by anyone other than its author.

Of the programs it describes, gbbp4.c is in the main folder. gpp2.c, gfar.py, gcompare.py and
certified_reader.py were added on 30 December 2026 in the folder gpp/, in a later version than the one this note
was written for: gpp/README.md says what was added since. Those additions change how the exact residues are
found, not the rounding step of section 4. gpp1.c is not in the repository; gpp2.c built with -DGPP_NOFP does
the same job.

Notation: β = −2 + i, |β| = √5. For a position P put n = P − 1. For a constant
C = Σ_{k≥1} c_k / (k β^k) with numerators c_k ∈ Z[i] that depend only on k mod 4, the digits of C from
position P on are the digits of the point

    z = β^n C  mod Z[i]  =  head + tail,   head = Σ_{k≤n} c_k β^(n−k) / k  mod Z[i],   tail = Σ_{k>n} c_k β^(n−k) / k.

Every program computes an approximation z̃ of z. The claim "these digits are right" has two halves:

1. a bound |z̃ − z| ≤ ε (modulo Z[i]) for the program that was used (sections 2 to 5);
2. a way of reading digits that is valid for every point within ε of z̃ (section 1).

Neither half covers a faulty processor, a compiler bug or a slip in the code. Those are what the second run is
for (section 6).

## 1. Reading the digits (certified_reader.py)

Digits are 0..4. Let F be the set of all fractional parts Σ_{j≥1} d_j β^(−j).

**Lemma 1.** F lies in the closed disk with centre c = 2/(β − 1) = −0.6 − 0.2i and radius ρ = 2/(√5 − 1) < 1.6181.

*Proof.* Write d_j = 2 + e_j with |e_j| ≤ 2. Then Σ 2 β^(−j) = 2/(β − 1) and |Σ e_j β^(−j)| ≤ 2 Σ 5^(−j/2) = ρ. ∎

**Theorem 1.** Let x be a point and ε ≥ 0. Let y be any point with |y − x| ≤ ε and let
y = g + Σ_{j≥1} d_j β^(−j) be any expansion of y (g ∈ Z[i]). Put v_0 = x − g and v_j = β v_(j−1) − d_j. Then
|v_j − c| ≤ ρ + |β|^j ε for every j ≥ 0.

*Proof.* Put u_0 = y − g and u_j = β u_(j−1) − d_j. Each u_j is the fractional part d_(j+1) d_(j+2) ..., so it lies
in F and |u_j − c| ≤ ρ by Lemma 1. By induction v_j − u_j = β^j (x − y), so |v_j − u_j| ≤ |β|^j ε. ∎

The reader starts from all g with |x − g − c| ≤ ρ + ε and, level by level, keeps every digit d for which the
inequality of Theorem 1 holds. By the theorem the true chain of every point of the ball, in every one of its
expansions, is among the chains kept. So a digit that all kept chains share at some level is a digit of all of
them. The arithmetic is exact (rational numbers); √5 and ρ are replaced by upper bounds, which can only keep
more chains. The reader may stop at any level; it stops when |β|^j ε passes 1/2.

Nothing here depends on how the tile F looks, only on Lemma 1.

## 2. The split over prime powers (gpp1, gpp2)

**Lemma 2 (partial fractions).** Let k = q_1 ⋯ q_t be the factorisation of k into powers of distinct primes
and x ∈ Z[i]. Then x/k ≡ Σ_i (x u_i mod q_i) / q_i (mod Z[i]), where u_i is the inverse of k/q_i modulo q_i.

*Proof.* Σ_i u_i (k/q_i) ≡ 1 modulo every q_i, hence modulo k. Multiply by x/k. ∎

So, with G_r = Σ_{k≤n, k≡r (4)} β^(n−k)/k,

    G_r ≡ Σ_q X_(q,r) / q,     X_(q,r) = Σ_{j ≤ n/q, p∤j, qj≡r (4)} β^(n−qj) j^(−1)  mod q,

the outer sum over all prime powers q = p^a ≤ n, and head = Σ_r c_r G_r.

**Lemma 3 (Frobenius).** For a prime p other than 2 and 5, β^p ≡ β (mod p) if p ≡ 1 (mod 4), and
β^p ≡ conj(β) (mod p) if p ≡ 3 (mod 4).

*Proof.* (a + bi)^p ≡ a^p + b^p i^p ≡ a + b i^p (mod p), and i^p = i or −i according to p mod 4. ∎

Hence for q = p, with M = ⌊n/p⌋ and β' = β^p mod p,

    X_(p,r) = β^(n mod p) · Σ_j β'^(M−j) j^(−1)   (mod p):

one long power per prime, then M short steps. If M ≥ 4p the summand has period 4p in j, and the sum is one
period times a geometric sum, plus a remainder. Prime powers p^a with a ≥ 2, and p = 2 and 5, use the first
formula for X directly (with the same period argument, period lcm(4, q)).

Grouping a digit-extraction sum by prime powers, so that each prime needs one long power, is Robert Smith's and
Prajay Basu's method (2026) for binary BBP-type series; the partial-fraction split itself is older (Plouffe's
and Bellard's algorithms for decimal digits use it). Lemma 3 is what replaces their Euler-criterion step in Z[i].

## 3. The exact program (gpp1; gpp2 built with -DGPP_NOFP)

All residues are computed in integer arithmetic: Montgomery multiplication modulo an odd prime below 2^62,
128-bit products reduced modulo q for prime powers. A floating-point number appears in one place only, as a
guess for a small quotient (`redsmall`), and the guess is corrected by exact comparisons. Inverses come from
1/x ≡ −⌊p/x⌋ · (p mod x)^(−1) (mod p) and, for prime powers, from Euclid's algorithm.

So every X_(q,r) is exact, and the only rounding is the last step: each of its two parts x (0 ≤ x < q) is added
as ⌊x · 2^128 / q⌋ / 2^128, which is below x/q by less than 2^(−128).

**Bound 3.** Let N be the number of prime powers q ≤ n. Each of the eight computed sums (G_r, real and
imaginary part) is too small by at most N · 2^(−128). For a constant with numerators c_r put
W = Σ_r (|Re c_r| + |Im c_r|). Then each part of the computed head is within W · N · 2^(−128) of the true one.

W is 20 for π, 6 for log 2, 12 for log 5 and 8 for 2 arctan(1/2). At n = 10^13, N < 3.5 · 10^11, so the bound
for π is below 2^(−85).

## 4. The fast program (gpp2)

Primes p with p² > n are handled in double precision; everything else uses the exact routines of section 3.
All residues are integers stored in doubles. Two facts carry the whole analysis.

**Lemma 4 (exact reduction).** Let a, b, m be integers held in doubles, m > 0, and im the double nearest to
1/m. Let h = fl(a·b), l = fma(a, b, −h), q = rint(fl(h · im)) and r = fma(−q, m, h) + l. Then r = a·b − q·m
exactly, provided |a·b − q·m| < 2^53, and

    |r| ≤ m/2 + 1.5 · 2^(−52) · |a·b| · (1 + 2^(−52)).

*Proof.* l is the rounding error of the product, which a fused multiply-add returns exactly, so h + l = a·b.
im = (1/m)(1 + δ) and fl(h·im) = h·im·(1 + δ') with |δ|, |δ'| ≤ 2^(−53), and rounding to an integer moves
by at most 1/2, so |q − h/m| ≤ 1/2 + |h/m| · 2^(−52)(1 + 2^(−54)). Hence |h − q m| ≤ m/2 + |h| 2^(−52)(1 + 2^(−54)).
h − q m is an integer below 2^53 in size, so the fused multiply-add returns it exactly, and adding the
integer l is exact too. Finally |l| ≤ 2^(−53) |a·b| (1 + 2^(−53)). ∎

**Lemma 5 (the squaring loop).** In the loop that computes β^e, write A + Bi for the current residue. If
|A|, |B| ≤ 3ρm before a step, then after it |A|, |B| ≤ 3ρ'm with ρ' = 1/2 + 27 ρ² m 2^(−52) (1 + 2^(−52)).
For m < 2^44 the sequence started at ρ = 1/2 stays below 0.53.

*Proof.* The step forms P = (A + B)(A − B) mod m and Q = 2A·B mod m by Lemma 4. |(A+B)(A−B)| = |A² − B²| ≤ 9ρ²m²
and |2AB| ≤ 18ρ²m², so |P|, |Q| ≤ ρ'm. The new residue is P + Qi, or (−2P − Q) + (P − 2Q)i, of size at most 3ρ'm.
For m < 2^44, 27 m 2^(−52) < 0.1055, and ρ ↦ 1/2 + 0.1055 ρ² (1 + 2^(−52)) maps [0.5, 0.53] into itself. ∎

For moduli from 2^44 up to the program's limit 2^47 the bound of Lemma 5 no longer closes, so there the program
reduces A and B once more after each multiplication by β. Then |A|, |B| ≤ ρm at every step, the products are at
most 2ρ²m², and ρ' = 1/2 + 3ρ²m2^(−52) stays below 0.53 for m < 2^47. (Below 2^44 both loops give the same
sums, bit for bit, in every test.) The limit 2^47 itself comes from the next item: 1 + p·t must stay below 2^53.

All sums formed along the way (A + B, 2A, −7x ± 24y + 1/j and so on) are integers below 2^53, so they are exact.
The other steps are direct uses of Lemma 4:

* 1/j mod p for j ≤ 64: the integer (1 + p·t)/j with t = −(p mod j)^(−1) mod j from a table; 1 + p·t < 2^53 because t < 64 and p < 2^47.
* 1/j mod p for larger j: products of consecutive j, one inverse per block by Fermat's theorem (p is prime), then
  the inverses in reverse order.
* The short sum T ← T·β'^4 + 1/j per class of j mod 4, with β'^4 = −7 ∓ 24i.
* X = E · S and w = X · 2^64 mod p.

The fraction uses x/p ≡ w/(2^64 p) − (w p^(−1) mod 2^64)/2^64 (mod 1) with |w| ≤ 0.57 p. The second term is exact.
The first is rint(fl(fl(w·im)·2^62)), off by at most 0.57 · 2^62 · 2^(−52)(1 + 2^(−52)) + 1/2 < 585 units of 2^(−126).

**Bound 4.** Each fraction is within 2340 · 2^(−128) of x/p. So each part of the computed head is within
2340 · W · N · 2^(−128) of the true one. The scripts use the radius ε = 1.5 · 2340 · W · N · 2^(−128) + 3 · 10^(−60);
the factor 1.5 turns a bound on both parts into a bound on the distance, and the last term covers the tail,
which is summed to 70 decimals and rounded down to 60.

At n = 10^13 this gives ε < 2^(−73) for π.

## 5. The term-by-term program (gbbp4)

It computes c_k β^(n−k) mod k for one k after another and adds x/k. Per term and part:

* reference routine: plain integer arithmetic, error below 2^(−128) (the floor of the fraction);
* floating-point build: the same Lemma 4 and Lemma 5, and the same fraction step: at most 2340 · 2^(−128);
* AVX-512 build: 52-bit Montgomery arithmetic with residues kept in [0, 6m]. The fraction is taken from a
  104-bit reciprocal of m, and what is dropped is below 6m · 2^(−156) per term (always in the same direction),
  plus less than 2^(−128) each time the partial sums are folded, once per 256 batches.

`certify_runs.py` adds these up over the ranges of k that each saved line covers, with the numerators applied
(the weights are 8, 2 and 8 for k ≡ 1, 2, 3 mod 4, and 3 more for the final multiplication by β), and uses five
times the bound for one part as the radius. For the saved runs this gives 2^(−70.3) and 2^(−71.9) at 10^12 and
2^(−69.1) for the first run at 10^13. The first run at 10^11 was made with an older program (gbbp3) for which
no bound has been worked out; the second run at 10^11 has one.

## 6. What the bounds do not cover, and what does

The bounds assume that the code does what it says and that the machine computes correctly. Against that:

* every result is computed twice, the second time for a position 13 places later. The sums of the two runs must
  satisfy (run 2) = β^13 · (run 1) + a few extra terms, piece by piece (`compare_runs.py`, `gcompare.py`), and the
  digits that both runs certify must agree where they overlap. For the term-by-term program (gbbp4) this tests
  every term, because every term gets a new exponent;
* for the grouped programs (gpp1, gpp2) the shifted run tests less. A prime p contributes
  β^(n mod p) · S(p, M) / p, where the cofactor sum S depends only on p and M = ⌊n/p⌋. Thirteen positions later
  almost every prime has the same M, so S is the same number in both runs: the comparison tests the powers
  β^(n mod p) and cannot see an error in S that repeats. A grouped run therefore also needs a check that computes
  the cofactor sums another way: the term-by-term program, or the exact-arithmetic build (`gfar.py --exact`) at
  the shifted position, which follows the same formula through separate integer code. Only the sum over
  k ≡ 0 mod 4 depends on this for its confirmation where π is known from gbbp4: an error confined to one of the
  other three class sums changes π's combination of them;
* the two programs share no arithmetic: gbbp4 works term by term, gpp1/gpp2 prime by prime. At 10^7, 10^9 and
  10^10 they give the same digits of π. For log 2, log 5 and 2 arctan(1/2) the term-by-term sums were computed
  too (the even k by gbbp4's reference routine, since its fast routine leaves out k ≡ 0 mod 4): at positions
  20,001, 10^7, 10^9 and 10^10 all four constants agree with the grouped program, the largest differences being
  1.7 · 10^(−30) at 10^9 and 2.0 · 10^(−28) at 10^10;
* the first 13 million digits of π in base −2 + i, computed directly from π with no digit extraction at all,
  contain the 24 published digits at position 10^7.

## 7. Checks by computer

* gpp1 against exact rational arithmetic (Python fractions, k by k) for 31 values of n up to 5000, chosen to hit
  every branch (powers of 2, 3 and 5, n just below and above squares): largest difference 7 · 10^(−37), which is
  what the floors allow.
* gpp2 against the exact build for n up to 2 · 10^7 and for a range with long cofactor sums at n = 10^9: largest
  difference 2 · 10^(−33), far inside Bound 4.
* The sum for π against gbbp4's, a program that shares no arithmetic with these: gpp1 at five positions up
  to 3 · 10^8 (differences 7 · 10^(−36) to 1.1 · 10^(−30)), gpp2 at 10^6 and 10^8 (8 · 10^(−34), 1.3 · 10^(−31)).
* The number of prime powers the program reports equals π(n) plus the number of higher prime powers at
  n = 10^9 − 1 (50,847,534 + 3,689) and n = 10^10 − 1 (455,052,511 + 10,084). So the sieve hands every prime to the
  arithmetic exactly once.
* The reader: for 40 random 240-digit numbers in base −2 + i and 20 random 160-digit numbers in base −3 + i,
  the certified digits were always a correct prefix of the number's digits.
* The 13 million digits of π in base −2 + i computed directly (`complex_base_pi_stats.py`, no digit extraction)
  contain the published digits at position 10^7.

## 8. What is still open

* Nobody else has read this.
* A bound for gbbp3 (only the first run at 10^11 depends on it; that position is confirmed by a gbbp4 run).
* A machine-checked version. For binary digit extraction such proofs exist (Bertot, Rideau and Théry 2017;
  Taylor 2026; Basu 2026); for this base there is none.
