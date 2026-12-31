import Mathlib

/-!
# The base −2 + i formula for π, checked in Lean

Part 2: the closing step of the proposition in `UNIQUENESS.md`, section 3, and the
arithmetic facts its proof quotes.

* `exponent_step`: if α_{−1}^x α_i^y α_{−i}^z has absolute value 1 (as any root of unity
  does), then (x, y, z) = t (1, −2, 1). This is the last paragraph of section 3,
  proved from absolute values alone.
* `factor_*`: β + 1 = i (1+i), β − i = i (1+i)², β + i = (1+i)³ in ℤ[i].
* `table_*`: the twenty norms N(Φ_m(uβ)) of section 4, each larger than m².
* `det_period_four`: the determinant behind part (d) is −128i, so it is not 0.
-/

open Complex

namespace PiComplexBase

/-! ### Valuations of small rationals -/

instance : Fact (Nat.Prime 5) := ⟨by norm_num⟩

lemma v2_nat (n k : ℕ) (h : n = 2 ^ k) : padicValRat 2 (n : ℚ) = k := by
  rw [← padicValRat_of_nat, h, Nat.multiplicity_prime_pow]

lemma v5_nat (n k : ℕ) (h : n = 5 ^ k) : padicValRat 5 (n : ℚ) = k := by
  rw [← padicValRat_of_nat, h, Nat.multiplicity_prime_pow]

lemma v_zero (p n : ℕ) [Fact p.Prime] (h : ¬ p ∣ n) : padicValRat p (n : ℚ) = 0 := by
  rw [← padicValRat_of_nat, multiplicity_eq_zero_of_not_dvd h]; simp

/-- If (2/5)^x (4/5)^y (8/5)^z = 1 then (x, y, z) = t (1, −2, 1). -/
lemma rat_exponents (x y z : ℤ)
    (h : (2 / 5 : ℚ) ^ x * (4 / 5 : ℚ) ^ y * (8 / 5 : ℚ) ^ z = 1) : y = -2 * x ∧ z = x := by
  have n1 : (2 / 5 : ℚ) ^ x ≠ 0 := zpow_ne_zero _ (by norm_num)
  have n2 : (4 / 5 : ℚ) ^ y ≠ 0 := zpow_ne_zero _ (by norm_num)
  have n3 : (8 / 5 : ℚ) ^ z ≠ 0 := zpow_ne_zero _ (by norm_num)
  have h2 := congrArg (padicValRat 2) h
  have h5 := congrArg (padicValRat 5) h
  rw [padicValRat.mul (mul_ne_zero n1 n2) n3, padicValRat.mul n1 n2, padicValRat.zpow,
    padicValRat.zpow, padicValRat.zpow, padicValRat.one] at h2 h5
  rw [padicValRat.div (by norm_num) (by norm_num), padicValRat.div (by norm_num) (by norm_num),
    padicValRat.div (by norm_num) (by norm_num)] at h2 h5
  have a2 : padicValRat 2 (2 : ℚ) = 1 := by exact_mod_cast v2_nat 2 1 rfl
  have b2 : padicValRat 2 (4 : ℚ) = 2 := by exact_mod_cast v2_nat 4 2 rfl
  have c2 : padicValRat 2 (8 : ℚ) = 3 := by exact_mod_cast v2_nat 8 3 rfl
  have d2 : padicValRat 2 (5 : ℚ) = 0 := by exact_mod_cast v_zero 2 5 (by norm_num)
  have a5 : padicValRat 5 (2 : ℚ) = 0 := by exact_mod_cast v_zero 5 2 (by norm_num)
  have b5 : padicValRat 5 (4 : ℚ) = 0 := by exact_mod_cast v_zero 5 4 (by norm_num)
  have c5 : padicValRat 5 (8 : ℚ) = 0 := by exact_mod_cast v_zero 5 8 (by norm_num)
  have d5 : padicValRat 5 (5 : ℚ) = 1 := by exact_mod_cast v5_nat 5 1 rfl
  rw [a2, b2, c2, d2] at h2
  rw [a5, b5, c5, d5] at h5
  constructor <;> linarith

lemma sq_zpow (r : ℝ) (n : ℤ) : (r ^ n) ^ 2 = (r ^ 2) ^ n := by
  rw [← zpow_natCast (r ^ n), ← zpow_mul, ← zpow_natCast r, ← zpow_mul, mul_comm]

/-- **The closing step of the proposition.** With α_{−1} = (3 − i)/5, α_i = (4 + 2i)/5,
α_{−i} = (6 − 2i)/5: if α_{−1}^x α_i^y α_{−i}^z has absolute value 1, which every root of
unity has, then (x, y, z) = t (1, −2, 1). -/
theorem exponent_step (x y z : ℤ)
    (h : ‖((3 - I) / 5) ^ x * ((4 + 2 * I) / 5) ^ y * ((6 - 2 * I) / 5) ^ z‖ = 1) :
    y = -2 * x ∧ z = x := by
  have na : ‖(3 - I) / 5‖ ^ 2 = 2 / 5 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; norm_num
  have nc : ‖(4 + 2 * I) / 5‖ ^ 2 = 4 / 5 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; norm_num
  have nb : ‖(6 - 2 * I) / 5‖ ^ 2 = 8 / 5 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; norm_num
  rw [norm_mul, norm_mul, norm_zpow, norm_zpow, norm_zpow] at h
  have h2 := congrArg (· ^ 2) h
  simp only [mul_pow, sq_zpow, na, nb, nc, one_pow] at h2
  apply rat_exponents
  have hR : (((2 / 5 : ℚ) ^ x * (4 / 5 : ℚ) ^ y * (8 / 5 : ℚ) ^ z : ℚ) : ℝ) = 1 := by
    push_cast; linarith [h2]
  exact_mod_cast hR

/-- Conversely the exponents (1, −2, 1) give −i, so the relation is real. -/
theorem relation_holds :
    ((3 - I) / 5) * ((4 + 2 * I) / 5) ^ (-2 : ℤ) * ((6 - 2 * I) / 5) = -I := by
  have hc : (4 + 2 * I) / 5 ≠ 0 := by
    intro h; have := congrArg Complex.re h; norm_num at this
  have hc2 : ((4 + 2 * I) / 5) ^ 2 ≠ 0 := pow_ne_zero _ hc
  have rel : (3 - I) / 5 * ((6 - 2 * I) / 5) = -I * ((4 + 2 * I) / 5) ^ 2 := by
    ring_nf; simp [I_sq, I_pow_three]; ring
  rw [zpow_neg, zpow_ofNat]
  calc (3 - I) / 5 * (((4 + 2 * I) / 5) ^ 2)⁻¹ * ((6 - 2 * I) / 5)
      = ((3 - I) / 5 * ((6 - 2 * I) / 5)) / ((4 + 2 * I) / 5) ^ 2 := by ring
    _ = -I := by rw [div_eq_iff hc2, rel]

/-! ### Gaussian integers -/

/-- β = −2 + i as a Gaussian integer. -/
def βG : GaussianInt := ⟨-2, 1⟩

lemma factor_neg_one : βG + 1 = ⟨0, 1⟩ * (1 + ⟨0, 1⟩) := by decide
lemma factor_I : βG - ⟨0, 1⟩ = ⟨0, 1⟩ * (1 + ⟨0, 1⟩) ^ 2 := by decide
lemma factor_neg_I : βG + ⟨0, 1⟩ = (1 + ⟨0, 1⟩) ^ 3 := by decide
lemma norm_βG : βG.norm = 5 := by decide

/-! ### The twenty norms of section 4

For a prime m, Φ_m(A) = 1 + A + … + A^(m−1). -/

/-- Φ_m(A) for prime m, as 1 + A + … + A^(m−1). -/
def phiPrime (m : ℕ) (A : GaussianInt) : GaussianInt := ∑ k ∈ Finset.range m, A ^ k

lemma phiPrime_eq_cyclotomic (m : ℕ) [Fact m.Prime] (A : GaussianInt) :
    phiPrime m A = (Polynomial.cyclotomic m GaussianInt).eval A := by
  simp [phiPrime, Polynomial.cyclotomic_prime, Polynomial.eval_geom_sum]

/-- The four units ±1, ±i. -/
def uG : Fin 4 → GaussianInt := ![1, -1, ⟨0, 1⟩, ⟨0, -1⟩]

/-- The norms, in the order A = β, −β, iβ, −iβ. -/
def tableNorms : ℕ → Fin 4 → ℤ
  | 3 => ![13, 61, 13, 37]
  | 5 => ![305, 1601, 401, 761]
  | 7 => ![7757, 39341, 9773, 19517]
  | 11 => ![4883341, 24411421, 6105133, 12203797]
  | 13 => ![122077073, 610317761, 152585681, 305180201]
  | _ => fun _ => 0

theorem table_values :
    ∀ m ∈ ({3, 5, 7, 11, 13} : Finset ℕ), ∀ j : Fin 4,
      (phiPrime m (uG j * βG)).norm = tableNorms m j := by
  decide

theorem table_large :
    ∀ m ∈ ({3, 5, 7, 11, 13} : Finset ℕ), ∀ j : Fin 4, (m : ℤ) ^ 2 < tableNorms m j := by
  decide

/-! ### Part (d): the four period-4 formulas are independent -/

/-- Numerators (k ≡ 0, 1, 2, 3 mod 4) of the formulas for π, log 2, log 5, 2 arctan(1/2). -/
def numerators : Matrix (Fin 4) (Fin 4) GaussianInt :=
  !![⟨0, 0⟩, ⟨-6, 2⟩, ⟨0, -4⟩, ⟨6, 2⟩;
     ⟨0, 0⟩, ⟨-1, 1⟩, ⟨2, 0⟩, ⟨-1, -1⟩;
     ⟨1, 0⟩, ⟨-3, 2⟩, ⟨1, 0⟩, ⟨-3, -2⟩;
     ⟨0, 1⟩, ⟨-2, 1⟩, ⟨0, 1⟩, ⟨2, 1⟩]

theorem det_period_four : numerators.det = ⟨0, -128⟩ := by
  rw [Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_succ, Matrix.det_succ_row_zero, numerators, Matrix.submatrix,
    Fin.succAbove]
  decide

end PiComplexBase
