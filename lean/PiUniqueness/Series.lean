import Mathlib

/-!
# The base −2 + i formula for π, checked in Lean

Part 1: the series. With β = −2 + i,

  π = Σ_{k ≥ 1} c_k / (k β^k),   c_k = 0, −6+2i, −4i, 6+2i for k ≡ 0, 1, 2, 3 (mod 4).

This is part (c) of `UNIQUENESS.md` (the identity π = −2i (λ_{−1} + λ_{−i} − 2 λ_i)),
proved here with no numerical step.
-/

open Complex Real

namespace PiComplexBase

/-- The base β = −2 + i. -/
noncomputable def β : ℂ := -2 + I

/-- λ_ζ = Σ ζ^k / (k β^k) = −log(1 − ζ/β). -/
noncomputable def lam (ζ : ℂ) : ℂ := -Complex.log (1 - ζ / β)

lemma β_ne_zero : β ≠ 0 := by
  intro h
  have := congrArg Complex.im h
  simp [β] at this

lemma norm_β : ‖β‖ = √5 := by
  rw [Complex.norm_def]
  congr 1
  simp [β, Complex.normSq_apply]
  norm_num

/-- For |ζ| = 1 the series for λ_ζ converges. -/
lemma norm_div_β_lt_one {ζ : ℂ} (hζ : ‖ζ‖ = 1) : ‖ζ / β‖ < 1 := by
  rw [norm_div, hζ, norm_β, div_lt_one (by positivity)]
  rw [show (1 : ℝ) = √1 by simp]
  exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)

lemma hasSum_lam {ζ : ℂ} (hζ : ‖ζ‖ = 1) :
    HasSum (fun n : ℕ => ζ ^ n / (n * β ^ n)) (lam ζ) := by
  unfold lam
  have h := hasSum_taylorSeries_neg_log (norm_div_β_lt_one hζ)
  convert h using 1
  funext n
  rw [div_pow]
  field_simp

/-- The three values 1 − ζ/β that appear. -/
lemma alpha_neg_one : 1 - (-1) / β = (3 - I) / 5 := by
  field_simp [β_ne_zero]
  simp only [β]
  ring_nf
  simp [I_sq]
  ring

lemma alpha_I : 1 - I / β = (4 + 2 * I) / 5 := by
  field_simp [β_ne_zero]
  simp only [β]
  ring_nf
  simp [I_sq]
  ring

lemma alpha_neg_I : 1 - (-I) / β = (6 - 2 * I) / 5 := by
  field_simp [β_ne_zero]
  simp only [β]
  ring_nf
  simp [I_sq]
  ring

/-- The multiplicative relation behind the formula: α_{−1} α_{−i} = −i α_i². -/
lemma alpha_relation : (3 - I) / 5 * ((6 - 2 * I) / 5) = -I * ((4 + 2 * I) / 5) ^ 2 := by
  ring_nf
  simp [I_sq, I_pow_three]
  ring


/-- The combination s = log α_{−1} + log α_{−i} − 2 log α_i equals −iπ/2 exactly
(not just up to a multiple of 2πi). -/
lemma log_combination :
    Complex.log ((3 - I) / 5) + Complex.log ((6 - 2 * I) / 5) - 2 * Complex.log ((4 + 2 * I) / 5)
      = -π / 2 * I := by
  set a : ℂ := (3 - I) / 5
  set b : ℂ := (6 - 2 * I) / 5
  set c : ℂ := (4 + 2 * I) / 5
  have ha : a ≠ 0 := by intro h; have := congrArg Complex.re h; simp [a] at this
  have hb : b ≠ 0 := by intro h; have := congrArg Complex.re h; simp [b] at this
  have hc : c ≠ 0 := by intro h; have := congrArg Complex.re h; simp [c] at this
  -- exp of the combination is −i
  have hexp : Complex.exp (Complex.log a + Complex.log b - 2 * Complex.log c)
      = Complex.exp (-π / 2 * I) := by
    rw [exp_neg_pi_div_two_mul_I, Complex.exp_sub, Complex.exp_add,
      show (2 : ℂ) * Complex.log c = Complex.log c + Complex.log c by ring, Complex.exp_add,
      Complex.exp_log ha, Complex.exp_log hb, Complex.exp_log hc]
    have := alpha_relation
    field_simp
    linear_combination this
  obtain ⟨n, hn⟩ := Complex.exp_eq_exp_iff_exists_int.1 hexp
  -- bounds on the arguments
  have ha1 : -(π / 2) < Complex.arg a := by
    have := (Complex.abs_arg_lt_pi_div_two_iff (z := a)).2 (Or.inl (by norm_num [a]))
    exact (abs_lt.1 this).1
  have hb1 : -(π / 2) < Complex.arg b := by
    have := (Complex.abs_arg_lt_pi_div_two_iff (z := b)).2 (Or.inl (by norm_num [b]))
    exact (abs_lt.1 this).1
  have ha2 : Complex.arg a < 0 := Complex.arg_neg_iff.2 (by norm_num [a])
  have hb2 : Complex.arg b < 0 := Complex.arg_neg_iff.2 (by norm_num [b])
  have hc1 : 0 ≤ Complex.arg c := Complex.arg_nonneg_iff.2 (by norm_num [c])
  have hc2 : Complex.arg c < π / 4 := by
    rw [Complex.arg_of_re_nonneg (by simp [c]; norm_num)]
    rw [Real.arcsin_lt_iff_lt_sin' ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩,
      Real.sin_pi_div_four]
    have hn2 : ‖c‖ ^ 2 = 4 / 5 := by
      rw [Complex.sq_norm, Complex.normSq_apply]; simp [c]; norm_num
    have hpos : 0 < ‖c‖ := norm_pos_iff.2 hc
    have him : c.im = 2 / 5 := by simp [c]
    rw [him, div_lt_iff₀ hpos]
    have hq2 : (√2 / 2 * ‖c‖) ^ 2 = 2 / 5 := by
      rw [mul_pow, div_pow, Real.sq_sqrt (by norm_num), hn2]; norm_num
    have hq0 : 0 ≤ √2 / 2 * ‖c‖ := by positivity
    nlinarith
  -- compare imaginary parts
  have hn' : Complex.log a + Complex.log b - 2 * Complex.log c
      = ((-π / 2 + n * (2 * π) : ℝ) : ℂ) * I := by rw [hn]; push_cast; ring
  have him : Complex.arg a + Complex.arg b - 2 * Complex.arg c = -π / 2 + n * (2 * π) := by
    have := congrArg Complex.im hn'
    rw [Complex.mul_I_im, Complex.ofReal_re] at this
    rw [← this]
    simp [Complex.log_im]
  have hn0 : n = 0 := by
    have h1 : (n : ℝ) * (2 * π) < π := by nlinarith [Real.pi_pos]
    have h2 : -π < (n : ℝ) * (2 * π) := by nlinarith [Real.pi_pos]
    have h3 : (n : ℝ) < 1 / 2 := by nlinarith [Real.pi_pos]
    have h4 : -(1 / 2) < (n : ℝ) := by nlinarith [Real.pi_pos]
    have : n < 1 := by exact_mod_cast (show (n : ℝ) < 1 by linarith)
    have : -1 < n := by exact_mod_cast (show (-1 : ℝ) < n by linarith)
    omega
  rw [hn, hn0]
  simp

/-- **The formula.** π = −2i (λ_{−1} + λ_{−i} − 2 λ_i). -/
theorem pi_eq_lam : (π : ℂ) = -2 * I * (lam (-1) + lam (-I) - 2 * lam I) := by
  simp only [lam, alpha_neg_one, alpha_I, alpha_neg_I]
  have h := log_combination
  have : -2 * I * (-Complex.log ((3 - I) / 5) + -Complex.log ((6 - 2 * I) / 5)
      - 2 * -Complex.log ((4 + 2 * I) / 5))
      = 2 * I * (Complex.log ((3 - I) / 5) + Complex.log ((6 - 2 * I) / 5)
      - 2 * Complex.log ((4 + 2 * I) / 5)) := by ring
  rw [this, h]
  ring_nf
  simp [I_sq]

/-- The numerators c_k = −2i ((−1)^k + (−i)^k − 2 i^k). -/
noncomputable def num (k : ℕ) : ℂ := -2 * I * ((-1) ^ k + (-I) ^ k - 2 * I ^ k)

lemma num_table (q : ℕ) :
    num (4 * q) = 0 ∧ num (4 * q + 1) = -6 + 2 * I ∧ num (4 * q + 2) = -4 * I ∧
      num (4 * q + 3) = 6 + 2 * I := by
  have h1 : ((-1 : ℂ)) ^ (4 * q) = 1 := by rw [pow_mul]; norm_num
  have h2 : (-I) ^ (4 * q) = 1 := by rw [pow_mul, neg_pow, I_pow_four]; norm_num
  have h3 : I ^ (4 * q) = 1 := by rw [pow_mul, I_pow_four, one_pow]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [num, pow_add, h1, h2, h3] <;> ring_nf <;>
    simp [I_sq, I_pow_three] <;> ring

/-- **Main theorem.** π = Σ_{k ≥ 1} c_k / (k β^k) with β = −2 + i
(the k = 0 term is 0). -/
theorem pi_series : HasSum (fun k : ℕ => num k / (k * β ^ k)) π := by
  have s1 := hasSum_lam (ζ := -1) (by simp)
  have s2 := hasSum_lam (ζ := -I) (by simp)
  have s3 := hasSum_lam (ζ := I) (by simp)
  have s := ((s1.add s2).sub (s3.mul_left 2)).mul_left (-2 * I)
  rw [pi_eq_lam]
  convert s using 1
  funext k
  simp only [num]
  ring

end PiComplexBase
