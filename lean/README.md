# Lean check of parts of UNIQUENESS.md

Status: machine-checked in Lean 4 with Mathlib on 31 December 2026. Not yet read by anyone
other than its author.

## What is proved here

All theorems below are checked by Lean's kernel and use only Lean's three standard axioms
(`propext`, `Classical.choice`, `Quot.sound`). There is no `sorry` and no `native_decide`.

| Lean theorem | What it says | Where in UNIQUENESS.md |
|---|---|---|
| `pi_series` | π = Σ_{k≥1} c_k / (k β^k) with β = −2 + i, exactly | (c) |
| `num_table` | c_k = 0, −6+2i, −4i, 6+2i for k ≡ 0, 1, 2, 3 (mod 4) | (c) |
| `pi_eq_lam` | π = −2i (λ_{−1} + λ_{−i} − 2 λ_i), with the right branch of the logarithm | (c) |
| `exponent_step` | if α_{−1}^x α_i^y α_{−i}^z has absolute value 1, then (x, y, z) = t (1, −2, 1) | section 3, last paragraph |
| `relation_holds` | α_{−1} α_i^(−2) α_{−i} = −i | section 3 |
| `factor_neg_one`, `factor_I`, `factor_neg_I`, `norm_βG` | β + 1 = i(1+i), β − i = i(1+i)², β + i = (1+i)³, N(β) = 5 in ℤ[i] | section 3 |
| `table_values`, `table_large` | the twenty norms N(Φ_m(uβ)), m = 3, 5, 7, 11, 13, and each exceeds m² | section 4 |
| `det_period_four` | the determinant of the four period-4 numerator rows is −128i ≠ 0 | (d) |

`pi_series` is proved from Mathlib's Taylor series for −log(1 − z); it involves no numerical
approximation.

## What is not proved here

These steps still rest on the written proof:

- **Baker's theorem** (linear forms in logarithms), used to pass from independence over the
  rationals to independence over the algebraic numbers. It is not in Mathlib.
- **Lemma A and Lemma B**, the arguments about primes in cyclotomic fields that rule out every
  root of unity other than −1, i, −i (section 3 and 4). Only the finite table those lemmas
  rely on is checked here.

So the formula for π is fully machine-checked, and the full uniqueness theorem is not.

## How to check it yourself

Install Lean with [elan](https://github.com/leanprover/elan), then in this folder:

    lake exe cache get        # downloads precompiled Mathlib
    lake build                # checks every proof
    lake env lean Axioms.lean # lists the axioms each theorem uses
