module

public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.Sqrt

@[expose] public section

/-!
# ExactPlateau.lean

Machine-checked proofs of the exact subradiant Brukner plateau (Theorem 2) for
**Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness**
(*Exact Collective Dephasing Bounds, Multipole Shielding, and Circuit-QED Realization*,
`SubradiantHorizonLF`), targeting Lean `v4.36.0` + `Mathlib` `v4.36.0` with zero `sorry` or `admit`.

In the fully single-flip-dephased sector (`f_A = f_B = 0`, `F₊ = 0`) every output state is a
mixture of `|+,+⟩`, `|-,-⟩` and a state on `span{|+,-⟩, |-,+⟩}` whose coherence is scaled by
`F = F₋`.  For Bloch observables `A₂ = a·σ`, `B₂ = b·σ` the Brukner value on the anti-aligned
block is

  `S = 1 + x + y - x*y + F * r`,   `x = a_z`, `y = -b_z`,   `r² ≤ (1 - x²) (1 - y²)`.

* `sqrt_mul_le_half_add`     : AM-GM inequality `√(a b) ≤ (a + b) / 2` for `a, b ≥ 0`.
* `brukner_plateau_upper`    : `S ≤ 2 + F² / (1 + F)` for every admissible `(x, y, r)`.
* `brukner_plateau_attained` : equality at `x = y = 1 / (1 + F)`, `r = 1 - x²`.
* `brukner_plateau_perturbed`: bookkeeping for the `O(f)` ceiling
  `2 + F₋²/(1+F₋) + 2 (f_A + f_B) + F₊`.
-/

namespace SubradiantHorizonLF

/-- AM-GM: `sqrt (a * b) ≤ (a + b) / 2` for nonnegative reals. -/
theorem sqrt_mul_le_half_add (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    Real.sqrt (a * b) ≤ (a + b) / 2 := by
  have hab : 0 ≤ (a + b) / 2 := by positivity
  rw [← Real.sqrt_sq hab]
  apply Real.sqrt_le_sqrt
  nlinarith [sq_nonneg (a - b)]

/-- **Exact plateau, upper bound.**  For `0 ≤ F`, `x, y ∈ [-1, 1]` and any `r` with
`r^2 ≤ (1 - x^2) (1 - y^2)`:  `1 + x + y - x y + F r ≤ 2 + F^2 / (1 + F)`. -/
theorem brukner_plateau_upper (F x y r : ℝ)
    (hF0 : 0 ≤ F) (hx0 : -1 ≤ x) (hx1 : x ≤ 1) (hy0 : -1 ≤ y) (hy1 : y ≤ 1)
    (hr : r ^ 2 ≤ (1 - x ^ 2) * (1 - y ^ 2)) :
    1 + x + y - x * y + F * r ≤ 2 + F ^ 2 / (1 + F) := by
  have hu : 0 ≤ (1 - x) * (1 - y) := mul_nonneg (by linarith) (by linarith)
  have hv : 0 ≤ (1 + x) * (1 + y) := mul_nonneg (by linarith) (by linarith)
  set p := Real.sqrt ((1 - x) * (1 - y)) with hp
  set q := Real.sqrt ((1 + x) * (1 + y)) with hq
  have hp0 : 0 ≤ p := Real.sqrt_nonneg _
  have hq0 : 0 ≤ q := Real.sqrt_nonneg _
  have hp2 : p ^ 2 = (1 - x) * (1 - y) := Real.sq_sqrt hu
  have hq2 : q ^ 2 = (1 + x) * (1 + y) := Real.sq_sqrt hv
  have hpq : p + q ≤ 2 := by
    have h1 := sqrt_mul_le_half_add (1 - x) (1 - y) (by linarith) (by linarith)
    have h2 := sqrt_mul_le_half_add (1 + x) (1 + y) (by linarith) (by linarith)
    linarith
  have hpq0 : 0 ≤ p * q := mul_nonneg hp0 hq0
  have hrpq : r ≤ p * q := by
    by_contra hcon
    have hlt : p * q < r := lt_of_not_ge hcon
    have hsq : (p * q) ^ 2 = (1 - x ^ 2) * (1 - y ^ 2) := by
      rw [mul_pow, hp2, hq2]; ring
    nlinarith
  have hF1 : 0 < 1 + F := by linarith
  have h1 : F * r ≤ F * (p * (2 - p)) := by
    apply mul_le_mul_of_nonneg_left _ hF0
    nlinarith
  have h2 : F * (p * (2 - p)) ≤ p ^ 2 + F ^ 2 / (1 + F) := by
    have hid : p ^ 2 + F ^ 2 / (1 + F) - F * (p * (2 - p)) = ((1 + F) * p - F) ^ 2 / (1 + F) := by
      field_simp
      ring
    have hpos : 0 ≤ ((1 + F) * p - F) ^ 2 / (1 + F) := by positivity
    linarith
  have hS : 1 + x + y - x * y = 2 - p ^ 2 := by rw [hp2]; ring
  linarith

/-- The bound is attained at `x = y = 1 / (1 + F)`, `r = 1 - x^2` (the collinear strategy). -/
theorem brukner_plateau_attained (F : ℝ) (hF0 : 0 ≤ F) :
    1 + 1 / (1 + F) + 1 / (1 + F) - 1 / (1 + F) * (1 / (1 + F)) + F * (1 - (1 / (1 + F)) ^ 2)
      = 2 + F ^ 2 / (1 + F) := by
  have hF1 : (1 + F) ≠ 0 := by positivity
  field_simp
  ring

/-- Perturbative ceiling used for `0 < f`: adding the single-flip and aligned corrections. -/
theorem brukner_plateau_perturbed (S0 F fA fB Fp nA nB nP : ℝ)
    (hS0 : S0 ≤ 2 + F ^ 2 / (1 + F)) (hfA : 0 ≤ fA) (hfB : 0 ≤ fB) (hFp : 0 ≤ Fp)
    (hnA : nA ≤ 2) (hnB : nB ≤ 2) (hnP : nP ≤ 1) :
    S0 + fA * nA + fB * nB + Fp * nP ≤ 2 + F ^ 2 / (1 + F) + 2 * (fA + fB) + Fp := by
  nlinarith [mul_le_mul_of_nonneg_left hnA hfA, mul_le_mul_of_nonneg_left hnB hfB,
    mul_le_mul_of_nonneg_left hnP hFp]

end SubradiantHorizonLF

end
