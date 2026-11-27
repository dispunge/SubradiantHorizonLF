module

public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.Complex.Exponential
public import Mathlib.Data.Matrix.Basic

@[expose] public section

/-!
# HorizonSubradianceBounds.lean

Machine-checked proofs for **Subradiant Horizons: Decoherence Hierarchy
Inversion in Local Friendliness** (*Exact Collective Dephasing Bounds,
Multipole Shielding, and Circuit-QED Realization*, `SubradiantHorizonLF`),
targeting Lean `v4.36.0` + `Mathlib` `v4.36.0` with zero `sorry` or `admit`.

## Summary of Formalized Theorems
1. **Singlet-Sector Collinear Lower Bounds:**
   - `collinear_angle_sq_sum`: `c² + s² = 1` for `c = 1 / (1 + F₋)` and
     `s = √(F₋ (2 + F₋)) / (1 + F₋)`.
   - `brukner_subradiant_lower_bound` & `glf_singlet_subradiant_lower_bound`:
     exact excess `B + F₋² / (1 + F₋)` (`2.5` and `6.5` at `F₋ = 1`), strictly
     exceeding `B` for all `F₋ > 0` (`subradiant_excess_strict`).
2. **Theorem 1 Core Cosine–Sine & Schur-Complement Lemmas:**
   - Formulated for any positive-semidefinite parity-symmetric 4-branch Gram
     matrix (`gramEvenDet ≥ 0`, `gramOddDet ≥ 0`), eliminating any asymmetric
     gap and requiring not even the Gaussian relation `F₋ F₊ = f_A² f_B²`:
     * `b_frobenius_le_one_add_max_sq`: `‖B(t)‖_F² ≤ 1 + max(F₋, F₊)²`.
     * `two_mul_M_ge_b_frobenius`: `‖B(t)‖_F² ≤ 2 M(t)` (selects larger singular
       value branch `σ₁(B(t))²`).
     * `schur_char_poly_nonneg`: `M(t)² - M(t)‖B(t)‖_F² + det(B(t))² ≥ 0`.
     * `singular_value_sum_le_one_add_max_sq`: closes both Horodecki eigenvalue
       branches `σ₁² + σ₂² ≤ 1 + max(F₋, F₊)²` and `σ₁² + d₀(t)² ≤ 1 + max(F₋, F₊)²`.
   - Instantiated explicitly for symmetric DSW horizon exponentials
     (`dsw_symmetric_gram_blocks_nonneg`) and for arbitrary asymmetric
     Stinespring/coherent-state Gram realizations (`gram_blocks_of_cauchy_schwarz`).
3. **Static-`ZZ` Unitary Invariance & Short-Hold Ceiling:**
   - `hadamard_diag_unitary_comm`: over `ℂ`, Hadamard dephasing commutes entrywise
     with diagonal `exp(-i φ s_i)` unitary conjugation (`U_int = exp(-i φ Z_A Z_B)`).
   - `short_hold_product_am_gm` & `short_hold_chsh_le_ceiling`: `2 f² ≤ 1 + f⁴`
     and `2 √2 f ≤ 2 √(1 + f⁴)` for the unentangled `|+x, +x⟩` witness at `φ = π/4`.
-/

namespace SubradiantHorizonLF

/-! ## 1. Singlet-Sector Collinear Subradiant Lower Bounds -/

/-- Trigonometric normalization `c² + s² = 1` at `c = 1 / (1 + F₋)`. -/
theorem collinear_angle_sq_sum (Fm : ℝ) (hFm : 0 ≤ Fm) :
    (1 / (1 + Fm)) ^ 2 + (Real.sqrt (Fm * (2 + Fm)) / (1 + Fm)) ^ 2 = 1 := by
  have hden : 1 + Fm ≠ 0 := by linarith
  have hrad : 0 ≤ Fm * (2 + Fm) := by nlinarith
  rw [div_pow, div_pow, Real.sq_sqrt hrad]
  field_simp [hden]
  ring

/-- Collinear singlet strategy achieves `S_Bruk = 2 + F₋² / (1 + F₋)`. -/
theorem brukner_subradiant_lower_bound (Fm : ℝ) (hFm : 0 ≤ Fm) :
    let c := 1 / (1 + Fm)
    let s := Real.sqrt (Fm * (2 + Fm)) / (1 + Fm)
    1 + 2 * c - c ^ 2 + Fm * s ^ 2 = 2 + Fm ^ 2 / (1 + Fm) := by
  intro c s
  have hden : 1 + Fm ≠ 0 := by linarith
  have hrad : 0 ≤ Fm * (2 + Fm) := by nlinarith
  dsimp [c, s]
  rw [div_pow, div_pow, Real.sq_sqrt hrad]
  field_simp [hden]
  ring

/-- Collinear singlet strategy achieves `S_GLF^singlet = 6 + F₋² / (1 + F₋)`. -/
theorem glf_singlet_subradiant_lower_bound (Fm : ℝ) (hFm : 0 ≤ Fm) :
    let c := 1 / (1 + Fm)
    let s := Real.sqrt (Fm * (2 + Fm)) / (1 + Fm)
    5 + 2 * c - c ^ 2 + Fm * s ^ 2 = 6 + Fm ^ 2 / (1 + Fm) := by
  intro c s
  have hden : 1 + Fm ≠ 0 := by linarith
  have hrad : 0 ≤ Fm * (2 + Fm) := by nlinarith
  dsimp [c, s]
  rw [div_pow, div_pow, Real.sq_sqrt hrad]
  field_simp [hden]
  ring

/-- Subradiant horizon endpoint values (`2.5` and `6.5`) at `F₋ = 1`. -/
theorem subradiant_endpoint_values :
    (2 : ℝ) + (1 : ℝ) ^ 2 / (1 + (1 : ℝ)) = 5 / 2 ∧
    (6 : ℝ) + (1 : ℝ) ^ 2 / (1 + (1 : ℝ)) = 13 / 2 := by
  constructor <;> norm_num

/-- Strict violation above `B` for every `F₋ > 0`. -/
theorem subradiant_excess_strict (B Fm : ℝ) (hFm : 0 < Fm) :
    B < B + Fm ^ 2 / (1 + Fm) := by
  have hpos : 0 < Fm ^ 2 / (1 + Fm) := div_pos (sq_pos_of_pos hFm) (by linarith)
  linarith

/-! ## 2. Cosine–Sine & Schur-Complement Certificates for Theorem 1 -/

noncomputable section

/-- Conformal and anti-conformal combinations `a_± = (F₋ ± F₊) / 2`. -/
def aPlus (Fm Fp : ℝ) : ℝ := (Fm + Fp) / 2
def aMinus (Fm Fp : ℝ) : ℝ := (Fm - Fp) / 2

/-- 1×1 block entry `d₀(t) = a₊ + a₋ t` of the Cosine–Sine reduced correlation matrix. -/
def dZero (Fm Fp t : ℝ) : ℝ := aPlus Fm Fp + aMinus Fm Fp * t

/-- Squared Frobenius norm `‖B(t)‖_F²` of the 2×2 Cosine–Sine block `B(t)`. -/
def bFrobSq (fA fB Fm Fp t : ℝ) : ℝ :=
  (aPlus Fm Fp * t + aMinus Fm Fp) ^ 2 + t ^ 2 + (fA ^ 2 + fB ^ 2) * (1 - t ^ 2)

/-- Determinant `det B(t)` of the 2×2 Cosine–Sine block `B(t)`. -/
def bDet (fA fB Fm Fp t : ℝ) : ℝ :=
  (aPlus Fm Fp * t + aMinus Fm Fp) * t + fA * fB * (1 - t ^ 2)

/-- Schur-complement singular-value ceiling `M(t) = 1 + max(F₋, F₊)² - d₀(t)²`. -/
def schurMargin (Fm Fp t : ℝ) : ℝ :=
  1 + (max Fm Fp) ^ 2 - (dZero Fm Fp t) ^ 2

/-- Principal determinant of the even-parity 2×2 block of the 4×4 Gram matrix `G`. -/
def gramEvenDet (fA fB Fm Fp : ℝ) : ℝ :=
  (1 + Fp) * (1 + Fm) - (fA + fB) ^ 2

/-- Principal determinant of the odd-parity 2×2 block of the 4×4 Gram matrix `G`. -/
def gramOddDet (fA fB Fm Fp : ℝ) : ℝ :=
  (1 - Fp) * (1 - Fm) - (fA - fB) ^ 2

/-- Ordered case (`Fp ≤ Fm`) of the endpoint convexity Frobenius bound. -/
theorem bFrobSq_le_one_add_sq_of_ge
    (fA fB Fm Fp t : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFp0 : 0 ≤ Fp) (hF : Fp ≤ Fm)
    (hEven : 0 ≤ gramEvenDet fA fB Fm Fp)
    (hOdd : 0 ≤ gramOddDet fA fB Fm Fp) :
    bFrobSq fA fB Fm Fp t ≤ 1 + Fm ^ 2 := by
  have hid : (1 + Fm ^ 2) - bFrobSq fA fB Fm Fp t =
      ((1 - t) / 2) * ((Fm - Fp) * (Fm + Fp)) +
      (1 - t ^ 2) * ((gramEvenDet fA fB Fm Fp + gramOddDet fA fB Fm Fp) / 2 +
                     (aMinus Fm Fp) ^ 2) := by
    unfold bFrobSq gramEvenDet gramOddDet aPlus aMinus
    ring
  have h1mt : 0 ≤ (1 - t) / 2 := by linarith
  have h1mt2 : 0 ≤ 1 - t ^ 2 := by nlinarith
  have hFdiff : 0 ≤ (Fm - Fp) * (Fm + Fp) := mul_nonneg (by linarith) (by linarith)
  have hinner : 0 ≤ (gramEvenDet fA fB Fm Fp + gramOddDet fA fB Fm Fp) / 2 +
      (aMinus Fm Fp) ^ 2 := by
    have hsq : 0 ≤ (aMinus Fm Fp) ^ 2 := sq_nonneg _
    linarith
  have hprod1 : 0 ≤ ((1 - t) / 2) * ((Fm - Fp) * (Fm + Fp)) := mul_nonneg h1mt hFdiff
  have hprod2 : 0 ≤ (1 - t ^ 2) *
      ((gramEvenDet fA fB Fm Fp + gramOddDet fA fB Fm Fp) / 2 + (aMinus Fm Fp) ^ 2) :=
    mul_nonneg h1mt2 hinner
  linarith

/-- **Endpoint Convexity Bound:** `‖B(t)‖_F² ≤ 1 + max(F₋, F₊)²` for all `t ∈ [-1, 1]`. -/
theorem b_frobenius_le_one_add_max_sq
    (fA fB Fm Fp t : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFm0 : 0 ≤ Fm) (hFp0 : 0 ≤ Fp)
    (hEven : 0 ≤ gramEvenDet fA fB Fm Fp)
    (hOdd : 0 ≤ gramOddDet fA fB Fm Fp) :
    bFrobSq fA fB Fm Fp t ≤ 1 + (max Fm Fp) ^ 2 := by
  rcases le_total Fp Fm with hF | hF
  · rw [max_eq_left hF]
    exact bFrobSq_le_one_add_sq_of_ge fA fB Fm Fp t ht_lo ht_hi hFp0 hF hEven hOdd
  · rw [max_eq_right hF]
    have hswap : bFrobSq fA fB Fm Fp t = bFrobSq fA fB Fp Fm (-t) := by
      unfold bFrobSq aPlus aMinus
      ring
    have hEven' : 0 ≤ gramEvenDet fA fB Fp Fm := by
      have heq : gramEvenDet fA fB Fp Fm = gramEvenDet fA fB Fm Fp := by
        unfold gramEvenDet; ring
      linarith
    have hOdd' : 0 ≤ gramOddDet fA fB Fp Fm := by
      have heq : gramOddDet fA fB Fp Fm = gramOddDet fA fB Fm Fp := by
        unfold gramOddDet; ring
      linarith
    rw [hswap]
    exact bFrobSq_le_one_add_sq_of_ge fA fB Fp Fm (-t) (by linarith) (by linarith)
      hFm0 hF hEven' hOdd'

/-- **Unit-Contraction Certificate:** `1 - ‖B(t)‖_F² + det(B(t))² ≥ 0` for all `t ∈ [-1, 1]`. -/
theorem one_sub_bFrobSq_add_bDet_sq_nonneg
    (fA fB Fm Fp t : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFm_lo : -1 ≤ Fm) (hFm1 : Fm ≤ 1)
    (hFp_lo : -1 ≤ Fp) (hFp1 : Fp ≤ 1)
    (hEven : 0 ≤ gramEvenDet fA fB Fm Fp)
    (hOdd : 0 ≤ gramOddDet fA fB Fm Fp) :
    0 ≤ 1 - bFrobSq fA fB Fm Fp t + (bDet fA fB Fm Fp t) ^ 2 := by
  have hid : 1 - bFrobSq fA fB Fm Fp t + (bDet fA fB Fm Fp t) ^ 2 =
      (1 - t ^ 2) * (
        ((1 + t) / 2) * (((1 - Fm) / 2) * gramEvenDet fA fB Fm Fp +
                         ((1 + Fm) / 2) * gramOddDet fA fB Fm Fp) +
        ((1 - t) / 2) * (((1 - Fp) / 2) * gramEvenDet fA fB Fm Fp +
                         ((1 + Fp) / 2) * gramOddDet fA fB Fm Fp) +
        ((1 - t ^ 2) / 4) * (Fm + Fp - 2 * fA * fB) ^ 2) := by
    unfold bFrobSq bDet gramEvenDet gramOddDet aPlus aMinus
    ring
  rw [hid]
  have hs2 : 0 ≤ 1 - t ^ 2 := by nlinarith
  have hwp : 0 ≤ (1 + t) / 2 := by linarith
  have hwm : 0 ≤ (1 - t) / 2 := by linarith
  have hterm1 : 0 ≤ ((1 - Fm) / 2) * gramEvenDet fA fB Fm Fp +
      ((1 + Fm) / 2) * gramOddDet fA fB Fm Fp := by
    have c1 : 0 ≤ (1 - Fm) / 2 := by linarith
    have c2 : 0 ≤ (1 + Fm) / 2 := by linarith
    nlinarith
  have hterm2 : 0 ≤ ((1 - Fp) / 2) * gramEvenDet fA fB Fm Fp +
      ((1 + Fp) / 2) * gramOddDet fA fB Fm Fp := by
    have c1 : 0 ≤ (1 - Fp) / 2 := by linarith
    have c2 : 0 ≤ (1 + Fp) / 2 := by linarith
    nlinarith
  have hterm3 : 0 ≤ ((1 - t ^ 2) / 4) * (Fm + Fp - 2 * fA * fB) ^ 2 :=
    mul_nonneg (by linarith) (sq_nonneg _)
  have p1 := mul_nonneg hwp hterm1
  have p2 := mul_nonneg hwm hterm2
  exact mul_nonneg hs2 (by linarith)

/-- Diagonal entry bound `d₀(t)² ≤ max(F₋, F₊)²` on `[-1, 1]`. -/
theorem dZero_sq_le_max_sq
    (Fm Fp t : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFm0 : 0 ≤ Fm) (hFp0 : 0 ≤ Fp) :
    (dZero Fm Fp t) ^ 2 ≤ (max Fm Fp) ^ 2 := by
  have hlin : dZero Fm Fp t = ((1 + t) / 2) * Fm + ((1 - t) / 2) * Fp := by
    unfold dZero aPlus aMinus; ring
  have h0 : 0 ≤ dZero Fm Fp t := by
    rw [hlin]
    have w1 : 0 ≤ (1 + t) / 2 := by linarith
    have w2 : 0 ≤ (1 - t) / 2 := by linarith
    nlinarith
  have hhi : dZero Fm Fp t ≤ max Fm Fp := by
    rw [hlin]
    have h1 : Fm ≤ max Fm Fp := le_max_left Fm Fp
    have h2 : Fp ≤ max Fm Fp := le_max_right Fm Fp
    have w1 : 0 ≤ (1 + t) / 2 := by linarith
    have w2 : 0 ≤ (1 - t) / 2 := by linarith
    nlinarith
  nlinarith [le_max_left Fm Fp]

/-- **Schur-Complement Branch Inequality (`2 M(t) ≥ ‖B(t)‖_F²`):**
Selects the larger singular value branch `σ₁(B(t))² ≤ M(t)`. -/
theorem two_mul_M_ge_b_frobenius
    (fA fB Fm Fp t : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFm0 : 0 ≤ Fm) (hFp0 : 0 ≤ Fp)
    (hFm1 : Fm ≤ 1) (hFp1 : Fp ≤ 1)
    (hEven : 0 ≤ gramEvenDet fA fB Fm Fp)
    (hOdd : 0 ≤ gramOddDet fA fB Fm Fp) :
    bFrobSq fA fB Fm Fp t ≤ 2 * schurMargin Fm Fp t := by
  have hBf := b_frobenius_le_one_add_max_sq fA fB Fm Fp t ht_lo ht_hi hFm0 hFp0 hEven hOdd
  have hd0 := dZero_sq_le_max_sq Fm Fp t ht_lo ht_hi hFm0 hFp0
  have hmax1 : max Fm Fp ≤ 1 := max_le hFm1 hFp1
  have hmax0 : 0 ≤ max Fm Fp := le_trans hFm0 (le_max_left Fm Fp)
  have hd0_1 : (dZero Fm Fp t) ^ 2 ≤ 1 := by nlinarith
  unfold schurMargin
  linarith

/-- **Schur-Complement Characteristic Polynomial (`M(t)² - M(t)‖B(t)‖_F² + det(B(t))² ≥ 0`):**
Establishes `(M(t) - σ₁²)(M(t) - σ₂²) ≥ 0` across all `t ∈ [-1, 1]`. -/
theorem schur_char_poly_nonneg
    (fA fB Fm Fp t : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFm0 : 0 ≤ Fm) (hFp0 : 0 ≤ Fp)
    (hFm1 : Fm ≤ 1) (hFp1 : Fp ≤ 1)
    (hEven : 0 ≤ gramEvenDet fA fB Fm Fp)
    (hOdd : 0 ≤ gramOddDet fA fB Fm Fp) :
    0 ≤ (schurMargin Fm Fp t) ^ 2 -
        (schurMargin Fm Fp t) * bFrobSq fA fB Fm Fp t +
        (bDet fA fB Fm Fp t) ^ 2 := by
  have hid : (schurMargin Fm Fp t) ^ 2 -
      (schurMargin Fm Fp t) * bFrobSq fA fB Fm Fp t + (bDet fA fB Fm Fp t) ^ 2 =
      (1 - bFrobSq fA fB Fm Fp t + (bDet fA fB Fm Fp t) ^ 2) +
      ((max Fm Fp) ^ 2 - (dZero Fm Fp t) ^ 2) *
        ((1 + (max Fm Fp) ^ 2 - bFrobSq fA fB Fm Fp t) +
         (1 - (dZero Fm Fp t) ^ 2)) := by
    unfold schurMargin; ring
  rw [hid]
  have h1 := one_sub_bFrobSq_add_bDet_sq_nonneg fA fB Fm Fp t ht_lo ht_hi
    (by linarith) hFm1 (by linarith) hFp1 hEven hOdd
  have hBf := b_frobenius_le_one_add_max_sq fA fB Fm Fp t ht_lo ht_hi hFm0 hFp0 hEven hOdd
  have hd0 := dZero_sq_le_max_sq Fm Fp t ht_lo ht_hi hFm0 hFp0
  have hmax1 : max Fm Fp ≤ 1 := max_le hFm1 hFp1
  have hmax0 : 0 ≤ max Fm Fp := le_trans hFm0 (le_max_left Fm Fp)
  have hd0_1 : (dZero Fm Fp t) ^ 2 ≤ 1 := by nlinarith
  have hprod : 0 ≤ ((max Fm Fp) ^ 2 - (dZero Fm Fp t) ^ 2) *
      ((1 + (max Fm Fp) ^ 2 - bFrobSq fA fB Fm Fp t) + (1 - (dZero Fm Fp t) ^ 2)) :=
    mul_nonneg (by linarith) (by linarith)
  linarith

/-- **Complete Eigenvalue Closure for Theorem 1:**
Any squared singular values `s₁², s₂²` of `B(t)` (`s₁² + s₂² = ‖B(t)‖_F²`,
`s₁² s₂² = det(B(t))²`) satisfy both `s₁² + s₂² ≤ 1 + max(F₋, F₊)²` and
`s₁² + d₀(t)² ≤ 1 + max(F₋, F₊)²`, proving `σ₁(T̃)² + σ₂(T̃)² ≤ 1 + max(F₋, F₊)²`. -/
theorem singular_value_sum_le_one_add_max_sq
    (fA fB Fm Fp t s1_sq s2_sq : ℝ)
    (ht_lo : -1 ≤ t) (ht_hi : t ≤ 1)
    (hFm0 : 0 ≤ Fm) (hFp0 : 0 ≤ Fp)
    (hFm1 : Fm ≤ 1) (hFp1 : Fp ≤ 1)
    (hEven : 0 ≤ gramEvenDet fA fB Fm Fp)
    (hOdd : 0 ≤ gramOddDet fA fB Fm Fp)
    (h_trace : s1_sq + s2_sq = bFrobSq fA fB Fm Fp t)
    (h_det : s1_sq * s2_sq = (bDet fA fB Fm Fp t) ^ 2) :
    s1_sq + s2_sq ≤ 1 + (max Fm Fp) ^ 2 ∧
    s1_sq + (dZero Fm Fp t) ^ 2 ≤ 1 + (max Fm Fp) ^ 2 := by
  have hBf := b_frobenius_le_one_add_max_sq fA fB Fm Fp t ht_lo ht_hi hFm0 hFp0 hEven hOdd
  refine ⟨by linarith, ?_⟩
  have h1 := one_sub_bFrobSq_add_bDet_sq_nonneg fA fB Fm Fp t ht_lo ht_hi
    (by linarith) hFm1 (by linarith) hFp1 hEven hOdd
  have hfac : (1 - s1_sq) * (1 - s2_sq) =
      1 - bFrobSq fA fB Fm Fp t + (bDet fA fB Fm Fp t) ^ 2 := by
    nlinarith [h_trace, h_det]
  have hmax1 : max Fm Fp ≤ 1 := max_le hFm1 hFp1
  have hmax0 : 0 ≤ max Fm Fp := le_trans hFm0 (le_max_left Fm Fp)
  have hsum2 : s1_sq + s2_sq ≤ 2 := by nlinarith
  have hs1_le_one : s1_sq ≤ 1 := by
    by_contra hgt
    have hs1_gt : 1 < s1_sq := lt_of_not_ge hgt
    have hs2_lt_one : s2_sq < 1 := by linarith
    have hneg : (1 - s1_sq) * (1 - s2_sq) < 0 :=
      mul_neg_of_neg_of_pos (by linarith) (by linarith)
    linarith
  have hd0 := dZero_sq_le_max_sq Fm Fp t ht_lo ht_hi hFm0 hFp0
  linarith

/-! ## 3. DSW Exponential & Stinespring Instantiations -/

/-- **Symmetric DSW Horizon Instantiation (`N_A = N_B = N₁ ≥ 0`, `γ ∈ [-1, 1]`):**
For `f = exp(-N₁/2)`, `F₊ = exp(-N₁(1 + γ))`, and `F₋ = exp(-N₁(1 - γ))`,
both `gramEvenDet ≥ 0` and `gramOddDet ≥ 0` hold identically via elementary
squares of exponentials. -/
theorem dsw_symmetric_gram_blocks_nonneg
    (N1 γ : ℝ) (hN : 0 ≤ N1) (hγ_lo : -1 ≤ γ) (hγ_hi : γ ≤ 1) :
    let f := Real.exp (-N1 / 2)
    let Fp := Real.exp (-N1 * (1 + γ))
    let Fm := Real.exp (-N1 * (1 - γ))
    0 ≤ Fm ∧ Fm ≤ 1 ∧ 0 ≤ Fp ∧ Fp ≤ 1 ∧
    0 ≤ gramEvenDet f f Fm Fp ∧ 0 ≤ gramOddDet f f Fm Fp := by
  intro f Fp Fm
  have hFm0 : 0 ≤ Fm := le_of_lt (Real.exp_pos _)
  have hFp0 : 0 ≤ Fp := le_of_lt (Real.exp_pos _)
  have hFm1 : Fm ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
  have hFp1 : Fp ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
  have hFp_eq : Fp = f ^ 2 * Real.exp (-(N1 * γ)) := by
    dsimp [f, Fp]; rw [sq, ← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have hFm_eq : Fm = f ^ 2 * Real.exp (N1 * γ) := by
    dsimp [f, Fm]; rw [sq, ← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have hinv : Real.exp (N1 * γ) * Real.exp (-(N1 * γ)) = 1 := by
    rw [← Real.exp_add]; simp
  have hcosh : 2 ≤ Real.exp (N1 * γ) + Real.exp (-(N1 * γ)) := by
    have hsq : 0 ≤ (Real.exp (N1 * γ) - 1) ^ 2 := sq_nonneg _
    have hexp : 0 < Real.exp (N1 * γ) := Real.exp_pos _
    nlinarith
  have hf1 : f ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have hf0 : 0 ≤ f := le_of_lt (Real.exp_pos _)
  have hEven : 0 ≤ gramEvenDet f f Fm Fp := by
    unfold gramEvenDet
    rw [hFp_eq, hFm_eq]
    have hprod_f : (f ^ 2 * Real.exp (-(N1 * γ))) * (f ^ 2 * Real.exp (N1 * γ)) = f ^ 4 := by
      calc (f ^ 2 * Real.exp (-(N1 * γ))) * (f ^ 2 * Real.exp (N1 * γ))
        _ = f ^ 4 * (Real.exp (N1 * γ) * Real.exp (-(N1 * γ))) := by ring
        _ = f ^ 4 := by rw [hinv]; ring
    have hsum_f : 2 * f ^ 2 ≤ f ^ 2 * Real.exp (-(N1 * γ)) + f ^ 2 * Real.exp (N1 * γ) := by
      have hf2 : 0 ≤ f ^ 2 := sq_nonneg f
      nlinarith
    have hbase : 0 ≤ (1 - f) ^ 2 * (1 + f) ^ 2 + 2 * f ^ 2 - 2 * f ^ 2 := by
      have : 0 ≤ (1 - f) ^ 2 * (1 + f) ^ 2 := mul_nonneg (sq_nonneg _) (sq_nonneg _)
      linarith
    -- Note 1 + f^4 + 2 f^2 - (2f)^2 = (1 - f^2)^2 ≥ 0!
    have hsq1 : 0 ≤ (1 - f ^ 2) ^ 2 := sq_nonneg _
    nlinarith
  have hOdd : 0 ≤ gramOddDet f f Fm Fp := by
    unfold gramOddDet
    have hsub : f - f = 0 := sub_self f
    rw [hsub, zero_pow two_ne_zero, sub_zero]
    exact mul_nonneg (sub_nonneg.mpr hFp1) (sub_nonneg.mpr hFm1)
  exact ⟨hFm0, hFm1, hFp0, hFp1, hEven, hOdd⟩

/-- **General Asymmetric Stinespring / Coherent-State Realization:**
Whenever `G` is the Gram matrix of 4 normalized environment states `|e_{c,d}⟩`
in any real Hilbert space `E` (including asymmetric `N_A ≠ N_B` DSW horizon
coherent states `|α_{c,d}⟩`), Cauchy–Schwarz on `(|e_{++}⟩ ± |e_{--}⟩)` against
`(|e_{+-}⟩ ± |e_{-+}⟩)` yields `gramEvenDet ≥ 0` and `gramOddDet ≥ 0` directly. -/
theorem gram_blocks_of_cauchy_schwarz
    (fA fB Fm Fp : ℝ)
    (h_cs_even : (2 * (fA + fB)) ^ 2 ≤ (2 * (1 + Fp)) * (2 * (1 + Fm)))
    (h_cs_odd  : (2 * (fB - fA)) ^ 2 ≤ (2 * (1 - Fp)) * (2 * (1 - Fm))) :
    0 ≤ gramEvenDet fA fB Fm Fp ∧ 0 ≤ gramOddDet fA fB Fm Fp := by
  unfold gramEvenDet gramOddDet
  constructor <;> nlinarith

/-! ## 4. Static-`ZZ` Unitary Invariance & Short-Hold AM-GM Ceiling -/

/-- **Static-`ZZ` Hadamard-Conjugation Commutation (Section 2B):**
For any diagonal unitary `U = diag(u)` (`u_i = exp(-i φ s_i)`) and 4×4 matrix `G`
over `ℂ`, entrywise Hadamard multiplication `G ∘ (U ρ U†)` equals
`(G_{ij} u_i conj(u_j)) ρ_{ij}`—proving `ℰ_φ(ρ) = U_int ℰ_0(ρ) U_int†`. -/
theorem hadamard_diag_unitary_comm
    (G ρ : Matrix (Fin 4) (Fin 4) ℂ) (s : Fin 4 → ℝ) (φ : ℝ) (i j : Fin 4) :
    let u : Fin 4 → ℂ := fun k => Complex.exp (-Complex.I * (φ : ℂ) * (s k : ℂ))
    G i j * (u i * ρ i j * star (u j)) =
      (G i j * Complex.exp (-Complex.I * (φ : ℂ) * ((s i : ℂ) - (s j : ℂ)))) * ρ i j := by
  intro u
  have hstar : star (u j) = Complex.exp (Complex.I * (φ : ℂ) * (s j : ℂ)) := by
    change (starRingEnd ℂ) (Complex.exp (-Complex.I * (φ : ℂ) * (s j : ℂ))) = _
    rw [← Complex.exp_conj]
    simp
  rw [hstar]
  change G i j * (Complex.exp (-Complex.I * (φ : ℂ) * (s i : ℂ)) * ρ i j *
      Complex.exp (Complex.I * (φ : ℂ) * (s j : ℂ))) =
    (G i j * Complex.exp (-Complex.I * (φ : ℂ) * ((s i : ℂ) - (s j : ℂ)))) * ρ i j
  have hexp : Complex.exp (-Complex.I * (φ : ℂ) * (s i : ℂ)) *
      Complex.exp (Complex.I * (φ : ℂ) * (s j : ℂ)) =
      Complex.exp (-Complex.I * (φ : ℂ) * ((s i : ℂ) - (s j : ℂ))) := by
    rw [← Complex.exp_add]
    congr 1
    ring
  calc G i j * (Complex.exp (-Complex.I * (φ : ℂ) * (s i : ℂ)) * ρ i j *
        Complex.exp (Complex.I * (φ : ℂ) * (s j : ℂ)))
    _ = G i j * (Complex.exp (-Complex.I * (φ : ℂ) * (s i : ℂ)) *
        Complex.exp (Complex.I * (φ : ℂ) * (s j : ℂ))) * ρ i j := by ring
    _ = (G i j * Complex.exp (-Complex.I * (φ : ℂ) * ((s i : ℂ) - (s j : ℂ)))) * ρ i j := by
        rw [hexp]

/-- **Short-Hold Product-State AM-GM Inequality (`2 f² ≤ 1 + f⁴`):**
Algebraic core of `2 √2 f ≤ 2 √(1 + f⁴)` for `ℰ_{π/4}(|+x, +x⟩)` at `γ = 0`. -/
theorem short_hold_product_am_gm (f : ℝ) : 2 * f ^ 2 ≤ 1 + f ^ 4 := by
  have hsq : 0 ≤ (1 - f ^ 2) ^ 2 := sq_nonneg _
  nlinarith

/-- **Short-Hold CHSH Bound (`2 √2 f ≤ 2 √(1 + f⁴)`):**
Confirms that even when uncompensated static `ZZ` coupling entangles `|+x, +x⟩`
at `φ_int = π/4` (`S = 2 √2 f`), it never exceeds Theorem 1's ceiling `2 √(1 + f⁴)`. -/
theorem short_hold_chsh_le_ceiling (f : ℝ) (hf : 0 ≤ f) :
    2 * Real.sqrt 2 * f ≤ 2 * Real.sqrt (1 + f ^ 4) := by
  have h1 : 2 * Real.sqrt 2 * f = 2 * Real.sqrt (2 * f ^ 2) := by
    rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2), Real.sqrt_sq hf]
    ring
  rw [h1]
  have hmono : Real.sqrt (2 * f ^ 2) ≤ Real.sqrt (1 + f ^ 4) :=
    Real.sqrt_le_sqrt (short_hold_product_am_gm f)
  linarith

end

end SubradiantHorizonLF

end
