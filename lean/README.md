# SubradiantHorizonLF Lean 4 Project

This Lake project contains the machine-checked formal verification for **Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness** (*Exact Collective Dephasing Bounds, Multipole Shielding, and Circuit-QED Realization*), pinned to the same Lean 4 (`v4.36.0`) and `Mathlib` toolchain as `CovariantRecordHorizonsAAE`.

## Build

Fetch precompiled `Mathlib` binaries first, then build the library:

```bash
cd lean
lake exe cache get
lake build
```

## Sources

- `SubradiantHorizonLF.lean` — library root
- `SubradiantHorizonLF/HorizonSubradianceBounds.lean` — machine-checked proofs (zero `sorry` / `admit`) of:
  1. **Singlet-sector collinear lower bounds:** `collinear_angle_sq_sum`, `brukner_subradiant_lower_bound`, `glf_singlet_subradiant_lower_bound`, `subradiant_endpoint_values`, and `subradiant_excess_strict` ($B + F_-^2 / (1 + F_-)$ reaching $2.5$ and $6.5$ at $F_- = 1$).
  2. **Theorem 1 Cosine–Sine & Schur-complement bounds:** `b_frobenius_le_one_add_max_sq`, `one_sub_bFrobSq_add_bDet_sq_nonneg`, `two_mul_M_ge_b_frobenius`, `schur_char_poly_nonneg`, and `singular_value_sum_le_one_add_max_sq`, instantiated for symmetric DSW horizon exponentials (`dsw_symmetric_gram_blocks_nonneg`) and general asymmetric Stinespring/coherent-state Gram realizations (`gram_blocks_of_cauchy_schwarz`).
  3. **Static-$ZZ$ unitary invariance & short-hold ceiling:** `hadamard_diag_unitary_comm` ($\mathcal{E}_\phi(\rho) = U_{\mathrm{int}}\mathcal{E}_0(\rho)U_{\mathrm{int}}^\dagger$), `short_hold_product_am_gm`, and `short_hold_chsh_le_ceiling` ($2\sqrt{2}\,f \le 2\sqrt{1 + f^4}$).
- `SubradiantHorizonLF/ExactPlateau.lean` — machine-checked proofs (zero `sorry` / `admit`) of Theorem 2's exact Brukner subradiant plateau:
  1. `sqrt_mul_le_half_add`: AM-GM inequality $\sqrt{ab} \le (a+b)/2$ for $a, b \ge 0$.
  2. `brukner_plateau_upper` & `brukner_plateau_attained`: proves $1 + x + y - xy + F r \le 2 + F^2/(1+F)$ across all $x, y \in [-1, 1]$ and $r^2 \le (1-x^2)(1-y^2)$, attained at $x = y = 1/(1+F)$ (yielding $5/2$ at $F = 1$).
  3. `brukner_plateau_perturbed`: perturbative two-sided bound $2 + F_-^2/(1+F_-) \le S_{\mathrm{Bruk}}^{\max} \le 2 + F_-^2/(1+F_-) + 2(f_A + f_B) + F_+$.

Build artifacts belong in `.lake/`, which is ignored by Git.
