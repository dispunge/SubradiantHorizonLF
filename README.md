# Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness
**Exact Collective Dephasing Bounds, Multipole Shielding, and Circuit-QED Realization**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24614334.svg)](https://doi.org/10.5281/zenodo.24614334)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org/)
[![Lean 4](https://img.shields.io/badge/Verified%20in-Lean%204-5A67D8.svg)](https://lean-lang.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Companion numerical simulation, waveguide noise-budget, and formal machine-checked Lean 4 verification repository for the manuscript:

> **Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness**  
> *Exact Collective Dephasing Bounds, Multipole Shielding, and Circuit-QED Realization*  
> *(Follow-up companion to [`CovariantRecordHorizonsAAE`](https://github.com/dispunge/CovariantRecordHorizonsAAE) v1.1.1, [doi:10.5281/zenodo.24435914](https://doi.org/10.5281/zenodo.24435914))*  
> **Author:** Kevin J. Baker ([ORCID: 0009-0002-4464-6391](https://orcid.org/0009-0002-4464-6391))  
> **Preprint:** [doi:10.5281/zenodo.24614334](https://doi.org/10.5281/zenodo.24614334)

---

## Overview

Under independent local decoherence, adding a second Wigner's friend penalizes Local Friendliness (LF) violations from quadratic $\mathcal{O}(f^2)$ down to quartic $\mathcal{O}(f^4)$ in single-laboratory coherence retention $f$. When two $(3,3,2,2)$ laboratories hover side by side at separation $L \ll R_H$ near a shared Killing horizon—or couple to a common low-frequency bosonic bath—long-wavelength horizon modes ($\lambda \gg L$) cannot resolve the two laboratories individually:

1. **Relativistic Multipole Shielding & Exact Rindler Overlaps:** Anti-aligned friend records $(+,-)$ and $(-,+)$ cancel total electric dipole $\Delta\vec{P}_{\mathrm{EM}} = \vec{0}$ and translation-invariant total mass quadrupole $\Delta Q_{ij}^{\mathrm{GR}} = 0$ identically. KMS-shifted contour integrals fix the exact Rindler spatial overlaps $\gamma(L/R_H)$ in closed form, giving $1 - \gamma = \kappa(L / R_H)^2 + \mathcal{O}(L^4/R_H^4)$ with $\kappa \in \{3/10, 4/5, 9/10\}$ for transverse electric dipoles and $\{3/7, 27/14, 15/7\}$ for mass quadrupoles.
2. **Exact Non-Factorizable CHSH Theorem ($\phi_{\mathrm{int}} \in \mathbb{R}$):** Parity-symmetric collective dephasing acts on transverse Pauli correlations as a $2 \times 2$ cofactor map $A \mapsto a_+ A + a_- \mathrm{cof}(A)$ and commutes with static $ZZ$ phases, obeying the exact universal two-qubit bound $S \le \max\{2,\, 2\mu\sqrt{1 + \max(F_-, F_+)^2}\}$ (and $S \le 2\mu\sqrt{1 + \max(F_-, F_+)^2}$ for traceless observables / whenever $S > 2$).
3. **Two-Tier Hierarchy Inversion, Exact Brukner Plateau & Operational Cuts:** Across $1 \ll N_1(T) \ll (R_H / L)^2$, one-friend `Semi-Brukner` collapses to $2$, whereas partner-shielded two-friend `Semi-Brukner` reaches $2\sqrt{1 + F_-^2} \to 2\sqrt{2}$, two-friend `Brukner` locks onto the exact dimension-independent plateau $2 + F_-^2/(1 + F_-) \to 5/2 = 2.500$, and `Genuine LF` reaches $6.619$ ($6.430$ in fixed Eq.~9 orientation; exact degree-18 and quintic algebraic roots). Exact Schur-multiplier diamond-norm formulas certify $\delta_S \le \max(f_A, f_B) + F_+$ ($\delta_S = 4f^2/(4f - F_+)$ at $f_A = f_B = f$) for collective $c + d$ cuts while proving $\delta_c, \delta_d \ge F_{\max}$ (with equality $\delta_c = \delta_d = F_{\max}$ across the subradiant region).
4. **Shared Bus-Resonator & Waveguide-QED Realizations:** Because horizon decoherence is governed locally by the low-frequency field correlator, coupling two superconducting friend qubits to an on-resonance driven bus resonator ($\chi \ll \kappa_c$)—or to a proposed parametrically modulated 1D waveguide at magic spacing $d = n\lambda_0$—cancels static $ZZ$ exchange ($J = 0$) while realizing $\gamma \to 1$. At Willow-class parameters ($r_{2q} = 0.33\%, \varepsilon = 0.77\%, \gamma = 0.98$), partner-shielded `Semi-Brukner` (`+0.5806` at $N_1 = 3$), `Brukner` (`+0.3196`), and `Genuine LF` (`+0.1695`) all survive past the one-friend extinction threshold $N_1^* \approx 2.14$ ($\gamma_{\min}(N_1^*) \approx 0.588$).

---

## Manuscript-to-Code Mapping

| Manuscript Result | Verification Artifact | Method |
|---|---|---|
| Four-branch DSW coherent-state Gram channel CPTP & Kraus decomposition (Sec. II.B) | `lf_horizon_subradiance.py` (`kraus_from_gram`) | Spectral Kraus construction verified against $G(\phi_{\mathrm{int}}) \circ \rho$ ($< 2 \times 10^{-15}$) |
| Exact Rindler & de Sitter hyperbolic overlaps $\gamma(d)$ & $\kappa$ fractions (Sec. II.D, Table I, Proposition 3 / Appendix A) | `checks/lf_rindler_overlap.py`, `checks/lf_optical_geometry_check.py` | Exact SymPy rational KMS contour integration & $\mathbb{H}^3$ geodesic tilt identities cross-checked against 30-digit `mpmath` quadrature ($< 10^{-16}$) |
| Heisenberg phase tags, mixed-unitary Gaussian kicks, exact diamond-norm cut formulas $\delta_R$ & no-completion (Secs. II.E, III.C) | `checks/lf_cut_exact_check.py`, `checks/lf_printed_algebra_check.py`, `checks/lf_subradiant_checks.py` | Closed-form Schur-multiplier / Gram-block diamond-norm certificates ($< 10^{-15}$), symbolic printed-algebra audit, Gauss–Hermite mixed-unitary check, and 200-matrix general Gram test (Conjecture 1) |
| Global static-$ZZ$ unitary equivalence (Lemma 2) & short-hold product-state AM-GM ceiling | `lean/SubradiantHorizonLF/HorizonSubradianceBounds.lean` (`hadamard_diag_unitary_comm`, `short_hold_chsh_le_ceiling`) & `lf_horizon_subradiance.py` | Machine-checked over `Matrix (Fin 4) (Fin 4) ℂ` & `ℝ` + multi-start seesaw check |
| Exact Collective-Horizon CHSH Bound $S \le \max\{2, 2\mu\sqrt{1 + F_{\max}^2}\}$ (Theorem 1) | `lean/SubradiantHorizonLF/HorizonSubradianceBounds.lean` (`b_frobenius_le_one_add_max_sq`, `two_mul_M_ge_b_frobenius`, `schur_char_poly_nonneg`, `singular_value_sum_le_one_add_max_sq`) & `lf_horizon_subradiance.py` | Formal Cosine–Sine / Schur-complement proofs in Lean 4 + $10^6$-point stress test & $\mu < 1$ constant-observable verification |
| Exact Dimension-Independent Brukner Plateau $2 + F_-^2 / (1 + F_-)$, Algebraic GLF Roots & Subradiant Bounds (Theorem 2, Corollary 2, Proposition 1, Table II, Fig. 1) | `lean/SubradiantHorizonLF/ExactPlateau.lean` (`brukner_plateau_upper`, `brukner_plateau_attained`, `brukner_plateau_perturbed`), `HorizonSubradianceBounds.lean`, `checks/lf_printed_algebra_check.py` & `lf_horizon_subradiance.py` | Formal real-algebra upper/lower proofs in Lean 4 (zero `sorry`), exact quintic & degree-18 resultant roots, + seesaw sweeps across $N_1(T)$ |
| Shared Bus-Resonator / Waveguide Hardware Crossover, $T_1$ Damping & Phase Diagram (Sec. IV.B, Table III, Fig. 2) | `lf_waveguide_analog.py`, `checks/lf_t1_check.py` | Primal-dual LP relaxed bounds ($2 + 4\varepsilon$, $6 + 8\varepsilon$), 4-qubit $T_1$ amplitude-damping simulation ($e^{-2T/T_1}$), `brentq` crossover thresholds, and Willow / `ibm_marrakesh` sweeps |

---

## Repository Structure

```text
.
├── lf_horizon_subradiance.py                # Collective DSW Gram channel, Theorem 1/2 tests & hierarchy inversion
├── lf_waveguide_analog.py                   # Bus-resonator / waveguide QED + gate/readout noise budget
├── checks/
│   ├── lf_rindler_overlap.py                # Exact SymPy + mpmath Rindler horizon overlap integrals (Scalar, EM, GR)
│   ├── lf_optical_geometry_check.py         # Unified H^3 hyperbolic optical-metric & de Sitter overlap verifier
│   ├── lf_t1_check.py                       # Four-qubit energy-relaxation (T1) circuit hold simulation
│   ├── lf_cut_exact_check.py                # Closed-form Schur-multiplier / Gram-block diamond-norm cut verifier
│   ├── lf_printed_algebra_check.py          # Symbolic verifier for printed equations, tags, quintic/deg-18 roots & shots
│   ├── lf_manuscript_text_check.py          # Reads the LaTeX source and recomputes printed polynomials, strategy, region & shot counts
│   └── lf_subradiant_checks.py              # Independent checks: general Gram conjecture, Gaussian kicks & cut SDP
├── Makefile                                 # Root convenience targets (setup, verify, lean, figures, manuscript, audit)
├── requirements.txt                         # NumPy, SciPy, Matplotlib, SymPy, and mpmath dependencies
├── docs/
│   └── PROJECT_CHARTER.md                   # Conceptual charter, technical guardrails, and milestone specification
├── .vscode/
│   ├── extensions.json                      # Recommended VS Code extensions (Lean 4, Python, LaTeX Workshop)
│   └── settings.json                        # Preconfigured Lean 4 project path (`lean`) and `.venv` interpreter
├── .github/workflows/
│   ├── lean_action_ci.yml                   # Lean 4 + Mathlib CI build and zero-sorry check
│   ├── manuscript_build.yml                 # Figure generation, PDF compilation, and audit CI
│   └── release.yml                          # Tagged GitHub Release, arXiv sandbox & Zenodo publisher
├── scripts/
│   ├── audit_repo.py                        # Zero-sorry Lean check, abstract/BibTeX/overfull & JSON table verifier
│   └── publish_zenodo.py                    # Zenodo Deposit REST API release publisher
├── lean/
│   ├── lakefile.toml                        # Lake package and Mathlib v4.36.0 dependency
│   ├── lake-manifest.json                   # Pinned Lake dependency revisions (matches CovariantRecordHorizonsAAE)
│   ├── lean-toolchain                       # Pinned Lean 4 toolchain (`leanprover/lean4:v4.36.0`)
│   ├── README.md                            # Lean package build instructions
│   ├── SubradiantHorizonLF.lean             # Lean library root
│   └── SubradiantHorizonLF/
│       ├── HorizonSubradianceBounds.lean    # Formal Cosine-Sine, Schur-complement, static-ZZ & lower bounds
│       └── ExactPlateau.lean                # Formal upper/lower proof of Theorem 2 exact Brukner plateau
├── manuscript/
│   ├── main.tex                             # REVTeX 4.2 manuscript driver
│   ├── Makefile                             # Clean rebuild, figure generation, and audit targets
│   ├── build.sh                             # Executable convenience wrapper
│   ├── README.md                            # Manuscript build documentation
│   ├── sections/                            # Four main sections + Appendix A `.tex` sources
│   ├── bibliography/references.bib          # BibTeX reference database
│   ├── figures/                             # Generated vector PDF/PNG publication figures
│   └── data/                                # Calibration inputs & generated JSON verification summaries
├── CITATION.cff                             # GitHub & Zenodo citation metadata (CFF 1.2.0)
├── README.md
└── LICENSE                                  # MIT License
```

---

## Quick Start & Reproduction

### 1. Python & Symbolic Verification Suites

```bash
make setup
source .venv/bin/activate
python3 lf_horizon_subradiance.py
python3 lf_waveguide_analog.py
python3 checks/lf_rindler_overlap.py
python3 checks/lf_optical_geometry_check.py
python3 checks/lf_t1_check.py
python3 checks/lf_cut_exact_check.py
python3 checks/lf_printed_algebra_check.py
python3 checks/lf_manuscript_text_check.py
python3 checks/lf_subradiant_checks.py
```

Generate all publication figures and JSON verification summaries directly into `manuscript/`:

```bash
make figures
```

### 2. Formal Machine-Checked Proofs (Lean 4)

The `lean/` project uses `leanprover/lean4:v4.36.0` and `Mathlib` `v4.36.0`:

```bash
cd lean
lake exe cache get
lake build
```

Or from the repository root:

```bash
make lean-cache
make lean
```

### 3. Manuscript Build & Audit

```bash
./manuscript/build.sh rebuild
make audit
```
