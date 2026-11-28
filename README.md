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

1. **Relativistic Multipole Shielding:** Anti-aligned friend records $(+,-)$ and $(-,+)$ cancel total electric dipole $\Delta\vec{P}_{\mathrm{EM}} = \vec{0}$ and translation-invariant total mass quadrupole $\Delta Q_{ij}^{\mathrm{GR}} = 0$ identically, suppressing soft-photon and soft-graviton leakage by $(L / R_H)^2 \ll 1$.
2. **Exact Non-Factorizable CHSH Theorem ($\phi_{\mathrm{int}} = 0$):** Pure collective dephasing acts on transverse Pauli correlations as a non-factorizable $2 \times 2$ cofactor map $A \mapsto a_+ A + a_- \mathrm{cof}(A)$, obeying the exact universal two-qubit bound $S \le 2\mu\sqrt{1 + \max(F_-, F_+)^2}$.
3. **Hierarchy Inversion & Static-$ZZ$ Invariance:** Across $1 \ll N_1(T) \ll (R_H / L)^2$, the one-friend Semi-Brukner test dies first ($S_{\mathrm{SB}} \to 2$), whereas two-friend `Brukner` ($S_{\mathrm{Bruk}} \to 2.500$) and `Genuine LF` ($S_{\mathrm{GLF}} \to 6.430$ / $6.619$) lock onto finite subradiant plateaus that are strictly invariant under conservative $1/L^n$ static $ZZ$ phases $\phi_{\mathrm{int}}$.
4. **On-Chip Waveguide Realization:** Coupling two superconducting friend qubits to a shared 1D waveguide at magic spacing $d = n\lambda_0/2$ (or a resonantly driven shared bus cavity) cancels coherent $ZZ$ crosstalk ($J = 0$) while realizing correlated bath overlap $\gamma \to 1$. At Willow-class parameters ($r_{2q} = 0.33\%, \varepsilon = 0.77\%$), two-friend `Brukner` overtakes one-friend `Semi-Brukner` at bath depth $N_1 \approx 0.071$ and survives past the one-friend extinction threshold $N_1^* \approx 2.14$ ($\gamma_{\min} \approx 0.588$).

---

## Manuscript-to-Code Mapping

| Manuscript Result | Verification Artifact | Method |
|---|---|---|
| Four-branch DSW coherent-state Gram channel CPTP & Kraus decomposition (Sec. II.B) | `lf_horizon_subradiance.py` (`kraus_from_gram`) | Spectral Kraus construction verified against $G(\phi_{\mathrm{int}}) \circ \rho$ ($< 2 \times 10^{-15}$) |
| Global static-$ZZ$ unitary equivalence (Lemma 1) & short-hold product-state AM-GM ceiling | `lean/SubradiantHorizonLF/HorizonSubradianceBounds.lean` (`hadamard_diag_unitary_comm`, `short_hold_chsh_le_ceiling`) & `lf_horizon_subradiance.py` | Machine-checked over `Matrix (Fin 4) (Fin 4) ℂ` & `ℝ` + multi-start seesaw check |
| Exact Collective-Horizon CHSH Bound $S \le 2\mu\sqrt{1 + \max(F_-, F_+)^2}$ (Theorem 1) | `lean/SubradiantHorizonLF/HorizonSubradianceBounds.lean` (`b_frobenius_le_one_add_max_sq`, `two_mul_M_ge_b_frobenius`, `schur_char_poly_nonneg`, `singular_value_sum_le_one_add_max_sq`, `dsw_symmetric_gram_blocks_nonneg`) & `lf_horizon_subradiance.py` | Formal Cosine–Sine / Schur-complement proofs in Lean 4 + $10^6$-point stress test & seesaw saturation ($< 10^{-12}$) |
| Subradiant Hierarchy Inversion Plateaus $B + F_-^2 / (1 + F_-)$ (Proposition 1, Table I, Fig. 1) | `lean/SubradiantHorizonLF/HorizonSubradianceBounds.lean` (`brukner_subradiant_lower_bound`, `glf_singlet_subradiant_lower_bound`, `subradiant_endpoint_values`) & `lf_horizon_subradiance.py` | Formal real-algebra proofs (`5/2` and `13/2` at $F_- = 1$) + seesaw sweep across $N_1(T)$ |
| Superconducting Waveguide / Shared-Bus Hardware Crossover & Phase Diagram (Sec. IV.B, Table II, Fig. 2) | `lf_waveguide_analog.py` | Primal-dual LP relaxed bounds ($2 + 4\varepsilon$, $6 + 8\varepsilon$), `brentq` crossover thresholds ($N_1^{\mathrm{cross}}, N_1^*, \gamma_{\min}$), and Willow / `ibm_marrakesh` sweeps |

---

## Repository Structure

```text
.
├── lf_horizon_subradiance.py                # Collective DSW Gram channel, Theorem 1 stress test & hierarchy inversion
├── lf_waveguide_analog.py                   # Waveguide QED + gate/readout noise budget (Milestone 3)
├── Makefile                                 # Root convenience targets (setup, verify, lean, figures, manuscript, audit)
├── requirements.txt                         # NumPy, SciPy, and Matplotlib dependencies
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
│   ├── audit_repo.py                        # Zero-sorry Lean check & JSON summary consistency verifier
│   └── publish_zenodo.py                    # Zenodo Deposit REST API release publisher
├── lean/
│   ├── lakefile.toml                        # Lake package and Mathlib v4.36.0 dependency
│   ├── lake-manifest.json                   # Pinned Lake dependency revisions (matches CovariantRecordHorizonsAAE)
│   ├── lean-toolchain                       # Pinned Lean 4 toolchain (`leanprover/lean4:v4.36.0`)
│   ├── README.md                            # Lean package build instructions
│   ├── SubradiantHorizonLF.lean             # Lean library root
│   └── SubradiantHorizonLF/
│       └── HorizonSubradianceBounds.lean    # Formal singlet-sector & Theorem 1 algebraic bounds
├── manuscript/
│   ├── main.tex                             # REVTeX 4.2 manuscript driver
│   ├── Makefile                             # Clean rebuild, figure generation, and audit targets
│   ├── build.sh                             # Executable convenience wrapper
│   ├── README.md                            # Manuscript build documentation
│   ├── sections/                            # Four-section manuscript `.tex` sources
│   ├── bibliography/references.bib          # BibTeX reference database
│   ├── figures/                             # Generated vector PDF/PNG publication figures
│   └── data/                                # Calibration inputs & generated JSON verification summaries
├── CITATION.cff                             # GitHub & Zenodo citation metadata (CFF 1.2.0)
├── README.md
└── LICENSE                                  # MIT License
```

---

## Quick Start & Reproduction

### 1. Python Environment & Horizon Verification (`lf_horizon_subradiance.py`)

```bash
make setup
source .venv/bin/activate
python3 lf_horizon_subradiance.py
python3 lf_waveguide_analog.py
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
