# Subradiant Horizon Protection in Extended Wigner's Friend Scenarios
**Conceptual Charter, Scientific Assessment, Naming Options, and Coding-Agent Specification**

---

## 1. Core Physical Intuition: Mirrors, Path Cancellation, and Differential Shielding

This follow-up project grew out of replacing a ballistic mental picture of entanglement with an optical, sum-over-paths picture grounded in relativistic record bookkeeping:

1. **From Stored Spin Lists to Mirror-Like Conservation Symmetry:**
   A ballistic intuition tries to explain EPR correlations by stamping pre-written directional spin outcomes onto each particle when an entangled pair separates—a move ruled out by Bell's theorem ($S \le 2$), Holevo's $1$-bit capacity bound, and Kochen--Specker contextuality. Instead, angular-momentum conservation at the creation vertex $x_0$ stamps zero single-party directional data onto either particle: relative to every external observer's local record subalgebra $\mathcal{R}_O(\tau)$, every single-party spin axis carries the valuation $U$ (objective causal indeterminacy). All that is fixed at creation is a global rotational invariance encoded as a $180^\circ$ phase opposition (a minus sign) between swapped spin histories in the singlet state $|\Psi^-\rangle = \frac{1}{\sqrt{2}}(|+z, -z\rangle - |-z, +z\rangle)$.

2. **Feynman Path Cancellation in Spin Space:**
   On an ordinary mirror—or across the exit aperture of a laser—nothing steers a photon onto a straight-line ray. Each uncommitted photon explores all spatial trajectories, and off-angle paths arrive out of phase and cancel out destructively, provided the mirror never records *which* patch the photon touched. The entangled pair runs that exact cancellation mechanism in multi-particle spin space:
   * While isolated behind low-leakage laboratory horizons ($\ell = 0, f = 1$), both particles explore all spin orientations simultaneously without stabilizing a local record.
   * When superobservers measure along axes $\theta_A, \theta_B$ and bring their classical records together inside a shared causal future $\mathcal{O}_{\mathrm{meet}}$, the two opposite-phase exchange paths interfere with amplitude proportional to $\sin\!\left(\frac{\theta_B - \theta_A}{2}\right)$ for matching outcomes and $\cos\!\left(\frac{\theta_B - \theta_A}{2}\right)$ for opposite outcomes.
   * Absolute coordinate angles drop out algebraically: along matching axes ($\theta_A = \theta_B$), symmetry-violating $(+,+)$ and $(-,-)$ histories cancel out $100\%$, while tilted angles leave partial cancellation producing $E(\theta_A, \theta_B) = -\cos(\theta_B - \theta_A)$ and $S = 2\sqrt{2}$ without hidden variables or faster-than-light influence.
   * Environmental record leakage ($\ell > 0, f = \sqrt{1 - \ell^2} < 1$) acts just like placing microscopic which-spot sensors on a mirror: tagging the spin branches makes the two exchange paths distinguishable, blocking destructive interference by the overlap factor $f_A f_B$ when the two laboratories leak into independent environments.

3. **"Not $U$ to Each Other, $U$ to Everything Else" (Differential Shielding Near a Horizon):**
   Pushing the symmetry idea one step further asks whether opposite-spin records can actively *shield* their shared phase relationship from the outside world. In wave physics and electronics, a single wire radiates like an antenna, whereas a **differential twisted pair** carrying equal and opposite signals ($+$ and $-$) cancels its own far-field radiation. In open quantum systems, the quantum version is **Dicke subradiance** (a decoherence-free subspace).
   * Near a Killing horizon of scale $R_H$ (black hole, Rindler acceleration, or de Sitter horizon), Danielson, Satishchandran, and Wald (DSW) showed that a single Wigner's-friend laboratory holding a displaced charge or mass record for proper time $T \gg R_H / c$ radiates soft photons or soft gravitons across the horizon, driving single-lab coherence $f \to 0$.
   * Place **two** laboratories side by side at separation $L \ll R_H$ holding **anti-aligned** friend records $(+,-)$ and $(-,+)$, however, and long-wavelength horizon modes ($\lambda \gg L$) cannot resolve the two labs individually. Their total electric dipole $\Delta \vec{P}_{\mathrm{EM}} = \vec{0}$ and translation-invariant total mass quadrupole $\Delta Q_{ij}^{\mathrm{GR}} = 0$ cancel identically, pushing soft-quantum leakage up to electric quadrupole and mass octupole order—suppressing horizon decoherence by $(L / R_H)^2 \ll 1$.

---

## 2. Scientific Assessment: Is This a Breakthrough, and What Kind?

Measured against active theoretical and experimental physics standards, this is **not** a speculative modification of the laws of nature—it uses $100\%$ standard quantum mechanics, Algebraic Quantum Field Theory, and linearized general relativity. Its building blocks (Dicke subradiance, DSW Killing-horizon decoherence, and Bong *et al.*'s Local Friendliness polytopes) are established in their respective subfields.

Where it **does** constitute a genuine, high-leverage research advance—well suited for *Physical Review D*, *Physical Review A*, or *Quantum*—is at the intersection of four categories:

| Category | Assessment | Why It Matters |
| :--- | :--- | :--- |
| **1. Qualitative Physical Phenomenon (Strongest Novelty)** | **Hierarchy Inversion** | In `v1.1.1` (and every standard independent-noise model), adding a second Wigner's friend penalizes violations from $\mathcal{O}(f^2)$ down to $\mathcal{O}(f^4)$. Near a shared horizon, **the hierarchy flips upside down**: the one-friend Semi-Brukner test dies first ($S_{\mathrm{SB}} \to 2$), while adding a second anti-aligned friend *rescues* both two-friend `Brukner` ($S_{\mathrm{Bruk}} \to 2.500$) and `Genuine LF` ($S_{\mathrm{GLF}} \to 6.430$ / $6.619$) across a wide holding window $1 \ll N_1(T) \ll (R_H / L)^2$. |
| **2. Relativistic Multipole Physics** | **Gravitational Quadrupole-to-Octupole Cancellation** | Directly answers Open Question 5 of `v1.1.1`. Because each isolated laboratory conserves mass ($\Delta M = 0$) and center of mass ($\Delta \vec{D} = \vec{0}$), its internal mass quadrupole $Q_{ij}^{\mathrm{int}}$ is translation-invariant when shifted to $\mp \vec{L}/2$. Two anti-aligned friend registrations therefore cancel soft-graviton quadrupole emission identically, leaving $(L / R_H)^2$-suppressed octupole flux. |
| **3. Mathematical Physics** | **Exact Non-Factorizable CHSH Theorem** | Unlike independent local dephasing ($T \mapsto D_A T D_B$), collective horizon dephasing applies a non-factorizable $2 \times 2$ cofactor map $A \mapsto a_+ A + a_- \mathrm{cof}(A)$ in the transverse Pauli plane. Reducing $O(3)$ via $SO(2) \oplus 1$ Cosine--Sine decomposition yields the exact universal bound $S \le 2\mu\sqrt{1 + \max(F_-, F_+)^2}$ for pure collective dephasing, ready for Lean 4 formalization. |
| **4. Experimental Hardware Prediction** | **On-Chip Waveguide Hierarchy Inversion** | Gravitational horizons are unreachable in laboratories, but DSW (2025) showed that horizon decoherence is governed locally by the low-frequency two-point field correlator, which local dissipative baths emulate. Coupling two superconducting friend qubits to a shared lossy resonator or parametrically modulated 1D waveguide cancels coherent $ZZ$ crosstalk ($J = 0$) while realizing $\gamma \to 1$, making **hierarchy inversion** directly testable on today's processors—including when combined with `v1.1.1` gate and readout budgets. |
| **5. Interpretive Clarity** | **Operationalizing Relational Shielding** | Gives concrete dynamical teeth to the relational statement that an anti-aligned pair is internally correlated yet $U$ to long-wavelength external modes, without introducing nonlocality, hidden variables, or new axioms. |

---

## 3. Suggested Paper Titles and Repository Names

Keep `CovariantRecordHorizonsAAE` cleanly locked around the `v1.1.1` release and spin this project up in a dedicated companion repository.

### Candidate Paper Titles
* **Option A (Physics-first, strong for *Physical Review D* or *Physical Review A*):**
  *Subradiant Horizon Protection and Hierarchy Inversion in Extended Wigner's Friend Scenarios*
* **Option B (Broader quantum-information + hardware appeal, strong for *Quantum*):**
  *Collective Horizon Decoherence in Local Friendliness Tests: Multipole Cancellation, Exact Bounds, and Waveguide Analogs*
* **Option C (Concise Letter style):**
  *Inverting the Local Friendliness Noise Hierarchy via Collective Horizon Subradiance*

### Candidate GitHub Repository Names
* `SubradiantHorizonLF` *(clean, memorable, pairs naturally with `CovariantRecordHorizonsAAE`)*
* `CollectiveHorizonEWFS` *(technical and descriptive)*
* `HorizonHierarchyInversion` *(highlights the signature physical effect)*

---

## 4. Critical Technical Subtlety for the Coding Agent: Conservative $ZZ$ Phase vs. Pure Collective Dephasing

Before writing theorems or code, **enforce this exact physical distinction** throughout the codebase and manuscript:

When two laboratories sit at separation $L \ll R_H$ for proper time $T$, they experience **both** dissipative horizon decoherence ($N_1(T)$) **and** direct conservative static interaction $H_{\mathrm{int}} = J Z_A Z_B$ ($1/L^3$ Coulomb dipole--dipole or $1/L^5$ Newtonian quadrupole--quadrupole), accumulating unitary phase $\phi_{\mathrm{int}} = J T / \hbar$:

$$\frac{\phi_{\mathrm{EM}}}{N_{\mathrm{EM},1}} \sim \left(\frac{R_H}{L}\right)^3 \gg 1, \qquad \frac{\phi_{\mathrm{GR}}}{N_{\mathrm{GR},1}} \sim \left(\frac{R_H}{L}\right)^5 \gg 1.$$

1. **Validity of Local Friendliness Bounds for Arbitrary $\phi_{\mathrm{int}}$:**
   Because $Z_A Z_B$ is diagonal in Charlie's and Debbie's record basis $|c, d\rangle$, it never alters $c$ or $d$; and provided Alice's and Bob's setting selections $(x, y)$, reversals $U^\dagger$, and readouts complete inside spacelike-separated diamonds $\delta t < L / c$ *after* the hold ends at $t = T$, Local Agency and Absoluteness of Observed Events hold rigorously. All classical LF bounds ($S_{\mathrm{Bruk}} \le 2$, $S_{\mathrm{GLF}} \le 6$) remain unchanged.
2. **Where $\phi_{\mathrm{int}}$ Matters vs. Drops Out:**
   * **Pure Collective Dephasing ($\phi_{\mathrm{int}} = 0$):** Theorem 1 ($S \le 2\mu\sqrt{1 + \max(F_-, F_+)^2}$) holds **globally** across all $(N_A, N_B, \gamma)$ and all two-qubit states $\rho$. In a 1D superconducting waveguide analog, choosing inter-qubit spacing $d = n \lambda_0 / 2$ achieves $\phi_{\mathrm{int}} \propto \sin(2 k_0 d) = 0$ and $\gamma = \cos(2 k_0 d) = 1$ simultaneously.
   * **Uncompensated Coherent $ZZ$ Phase ($\phi_{\mathrm{int}} \neq 0$) at Small Hold Times ($f > 1/\sqrt{2}$):** Because $\mathcal{E}_\phi(\rho) = U_{\mathrm{int}} \mathcal{E}_0(\rho) U_{\mathrm{int}}^\dagger$ with $U_{\mathrm{int}} = e^{-i \phi_{\mathrm{int}} Z_A Z_B}$, at short times where single-lab coherence is still large ($f > 1/\sqrt{2}$, $N_1 < \ln 2$), $U_{\mathrm{int}}$ can convert single-flip coherences $\langle X_A \otimes I \rangle = f$ into two-body correlations $\langle Y_A \otimes Z_B \rangle = f$, reaching $S = 2\sqrt{2 f^2 + f^4} > 2\sqrt{1 + f^4}$ at $\gamma = 0, \phi_{\mathrm{int}} = \pi/4$. **Never claim Theorem 1 for $\phi_{\mathrm{int}} \neq 0$ when $f_A^2 + f_B^2 > 1$ unless $U_{\mathrm{int}}$ is echoed/compensated prior to reversal.**
   * **Exact Invariance in the Subradiant Horizon Window ($f_A, f_B \to 0, F_- \to 1$):** Once $1 \ll N_1(T) \ll (R_H / L)^2$, single-flip entries ($c d - c' d' = \pm 2$) decay to zero ($f_A, f_B \to 0$), while on $\mathrm{span}\{|+,-\rangle, |-,+\rangle\}$ ($c d = c' d' = -1$) the phase $e^{-i \phi_{\mathrm{int}}(c d - c' d')} = 1$ vanishes identically. Every asymptotic hierarchy-inversion plateau ($S_{\mathrm{Bruk}} \to 2.500$, $S_{\mathrm{GLF}} \to 6.430$ / $6.619$, $S_{\mathrm{SB,1F}} \to 2.000$) is therefore **strictly invariant under arbitrary $\phi_{\mathrm{int}}$**.

---

## 5. Milestone-by-Milestone Instructions for the Coding Agent

### Milestone 0: Repository Setup & Architecture
1. Initialize a clean Git repository (`SubradiantHorizonLF`) with MIT `LICENSE`, `.gitignore`, Python virtual environment config, Lean 4 project (`lakefile.lean`, `lean-toolchain` matching `CovariantRecordHorizonsAAE`), and `manuscript/` directory (`revtex4-2`).
2. Copy over only minimal shared polytope reference constants if needed, keeping all scripts self-contained and reproducible from CLI.

### Milestone 1: Core Physics & Numerical Verification (`lf_horizon_subradiance.py`)
1. Implement the $4 \times 4$ coherent-state Gram channel $\mathcal{E}_\phi(\rho) = G(\phi) \circ \rho$ parameterized by $(N_A, N_B, \gamma, \phi_{\mathrm{int}})$, with coherence factors:
   * $f_A = e^{-N_A / 2}$, $f_B = e^{-N_B / 2}$,
   * $F_+ = \exp\!\left[-\frac{1}{2}\left(N_A + N_B + 2\gamma\sqrt{N_A N_B}\right)\right]$,
   * $F_- = \exp\!\left[-\frac{1}{2}\left(N_A + N_B - 2\gamma\sqrt{N_A N_B}\right)\right]$.
2. Verify complete positivity (CPTP) via spectral decomposition of $G(\phi)$ into explicit diagonal Kraus operators $\sum_k K_k^\dagger K_k = I_4$.
3. Verify recovery of `v1.1.1` Table II values at $\gamma = 0, \phi_{\mathrm{int}} = 0$ ($f = 0.50$: $\Delta S_{\mathrm{Bruk}} = 0.054146$, $\Delta S_{\mathrm{GLF}} = 0.054343$).
4. **Stress-test Theorem 1 ($\phi_{\mathrm{int}} = 0$):**
   * Run a $10^6$-point randomized stress test over $(N_A, N_B \in [0, 10], \gamma \in [-1, 1], t \in [-1, 1])$ verifying both inequalities of the Cosine--Sine reduction:
     1. $\|B(t)\|_F^2 \le 1 + \max(F_-, F_+)^2$,
     2. $M(t)^2 - M(t)\|B(t)\|_F^2 + (\det B(t))^2 \ge 0$ where $M(t) = 1 + \max(F_-, F_+)^2 - (a_+ + a_- t)^2$ and $B(t) = \begin{pmatrix} a_+ t + a_- & -f_A \sqrt{1 - t^2} \\ f_B \sqrt{1 - t^2} & t \end{pmatrix}$.
   * Confirm via seesaw optimization over arbitrary two-qubit states and $\pm 1$-valued observables that $S_{\mathrm{SB,2F}}$ and $S_{\mathrm{BnLF}}$ saturate $2\mu\sqrt{1 + \max(F_-, F_+)^2}$ while $S_{\mathrm{Bruk}}$ obeys $2 + F_-^2 / (1 + F_-) \le S_{\mathrm{Bruk}} \le 2\sqrt{1 + F_{\max}^2}$ at $\mu = 1$.
5. **Document the $\phi_{\mathrm{int}} \neq 0$ vs. $\phi_{\mathrm{int}} = 0$ regimes numerically:**
   * Show explicitly that at $f = 0.8, \gamma = 0, \phi_{\mathrm{int}} = \pi/4$, coherent $ZZ$ entangling dynamics yields $S = 2\sqrt{2 f^2 + f^4} \approx 2.600 > 2\sqrt{1 + f^4} \approx 2.375$, whereas in the subradiant horizon regime ($f \le 1/\sqrt{2}$ and asymptotically $f \to 0, F_- \to 1$) all plateaus ($S_{\mathrm{Bruk}} = 2.500$, $S_{\mathrm{GLF,Eq9}} = 6.4300$, $S_{\mathrm{GLF,singlet}} = 6.6188$) are invariant under $\phi_{\mathrm{int}}$.

### Milestone 2: Lean 4 Formalization (`HorizonSubradianceBounds.lean`)
1. Formalize the algebraic singlet-sector lower bound: for all $F_- \in (0, 1]$, setting $\cos\theta = 1 / (1 + F_-)$ and $\sin\theta = \sqrt{F_-(2 + F_-)} / (1 + F_-)$ satisfies $\cos^2\theta + \sin^2\theta = 1$ and evaluates both collinear $S_{\mathrm{Bruk}}$ and singlet-polarity $S_{\mathrm{GLF}}$ to $B + F_-^2 / (1 + F_-)$, giving $2.5$ and $6.5$ at $F_- = 1$.
2. Formalize the two polynomial/exponential core lemmas of Theorem 1 ($\phi_{\mathrm{int}} = 0$):
   * Convexity endpoint bound: from $a_+ \ge f_A f_B$ and $f_A, f_B \in [0, 1]$, prove $a_+^2 + 1 - f_A^2 - f_B^2 \ge (1 - f_A^2)(1 - f_B^2) \ge 0$, whence $\|B(t)\|_F^2 \le \max(g(-1), g(+1)) = 1 + \max(F_-, F_+)^2$ for all $t \in [-1, 1]$.
   * Schur-complement positivity: prove $M(t) \ge \sigma_1(B(t))^2$ for all $t \in [-1, 1]$ under $a_+^2 - a_-^2 = F_- F_+ = f_A^2 f_B^2$ and $(1 - f_A^2)(1 - f_B^2) \ge f_A^2 f_B^2 \sinh^2(\gamma \sqrt{N_A N_B}) = a_+^2 - f_A^2 f_B^2$.
3. Ensure zero `sorry` axioms across `lake build`.

### Milestone 3: Superconducting Waveguide Analog & Circuit Noise Budget (`lf_waveguide_analog.py`)
1. Combine the circuit gate-and-readout noise model of `v1.1.1` (depolarizing parameter $\lambda = 4 r / 3$ per entangling gate, symmetric readout error $\varepsilon$, LP-relaxed bounds $2 + 4\varepsilon$ and $6 + 8\varepsilon$) with the collective bath channel $(N_1, \gamma)$ at magic waveguide spacing $\phi_{\mathrm{int}} = 0$.
2. Compute the **hardware crossover threshold**: for `ibm_marrakesh`-class ($r_{\mathrm{eff}} = 2.0\%, \varepsilon = 1.75\%$) and `Willow`-class ($r = 0.33\%, \varepsilon = 0.77\%$) parameters, find the exact collective bath depth $N_1^*$ and minimum spatial correlation $\gamma_{\min}$ above which **Two-Friend `Brukner` violates its relaxed LF bound while One-Friend `Semi-Brukner` fails to violate its relaxed bound**.
3. Generate publication-ready vector figures (`fig1_horizon_inversion.pdf`, `fig2_waveguide_phase_diagram.pdf`) with TrueType font embedding (`pdf.fonttype = 42`).

### Milestone 4: Manuscript Assembly & Automated Audit
1. Draft a concise 9--11 page `revtex4-2` manuscript following the four-section blueprint:
   * Sec. I: Introduction & Summary of Results
   * Sec. II: Collective DSW Horizon Channel, Multipole Cancellation (EM Dipole $\to$ Quadrupole, GR Mass Quadrupole $\to$ Octupole), and Causality/Static-$ZZ$ Guardrails
   * Sec. III: Exact Collective CHSH Theorem ($\phi_{\mathrm{int}} = 0$) and Subradiant LF Plateaus
   * Sec. IV: Superconducting Waveguide Analog, Circuit Crossover Thresholds, and Discussion
2. Wire up `make audit` checking zero LaTeX undefined references/citations, matching script JSON outputs against manuscript tables, and verifying `lake build` passes cleanly.
