#!/usr/bin/env python3
"""
Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness
Exact Collective Dephasing Bounds, Multipole Shielding, and Circuit-QED Realization
===================================================================================

Verification suite for Open Question 5: two (3,3,2,2) Wigner's-friend
laboratories hovering at separation L << R_H near a Killing horizon (or coupled
to a shared low-frequency bosonic bath) over holding time T.

Verifies:
1. Complete positivity (CPTP) of the 4x4 DSW coherent-state Gram channel
   rho -> G(phi_int) o rho via explicit Kraus decomposition.
2. Exact recovery of independent-bath (gamma = 0, phi_int = 0) two-friend bounds
   from v1.1.1 (CovariantRecordHorizonsAAE Table II).
3. Exact general two-qubit CHSH bound S <= max{2, 2 * mu * sqrt(1 + max(F_-, F_+)^2)}
   over all +-1-valued qubit observables (and S <= 2 * mu * sqrt(1 + max(F_-, F_+)^2)
   for traceless observables, in particular whenever S > 2), via a 10^6-point
   vectorized stress test of the O(3) Cosine--Sine / Schur-complement inequalities,
   constant-observable verification at mu < 1, and multi-start seesaw saturation.
4. Conservative static-ZZ phase structure (phi_int != 0 vs. phi_int = 0):
   - Exact commutation E_phi(rho) = E_0(U_int rho U_int^dagger): Theorem 1 holds
     globally across ALL phi_int in R when optimizing over all two-qubit states.
   - Short-hold product-state entangling witness (f = 0.8 > 1/sqrt(2), gamma = 0,
     phi_int = pi/4): product input |+x, +x> reaches S = 2*sqrt(2)*f = 2.2627 > 2
     via static ZZ entangling dynamics while still obeying S <= 2*sqrt(1 + f^4).
   - Singlet & subradiant horizon window: exact phi_int-invariance of |Psi^-> at
     all hold times T and of all asymptotic subradiant plateaus (f -> 0, gamma -> 1).
5. Exact Brukner plateau (Theorem 2) and two-tier hierarchy inversion (f -> 0, gamma -> 1):
   - One-friend Semi-Brukner drops to 2.000 (no violation),
   - Partner-shielded two-friend Semi-Brukner & Bell non-LF retain 2*sqrt(2) (+0.8284 excess),
   - Two-friend Brukner locks onto exact dimension-independent 2 + F_-^2/(1+F_-) -> 2.500,
   - Genuine LF retains +0.4300 (Eq. 9 orientation) / +0.6188 (singlet orientation / facet class).

Usage:
    python3 lf_horizon_subradiance.py
    python3 lf_horizon_subradiance.py --plot --save-json lf_horizon_subradiance.json
    python3 lf_horizon_subradiance.py --plot --fig-dir manuscript/figures --save-json manuscript/data/lf_horizon_subradiance.json
"""
from __future__ import annotations

import argparse
import json
import math
import os
from typing import Dict, List, Tuple

import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = (X, Y, Z)
STATES_CD = ((1, 1), (1, -1), (-1, 1), (-1, -1))

# Coefficient matrices J[x][y] for <A_x B_y>, with index 0 = identity (marginals).
FUNCTIONALS: Dict[str, Tuple[List[List[float]], float]] = {
    "Brukner (2F)": (
        [[0, 0, 0, 0], [0, -1, 1, 0], [0, -1, -1, 0], [0, 0, 0, 0]],
        2.0,
    ),
    "Semi-Brukner (2F)": (
        [[0, 0, 0, 0], [0, 0, -1, 1], [0, 0, 0, 0], [0, 0, -1, -1]],
        2.0,
    ),
    "Bell non-LF (2F)": (
        [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 1, -1], [0, 0, -1, -1]],
        2.0,
    ),
    "Genuine LF (Eq. 9)": (
        [[0, -1, -1, 0], [-1, -1, -2, 0], [-1, -2, 2, -1], [0, 0, -1, -1]],
        6.0,
    ),
    # Bob outcome relabeling B_y -> -B_y (same Bong et al. Genuine LF facet class,
    # oriented to the anti-aligned singlet subspace):
    "Genuine LF (singlet)": (
        [[0, 1, 1, 0], [-1, 1, 2, 0], [-1, 2, -2, 1], [0, 0, 1, 1]],
        6.0,
    ),
}


def coherence_factors(n_a: float, n_b: float, gamma: float) -> Tuple[float, float, float, float]:
    """Return (f_A, f_B, F_plus, F_minus) from soft-quantum counts (N_A, N_B) and overlap gamma."""
    if abs(gamma) > 1.0 + 1e-12:
        raise ValueError(f"gamma must lie in [-1, 1], got {gamma}")
    f_a = math.exp(-0.5 * n_a)
    f_b = math.exp(-0.5 * n_b)
    cross = 2.0 * gamma * math.sqrt(n_a * n_b)
    f_plus = math.exp(-0.5 * max(0.0, n_a + n_b + cross))
    f_minus = math.exp(-0.5 * max(0.0, n_a + n_b - cross))
    return f_a, f_b, f_plus, f_minus


def gram_matrix(
    n_a: float,
    n_b: float,
    gamma: float,
    phi_int: float = 0.0,
    asymptotic_infinite_hold: bool = False,
) -> np.ndarray:
    """4x4 Gram matrix G_{(c,d),(c',d')} = <alpha_{c',d'}|alpha_{c,d}> * exp(-i phi_int (cd - c'd'))."""
    g_mat = np.zeros((4, 4), dtype=complex)
    for i, (c, d) in enumerate(STATES_CD):
        for j, (cp, dp) in enumerate(STATES_CD):
            dc, dd = 0.5 * (c - cp), 0.5 * (d - dp)
            if asymptotic_infinite_hold:
                q_form = dc * dc + dd * dd + 2.0 * dc * dd * gamma
                mag = 1.0 if abs(q_form) < 1e-12 else 0.0
            else:
                n_diff = max(
                    0.0,
                    dc * dc * n_a + dd * dd * n_b + 2.0 * dc * dd * gamma * math.sqrt(n_a * n_b),
                )
                mag = math.exp(-0.5 * n_diff)
            phase = np.exp(-1j * phi_int * (c * d - cp * dp))
            g_mat[i, j] = mag * phase
    return g_mat


def kraus_from_gram(g_mat: np.ndarray) -> List[np.ndarray]:
    """Construct explicit diagonal Kraus operators K_k such that sum_k K_k rho K_k^dagger = G o rho."""
    vals, vecs = np.linalg.eigh((g_mat + g_mat.conj().T) / 2.0)
    if float(vals.min()) < -1e-11:
        raise RuntimeError(f"Gram matrix is not positive semidefinite: min eig = {vals.min():.3e}")
    kraus = []
    for lam, idx in zip(vals, range(len(vals))):
        if lam > 1e-15:
            kraus.append(math.sqrt(float(lam)) * np.diag(vecs[:, idx]))
    return kraus


def one_friend_bound(f_a: float, mu: float = 1.0, allow_constant: bool = True) -> float:
    """Exact one-friend Semi-Brukner maximum: Bob has no friend (N_B = 0), so gamma drops out."""
    traceless = 2.0 * mu * math.sqrt(1.0 + f_a * f_a)
    return max(2.0, traceless) if allow_constant else traceless


def collective_chsh_traceless_bound(n_a: float, n_b: float, gamma: float, mu: float = 1.0) -> float:
    """Exact two-qubit bound 2 * mu * sqrt(1 + max(F_-, F_+)^2) over traceless Bloch observables."""
    _, _, f_plus, f_minus = coherence_factors(n_a, n_b, gamma)
    f_max = max(f_plus, f_minus)
    return 2.0 * mu * math.sqrt(1.0 + f_max * f_max)


def collective_chsh_bound(
    n_a: float, n_b: float, gamma: float, mu: float = 1.0, allow_constant: bool = True
) -> float:
    """Exact Theorem 1 bound max{2, 2 * mu * sqrt(1 + max(F_-, F_+)^2)} over all +-1 qubit observables."""
    traceless = collective_chsh_traceless_bound(n_a, n_b, gamma, mu=mu)
    return max(2.0, traceless) if allow_constant else traceless


def collinear_subradiant_bound(f_minus: float, classical_bound: float) -> float:
    """Analytical singlet-sector collinear lower bound B + F_-^2 / (1 + F_-)."""
    return classical_bound + (f_minus * f_minus) / (1.0 + f_minus)


def stress_test_cosine_sine(rng: np.random.Generator, n_samples: int = 1_000_000) -> Dict[str, float]:
    """
    Vectorized stress test of Theorem 1 (phi_int = 0) Cosine--Sine reduction over
    (N_A, N_B in [0, 10], gamma in [-1, 1], t in [-1, 1]):
      1. ||B(t)||_F^2 <= 1 + max(F_-, F_+)^2
      2. M(t)^2 - M(t)||B(t)||_F^2 + (det B(t))^2 >= 0, with M(t) >= ||B(t)||_F^2 / 2
    """
    n_a = rng.uniform(0.0, 10.0, size=n_samples)
    n_b = rng.uniform(0.0, 10.0, size=n_samples)
    gamma = rng.uniform(-1.0, 1.0, size=n_samples)
    t = rng.uniform(-1.0, 1.0, size=n_samples)

    f_a = np.exp(-0.5 * n_a)
    f_b = np.exp(-0.5 * n_b)
    cross = 2.0 * gamma * np.sqrt(n_a * n_b)
    f_plus = np.exp(-0.5 * np.maximum(0.0, n_a + n_b + cross))
    f_minus = np.exp(-0.5 * np.maximum(0.0, n_a + n_b - cross))
    f_max_sq = np.maximum(f_minus, f_plus) ** 2

    a_plus = 0.5 * (f_minus + f_plus)
    a_minus = 0.5 * (f_minus - f_plus)

    # B(t) = [[a_+ t + a_-, -f_A sqrt(1 - t^2)], [f_B sqrt(1 - t^2), t]]
    one_minus_t2 = np.maximum(0.0, 1.0 - t * t)
    b00 = a_plus * t + a_minus
    frob_sq = b00 * b00 + t * t + (f_a * f_a + f_b * f_b) * one_minus_t2
    det_b = b00 * t + f_a * f_b * one_minus_t2

    bound_rhs = 1.0 + f_max_sq
    m_val = bound_rhs - (a_plus + a_minus * t) ** 2
    schur_poly = m_val * m_val - m_val * frob_sq + det_b * det_b

    max_frob_violation = float(np.max(frob_sq - bound_rhs))
    min_schur_value = float(np.min(schur_poly))
    min_branch_margin = float(np.min(m_val - 0.5 * frob_sq))
    return {
        "samples": n_samples,
        "max_frob_violation": max_frob_violation,
        "min_schur_value": min_schur_value,
        "min_branch_margin": min_branch_margin,
    }


def matrix_sign(herm: np.ndarray) -> np.ndarray:
    vals, vecs = np.linalg.eigh((herm + herm.conj().T) / 2.0)
    return (vecs * np.where(vals >= 0.0, 1.0, -1.0)) @ vecs.conj().T


def traceless_sign(herm: np.ndarray) -> np.ndarray:
    """Maximize Re Tr[herm @ O] over traceless Hermitian involutions O (eigenvalues +1 and -1)."""
    vals, vecs = np.linalg.eigh((herm + herm.conj().T) / 2.0)
    return (vecs * np.array([-1.0, 1.0])) @ vecs.conj().T


def _singlet_seed(f_minus: float, singlet_glf: bool) -> Tuple[Dict[int, np.ndarray], Dict[int, np.ndarray]]:
    """Analytical collinear seed in the anti-aligned singlet sector (|Psi^+>)."""
    cos_t = 1.0 / (1.0 + f_minus)
    sin_t = math.sqrt(max(0.0, 1.0 - cos_t * cos_t))
    if singlet_glf:
        obs_a = {0: I2, 1: Z, 2: -Z, 3: sin_t * X + cos_t * Z}
        obs_b = {0: I2, 1: Z, 2: -Z, 3: sin_t * X + cos_t * Z}
    else:
        obs_a = {0: I2, 1: Z, 2: sin_t * X + cos_t * Z, 3: X}
        obs_b = {0: I2, 1: Z, 2: -sin_t * X - cos_t * Z, 3: X}
    return obs_a, obs_b


def seesaw_collective(
    coeffs: List[List[float]],
    g_mat: np.ndarray,
    rng: np.random.Generator,
    mu: float = 1.0,
    restarts: int = 50,
    f_minus_hint: float = 0.5,
    singlet_glf: bool = False,
    allow_constant: bool = True,
) -> float:
    """Maximize a two-friend functional under rho -> G o rho over two-qubit states and +-1 observables."""
    c_arr = np.array(coeffs, dtype=float)
    eye4 = np.eye(4, dtype=complex)
    best = -math.inf
    proj_fn = matrix_sign if allow_constant else traceless_sign

    for trial in range(restarts + 2):
        if trial == 0:
            obs_a, obs_b = _singlet_seed(f_minus_hint, singlet_glf=singlet_glf)
        elif trial == 1:
            # Collinear aligned seed (Proposition 1 of v1.1.1)
            cos_t = 1.0 / (1.0 + f_minus_hint)
            sin_t = math.sqrt(max(0.0, 1.0 - cos_t * cos_t))
            obs_a = {0: I2, 1: Z, 2: -Z, 3: sin_t * X + cos_t * Z}
            obs_b = {0: I2, 1: Z, 2: -Z, 3: -sin_t * X + cos_t * Z}
        else:
            obs_a, obs_b = {0: I2, 1: Z}, {0: I2, 1: Z}
            for k in (2, 3):
                if allow_constant and rng.random() < 0.2:
                    obs_a[k] = I2 * (1.0 if rng.random() < 0.5 else -1.0)
                else:
                    ha = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                    obs_a[k] = traceless_sign(ha + ha.conj().T)
                if allow_constant and rng.random() < 0.2:
                    obs_b[k] = I2 * (1.0 if rng.random() < 0.5 else -1.0)
                else:
                    hb = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                    obs_b[k] = traceless_sign(hb + hb.conj().T)

        prev = -math.inf
        for it in range(350):
            bell_raw = sum(
                c_arr[x, y] * np.kron(obs_a[x], obs_b[y])
                for x in range(4) for y in range(4) if c_arr[x, y]
            )
            # Dual channel E*(M) = G^T o M (since Tr[(G o rho) M] = Tr[rho (G^T o M)]):
            bell_eff = g_mat.T * bell_raw
            vals, vecs = np.linalg.eigh((bell_eff + bell_eff.conj().T) / 2.0)
            psi = vecs[:, -1]
            val = float(mu * vals[-1] + (1.0 - mu) * np.real(np.trace(bell_eff)) / 4.0)
            if abs(val - prev) < 1e-13 and it > 5:
                break
            prev = val
            rho_in = mu * np.outer(psi, psi.conj()) + (1.0 - mu) * eye4 / 4.0
            rho_deph = (g_mat * rho_in).reshape(2, 2, 2, 2)
            for x in (2, 3):
                terms = [
                    c_arr[x, y] * np.einsum("abcd,db->ac", rho_deph, obs_b[y])
                    for y in range(4) if c_arr[x, y]
                ]
                if terms:
                    grad = sum(terms)
                    if np.linalg.norm(grad) > 1e-15:
                        obs_a[x] = proj_fn(grad)
            for y in (2, 3):
                terms = [
                    c_arr[x, y] * np.einsum("abcd,ca->bd", rho_deph, obs_a[x])
                    for x in range(4) if c_arr[x, y]
                ]
                if terms:
                    grad = sum(terms)
                    if np.linalg.norm(grad) > 1e-15:
                        obs_b[y] = proj_fn(grad)
        best = max(best, prev)
    return best


def self_test(rng: np.random.Generator) -> dict:
    report: dict = {}

    # (a) CPTP Kraus decomposition vs Hadamard Gram channel
    worst_kraus = 0.0
    for n_a, n_b, gamma, phi in ((0.8, 0.8, 0.9, 0.7), (0.2, 2.1, -0.6, 1.3), (1.5, 1.5, 1.0, 0.0)):
        g_mat = gram_matrix(n_a, n_b, gamma, phi_int=phi)
        kraus = kraus_from_gram(g_mat)
        tp_err = float(np.max(np.abs(sum(k.conj().T @ k for k in kraus) - np.eye(4))))
        psi = rng.normal(size=4) + 1j * rng.normal(size=4)
        psi /= np.linalg.norm(psi)
        rho = np.outer(psi, psi.conj())
        ch_err = float(np.max(np.abs(sum(k @ rho @ k.conj().T for k in kraus) - (g_mat * rho))))
        worst_kraus = max(worst_kraus, tp_err, ch_err)
    report["kraus_cptp_max_err"] = worst_kraus
    assert worst_kraus < 1e-13, worst_kraus

    # (b) Match v1.1.1 Table II at gamma = 0, phi_int = 0, f = 0.50
    n_half = -2.0 * math.log(0.5)
    g0 = gram_matrix(n_half, n_half, 0.0)
    bruk_05 = seesaw_collective(FUNCTIONALS["Brukner (2F)"][0], g0, rng, restarts=40) - 2.0
    glf_05 = seesaw_collective(FUNCTIONALS["Genuine LF (Eq. 9)"][0], g0, rng, restarts=40) - 6.0
    assert abs(bruk_05 - 0.054146) < 2e-5, bruk_05
    assert abs(glf_05 - 0.054343) < 2e-5, glf_05
    report["gamma0_f05_brukner_excess"] = bruk_05
    report["gamma0_f05_glf_excess"] = glf_05

    # (c) 10^6-point vectorized stress test of Theorem 1 Cosine--Sine inequalities
    cs_stats = stress_test_cosine_sine(rng, n_samples=1_000_000)
    assert cs_stats["max_frob_violation"] < 1e-13, cs_stats
    assert cs_stats["min_schur_value"] > -1e-13, cs_stats
    assert cs_stats["min_branch_margin"] > -1e-13, cs_stats
    report["cosine_sine_stress_test"] = cs_stats

    # (d) Exact saturation of 2 * mu * sqrt(1 + F_max^2) across symmetric & asymmetric points
    worst_chsh = 0.0
    for n_a, n_b, gamma, mu in ((1.0, 1.0, 0.85, 0.96), (0.3, 2.2, 0.7, 1.0), (0.4, 1.8, -0.8, 0.92)):
        _, _, _, f_minus = coherence_factors(n_a, n_b, gamma)
        g_mat = gram_matrix(n_a, n_b, gamma)
        exact = collective_chsh_bound(n_a, n_b, gamma, mu=mu)
        sb2 = seesaw_collective(FUNCTIONALS["Semi-Brukner (2F)"][0], g_mat, rng, mu=mu, restarts=45)
        bnlf = seesaw_collective(FUNCTIONALS["Bell non-LF (2F)"][0], g_mat, rng, mu=mu, restarts=45)
        bruk = seesaw_collective(
            FUNCTIONALS["Brukner (2F)"][0], g_mat, rng, mu=mu, restarts=45, f_minus_hint=f_minus
        )
        worst_chsh = max(worst_chsh, abs(sb2 - exact), abs(bnlf - exact))
        assert bruk <= exact + 1e-10, (bruk, exact)
        if abs(mu - 1.0) < 1e-12:
            lower = collinear_subradiant_bound(f_minus, 2.0)
            assert lower - 1e-9 <= bruk <= exact + 1e-10, (lower, bruk, exact)
    report["collective_chsh_bound_max_err"] = worst_chsh
    assert worst_chsh < 1e-9, worst_chsh

    # (d2) Unconditional mu < 1 check (Fix C1): constant +-I_2 vs traceless observables
    g_c1 = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.3, 0.0], [0.0, 0.3, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]], dtype=complex)
    mu_c1 = 0.6
    ceil_traceless_c1 = 2.0 * mu_c1 * math.sqrt(1.0 + 0.3 ** 2)
    bruk_c1_unrestricted = seesaw_collective(
        FUNCTIONALS["Brukner (2F)"][0], g_c1, rng, mu=mu_c1, restarts=35, f_minus_hint=0.3, allow_constant=True
    )
    bruk_c1_traceless = seesaw_collective(
        FUNCTIONALS["Brukner (2F)"][0], g_c1, rng, mu=mu_c1, restarts=35, f_minus_hint=0.3, allow_constant=False
    )
    sb_c1_traceless = seesaw_collective(
        FUNCTIONALS["Semi-Brukner (2F)"][0], g_c1, rng, mu=mu_c1, restarts=35, f_minus_hint=0.3, allow_constant=False
    )
    assert abs(bruk_c1_unrestricted - (1.0 + mu_c1)) < 1e-9 and bruk_c1_unrestricted <= 2.0 + 1e-12
    assert bruk_c1_traceless <= ceil_traceless_c1 + 1e-10
    assert abs(sb_c1_traceless - ceil_traceless_c1) < 1e-9
    report["mu_lt_1_constant_obs_brukner"] = bruk_c1_unrestricted
    report["mu_lt_1_traceless_ceiling"] = ceil_traceless_c1

    # (d3) Exact Brukner plateau Theorem 2 (ExactPlateau.lean): 2 + F_-^2 / (1 + F_-) at f_A = f_B = F_+ = 0
    worst_plateau = 0.0
    for fm_test in (0.2, 0.5, 0.8, 1.0):
        g_plat = np.array(
            [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, fm_test, 0.0], [0.0, fm_test, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]],
            dtype=complex,
        )
        opt_plat = seesaw_collective(
            FUNCTIONALS["Brukner (2F)"][0], g_plat, rng, restarts=50, f_minus_hint=fm_test
        )
        exact_plat = collinear_subradiant_bound(fm_test, 2.0)
        worst_plateau = max(worst_plateau, abs(opt_plat - exact_plat))
    assert worst_plateau < 1e-9, worst_plateau
    report["exact_brukner_plateau_max_err"] = worst_plateau

    # (d4) Direct evaluation of _singlet_seed on |Psi^+> for Proposition 1 (6 + F_-^2 / (1 + F_-))
    psi_plus = np.array([0.0, 1.0, 1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    rho_psi_plus = np.outer(psi_plus, psi_plus.conj())
    c_glf_sing = np.array(FUNCTIONALS["Genuine LF (singlet)"][0], dtype=float)
    for fm_seed in (0.25, 0.6, 1.0):
        g_seed = np.array(
            [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, fm_seed, 0.0], [0.0, fm_seed, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]],
            dtype=complex,
        )
        oa_s, ob_s = _singlet_seed(fm_seed, singlet_glf=True)
        bell_s = sum(
            c_glf_sing[x, y] * np.kron(oa_s[x], ob_s[y])
            for x in range(4) for y in range(4) if c_glf_sing[x, y]
        )
        val_s = float(np.real(np.trace((g_seed * rho_psi_plus) @ bell_s)))
        target_s = collinear_subradiant_bound(fm_seed, 6.0)
        assert abs(val_s - target_s) < 1e-14, (val_s, target_s)

    # (e) Static ZZ commutation identity & short-hold product-state entangling witness
    #     E_phi(rho) = E_0(U_int rho U_int^dagger) => global state optimum is phi_int-invariant,
    #     while product state |+x,+x> reaches S = 2*sqrt(2)*f > 2 for f > 1/sqrt(2) at phi_int = pi/4.
    f_short = 0.8
    n_short = -2.0 * math.log(f_short)
    g_short_0 = gram_matrix(n_short, n_short, 0.0, phi_int=0.0)
    g_short_zz = gram_matrix(n_short, n_short, 0.0, phi_int=math.pi / 4.0)
    bn_short_0 = seesaw_collective(FUNCTIONALS["Bell non-LF (2F)"][0], g_short_0, rng, restarts=45)
    bn_short_zz = seesaw_collective(FUNCTIONALS["Bell non-LF (2F)"][0], g_short_zz, rng, restarts=45)
    target_global = 2.0 * math.sqrt(1.0 + f_short ** 4)
    assert abs(bn_short_0 - target_global) < 1e-8, (bn_short_0, target_global)
    assert abs(bn_short_zz - target_global) < 1e-8, (bn_short_zz, target_global)
    plus_x = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    psi_prod = np.kron(plus_x, plus_x)
    rho_prod_zz = np.outer(psi_prod, psi_prod.conj()) * g_short_zz
    t_prod = np.array(
        [[np.real(np.trace(rho_prod_zz @ np.kron(pa, pb))) for pb in PAULIS] for pa in PAULIS]
    )
    sv_prod = np.linalg.svd(t_prod, compute_uv=False)
    s_prod_zz = float(2.0 * math.sqrt(sv_prod[0] ** 2 + sv_prod[1] ** 2))
    assert abs(s_prod_zz - 2.0 * math.sqrt(2.0) * f_short) < 1e-12, s_prod_zz
    report["short_hold_f08_global_chsh"] = bn_short_zz
    report["short_hold_f08_product_zz_chsh"] = s_prod_zz

    # (f) Static ZZ phase invariance & asymptotic subradiant plateau (f -> 0, gamma = +1)
    g_inf_0 = gram_matrix(1.0, 1.0, 1.0, phi_int=0.0, asymptotic_infinite_hold=True)
    g_inf_phi = gram_matrix(1.0, 1.0, 1.0, phi_int=1.93, asymptotic_infinite_hold=True)
    bruk_inf = seesaw_collective(FUNCTIONALS["Brukner (2F)"][0], g_inf_0, rng, restarts=60, f_minus_hint=1.0)
    bruk_phi = seesaw_collective(FUNCTIONALS["Brukner (2F)"][0], g_inf_phi, rng, restarts=60, f_minus_hint=1.0)
    glf9_0 = seesaw_collective(FUNCTIONALS["Genuine LF (Eq. 9)"][0], g_inf_0, rng, restarts=60, f_minus_hint=1.0)
    glf9_phi = seesaw_collective(FUNCTIONALS["Genuine LF (Eq. 9)"][0], g_inf_phi, rng, restarts=60, f_minus_hint=1.0)
    glf_sing_0 = seesaw_collective(
        FUNCTIONALS["Genuine LF (singlet)"][0], g_inf_0, rng, restarts=60, f_minus_hint=1.0, singlet_glf=True
    )
    glf_sing_phi = seesaw_collective(
        FUNCTIONALS["Genuine LF (singlet)"][0], g_inf_phi, rng, restarts=60, f_minus_hint=1.0, singlet_glf=True
    )
    assert abs(bruk_inf - 2.5) < 1e-9 and abs(bruk_phi - 2.5) < 1e-9, (bruk_inf, bruk_phi)
    assert abs(glf9_0 - glf9_phi) < 1e-6 and glf9_0 > 6.429, (glf9_0, glf9_phi)
    assert abs(glf_sing_0 - glf_sing_phi) < 1e-6 and glf_sing_phi > 6.618, (glf_sing_0, glf_sing_phi)
    report["subradiant_limit_brukner"] = bruk_inf
    report["subradiant_limit_glf_eq9"] = glf9_0
    report["subradiant_limit_glf_singlet"] = glf_sing_phi
    report["subradiant_phi_invariance_max_diff"] = max(
        abs(bruk_inf - bruk_phi), abs(glf9_0 - glf9_phi), abs(glf_sing_0 - glf_sing_phi)
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Collective Killing-horizon subradiance in EWFS")
    parser.add_argument("--plot", action="store_true", help="Save publication PDF/PNG figures")
    parser.add_argument(
        "--fig-dir",
        type=str,
        default="",
        help="Optional directory for fig1_horizon_inversion.pdf/.png (default writes lf_horizon_subradiance.pdf/.png in cwd)",
    )
    parser.add_argument("--save-json", type=str, default="", help="Optional path for JSON output")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)

    print("=" * 84)
    print("Collective Horizon Decoherence & Hierarchy Inversion in (3,3,2,2) EWFS")
    print("=" * 84)

    rep = self_test(rng)
    cs = rep["cosine_sine_stress_test"]
    print("\n[1] Self-test passed")
    print(f"  Kraus CPTP vs Gram Schur channel max |diff| : {rep['kraus_cptp_max_err']:.2e}")
    print(f"  v1.1.1 gamma=0, f=0.50 recovery             : Brukner +{rep['gamma0_f05_brukner_excess']:.6f}, "
          f"GLF +{rep['gamma0_f05_glf_excess']:.6f}")
    print(f"  Cosine-Sine 10^6-pt stress test             : max Frob diff = {cs['max_frob_violation']:.2e}, "
          f"min Schur = {cs['min_schur_value']:.2e}")
    print(f"  Collective CHSH Theorem 1 max |diff|        : {rep['collective_chsh_bound_max_err']:.2e}")
    print(f"  Short-hold ZZ check (f=0.8, phi=pi/4)       : global = {rep['short_hold_f08_global_chsh']:.6f}, "
          f"|+x,+x> = {rep['short_hold_f08_product_zz_chsh']:.6f}")
    print(f"  Asymptotic plateau (f -> 0, gamma = 1)      : Brukner = {rep['subradiant_limit_brukner']:.6f}, "
          f"GLF (Eq.9) = {rep['subradiant_limit_glf_eq9']:.6f}, "
          f"GLF (singlet) = {rep['subradiant_limit_glf_singlet']:.6f}")

    # Sweep holding depth N_1 = 2 * ln(1/f) at fixed L / R_H -> gamma = 1 - kappa * (L/R_H)^2
    gamma_horizon = 0.98
    n_grid = [0.0, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
    print(f"\n[2] Hierarchy Inversion Sweep at Shared-Horizon Overlap gamma = {gamma_horizon:.2f} (mu = 1)")
    header = (
        f"  {'N_1':>5} {'f_1':>8} {'F_minus':>8} | {'1F Semi-Bruk':>12} {'2F Semi-Bruk':>12} "
        f"{'2F Brukner':>12} {'2F GLF (max)':>13} {'2F GLF (Eq9)':>13} {'2F GLF (sing)':>13}"
    )
    print(header)
    print("  " + "-" * (len(header) - 2))

    sweep_rows = []
    for n1 in n_grid:
        f1, _, f_plus, f_minus = coherence_factors(n1, n1, gamma_horizon)
        g_mat = gram_matrix(n1, n1, gamma_horizon)
        ex_1f = one_friend_bound(f1) - 2.0
        ex_2f_sb_exact = collective_chsh_bound(n1, n1, gamma_horizon) - 2.0
        ex_2f_sb = seesaw_collective(FUNCTIONALS["Semi-Brukner (2F)"][0], g_mat, rng, f_minus_hint=f_minus) - 2.0
        assert abs(ex_2f_sb - ex_2f_sb_exact) < 1e-9, (ex_2f_sb, ex_2f_sb_exact)
        ex_bruk = seesaw_collective(FUNCTIONALS["Brukner (2F)"][0], g_mat, rng, f_minus_hint=f_minus) - 2.0
        assert (
            collinear_subradiant_bound(f_minus, 0.0) - 1e-9
            <= ex_bruk
            <= collinear_subradiant_bound(f_minus, 0.0) + 4.0 * f1 + f_plus + 1e-9
        )
        ex_glf9 = seesaw_collective(FUNCTIONALS["Genuine LF (Eq. 9)"][0], g_mat, rng, f_minus_hint=f_minus) - 6.0
        ex_glfs = seesaw_collective(
            FUNCTIONALS["Genuine LF (singlet)"][0], g_mat, rng, f_minus_hint=f_minus, singlet_glf=True
        ) - 6.0
        ex_glf_max = max(ex_glf9, ex_glfs)
        sweep_rows.append({
            "N_1": n1,
            "f_1": f1,
            "F_minus": f_minus,
            "excess_1F_SB": ex_1f,
            "excess_2F_SB": ex_2f_sb,
            "excess_2F_Brukner": ex_bruk,
            "excess_2F_GLF_max": ex_glf_max,
            "excess_2F_GLF_eq9": ex_glf9,
            "excess_2F_GLF_singlet": ex_glfs,
        })
        print(
            f"  {n1:5.1f} {f1:8.5f} {f_minus:8.5f} | {ex_1f:+12.6f} {ex_2f_sb:+12.6f} "
            f"{ex_bruk:+12.6f} {ex_glf_max:+13.6f} {ex_glf9:+13.6f} {ex_glfs:+13.6f}"
        )

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams["pdf.fonttype"] = 42
        plt.rcParams["ps.fonttype"] = 42

        # Dense smooth sweep from N_1 = 0.0 to 16.0 + Table I marker points [0, 0.5, 1, 2, 4, 8, 16]
        n_dense = np.concatenate([
            np.linspace(0.0, 1.0, 21),
            np.linspace(1.25, 4.0, 12),
            np.linspace(4.5, 16.0, 24),
        ])
        d_1f, d_2f_sb, d_bruk, d_glf = [], [], [], []
        for n_val in n_dense:
            nv = float(n_val)
            f1_d, _, _, fm_d = coherence_factors(nv, nv, gamma_horizon)
            g_d = gram_matrix(nv, nv, gamma_horizon)
            d_1f.append(max(1e-6, one_friend_bound(f1_d) - 2.0))
            d_2f_sb.append(collective_chsh_bound(nv, nv, gamma_horizon) - 2.0)
            d_bruk.append(
                seesaw_collective(FUNCTIONALS["Brukner (2F)"][0], g_d, rng, restarts=30, f_minus_hint=fm_d) - 2.0
            )
            g9_d = seesaw_collective(FUNCTIONALS["Genuine LF (Eq. 9)"][0], g_d, rng, restarts=30, f_minus_hint=fm_d) - 6.0
            gs_d = seesaw_collective(
                FUNCTIONALS["Genuine LF (singlet)"][0],
                g_d,
                rng,
                restarts=30,
                f_minus_hint=fm_d,
                singlet_glf=True,
            ) - 6.0
            d_glf.append(max(g9_d, gs_d))

        table_ns = {0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0}
        mk_rows = [r for r in sweep_rows if round(r["N_1"], 2) in table_ns]
        mk_ns = [r["N_1"] for r in mk_rows]

        fig, ax = plt.subplots(figsize=(6.8, 4.4))
        ax.plot(n_dense, d_1f, "-", color="C0", lw=2.0)
        ax.plot(mk_ns, [max(1e-6, r["excess_1F_SB"]) for r in mk_rows], "o", color="C0", ms=5.5)
        ax.plot([], [], "-o", color="C0", lw=2.0, ms=5.5, label="Semi-Brukner (1 friend)")

        ax.plot(n_dense, d_2f_sb, "--", color="C3", lw=2.0)
        ax.plot(mk_ns, [r["excess_2F_SB"] for r in mk_rows], "D", color="C3", ms=5.0)
        ax.plot([], [], "--D", color="C3", lw=2.0, ms=5.0, label="Semi-Brukner (2 friends, partner-shielded)")

        ax.plot(n_dense, d_bruk, "-", color="C1", lw=2.0)
        ax.plot(mk_ns, [r["excess_2F_Brukner"] for r in mk_rows], "s", color="C1", ms=5.5)
        ax.plot([], [], "-s", color="C1", lw=2.0, ms=5.5, label="Brukner (2 friends)")

        ax.plot(n_dense, d_glf, "-", color="C2", lw=2.0)
        ax.plot(mk_ns, [r["excess_2F_GLF_max"] for r in mk_rows], "^", color="C2", ms=6.0)
        ax.plot([], [], "-^", color="C2", lw=2.0, ms=6.0, label="Genuine LF (2 friends, facet class)")
        ax.set_yscale("log")
        ax.set_xlim(-0.35, 16.4)
        ax.set_ylim(1e-4, 2.0)
        ax.set_xlabel(r"Single-laboratory horizon soft-quantum count $\langle N_1(T) \rangle$")
        ax.set_ylabel(r"Quantum violation excess $\Delta S = S_{\max} - B$")
        ax.set_title(rf"Horizon Hierarchy Inversion ($\gamma = {gamma_horizon}$, $1 - \gamma \sim L^2/R_H^2$)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(loc="lower left")
        fig.tight_layout()
        if args.fig_dir:
            os.makedirs(args.fig_dir, exist_ok=True)
            pdf_out = os.path.join(args.fig_dir, "fig1_horizon_inversion.pdf")
            png_out = os.path.join(args.fig_dir, "fig1_horizon_inversion.png")
        else:
            pdf_out = "lf_horizon_subradiance.pdf"
            png_out = "lf_horizon_subradiance.png"
        fig.savefig(pdf_out)
        fig.savefig(png_out, dpi=220)
        plt.close(fig)
        print(f"\n[OK] Saved {pdf_out} and {png_out}")

    if args.save_json:
        out_dir = os.path.dirname(args.save_json)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        with open(args.save_json, "w", encoding="utf-8") as fh:
            json.dump({"self_test": rep, "gamma": gamma_horizon, "sweep": sweep_rows}, fh, indent=2)
        print(f"[OK] Saved {args.save_json}")


if __name__ == "__main__":
    main()
