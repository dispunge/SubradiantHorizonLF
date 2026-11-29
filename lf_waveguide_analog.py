#!/usr/bin/env python3
"""
Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness
Exact Collective Dephasing Bounds, Multipole Shielding, and Circuit-QED Realization
===================================================================================

Milestone 3 circuit-QED companion to ``lf_horizon_subradiance.py``. Combines the circuit
gate-and-readout noise model of Ref. [baker2026a] (depolarizing parameter
lambda = 4 * r_2q / 3 per entangling gate, symmetric readout assignment error
eps, and exact LP-certified readout-relaxed LF bounds B_rel) with the collective
bosonic / waveguide bath channel (N_1, gamma) at magic spacing (phi_int = 0).

Verifies:
1. Exact LP primal/dual relaxed LF bounds:
   - Semi-Brukner (1F): 2 + 4 * eps
   - Brukner (2F):      2 + 4 * eps
   - Genuine LF (2F):   6 + 8 * eps (both Eq. 9 and singlet outcome polarities)
2. Exact Table II Willow-class crossover sweep (r_2q = 0.33%, eps = 0.77%,
   gamma = 0.98) across N_1 in {0.00, 0.05, 0.20, 1.00, 3.00, 6.00, 12.00}.
3. Hardware crossover thresholds:
   - N_1^(cross): bath depth where 2F Brukner margin overtakes 1F Semi-Brukner
   - N_1^(ext,1F): bath depth where 1F Semi-Brukner drops below B_rel = 2 + 4*eps
   - gamma_min: minimum spatial mode overlap required for strict hierarchy
     inversion (2F Brukner > B_rel while 1F Semi-Brukner <= B_rel)
   evaluated for both Willow-class (r_2q = 0.33%, eps = 0.77%) and
   ibm_marrakesh-class (r_eff = 2.00%, eps = 1.75%, Laux & Cavalcanti 2026).
4. Publication vector figures (pdf.fonttype = 42):
   - fig2_waveguide_phase_diagram.pdf/.png

Usage:
    python3 lf_waveguide_analog.py
    python3 lf_waveguide_analog.py --plot --fig-dir manuscript/figures --save-json manuscript/data/lf_waveguide_analog.json
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq, linprog

from lf_horizon_subradiance import (
    FUNCTIONALS,
    I2,
    X,
    Z,
    coherence_factors,
    gram_matrix,
    matrix_sign,
)

_SIGNS = (1, -1)
_OUTCOMES = list(itertools.product(_SIGNS, repeat=4))  # (a, b, c, d)
_SETTINGS = [(x, y) for x in (1, 2, 3) for y in (1, 2, 3)]

DEVICES: Dict[str, dict] = {
    "Willow": {
        "label": "Willow nominal (r_2q = 0.33%, eps = 0.77%)",
        "r2q": 0.0033,
        "eps": 0.0077,
    },
    "ibm_marrakesh": {
        "label": "ibm_marrakesh Reflex effective (r_eff = 2.00%, eps = 1.75%)",
        "r2q": 0.0200,
        "eps": 0.0175,
    },
}


def _lp_index(x: int, y: int, outcome: Tuple[int, int, int, int]) -> int:
    return _SETTINGS.index((x, y)) * 16 + _OUTCOMES.index(outcome)


def relaxed_lf_bound_lp(
    coeffs: Sequence[Sequence[float]],
    eps_a: float,
    eps_b: float,
    friends: Tuple[bool, bool],
) -> float:
    """Exact readout-relaxed LF bound with primal-dual feasibility check."""
    n = 9 * 16
    objective = np.zeros(n)
    for x, y in _SETTINGS:
        for outcome in _OUTCOMES:
            a, b = outcome[0], outcome[1]
            val = coeffs[x][y] * a * b
            if y == 1:
                val += coeffs[x][0] * a
            if x == 1:
                val += coeffs[0][y] * b
            objective[_lp_index(x, y, outcome)] = val

    a_eq, b_eq, a_ub, b_ub = [], [], [], []
    for x, y in _SETTINGS:
        row = np.zeros(n)
        for outcome in _OUTCOMES:
            row[_lp_index(x, y, outcome)] = 1.0
        a_eq.append(row)
        b_eq.append(1.0)

    for x, y in _SETTINGS:
        if y != 1:
            for a, c, d in itertools.product(_SIGNS, repeat=3):
                row = np.zeros(n)
                for b in _SIGNS:
                    row[_lp_index(x, y, (a, b, c, d))] += 1.0
                    row[_lp_index(x, 1, (a, b, c, d))] -= 1.0
                a_eq.append(row)
                b_eq.append(0.0)
        if x != 1:
            for b, c, d in itertools.product(_SIGNS, repeat=3):
                row = np.zeros(n)
                for a in _SIGNS:
                    row[_lp_index(x, y, (a, b, c, d))] += 1.0
                    row[_lp_index(1, y, (a, b, c, d))] -= 1.0
                a_eq.append(row)
                b_eq.append(0.0)

    if friends[0]:
        for y in (1, 2, 3):
            row = np.zeros(n)
            for outcome in _OUTCOMES:
                if outcome[0] != outcome[2]:
                    row[_lp_index(1, y, outcome)] = 1.0
            a_ub.append(row)
            b_ub.append(eps_a)
    if friends[1]:
        for x in (1, 2, 3):
            row = np.zeros(n)
            for outcome in _OUTCOMES:
                if outcome[1] != outcome[3]:
                    row[_lp_index(x, 1, outcome)] = 1.0
            a_ub.append(row)
            b_ub.append(eps_b)

    a_eq_arr, b_eq_arr = np.array(a_eq), np.array(b_eq)
    a_ub_arr, b_ub_arr = np.array(a_ub), np.array(b_ub)
    res = linprog(
        -objective,
        A_ub=a_ub_arr,
        b_ub=b_ub_arr,
        A_eq=a_eq_arr,
        b_eq=b_eq_arr,
        bounds=(0, None),
        method="highs",
    )
    if res.status != 0:
        raise RuntimeError(f"LP failed: {res.message}")
    u, v = res.eqlin.marginals, res.ineqlin.marginals
    reduced = -objective - a_eq_arr.T @ u - a_ub_arr.T @ v
    certified = -(b_eq_arr @ u + b_ub_arr @ v)
    if reduced.min() < -1e-7 or v.max() > 1e-7 or abs(-res.fun - certified) > 1e-7:
        raise RuntimeError("Dual certificate verification failed")
    return float(-res.fun)


def circuit_visibilities(r2q: float, eps: float) -> Tuple[float, float, float, float, float]:
    """Return (lam, mu, eta0, eta1, eta2) for 1-CNOT friend measurement & 1-CNOT reversal."""
    lam = 4.0 * r2q / 3.0
    mu = 1.0 - lam
    eta0 = 1.0 - 2.0 * eps
    eta1 = (1.0 - lam) * (1.0 - 2.0 * eps)
    eta2 = ((1.0 - lam) ** 2) * (1.0 - 2.0 * eps)
    return lam, mu, eta0, eta1, eta2


def one_friend_noisy_value(r2q: float, eps: float, n1: float) -> float:
    """1-friend Semi-Brukner circuit value (matches one_friend_closed_form of Ref. [baker2026a])."""
    _, mu, eta0, eta1, eta2 = circuit_visibilities(r2q, eps)
    f1 = math.exp(-0.5 * n1)
    return 2.0 * mu * eta0 * math.sqrt(eta1 ** 2 + (eta2 * f1) ** 2)


def two_friend_sb_noisy_value(r2q: float, eps: float, f_minus: float) -> float:
    """Partner-shielded 2-friend Semi-Brukner circuit value on |Psi^->."""
    _, mu, _, eta1, eta2 = circuit_visibilities(r2q, eps)
    return 2.0 * mu * eta2 * math.sqrt(eta1 ** 2 + (eta2 * f_minus) ** 2)


def collinear_brukner_noisy_lower(r2q: float, eps: float, f_minus: float) -> float:
    """Analytical singlet-sector collinear lower bound for noisy 2F Brukner."""
    _, mu, _, eta1, eta2 = circuit_visibilities(r2q, eps)
    # Maximize mu * [eta1^2 + 2 eta1 eta2 cos(t) - eta2^2 cos^2(t) + eta2^2 F_- sin^2(t)]
    a = eta2 * eta2 * (1.0 + f_minus)
    b = eta1 * eta2
    cos_t = min(1.0, b / a) if a > 0 else 1.0
    sin_sq = max(0.0, 1.0 - cos_t * cos_t)
    val = eta1 ** 2 + 2.0 * eta1 * eta2 * cos_t - (eta2 ** 2) * (cos_t ** 2) + (eta2 ** 2) * f_minus * sin_sq
    return mu * val


def seesaw_circuit_collective(
    coeffs: Sequence[Sequence[float]],
    g_mat: np.ndarray,
    r2q: float,
    eps: float,
    rng: np.random.Generator,
    f_minus_hint: float = 0.8,
    singlet_glf: bool = False,
    restarts: int = 45,
) -> float:
    """Seesaw optimization for a 2-friend functional under circuit gate/readout + collective bath noise."""
    _, mu, _, eta1, eta2 = circuit_visibilities(r2q, eps)
    c_arr = np.array(coeffs, dtype=float)
    eye4 = np.eye(4, dtype=complex)
    best = -math.inf

    for trial in range(restarts + 2):
        cos_t = 1.0 / (1.0 + f_minus_hint)
        sin_t = math.sqrt(max(0.0, 1.0 - cos_t * cos_t))
        if trial == 0:
            if singlet_glf:
                obs_a = {0: I2, 1: eta1 * Z, 2: -eta2 * Z, 3: eta2 * (sin_t * X + cos_t * Z)}
                obs_b = {0: I2, 1: eta1 * Z, 2: -eta2 * Z, 3: eta2 * (sin_t * X + cos_t * Z)}
            else:
                obs_a = {0: I2, 1: eta1 * Z, 2: eta2 * (sin_t * X + cos_t * Z), 3: eta2 * X}
                obs_b = {0: I2, 1: eta1 * Z, 2: -eta2 * (sin_t * X + cos_t * Z), 3: eta2 * X}
        elif trial == 1:
            obs_a = {0: I2, 1: eta1 * Z, 2: -eta2 * Z, 3: eta2 * (sin_t * X + cos_t * Z)}
            obs_b = {0: I2, 1: eta1 * Z, 2: -eta2 * Z, 3: eta2 * (-sin_t * X + cos_t * Z)}
        else:
            obs_a, obs_b = {0: I2, 1: eta1 * Z}, {0: I2, 1: eta1 * Z}
            for k in (2, 3):
                if rng.random() < 0.2:
                    obs_a[k] = I2 * (1.0 if rng.random() < 0.5 else -1.0)
                else:
                    ha = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                    obs_a[k] = eta2 * matrix_sign(ha + ha.conj().T)
                if rng.random() < 0.2:
                    obs_b[k] = I2 * (1.0 if rng.random() < 0.5 else -1.0)
                else:
                    hb = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                    obs_b[k] = eta2 * matrix_sign(hb + hb.conj().T)

        prev = -math.inf
        for it in range(280):
            bell_raw = sum(
                c_arr[x, y] * np.kron(obs_a[x], obs_b[y])
                for x in range(4) for y in range(4) if c_arr[x, y]
            )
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
                if not terms:
                    continue
                grad = sum(terms)
                tr_g = float(np.real(np.trace(grad)))
                ev = np.linalg.eigvalsh((grad + grad.conj().T) / 2.0)
                val_proj = eta2 * float(np.sum(np.abs(ev)))
                if abs(tr_g) >= val_proj:
                    obs_a[x] = I2 * (1.0 if tr_g >= 0.0 else -1.0)
                else:
                    obs_a[x] = eta2 * matrix_sign(grad)
            for y in (2, 3):
                terms = [
                    c_arr[x, y] * np.einsum("abcd,ca->bd", rho_deph, obs_a[x])
                    for x in range(4) if c_arr[x, y]
                ]
                if not terms:
                    continue
                grad = sum(terms)
                tr_g = float(np.real(np.trace(grad)))
                ev = np.linalg.eigvalsh((grad + grad.conj().T) / 2.0)
                val_proj = eta2 * float(np.sum(np.abs(ev)))
                if abs(tr_g) >= val_proj:
                    obs_b[y] = I2 * (1.0 if tr_g >= 0.0 else -1.0)
                else:
                    obs_b[y] = eta2 * matrix_sign(grad)
        best = max(best, prev)
    return best


def compute_device_thresholds(r2q: float, eps: float, gamma_ref: float, rng: np.random.Generator) -> dict:
    """Compute exact 1F extinction depth N1_ext_1F, minimum overlap gamma_min, and 2F/1F crossover N1_cross."""
    b_rel_2 = 2.0 + 4.0 * eps
    _, mu, eta0, eta1, eta2 = circuit_visibilities(r2q, eps)

    # 1. Exact 1F Semi-Brukner extinction depth N_1^* where S_1F(N_1^*) = 2 + 4*eps
    rhs_sq = (b_rel_2 / (2.0 * mu * eta0)) ** 2 - eta1 ** 2
    if rhs_sq <= 0.0:
        n1_ext_1f = math.inf
    else:
        f_crit_1f = math.sqrt(rhs_sq) / eta2
        n1_ext_1f = -2.0 * math.log(f_crit_1f) if f_crit_1f < 1.0 else 0.0

    # 2. Minimum spatial overlap gamma_min so that at N_1 = N_1^(ext,1F), 2F Brukner > 2 + 4*eps
    #    Using exact analytical collinear singlet bound (tight in the singlet regime) verified by seesaw:
    def bruk_margin_at_ext(gam: float) -> float:
        _, _, _, fm = coherence_factors(n1_ext_1f, n1_ext_1f, gam)
        g_mat = gram_matrix(n1_ext_1f, n1_ext_1f, gam)
        return seesaw_circuit_collective(
            FUNCTIONALS["Brukner (2F)"][0], g_mat, r2q, eps, rng, f_minus_hint=fm, restarts=25
        ) - b_rel_2

    gamma_min = float(brentq(bruk_margin_at_ext, 0.0, 0.999999, xtol=1e-5))

    # 3. Crossover bath depth N_1^(cross) at gamma = gamma_ref where 2F Brukner margin == 1F Semi-Brukner margin
    def diff_2f_minus_1f(n1: float) -> float:
        _, _, _, fm = coherence_factors(n1, n1, gamma_ref)
        g_mat = gram_matrix(n1, n1, gamma_ref)
        m_1f = one_friend_noisy_value(r2q, eps, n1) - b_rel_2
        m_2f = seesaw_circuit_collective(
            FUNCTIONALS["Brukner (2F)"][0], g_mat, r2q, eps, rng, f_minus_hint=fm, restarts=30
        ) - b_rel_2
        return m_2f - m_1f

    d0 = diff_2f_minus_1f(0.0)
    if d0 >= 0.0:
        n1_cross = 0.0
    else:
        n1_cross = float(brentq(diff_2f_minus_1f, 0.0, n1_ext_1f, xtol=1e-4))

    return {
        "B_rel_2": b_rel_2,
        "B_rel_6": 6.0 + 8.0 * eps,
        "N1_cross_at_gamma_ref": n1_cross,
        "N1_ext_1F": n1_ext_1f,
        "f1_ext_1F": math.exp(-0.5 * n1_ext_1f),
        "gamma_min_for_inversion": gamma_min,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Waveguide / shared-bus circuit noise budget for EWFS")
    parser.add_argument("--plot", action="store_true", help="Save fig2_waveguide_phase_diagram.pdf/.png")
    parser.add_argument("--fig-dir", type=str, default="", help="Optional output directory for figures")
    parser.add_argument("--save-json", type=str, default="", help="Optional path for JSON output")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)

    print("=" * 86)
    print("Superconducting Waveguide / Shared-Bus Analog & Hardware Crossover Verification")
    print("=" * 86)

    # 1. Verify LP-relaxed bounds for both Willow and ibm_marrakesh readout errors
    sb_1f_coeffs = [[0, 0, 0, 0], [0, 0, -1, 1], [0, 0, 0, 0], [0, 0, -1, -1]]
    for dev_key, dev in DEVICES.items():
        eps = dev["eps"]
        lp_sb = relaxed_lf_bound_lp(sb_1f_coeffs, eps, eps, (True, False))
        lp_sb2 = relaxed_lf_bound_lp(FUNCTIONALS["Semi-Brukner (2F)"][0], eps, eps, (True, True))
        lp_br = relaxed_lf_bound_lp(FUNCTIONALS["Brukner (2F)"][0], eps, eps, (True, True))
        lp_glf9 = relaxed_lf_bound_lp(FUNCTIONALS["Genuine LF (Eq. 9)"][0], eps, eps, (True, True))
        lp_glfs = relaxed_lf_bound_lp(FUNCTIONALS["Genuine LF (singlet)"][0], eps, eps, (True, True))
        assert abs(lp_sb - (2.0 + 4.0 * eps)) < 1e-9
        assert abs(lp_sb2 - (2.0 + 4.0 * eps)) < 1e-9
        assert abs(lp_br - (2.0 + 4.0 * eps)) < 1e-9
        assert abs(lp_glf9 - (6.0 + 8.0 * eps)) < 1e-9
        assert abs(lp_glfs - (6.0 + 8.0 * eps)) < 1e-9
    print("\n[1] Primal-dual LP relaxed bounds verified (2 + 4*eps and 6 + 8*eps across all polarities)")

    # 2. Willow Table II verification sweep at gamma = 0.98
    gamma_ref = 0.98
    willow = DEVICES["Willow"]
    n_table = [0.00, 0.05, 0.20, 1.00, 3.00, 6.00, 12.00]
    b_rel_2 = 2.0 + 4.0 * willow["eps"]
    b_rel_6 = 6.0 + 8.0 * willow["eps"]

    print(f"\n[2] Willow-Class Hardware Crossover Sweep (r_2q = 0.33%, eps = 0.77%, gamma = {gamma_ref:.2f})")
    header = (
        f"  {'N_1':>6} {'f':>8} {'F_-':>8} | {'1F Semi-Bruk':>13} {'2F Semi-Bruk':>13} "
        f"{'2F Brukner':>12} {'2F GLF (max)':>13} {'2F GLF (Eq9)':>13} {'2F GLF (sing)':>14}"
    )
    print(header)
    print("  " + "-" * (len(header) - 2))

    willow_rows: List[dict] = []
    for n1 in n_table:
        f1, _, _, fm = coherence_factors(n1, n1, gamma_ref)
        g_mat = gram_matrix(n1, n1, gamma_ref)
        m_1f = one_friend_noisy_value(willow["r2q"], willow["eps"], n1) - b_rel_2
        m_2f_sb_exact = two_friend_sb_noisy_value(willow["r2q"], willow["eps"], fm) - b_rel_2
        m_2f_sb = seesaw_circuit_collective(
            FUNCTIONALS["Semi-Brukner (2F)"][0], g_mat, willow["r2q"], willow["eps"], rng, f_minus_hint=fm
        ) - b_rel_2
        assert abs(m_2f_sb - m_2f_sb_exact) < 1e-8, (m_2f_sb, m_2f_sb_exact)
        m_bruk = seesaw_circuit_collective(
            FUNCTIONALS["Brukner (2F)"][0], g_mat, willow["r2q"], willow["eps"], rng, f_minus_hint=fm
        ) - b_rel_2
        m_glfs = seesaw_circuit_collective(
            FUNCTIONALS["Genuine LF (singlet)"][0],
            g_mat,
            willow["r2q"],
            willow["eps"],
            rng,
            f_minus_hint=fm,
            singlet_glf=True,
        ) - b_rel_6
        m_glf9 = seesaw_circuit_collective(
            FUNCTIONALS["Genuine LF (Eq. 9)"][0], g_mat, willow["r2q"], willow["eps"], rng, f_minus_hint=fm
        ) - b_rel_6
        m_glf_max = max(m_glf9, m_glfs)
        willow_rows.append({
            "N_1": n1,
            "f": f1,
            "F_minus": fm,
            "margin_1F_SB": m_1f,
            "margin_2F_SB": m_2f_sb,
            "margin_2F_Brukner": m_bruk,
            "margin_2F_GLF_max": m_glf_max,
            "margin_2F_GLF_singlet": m_glfs,
            "margin_2F_GLF_eq9": m_glf9,
        })
        print(
            f"  {n1:6.2f} {f1:8.4f} {fm:8.4f} | {m_1f:+13.4f} {m_2f_sb:+13.4f} "
            f"{m_bruk:+12.4f} {m_glf_max:+13.4f} {m_glf9:+13.4f} {m_glfs:+14.4f}"
        )

    # 2b. ibm_marrakesh calibrated reference sweep at gamma = 0.98
    ibm = DEVICES["ibm_marrakesh"]
    b_ibm_2 = 2.0 + 4.0 * ibm["eps"]
    ibm_rows: List[dict] = []
    for n1 in n_table:
        f1, _, _, fm = coherence_factors(n1, n1, gamma_ref)
        g_mat = gram_matrix(n1, n1, gamma_ref)
        m_1f_ibm = one_friend_noisy_value(ibm["r2q"], ibm["eps"], n1) - b_ibm_2
        m_2f_sb_ibm = two_friend_sb_noisy_value(ibm["r2q"], ibm["eps"], fm) - b_ibm_2
        m_bruk_ibm = seesaw_circuit_collective(
            FUNCTIONALS["Brukner (2F)"][0], g_mat, ibm["r2q"], ibm["eps"], rng, f_minus_hint=fm
        ) - b_ibm_2
        ibm_rows.append({
            "N_1": n1,
            "f": f1,
            "F_minus": fm,
            "margin_1F_SB": m_1f_ibm,
            "margin_2F_SB": m_2f_sb_ibm,
            "margin_2F_Brukner": m_bruk_ibm,
        })

    # 3. Crossover & minimum-overlap thresholds for Willow and ibm_marrakesh
    print(f"\n[3] Device Crossover & Minimum Spatial Overlap Thresholds (reference gamma = {gamma_ref:.2f})")
    thresholds: Dict[str, dict] = {}
    for dev_key, dev in DEVICES.items():
        th = compute_device_thresholds(dev["r2q"], dev["eps"], gamma_ref, rng)
        thresholds[dev_key] = {**dev, **th}
        print(
            f"  {dev_key:14s}: N_1^(cross) = {th['N1_cross_at_gamma_ref']:.4f}, "
            f"N_1^(ext,1F) = {th['N1_ext_1F']:.4f} (f_1 = {th['f1_ext_1F']:.4f}), "
            f"gamma_min = {th['gamma_min_for_inversion']:.4f}"
        )

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        plt.rcParams["pdf.fonttype"] = 42
        plt.rcParams["ps.fonttype"] = 42

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

        # Panel (a): Willow margin trajectories vs bath depth N_1(T)
        n_dense = np.concatenate([np.linspace(0.0, 1.0, 16), np.linspace(1.5, 12.0, 15)])
        m1_curve, m2sb_curve, mbr_curve, mglf_curve = [], [], [], []
        for n1 in n_dense:
            _, _, _, fm = coherence_factors(float(n1), float(n1), gamma_ref)
            g_mat = gram_matrix(float(n1), float(n1), gamma_ref)
            m1_curve.append(one_friend_noisy_value(willow["r2q"], willow["eps"], float(n1)) - b_rel_2)
            m2sb_curve.append(two_friend_sb_noisy_value(willow["r2q"], willow["eps"], fm) - b_rel_2)
            mbr_curve.append(
                seesaw_circuit_collective(
                    FUNCTIONALS["Brukner (2F)"][0], g_mat, willow["r2q"], willow["eps"], rng,
                    f_minus_hint=fm, restarts=25
                ) - b_rel_2
            )
            g9_c = seesaw_circuit_collective(
                FUNCTIONALS["Genuine LF (Eq. 9)"][0], g_mat, willow["r2q"], willow["eps"], rng,
                f_minus_hint=fm, restarts=25
            ) - b_rel_6
            gs_c = seesaw_circuit_collective(
                FUNCTIONALS["Genuine LF (singlet)"][0], g_mat, willow["r2q"], willow["eps"], rng,
                f_minus_hint=fm, singlet_glf=True, restarts=25
            ) - b_rel_6
            mglf_curve.append(max(g9_c, gs_c))

        ax1.axhline(0.0, color="k", ls="--", lw=1.0, alpha=0.7, label=r"Readout-relaxed LF bound ($S = B_{\mathrm{rel}}$)")
        ax1.plot(n_dense, m1_curve, "o-", color="C0", ms=4, lw=2.0, label="1F Semi-Brukner")
        ax1.plot(n_dense, m2sb_curve, "D--", color="C3", ms=3.8, lw=2.0, label="2F Semi-Brukner (shielded)")
        ax1.plot(n_dense, mbr_curve, "s-", color="C1", ms=4, lw=2.0, label="2F Brukner")
        ax1.plot(n_dense, mglf_curve, "^-", color="C2", ms=4, lw=2.0, label="2F Genuine LF (facet class)")
        ax1.axvline(thresholds["Willow"]["N1_ext_1F"], color="C0", ls=":", lw=1.2)
        ax1.set_xlabel(r"Collective bath depth $N_1(T) = 2(\Gamma_{\mathrm{coll}} + \Gamma_{\mathrm{loc}})T$")
        ax1.set_ylabel(r"Relaxed violation margin $S_{\max} - B_{\mathrm{rel}}$")
        ax1.set_title(r"(a) Willow-class crossover ($\gamma = 0.98$)")
        ax1.grid(True, alpha=0.3)
        ax1.legend(fontsize=7.8, loc="upper right")

        # Panel (b): Smooth vector phase diagram in (N_1, 1 - gamma) via 1D brentq curve
        n_ext = thresholds["Willow"]["N1_ext_1F"]
        n_curve = np.unique(
            np.concatenate([
                np.linspace(0.0, n_ext, 36),
                np.linspace(n_ext, 12.0, 56),
            ])
        )
        y_min, y_max = 1e-3, 1.0
        omg_crit = np.zeros_like(n_curve)

        for idx, nv in enumerate(n_curve):
            n_val = float(nv)
            if n_val <= 1e-12:
                omg_crit[idx] = y_max
                continue

            def margin_at_omg(omg_val: float) -> float:
                fm_val = math.exp(-n_val * omg_val)
                return collinear_brukner_noisy_lower(willow["r2q"], willow["eps"], fm_val) - b_rel_2

            low_m = margin_at_omg(y_min)
            high_m = margin_at_omg(2.0)  # gamma = -1 upper limit
            if low_m <= 0.0:
                omg_crit[idx] = y_min
            elif high_m >= 0.0:
                omg_crit[idx] = y_max
            else:
                root = float(brentq(margin_at_omg, y_min, 2.0, xtol=1e-7))
                omg_crit[idx] = min(y_max, max(y_min, root))

        mask_left = n_curve <= n_ext + 1e-9
        mask_right = n_curve >= n_ext - 1e-9

        # Base gray region (neither violated / above critical boundary)
        ax2.fill_between(n_curve, y_min, y_max, color="#f0f0f0", zorder=1)
        # Left of N_1^*: below boundary => Both 1F and 2F violated; above boundary => Only 1F violated
        ax2.fill_between(
            n_curve[mask_left], y_min, omg_crit[mask_left], color="#d9ead3", zorder=2
        )
        ax2.fill_between(
            n_curve[mask_left], omg_crit[mask_left], y_max, color="#cfe2f3", zorder=2
        )
        # Right of N_1^*: below boundary => Hierarchy Inversion (2F violated, 1F dead)
        ax2.fill_between(
            n_curve[mask_right], y_min, omg_crit[mask_right], color="#fce5cd", zorder=2
        )
        # Smooth analytical/brentq boundary curve 1 - gamma_min(N_1)
        mask_vis = omg_crit < y_max - 1e-6
        ax2.plot(
            n_curve[mask_vis],
            omg_crit[mask_vis],
            "-",
            color="#b45f06",
            lw=1.8,
            zorder=3,
            label=r"2F Brukner boundary $1 - \gamma_{\min}(N_1)$",
        )
        ax2.axhline(0.02, color="C3", ls="--", lw=1.4, zorder=4, label=r"$\gamma = 0.98$ ($1 - \gamma = 0.02$)")
        ax2.axvline(
            n_ext,
            color="C0",
            ls=":",
            lw=1.5,
            zorder=4,
            label=rf"1F extinction $N_1^* = {n_ext:.2f}$",
        )
        ax2.set_yscale("log")
        ax2.set_xlim(0.0, 12.0)
        ax2.set_ylim(y_min, y_max)
        ax2.set_xlabel(r"Collective bath depth $N_1(T)$")
        ax2.set_ylabel(r"Multipole / waveguide imperfection $1 - \gamma$")
        ax2.set_title(r"(b) Hierarchy-inversion phase diagram (Willow)")
        ax2.text(
            6.6,
            0.0038,
            "Hierarchy Inversion\n(2F violated, 1F dead)",
            fontsize=9,
            fontweight="bold",
            ha="center",
            zorder=5,
        )
        ax2.text(1.08, 0.0038, "Both\nviolated", fontsize=8.5, ha="center", zorder=5)
        ax2.text(9.6, 0.135, "No LF violation", fontsize=9, ha="center", color="#555555", zorder=5)
        ax2.grid(True, which="both", alpha=0.22, zorder=3)
        ax2.legend(fontsize=8, framealpha=0.95, loc="upper right")

        fig.tight_layout()
        if args.fig_dir:
            os.makedirs(args.fig_dir, exist_ok=True)
            pdf_out = os.path.join(args.fig_dir, "fig2_waveguide_phase_diagram.pdf")
            png_out = os.path.join(args.fig_dir, "fig2_waveguide_phase_diagram.png")
        else:
            pdf_out = "lf_waveguide_analog.pdf"
            png_out = "lf_waveguide_analog.png"
        fig.savefig(pdf_out)
        fig.savefig(png_out, dpi=220)
        plt.close(fig)
        print(f"\n[OK] Saved {pdf_out} and {png_out}")

    if args.save_json:
        out_dir = os.path.dirname(args.save_json)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        payload = {
            "gamma_ref": gamma_ref,
            "willow_table_ii": willow_rows,
            "ibm_marrakesh_sweep": ibm_rows,
            "device_thresholds": thresholds,
        }
        with open(args.save_json, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)
        print(f"[OK] Saved {args.save_json}")


if __name__ == "__main__":
    main()
