#!/usr/bin/env python3
"""lf_t1_check.py -- energy relaxation (T1) during the hold, which the four-branch dephasing model leaves out.

Circuit model of the papers: each laboratory holds a system qubit S and a friend qubit F; the friend's
measurement is CNOT(S -> F), so the record branches are |00> ("+") and |11> ("-") of (S, F).  During a hold
of duration T the friend qubits suffer the collective dephasing of the paper (Gram matrix G on the records)
and every qubit relaxes |1> -> |0> with probability p = 1 - exp(-T/T1).  Relaxation is not a dephasing
process, so Theorem 1 does not cover it; here the maximal values are computed directly.

With N1 = 2 (Gamma_coll + Gamma_loc) T and Gamma_loc = 0.02 Gamma_coll (gamma = 0.98):
    T/T1 = N1 / (2.04 * Gamma_coll * T1).

Settings: x = 1 reads Z on the friend qubit; x >= 2 undoes the CNOT and measures n.sigma on the system qubit.
The maximum over input states is the largest eigenvalue of the Bell operator pulled back through the circuit;
the maximum over measurement directions is found by BFGS with restarts.  Gates and readout are ideal, so the
numbers isolate the effect of relaxation.

Usage: python lf_t1_check.py        (about 3 minutes; numpy and scipy only)
"""
import sys

import numpy as np
from scipy.optimize import minimize

I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], float)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0])
CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], float)      # control = first qubit (S)
SB = np.array([[0, 0, 0, 0], [0, 0, -1, 1], [0, 0, 0, 0], [0, 0, -1, -1]], float)     # Semi-Brukner
BRUK = np.array([[0, 0, 0, 0], [0, -1, 1, 0], [0, -1, -1, 0], [0, 0, 0, 0]], float)   # Brukner


def kron(*ops):
    out = np.array([[1.0]])
    for o in ops:
        out = np.kron(out, o)
    return out


def gram(n1, gamma):
    f, fm, fp = np.exp(-n1/2), np.exp(-n1*(1 - gamma)), np.exp(-n1*(1 + gamma))
    return np.array([[1, f, f, fp], [f, 1, fm, f], [f, fm, 1, f], [fp, f, f, 1]])


def hold_adjoint(op, g, p_sys, p_friend, friend_b=True):
    """Heisenberg-picture hold on qubits (S_A, F_A, S_B, F_B): relaxation on each qubit, then record dephasing."""
    out = op.astype(complex)
    for q, p in enumerate((p_sys, p_friend, p_sys, p_friend)):
        k0 = np.diag([1.0, np.sqrt(1 - p)])
        k1 = np.sqrt(p)*np.array([[0, 1], [0, 0]], float)
        ops0 = [I2]*4
        ops1 = [I2]*4
        ops0[q], ops1[q] = k0, k1
        a, b = kron(*ops0), kron(*ops1)
        out = a.conj().T @ out @ a + b.conj().T @ out @ b
    idx = np.arange(16)
    fa, fb = (idx >> 2) & 1, idx & 1                                  # bits of F_A and F_B
    if friend_b:
        branch = 2*fa + fb
        mask = g[np.ix_(branch, branch)]
    else:                                                             # Debbie idle: only Charlie's record leaks
        f_single = g[0, 2]
        mask = np.where(fa[:, None] == fa[None, :], 1.0, f_single)
    return mask*out


def lab_observable(setting, angles, has_friend):
    """Observable on (S, F) for one laboratory, including the undoing of the friend's measurement."""
    if setting == 0:
        return np.eye(4)
    if setting == 1:
        return kron(I2, Z) if has_friend else kron(Z, I2)
    th, ph = angles[setting]
    n = np.sin(th)*np.cos(ph)*X + np.sin(th)*np.sin(ph)*Y + np.cos(th)*Z
    m = kron(n, I2)
    return CNOT @ m @ CNOT if has_friend else m


def effective_bell(j, params, g, p_sys, p_friend, friend_b):
    ang_a = {2: params[0:2], 3: params[2:4]}
    ang_b = {2: params[4:6], 3: params[6:8]}
    # isometry: |psi>_{S_A S_B} |0 0>_F  ->  CNOTs
    emb = np.zeros((16, 4))
    for sa in range(2):
        for sb in range(2):
            emb[(sa << 3) | (sb << 1), 2*sa + sb] = 1.0               # friends in |0>
    prep = kron(CNOT, CNOT if friend_b else np.eye(4))
    v = prep @ emb
    total = np.zeros((4, 4), complex)
    for x in range(4):
        for y in range(4):
            if j[x, y] == 0:
                continue
            m = np.kron(lab_observable(x, ang_a, True), lab_observable(y, ang_b, friend_b))
            total += j[x, y]*(v.conj().T @ hold_adjoint(m, g, p_sys, p_friend, friend_b) @ v)
    return (total + total.conj().T)/2


def smax(j, g, p_sys, p_friend, friend_b=True, restarts=6, seed=3):
    rng = np.random.default_rng(seed)
    best = -9.0
    for _ in range(restarts):
        res = minimize(lambda q: -np.linalg.eigvalsh(effective_bell(j, q, g, p_sys, p_friend, friend_b))[-1],
                       rng.uniform(0, 2*np.pi, 8), method="BFGS")
        best = max(best, -res.fun)
    return best


def main():
    gamma = 0.98
    print("Maximal values with ideal gates; LF bound 2.  gamma = 0.98, T/T1 = N1/(2.04 Gamma_coll T1)")
    print("columns: Semi-Brukner with partner record | Brukner | Semi-Brukner, one record (Debbie idle)")
    ideal = {}
    for label, ratio in (("no relaxation", np.inf), ("Gamma_coll*T1 = 160", 160.0), ("Gamma_coll*T1 = 80", 80.0)):
        print(f"\n{label}")
        for n1 in (1.0, 3.0, 6.0, 12.0):
            p = 0.0 if np.isinf(ratio) else 1 - np.exp(-n1/(2.04*ratio))
            g = gram(n1, gamma)
            vals = (smax(SB, g, p, p), smax(BRUK, g, p, p), smax(SB, g, p, p, friend_b=False))
            if np.isinf(ratio):
                ideal[n1] = vals[0]
            # two excited qubits per branch: one relaxation event leaves the record subspace
            rule = max(2.0, (1 - p)**2*ideal[n1])
            print(f"  N1 = {n1:4.1f}  p = {p:.4f}   {vals[0]:.4f} | {vals[1]:.4f} | {vals[2]:.4f}"
                  f"     rule exp(-2T/T1) x (value without relaxation) = {rule:.4f}", flush=True)
    print("\nFriend qubits relax, system qubits ideal (one relaxing qubit per laboratory), Gamma_coll*T1 = 80:")
    for n1 in (3.0, 12.0):
        p = 1 - np.exp(-n1/(2.04*80.0))
        g = gram(n1, gamma)
        print(f"  N1 = {n1:4.1f}  Semi-Brukner with partner {smax(SB, g, 0.0, p):.4f} | Brukner {smax(BRUK, g, 0.0, p):.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
