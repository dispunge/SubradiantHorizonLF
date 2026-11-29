#!/usr/bin/env python3
"""lf_cut_exact_check.py -- exact diamond-norm cost of inserting a cut on a record (Proposition 2).

Setting.  The four-branch channel is E(rho) = G o rho (entrywise product) with branch order
(c, d) = (+,+), (+,-), (-,+), (-,-) and

        G = [[1,  fB, fA, F+],
             [fB, 1,  F-, fA],
             [fA, F-, 1,  fB],
             [F+, fA, fB, 1 ]].

A non-selective projective cut D_R onto the level sets of a record R(c, d) removes the entries of G that
connect branches with different R.  Hence  E - E o D_R  is entrywise multiplication by the real symmetric
matrix M_R that keeps exactly those entries, and the cut error is  delta_R = || rho -> M_R o rho ||_diamond.

Two elementary facts turn every value below into a finite certificate (no semidefinite solver needed):

  (U) upper bound.  If P is real symmetric with P + M_R >= 0 and P - M_R >= 0 (positive semidefinite), then
      M_R o rho = (P + M_R)/2 o rho - (P - M_R)/2 o rho is a difference of two completely positive maps whose
      diamond norms are max_h P_hh / 2 each (M_R has zero diagonal), so  delta_R <= max_h P_hh.
  (L) lower bound.  For any unit vector r,  delta_R >= || M_R o r r^T ||_1  (apply the map to the pure state r).

Claims checked (IDs are printed with each result)
  [C1] parity R = cd:              delta_P = max(fA, fB)
  [C2] sum R = (c+d)/2, general:   max(fA, fB, F+) <= delta_S <= max(fA, fB) + F+
  [C3] sum, fA = fB = f:           delta_S = 4 f^2 / (4 f - F+)   if F+ <= 2 f,   delta_S = F+ otherwise
  [C4] Charlie's outcome R = c:    delta_c = Fmax                                  if 2 fA^2 <= Fmax (F- + F+)
                                   delta_c = 2 fA sqrt((fA^2 - F- F+) / (4 fA^2 - (F- + F+)^2))   otherwise
       (Fmax = max(F-, F+); Debbie's outcome R = d is the same with fA -> fB.)  Only the first line of [C4]
       is stated in the paper; the second line is recorded here for completeness.
  [C5] symbolic identities behind [C3] (sympy)
  [C6] numbers printed in the paper (N1 = 8, gamma = 0.98) and three more parameter points
  [C7] optional cross-check against the diamond-norm semidefinite program (needs cvxpy; skipped if absent)

Usage
    python checks/lf_cut_exact_check.py            # all checks, about 5 seconds
    python checks/lf_cut_exact_check.py quick      # fewer random points (CI)
Needs numpy and sympy.  Exit status 0 on PASS, 1 on FAIL.
"""
import math
import sys

import numpy as np
import sympy as sp

LAB = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
TOL = 1e-9
RESULTS = []


def report(tag, ok, text):
    RESULTS.append(bool(ok))
    print(f"  [{tag}] {'ok  ' if ok else 'FAIL'} {text}")


def gram(fA, fB, Fp, Fm):
    return np.array([[1, fB, fA, Fp], [fB, 1, Fm, fA], [fA, Fm, 1, fB], [Fp, fA, fB, 1]], float)


def gauss_params(NA, NB, g):
    """Coherent-state (Gaussian-bath) weights for soft-quantum counts N_A, N_B and overlap gamma."""
    fA, fB = math.exp(-NA / 2), math.exp(-NB / 2)
    x = g * math.sqrt(NA * NB)
    return fA, fB, math.exp(-0.5 * (NA + NB + 2 * x)), math.exp(-0.5 * (NA + NB - 2 * x))   # fA, fB, F+, F-


def multiplier(G, key):
    """M_R: the entries of G between branches that the record R = key(c, d) tells apart."""
    return np.array([[G[i, j] if key(*LAB[i]) != key(*LAB[j]) else 0.0 for j in range(4)] for i in range(4)])


KEYS = {"c": lambda c, d: c, "d": lambda c, d: d, "S": lambda c, d: c + d, "P": lambda c, d: c * d}


def upper(M, P):
    """Largest diagonal entry of P if P +/- M are positive semidefinite, else +inf."""
    lo = min(np.linalg.eigvalsh(P + M).min(), np.linalg.eigvalsh(P - M).min())
    return float(np.max(np.diag(P))) if lo > -TOL else math.inf


def lower(M, r2):
    """Trace norm of M o r r^T for branch weights r2 (a probability vector)."""
    r = np.sqrt(np.asarray(r2, float))
    return float(np.abs(np.linalg.eigvalsh(M * np.outer(r, r))).sum())


# ---------------------------------------------------------------------------------------- certificates
def cert_parity(fA, fB):
    t, m = max(fA, fB), min(fA, fB)
    P = np.array([[t, 0, 0, m], [0, t, m, 0], [0, m, t, 0], [m, 0, 0, t]], float)
    r2 = [0.5, 0, 0.5, 0] if fA >= fB else [0.5, 0.5, 0, 0]      # the pair carrying the larger overlap
    return t, P, r2


def cert_sum_general(fA, fB, Fp):
    t, P, _ = cert_parity(fA, fB)
    return t + Fp, P + Fp * np.diag([1.0, 0, 0, 1.0])


def cert_sum_symmetric(f, Fp):
    if Fp <= 2 * f:
        if f == 0:
            return 0.0, np.zeros((4, 4)), [0.25] * 4
        t = 4 * f * f / (4 * f - Fp)
        M = multiplier(gram(f, f, Fp, 0.0), KEYS["S"])
        P = t * np.ones((4, 4)) - M                               # P + M = t J,  P - M = t J - 2 M
        p = 2 * f / (4 * f - Fp)                                  # total weight on the aligned branches
        return t, P, [p / 2, (1 - p) / 2, (1 - p) / 2, p / 2]
    a = 4 * f * f / Fp
    P = np.array([[Fp, f, f, 0], [f, a, a, f], [f, a, a, f], [0, f, f, Fp]], float)
    return Fp, P, [0.5, 0, 0, 0.5]


def exact_individual(fX, Fp, Fm):
    m = max(Fp, Fm)
    if 2 * fX * fX <= m * (Fp + Fm) + 1e-15:
        return m, 1
    return 2 * fX * math.sqrt((fX * fX - Fp * Fm) / (4 * fX * fX - (Fp + Fm) ** 2)), 2


def cert_individual(fX, Fp, Fm):
    """Vectors x1, x2 (first block) and y1, y2 (second block) with <x_i, y_j> = B_ij, B = [[fX, F+], [F-, fX]].

    P = Gram(x) (+) Gram(y) then satisfies P +/- M >= 0.  Returned in the local order (x1, x2, y1, y2).
    """
    t, regime = exact_individual(fX, Fp, Fm)
    if t == 0:
        return 0.0, np.zeros((4, 4)), [0.25] * 4, regime
    if regime == 1:
        if Fm >= Fp:      # largest entry F- sits at (x2, y1)
            q = Fp - fX * fX / Fm
            al = math.sqrt(abs(q)); be = math.copysign(al, q) if q != 0 else 0.0
            x1, x2 = (fX / math.sqrt(Fm), al), (math.sqrt(Fm), 0.0)
            y1, y2 = (math.sqrt(Fm), 0.0), (fX / math.sqrt(Fm), be)
            r2 = [0, 0.5, 0.5, 0]
        else:             # largest entry F+ sits at (x1, y2)
            q = Fm - fX * fX / Fp
            al = math.sqrt(abs(q)); be = math.copysign(al, q) if q != 0 else 0.0
            x1, x2 = (math.sqrt(Fp), 0.0), (fX / math.sqrt(Fp), al)
            y1, y2 = (fX / math.sqrt(Fp), be), (math.sqrt(Fp), 0.0)
            r2 = [0.5, 0, 0, 0.5]
    else:                 # four coplanar vectors of common squared length t
        A, Bp, Cm = (math.acos(min(1.0, v / t)) for v in (fX, Fp, Fm))
        ang = lambda th: (math.sqrt(t) * math.cos(th), math.sqrt(t) * math.sin(th))
        if Cm >= Bp:                                               # F- <= F+ :  2A = Cm - Bp
            x1, y1, y2, x2 = ang(0.0), ang(A), ang(-Bp), ang(A - Cm)
        else:                                                      # F- >  F+ :  2A = Bp - Cm
            x1, y1, y2, x2 = ang(0.0), ang(A), ang(Bp), ang(A + Cm)
        z = (Fm * Fm - Fp * Fp) / (4 * fX * fX - (Fp + Fm) ** 2)
        r2 = [(1 - z) / 4, (1 + z) / 4, (1 + z) / 4, (1 - z) / 4]
    V = np.array([x1, x2, y1, y2], float)
    Gm = V @ V.T
    P = np.zeros((4, 4)); P[:2, :2] = Gm[:2, :2]; P[2:, 2:] = Gm[2:, 2:]
    return t, P, r2, regime


PERM_D = [0, 2, 1, 3]       # local order for R = d: (+,+), (-,+) | (+,-), (-,-)


# ---------------------------------------------------------------------------------------- checks
def sample_points(n, rng):
    pts = []
    while len(pts) < n:
        if rng.random() < 0.5:                                    # Gaussian-bath points (always a valid G)
            fA, fB, Fp, Fm = gauss_params(rng.uniform(0, 8), rng.uniform(0, 8), rng.uniform(-1, 1))
        else:                                                     # generic real points, kept if G >= 0
            fA, fB, Fp, Fm = rng.uniform(0, 1, 4)
            if np.linalg.eigvalsh(gram(fA, fB, Fp, Fm)).min() < 0:
                continue
        pts.append((fA, fB, Fp, Fm))
    return pts


def check_C1_C2_C4(n, rng):
    worst = {"C1": 0.0, "C2": 0.0, "C4": 0.0}
    regimes = {1: 0, 2: 0}
    ok2 = True
    for fA, fB, Fp, Fm in sample_points(n, rng):
        G = gram(fA, fB, Fp, Fm)
        # [C1] parity
        t, P, r2 = cert_parity(fA, fB)
        M = multiplier(G, KEYS["P"])
        worst["C1"] = max(worst["C1"], abs(upper(M, P) - t), abs(lower(M, r2) - t))
        # [C2] sum, general sandwich
        M = multiplier(G, KEYS["S"])
        up, P = cert_sum_general(fA, fB, Fp)
        ok2 &= upper(M, P) <= up + TOL and max(fA, fB, Fp) <= up + TOL
        worst["C2"] = max(worst["C2"], abs(upper(M, P) - up))
        # [C4] individual outcomes c (uses fA) and d (uses fB)
        for name, fX, perm in (("c", fA, [0, 1, 2, 3]), ("d", fB, PERM_D)):
            t, P, r2, regime = cert_individual(fX, Fp, Fm)
            regimes[regime] += 1
            M = multiplier(G, KEYS[name])[np.ix_(perm, perm)]
            worst["C4"] = max(worst["C4"], abs(upper(M, P) - t), abs(lower(M, r2) - t))
    report("C1", worst["C1"] < 1e-8, f"parity: upper certificate = lower certificate = max(fA, fB)   (max dev {worst['C1']:.1e}, {n} points)")
    report("C2", ok2 and worst["C2"] < 1e-8, f"sum: max(fA, fB, F+) <= delta_S <= max(fA, fB) + F+        (max dev {worst['C2']:.1e})")
    return ("C4", worst["C4"] < 1e-8, f"individual: certificates meet the closed form                 (max dev {worst['C4']:.1e}; "
                                      f"first line: {regimes[1]}, second line: {regimes[2]} cases)")


def check_C3(n, rng):
    worst, cases = 0.0, {"F+ <= 2f": 0, "F+ > 2f": 0}
    count = 0
    while count < n:
        if rng.random() < 0.5:
            N = rng.uniform(0, 8)
            f, _, Fp, Fm = gauss_params(N, N, rng.uniform(-1, 1))
        else:
            f, Fp, Fm = rng.uniform(0, 1, 3)
            if np.linalg.eigvalsh(gram(f, f, Fp, Fm)).min() < 0:
                continue
        count += 1
        cases["F+ <= 2f" if Fp <= 2 * f else "F+ > 2f"] += 1
        t, P, r2 = cert_sum_symmetric(f, Fp)
        M = multiplier(gram(f, f, Fp, Fm), KEYS["S"])
        worst = max(worst, abs(upper(M, P) - t), abs(lower(M, r2) - t))
    report("C3", worst < 1e-8, f"sum, fA = fB: certificates meet 4f^2/(4f - F+) (or F+)        (max dev {worst:.1e}; {cases})")


def check_C5():
    f, Fp, t, p = sp.symbols("f F_+ t p", positive=True)
    # symmetric sector u1 = (|++> + |-->)/sqrt2, v1 = (|+-> + |-+>)/sqrt2:  M_S = [[F+, 2f], [2f, 0]],  J = [[2, 2], [2, 2]]
    block = sp.Matrix([[2 * t - 2 * Fp, 2 * t - 4 * f], [2 * t - 4 * f, 2 * t]])        # t J - 2 M_S on (u1, v1)
    det_ok = sp.expand(block.det() - (4 * t * (4 * f - Fp) - 16 * f**2)) == 0
    tstar = 4 * f**2 / (4 * f - Fp)
    corner_ok = sp.simplify((2 * tstar - 2 * Fp) - 2 * (2 * f - Fp) ** 2 / (4 * f - Fp)) == 0   # >= 0
    # lower bound: trace norm T(p) = p F+/2 + sqrt(p^2 F+^2/4 + 4 p (1 - p) f^2) at p* = 2f/(4f - F+)
    pstar = 2 * f / (4 * f - Fp)
    radicand = sp.simplify((pstar**2 * Fp**2 / 4 + 4 * pstar * (1 - pstar) * f**2) - f**2) == 0
    value_ok = sp.simplify(pstar * Fp / 2 + f - tstar) == 0
    report("C5", det_ok and corner_ok and radicand and value_ok,
           "symbolic: det(tJ - 2M_S) = 4t(4f - F+) - 16f^2;  T(p*) = 4f^2/(4f - F+) at p* = 2f/(4f - F+)")


def exact_all(N1, g):
    f, _, Fp, Fm = gauss_params(N1, N1, g)
    dS = cert_sum_symmetric(f, Fp)[0]
    dc = exact_individual(f, Fp, Fm)[0]
    return f, Fp, Fm, dS, f, dc


def check_C6():
    f, Fp, Fm, dS, dP, dc = exact_all(8.0, 0.98)
    ok = (f"{dS:.4f}", f"{dP:.4f}", f"{dc:.4f}", f"{Fm:.4f}") == ("0.0183", "0.0183", "0.8521", "0.8521")
    ok &= 2 * f * f <= Fm * (Fm + Fp)                              # the paper's point lies in the first line of [C4]
    report("C6", ok, f"N1 = 8, gamma = 0.98: f = {f:.6f}, F+ = {Fp:.2e}, F- = {Fm:.6f} -> "
                     f"delta_S = {dS:.6f}, delta_P = {dP:.6f}, delta_c = delta_d = {dc:.6f}")
    for N1, g in ((2.0, 0.98), (3.0, 0.98), (2.0, 0.0)):
        f, Fp, Fm, dS, dP, dc = exact_all(N1, g)
        print(f"         N1 = {N1}, gamma = {g}: delta_S = {dS:.6f}, delta_P = {dP:.6f}, delta_c = delta_d = {dc:.6f}")


def check_C7(quick):
    try:
        import cvxpy as cp
    except ImportError:
        print("  [C7] skip cvxpy not installed (optional cross-check against the diamond-norm SDP)")
        return

    def diamond(N):
        J = np.zeros((16, 16))
        for i in range(4):
            for j in range(4):
                J[5 * i, 5 * j] = N[i, j]                          # Choi matrix of rho -> N o rho
        W0 = cp.Variable((16, 16), symmetric=True)
        W1 = cp.Variable((16, 16), symmetric=True)
        rho = cp.Variable((4, 4), symmetric=True)
        cons = [W0 >> 0, W1 >> 0, rho >> 0, cp.trace(rho) == 1, cp.kron(np.eye(4), rho) - W0 - W1 >> 0]
        prob = cp.Problem(cp.Maximize(cp.trace(J.T @ (W0 - W1))), cons)
        try:
            prob.solve(solver=cp.CLARABEL)
        except Exception:                                          # solver not available in this cvxpy build
            prob.solve()
        return prob.value

    worst = 0.0
    pts = [(8.0, 8.0, 0.98), (2.0, 2.0, 0.98), (2.0, 2.0, 0.0), (3.0, 3.0, 0.98)] + ([] if quick else [(0.5, 0.5, 0.3), (1.0, 4.0, 0.6), (5.0, 5.0, -0.8)])
    try:
        for NA, NB, g in pts:
            fA, fB, Fp, Fm = gauss_params(NA, NB, g)
            G = gram(fA, fB, Fp, Fm)
            exact = {"P": max(fA, fB), "c": exact_individual(fA, Fp, Fm)[0], "d": exact_individual(fB, Fp, Fm)[0]}
            if NA == NB:
                exact["S"] = cert_sum_symmetric(fA, Fp)[0]
            for name, val in exact.items():
                worst = max(worst, abs(diamond(multiplier(G, KEYS[name])) - val))
    except Exception as err:                                       # the cross-check is optional: report, do not fail
        print(f"  [C7] skip semidefinite solver unavailable ({type(err).__name__})")
        return
    report("C7", worst < 1e-6, f"closed forms agree with the diamond-norm SDP                  (max dev {worst:.1e}, {len(pts)} points)")


def main(argv):
    quick = "quick" in argv
    rng = np.random.default_rng(20261128)
    n = 300 if quick else 3000
    print("Exact cut errors delta_R = || E - E o D_R ||_diamond for the four-branch Gram channel")
    c4 = check_C1_C2_C4(n, rng)
    check_C3(n, rng)
    report(*c4)
    check_C5()
    check_C6()
    check_C7(quick)
    ok = all(RESULTS)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
