#!/usr/bin/env python3
"""Independent checks for "Subradiant Horizons: Decoherence Hierarchy Inversion in Local Friendliness".

Written from scratch for the v1.0.0 review; nothing is imported from the repository.
Needs numpy and scipy.  Section F also uses cvxpy (optional; skipped with a note if absent).

    python lf_subradiant_checks.py            # all sections (about 10 minutes)
    python lf_subradiant_checks.py B C E      # selected sections

Sections
  A  Table III re-derived, plus the Semi-Brukner facet evaluated with the second friend present
  B  Exact plateau: at f = 0 the Brukner maximum equals 2 + F^2/(1+F) for every F
  C  Theorem 1 with white noise: constant observables exceed 2*mu*sqrt(1+F^2) (never the LF bound 2)
  D  The CHSH ceiling for ARBITRARY four-branch Gram matrices (numerical evidence for a conjecture)
  E  The channel equals correlated classical phase noise (mixed-unitary form)
  F  Cut placement: distance between the channel and the channel preceded by a collapse onto a record
  G  Overlap gamma(L) of the soft horizon noise at two co-accelerating laboratories (Rindler horizon)

Method (Heisenberg picture): for fixed observables the maximum over input states is the largest eigenvalue
of the dual-channel image of the Bell operator, E^dag(B) = G^T o B (entrywise product).
Branch order (c, d) = (+,+), (+,-), (-,+), (-,-).
"""
import math
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize

I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0]).astype(complex)
LAB = [(1, 1), (1, -1), (-1, 1), (-1, -1)]

FUN = {  # J[x][y] multiplies <A_x B_y>; index 0 is the identity (marginals)
    "Brukner": [[0, 0, 0, 0], [0, -1, 1, 0], [0, -1, -1, 0], [0, 0, 0, 0]],
    "Semi-Brukner": [[0, 0, 0, 0], [0, 0, -1, 1], [0, 0, 0, 0], [0, 0, -1, -1]],
    "Bell non-LF": [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 1, -1], [0, 0, -1, -1]],
    "GLF (Eq. 9)": [[0, -1, -1, 0], [-1, -1, -2, 0], [-1, -2, 2, -1], [0, 0, -1, -1]],
    "GLF (relabelled)": [[0, 1, 1, 0], [-1, 1, 2, 0], [-1, 2, -2, 1], [0, 0, 1, 1]],
}


def gram(fA, fB, Fp, Fm):
    return np.array([[1, fB, fA, Fp], [fB, 1, Fm, fA], [fA, Fm, 1, fB], [Fp, fA, fB, 1]], float)


def gram_gauss(NA, NB, g):
    """Coherent-state (Gaussian) Gram matrix for soft-quantum counts N_A, N_B and overlap gamma."""
    out = np.zeros((4, 4))
    for i, (c, d) in enumerate(LAB):
        for j, (c2, d2) in enumerate(LAB):
            dc, dd = (c - c2) / 2, (d - d2) / 2
            out[i, j] = math.exp(-0.5 * (dc * dc * NA + dd * dd * NB + 2 * dc * dd * g * math.sqrt(NA * NB)))
    return out


def bloch(v):
    th, ph = v
    return math.sin(th) * math.cos(ph) * X + math.sin(th) * math.sin(ph) * Y + math.cos(th) * Z


def bell(J, A, B):
    out = np.zeros((4, 4), complex)
    for x in range(4):
        for y in range(4):
            if J[x][y]:
                out += J[x][y] * np.kron(A[x], B[y])
    return out


def value(J, G, A, B, mu=1.0):
    M = G.T * bell(J, A, B)
    lam = np.linalg.eigvalsh((M + M.conj().T) / 2)[-1]
    return mu * lam + (1 - mu) * np.trace(M).real / 4


def best(J, G, mu=1.0, restarts=60, seed=0, consts=None):
    """Maximum over two-qubit states and observables A_2, A_3, B_2, B_3 (A_1 = B_1 = Z).
    consts = {('A', 2): +1, ...} forces an observable to +/- identity."""
    rng = np.random.default_rng(seed)
    free = [(s, k) for s in "AB" for k in (2, 3) if not (consts and (s, k) in consts)]

    def build(p):
        A = {0: I2, 1: Z}
        B = {0: I2, 1: Z}
        for (s, k), sg in (consts or {}).items():
            (A if s == "A" else B)[k] = sg * I2
        for i, (s, k) in enumerate(free):
            (A if s == "A" else B)[k] = bloch(p[2 * i:2 * i + 2])
        return A, B

    fun = lambda p: -value(J, G, *build(p), mu=mu)
    if not free:
        return -fun(np.zeros(0))
    top = -1e9
    for _ in range(restarts):
        r = minimize(fun, rng.uniform(0, 2 * math.pi, size=2 * len(free)), method="BFGS", options={"gtol": 1e-10})
        top = max(top, -r.fun)
    return top


# ----------------------------------------------------------------------------- A
def section_A():
    print("[A] Table III at gamma = 0.98 (paper values in brackets) and the Semi-Brukner facet with a second friend")
    paper = {0.5: (0.6538, 0.7104, 0.6197), 1.0: (0.5668, 0.5379, 0.6028), 2.0: (0.4957, 0.4163, 0.5810),
             4.0: (0.4461, 0.3319, 0.5438), 8.0: (0.3921, 0.2424, 0.4769), 16.0: (0.3055, 0.1187, 0.3653)}
    worst = 0.0
    for N1, (pb, p9, ps) in paper.items():
        G = gram_gauss(N1, N1, 0.98)
        f, Fm = math.exp(-N1 / 2), math.exp(-N1 * 0.02)
        b = best(FUN["Brukner"], G) - 2
        g9 = best(FUN["GLF (Eq. 9)"], G) - 6
        gs = best(FUN["GLF (relabelled)"], G) - 6
        sb = best(FUN["Semi-Brukner"], G) - 2
        worst = max(worst, abs(b - pb), abs(g9 - p9), abs(gs - ps), abs(sb - (2 * math.sqrt(1 + Fm * Fm) - 2)))
        print(f"  N1={N1:5.1f}  Brukner {b:+.4f} [{pb:+.4f}]  GLF {g9:+.4f} [{p9:+.4f}]  GLF relabelled {gs:+.4f} [{ps:+.4f}]"
              f"  |  Semi-Brukner: one friend {2 * math.sqrt(1 + f * f) - 2:+.4f}, with second friend {sb:+.4f}")
    print(f"  largest deviation from the paper / from 2 sqrt(1+F-^2): {worst:.1e}")


# ----------------------------------------------------------------------------- B
def section_B():
    print("[B] f_A = f_B = F+ = 0: global optimum of Brukner versus 2 + F^2/(1+F)")
    for Fm in (0.0, 0.2, 0.5, 0.8, 0.95, 1.0):
        G = gram(0, 0, 0, Fm)
        print(f"  F-={Fm:4.2f}: optimum {best(FUN['Brukner'], G, restarts=120):.8f}   formula {2 + Fm * Fm / (1 + Fm):.8f}")
    G = gram(0, 0, 0, 1.0)
    print(f"  F-=1 limits: GLF {best(FUN['GLF (Eq. 9)'], G, restarts=200):.6f}, GLF relabelled {best(FUN['GLF (relabelled)'], G, restarts=200):.6f}, "
          f"Semi-Brukner {best(FUN['Semi-Brukner'], G):.6f}, Bell non-LF {best(FUN['Bell non-LF'], G):.6f}")
    print("  perturbative ceiling 2 + F-^2/(1+F-) + 2(fA+fB) + F+ at gamma = 0.98:")
    for N1 in (4.0, 8.0, 16.0):
        f, Fm, Fp = math.exp(-N1 / 2), math.exp(-N1 * 0.02), math.exp(-N1 * 1.98)
        print(f"    N1={N1:4.1f}: lower {2 + Fm * Fm / (1 + Fm):.4f} <= optimum {best(FUN['Brukner'], gram_gauss(N1, N1, 0.98)):.4f} <= upper {2 + Fm * Fm / (1 + Fm) + 4 * f + Fp:.4f}")


# ----------------------------------------------------------------------------- C
def section_C():
    print("[C] Theorem 1 with white noise mu < 1 and constant observables")
    mu, Fm = 0.6, 0.3
    G = gram(0.0, 0.0, 0.0, Fm)
    ceil = 2 * mu * math.sqrt(1 + Fm * Fm)
    top = max(best(FUN["Brukner"], G, mu=mu, restarts=10, consts={("A", 2): sa, ("B", 2): sb}) for sa in (1, -1) for sb in (1, -1))
    print(f"  mu={mu}, F-={Fm}: stated ceiling 2 mu sqrt(1+Fmax^2) = {ceil:.4f}")
    print(f"  Brukner with A2 = -1, B2 = +1 (constants): {top:.4f}  (= 1 + mu; above the stated ceiling, below the LF bound 2)")
    print(f"  traceless observables only: {best(FUN['Brukner'], G, mu=mu):.4f}  (within the ceiling)")


# ----------------------------------------------------------------------------- D
PAULI2 = np.array([np.kron(a, b) for a in (X, Y, Z) for b in (X, Y, Z)])


def chsh_max(G, rng, restarts=20):
    """Horodecki maximum of CHSH over all input pure states for rho -> G o rho (G any Gram matrix)."""
    def horodecki(v):
        v = v[:4] + 1j * v[4:]
        v = v / np.linalg.norm(v)
        T = np.einsum("kij,ji->k", PAULI2, G * np.outer(v, v.conj())).real.reshape(3, 3)
        s = np.linalg.svd(T, compute_uv=False)
        return s[0] ** 2 + s[1] ** 2
    seeds = [np.array(s + [0, 0, 0, 0.0]) for s in ([0, 1, -1, 0], [1, 0, 0, 1], [0, 1, 1, 0], [1, 0, 0, -1])]
    top = 0.0
    for k in range(restarts + 4):
        x0 = seeds[k] + 1e-3 * rng.normal(size=8) if k < 4 else rng.normal(size=8)
        top = max(top, -minimize(lambda x: -horodecki(x), x0, method="BFGS", options={"gtol": 1e-11}).fun)
    return 2 * math.sqrt(top)


def section_D():
    print("[D] Is CHSH_max <= 2 sqrt(1 + max(|G_14|, |G_23|)^2) for every four-branch Gram matrix?")
    rng = np.random.default_rng(7)
    worst = -1e9
    for trial in range(40):   # coherent states with a symplectic cross term (not a ZZ phase)
        aA, aB = rng.normal(size=2) + 1j * rng.normal(size=2)
        aA *= rng.uniform(0.1, 1.0) / abs(aA)
        aB *= rng.uniform(0.1, 1.0) / abs(aB)
        beta = [c * aA + d * aB for c, d in LAB]
        G = np.array([[np.exp(-0.5 * abs(beta[i] - beta[j]) ** 2 + 1j * (beta[j].conjugate() * beta[i]).imag) for j in range(4)] for i in range(4)])
        worst = max(worst, chsh_max(G, rng) - 2 * math.sqrt(1 + max(abs(G[0, 3]), abs(G[1, 2])) ** 2))
    print(f"  40 coherent-state cases with Im<Delta_A, Delta_B> != 0 : max(CHSH_max - ceiling) = {worst:+.1e}")
    worst = -1e9
    for trial in range(160):  # arbitrary environments of dimension 2, 3, 4; half of the dim-2 cases have F = 0 exactly
        n = (2, 2, 3, 4)[trial % 4]
        V = rng.normal(size=(4, n)) + 1j * rng.normal(size=(4, n))
        if trial % 4 == 0:
            V[3] = [-V[0, 1].conjugate(), V[0, 0].conjugate()]
            V[2] = [-V[1, 1].conjugate(), V[1, 0].conjugate()]
        elif trial % 3 == 0:
            V = V[0] + rng.uniform(0.2, 1.5) * V
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        G = V.conj() @ V.T
        worst = max(worst, chsh_max(G, rng) - 2 * math.sqrt(1 + max(abs(G[0, 3]), abs(G[1, 2])) ** 2))
    print(f"  160 arbitrary Gram matrices (40 with F = 0 exactly)       : max(CHSH_max - ceiling) = {worst:+.1e}")
    print("  (a value near zero means the ceiling is reached, by a Bell state, and never exceeded)")


# ----------------------------------------------------------------------------- E
def section_E():
    print("[E] Gram channel = average over correlated Gaussian phase kicks exp(-i(th_A Z_A + th_B Z_B)/2)")
    NA, NB, g = 1.3, 0.7, 0.6
    x, w = np.polynomial.hermite_e.hermegauss(80)
    w = w / w.sum()
    Lc = np.linalg.cholesky(np.array([[NA, g * math.sqrt(NA * NB)], [g * math.sqrt(NA * NB), NB]]))
    Gavg = np.zeros((4, 4), complex)
    for i, xi in enumerate(x):
        for j, xj in enumerate(x):
            th = Lc @ np.array([xi, xj])
            u = np.array([np.exp(-0.5j * (c * th[0] + d * th[1])) for c, d in LAB])
            Gavg += w[i] * w[j] * np.outer(u, u.conj())
    print(f"  N_A={NA}, N_B={NB}, gamma={g}: max |G_average - G_Gaussian| = {np.abs(Gavg - gram_gauss(NA, NB, g)).max():.1e}")


# ----------------------------------------------------------------------------- F
def section_F():
    print("[F] Cut placement: delta_R = || E - E o D_R ||_diamond for a collapse D_R onto record R")
    keys = {"c  (Charlie's outcome)": lambda t: t[0], "d  (Debbie's outcome)": lambda t: t[1],
            "S = (c+d)/2 (collective)": lambda t: t[0] + t[1], "cd (parity)": lambda t: t[0] * t[1]}
    mask = lambda key: np.array([[1.0 if key(a) == key(b) else 0.0 for b in LAB] for a in LAB])
    try:
        import cvxpy as cp
    except ImportError:
        cp = None
        print("  cvxpy not installed: printing only the lower bound nu_R = largest cross-sector overlap")

    def diamond(N):
        J = np.zeros((16, 16), complex)
        for i in range(4):
            for j in range(4):
                J[5 * i, 5 * j] = N[i, j]                       # Choi matrix of rho -> N o rho
        W0 = cp.Variable((16, 16), hermitian=True)
        W1 = cp.Variable((16, 16), hermitian=True)
        rho = cp.Variable((4, 4), hermitian=True)
        cons = [W0 >> 0, W1 >> 0, rho >> 0, cp.real(cp.trace(rho)) == 1, cp.kron(np.eye(4), rho) - W0 - W1 >> 0]
        prob = cp.Problem(cp.Maximize(cp.real(cp.trace(J.conj().T @ (W0 - W1)))), cons)
        prob.solve(solver=cp.CLARABEL)
        return prob.value

    for N1, g in ((8.0, 0.98), (2.0, 0.98), (2.0, 0.0)):
        G = gram_gauss(N1, N1, g)
        f, Fp, Fm = math.exp(-N1 / 2), math.exp(-N1 * (1 + g)), math.exp(-N1 * (1 - g))
        print(f"  N1={N1}, gamma={g}: f={f:.4f}, F-={Fm:.4f}, F+={Fp:.1e}")
        for name, key in keys.items():
            N = G * (1 - mask(key))
            extra = f"   delta_R = {diamond(N):.4f}" if cp is not None else ""
            print(f"     {name:26s}: nu_R = {np.abs(N).max():.4f}{extra}")
    print("  if Charlie's outcome were absolute (fA = F+ = F- = 0, any fB) every LF facet holds:")
    G = gram(0.0, 1.0, 0.0, 0.0)
    print(f"     Brukner {best(FUN['Brukner'], G, restarts=40):.6f} <= 2, Semi-Brukner {best(FUN['Semi-Brukner'], G, restarts=40):.6f} <= 2, "
          f"GLF {max(best(FUN['GLF (Eq. 9)'], G, restarts=80), best(FUN['GLF (relabelled)'], G, restarts=80)):.6f} <= 6")


# ----------------------------------------------------------------------------- G
ETA = np.diag([1.0, -1.0, -1.0, -1.0])
dot = lambda a, b: a @ ETA @ b   # bilinear, no complex conjugation (analytic continuation in proper time)


def _derivs(s):
    c = 1 / (4 * math.pi ** 2)
    return -c / s, c / s ** 2, -2 * c / s ** 3, 6 * c / s ** 4, -24 * c / s ** 5


def _W2(z, a, e):
    _, f1, f2, _, _ = _derivs(dot(z, z))
    return 4 * f2 * dot(z, a) * dot(z, e) + 2 * f1 * dot(a, e)


def _W4(z, a, b, e, f):
    _, _, f2, f3, f4 = _derivs(dot(z, z))
    za, zb, ze, zf = dot(z, a), dot(z, b), dot(z, e), dot(z, f)
    return (16 * f4 * za * zb * ze * zf
            + 8 * f3 * (dot(a, b) * ze * zf + dot(a, e) * zb * zf + dot(a, f) * zb * ze
                        + dot(b, e) * za * zf + dot(b, f) * za * ze + dot(e, f) * za * zb)
            + 4 * f2 * (dot(a, b) * dot(e, f) + dot(a, e) * dot(b, f) + dot(a, f) * dot(b, e)))


def C_scalar(z, uA, eA, uB, eB):
    """Massless scalar Wightman function (monopole record)."""
    return _derivs(dot(z, z))[0]


def C_em(z, uA, eA, uB, eB):
    """<E_e(x) E_e'(x')> for rest-frame electric-field components (dipole record), hbar = c = eps0 = 1."""
    return (dot(uA, uB) * _W2(z, eA, eB) - dot(uA, eB) * _W2(z, eA, uB)
            - dot(eA, uB) * _W2(z, uA, eB) + dot(eA, eB) * _W2(z, uA, uB))


def C_gr(z, uA, eA, uB, eB):
    """<E_ee(x) E_e'e'(x')> for the linearised tidal field (mass-quadrupole record Q ~ e e), graviton normalisation 1."""
    P = lambda c, d, g, h: dot(c, g) * dot(d, h) + dot(c, h) * dot(d, g) - dot(c, d) * dot(g, h)
    tA = [(1.0, (eA, uA), (uA, eA)), (-0.5, (uA, uA), (eA, eA)), (-0.5, (eA, eA), (uA, uA))]
    tB = [(1.0, (eB, uB), (uB, eB)), (-0.5, (uB, uB), (eB, eB)), (-0.5, (eB, eB), (uB, uB))]
    return sum(ci * cj * P(*hi, *hj) * _W4(z, *di, *dj) for ci, di, hi in tA for cj, dj, hj in tB)


def _frame(eta, xi, y, axis):
    ch, sh = np.cosh(eta), np.sinh(eta)
    e = {"x": [sh, ch, 0, 0], "y": [0, 0, 1, 0], "z": [0, 0, 0, 1]}[axis]
    return np.array([xi * sh, xi * ch, y, 0], complex), np.array([ch, sh, 0, 0], complex), np.array(e, complex)


RANGE = {C_scalar: 45.0, C_em: 16.0, C_gr: 9.0}   # integrand falls like exp(-u), exp(-2u), exp(-3u)


def S0(C, xiA, xiB, L, axis):
    """Zero-frequency spectral density: integral over Rindler time on the KMS-shifted contour eta -> u - i*pi,
    split symmetrically between the two worldlines.  Units a = 1, i.e. R_H = c^2/a = 1."""
    def integrand(u):
        w = u - 1j * math.pi
        xA, uA, eA = _frame(w / 2, xiA, 0.0, axis)
        xB, uB, eB = _frame(-w / 2, xiB, L, axis)
        return C(xA - xB, uA, eA, uB, eB).real
    U = RANGE[C]
    return quad(integrand, -U, U, limit=400, epsabs=1e-15, epsrel=1e-12)[0]


def gamma(C, L=0.0, ell=0.0, axis="y"):
    return S0(C, 1.0, 1.0 + ell, L, axis) / math.sqrt(S0(C, 1.0, 1.0, 0.0, axis) * S0(C, 1.0 + ell, 1.0 + ell, 0.0, axis))


def section_G():
    import warnings
    warnings.simplefilter("ignore")
    print("[G] Soft-noise overlap gamma between two co-accelerating laboratories (Minkowski vacuum, a = 1 so R_H = 1)")
    u = np.array([1, 0, 0, 0], complex)
    ey, ez = np.array([0, 0, 1, 0], complex), np.array([0, 0, 0, 1], complex)
    z = np.array([0, 0, -0.7, 0], complex)
    print(f"  code check, static dipoles 0.7 apart: parallel {C_em(z, u, ey, u, ey).real:+.6f}, perpendicular {C_em(z, u, ez, u, ez).real:+.6f}, "
          f"textbook +/-{1 / (math.pi ** 2 * 0.7 ** 4):.6f}")
    print(f"  single laboratory: scalar S(0) = {S0(C_scalar, 1, 1, 0, 'y'):.8f} (1/(4 pi^2) = {1 / (4 * math.pi ** 2):.8f}),  "
          f"EM S(0) = {S0(C_em, 1, 1, 0, 'y'):.8f} (1/(6 pi^2) = {1 / (6 * math.pi ** 2):.8f}),  "
          f"GR S(0) pi^2 = {S0(C_gr, 1, 1, 0, 'y') * math.pi ** 2:.8f} (2/15 = {2 / 15:.8f})")
    print("  scalar monopole, transverse separation L: closed form gamma = asinh(x) / (x sqrt(1 + x^2)), x = L/2")
    for L in (0.1, 0.5, 1.0, 2.0, 5.0):
        x = L / 2
        print(f"    L={L:3.1f}: numeric {gamma(C_scalar, L=L):.6f}   closed form {math.asinh(x) / (x * math.sqrt(1 + x * x)):.6f}")
    expect = {("EM", "x"): "4/5", ("EM", "y"): "9/10", ("EM", "z"): "3/10", ("GR", "x"): "27/14", ("GR", "y"): "15/7", ("GR", "z"): "3/7"}
    for name, C in (("EM", C_em), ("GR", C_gr)):
        print(f"  {name} record, laboratories separated by L along y (perpendicular to the acceleration along x):")
        for axis in ("x", "y", "z"):
            r = [(1 - gamma(C, L=h, axis=axis)) / h ** 2 for h in (0.08, 0.04)]
            kappa = (4 * r[1] - r[0]) / 3
            vals = "  ".join(f"gamma({L})={gamma(C, L=L, axis=axis):+.4f}" for L in (0.25, 0.5, 1.0, 2.0))
            print(f"    record axis {axis}: kappa = {kappa:.5f} (identified as {expect[(name, axis)]})   {vals}")
    print("  separation ell along the acceleration (lab B farther from the horizon): 1 - gamma = k2 ell^2 + O(ell^3)")
    for name, C, ex in (("EM", C_em, {"x": "2/5", "y": "3/10"}), ("GR", C_gr, {"x": "9/14", "y": "3/7"})):
        for axis in ("x", "y"):
            v = [(1 - gamma(C, ell=h, axis=axis)) / h ** 2 for h in (0.08, 0.04, 0.02)]
            t = [2 * v[1] - v[0], 2 * v[2] - v[1]]
            print(f"    {name} record axis {axis}: k2 = {(4 * t[1] - t[0]) / 3:.4f} (identified as {ex[axis]})")


if __name__ == "__main__":
    todo = [a.upper() for a in sys.argv[1:]] or list("ABCDEFG")
    for key in todo:
        {"A": section_A, "B": section_B, "C": section_C, "D": section_D, "E": section_E, "F": section_F, "G": section_G}[key]()
