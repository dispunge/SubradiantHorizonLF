#!/usr/bin/env python3
"""lf_printed_algebra_check.py -- every intermediate identity printed in the manuscript, asserted by machine.

Convention agreed for this repository: an identity or number that is printed in the manuscript and is not
covered by a Lean theorem or by a generation script gets one assertion here, with an ID that the manuscript
source cites in a comment next to the formula.

  [A1] Eq. (cert_frobenius): 1 + F-^2 - ||B(t)||_F^2 as a sum of non-negative terms
  [A2] Eq. (cert_contraction): (1 - s1^2)(1 - s2^2) = 1 - ||B||_F^2 + det(B)^2 as a sum of non-negative terms
  [A3] Theorem 2 (exact Brukner plateau): diagonal part, anti-aligned block, completing the square, Delta operators
  [A4] Proposition 1 (collinear Genuine LF value 6 + F^2/(1+F))
  [A5] Lemma 1 (tagged record operators): sigma_A^-(T) = exp(-2i phi Z_B) sigma_A^- (x) W_A when
       [Theta_A, Theta_B] = 0, the extra central factor otherwise, and the Baker-Campbell-Hausdorff phase of
       sigma_A^-(T) sigma_B^+(T)
  [A6] Genuine LF plateau at f = 0, F+ = 0, F- = 1: explicit strategy and quintic for the Eq. 9 value 6.4300449;
       closed-form lower bound 6.6186234 and degree-18 polynomial for the singlet-orientation value 6.6188031;
       multi-start numerical optimum over all Bloch directions
  [A7] calibration identities, hold times, T1 multipliers, shot budgets and the Semi-Brukner crossover depth
       quoted in Sec. IV and in the caption of Fig. 2

Usage
    python checks/lf_printed_algebra_check.py          # about 20 seconds
    python checks/lf_printed_algebra_check.py quick    # fewer numerical restarts (CI), about 8 seconds
Needs numpy, scipy, sympy and mpmath.  Exit status 0 on PASS, 1 on FAIL.
"""
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize

RESULTS = []
kron = sp.kronecker_product
I2 = sp.eye(2)
X = sp.Matrix([[0, 1], [1, 0]])
Z = sp.diag(1, -1)                                   # |+> = e0 (Z = +1), |-> = e1


def report(tag, ok, text):
    RESULTS.append(bool(ok))
    print(f"  [{tag}] {'ok  ' if ok else 'FAIL'} {text}")


# ------------------------------------------------------------------------------------------------ A1, A2
def check_A1_A2():
    t, fA, fB, Fm, Fp = sp.symbols("t f_A f_B F_- F_+", real=True)
    s2 = 1 - t**2
    ap, am = (Fm + Fp) / 2, (Fm - Fp) / 2
    Ge = (1 + Fp) * (1 + Fm) - (fA + fB) ** 2          # det G_even
    Go = (1 - Fp) * (1 - Fm) - (fA - fB) ** 2          # det G_odd
    frob = (ap * t + am) ** 2 + (fA**2 + fB**2) * s2 + t**2
    detB = (ap * t + am) * t + fA * fB * s2
    lhs = 1 + Fm**2 - frob
    rhs = (1 - t) / 2 * (Fm**2 - Fp**2) + s2 * (sp.Rational(1, 2) * (Ge + Go) + am**2)
    report("A1", sp.expand(lhs - rhs) == 0, "Eq. (cert_frobenius) holds identically")
    lhs = 1 - frob + detB**2
    rhs = s2 / 4 * ((1 + t) * ((1 - Fm) * Ge + (1 + Fm) * Go) + (1 - t) * ((1 - Fp) * Ge + (1 + Fp) * Go)
                    + s2 * (Fm + Fp - 2 * fA * fB) ** 2)
    report("A2", sp.expand(lhs - rhs) == 0, "Eq. (cert_contraction) holds identically")


# ------------------------------------------------------------------------------------------------ A3
def check_A3():
    x, y, a, b, F, p = sp.symbols("x y a_perp b_perp F p", real=True)
    A1, B1, A2, B2 = Z, Z, x * Z + a * X, -y * Z - b * X
    Bruk = -kron(A1, B1) + kron(A1, B2) - kron(A2, B1) - kron(A2, B2)
    diag = sp.diag(*[Bruk[i, i] for i in range(4)])
    ok = sp.simplify(diag + (1 + x + y - x * y) * kron(Z, Z)) == sp.zeros(4)
    G0 = sp.Matrix([[1, 0, 0, 0], [0, 1, F, 0], [0, F, 1, 0], [0, 0, 0, 1]])
    M0 = Bruk.multiply_elementwise(G0)
    core = sp.Matrix([[1 + x + y - x * y, F * a * b], [F * a * b, 1 + x + y - x * y]])
    ok &= sp.simplify(M0[1:3, 1:3] - core) == sp.zeros(2) and sp.simplify(M0[0, 0] + (1 + x + y - x * y)) == 0
    ok &= sp.expand(-(1 + x + y - x * y) - ((1 - x) * (1 - y) - 2)) == 0
    ok &= sp.simplify(2 - p**2 + F * p * (2 - p) - (2 + F**2 / (1 + F) - ((1 + F) * p - F) ** 2 / (1 + F))) == 0
    GA = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
    GB = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])
    GP = sp.Matrix([[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0]])
    ok &= sp.simplify(Bruk.multiply_elementwise(GA) + a * (1 - y) * kron(X, Z)) == sp.zeros(4)
    ok &= sp.simplify(Bruk.multiply_elementwise(GB) + (1 - x) * b * kron(Z, X)) == sp.zeros(4)
    dplus = Bruk.multiply_elementwise(GP)
    ok &= sp.simplify(dplus[0, 3] - a * b) == 0 and sp.simplify(dplus[3, 0] - a * b) == 0
    report("A3", ok, "Theorem 2 proof: diagonal part, anti-aligned block, square completion, Delta_A, Delta_B, Delta_+")


# ------------------------------------------------------------------------------------------------ A4
J_SING = sp.Matrix([[0, 1, 1, 0], [-1, 1, 2, 0], [-1, 2, -2, 1], [0, 0, 1, 1]])       # singlet-oriented facet
J_EQ9 = sp.Matrix([[0, -1, -1, 0], [-1, -1, -2, 0], [-1, -2, 2, -1], [0, 0, -1, -1]])  # Bong et al., Eq. 9


def glf_operator(J, A, B):
    op = sp.zeros(4)
    for i in range(4):
        for j in range(4):
            if J[i, j] != 0:
                op += J[i, j] * kron(A[i], B[j])
    return op


def check_A4():
    th, F, c = sp.symbols("theta F c", real=True)
    A = {0: I2, 1: Z, 2: -Z, 3: sp.sin(th) * X + sp.cos(th) * Z}
    op = glf_operator(J_SING, A, A)
    psi = sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2)
    G = sp.Matrix([[1, 0, 0, 0], [0, 1, F, 0], [0, F, 1, 0], [0, 0, 0, 1]])
    val = sp.simplify(((psi * psi.T).multiply_elementwise(G) * op).trace())
    ok = sp.simplify(val - (5 + 2 * sp.cos(th) - sp.cos(th) ** 2 + F * sp.sin(th) ** 2)) == 0
    vv = 5 + 2 * c - c**2 + F * (1 - c**2)
    ok &= sp.simplify(vv.subs(c, 1 / (1 + F)) - (6 + F**2 / (1 + F))) == 0
    ok &= sp.simplify(sp.diff(vv, c).subs(c, 1 / (1 + F))) == 0
    report("A4", ok, "Proposition 1: collinear strategy gives 5 + 2cos - cos^2 + F sin^2 = 6 + F^2/(1+F) at cos = 1/(1+F)")


# ------------------------------------------------------------------------------------------------ A5
def check_A5():
    a1, a2, a3, b1, b2, b3, phi = sp.symbols("a1 a2 a3 b1 b2 b3 phi", real=True)
    i = sp.I
    E = lambda r, c: sp.Matrix(3, 3, lambda p, q: 1 if (p, q) == (r, c) else 0)
    # Heisenberg algebra: [X3, Y3] = C3 central.  Every BCH identity with a central commutator is exact here.
    ThA = a1 * E(0, 1) + a2 * E(1, 2) + a3 * E(0, 2)
    ThB = b1 * E(0, 1) + b2 * E(1, 2) + b3 * E(0, 2)
    K = ThA * ThB - ThB * ThA                                   # [Theta_A, Theta_B]
    ex = lambda M: sp.eye(3) + M + M * M / 2                    # exact exponential (nilpotent of order 3)
    proj = lambda k: sp.diag(*[1 if m == k else 0 for m in range(2)])
    sm = sp.Matrix([[0, 0], [1, 0]])                            # sigma^- = |-><+|

    def branches(fn):
        out = sp.zeros(12)
        for ic, c in enumerate((1, -1)):
            for jd, d in enumerate((1, -1)):
                out += kron(kron(proj(ic), proj(jd)), fn(c, d))
        return out

    def on_partner(which, fn):                                  # f(Z_which) acting with a field operator
        out = sp.zeros(12)
        for k, z in enumerate((1, -1)):
            out += kron(kron(proj(k), I2) if which == "A" else kron(I2, proj(k)), fn(z))
        return out

    U = branches(lambda c, d: sp.exp(-i * phi * c * d) * ex(-i / 2 * (c * ThA + d * ThB)))
    Uinv = branches(lambda c, d: sp.exp(i * phi * c * d) * ex(i / 2 * (c * ThA + d * ThB)))
    WA, WB, WBinv = ex(-i * ThA), ex(-i * ThB), ex(i * ThB)
    sA, sB = kron(kron(sm, I2), sp.eye(3)), kron(kron(I2, sm), sp.eye(3))
    sBp = kron(kron(I2, sm.T), sp.eye(3))
    zero = sp.zeros(12)
    ok = sp.simplify(U * Uinv - sp.eye(12)) == zero
    tagA = on_partner("B", lambda z: sp.exp(-2 * i * phi * z) * ex(-z * K / 4)) * kron(kron(sm, I2), WA)
    tagB = on_partner("A", lambda z: sp.exp(-2 * i * phi * z) * ex(z * K / 4)) * kron(kron(I2, sm), WB)
    ok &= sp.simplify(Uinv * sA * U - tagA) == zero and sp.simplify(Uinv * sB * U - tagB) == zero
    flip = kron(kron(sm, sm.T), WA * WBinv * ex(-K / 2))
    ok &= sp.simplify(Uinv * (sA * sBp) * U - flip) == zero
    ok &= sp.simplify(WA * WBinv * ex(-K / 2) - ex(-i * (ThA - ThB))) == sp.zeros(3)
    old = on_partner("B", lambda z: sp.exp(i * phi * z) * sp.eye(3)) * kron(kron(sm, I2), WA)
    ok &= sp.simplify((Uinv * sA * U - old).subs(b2, a2 * b1 / a1)) != zero     # the v1.1.0 tag exp(+i phi Z_B) is wrong
    report("A5", ok, "Lemma 1: tags exp(-2i phi Z_B) sigma_A^- W_A, exp(-2i phi Z_A) sigma_B^- W_B (times "
                     "exp(-/+ Z K/4), K = [Theta_A, Theta_B]); flip tag W_A W_B^dag exp(-K/2)")


# ------------------------------------------------------------------------------------------------ A6
def lam_max(params, J):
    """Largest eigenvalue of G o Bell-operator at f = 0, F+ = 0, F- = 1 for Bloch angles of A2, A3, B2, B3."""
    Xn = np.array([[0, 1], [1, 0]], complex); Yn = np.array([[0, -1j], [1j, 0]]); Zn = np.diag([1.0, -1.0]).astype(complex)
    def obs(th, ph):
        return math.sin(th) * (math.cos(ph) * Xn + math.sin(ph) * Yn) + math.cos(th) * Zn
    A = [np.eye(2), Zn, obs(params[0], params[1]), obs(params[2], params[3])]
    B = [np.eye(2), Zn, obs(params[4], params[5]), obs(params[6], params[7])]
    op = sum(J[i][j] * np.kron(A[i], B[j]) for i in range(4) for j in range(4) if J[i][j])
    G = np.array([[1, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 0, 0, 1]], float)
    return float(np.linalg.eigvalsh(G * op)[-1])


SING18 = [2592, 50400, -217600, -9938864, 290240, 971797584, 295517944, -58998711732, 43369605829,
          2190711761806, -5688633383212, -40335174660672, 248400681040648, -151425058136752,
          -3328424108355552, 13279762371362688, -20307864959985024, 12578326046648064, -2463732916176384]


def check_A6_singlet(s_low):
    """Singlet orientation: three-angle family, its stationary value, and the degree-18 minimal polynomial."""
    Xn = np.array([[0, 1], [1, 0]], float); Zn = np.diag([1.0, -1.0])
    Jn = [[int(v) for v in row] for row in J_SING.tolist()]

    def family(t2, t3, al):          # closed form of the family below
        c2, s2, c3, s3 = math.cos(t2), math.sin(t2), math.cos(t3), math.sin(t3)
        return (-1 - 4 * c2 + 2 * c2**2 - 2 * c2 * c3 - c3**2 - 2 * (1 + c2) * math.cos(2 * al)
                + (s3**2 + 2 * s2 * s3 - 2 * s2**2) * math.sin(2 * al))

    def direct(t2, t3, al):          # state cos(al)|+,-> + sin(al)|-,+>, A2 = B2 at angle t2, A3 = B3 at angle t3
        obs = lambda th: math.cos(th) * Zn + math.sin(th) * Xn
        A = [np.eye(2), Zn, obs(t2), obs(t3)]
        op = sum(Jn[i][j] * np.kron(A[i], A[j]) for i in range(4) for j in range(4) if Jn[i][j])
        psi = np.array([0.0, math.cos(al), math.sin(al), 0.0])
        return float(psi @ op @ psi)

    rng = np.random.default_rng(3)
    dev = max(abs(family(*x) - direct(*x)) for x in rng.uniform(0, 2 * math.pi, (20, 3)))
    mp.mp.dps = 60

    def grad(t2, t3, al):
        c2, s2, c3, s3 = mp.cos(t2), mp.sin(t2), mp.cos(t3), mp.sin(t3)
        C, Sg = mp.cos(2 * al), mp.sin(2 * al)
        B = s3**2 + 2 * s2 * s3 - 2 * s2**2
        return [4 * s2 - 4 * c2 * s2 + 2 * s2 * c3 + 2 * s2 * C + (2 * c2 * s3 - 4 * s2 * c2) * Sg,
                2 * c2 * s3 + 2 * c3 * s3 + (2 * s3 * c3 + 2 * s2 * c3) * Sg,
                4 * (1 + c2) * Sg + 2 * B * C]

    t2, t3, al = mp.findroot(grad, (mp.acos(mp.mpf("-0.990520461909594")), mp.acos(mp.mpf("0.459750774246245")),
                                    mp.mpf("0.795")), tol=mp.mpf(10) ** (-50), maxsteps=100)
    c2, s2, c3, s3 = mp.cos(t2), mp.sin(t2), mp.cos(t3), mp.sin(t3)
    val = (-1 - 4 * c2 + 2 * c2**2 - 2 * c2 * c3 - c3**2 - 2 * (1 + c2) * mp.cos(2 * al)
           + (s3**2 + 2 * s2 * s3 - 2 * s2**2) * mp.sin(2 * al))
    scale = sum(abs(k) * abs(val) ** (18 - n) for n, k in enumerate(SING18))
    residual = abs(mp.polyval(SING18, val)) / scale
    real_roots = sorted(r.real for r in mp.polyroots(SING18, maxsteps=2000, extraprec=400) if abs(r.imag) < mp.mpf(10) ** (-30))
    ok = dev < 1e-12 and residual < mp.mpf(10) ** (-45) and abs(real_roots[-1] - val) < mp.mpf(10) ** (-40)
    ok &= sp.Poly(SING18, sp.Symbol("S")).is_irreducible and float(val) > s_low
    ok &= abs(val - mp.mpf("6.61880305801841508023989994210421112560871909")) < mp.mpf(10) ** (-40)
    ok &= abs(mp.cos(2 * al) - mp.mpf("-0.0190534801667608")) < mp.mpf(10) ** (-15)     # not maximally entangled
    mp.mp.dps = 15
    report("A6s", ok, f"singlet orientation: three-angle family (state not maximally entangled) is stationary at "
                      f"{mp.nstr(val, 12)} = largest real root of an irreducible degree-18 polynomial")


def check_A6(quick):
    phi, c, S = sp.symbols("phi c S", real=True)
    trig = 1 + 3 * sp.cos(2 * phi) + 4 * sp.cos(3 * phi) - 2 * sp.cos(6 * phi)
    obs = lambda th: sp.cos(th) * Z + sp.sin(th) * X
    A = {0: I2, 1: Z, 2: obs(3 * phi), 3: obs(-phi)}             # A2 = B2 at polar angle 3 phi, A3 = B3 at -phi
    psi = sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2)                   # (|+,-> + |-,+>)/sqrt 2, untouched when F- = 1
    v9 = sp.simplify((psi.T * glf_operator(J_EQ9, A, A) * psi)[0, 0])
    vs = sp.simplify((psi.T * glf_operator(J_SING, A, A) * psi)[0, 0])
    ok = sp.simplify(sp.expand_trig(v9 - trig)) == 0 and sp.simplify(sp.expand_trig(vs + trig)) == 0
    poly_c = -64 * c**6 + 96 * c**4 + 16 * c**3 - 30 * c**2 - 12 * c
    ok &= sp.simplify(sp.expand_trig(trig) - poly_c.subs(c, sp.cos(phi))) == 0
    stat = 32 * c**5 - 32 * c**3 - 4 * c**2 + 5 * c + 1
    ok &= sp.expand(sp.diff(poly_c, c) + 12 * stat) == 0
    quintic = 8 * S**5 - 56 * S**4 - 248 * S**3 + 2412 * S**2 - 4407 * S + 2338
    ok &= sp.expand(sp.resultant(stat, S - poly_c, c) - 134217728 * quintic) == 0
    ok &= sp.Poly(quintic, S).is_irreducible and sp.Poly(stat, c).is_irreducible
    roots_c = [r for r in sp.Poly(stat, c).nroots(n=30) if abs(sp.im(r)) < 1e-25]
    vals = sorted(sp.N(poly_c.subs(c, r), 25) for r in roots_c)
    s_eq9, s_low = vals[-1], -vals[0]                            # endpoints c = +/-1 give 6 and -2
    c_eq9 = max(roots_c, key=lambda r: poly_c.subs(c, r))
    ok &= abs(s_eq9 - sp.Float("6.430044896233065413580535", 25)) < 1e-22
    ok &= abs(s_low - sp.Float("6.618623416008478890879659", 25)) < 1e-22
    ok &= abs(sp.re(c_eq9) - sp.Float("0.962346634502889", 15)) < 1e-14
    report("A6", ok, f"Eq. 9 plateau: explicit strategy gives 1 + 3cos2p + 4cos3p - 2cos6p; maximum {sp.N(s_eq9, 12)} "
                     f"= largest root of the quintic; singlet lower bound {sp.N(s_low, 12)}")
    check_A6_singlet(float(s_low))
    rng = np.random.default_rng(7)
    best = {}
    as_int = lambda M: [[int(v) for v in row] for row in M.tolist()]
    for name, J in (("Eq. 9", as_int(J_EQ9)), ("singlet", as_int(J_SING))):
        top = -1.0
        for _ in range(12 if quick else 40):
            x0 = rng.uniform(0, 2 * math.pi, 8)
            res = minimize(lambda p: -lam_max(p, J), x0, method="BFGS", options={"gtol": 1e-10})
            res = minimize(lambda p: -lam_max(p, J), res.x, method="Nelder-Mead",
                           options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 6000, "maxfev": 6000})
            top = max(top, -res.fun)
        best[name] = top
    ok = abs(best["Eq. 9"] - float(s_eq9)) < 2e-6 and abs(best["singlet"] - 6.618803058) < 2e-6
    ok &= best["singlet"] > float(s_low)
    report("A6n", ok, f"multi-start optimum over all Bloch directions: Eq. 9 {best['Eq. 9']:.7f}, singlet {best['singlet']:.7f}")


# ------------------------------------------------------------------------------------------------ A7
def check_A7():
    NA, NB, g = sp.symbols("N_A N_B gamma", positive=True)
    x = g * sp.sqrt(NA * NB)
    Fm, Fp = sp.exp(-(NA + NB - 2 * x) / 2), sp.exp(-(NA + NB + 2 * x) / 2)
    fA, fB = sp.exp(-NA / 2), sp.exp(-NB / 2)
    ok = sp.simplify(sp.log(Fm / Fp) / (2 * sp.sqrt(NA * NB)) - g) == 0
    ok &= sp.simplify(Fm * Fp - fA**2 * fB**2) == 0
    rate = 2 * math.pi * (250e3 + 5e3)                           # Gamma_coll + Gamma_loc in 1/s
    T = lambda N1: N1 / (2 * rate)
    ok &= f"{T(3) * 1e6:.2f}" == "0.94" and f"{T(12) * 1e6:.1f}" == "3.7"
    ok &= f"{math.exp(-2 * T(3) / 50e-6):.2f}" == "0.96" and f"{math.exp(-2 * T(3) / 100e-6):.2f}" == "0.98"
    shots = lambda margin: (10 / margin) ** 2                    # 5 sigma, four +/-1 correlators, worst-case variance
    # Sec. IV.B prints four (margin, shots) pairs for Willow at T1 = 50 us: N1 = 3 (Semi-Brukner, Brukner), then N1 = 6
    printed_margins = (0.484, 0.233, 0.325, 0.106)
    ok &= [float(f"{shots(m):.2g}") for m in printed_margins] == [430.0, 1800.0, 950.0, 8900.0]
    ok &= f"{250 / 255:.3f}" == "0.980"
    # Fig. 2 caption: depth at which partner-shielded Semi-Brukner overtakes the one-friend test (Willow noise).
    # Circuit model of the companion paper: lam = 4 r/3, mu = 1 - lam, eta_k = (1 - lam)^k (1 - 2 eps).
    r2q, eps, g = 0.0033, 0.0077, 0.98
    mu = 1 - 4 * r2q / 3
    e0, e1, e2 = (1 - 2 * eps), mu * (1 - 2 * eps), mu**2 * (1 - 2 * eps)
    one_friend = lambda n1: 2 * mu * e0 * math.sqrt(e1**2 + (e2 * math.exp(-n1 / 2)) ** 2)
    shielded = lambda n1: 2 * mu * e2 * math.sqrt(e1**2 + (e2 * math.exp(-n1 * (1 - g))) ** 2)
    n_cross = brentq(lambda n1: shielded(n1) - one_friend(n1), 0.0, 0.2, xtol=1e-12)
    ok &= f"{n_cross:.3f}" == "0.037" and f"{one_friend(0.0) - 2.0308:+.4f}" == "+0.6811" and f"{shielded(0.0) - 2.0308:+.4f}" == "+0.6573"
    report("A7", ok, f"gamma = ln(F-/F+)/(2 sqrt(N_A N_B)), F- F+ = fA^2 fB^2; T(N1=3) = {T(3) * 1e6:.3f} us, T(N1=12) = "
                     f"{T(12) * 1e6:.3f} us; shots (10/margin)^2 = {', '.join(f'{shots(m):.0f}' for m in printed_margins)}; "
                     f"Semi-Brukner crossover N1 = {n_cross:.4f}")


def main(argv):
    quick = "quick" in argv
    print("Printed algebra and arithmetic of the manuscript")
    check_A1_A2()
    check_A3()
    check_A4()
    check_A5()
    check_A6(quick)
    check_A7()
    ok = all(RESULTS)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
