#!/usr/bin/env python3
"""lf_rindler_overlap.py -- exact soft-noise overlap between two co-accelerating record laboratories.

Setting. Minkowski vacuum, units c = 1. Laboratory j sits at distance xi_j from a Rindler horizon (proper
acceleration 1/xi_j) and carries a point-like record that couples to
    scalar : a scalar field phi                       (toy monopole record)
    EM     : the electric field E_e = F(u, e)          (electric-dipole record with axis e)
    GR     : the tidal field E_ee = R(u, e, u, e)      (mass-quadrupole record with Q_ij ~ e_i e_j)
The number of soft quanta that separate the record branches grows linearly with the hold time, with a rate set
by the zero-frequency spectral density of the field along the worldlines,
    S_jk = int d(eta) <O_j(eta) O_k(0)>          (eta = boost time, the horizon Killing time),
and the overlap that enters the four-branch Gram matrix is  gamma = S_AB / sqrt(S_AA S_BB).

Method. The vacuum correlator along boost orbits is periodic in imaginary boost time, so the integral can be
taken along eta = u - i*pi, where the integrand is smooth. With t = tanh(u/2) it becomes the integral over
[-1, 1] of a rational function of t whose denominator is a power of D = A - B t^2,
    A = (xi_A + xi_B)^2 + L^2,   B = (xi_B - xi_A)^2 + L^2,
so everything reduces to  T = int_{-1}^{1} dt / (A - B t^2) / 2 = atanh(sqrt(B/A)) / sqrt(A B)  and rational
functions. No numerical step enters the closed forms; a direct quadrature (mpmath) cross-checks them.

Conventions. Signature (+,-,-,-). Acceleration along x; laboratories separated by L along y (transverse) or by
ell along x (longitudinal, laboratory B farther from the horizon); record axis 'x' (along the acceleration),
'y' or 'z'. Field normalisations are those of a canonically normalised field with Wightman function
-1/(4 pi^2 s); they cancel in gamma.

Usage:  python lf_rindler_overlap.py            (about 2.5 minutes)
        python lf_rindler_overlap.py quick      (skip the mass-quadrupole case, about 20 seconds)
Requires sympy and mpmath.  Exit status 0 and a final line PASS if every closed form agrees with quadrature.
"""
import sys
import time

import mpmath as mp
import sympy as sp

t, L, ell = sp.symbols("t L ell", positive=True)
x, G, xi, LN = sp.symbols("x g xi lnxi", positive=True)
_a, _b, _D = sp.symbols("a b D", positive=True)
NAMES = ("z", "uA", "eA", "uB", "eB")


# ----------------------------------------------------------------------------------------------------------
# Field correlators, written in terms of dot products only.  d(p, q) returns the Minkowski product of the
# vectors named p and q, where z = x_A - x_B, u = four-velocity, e = record axis.
# ----------------------------------------------------------------------------------------------------------
def _derivs(s, c0):
    """W(s) = -c0/s and its first four derivatives with respect to s = z.z."""
    return -c0/s, c0/s**2, -2*c0/s**3, 6*c0/s**4, -24*c0/s**5


def _w2(d, c0, p, q):
    """Second derivative of W along the directions p, q."""
    _, f1, f2, _, _ = _derivs(d("z", "z"), c0)
    return 4*f2*d("z", p)*d("z", q) + 2*f1*d(p, q)


def _w4(d, c0, p, q, r, s):
    """Fourth derivative of W along the directions p, q, r, s."""
    _, _, f2, f3, f4 = _derivs(d("z", "z"), c0)
    zp, zq, zr, zs = d("z", p), d("z", q), d("z", r), d("z", s)
    return (16*f4*zp*zq*zr*zs
            + 8*f3*(d(p, q)*zr*zs + d(p, r)*zq*zs + d(p, s)*zq*zr + d(q, r)*zp*zs + d(q, s)*zp*zr + d(r, s)*zp*zq)
            + 4*f2*(d(p, q)*d(r, s) + d(p, r)*d(q, s) + d(p, s)*d(q, r)))


def c_scalar(d, c0):
    return _derivs(d("z", "z"), c0)[0]


def c_em(d, c0):
    """<E_eA(x_A) E_eB(x_B)> with E_e = F_{mu nu} u^mu e^nu and <A_mu A_nu> = -eta_{mu nu} W."""
    return (d("uA", "uB")*_w2(d, c0, "eA", "eB") - d("uA", "eB")*_w2(d, c0, "eA", "uB")
            - d("eA", "uB")*_w2(d, c0, "uA", "eB") + d("eA", "eB")*_w2(d, c0, "uA", "uB"))


def c_gr(d, c0):
    """<E_ee(x_A) E_ee(x_B)> with E_ee = R_{u e u e} of linearised gravity (de Donder gauge propagator).

    R_{ueue} = d_u d_e h_{ue} - (1/2) d_u d_u h_{ee} - (1/2) d_e d_e h_{uu}."""
    def pol(p, q, r, s):
        return d(p, r)*d(q, s) + d(p, s)*d(q, r) - d(p, q)*d(r, s)
    half = sp.Rational(1, 2)
    terms_a = [(1, ("eA", "uA"), ("uA", "eA")), (-half, ("uA", "uA"), ("eA", "eA")), (-half, ("eA", "eA"), ("uA", "uA"))]
    terms_b = [(1, ("eB", "uB"), ("uB", "eB")), (-half, ("uB", "uB"), ("eB", "eB")), (-half, ("eB", "eB"), ("uB", "uB"))]
    return sum(ca*cb*pol(*ha, *hb)*_w4(d, c0, *da, *db) for ca, da, ha in terms_a for cb, db, hb in terms_b)


FIELDS = {"scalar": c_scalar, "EM": c_em, "GR": c_gr}


# ----------------------------------------------------------------------------------------------------------
# Geometry on the shifted contour eta_A = (u - i pi)/2, eta_B = -(u - i pi)/2
#   cosh(eta_A) = -i sinh(u/2),  sinh(eta_A) = -i cosh(u/2),  cosh(eta_B) = -i sinh(u/2),  sinh(eta_B) = +i cosh(u/2)
# ----------------------------------------------------------------------------------------------------------
def _vectors(ch, sh, xi_a, xi_b, sep, axis, one, zero, imag):
    cha, sha, chb, shb = -imag*sh, -imag*ch, -imag*sh, imag*ch
    xa = [xi_a*sha, xi_a*cha, zero, zero]
    xb = [xi_b*shb, xi_b*chb, sep, zero]
    axes_a = {"x": [sha, cha, zero, zero], "y": [zero, zero, one, zero], "z": [zero, zero, zero, one]}
    axes_b = {"x": [shb, chb, zero, zero], "y": [zero, zero, one, zero], "z": [zero, zero, zero, one]}
    return {"z": [p - q for p, q in zip(xa, xb)], "uA": [cha, sha, zero, zero], "eA": axes_a[axis],
            "uB": [chb, shb, zero, zero], "eB": axes_b[axis]}


def _mdot(p, q):
    return p[0]*q[0] - p[1]*q[1] - p[2]*q[2] - p[3]*q[3]


def dot_table(xi_a, xi_b, sep, axis):
    """All dot products as rational functions of t = tanh(u/2)."""
    c, s = sp.symbols("c s")
    vec = _vectors(c, s, xi_a, xi_b, sep, axis, sp.Integer(1), sp.Integer(0), sp.I)
    rules = {(2, 0): 1/(1 - t**2), (0, 2): t**2/(1 - t**2), (1, 1): t/(1 - t**2), (0, 0): sp.Integer(1)}
    table = {}
    for i, p in enumerate(NAMES):
        for q in NAMES[i:]:
            poly = sp.Poly(sp.expand(_mdot(vec[p], vec[q])), c, s)
            val = sum(coef*rules[mono] for mono, coef in poly.terms())
            table[(p, q)] = table[(q, p)] = sp.cancel(sp.together(val))
    return table


# ----------------------------------------------------------------------------------------------------------
# Reduction of int_{-1}^{1} (rational function of t) dt to  R1 + R2 * T
# ----------------------------------------------------------------------------------------------------------
_PQ = {1: (sp.Integer(0), sp.Integer(2))}       # int dt/(a - b t^2)^j = P_j + Q_j T,  T = atanh(sqrt(b/a))/sqrt(a b)


def _pq(j):
    """Uses dT/da = -1/(2a(a-b)) - T/(2a) and I_{j+1} = -(1/j) dI_j/da."""
    if j not in _PQ:
        p, q = _pq(j - 1)
        _PQ[j] = (sp.cancel(-(sp.diff(p, _a) - q/(2*_a*(_a - _b)))/(j - 1)),
                  sp.cancel(-(sp.diff(q, _a) - q/(2*_a))/(j - 1)))
    return _PQ[j]


def spectral(field, xi_a, xi_b, sep, axis):
    """Return (R1, R2, A, B) with S_AB = R1 + R2 * atanh(sqrt(B/A))/sqrt(A B), exactly."""
    table = dot_table(xi_a, xi_b, sep, axis)
    d = lambda p, q: table[(p, q)]
    c0 = 1/(4*sp.pi**2)
    zz = sp.Poly(sp.cancel(-d("z", "z")*(1 - t**2)), t)
    cap_a, cap_b = zz.coeff_monomial(1), -zz.coeff_monomial(t**2)
    assert zz.degree() <= 2 and zz.coeff_monomial(t) == 0
    integrand = sp.cancel(sp.together(FIELDS[field](d, c0)*2/(1 - t**2)))       # du = 2 dt/(1 - t^2)
    if cap_b == 0:                                                               # same worldline: polynomial in t
        assert sp.Poly(sp.fraction(integrand)[1], t).degree() == 0
        return sp.integrate(sp.expand(integrand), (t, -1, 1)), sp.Integer(0), cap_a, cap_b
    num, den = sp.fraction(integrand)
    dpoly, k, rest = sp.Poly(cap_a - cap_b*t**2, t), 0, sp.Poly(den, t)
    while rest.degree() > 0:
        rest, rem = sp.div(rest, dpoly)
        assert rem.is_zero, "unexpected denominator"
        k += 1
    const = rest.as_expr()
    r1 = r2 = sp.Integer(0)
    for (deg,), coef in sp.Poly(num, t).terms():
        if deg % 2:
            continue                                                             # odd powers integrate to zero
        for (m,), cm in sp.Poly(sp.expand(((_a - _D)/_b)**(deg//2)), _D).terms():   # t^2 = (a - D)/b
            if m >= k:
                r1 += coef*cm*sp.integrate(sp.expand((_a - _b*t**2)**(m - k)), (t, -1, 1))
            else:
                p, q = _pq(k - m)
                r1 += coef*cm*p
                r2 += coef*cm*q
    sub = {_a: cap_a, _b: cap_b}
    return sp.cancel(sp.together((r1/const).subs(sub))), sp.cancel(sp.together((r2/const).subs(sub))), cap_a, cap_b


def single_lab(field, axis):
    """S_AA for a laboratory at xi = 1 (the integrand is a polynomial in t)."""
    r1, r2, _, cap_b = spectral(field, 1, 1, 0, axis)
    assert cap_b == 0 and r2 == 0
    return r1


def transverse(field, axis):
    """gamma(L) for two laboratories at xi = 1 separated by L; returned as (p, q, r) with gamma = (p + q g)/r,
    x = L/2, g = asinh(x)/(x sqrt(1 + x^2))."""
    r1, r2, cap_a, cap_b = spectral(field, 1, 1, L, axis)
    assert sp.simplify(cap_a - (4 + L**2)) == 0 and sp.simplify(cap_b - L**2) == 0
    s_aa = single_lab(field, axis)
    expr = sp.cancel(sp.together(((r1 + r2*G/4)/s_aa).subs(L, 2*x)))            # T = g/4
    num, den = sp.fraction(expr)
    pol = sp.Poly(sp.expand(num), G)
    lead = sp.Poly(den, x).LC()
    return sp.factor(pol.coeff_monomial(1)/lead), sp.factor(pol.coeff_monomial(G)/lead), sp.factor(den/lead)


def longitudinal(field, axis):
    """gamma(xi) for laboratories at xi_A = 1 and xi_B = xi; returned as (p, q, r) with gamma = (p + q ln xi)/r."""
    r1, r2, cap_a, cap_b = spectral(field, 1, 1 + ell, 0, axis)
    assert sp.simplify(cap_a - (2 + ell)**2) == 0 and sp.simplify(cap_b - ell**2) == 0
    s_aa = single_lab(field, axis)
    power = {"scalar": 2, "EM": 4, "GR": 6}[field]                              # S_BB = S_AA / xi^power (checked below)
    expr = (r1 + r2*LN/(2*ell*(2 + ell)))/s_aa*(1 + ell)**sp.Rational(power, 2)  # T = ln(xi)/(2 (xi^2 - 1))
    expr = sp.cancel(sp.together(expr.subs(ell, xi - 1)))
    num, den = sp.fraction(expr)
    pol = sp.Poly(sp.expand(num), LN)
    lead = sp.Poly(den, xi).LC()
    return sp.factor(pol.coeff_monomial(1)/lead), sp.factor(pol.coeff_monomial(LN)/lead), sp.factor(den/lead)


G_SERIES = sp.series(sp.asinh(x)/(x*sp.sqrt(1 + x**2)), x, 0, 22).removeO()


def series_transverse(pqr, order=4):
    p, q, r = pqr
    ser = sp.series(sp.cancel((p + q*G_SERIES)/r), x, 0, 2*order + 1).removeO()
    return sp.expand(ser.subs(x, L/2))


def series_longitudinal(pqr, order=4):
    p, q, r = pqr
    lnser = sp.series(sp.log(1 + ell), ell, 0, 24).removeO()
    expr = sp.cancel(((p + q*LN)/r).subs(xi, 1 + ell).subs(LN, lnser))
    return sp.expand(sp.series(expr, ell, 0, order + 1).removeO())


# ----------------------------------------------------------------------------------------------------------
# Independent numerical cross-check: direct quadrature in u, same correlators, floating-point vectors
# ----------------------------------------------------------------------------------------------------------
def numeric_gamma(field, axis, sep, xi_b=1):
    mp.mp.dps = 30
    cut = {"scalar": 80, "EM": 30, "GR": 20}[field]                             # integrand ~ exp(-u), exp(-2u), exp(-3u)

    def s0(xa, xb, separation):
        def f(u):
            vec = _vectors(mp.cosh(u/2), mp.sinh(u/2), xa, xb, separation, axis, mp.mpf(1), mp.mpf(0), mp.mpc(0, 1))
            d = lambda p, q: _mdot(vec[p], vec[q])
            return mp.re(FIELDS[field](d, 1/(4*mp.pi**2)))
        return 2*mp.quad(f, mp.linspace(0, cut, 11))
    return s0(1, xi_b, sep)/mp.sqrt(s0(1, 1, 0)*s0(xi_b, xi_b, 0))


def main(argv):
    t0 = time.time()
    fields = ("scalar", "EM") if "quick" in argv else ("scalar", "EM", "GR")
    gfun = lambda v: mp.asinh(v)/(v*mp.sqrt(1 + v**2))
    worst = mp.mpf(0)
    print("Exact soft-noise overlap between two co-accelerating laboratories (Minkowski vacuum, R_H = 1)")
    print("\n1. Single-laboratory zero-frequency spectral densities, a = 1")
    for f in fields:
        vals = {str(single_lab(f, w)) for w in ("x", "y", "z")}
        print(f"   {f:6s}: S_AA = {', '.join(sorted(vals))}")
    print("\n2. Transverse separation L (perpendicular to the acceleration).  x = L/2,  g = asinh(x)/(x sqrt(1+x^2))")
    for f in fields:
        for w in (("y",) if f == "scalar" else ("x", "y", "z")):
            p, q, r = transverse(f, w)
            ser = series_transverse((p, q, r))
            kappa = -ser.coeff(L, 2)
            print(f"   {f:6s} axis {w}:  gamma = [ {p} + ({q}) g ] / [ {r} ]")
            print(f"            series: gamma = {sp.Poly(ser, L).as_expr()}        kappa = {kappa}")
            row = []
            for sep in (0.25, 0.5, 1.0, 2.0):
                xv = mp.mpf(sep)/2
                exact = sp.lambdify((x, G), (p + q*G)/r, "mpmath")(xv, gfun(xv))
                num = numeric_gamma(f, w, mp.mpf(sep))
                worst = max(worst, abs(exact - num))
                row.append(f"gamma({sep})={mp.nstr(exact, 6)}")
            fun = sp.lambdify((x, G), (p + q*G)/r, "mpmath")
            grid = [mp.mpf(i)/20 for i in range(1, 201)]                         # L from 0.05 to 10
            vals = [fun(v/2, gfun(v/2)) for v in grid]
            zeros = [mp.nstr(mp.findroot(lambda v: fun(v/2, gfun(v/2)), (grid[i], grid[i + 1]), solver="anderson"), 4)
                     for i in range(len(grid) - 1) if vals[i]*vals[i + 1] < 0]
            print(f"            {'  '.join(row)}   zeros for L <= 10: {', '.join(zeros) if zeros else 'none'}"
                  f"   [{time.time() - t0:.0f} s]", flush=True)
    print("\n3. Longitudinal separation (laboratory B at xi times the horizon distance of A, same boost-time window)")
    for f in fields:
        for w in (("y",) if f == "scalar" else ("x", "y")):
            p, q, r = longitudinal(f, w)
            ser = series_longitudinal((p, q, r))
            print(f"   {f:6s} axis {w}:  gamma = [ {p} + ({q}) ln(xi) ] / [ {r} ]")
            print(f"            series in ell = xi - 1: gamma = {sp.Poly(ser, ell).as_expr()}        kappa = {-ser.coeff(ell, 2)}")
            # identical records held for the same boost time: sqrt(N_B/N_A) = xi^(1 - power/2)
            ratio = (1 + ell)**(1 - sp.Rational({"scalar": 2, "EM": 4, "GR": 6}[f], 2))
            diff = sp.series((1 + ratio**2 - 2*ser*ratio)/2, ell, 0, 3).removeO()
            print(f"            identical records: (N_A + N_B - 2 gamma sqrt(N_A N_B)) / (2 N_A) = {sp.expand(diff)} + O(ell^3)")
            for xv in (1.5, 2.0):
                exact = sp.lambdify((xi, LN), (p + q*LN)/r, "mpmath")(mp.mpf(xv), mp.log(xv))
                num = numeric_gamma(f, w, mp.mpf(0), mp.mpf(xv))
                worst = max(worst, abs(exact - num))
            print(f"            [{time.time() - t0:.0f} s]", flush=True)
    print(f"\n4. Largest difference between the closed forms and direct quadrature: {mp.nstr(worst, 3)}")
    ok = worst < mp.mpf(10)**-12
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
