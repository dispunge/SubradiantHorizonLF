#!/usr/bin/env python3
"""lf_optical_geometry_check.py -- the horizon overlap as a function of hyperbolic distance.

Claim checked here.  For the massless scalar, the Maxwell field and linearised gravity, the zero-frequency
correlator of the horizon noise seen by two laboratories that are static with respect to a Rindler horizon
depends on their positions only through the geometry of hyperbolic 3-space H^3:

    Rindler:  ds^2 = xi^2 [ d eta^2 - (d xi^2 + dy^2 + dz^2)/xi^2 ],   optical metric = upper half-space H^3.

With d the hyperbolic distance between the laboratories,
    cosh d = 1 + [ L^2 + (xi_B - xi_A)^2 ] / (2 xi_A xi_B),
and with each record axis resolved along (t) and across (n, m) the hyperbolic geodesic joining them:

    scalar :  gamma = d / sinh d
    dipole :  gamma = (e_A.t_A)(e_B.t_B) g_par(d) + [(e_A.n_A)(e_B.n_B) + (e_A.m_A)(e_B.m_B)] g_perp(d)
    quadrupole (Q ~ e e):  three functions c0, c1, c2 of d (helicity 0, 1, 2 about the geodesic).

The universal functions are read off from the longitudinal closed forms of lf_rindler_overlap.py.  This script
  [1] prints them,
  [2] proves (rational-function identities, sympy) that the transverse closed forms are these functions with the
      frames tilted by tan(phi) = L / (2 R_H),
  [3] extracts the helicity-1 quadrupole function and checks it against the second transverse family,
  [4] predicts oblique configurations, which were never used in any fit, and compares with direct quadrature,
  [5] repeats the comparison for two static laboratories in a de Sitter static patch (conformally coupled scalar
      and Maxwell field), whose optical geometry is also H^3.

Needs lf_rindler_overlap.py in the same directory, sympy and mpmath.  About 4 minutes; 'quick' skips gravity (30 s).
"""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lf_rindler_overlap as R  # noqa: E402

u, LU = sp.symbols("u lnu", positive=True)        # u = exp(theta/2), LU = ln u
d = sp.symbols("d", positive=True)
TOL = mp.mpf(10)**-12


def as_u(pqr_transverse=None, pqr_longitudinal=None):
    """Rewrite a closed form as a rational function of u and ln u, with theta = 2 ln u the hyperbolic distance."""
    if pqr_transverse is not None:
        p, q, r = pqr_transverse
        xs = (u - 1/u)/2                                             # x = sinh(theta/2)
        gs = 4*LU/(u**2 - u**-2)                                     # g = theta / sinh(theta)
        return sp.cancel(sp.together(((p + q*R.G)/r).subs(R.G, gs).subs(R.x, xs)))
    p, q, r = pqr_longitudinal
    return sp.cancel(sp.together(((p + q*R.LN)/r).subs(R.LN, 2*LU).subs(R.xi, u**2)))   # xi = exp(theta)


def hyper(expr):
    """Pretty-print a function of u, ln u as a function of the distance d (u = exp(d/2))."""
    e = expr.subs(LU, d/2).subs(u, sp.exp(d/2))
    return sp.simplify(e.rewrite(sp.cosh))


def numeric(expr, dist):
    return sp.lambdify((u, LU), expr, "mpmath")(mp.exp(dist/2), dist/2)


def frames(xi_b, sep):
    """Distance and frame components for A = (y=0, xi=1), B = (y=sep, xi=xi_b) in the upper half-plane.

    Returns d and, for each end, the components (along t, along n) of the unit vectors xi-hat and y-hat."""
    dist = mp.acosh(1 + (sep**2 + (xi_b - 1)**2)/(2*xi_b))
    if sep == 0:                                                     # vertical geodesic
        s = 1 if xi_b >= 1 else -1
        comp = {"x": (s, 0), "y": (0, 1)}
        return dist, comp, comp
    y0 = (sep**2 + xi_b**2 - 1)/(2*sep)
    rho = mp.sqrt(y0**2 + 1)
    out = []
    phi_a, phi_b = mp.atan2(1, -y0), mp.atan2(xi_b, sep - y0)
    s = 1 if phi_b > phi_a else -1
    for phi in (phi_a, phi_b):
        tvec = (-s*mp.sin(phi), s*mp.cos(phi))                       # (y, xi) components of the unit tangent
        nvec = (mp.cos(phi), mp.sin(phi))                            # outward normal
        out.append({"x": (tvec[1], nvec[1]), "y": (tvec[0], nvec[0])})
    return dist, out[0], out[1]


def predict(field, axis, xi_b, sep, fun):
    dist, fa, fb = frames(xi_b, sep)
    if field == "scalar":
        return dist/mp.sinh(dist)
    if field == "EM":
        if axis == "z":
            return numeric(fun["EM_perp"], dist)
        (ta, na), (tb, nb) = fa[axis], fb[axis]
        return ta*tb*numeric(fun["EM_par"], dist) + na*nb*numeric(fun["EM_perp"], dist)
    c0, c1 = numeric(fun["GR_c0"], dist), numeric(fun["GR_c1"], dist)
    nn = numeric(fun["GR_perp"], dist)                               # <E_nn E_nn> = c0/4 + c2
    if axis == "z":
        return nn
    (ta, na), (tb, nb) = fa[axis], fb[axis]
    return ta**2*tb**2*c0 - (ta**2*nb**2 + na**2*tb**2)*c0/2 + na**2*nb**2*nn + 4*ta*na*tb*nb*c1


def general_axes_check(field, xi_b, sep, axis_a, axis_b, fun):
    """Arbitrary unit axes (components along xi-hat, y-hat, z-hat), different in the two laboratories.

    Returns (prediction from the universal functions, direct quadrature)."""
    mp.mp.dps = 30
    dist, fa, fb = frames(xi_b, sep)
    comp = []                                                        # components (t, n, m) of each axis
    for ax, fr in ((axis_a, fa), (axis_b, fb)):
        nrm = mp.sqrt(sum(c**2 for c in ax))
        ax = [c/nrm for c in ax]
        comp.append((ax[0]*fr["x"][0] + ax[1]*fr["y"][0], ax[0]*fr["x"][1] + ax[1]*fr["y"][1], ax[2]))
    (ta, na, ma), (tb, nb, mb) = comp
    if field == "EM":
        pred = ta*tb*numeric(fun["EM_par"], dist) + (na*nb + ma*mb)*numeric(fun["EM_perp"], dist)
    else:
        c0, c1 = numeric(fun["GR_c0"], dist), numeric(fun["GR_c1"], dist)
        c2 = numeric(fun["GR_perp"], dist) - c0/4
        p0 = (ta**2 - (na**2 + ma**2)/2)*(tb**2 - (nb**2 + mb**2)/2)
        p1 = 4*ta*tb*(na*nb + ma*mb)
        p2 = (na**2 - ma**2)*(nb**2 - mb**2) + 4*na*ma*nb*mb
        pred = c0*p0 + c1*p1 + c2*p2
    cut = {"EM": 30, "GR": 20}[field]

    def s0(xa, xb, separation, ax_a, ax_b):
        def f(w):
            base = {k: R._vectors(mp.cosh(w/2), mp.sinh(w/2), xa, xb, separation, k, mp.mpf(1), mp.mpf(0), mp.mpc(0, 1))
                    for k in ("x", "y", "z")}
            vec = dict(base["x"])
            for key, ax in (("eA", ax_a), ("eB", ax_b)):
                nrm = mp.sqrt(sum(c**2 for c in ax))
                vec[key] = [sum(ax[i]/nrm*base[k][key][j] for i, k in enumerate(("x", "y", "z"))) for j in range(4)]
            dd = lambda p, q: R._mdot(vec[p], vec[q])
            return FIELD_FUN[field](dd)
        return mp.quad(lambda w: mp.re(f(w)) + mp.re(f(-w)), mp.linspace(0, cut, 11))
    num = s0(1, xi_b, sep, axis_a, axis_b)/mp.sqrt(s0(1, 1, 0, axis_a, axis_a)*s0(xi_b, xi_b, 0, axis_b, axis_b))
    return pred, num


FIELD_FUN = {"EM": lambda dd: R.FIELDS["EM"](dd, 1/(4*mp.pi**2)), "GR": lambda dd: R.FIELDS["GR"](dd, 1/(4*mp.pi**2))}


# ---------------------------------------------------------------------------------------------------------
# de Sitter static patch, H = 1.  In conformally flat coordinates a static worldline is a dilation orbit,
# X(t) = exp(-t) V, V.V = 1, and the Bunch-Davies correlators of conformal fields are the flat ones up to
# powers of the scale factor, which cancel in gamma.
# ---------------------------------------------------------------------------------------------------------
def desitter_gamma(field, r_b, axis):
    """Laboratory A at the centre, laboratory B at static radius r_b on the x axis; axis 'par' or 'perp'."""
    mp.mp.dps = 30
    one, zero = mp.mpf(1), mp.mpf(0)
    weight = {"scalar": 1, "EM": 2}[field]

    def lab(r):
        nrm = mp.sqrt(1 - r**2)
        v = [-one/nrm, r/nrm, zero, zero]                            # X(t) = exp(-t) v
        vel = [-c for c in v]                                        # unit four-velocity (flat components)
        e_par = [-r/nrm, one/nrm, zero, zero]                        # unit radial vector orthogonal to vel
        e_perp = [zero, zero, one, zero]
        return v, vel, (e_par if axis == "par" else e_perp)

    def s0(ra, rb):
        va, ua, ea = lab(ra)
        vb, ub, eb = lab(rb)

        def f(w):
            lam = mp.exp(-w)                                          # t -> w - i pi : exp(-t) -> -exp(-w)
            vec = {"z": [-lam*p - q for p, q in zip(va, vb)], "uA": ua, "eA": ea, "uB": ub, "eB": eb}
            dd = lambda p, q: R._mdot(vec[p], vec[q])
            return mp.re((-lam)**weight*R.FIELDS[field](dd, 1/(4*mp.pi**2)))
        return mp.quad(f, mp.linspace(-40, 40, 21))
    return s0(zero, r_b)/mp.sqrt(s0(zero, zero)*s0(r_b, r_b))


def main(argv):
    t0 = time.time()
    quick = "quick" in argv
    ok = True
    fun = {}
    print("[1] Universal functions of the hyperbolic distance d (from the longitudinal closed forms)")
    fun["EM_par"] = as_u(pqr_longitudinal=R.longitudinal("EM", "x"))
    fun["EM_perp"] = as_u(pqr_longitudinal=R.longitudinal("EM", "y"))
    print("    scalar          :  d/sinh(d)")
    print("    dipole, along   : ", hyper(fun["EM_par"]))
    print("    dipole, across  : ", hyper(fun["EM_perp"]))
    if not quick:
        fun["GR_c0"] = as_u(pqr_longitudinal=R.longitudinal("GR", "x"))
        fun["GR_perp"] = as_u(pqr_longitudinal=R.longitudinal("GR", "y"))
        print("    quadrupole, tt  : ", hyper(fun["GR_c0"]))
        print("    quadrupole, nn  : ", hyper(fun["GR_perp"]), f"  [{time.time() - t0:.0f} s]", flush=True)

    print("[2] Transverse closed forms = the same functions in frames tilted by tan(phi) = x = L/2R_H  (exact)")
    xs = (u - 1/u)/2
    res = {
        "scalar": sp.cancel(as_u(pqr_transverse=R.transverse("scalar", "y")) - 4*LU/(u**2 - u**-2)*1),
        "dipole, axis across both": sp.cancel(as_u(pqr_transverse=R.transverse("EM", "z")) - fun["EM_perp"]),
        "dipole, axis along acceleration": sp.cancel(as_u(pqr_transverse=R.transverse("EM", "x"))
                                                     - (fun["EM_perp"] - xs**2*fun["EM_par"])/(1 + xs**2)),
        "dipole, axis along separation": sp.cancel(as_u(pqr_transverse=R.transverse("EM", "y"))
                                                   - (fun["EM_par"] - xs**2*fun["EM_perp"])/(1 + xs**2)),
    }
    # scalar: g(x) with x = sinh(theta/2) equals theta/sinh(theta); the line above subtracts exactly that
    for name, val in res.items():
        print(f"    {name:34s}: residual {val}")
        ok &= (val == 0)

    if not quick:
        print("[3] Quadrupole: helicity-1 function from one transverse family, checked on the other  (exact)")
        g_a = as_u(pqr_transverse=R.transverse("GR", "x"))
        g_l = as_u(pqr_transverse=R.transverse("GR", "y"))
        g_z = as_u(pqr_transverse=R.transverse("GR", "z"))
        c0, nn = fun["GR_c0"], fun["GR_perp"]
        fun["GR_c1"] = sp.cancel(((xs**4 - xs**2)*c0 + nn - (1 + xs**2)**2*g_a)/(4*xs**2))
        r1 = sp.cancel((1 + xs**2)**2*g_l - ((1 - xs**2)*c0 + xs**4*nn - 4*xs**2*fun["GR_c1"]))
        r2 = sp.cancel(g_z - nn)
        print("    quadrupole, tn  : ", hyper(fun["GR_c1"]))
        print(f"    axis along separation: residual {r1};   axis across both: residual {r2}")
        print("    values at d -> 0 (isotropy requires 1, 3/4, 1):",
              [sp.nsimplify(sp.limit(hyper(fun[k]), d, 0)) for k in ("GR_c0", "GR_c1", "GR_perp")],
              f"  [{time.time() - t0:.0f} s]", flush=True)
        ok &= (r1 == 0) and (r2 == 0)

    print("[4] Oblique configurations: prediction from [1]-[3] against direct quadrature")
    worst = mp.mpf(0)
    for xi_b, sep in ((mp.mpf("1.7"), mp.mpf("0.9")), (mp.mpf("0.6"), mp.mpf("1.3")), (mp.mpf("2.5"), mp.mpf("3.0"))):
        for field in (("scalar", "EM") if quick else ("scalar", "EM", "GR")):
            for axis in (("y",) if field == "scalar" else ("x", "y", "z")):
                pred = predict(field, axis, xi_b, sep, fun)
                num = R.numeric_gamma(field, axis, sep, xi_b)
                worst = max(worst, abs(pred - num))
                print(f"    xi_B={mp.nstr(xi_b, 3)} L={mp.nstr(sep, 3)} {field:6s} axis {axis}: "
                      f"predicted {mp.nstr(pred, 12)}  quadrature {mp.nstr(num, 12)}")
    print(f"    largest difference: {mp.nstr(worst, 3)}   [{time.time() - t0:.0f} s]", flush=True)
    ok &= worst < TOL

    print("[4b] Oblique positions with arbitrary, different record axes in the two laboratories")
    worst = mp.mpf(0)
    axes = (([1, 2, -1], [0.3, -1, 2]), ([2, 0.5, 1], [1, 1, 1]))
    for xi_b, sep in ((mp.mpf("1.7"), mp.mpf("0.9")), (mp.mpf("0.6"), mp.mpf("1.3"))):
        for ax_a, ax_b in axes:
            for field in (("EM",) if quick else ("EM", "GR")):
                pred, num = general_axes_check(field, xi_b, sep, [mp.mpf(c) for c in ax_a], [mp.mpf(c) for c in ax_b], fun)
                worst = max(worst, abs(pred - num))
                print(f"    xi_B={mp.nstr(xi_b, 3)} L={mp.nstr(sep, 3)} {field} axes {ax_a} / {ax_b}: "
                      f"predicted {mp.nstr(pred, 12)}  quadrature {mp.nstr(num, 12)}")
    print(f"    largest difference: {mp.nstr(worst, 3)}   [{time.time() - t0:.0f} s]", flush=True)
    ok &= worst < TOL

    print("[5] de Sitter static patch (H = 1): laboratory A at the centre, B at static radius r")
    worst = mp.mpf(0)
    for r_b in (mp.mpf("0.2"), mp.mpf("0.6"), mp.mpf("0.9")):
        dist = mp.atanh(r_b)
        row = [f"scalar {mp.nstr(desitter_gamma('scalar', r_b, 'perp'), 10)} vs {mp.nstr(dist/mp.sinh(dist), 10)}"]
        worst = max(worst, abs(desitter_gamma("scalar", r_b, "perp") - dist/mp.sinh(dist)))
        for axis, key in (("par", "EM_par"), ("perp", "EM_perp")):
            num, pred = desitter_gamma("EM", r_b, axis), numeric(fun[key], dist)
            worst = max(worst, abs(num - pred))
            row.append(f"dipole {axis} {mp.nstr(num, 10)} vs {mp.nstr(pred, 10)}")
        print(f"    r = {mp.nstr(r_b, 2)} (d = {mp.nstr(dist, 6)}):  " + ";  ".join(row))
    print(f"    largest difference: {mp.nstr(worst, 3)}   [{time.time() - t0:.0f} s]")
    ok &= worst < TOL
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
