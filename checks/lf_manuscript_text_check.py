#!/usr/bin/env python3
"""lf_manuscript_text_check.py -- read the manuscript source and recompute what it prints.

Why this exists.  Release v1.1.1 printed a quintic, a maximiser, a measurement strategy, a proof formula, a
parameter region and shot counts that no script had produced.  Every check passed, because the other check scripts
verify their own reference values; none of them reads the sentences in the .tex files.  This script does.  It
extracts each printed object from the LaTeX source and recomputes it, so a formula or number that is typed,
re-derived or "improved" by hand cannot reach a release unnoticed.

Checks (IDs are printed with each result)
  [T1] Prop. 1, statement: the printed quintic in s has the printed decimal as its largest real root
  [T2] Prop. 1, proof: the printed strategy (alpha_2, alpha_3, beta_2, beta_3) on |Psi^+> reproduces the printed
       trigonometric polynomial, evaluated with the repository's own Eq. 9 coefficient table
  [T3] Prop. 1, proof: the printed maximiser c is a root of the printed quintic in c, is the global maximiser of
       the printed trigonometric polynomial, and gives the value of [T1]
  [T4] Prop. 2: the printed sufficient condition implies 2 f^2 <= F_-(F_- + F_+); the two proof formulas for the
       collective sum are present as verified and hold numerically (trace norm, positive semidefiniteness)
  [T5] Sec. IV.B: every printed shot count equals (10/margin)^2 for the margin printed next to it, and every such
       margin also appears in the T_1 paragraph
  [T6] fragments that were wrong in v1.1.1 are absent

If you change one of these passages in the manuscript, this script is expected to fail until the new text is
verified and, where a check pins a formula, the pin below is updated in the same commit.

Usage
    python checks/lf_manuscript_text_check.py              # reads manuscript/sections/ of this repository
    python checks/lf_manuscript_text_check.py REPO_DIR     # reads another checkout (used to test the script)
Needs numpy and the repository's lf_horizon_subradiance.py.  Exit status 0 on PASS, 1 on FAIL.
"""
import math
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from lf_horizon_subradiance import FUNCTIONALS  # noqa: E402  (the repository's own coefficient tables)

RESULTS = []


def report(tag, ok, text):
    RESULTS.append(bool(ok))
    print(f"  [{tag}] {'ok  ' if ok else 'FAIL'} {text}")


def flat(path):
    """LaTeX source with comments removed, thin spaces removed and all whitespace collapsed."""
    text = (REPO / "manuscript" / "sections" / path).read_text(encoding="utf-8")
    text = re.sub(r"(?<!\\)%.*", "", text)
    return re.sub(r"\s+", " ", text.replace("\\,", " ")).strip()


def signed_terms(expr):
    return re.findall(r"[+-]?[^+-]+", expr.replace(" ", ""))


def parse_poly(expr, var):
    """'8 s^5 - 56 s^4 + 2338' -> coefficient list, highest power first."""
    coef = {}
    for term in signed_terms(expr):
        if var in term:
            head, tail = term.split(var, 1)
            c = int(head) if head not in ("", "+", "-") else int(head + "1")
            power = int(tail.strip("^{}")) if tail else 1
        else:
            c, power = int(term), 0
        coef[power] = coef.get(power, 0) + c
    return [coef.get(k, 0) for k in range(max(coef), -1, -1)]


def real_roots(coefs):
    return sorted(float(r.real) for r in np.roots(coefs) if abs(r.imag) < 1e-9)


def parse_angle(expr):
    """'\\pi - 3\\varphi' -> (multiples of pi, multiples of varphi)."""
    a_pi = a_phi = 0
    for term in signed_terms(expr):
        m = re.fullmatch(r"([+-]?)(\d*)(\\pi|\\varphi)", term)
        if not m:
            raise ValueError(f"cannot read the angle '{expr}'")
        k = int(m.group(1) + (m.group(2) or "1"))
        if m.group(3) == "\\pi":
            a_pi += k
        else:
            a_phi += k
    return a_pi, a_phi


def parse_trig(expr):
    """'1 + 3\\cos 2\\varphi - 2\\cos 6\\varphi' -> (constant, [(coefficient, harmonic), ...])."""
    const, harmonics = 0, []
    for term in signed_terms(expr):
        m = re.fullmatch(r"([+-]?)(\d*)\\cos(\d*)\\varphi", term)
        if m:
            harmonics.append((int(m.group(1) + (m.group(2) or "1")), int(m.group(3) or "1")))
        else:
            const += int(term)
    return const, harmonics


X = np.array([[0.0, 1.0], [1.0, 0.0]])
Z = np.diag([1.0, -1.0])
I2 = np.eye(2)
PSI_PLUS = np.array([0.0, 1.0, 1.0, 0.0]) / math.sqrt(2)          # (|+,-> + |-,+>)/sqrt 2 in the order ++, +-, -+, --


def eq9_value(angles):
    """<Psi^+| Eq. 9 Bell operator |Psi^+> for A_1 = B_1 = Z and A_k, B_k = sin(a) X + cos(a) Z."""
    obs = lambda a: math.sin(a) * X + math.cos(a) * Z
    a2, a3, b2, b3 = angles
    A, B = [I2, Z, obs(a2), obs(a3)], [I2, Z, obs(b2), obs(b3)]
    J = FUNCTIONALS["Genuine LF (Eq. 9)"][0]
    op = sum(J[i][j] * np.kron(A[i], B[j]) for i in range(4) for j in range(4) if J[i][j])
    return float(PSI_PLUS @ op @ PSI_PLUS)


# ---------------------------------------------------------------------------------------------- T1 - T3
def check_plateau(sec3):
    largest = None
    m = re.search(r"largest (?:real )?root of \$([^$]+?)= 0\$, \$s \\approx ([0-9.]+)\$", sec3)
    if not m:
        report("T1", False, "Prop. 1: no sentence of the form 'largest real root of $<quintic in s> = 0$, $s \\approx <decimal>$'")
    else:
        roots = real_roots(parse_poly(m.group(1), "s"))
        largest, printed = roots[-1], float(m.group(2))
        report("T1", abs(largest - printed) < 5e-7,
               f"Prop. 1: printed quintic has real roots {[round(r, 7) for r in roots]}; printed value {printed}")

    trig = None
    ms = re.search(r"\(\\alpha_2, \\alpha_3, \\beta_2, \\beta_3\) = \(([^()]+)\)", sec3)
    mt = re.search(r"S_\{\\mathrm\{GLF\}\}\^\{\\mathrm\{Eq\.9\}\}\(\\varphi\) = ([^$]+?)\$", sec3)
    if not (ms and mt):
        report("T2", False, "Prop. 1 proof: printed strategy or printed trigonometric polynomial not found")
    else:
        try:
            parts = [parse_angle(p) for p in ms.group(1).split(",")]
            const, harmonics = parse_trig(mt.group(1))
            trig = lambda p: const + sum(c * math.cos(k * p) for c, k in harmonics)
            dev = max(abs(eq9_value([a * math.pi + b * p for a, b in parts]) - trig(p)) for p in np.linspace(0.1, 6.2, 23))
            report("T2", len(parts) == 4 and dev < 1e-9,
                   f"Prop. 1 proof: printed strategy ({ms.group(1).strip()}) vs printed polynomial: largest difference {dev:.1e}")
        except ValueError as err:
            report("T2", False, f"Prop. 1 proof: {err}")

    mc = re.search(r"root \$c = ([0-9.]+)\$ of \$([^$]+?)= 0\$", sec3)
    if not (mc and trig and largest is not None):
        report("T3", False, "Prop. 1 proof: no 'root $c = <decimal>$ of $<quintic in c> = 0$' (or [T1]/[T2] unreadable)")
    else:
        c_printed = float(mc.group(1))
        c_root = min(real_roots(parse_poly(mc.group(2), "c")), key=lambda r: abs(r - c_printed))
        grid = np.linspace(0.0, 2 * math.pi, 400001)
        top = max(trig(p) for p in grid)
        at_root = trig(math.acos(c_root))
        ok = abs(c_root - c_printed) < 5e-7 and abs(at_root - largest) < 1e-8 and top <= at_root + 1e-9
        report("T3", ok, f"Prop. 1 proof: printed c = {c_printed} (root of the printed quintic: {c_root:.9f}); "
                         f"polynomial there = {at_root:.7f}, its maximum on a fine grid = {top:.7f}")


# ---------------------------------------------------------------------------------------------- T4
PIN_REGION = r"N_1(2\gamma - 1) \ge \ln 2"
PIN_LOWER = r"\tfrac{1}{2} p F_+ + \sqrt{\tfrac{1}{4} p^2 F_+^2 + 4 p (1 - p) f^2} = t"
PIN_CERT = r"|w\rangle = \sqrt{2 F_+} u_1 + (2\sqrt{2} f/\sqrt{F_+}) v_1"


def check_cut(sec3):
    missing = [name for name, pin in (("region", PIN_REGION), ("lower-bound formula", PIN_LOWER),
                                      ("F_+ > 2f certificate", PIN_CERT)) if pin not in sec3]
    ok = not missing
    # (a) region: N1 (2 gamma - 1) >= ln 2  =>  2 f^2 <= F_-(F_- + F_+), compared in logarithms
    for g in np.linspace(0.5005, 0.9999, 300):
        for n1 in math.log(2) / (2 * g - 1) + np.linspace(0.0, 80.0, 200):
            ok &= math.log(2) - n1 <= -n1 * (1 - g) + np.logaddexp(-n1 * (1 - g), -n1 * (1 + g)) + 1e-12
    # (b) the two proof formulas for the collective sum S = (c + d)/2
    rng = np.random.default_rng(11)
    worst = 0.0
    for _ in range(400):
        f = rng.uniform(0.01, 1.0)
        M = lambda fp: np.array([[0, f, f, fp], [f, 0, 0, f], [f, 0, 0, f], [fp, f, f, 0]])
        fp = rng.uniform(0.0, 2 * f)                              # F_+ <= 2f: lower-bound state
        t, p = 4 * f * f / (4 * f - fp), 2 * f / (4 * f - fp)
        r = np.array([math.sqrt(p / 2), math.sqrt((1 - p) / 2), math.sqrt((1 - p) / 2), math.sqrt(p / 2)])
        norm = np.abs(np.linalg.eigvalsh(M(fp) * np.outer(r, r))).sum()
        printed = 0.5 * p * fp + math.sqrt(0.25 * p * p * fp * fp + 4 * p * (1 - p) * f * f)
        worst = max(worst, abs(norm - printed), abs(printed - t))
        fp = rng.uniform(2 * f, 2 * f + 1.0)                      # F_+ > 2f: certificate P = |w><w| - M_S
        w = np.array([math.sqrt(fp), 2 * f / math.sqrt(fp), 2 * f / math.sqrt(fp), math.sqrt(fp)])
        P = np.outer(w, w) - M(fp)
        low = min(np.linalg.eigvalsh(P + M(fp)).min(), np.linalg.eigvalsh(P - M(fp)).min())
        worst = max(worst, max(0.0, -low), abs(P.diagonal().max() - fp))
    if missing:
        report("T4", False, f"Prop. 2: verified text not found in the manuscript for: {', '.join(missing)}")
    else:
        report("T4", ok and worst < 1e-9,
               f"Prop. 2: region, lower-bound formula and F_+ > 2f certificate are printed as verified and hold (max dev {worst:.1e})")


# ---------------------------------------------------------------------------------------------- T5
def check_shots(sec4):
    try:
        para = sec4[sec4.index("shot budget.}"):sec4.index("\\subsection{Discussion")]
        t1 = sec4[sec4.index("\\paragraph{Energy relaxation"):sec4.index("\\paragraph{Parameter calibration")]
    except ValueError:
        report("T5", False, "Sec. IV.B: calibration or T_1 paragraph not found")
        return
    tokens = [(m.start(), "shots", float(m.group(1)) * 10 ** int(m.group(2)))
              for m in re.finditer(r"\$(\d\.\d) \\times 10\^(\d)\$", para)]
    tokens += [(m.start(), "margin", m.group(1)) for m in re.finditer(r"\(\$\+(0\.\d+)\$\)", para)]
    tokens.sort()
    kinds = [k for _, k, _ in tokens]
    if len(tokens) < 2 or kinds != ["shots", "margin"] * (len(tokens) // 2):
        report("T5", False, f"Sec. IV.B: shot counts and margins are not printed as adjacent pairs (found {kinds})")
        return
    ok, shown = True, []
    for (_, _, shots), (_, _, margin) in zip(tokens[0::2], tokens[1::2]):
        expected = float(f"{(10 / float(margin)) ** 2:.2g}")
        ok &= abs(shots - expected) < 1e-6 * expected and f"+{margin}" in t1
        shown.append(f"+{margin} -> {shots:.0f} (expected {expected:.0f})")
    report("T5", ok, "Sec. IV.B: " + "; ".join(shown) + "; every margin also appears in the T_1 paragraph")


# ---------------------------------------------------------------------------------------------- T6
RETIRED = [r"2 s^5 - 12 s^4", r"\sqrt{7 + \sqrt{17}}", r"4 f\sqrt{p(1 - p)}", r"N_1(1 - \gamma) \le \ln 2",
           r"2.6 \times 10^3", r"F_+(\mathbb{I}_4 + |+,-\rangle\langle -,+|", r"2\pi - 2\varphi", "0.0366"]


def check_retired(*sections):
    found = [frag for frag in RETIRED if any(frag in s for s in sections)]
    report("T6", not found, "fragments that were wrong in v1.1.1 are absent" if not found else f"still present: {found}")


def main():
    print("Manuscript text read from manuscript/sections and recomputed" + (f"  [{REPO}]" if len(sys.argv) > 1 else ""))
    sec3, sec4 = flat("03_collective_bounds.tex"), flat("04_waveguide_analog.tex")
    check_plateau(sec3)
    check_cut(sec3)
    check_shots(sec4)
    check_retired(sec3, sec4)
    ok = all(RESULTS)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
