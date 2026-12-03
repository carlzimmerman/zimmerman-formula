#!/usr/bin/env python3
"""KFP1 audit: every closed form and number in FORMULAS.md against an exact computation.

CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED.

Run:  python3 -I -B kfp1_audit.py            (expects exit 0)
      python3 -I -B kfp1_audit.py --mutate   (two printed numbers altered, row R2 and the canonical a0; expects exit 1)
Symbolic checks use sympy (exact rationals, symbolic pi). Footing numbers use mpmath at 40 digits.
Each decimal is checked by rounding the exact value to the printed number of significant digits, and the
printed string must appear in FORMULAS.md.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = "--mutate" in sys.argv
TEXT = open(os.path.join(HERE, "FORMULAS.md"), encoding="utf-8").read()

results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")


def zero(expr):
    return sp.simplify(expr) == 0


# ---------------- symbolic part ----------------
k, c, G, rho, L, a, f, lam, t, x, g, M, R, Om = sp.symbols(
    "kappa c G rho L a f lam t x g M R Omega0", positive=True)
pi = sp.pi
s = sp.sqrt(G * rho)
a0 = k * c * s
ell = c / s
Lam = 8 * pi * G * rho / c**2
xi = c**2 / (2 * a0 * ell)

check("S1 c/l = sqrt(G rho)", zero(c / ell - s))
check("S1 a0 = kappa c^2 / l", zero(a0 - k * c**2 / ell))
check("S2 kappa = 1/(2 xi)", zero(xi - 1 / (2 * k)))
check("E1 at kappa = 1/2: xi = 1", zero(xi.subs(k, sp.Rational(1, 2)) - 1))
check("E1 xi = 1 solves only kappa = 1/2", sp.solve(sp.Eq(xi, 1), k) == [sp.Rational(1, 2)])
check("E2 32 pi a0^2/c^4 = 4 kappa^2 Lambda", zero(32 * pi * a0**2 / c**4 - 4 * k**2 * Lam))
check("E2 Lambda = 32 pi a0^2/c^4 solves only kappa = 1/2",
      sp.solve(sp.Eq(Lam, 32 * pi * a0**2 / c**4), k) == [sp.Rational(1, 2)])
check("E3 4 a0^2/c^2 = 4 kappa^2 G rho", zero(4 * a0**2 / c**2 - 4 * k**2 * G * rho))
check("E3 G rho = 4 a0^2/c^2 solves only kappa = 1/2",
      sp.solve(sp.Eq(G * rho, 4 * a0**2 / c**2), k) == [sp.Rational(1, 2)])
check("K1 v^2 = 2 a x", zero((a * t)**2 - 2 * a * (a * t**2 / 2)))
check("K2 c^2 = 2 a L => a = c^2/(2L)", sp.solve(sp.Eq(c**2, 2 * a * L), a) == [c**2 / (2 * L)])
check("K3 gamma = 1 + a x / c^2 for x = (c^2/a)(gamma - 1)", zero(1 + a * ((c**2 / a) * (g - 1)) / c**2 - g))
gam = 1 + (c**2 / (2 * L)) * L / c**2
check("K3 gamma = 3/2", zero(gam - sp.Rational(3, 2)))
check("K3 (v/c)^2 = 5/9", zero(1 - 1 / gam**2 - sp.Rational(5, 9)))
check("K4 G M / R^2 at R = 2GM/c^2 is c^2/(2R)",
      zero((G * M / R**2 - c**2 / (2 * R)).subs(M, R * c**2 / (2 * G))))
check("C1 integral_0^L G rho dr = G rho L", zero(sp.integrate(G * rho * x**2 / x**2, (x, 0, L)) - G * rho * L))
solL = sp.solve(sp.Eq(Om * G * rho * L, c**2 / L), L)
check("C2 L = c / sqrt(Omega0 G rho)", len(solL) == 1 and zero(solL[0] - c / sp.sqrt(Om * G * rho)))
check("P2 Omega0 = 1 gives L = l", zero(solL[0].subs(Om, 1) - ell))
Lfull = solL[0].subs(Om, 4 * pi)
check("C3 full sky L = l/(2 sqrt(pi))", zero(Lfull - ell / (2 * sp.sqrt(pi))))
check("C3 full sky kappa = sqrt(pi)", zero((c**2 / (2 * Lfull)) / (c * s) - sp.sqrt(pi)))
check("T1 premise A gives a0 = c^2/(2 l) = (1/2) c sqrt(G rho)", zero(c**2 / (2 * ell) - a0.subs(k, sp.Rational(1, 2))))
Lg = c / sp.sqrt(lam * G * rho)
check("G1 kappa = f sqrt(lam)", zero((f * c**2 / Lg) / (c * s) - f * sp.sqrt(lam)))
check("R* (1/2) sqrt(lam) = 1/2 only at lam = 1", sp.solve(sp.Eq(sp.sqrt(lam) / 2, sp.Rational(1, 2)), lam) == [1])

ROWS = [  # (id, lam, f, closed form, printed decimal)
    ("R1", 4 * pi, sp.Rational(1, 2), sp.sqrt(pi), "1.7725"),
    ("R2", 8 * pi / 3, sp.Rational(1, 2), sp.sqrt(2 * pi / 3), "1.4472"),
    ("R3", 8 * pi / 3, 1, sp.sqrt(8 * pi / 3), "2.8944"),
    ("R4", 32 / (3 * pi), sp.Rational(1, 2), sp.sqrt(8 / (3 * pi)), "0.9213"),
    ("R5", 1 / pi, sp.Rational(1, 2), 1 / (2 * sp.sqrt(pi)), "0.2821"),
    ("R6", 8 * pi / 3, sp.Rational(1, 2), sp.sqrt(2 * pi / 3), "1.4472"),
    ("R7", 4 * pi / 3, sp.Rational(1, 2), sp.sqrt(pi / 3), "1.0233"),
    ("P2", sp.Integer(1), sp.Rational(1, 2), sp.Rational(1, 2), "0.5000"),
]
if MUTATE:
    ROWS[1] = ("R2", 8 * pi / 3, sp.Rational(1, 2), sp.sqrt(2 * pi / 3), "1.4473")


def sig_ok(value, printed):
    """value rounded to the printed number of significant digits equals the printed decimal."""
    mant = printed.lower().split("e")[0].replace("-", "").replace(".", "").lstrip("0")
    n = max(len(mant), 1)
    return mp.nstr(mp.mpf(value), n, strip_zeros=False) == mp.nstr(mp.mpf(printed), n, strip_zeros=False)


for rid, lv, fv, closed, dec in ROWS:
    kap = fv * sp.sqrt(lv)
    check(f"{rid} kappa = f sqrt(lam) equals closed form", zero(kap - closed))
    check(f"{rid} kappa != 1/2" if rid != "P2" else "P2 kappa = 1/2",
          (sp.simplify(kap - sp.Rational(1, 2)) != 0) if rid != "P2" else zero(kap - sp.Rational(1, 2)))
    check(f"{rid} decimal {dec} (printed in FORMULAS.md)", sig_ok(sp.N(kap, 30), dec) and f"| {dec} |" in TEXT)

# R4 length and R6 sphere
check("R4 c t_ff = c / sqrt((32/(3 pi)) G rho)",
      zero(c * sp.sqrt(3 * pi / (32 * G * rho)) - c / sp.sqrt(32 / (3 * pi) * G * rho)))
solR = sp.solve(sp.Eq(R, 2 * G * (4 * pi / 3) * rho * R**3 / c**2), R)
check("R6 R^2 = (3/(8 pi)) c^2/(G rho)", len(solR) == 1 and zero(solR[0]**2 - sp.Rational(3, 8) / pi * c**2 / (G * rho)))
J = sp.Rational(3, 8) / pi
check("R6 1/(2 sqrt(J)) = sqrt(2 pi/3)", zero(1 / (2 * sp.sqrt(J)) - sp.sqrt(2 * pi / 3)))
check("C3 0.2821 = 1/(2 sqrt(pi))", sig_ok(sp.N(1 / (2 * sp.sqrt(pi)), 30), "0.2821") and "0.2821 l" in TEXT)
check("K3 0.7454 = sqrt(5)/3", sig_ok(sp.N(sp.sqrt(5) / 3, 30), "0.7454") and "0.7454 c" in TEXT)

# ---------------- footing numbers ----------------
mp.mp.dps = 40
C = mp.mpf(299792458)
GG = mp.mpf("6.67430e-11")
PC = mp.mpf("3.0856775814913673e16")
H0 = mp.mpf("67.4") * 1000 / (mp.mpf(10)**6 * PC)
OL = mp.mpf("0.6847")
rc = 3 * H0**2 / (8 * mp.pi * GG)
rL = OL * rc
NUM = []
for name, r, rs, ls, as_ in (("canonical", rL, "5.84245e-27", "4.80088e26", "9.3603e-11"),
                             ("alt", rc, "8.53286e-27", "3.97256e26", "1.1312e-10")):
    l_ = C / mp.sqrt(GG * r)
    a_ = C**2 / (2 * l_)
    NUM += [(f"{name} rho", r, rs), (f"{name} l", l_, ls), (f"{name} a0", a_, as_)]
    check(f"{name} a0 = (1/2) c sqrt(G rho) = c^2/(2 l)", abs(a_ / (C * mp.sqrt(GG * r) / 2) - 1) < mp.mpf("1e-30"))
LamN = 8 * mp.pi * GG * rL / C**2
a_can = C * mp.sqrt(GG * rL) / 2
NUM += [("H0", H0, "2.18429e-18"), ("Lambda", LamN, "1.09043e-52"),
        ("32 pi a0^2/c^4", 32 * mp.pi * a_can**2 / C**4, "1.09043e-52"),
        ("l/(c/H0) canonical", mp.sqrt(8 * mp.pi / (3 * OL)), "3.4979")]
if MUTATE:
    NUM[2] = ("canonical a0", a_can, "9.3604e-11")
for name, v, printed in NUM:
    check(f"{name} = {printed} (printed in FORMULAS.md)", sig_ok(v, printed) and printed in TEXT, mp.nstr(v, 8))
check("l/(c/H0) = l_can * H0 / c", abs(C / mp.sqrt(GG * rL) * H0 / C / mp.sqrt(8 * mp.pi / (3 * OL)) - 1) < mp.mpf("1e-30"))

# ---------------- wording ----------------
TOP = "CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED."
check("wording: CONDITIONAL DERIVATION line at top of FORMULAS.md", TOP in TEXT.split("\n## ")[0])
lean = open(os.path.join(HERE, "KappaHalf.lean"), encoding="utf-8").read()
check("wording: CONDITIONAL DERIVATION line at top of KappaHalf.lean", TOP in lean[:600])
low = TEXT.lower()
bad = ["derived from first principles", "theory closed", "kappa is derived", "kappa = 1/2 is derived"]
check("wording: no claim that kappa is derived", all(p not in low for p in bad))
check("wording: no sorry / axiom declaration in KappaHalf.lean",
      "sorry" not in lean.replace("No `sorry`", "") and "\naxiom " not in lean)

n_fail = sum(1 for _, ok in results if not ok)
print(f"\n{len(results)} checks, {n_fail} failed. {'MUTATE run' if MUTATE else 'normal run'}.")
print("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
sys.exit(1 if n_fail else 0)
