#!/usr/bin/env python3
"""BEO1 Part A: identities of the occupation-number reading (FROZEN_CRITERIA.md, Part A).

    nice -n 17 python3 beo1_identities.py            -> beo1_identities.out / .json
    nice -n 17 python3 beo1_identities.py --mutate   -> beo1_identities_MUTATE.out / .json (twins must FAIL)

Units G = M = a0 = 1 (r_M = 1, sigma^2 = 1). Mathematics only; no data. Adopts nothing."""
import os, sys, json
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
TAG = "beo1_identities_MUTATE" if MUT else "beo1_identities"
L = []; J = {}
def P(s=""):
    print(s, flush=True); L.append(s)

def n(x): return 1 / (mp.exp(x) - 1)
def nuE(y): return 1 / (1 - mp.exp(-mp.sqrt(y)))
def nuL(y): return mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
YS = [mp.mpf(10) ** (-4 + 6 * mp.mpf(i) / 24) for i in range(25)]
RS = [mp.mpf("0.05") * mp.mpf(1000) ** (mp.mpf(i) / 24) for i in range(25)]
TOL = mp.mpf("1e-30")

def check(name, f, pts):
    worst = mp.mpf(0)
    for p in pts:
        a, b = f(p); worst = max(worst, abs(a - b) / max(1, abs(b)))
    ok = worst <= TOL
    J[name] = dict(max_rel_dev=float(worst), pass_=bool(ok))
    P(f"  {name:60s} max rel dev {mp.nstr(worst, 5):>12s}  {'PASS' if ok else 'FAIL'}")
    return ok

P(f"BEO1 Part A identities{' (MUTATION twins: each must FAIL)' if MUT else ''}. 40 digits; y 1e-4..1e2 (25), r 0.05..50 r_M (25).")
res = []
if not MUT:
    res.append(check("I0 nu_L = 1 + n(2 arsinh(sqrt(y)/2))", lambda y: (nuL(y), 1 + n(2 * mp.asinh(mp.sqrt(y) / 2))), YS))
    res.append(check("I0b any nu>1: nu = 1 + n(ln(nu/(nu-1))) (empty form, nu_L)", lambda y: (nuL(y), 1 + n(mp.log(nuL(y) / (nuL(y) - 1)))), YS))
    res.append(check("I1 nu_E = 1 + n(sqrt y)", lambda y: (nuE(y), 1 + n(mp.sqrt(y))), YS))
    res.append(check("I2 nu_E = 1/2 + (1/2) coth(sqrt(y)/2)", lambda y: (nuE(y), mp.mpf(1) / 2 + mp.coth(mp.sqrt(y) / 2) / 2), YS))
    res.append(check("I3 nu_E = sum_k exp(-k sqrt y)", lambda y: (nuE(y), mp.nsum(lambda k: mp.exp(-k * mp.sqrt(y)), [0, mp.inf])), YS))
    res.append(check("I4 M_phantom(<r) = M nu(y) - M = M n(r_M/r)", lambda r: (r * r * (nuE(1 / r ** 2) / r ** 2) - 1, n(1 / r)), RS))
    def I5(r):
        Mph = lambda s: n(1 / s)
        lhs = mp.diff(Mph, r) / (4 * mp.pi * r * r); x = 1 / r; nn = n(x)
        return lhs, nn * (nn + 1) / (4 * mp.pi * r ** 4)
    res.append(check("I5 rho_phantom = M r_M n(n+1)/(4 pi r^4)", I5, RS))
    def I6(r):
        Phi = lambda s: -1 / s - mp.log(1 - mp.exp(-1 / s))
        return mp.diff(Phi, r), (1 / r ** 2) * nuE(1 / r ** 2)
    res.append(check("I6 dPhi/dr = g_N nu, Phi = Phi_N - s2 ln(1 - e^(Phi_N/s2))", I6, RS))
    def sat(p):
        t, z = p; v = 1 + z / (t - z); return (min(v, 1 / (1 - z)), v)   # passes iff v <= 1/(1-z)
    pts = [(mp.exp(mp.sqrt(y)), z) for y in YS for z in (mp.mpf(0), mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("0.999"))] + \
          [((mp.sqrt(y) / 2 + mp.sqrt(1 + y / 4)) ** 2, mp.mpf("0.95")) for y in YS]
    res.append(check("saturation nu_z <= 1/(1-z) (t >= 1)", sat, pts))
    # symbolic
    x = sp.symbols("x", positive=True)
    nuEx = 1 / (1 - sp.exp(-x))
    s1 = sp.simplify(nuEx - (1 + 1 / (sp.exp(x) - 1)))
    s2 = sp.simplify((nuEx - (sp.Rational(1, 2) + sp.coth(x / 2) / 2)).rewrite(sp.exp))
    k = sp.symbols("k", integer=True, nonnegative=True)
    q = sp.symbols("q")
    geo = sp.summation(q ** k, (k, 0, sp.oo))            # Piecewise((1/(1 - q), |q| < 1), ...)
    branch, cond = geo.args[0]
    s3 = sp.simplify(branch.subs(q, sp.exp(-x)) - nuEx)
    P(f"  sympy I3: sum q^k = {branch} for {cond}; q = exp(-x) with x > 0 lies in (0, 1), so this branch applies")
    J["sympy_I1"] = str(s1); J["sympy_I2"] = str(s2); J["sympy_I3"] = str(s3)
    P(f"  sympy I1 difference: {s1};  I2 difference: {s2};  I3 difference: {s3}")
    res.append(s1 == 0 and s2 == 0 and s3 == 0)
    lims = [sp.limit(x ** (2 * kk) * (nuEx - 1), x, sp.oo) for kk in range(1, 7)]
    J["I7_limits_y^k(nu-1)"] = [str(v) for v in lims]
    P(f"  I7 lim y^k (nu_E - 1), k = 1..6: {lims}")
    res.append(all(v == 0 for v in lims))
    ser = sp.series(nuEx, x, 0, 5).removeO()
    want = 1 / x + sp.Rational(1, 2) + x / 12 - x ** 3 / 720
    d8 = sp.simplify(ser - want)
    J["I8_series"] = str(ser); J["I8_diff"] = str(d8)
    P(f"  I8 series nu_E(x = sqrt y): {ser};  minus stated: {d8}")
    res.append(d8 == 0)
    # record's law large-y tail is a power law (for contrast with I7)
    y_ = sp.symbols("y", positive=True)
    tailL = sp.limit(y_ * (sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y_) - 1), y_, sp.oo)
    J["nu_L_tail_lim_y(nu-1)"] = str(tailL)
    P(f"  contrast: lim y (nu_L - 1) = {tailL} (nu_L - 1 ~ 1/y, a power law)")
    word = "IDENTITIES HOLD" if all(res) else "NOT ALL HOLD"
else:
    res.append(check("M-I5 twin n(n-1)", lambda r: (mp.diff(lambda s: n(1 / s), r) / (4 * mp.pi * r * r), n(1 / r) * (n(1 / r) - 1) / (4 * mp.pi * r ** 4)), RS))
    res.append(check("M-I1 twin sqrt -> identity", lambda y: (nuE(y), 1 + n(y)), YS))
    res.append(check("M-I0 twin arsinh(sqrt y)", lambda y: (nuL(y), 1 + n(mp.asinh(mp.sqrt(y)))), YS))
    fails = [not r for r in res]
    devs = [J[k]["max_rel_dev"] for k in J]
    word = "MUTATION BITES (every twin fails)" if all(fails) and min(devs) > 1e-10 else "MUTATION DOES NOT BITE"
J["word"] = word
P(f"WORD: {word}")
P("kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(L) + "\n")
json.dump(J, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
sys.exit(0 if word in ("IDENTITIES HOLD", "MUTATION BITES (every twin fails)") else 1)
