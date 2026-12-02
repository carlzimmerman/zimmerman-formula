#!/usr/bin/env python3
"""ARA2 -- independent second calculation in SI of every number the paper uses (FROZEN_CRITERIA section 3).

The Gaia DR4 wide-binary fit carried NO registered label when this was written; it is not used here.
Every value below is computed by a route different from the first calculation (ara2_derive.py, q2_aqual_new.py):
  V1 a0: c^2 sqrt(Lambda/32 pi) and c H0 / sqrt(32 pi / 3), mpmath, from H0 and Omega_Lambda, against ara2_derive.json;
  V2 kernel: numerical inversion of x = y nu(y) in the variable y (scipy brentq), against the closed form used there;
  V3 1 + J'(Y) = mu: J built by quadrature in the variable s (not t), centred differences;
  V4 the vacuum-energy constant C = F(inf) by mpmath quadrature in s;
  V5 the planetary tail: leading asymptotics log10(e^-sqrt(x)) against the high-precision values;
  V6 Q2: the record's own AQUAL solver (qwen_claude_field_theory/theory_2026/aqual_solver_2026.py, the code behind f24),
     an independent code, at the prereg fields, against q2_aqual_new.json within 3 %;
  V7 Q2 in QUMOND by two integrals (integration by parts; divergence form); each must reproduce the record's f23 value
     0.2748 at eta = 2.479 canonical within 3 % and sit below the AQUAL value (the record: AQUAL is 24-30 % above);
  V8 the GW bound recomputed.
Writes ara2_verify_si.json; exit 0 iff every comparison passes.
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
mp.mp.dps = 40
R, OUT = [], {}


def cmp(label, ok, detail=""):
    R.append({"label": label, "pass": bool(ok), "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}   {detail}", flush=True)


D = json.load(open(os.path.join(HERE, "ara2_derive.json")))["facts"]
Q = json.load(open(os.path.join(HERE, "q2_aqual_new.json")))
print("ARA2 ara2_verify_si.py -- independent second calculations; the DR4 wide-binary fit carried no registered label.")

# V1 a0 by the Lambda route and the Hubble route
c = mp.mpf(299792458); G = mp.mpf("6.67430e-11"); Mpc = mp.mpf("3.0856775814913673e22")
H0 = mp.mpf("67.4e3") / Mpc; OL = mp.mpf("0.6847")
Lam = 3 * OL * H0 ** 2 / c ** 2
a0c = c ** 2 * mp.sqrt(Lam / (32 * mp.pi))
a0a = c * H0 / mp.sqrt(32 * mp.pi / 3)
OUT.update(a0_canonical=float(a0c), a0_alt=float(a0a), Lambda=float(Lam))
cmp("V1 a0 canonical = c^2 sqrt(Lambda/32 pi) agrees with (1/2) c sqrt(G rho_DE)", abs(float(a0c) / D["a0_canonical"] - 1) < 1e-10,
    f"{float(a0c):.6e} m/s^2")
cmp("V1 a0 alt = c H0 / sqrt(32 pi/3) agrees with (1/2) c sqrt(G rho_crit)", abs(float(a0a) / D["a0_alt"] - 1) < 1e-10,
    f"{float(a0a):.6e} m/s^2")
cmp("V1 the record's rounded footings 9.3603e-11 / 1.1312e-10 m/s^2", abs(float(a0c) - 9.3603e-11) < 5e-15 and abs(float(a0a) - 1.1312e-10) < 5e-15)


# V2 kernel by inversion in y
def nu(y):
    return 1.0 / (-math.expm1(-math.sqrt(y)))


def mu_by_y(x):
    y = brentq(lambda yy: yy * nu(yy) - x, 1e-300 if x < 1e-6 else 1e-12 * x, max(x, 1e-300) * 1.0000001 + 1e-300,
               xtol=1e-300, rtol=1e-15, maxiter=500)
    return y / x


def mu_closed(x):          # the closed form's inverse by bisection in mu (another route than ara2_derive's t)
    lo, hi = 1e-300, 1 - 1e-16
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if math.log1p(-m) ** 2 / m < x:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


worst = 0
for x in np.logspace(-6, 3, 50):
    worst = max(worst, abs(mu_by_y(x) / mu_closed(x) - 1))
cmp("V2 mu from inverting x = y nu(y) equals mu from x(mu) = [ln(1-mu)]^2/mu (50 points, 1e-6..1e3)", worst < 1e-9, f"max rel {worst:.1e}")


# V3, V4: J by quadrature in s, finite differences; C by mpmath
def mu_s(s):
    return mu_closed(s) if s < 3000 else 1.0


def F_s(u):
    return quad(lambda s: (1 - mu_s(s)) * s, 0, u, limit=500, epsabs=1e-13)[0]


err = 0
for u in (0.1, 0.7, 2.0, 5.0):
    h = 1e-3 * u
    dJ = -2 * (F_s(u + h) - F_s(u - h)) / ((u + h) ** 2 - (u - h) ** 2)
    err = max(err, abs(1 + dJ - mu_s(u)))
cmp("V3 J by s-quadrature: 1 + J'(Y) = mu(sqrt(Y)/a) (a = 1)", err < 1e-6, f"max error {err:.1e}")
Cm = quad(lambda s: (1 - mu_s(s)) * s, 0, 3000, limit=2000, epsabs=1e-12)[0]
OUT["C_Finf"] = Cm
cmp("V4 C = Int_0^inf (1 - mu) s ds by s-quadrature agrees with the t-parametrisation", abs(Cm / D["C_Finf"] - 1) < 1e-6,
    f"{Cm:.6f} vs {D['C_Finf']:.6f}; Lambda_in/Lambda = 1 - C/16pi = {1 - Cm/(16*math.pi):.4f}")

# V5 the planetary tail by leading asymptotics: (g - g_N)/g_N ~ exp(-sqrt(x_N))
ok5, det = True, []
for k, v in D.items():
    if k.startswith("tail_log10_"):
        name = k[len("tail_log10_"):]
        xN = D["gN_over_a0_" + name]
        asym = -math.sqrt(xN) / math.log(10)
        det.append(f"{name}: {v:.1f} vs {asym:.1f}")
        ok5 &= abs(v - asym) < 0.5
cmp("V5 log10 of the tail equals -sqrt(g_N/a0)/ln 10 to 0.5 at every planet and footing", ok5, "; ".join(det[:2]) + "; ...")

# V6 the record's AQUAL solver at the prereg fields
sys.path.insert(0, os.path.join(ROOT, "qwen_claude_field_theory", "theory_2026"))
import aqual_solver_2026 as AS   # noqa: E402

xs_t = np.logspace(-14, 8, 6001)
mus_t = np.array([mu_closed(x) if x < 3000 else 1.0 for x in xs_t])


def mu_tab(x):
    x = np.asarray(x, float)
    return np.where(x > 1e8, 1.0, np.exp(np.interp(np.log(np.clip(x, 1e-14, 1e8)), np.log(xs_t), np.log(mus_t))))


GM = 6.67430e-11 * 1.98892e30
rows6, ok6 = [], True
t0 = time.time()
native = []
for r in Q["rows"]:
    Gn = AS.Grid(1e-4, 1e4, 320, 96)                     # the record solver's own default grid (information)
    un, _, _, _ = AS.solve(Gn, mu_tab, r["eta"])
    qn = abs(2 * AS.multipoles(Gn, un, r["eta"])[2])
    native.append(qn)
    Gd = AS.Grid(1e-4, 1e4, 640, 192)                    # refined grid: DEPARTURES.md D2 (resolution study)
    u, phi, it, du = AS.solve(Gd, mu_tab, r["eta"])
    _, _, c2 = AS.multipoles(Gd, u, r["eta"])
    q = abs(2 * c2)
    rel = q / abs(r["qzz"]) - 1
    Q2 = 1.5 * q * r["a0"] ** 1.5 / math.sqrt(GM)
    rows6.append({"footing": r["footing"], "g_ext": r["g_ext"], "eta": r["eta"], "qzz_record_solver": q,
                  "qzz_record_solver_native_grid": qn,
                  "qzz_new_solver": abs(r["qzz"]), "rel": rel, "Q2_record_solver": Q2, "over_park": Q2 / 5.2e-27})
    ok6 &= abs(rel) < 0.03
    print(f"    {r['footing']:9s} g_ext {r['g_ext']:.3e}  eta {r['eta']:.4f}: record solver |q_zz| {q:.4f} (native grid {qn:.4f})  new {abs(r['qzz']):.4f}"
          f"  ({100*rel:+.2f} %)  |Q2| {Q2:.3e} = {Q2/5.2e-27:.2f}x Park", flush=True)
OUT["Q2_record_solver"] = rows6
cmp("V6 the record's AQUAL solver (refined grid 640 x 192) reproduces the new solver's |q_zz| within 3 % at all six (footing, field) points", ok6,
    f"{time.time()-t0:.0f} s")


# V7 QUMOND two ways
def dnu_dy(y):
    s = np.sqrt(y)
    e = np.exp(-s)
    return -e / (2 * s * (1 - e) ** 2)


def nu_v(y):
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def qumond(eta, nr=6000, nc=600, form="ibp"):
    ye = eta * mu_closed(eta)                       # Newtonian external field, from eta = nu(ye) ye
    r = np.logspace(-3, 4, nr)
    cg, wg = np.polynomial.legendre.leggauss(nc)
    Rm, Cm_ = np.meshgrid(r, cg, indexing="ij")
    g2 = 1 / Rm ** 4 - 2 * ye * Cm_ / Rm ** 2 + ye ** 2
    y = np.sqrt(g2)
    P2 = 0.5 * (3 * Cm_ ** 2 - 1)
    if form == "ibp":
        integ = (nu_v(y) - 1) * ((-1 / Rm ** 2 + ye * Cm_) * P2 - ye * Cm_ * (1 - Cm_ ** 2)) / Rm ** 2
        f = 3 * integ
    else:
        xg = -1 / Rm + ye * Rm * Cm_
        gTg = -g2 / Rm ** 3 + 3 * xg ** 2 / Rm ** 5
        divV = dnu_dy(y) * gTg / y
        f = divV * P2 / Rm
    inner = (f * wg[None, :]).sum(1)
    return np.trapz(inner * r, np.log(r))


q_ibp = qumond(2.479, form="ibp")
q_div = qumond(2.479, form="div")
q_ibp_h = qumond(2.479, nr=3000, nc=300, form="ibp")
OUT["qumond_eta2479"] = {"ibp": q_ibp, "div": q_div, "ibp_half": q_ibp_h}
cmp("V7 QUMOND by parts reproduces the record's f23 value 0.2748 (canonical, eta = 2.479) within 3 %", abs(abs(q_ibp) / 0.2748 - 1) < 0.03,
    f"{abs(q_ibp):.4f}; half resolution {abs(q_ibp_h):.4f}")
cmp("V7 the divergence-form integral agrees with the by-parts integral within 2 %", abs(q_div / q_ibp - 1) < 0.02,
    f"{abs(q_div):.4f} vs {abs(q_ibp):.4f}")
okq, dq = True, []
for r in Q["rows"]:
    qq = abs(qumond(r["eta"], form="ibp"))
    ratio = abs(r["qzz"]) / qq
    dq.append({"footing": r["footing"], "g_ext": r["g_ext"], "qumond": qq, "aqual_over_qumond": ratio})
    okq &= 1.0 < ratio < 1.45
OUT["qumond_rows"] = dq
cmp("V7 AQUAL sits above QUMOND at every point (the record: 24-30 %)", okq,
    ", ".join(f"{d['aqual_over_qumond']:.3f}" for d in dq))

# V8 GW bound
amax = 10 * max(float(a0c), float(a0a)) / float(c) ** 2
k = 2 * math.pi * 100 / float(c)
OUT["cT_bound"] = 2 * amax ** 2 / (2 * k ** 2)
cmp("V8 the tensor phase-speed bound recomputed", abs(OUT["cT_bound"] / D["cT_mass_term_bound"] - 1) < 1e-9, f"{OUT['cT_bound']:.2e}")

json.dump({"results": R, "values": OUT}, open(os.path.join(HERE, "ara2_verify_si.json"), "w"), indent=1)
allok = all(x["pass"] for x in R)
print("\nRESULT:", "every independent check PASS" if allok else f"{sum(not x['pass'] for x in R)} FAIL")
sys.exit(0 if allok else 1)
