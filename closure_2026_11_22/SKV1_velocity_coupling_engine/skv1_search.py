#!/usr/bin/env python3
"""SKV1 Stage A (FROZEN_CRITERIA.md): velocity-dependent partial coupling chi(u) of the held energy to in-transit dust,
plus optional in-galaxy dust inertia mu(s_h). Gates V-G1, V-G3s, V-G3m, V-G0, V-D. Units G = a0 = M_b = 1.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json, math, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def wp(s): return s / (1 - s)
def wpp(s): return 1 / (1 - s) ** 2
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
B = 0.3
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
# chi families: (name, f(u), f'(u), f''(u), u-dependent?)
CHI = {
 "c1/4": (lambda u: 0.25 + 0 * u, lambda u: 0 * u, lambda u: 0 * u, False),
 "c1/2": (lambda u: 0.5 + 0 * u, lambda u: 0 * u, lambda u: 0 * u, False),
 "c3/4": (lambda u: 0.75 + 0 * u, lambda u: 0 * u, lambda u: 0 * u, False),
 "c1": (lambda u: 1.0 + 0 * u, lambda u: 0 * u, lambda u: 0 * u, False),
 "u/(1+u)": (lambda u: u / (1 + u), lambda u: 1 / (1 + u) ** 2, lambda u: -2 / (1 + u) ** 3, True),
 "u2/(1+u2)": (lambda u: u**2 / (1 + u**2), lambda u: 2 * u / (1 + u**2) ** 2, lambda u: (2 - 6 * u**2) / (1 + u**2) ** 3, True),
 "1-e^-u": (lambda u: 1 - np.exp(-u), lambda u: np.exp(-u), lambda u: -np.exp(-u), True),
 "1-e^-u2": (lambda u: 1 - np.exp(-u**2), lambda u: 2 * u * np.exp(-u**2), lambda u: (2 - 4 * u**2) * np.exp(-u**2), True),
 "tanh": (lambda u: np.tanh(u), lambda u: 1 / np.cosh(u) ** 2, lambda u: -2 * np.tanh(u) / np.cosh(u) ** 2, True),
 "sqrtu/(1+sqrtu)": (lambda u: np.sqrt(u) / (1 + np.sqrt(u)), lambda u: 1 / (2 * np.sqrt(np.maximum(u, 1e-12)) * (1 + np.sqrt(u)) ** 2),
                     lambda u: -(1 + 3 * np.sqrt(u)) / (4 * np.maximum(u, 1e-12) ** 1.5 * (1 + np.sqrt(u)) ** 3), True),
 "min(1,u)": (lambda u: np.minimum(1.0, u), lambda u: (u < 1).astype(float), lambda u: 0 * u, True),
}
CU = (0.25, 0.5, 1.0, 2.0, 4.0)
MU = [("0", None, 0.0)] + [(f, None, m) for f in ("m s_h", "m s_h/(1-s_h)", "m (w''-1)") for m in (0.5, 1, 2, 4, 10, 30, 100)]
def mu_of(form, m, s):
    if form == "0": return 0 * s
    if form == "m s_h": return m * s
    if form == "m s_h/(1-s_h)": return m * s / (1 - s)
    return m * (wpp(s) - 1)
U0 = (0.5, 1.0, 2.0, 4.0)
# G1 grid (SKA1)
YG = np.geomspace(1e-3, 10.0, 41); PAIRS = []
for yy in YG:
    for s_d in np.linspace(0.0, min(3 * yy, 0.3), 8):
        if slaw(yy) - s_d >= 0.02: PAIRS.append((yy, s_d))
PY = np.array([p[0] for p in PAIRS]); PD = np.array([p[1] for p in PAIRS])
def g1(chi):
    # sigma' = s_h + chi s_d obeys w'(sigma') = y' + sigma', y' = y + (1-chi) s_d -> sigma' = s_law(y'); s_h >= 0 needed
    yp = PY + (1 - chi) * PD; sp_ = slaw(yp); s_h = sp_ - chi * PD
    if np.any(s_h <= 0): return False, float("inf")
    g = PY + s_h + PD; dev = float(np.max(np.abs(np.log10(g / (PY + slaw(PY))))))
    return dev <= 0.02, dev
# G3s grid
SH = np.geomspace(1e-3, 0.95, 40)[:, None]; SD = np.concatenate([[0.0], np.geomspace(1e-3, 0.3, 19)])[None, :]
def g3s(c0):
    sig = SH + c0 * SD; ok = sig < 0.999
    k = wpp(np.where(ok, sig, 0.5)) * (1 - c0) ** 2 - wpp(c0 * SD) * c0**2
    full_det = -c0**2 * wpp(np.where(ok, sig, 0.5)) * wpp(c0 * SD)        # SKA1-style full Hessian (reported only)
    return bool(np.all(np.where(ok, k, 0) >= -1e-12)), float(np.min(np.where(ok, k, np.inf))), float(np.min(np.where(ok, full_det, np.inf)))
# halo model
R = np.linspace(0.3, 20.0, 4000); dr = R[1] - R[0]
Y = Mb(R) / R**2; SL = slaw(Y); QL = SL * R**2; rho = np.gradient(QL, R) / (4 * math.pi * R**2); VC2 = Y + SL
SDh = 0.1 * SL
def halo_terms(chi_v):
    s_h = SL - chi_v * SDh; shat = chi_v * SDh
    k = wpp(s_h + shat) * (1 - chi_v) ** 2 - wpp(shat) * chi_v**2
    Psi_dens = wp(s_h + shat) - wp(shat)
    Psi = np.cumsum(Psi_dens[::-1])[::-1] * dr
    return s_h, k, Psi
def grade(cn, cu, mf, m):
    f, f1, f2, udep = CHI[cn]
    G1 = []; dev1 = 0.0
    for u0 in U0:
        ok, dv = g1(float(f(np.array(u0 / cu)))); G1.append(ok); dev1 = max(dev1, dv)
    c0 = float(f(np.array(0.0)))
    G3s, kmin, detmin = g3s(c0)
    Nmax = 0.0
    for u0 in U0:
        chi_v = float(f(np.array(u0 / cu))); s_h, k, Psi = halo_terms(chi_v)
        mu = mu_of(mf, m, s_h); gam = np.sqrt(np.maximum(0.0, -k) * 16 * math.pi**2 * rho / (1 + mu))
        v = np.sqrt(u0 * VC2); Nmax = max(Nmax, float(2 * np.sum(gam / v) * dr))
    uu = np.linspace(0, 10, 200)[:, None]
    _, _, Psi = halo_terms(float(f(np.array(1.0 / cu))))
    mu = mu_of(mf, m, SL)[None, :]
    ghost = 1 + mu - Psi[None, :] * (2 / VC2[None, :] / cu) * (f1(uu) + 2 * uu * f2(uu))
    G0 = bool(np.all(ghost > 0)) if udep else bool(np.all(1 + mu > 0))
    D = bool(np.all(np.sqrt(1 + mu_of(mf, m, SL)) <= 1.25))
    G3m = Nmax <= 1.0
    return dict(chi=cn, c_u=cu if udep else None, mu=mf, m=m, V_G1=all(G1), G1_dev=dev1, V_G3s=G3s, k_rel_min=kmin,
                SKA1_full_det_min=detmin, V_G3m=G3m, efolds=Nmax, V_G0=G0, V_D=D,
                passes=all(G1) and G3s and G3m and G0 and D)
if __name__ == "__main__":
    res = []
    for cn, (f, f1, f2, udep) in CHI.items():
        for cu in (CU if udep else (1.0,)):
            for mf, _, m in MU:
                res.append(grade(cn, cu, mf, m))
    L = []
    def P(s): print(s); L.append(s)
    P(f"SKV1 Stage A: {len(res)} candidates. criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}")
    for g in ("V_G1", "V_G3s", "V_G3m", "V_G0", "V_D"): P(f"  {g}: {sum(r[g] for r in res)} pass")
    P(f"  V_G1 and V_G3m: {sum(r['V_G1'] and r['V_G3m'] for r in res)}; V_G1 and V_G3s: {sum(r['V_G1'] and r['V_G3s'] for r in res)}")
    P("  per chi family (mu = 0): G1 dev (dex) | k_rel min (static) | e-folds per transit (max over u0)")
    for r in res:
        if r["mu"] == "0" and (r["c_u"] in (None, 1.0)):
            P(f"    {r['chi']:>16s} c_u {r['c_u']}: G1 {r['G1_dev']:.3f} {'ok' if r['V_G1'] else 'FAIL'} | k_rel {r['k_rel_min']:+.3f} {'ok' if r['V_G3s'] else 'FAIL'} | N {r['efolds']:.2f} {'ok' if r['V_G3m'] else 'FAIL'} | ghost {'ok' if r['V_G0'] else 'FAIL'}")
    best = sorted([r for r in res if r["V_G1"]], key=lambda r: r["efolds"])[:5]
    for r in best: P(f"  lowest e-folds among law-passers: {r['chi']} c_u {r['c_u']} mu {r['mu']} m {r['m']}: N {r['efolds']:.2f}, ghost {r['V_G0']}, delivery {r['V_D']}")
    ps = [r for r in res if r["passes"]]
    P(f"WORD: {'FOUND (Stage A): ' + str(len(ps)) if ps else 'NO TERM PASSES'}")
    for r in ps[:20]: P(f"  PASS {r}")
    open(os.path.join(HERE, "skv1_search.out"), "w").write("\n".join(L) + "\n")
    json.dump(res, open(os.path.join(HERE, "skv1_search.json"), "w"), indent=1)
