#!/usr/bin/env python3
"""TCV1: TVP-3 and the one-patch problem. Frozen criteria: FROZEN_CRITERIA.md (committed alone first).

Can coarse-graining over the horizon bring the local a0 to the ensemble second moment (R-CG), or does
exact kappa = 1/2 need a0 read as a quantum/Gibbs expectation (R-QE)?
Thermal massless correlator at T_dS (units L_T = hbar c/(k_B T_dS) = 2 pi c/H_Lambda), as in TSC1:
  xi(r) = (1/(2 pi^2 r)) [ (pi/2) coth(pi r) - 1/(2 r) ],  xi(0) = 1/12.
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
KAPPA_TCV1_MUTATE=1: L_T -> 1 Mpc (declared mutation).
"""
import json, math, os, sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import special, optimize, stats, integrate
np.seterr(all="ignore")   # macOS Accelerate spurious FP warnings; finiteness checked below

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = os.environ.get("KAPPA_TCV1_MUTATE") == "1"
C_KMS, H0, OL, AGE = 299792.458, 67.4, 0.685, 13.8
H_L = H0 * math.sqrt(OL)
R_HOR = C_KMS / H_L                                   # Mpc
L_T_TVP = 2 * math.pi * R_HOR
L_T = 1.0 if MUTATE else L_T_TVP
R_SPARC = 128.0
MPC_GYR = 3.0857e19 / 2.99792458e5 / 3.15576e16
checks = []
def check(name, ok, msg):
    checks.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name} {msg}")

print("=" * 100); print(f"TCV1 one-patch   MUTATE={MUTATE}   L_T = {L_T:.6g} Mpc (TVP {L_T_TVP:.6g}); horizon c/H_Lambda = {R_HOR:.1f} Mpc"); print("=" * 100)

# ---- correlator (TSC1 construction: series r<0.05, closed form to 20, coth=1 beyond)
r = sp.symbols("r", positive=True)
xi_cf = (sp.pi / 2 * sp.coth(sp.pi * r) - 1 / (2 * r)) / (2 * sp.pi ** 2 * r)
ser = sp.series(xi_cf, r, 0, 14).removeO()
xi_far = (sp.pi / 2 - 1 / (2 * r)) / (2 * sp.pi ** 2 * r)
lam = lambda e: {k: sp.lambdify(r, x, "numpy") for k, x in [("xi", e), ("d1", sp.diff(e, r)), ("d2", sp.diff(e, r, 2))]}
fs, fx, ff = lam(ser), lam(xi_cf), lam(xi_far)
def F(key, x):
    x = np.atleast_1d(np.asarray(x, float)); out = np.empty_like(x)
    a, b, c = x < 0.05, (x >= 0.05) & (x <= 20), x > 20
    if a.any(): out[a] = fs[key](x[a])
    if b.any(): out[b] = fx[key](x[b])
    if c.any(): out[c] = ff[key](x[c])
    return out
xi0 = float(ser.subs(r, 0)); CL0 = -float(sp.diff(ser, r, 2).subs(r, 0))
mp.mp.dps = 30
rel = max(abs(float(mp.quadosc(lambda k: mp.sin(k * x) / mp.expm1(k), [0, mp.inf], omega=x) / (2 * mp.pi ** 2 * x)) / float(xi_cf.subs(r, x).evalf(30)) - 1)
          for x in np.geomspace(0.03, 5.0, 20))
check("Y0", rel < 1e-6 and abs(12 * xi0 - 1) < 1e-12, f"correlator mode integral vs closed form max rel {rel:.2e}; xi(0) = {xi0:.12f}")

# ---- C1: cov(|A|^2(0), |A|^2(r)) = 2 sum_ij C_ij^2, unit per-component variance
def covA2(s_mpc, form):
    x = np.asarray(s_mpc, float) / L_T
    if form == "V":
        c = F("xi", x) / xi0; return 6.0 * c ** 2
    xs = np.maximum(x, 1e-12)
    cl = -F("d2", xs) / CL0; ct = -F("d1", xs) / xs / CL0
    return 2.0 * (2 * ct ** 2 + cl ** 2)
grid = np.linspace(0, R_HOR, 2001)
mono = {f: bool(np.all(np.diff(covA2(grid, f)) <= 1e-12)) for f in ("V", "S")}
c0 = {f: float(covA2(np.array([0.0]), f)[0]) for f in ("V", "S")}
check("Y1", all(abs(c0[f] - 6) < 1e-12 for f in c0) and all(mono.values()),
      f"C1 at r=0: V {c0['V']:.12f}, S {c0['S']:.12f} (expect 6); decreasing on [0, horizon]: {mono}")

# ---- C2: ball-mean variance by MC (400k pairs) and by exact separation-pdf quadrature
rng = np.random.default_rng(1218)
def ball(n, R):
    u = rng.standard_normal((n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    return u * (R * rng.random(n) ** (1 / 3))[:, None]
def pdf_sep(s, R):  # separation pdf of two uniform points in a ball of radius R
    q = s / R; return 3 * q ** 2 / R * (1 - 0.75 * q + q ** 3 / 16)
LN10 = math.log(10)
def sd_kappa(neff): return math.sqrt(special.polygamma(1, 1.5 * neff)) / (2 * LN10)
res = {}
for R in (R_HOR, R_SPARC):
    for form in ("V", "S"):
        n = 400000; d = np.linalg.norm(ball(n, R) - ball(n, R), axis=1); cv = covA2(d, form)
        v_mc = float(np.mean(cv) / 9); se = float(np.std(cv) / math.sqrt(n) / 9)
        v_q = integrate.quad(lambda s: pdf_sep(s, R) * covA2(np.array([s]), form)[0] / 9, 0, 2 * R, limit=400, points=[min(L_T, 2 * R) / 2])[0]
        neff = 2 / (3 * v_mc); sdk = sd_kappa(neff); k = 1.5 * neff
        probs = {f"{dd:.2f}": float(stats.gamma.cdf(10 ** (2 * dd), k, scale=1 / k) - stats.gamma.cdf(10 ** (-2 * dd), k, scale=1 / k)) for dd in (0.02, 0.05, 0.10)}
        key = f"{'horizon' if R == R_HOR else 'sparc'}_{form}"
        res[key] = dict(R_Mpc=R, v_mc=v_mc, v_se=se, v_quad=v_q, N_eff=neff, sd_log10_kappa=sdk, P_within=probs)
        print(f"{key:12s} R={R:8.1f} Mpc  v={v_mc:.6f} (+-{se:.1e}; quad {v_q:.6f})  N_eff={neff:.4f}  sd log10 kappa_local={sdk:.4f} dex  P(<0.02/0.05/0.10 dex)={probs['0.02']:.3f}/{probs['0.05']:.3f}/{probs['0.10']:.3f}")

# ---- Y2: R-1 Gamma formula vs direct chi-3 MC
chi = np.linalg.norm(np.random.default_rng(7).standard_normal((1000000, 3)), axis=1)
sd1_mc = float(np.std(np.log10(0.5 * chi / math.sqrt(3)))); sd1 = sd_kappa(1.0)
check("Y2", abs(sd1_mc / sd1 - 1) < 0.01, f"R-1 sd log10 kappa_local: Gamma formula {sd1:.5f} vs MC {sd1_mc:.5f}")
check("Y3", all(math.isfinite(x["N_eff"]) and x["N_eff"] >= 1 - 1e-9 and x["v_se"] / x["v_mc"] < 0.05 for x in res.values()),
      "N_eff finite and >= 1, MC se(v) < 5 %: " + ", ".join(f"{k} N_eff {x['N_eff']:.3f} se {x['v_se']/x['v_mc']:.1%}" for k, x in res.items()))

# ---- C5 / Y4
def tcorr(t):
    mp.mp.dps = 20
    return float(mp.quad(lambda k: k * mp.cos(k * t) / mp.expm1(k), [0, mp.inf]) / mp.quad(lambda k: k / mp.expm1(k), [0, mp.inf]))
tau_gyr = optimize.brentq(lambda t: tcorr(t) - 0.5, 1e-3, 20) * L_T * MPC_GYR
check("Y4", all(0 <= p <= 1 for x in res.values() for p in x["P_within"].values()) and tau_gyr > 0,
      f"probabilities in [0,1]; tau_c = {tau_gyr:.4g} Gyr vs age {AGE} Gyr (time averaging adds cells: {tau_gyr < AGE})")

# ---- I1 (information only): fraction of <|A|^2> in modes with n(k) > 1 (k < ln 2)
fcl = {}
for form, p, tot in (("V", 1, math.pi ** 2 / 6), ("S", 3, math.pi ** 4 / 15)):   # exact totals: Gamma(p+1) zeta(p+1)
    w = lambda k: k ** p / math.expm1(k)
    fcl[form] = integrate.quad(w, 0, math.log(2))[0] / tot
print(f"I1 (ungraded): f_cl = share of <|A|^2> in classical-occupation modes: V {fcl['V']:.4f}, S {fcl['S']:.4f}")

# ---- verdict
sdh = [res["horizon_V"]["sd_log10_kappa"], res["horizon_S"]["sd_log10_kappa"]]
if min(sdh) > 0.05: cg, word = "CG-FAILS-TO-AVERAGE", "TVP3-NEEDS-QUANTUM-EXPECTATION"
elif max(sdh) < 0.01: cg, word = "CG-AVERAGES", "TVP3-COARSE-GRAINING-SUFFICES"
else: cg, word = "CG-PARTIAL", "TVP3-UNDECIDED"
check("Y5", L_T == L_T_TVP, f"verdict {cg} / {word} from the frozen rules at the TVP thermal length (L_T is TVP's: {L_T == L_T_TVP})")
wording = ("The flagship already excludes a classical draw per galaxy (RAR scatter). This lane adds the one-patch exclusion of the "
           f"classical coarse-grained reading: the TVP field is coherent over the whole horizon, so averaging over everything one observer "
           f"can see leaves kappa_local spread by {min(sdh):.3f}-{max(sdh):.3f} dex. kappa = 1/2 exactly then rests on reading a0 as a "
           "quantum (Gibbs-state) expectation value (R-QE), which TVP-3 must name. No gate word moves; frozen v3s kappa = 1/2 FITTED."
           ) if word == "TVP3-NEEDS-QUANTUM-EXPECTATION" else ""
check("Y6", "one-patch exclusion" in wording and "R-QE" in wording and "No gate word moves" in wording,
      f"wording: {wording or '(none: word is ' + word + ')'}")
npass = sum(ok for _, ok in checks)
print("=" * 100); print(f"TCV1: {npass}/{len(checks)} checks PASS   VERDICT {cg} / {word}"); print("=" * 100)
json.dump(dict(mutate=MUTATE, L_T_Mpc=L_T, L_T_TVP_Mpc=L_T_TVP, horizon_Mpc=R_HOR, results=res, sd_R1=sd1, tau_c_Gyr=tau_gyr,
               f_cl_info=fcl, cg_word=cg, verdict=word, wording=wording, checks=dict(checks)),
          open(os.path.join(HERE, "tcv1_results_MUTATE.json" if MUTATE else "tcv1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
