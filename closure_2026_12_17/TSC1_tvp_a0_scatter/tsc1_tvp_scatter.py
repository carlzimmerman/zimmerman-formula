#!/usr/bin/env python3
"""TSC1: does the thermal-vector completion (TVP) predict an intrinsic galaxy-to-galaxy a0 scatter?

Frozen criteria: FROZEN_CRITERIA.md (this folder, committed alone before this script).
Readings R-ENS / R-LOC (vector V, scalar-gradient S) / R-DRAW (decoy N=1 limit).
Thermal massless field at T_dS, vacuum subtracted, in units L_T = hbar c/(k_B T_dS) = 2 pi c/H_Lambda:
  xi(r) = (1/(2 pi^2 r)) [ (pi/2) coth(pi r) - 1/(2 r) ]   (from int_0^inf sin(kr)/(e^k-1) dk)
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
KAPPA_TSC1_MUTATE=1: L_T -> 10 kpc (declared mutation).
"""
import json, math, os, sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import special, optimize
np.seterr(all="ignore")   # macOS Accelerate matmul raises spurious FP warnings; finiteness is checked in X2/X4

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MST = os.path.join(ROOT, "closure_2026_11_06", "HC1_hot_fermion_all_gates", "cache_crg", "inputs", "sparc", "SPARC_Lelli2016c.mrt")
MUTATE = os.environ.get("KAPPA_TSC1_MUTATE") == "1"
SIG_MEAS, SIG_ERR, BETA_MEAS, BETA_ERR = 0.176, 0.03, 0.120, 0.035
C_KMS, H0, OL = 299792.458, 67.4, 0.685
H_L = H0 * math.sqrt(OL)
L_T_TVP = 2 * math.pi * C_KMS / H_L                      # Mpc
L_T = 0.010 if MUTATE else L_T_TVP                        # Mpc
MPC_GYR = 3.0857e19 / 2.99792458e5 / 3.15576e16          # light-crossing time of 1 Mpc in Gyr
checks = []
def check(name, ok, msg, reading=""):
    checks.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name} {msg}")
    if reading: print(f"      {reading}")

print("=" * 100); print(f"TSC1 TVP a0 scatter   MUTATE={MUTATE}   L_T = {L_T:.6g} Mpc (TVP value {L_T_TVP:.6g} Mpc)"); print("=" * 100)

# ---- T0: correlator, closed form vs mode integral, series for small r
r = sp.symbols("r", positive=True)
xi_cf = (sp.pi / 2 * sp.coth(sp.pi * r) - 1 / (2 * r)) / (2 * sp.pi ** 2 * r)
ser = sp.series(xi_cf, r, 0, 14).removeO()
xi0 = float(ser.subs(r, 0))
fx = {k: sp.lambdify(r, e, "numpy") for k, e in [("xi", xi_cf), ("d1", sp.diff(xi_cf, r)), ("d2", sp.diff(xi_cf, r, 2))]}
fs = {k: sp.lambdify(r, e, "numpy") for k, e in [("xi", ser), ("d1", sp.diff(ser, r)), ("d2", sp.diff(ser, r, 2))]}
xi_far = (sp.pi / 2 - 1 / (2 * r)) / (2 * sp.pi ** 2 * r)   # coth(pi r) = 1 to < 1e-26 for r > 20 (avoids sinh overflow)
ff = {k: sp.lambdify(r, e, "numpy") for k, e in [("xi", xi_far), ("d1", sp.diff(xi_far, r)), ("d2", sp.diff(xi_far, r, 2))]}
def F(key, x):
    x = np.asarray(x, float); out = np.empty_like(x)
    small = x < 0.05
    out[small] = fs[key](x[small]) if small.any() else 0
    mid = (~small) & (x <= 20); far = x > 20
    if mid.any(): out[mid] = fx[key](x[mid])
    if far.any(): out[far] = ff[key](x[far])
    return out
def mode_integral(x):
    mp.mp.dps = 30
    return float(mp.quadosc(lambda k: mp.sin(k * x) / mp.expm1(k), [0, mp.inf], omega=x) / (2 * mp.pi ** 2 * x))
radii = np.geomspace(0.03, 5.0, 20)
rel = max(abs(mode_integral(x) / float(xi_cf.subs(r, x).evalf(30)) - 1) for x in radii)
rel_ser = max(abs(F("xi", np.array([x]))[0] / float(xi_cf.subs(r, x).evalf(30)) - 1) for x in [0.001, 0.01, 0.03, 0.049])
check("X0", rel < 1e-6 and rel_ser < 1e-6 and abs(xi0 * 12 - 1) < 1e-12, f"xi(r): mode integral vs closed form max rel {rel:.2e} (20 radii); series vs closed form {rel_ser:.2e}; xi(0) = {xi0:.6f} (1/12 = {1/12:.6f})")

# ---- T1: correlation length (V: xi/xi0 = 1/2; S: longitudinal and transverse) and time
CL0 = -float(sp.diff(ser, r, 2).subs(r, 0))
def CL(x): return -F("d2", x)
def CT(x): return -F("d1", x) / np.asarray(x, float)
lV = optimize.brentq(lambda x: F("xi", np.array([x]))[0] / xi0 - 0.5, 1e-4, 50)
lSL = optimize.brentq(lambda x: CL(np.array([x]))[0] / CL0 - 0.5, 1e-4, 50)
lST = optimize.brentq(lambda x: CT(np.array([x]))[0] / CL0 - 0.5, 1e-4, 50)
# unequal-time, same point: (1/2pi^2) int k cos(kt)/(e^k-1) dk; normalise by t=0
def tcorr(t):
    mp.mp.dps = 20
    return float(mp.quad(lambda k: k * mp.cos(k * t) / mp.expm1(k), [0, mp.inf]) / mp.quad(lambda k: k / mp.expm1(k), [0, mp.inf]))
tau = optimize.brentq(lambda t: tcorr(t) - 0.5, 1e-3, 20)
lc_mpc = {"V": lV * L_T, "S_long": lSL * L_T, "S_trans": lST * L_T}
tau_gyr = tau * L_T * MPC_GYR
check("X1", all(v > 0 and math.isfinite(v) for v in lc_mpc.values()) and tau_gyr > 0,
      f"l_c (Mpc): V {lc_mpc['V']:.4g}, S long {lc_mpc['S_long']:.4g}, S trans {lc_mpc['S_trans']:.4g}; tau_c = {tau_gyr:.4g} Gyr (L_T units: {lV:.4f}, {lSL:.4f}, {lST:.4f}; tau {tau:.4f})")

# ---- galaxies (SB2 cut)
gal = []
for l in open(MST).read().splitlines():
    v = l.split()
    if len(v) < 19: continue
    try:
        rec = dict(name=v[0], D=float(v[2]), Inc=float(v[5]), SBeff=float(v[10]), Rdisk=float(v[11]), RHI=float(v[14]), Q=int(v[17]))
    except ValueError:
        continue
    if rec["Q"] != 3 and rec["Inc"] >= 30 and rec["SBeff"] > 0: gal.append(rec)
N = len(gal)
D = np.array([g["D"] for g in gal]); lsb = np.log10([g["SBeff"] for g in gal])
Rg = np.array([g["RHI"] if g["RHI"] > 0 else 5 * g["Rdisk"] for g in gal]) / 1000.0  # Mpc
print(f"galaxies: {N} (SB2 cut Q!=3, Inc>=30); D {D.min():.2f}-{D.max():.1f} Mpc; R_g median {np.median(Rg)*1e3:.1f} kpc")

# ---- X2: zero-separation covariance reproduces sigma^2 delta_ij
rng = np.random.default_rng(1217)
def cov_block(dvec, form):
    d = np.linalg.norm(dvec) / L_T
    if d == 0:
        return np.eye(3) * (xi0 if form == "V" else CL0)
    if form == "V":
        return np.eye(3) * F("xi", np.array([d]))[0]
    rh = dvec / np.linalg.norm(dvec); cl, ct = CL(np.array([d]))[0], CT(np.array([d]))[0]
    return ct * np.eye(3) + (cl - ct) * np.outer(rh, rh)
def full_cov(pos, form):
    n = len(pos); C = np.empty((3 * n, 3 * n))
    for a in range(n):
        for b in range(a, n):
            B = cov_block(pos[a] - pos[b], form); C[3*a:3*a+3, 3*b:3*b+3] = B; C[3*b:3*b+3, 3*a:3*a+3] = B.T
    return C
def sampler(C):
    w, U = np.linalg.eigh(C); w = np.clip(w, 0, None); return U * np.sqrt(w)
z = rng.standard_normal((100000, 3)) @ np.linalg.cholesky(cov_block(np.zeros(3), "S")).T
emp = np.cov(z.T) / CL0
x2 = np.max(np.abs(emp - np.eye(3)))
check("X2", x2 < 0.02, f"zero-separation MC covariance / sigma^2 vs identity: max dev {x2:.4f} (100k draws)")

# ---- T2/T4: R-LOC Monte Carlo
res = {}
for form in ("V", "S"):
    sig, bet = [], []
    for it in range(200):
        u = rng.standard_normal((N, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        pos = D[:, None] * u
        S = sampler(full_cov(pos, form))
        A = (S @ rng.standard_normal(3 * N)).reshape(N, 3)
        la0 = np.log10(np.linalg.norm(A, axis=1))      # a0_g = local RMS of |A| (TVP-3 second moment, coherent over R_g)
        sig.append(np.std(la0)); bet.append(np.polyfit(lsb, la0, 1)[0])
    sig, bet = np.array(sig), np.array(bet)
    res[form] = dict(sigma_med=float(np.median(sig)), sigma_p95=float(np.percentile(sig, 95)),
                     beta_med=float(np.median(bet)), beta_absp95=float(np.percentile(np.abs(bet), 95)))
    print(f"R-LOC {form}: sigma_int median {res[form]['sigma_med']:.3e} dex, p95 {res[form]['sigma_p95']:.3e}; beta median {res[form]['beta_med']:+.2e}, |beta| p95 {res[form]['beta_absp95']:.2e}")
avg_noop = bool(min(lc_mpc.values()) > 100 * Rg.max())
print(f"averaging inside a galaxy is a no-op (min l_c > 100 x max R_g = {100*Rg.max():.3g} Mpc): {avg_noop}")

# ---- T3: R-DRAW exact and MC; N_req and l_req
LN10 = math.log(10)
sd_chi = math.sqrt(special.polygamma(1, 1.5)) / 2 / LN10
sd_chi2 = math.sqrt(special.polygamma(1, 1.5)) / LN10
mcd = np.linalg.norm(np.random.default_rng(7).standard_normal((1000000, 3)), axis=1)
sd_mc = np.std(np.log10(mcd))
check("X3", abs(sd_mc / sd_chi - 1) < 0.01, f"R-DRAW std log10 chi-3 exact {sd_chi:.5f} vs MC {sd_mc:.5f}; std log10 chi-3^2 {sd_chi2:.5f} dex")
Nreq = optimize.brentq(lambda n: math.sqrt(special.polygamma(1, 1.5 * n)) / 2 / LN10 - SIG_MEAS, 0.05, 1e6)
l_req = np.median(Rg) / Nreq ** (1 / 3)
print(f"N_req (independent cells per galaxy for {SIG_MEAS} dex) = {Nreq:.4f}; l_req = {l_req*1e3:.2f} kpc; L_T(TVP)/l_req = {L_T_TVP/l_req:.3e}")

check("X4", all(math.isfinite(v) for f in res.values() for v in f.values()), "sigma_int and beta finite for V and S")

# ---- verdict
p95max = max(res["V"]["sigma_p95"], res["S"]["sigma_p95"])
if p95max < 0.02: word = "TVP-PREDICTS-NO-SCATTER"
elif any(0.10 <= res[f]["sigma_med"] <= 0.30 for f in res): word = "TVP-SCATTER-MATCHES"
else: word = "TVP-SCATTER-INTERMEDIATE"
bword = "BETA-ZERO" if max(res["V"]["beta_absp95"], res["S"]["beta_absp95"]) < 0.02 else "BETA-NONZERO"
check("X5", L_T == L_T_TVP and word in ("TVP-PREDICTS-NO-SCATTER", "TVP-SCATTER-MATCHES", "TVP-SCATTER-INTERMEDIATE"),
      f"verdict {word} / {bword} from the frozen rules at the TVP thermal length (L_T used = TVP value: {L_T == L_T_TVP})")
wording = ("TVP predicts no measurable galaxy-to-galaxy a0 scatter: its field is coherent over " + f"{lc_mpc['V']/1e3:.3g} Gpc, "
           "so every SPARC galaxy samples the same a0. SB2's 0.176 dex and beta = +0.120 +- 0.035 cannot be TVP signal; if real, they are a "
           "problem shared by every constant-a0 law, frozen v3s included, so this test does not separate TVP from frozen v3s. "
           "No gate word moves; frozen v3s kappa = 1/2 FITTED.") if word == "TVP-PREDICTS-NO-SCATTER" else ""
check("X6", word == "TVP-PREDICTS-NO-SCATTER" and "does not separate TVP from frozen v3s" in wording and "No gate word moves" in wording,
      f"wording: {wording or '(no TVP-NO-SCATTER statement: the word is ' + word + ')'}")
print(f"beta tension (shared by every constant-a0 law): {BETA_MEAS/BETA_ERR:.1f} sigma" if bword == "BETA-ZERO" else "")

npass = sum(ok for _, ok in checks)
print("=" * 100); print(f"TSC1: {npass}/{len(checks)} checks PASS   VERDICT {word} / {bword}"); print("=" * 100)
json.dump(dict(mutate=MUTATE, L_T_Mpc=L_T, L_T_TVP_Mpc=L_T_TVP, H_Lambda=H_L, l_c_Mpc=lc_mpc, tau_c_Gyr=tau_gyr, n_gal=N,
               R_LOC=res, averaging_noop=avg_noop, R_DRAW=dict(sd_log10_chi3=sd_chi, sd_log10_chi3sq=sd_chi2, sd_mc=float(sd_mc)),
               N_req=Nreq, l_req_kpc=float(l_req * 1e3), LT_over_lreq=float(L_T_TVP / l_req),
               measured=dict(sigma_int=SIG_MEAS, beta=BETA_MEAS, beta_err=BETA_ERR), verdict=word, beta_word=bword,
               wording=wording, checks=dict(checks)),
          open(os.path.join(HERE, "tsc1_results_MUTATE.json" if MUTATE else "tsc1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
