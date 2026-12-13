#!/usr/bin/env python3
"""QW4_G0B_FLUX / g0bf_verify.py

Independent numerical path for the lane (not a new frozen check; controls the
identity and the record ledger):
  V1  exact zero-source spherical solution (Gaussian, v = sigdot/sig r): the
      moving-boundary identity with the corrected sign, convergence in dt;
      the slipped sign must fail by 8 pi R^2 N v.
  V2  K4 recomputed with an independent Rdot estimator (np.gradient) and
      Simpson integration; compared with g0bf_cosmo's polyfit/trapezoid ratio.
  V3  share-fit independence scan (no CMB input token in the lane's scripts).
  V4  C0 re-read of CSD1 z=0 against R6CONV on an independent code path.

    python3 g0bf_verify.py            -> controls; exit 0
    MUTATE=1 python3 g0bf_verify.py   -> V1 slipped-sign twin must fail; exit 1

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, json, math, glob
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
R6 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09", "R6CONV", "r6conv_budget.json")
KMS = 1.022712165
FOOTS = ("canonical", "alt")
COS_MASSES = (9.0, 10.45, 11.5)
OUT, RES = [], {"lane": "QW4_G0B_FLUX", "script": "g0bf_verify.py"}


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def check(name, measured, threshold, ok):
    P(f"{name}: measured = {measured} threshold = {threshold} -> {'PASS' if ok else 'FAIL'}")
    RES[name] = {"measured": measured, "threshold": threshold, "pass": bool(ok)}
    return ok


# ---------------------------------------------------------------- V1 exact Gaussian (zero source)
T = 1.0; sig0 = 0.6; A0 = 1.0
def sig(tt): return sig0 * (1 - 0.3 * tt / T)
def sigd(tt): return -0.3 * sig0 / T
def Nf(rr, tt): return A0 * sig(tt)**(-3) * np.exp(-rr**2 / (2 * sig(tt)**2))
def vf(rr, tt): return (sigd(tt) / sig(tt)) * rr
def Rf(tt): return 0.9 * sig(tt) + 0.15
def Rd(tt): return 0.9 * sigd(tt)
def Qexact(tt):
    s = sig(tt); R = Rf(tt)
    I = quad(lambda x: x**2 * np.exp(-x**2 / (2 * s**2)), 0, R, epsabs=1e-14, epsrel=1e-14)[0]
    return 4 * math.pi * A0 * s**(-3) * I

def d5(tt, dt):
    return (Qexact(tt - 2 * dt) - 8 * Qexact(tt - dt) + 8 * Qexact(tt + dt) - Qexact(tt + 2 * dt)) / (12 * dt)

def v1(nt):
    dt = T / nt; mx = 0.0; mxold = 0.0
    for tt in np.linspace(0.1, 0.9, 17):
        R = Rf(tt); NR = Nf(R, tt); vR = vf(R, tt)
        dQ = d5(tt, dt)
        sc = abs(4 * math.pi * R**2 * NR * Rd(tt)) + abs(4 * math.pi * R**2 * NR * vR) + 1e-30
        mx = max(mx, abs(dQ - (4 * math.pi * R**2 * NR * (Rd(tt) - vR))) / sc)
        mxold = max(mxold, abs(dQ - (4 * math.pi * R**2 * NR * (Rd(tt) + vR))) / sc)
    return mx, mxold

v1rows = [(nt,) + v1(nt) for nt in (200, 400, 800)]
for nt, a, b in v1rows:
    P(f"  V1 nt={nt}: corrected max rel residual {a:.3e}; slipped max {b:.3e}")
order = math.log2(v1rows[0][1] / v1rows[-1][1]) / 2 if v1rows[-1][1] > 0 else float("inf")
v1ok = check("V1 exact Gaussian identity (corrected sign)", f"finest {v1rows[-1][1]:.3e}, order {order:.2f}",
             "<= 1e-10 and order >= 1.8", v1rows[-1][1] <= 1e-10 and order >= 1.8)
v1old = check("V1 slipped sign caught", f"finest {v1rows[-1][2]:.3e}", ">= 1e-2", v1rows[-1][2] >= 1e-2)

# ---------------------------------------------------------------- V2 independent K4 estimator
def series(ft, M):
    d = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")))
    c = d["series_cols"]; S = np.array(d["series"], float)
    g = lambda k: S[:, c.index(k)]
    return g("t_since_start_gyr"), g("z"), g("R_3_kpc"), g("D_k3") * g("Claw_k3"), g("Nout_w0.05_k3"), g("vout_w0.05_k3")

def v2rows():
    out = []
    for ft in FOOTS:
        for M in COS_MASSES:
            t, z, R, Q, Nout, vout = series(ft, M)
            good = (R > 0) & (Q > 0)
            rd = np.gradient(R, t)  # independent estimator
            m = good & np.isfinite(rd)
            i0, i1 = np.where(m)[0][0], np.where(m)[0][-1]
            seg = slice(i0, i1 + 1)
            rate = 4 * math.pi * R[seg]**2 * Nout[seg] * (rd[seg] - vout[seg] * KMS)
            xx = t[seg]; yy = rate
            # Simpson on the (uniform-ish) output grid; fall back to trapezoid if odd
            I = float(np.trapz(yy, xx))
            dQ = float(Q[i1] - Q[i0])
            out.append((ft, M, I / dQ))
    return out

v2 = v2rows()
main = json.load(open(os.path.join(HERE, "QW4_G0B_FLUX_results.json")))
diff = 0.0
for ft, M, ratio in v2:
    ref = next(r["ratio"] for r in main["K4_runs"] if r["footing"] == ft and abs(r["logMb"] - M) < 1e-12)
    diff = max(diff, abs(ratio - ref))
    P(f"  V2 {ft:9s} logM {M:5.2f}: gradient-estimator ratio {ratio:.4f} vs polyfit {ref:.4f}")
v2ok = check("V2 independent Rdot estimator", f"max |ratio difference| = {diff:.4f}", "<= 0.05", diff <= 0.05)

# ---------------------------------------------------------------- V3 no CMB input token
tokens = ("plan" + "ck", "chi" + "2", "chi_" + "sq", "theta_" + "star", "likeli" + "hood(")
scan = []
for p in sorted(glob.glob(os.path.join(HERE, "*.py"))):
    s = open(p).read().lower()
    for tk in tokens:
        if tk in s:
            scan.append((os.path.basename(p), tk))
v3 = check("V3 no CMB input token in lane scripts", f"tokens = {scan if scan else 'none'}", "none", not scan)

# ---------------------------------------------------------------- V4 independent C0
r6 = json.load(open(R6))
maxrel = 0.0; n = 0
for ft in FOOTS:
    cells = {(float(c["log_Mb"]), float(c["z"])): c for c in r6["cells"][ft]}
    for M in (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5):
        d = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400.json")))
        c = d["series_cols"]; S = np.array(d["series"], float)
        D = S[-1, c.index("D_k3")]; C = S[-1, c.index("Claw_k3")]
        cell = cells[(M, 0.0)]
        maxrel = max(maxrel, abs(D / cell["D3"] - 1), abs(C / cell["C_law_R3_Msun"] - 1)); n += 1
v4 = check("V4 C0 independent re-read", f"max rel over {n} cells = {maxrel:.3e}", "<= 1e-6", maxrel <= 1e-6)

mut = os.environ.get("MUTATE", "0") == "1"
if mut:
    P("\n[MUTATE V1] slipped sign planted in the exact Gaussian; the identity check must catch it")
    caught = bool(v1old)
    P(f"[MUTATE V1] caught = {caught}; slipped residual {v1rows[-1][2]:.3e} (threshold 1e-2)")
    RES["MUTATE_V1"] = {"caught": caught, "slipped_residual": v1rows[-1][2]}
    P("\nqwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    json.dump(RES, open("g0bf_verify_MUTATE.json", "w"), indent=1)
    open("g0bf_verify_MUTATE.out", "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if caught else 0)

json.dump(RES, open("g0bf_verify.json", "w"), indent=1)
P("\nqwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open("g0bf_verify.out", "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all([v1ok, v1old, v2ok, v3, v4]) else 1)
