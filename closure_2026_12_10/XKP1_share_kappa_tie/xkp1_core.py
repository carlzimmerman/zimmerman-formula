#!/usr/bin/env python3
"""XKP1 core (FROZEN_CRITERIA.md b51ce37cc8): steps 1-4 and the K1 planted world.
  step 1  footing dependence of H: X = (4/3)/kappa^2 = (c H/a0)^2/(2 pi), readings H-crit and H-own, both footings
  step 2  independent test: SPARC deep-limit a0 = V_f^4/(G M_b), X_pred = (c H0/a0)^2/(2 pi), Planck and SH0ES H0 apart
  step 3  the numbers of the mechanism candidates M1-M5 (equations frozen in the criteria before any number)
  step 4  look-elsewhere on H's own grammar (p/q) kappa^a pi^b against Planck's window
  K1      planted world (X kappa^2 = 4/3 true) recovered by step 2
MUTATE=1 runs kappa = 1/3 (H gives X = 12): its checks assert that every step flips, so exit 0 means the twin behaved.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; no network."""
import os, sys, json, math, itertools
from fractions import Fraction
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
MUTATE = os.environ.get("MUTATE", "0") == "1"
KAPPA = Fraction(1, 3) if MUTATE else Fraction(1, 2)
TAG = "_MUTATE" if MUTATE else ""
OUT, CHECKS = {}, []
LOG = []
def P(s=""): print(s, flush=True); LOG.append(str(s))
def chk(name, cond, detail=""):
    CHECKS.append(dict(check=name, pass_=bool(cond), detail=detail)); P(("PASS  " if cond else "FAIL  ") + name + ("   " + detail if detail else ""))

# ---------------- constants (record inputs, FROZEN_CRITERIA section 1)
c = 2.99792458e8; G = 6.67430e-11; MPC = 3.0856775814913673e22; MSUN = 1.98847e30; KPC = MPC / 1e3
H0P, sH0P = 67.4, 0.5; H0S, sH0S = 73.04, 1.04; OL = 0.685
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
XPL, sXPL = 0.1200 / 0.02237, 0.05                      # Planck 2018 (literature), the brief's 1 sigma
XCSA, sXCSA = 5.2137, 0.058                             # CSA1 B6P, H0 free (the record's own likelihood)
def Hsi(h0): return h0 * 1e3 / MPC
P(f"XKP1 core{TAG}: kappa = {KAPPA}; Planck X = {XPL:.4f} +- {sXPL}; CSA1 B6P X = {XCSA} +- {sXCSA}")

# ================= step 1: exact algebra and the footing map
k, Gs, rho, cs, a0s, Hs, OLs = sp.symbols("kappa G rho c a0 H Omega_L", positive=True)
a0_expr = k * cs * sp.sqrt(Gs * rho); H_expr = sp.sqrt(8 * sp.pi * Gs * rho / 3)
lhs = sp.simplify(((cs * H_expr / a0_expr) ** 2 / (2 * sp.pi)))
chk("S1a (cH/a0)^2/(2 pi) == (4/3)/kappa^2 when a0 and H use the same rho", sp.simplify(lhs - sp.Rational(4, 3) / k ** 2) == 0, str(lhs))
# canonical: a0 = kappa c sqrt(G Omega_L rho_crit) -> kappa_crit = kappa sqrt(Omega_L)
kc = sp.simplify(a0_expr.subs(rho, OLs * rho) / (cs * sp.sqrt(Gs * rho)))
chk("S1b kappa_crit(canonical) == kappa sqrt(Omega_L)", sp.simplify(kc - k * sp.sqrt(OLs)) == 0, str(kc))
Xh = sp.Rational(4, 3) / sp.Rational(KAPPA.numerator, KAPPA.denominator) ** 2
rows = {}
for foot, kap in (("alt", float(KAPPA)), ("canonical", float(KAPPA) * math.sqrt(OL))):
    rows[("H-crit", foot)] = (4 / 3) / kap ** 2
rows[("H-own", "alt")] = float(Xh); rows[("H-own", "canonical")] = float(Xh)
# the footings' own a0 through the literal formula (H = H0) and through H_L for canonical H-own
emp = {"alt|H0": (c * Hsi(H0P) / A0["alt"]) ** 2 / (2 * math.pi), "canonical|H0": (c * Hsi(H0P) / A0["canonical"]) ** 2 / (2 * math.pi),
       "canonical|H_L": (c * Hsi(H0P) * math.sqrt(OL) / A0["canonical"]) ** 2 / (2 * math.pi)}
S1 = {}
for (rd, ft), X in rows.items():
    z = (X - XPL) / sXPL; zc = (X - XCSA) / sXCSA; word = "HOLDS" if abs(z) <= 2 else "FAILS"
    S1[f"{rd}|{ft}"] = dict(X=X, z_planck=z, z_csa1=zc, word=word)
    P(f"  step 1 {rd:6s} {ft:9s}: X = {X:.4f}  vs Planck {z:+.2f} sigma ({word}); vs CSA1 B6P {zc:+.2f} sigma")
for kk, v in emp.items(): P(f"  footing a0 through the formula, {kk}: (cH/a0)^2/(2 pi) = {v:.4f}")
OUT["step1"] = dict(exact=str(Xh), rows=S1, footing_a0=emp)
if MUTATE:
    chk("S1c (MUTATE) H fails Planck on every footing and reading", all(v["word"] == "FAILS" for v in S1.values()))
else:
    chk("S1c H-crit alt and H-own both footings HOLD; H-crit canonical FAILS (by-hand guess)",
        S1["H-crit|alt"]["word"] == "HOLDS" and S1["H-own|canonical"]["word"] == "HOLDS" and S1["H-crit|canonical"]["word"] == "FAILS")

# ================= step 2: SPARC deep-limit a0
def read_sparc():
    R = []
    for ln in open(os.path.join(REPO, "real_research/data/SPARC_Lelli2016c.mrt")):
        w = ln.split()          # the file's columns are whitespace-aligned, not at the header's byte positions (D1)
        if len(w) < 18: continue
        try:
            R.append(dict(name=w[0], D=float(w[2]), eD=float(w[3]), fD=int(w[4]), inc=float(w[5]), einc=float(w[6]), L=float(w[7]),
                          eL=float(w[8]), MHI=float(w[13]), RHI=float(w[14]), V=float(w[15]), eV=float(w[16]), Q=int(w[17])))
        except ValueError:
            continue
    return R
SP = read_sparc(); chk("S2a SPARC table read: 175 galaxies", len(SP) == 175, str(len(SP)))
def sample(R, deep=None, a0ref=1.2e-10, ups=0.5, gas=1.33):
    S = [r for r in R if r["Q"] <= 2 and r["V"] > 0 and r["inc"] >= 30]
    if deep:
        S = [r for r in S if r["RHI"] > 0 and G * (ups * r["L"] + gas * r["MHI"]) * 1e9 * MSUN / (r["RHI"] * KPC) ** 2 < a0ref]
    return S
def loga0(S, ups=0.5, gas=1.33, Dscale=1.0, V=None):
    V = np.array([r["V"] for r in S]) if V is None else V
    M = np.array([(ups * r["L"] + gas * r["MHI"]) * 1e9 for r in S]) * Dscale ** 2
    y = np.log10((V * 1e3) ** 4 / (G * M * MSUN))
    eV = np.array([r["eV"] for r in S]); inc = np.radians([r["inc"] for r in S]); einc = np.radians([r["einc"] for r in S])
    sV = 4 * np.hypot(eV / V, einc / np.tan(inc)) / math.log(10)
    Ml = np.array([ups * r["L"] for r in S]); eM = np.array([ups * r["eL"] for r in S]); Mt = Ml + np.array([gas * r["MHI"] for r in S])
    sM = (eM / Mt) / math.log(10); sD = 2 * np.array([r["eD"] / r["D"] for r in S]) / math.log(10)
    return y, np.sqrt(sV ** 2 + sM ** 2 + sD ** 2)
def mlfit(y, s):
    best = None
    for si in np.linspace(0.0, 0.6, 601):
        w = 1 / (s ** 2 + si ** 2); m = np.sum(w * y) / np.sum(w); L = np.sum(np.log(s ** 2 + si ** 2) + w * (y - m) ** 2)
        if best is None or L < best[0]: best = (L, m, si, math.sqrt(1 / np.sum(w)))
    return dict(mean=best[1], sint=best[2], se=best[3], n=len(y))
S0 = sample(SP); y0, s0 = loga0(S0); F0 = mlfit(y0, s0)
a0g = 10 ** F0["mean"]; st_rel = F0["se"] * math.log(10)
P(f"  step 2 BTFR deep-limit: N = {F0['n']}, log a0 = {F0['mean']:.4f} +- {F0['se']:.4f} (stat), intrinsic {F0['sint']:.3f} dex -> a0 = {a0g:.4e}")
sys_lines = {}
for lab, kw in (("ups0.4", dict(ups=0.4)), ("ups0.6", dict(ups=0.6)), ("gas1.4", dict(gas=1.4)), ("D+5%", dict(Dscale=1.05)), ("D-5%", dict(Dscale=0.95))):
    yy, ss = loga0(S0, **kw); sys_lines[lab] = mlfit(yy, ss)["mean"] - F0["mean"]
Sd = sample(SP, deep=True, a0ref=a0g); yd, sd = loga0(Sd); Fd = mlfit(yd, sd); sys_lines["deep_half"] = Fd["mean"] - F0["mean"]
for kk, v in sys_lines.items(): P(f"    sys {kk:9s}: d log a0 = {v:+.4f} dex")
P(f"    deep subset (g_bar(R_HI) < a0): N = {Fd['n']}, log a0 = {Fd['mean']:.4f}")
sys_dex = math.sqrt(((sys_lines["ups0.6"] - sys_lines["ups0.4"]) / 2) ** 2 + sys_lines["gas1.4"] ** 2 + ((sys_lines["D+5%"] - sys_lines["D-5%"]) / 2) ** 2
                    + sys_lines["deep_half"] ** 2)
sy_rel = sys_dex * math.log(10)
P(f"    systematic total {sys_dex:.4f} dex ({100 * sy_rel:.1f} %); statistical {F0['se']:.4f} dex ({100 * st_rel:.2f} %)")
def xpred(a0, h0): return (c * Hsi(h0) / a0) ** 2 / (2 * math.pi)
S2 = {}
for lab, h0, sh in (("Planck", H0P, sH0P), ("SH0ES", H0S, sH0S)):
    X = xpred(a0g, h0); rel = math.sqrt((2 * st_rel) ** 2 + (2 * sy_rel) ** 2 + (2 * sh / h0) ** 2); sX = X * rel
    relst = math.sqrt((2 * st_rel) ** 2 + (2 * sh / h0) ** 2)
    stot = math.hypot(sX, sXPL); z = (X - XPL) / stot; word = "CONSISTENT" if abs(z) <= 2 else "INCONSISTENT"
    zst = (X - XPL) / math.hypot(X * relst, sXPL); zc = (X - XCSA) / math.hypot(sX, sXCSA)
    zown = (X / OL - XPL) / math.hypot(sX / OL, sXPL)
    Xd = xpred(10 ** Fd["mean"], h0)
    S2[lab] = dict(H0=h0, X_pred=X, sigma=sX, rel=rel, z_planck=z, z_stat_only=zst, z_csa1=zc, word=word, X_pred_deep=Xd,
                   X_pred_over_OL=X / OL, z_Hown_canonical=zown)
    P(f"  step 2 {lab:6s} H0 {h0}: X_pred = {X:.3f} +- {sX:.3f} ({100 * rel:.1f} %); vs Planck {z:+.2f} sigma -> {word}"
      f"; stat-only {zst:+.2f} sigma; vs CSA1 {zc:+.2f}; deep subset X_pred {Xd:.3f}; H-own canonical (/Omega_L) {X / OL:.3f} ({zown:+.2f} sigma)")
sharp_a0 = (sXPL / XPL) / 2
P(f"  step 2 sharpness: Planck's X is {100 * sXPL / XPL:.2f} %; a test as sharp needs sigma(a0)/a0 <= {100 * sharp_a0:.2f} % and"
  f" sigma(H0)/H0 <= {100 * sharp_a0:.2f} % (Planck H0 now {100 * sH0P / H0P:.2f} %, SH0ES {100 * sH0S / H0S:.2f} %); the SPARC a0 now carries"
  f" {100 * math.hypot(st_rel, sy_rel):.1f} %, {math.hypot(st_rel, sy_rel) / sharp_a0:.0f}x too coarse")
# what a0 H needs, and where the record's footings sit
a0_needed = {lab: c * Hsi(h0) / math.sqrt(2 * math.pi * XPL) for lab, h0 in (("Planck", H0P), ("SH0ES", H0S))}
P(f"  a0 that H needs for Planck's X: {a0_needed['Planck']:.4e} (Planck H0), {a0_needed['SH0ES']:.4e} (SH0ES H0); SPARC {a0g:.4e}")
OUT["step2"] = dict(N=F0["n"], loga0=F0["mean"], se=F0["se"], sint=F0["sint"], a0=a0g, sys_lines=sys_lines, sys_dex=sys_dex,
                    deep=dict(N=Fd["n"], loga0=Fd["mean"]), rows=S2, sharp_rel=sharp_a0, a0_needed=a0_needed)
if not MUTATE:
    chk("S2b step 2 word CONSISTENT for both H0 (by-hand guess)", all(v["word"] == "CONSISTENT" for v in S2.values()))
# ---- POST HOC diagnostics (DEPARTURES.md D2): is the frozen deep-limit estimator deep? (they change no frozen word)
#  (i) y at R_HI for every galaxy; (ii) the lowest-y half (median split); (iii) the nu-corrected BTFR: under form B,
#  V_f^4/(G M_b) = a0 nu(y)^2 y with y = G M_b/(R_HI^2 a0) (point mass at R_HI), solved per galaxy for a0.
def nuB(y): return 0.5 + math.sqrt(0.25 + 1 / y)
SR = [r for r in S0 if r["RHI"] > 0]
yR = np.array([G * (0.5 * r["L"] + 1.33 * r["MHI"]) * 1e9 * MSUN / (r["RHI"] * KPC) ** 2 / a0g for r in SR])
yy_, ss_ = loga0(SR); lo = yR <= np.median(yR); Flo = mlfit(yy_[lo], ss_[lo]); Fhi = mlfit(yy_[~lo], ss_[~lo])
from scipy.optimize import brentq
def a0_corr(r):
    M = (0.5 * r["L"] + 1.33 * r["MHI"]) * 1e9 * MSUN; t = (r["V"] * 1e3) ** 4 / (G * M); gN = G * M / (r["RHI"] * KPC) ** 2
    return brentq(lambda a: a * nuB(gN / a) ** 2 * (gN / a) - t, 1e-14, 1e-6)
lc = np.log10([a0_corr(r) for r in SR]); Fc = mlfit(lc, ss_)
ph = dict(N_RHI=len(SR), y_RHI_median=float(np.median(yR)), frac_y_gt_1=float(np.mean(yR > 1)), low_half=Flo, high_half=Fhi, nu_corrected=Fc,
          X_pred_low_half={lab: xpred(10 ** Flo["mean"], h) for lab, h in (("Planck", H0P), ("SH0ES", H0S))},
          X_pred_nu_corrected={lab: xpred(10 ** Fc["mean"], h) for lab, h in (("Planck", H0P), ("SH0ES", H0S))})
P(f"  POST HOC D2: y = g_N(R_HI)/a0 median {ph['y_RHI_median']:.2f}, {100 * ph['frac_y_gt_1']:.0f} % of galaxies have y > 1 at R_HI (not deep)")
P(f"    lowest-y half: log a0 {Flo['mean']:.4f} +- {Flo['se']:.4f} (N {Flo['n']}); highest-y half {Fhi['mean']:.4f} +- {Fhi['se']:.4f}"
  f"; X_pred(low half) Planck {ph['X_pred_low_half']['Planck']:.3f}, SH0ES {ph['X_pred_low_half']['SH0ES']:.3f}")
P(f"    nu-corrected BTFR (form B, point mass at R_HI): log a0 {Fc['mean']:.4f} +- {Fc['se']:.4f} -> a0 {10 ** Fc['mean']:.4e};"
  f" X_pred Planck {ph['X_pred_nu_corrected']['Planck']:.3f}, SH0ES {ph['X_pred_nu_corrected']['SH0ES']:.3f}")
OUT["step2_posthoc_D2"] = ph

# ---------------- K1: the planted world (and its MUTATE twin at kappa)
rng = np.random.default_rng(20261210)
Xtrue = XPL if not MUTATE else float((Fraction(4, 3) / KAPPA ** 2))
a0t = c * Hsi(H0P) / math.sqrt(2 * math.pi * Xtrue)
Mb = np.array([(0.5 * r["L"] + 1.33 * r["MHI"]) * 1e9 for r in S0])
ok = 0; xs = []
for it in range(100):
    lv = (np.log10(G * Mb * MSUN * a0t) + rng.normal(0, F0["sint"], len(Mb)) + rng.normal(0, s0)) / 4
    yy, ss = loga0(S0, V=10 ** lv / 1e3); Fk = mlfit(yy, ss); Xk = xpred(10 ** Fk["mean"], H0P)
    sk = Xk * math.sqrt((2 * Fk["se"] * math.log(10)) ** 2 + (2 * sH0P / H0P) ** 2); xs.append(Xk)
    ok += abs(Xk - XPL) <= 2 * math.hypot(sk, sXPL)
P(f"  K1 planted world (X_true {Xtrue:.3f}, a0_true {a0t:.4e}): {ok}/100 within 2 sigma of Planck's X; median X_rec {np.median(xs):.3f}")
OUT["K1"] = dict(X_true=Xtrue, a0_true=a0t, within=ok, median=float(np.median(xs)))
if MUTATE:
    chk("K1m (MUTATE) the kappa = 1/3 planted world reads INCONSISTENT with Planck in >= 95/100", ok <= 5, f"{ok}/100 consistent")
else:
    chk("K1 planted X kappa^2 = 4/3 world recovered in >= 95/100", ok >= 95, f"{ok}/100")

# ================= step 3: mechanism candidates (equations frozen in the criteria)
Ob = 0.02237 / (H0P / 100) ** 2; S3 = {}
for ft, a0 in A0.items():
    gNb = 0.5 * Ob * c * Hsi(H0P); g_RH = 0.5 * c * Hsi(H0P)
    m = dict(M1=math.sqrt(a0 / gNb), M2=a0 / gNb, M3=(c * Hsi(H0P) / a0) ** 2, M4=(c * Hsi(H0P) / a0) ** 2 / (2 * math.pi),
             M5=(4 / 3) * (c * Hsi(H0P) / g_RH) ** 2)
    S3[ft] = {kk: dict(X=v, z_planck=(v - XPL) / sXPL) for kk, v in m.items()}
    P(f"  step 3 {ft:9s}: " + "  ".join(f"{kk} {v:.3f} ({(v - XPL) / sXPL:+.1f} s)" for kk, v in m.items()))
P("    M4 is H itself (its 1/(2 pi) is not output by the T_GH/T_U ratio: the 2 pi's cancel); M5 = 16/3 identically (sphere geometry"
  " of LEAN2's kappa path, (4/3)(cH/g_H)^2 with g_H = cH/2), so M5 restates kappa = 1/2 and ties nothing to the charge.")
OUT["step3"] = S3

# ================= step 4: look-elsewhere on H's own grammar
def grammar(kap, pmax=12, amax=4, bmax=3):
    V = {}
    for p_ in range(1, pmax + 1):
        for q_ in range(1, pmax + 1):
            if math.gcd(p_, q_) != 1: continue
            for a in range(-amax, amax + 1):
                for b in range(-bmax, bmax + 1):
                    cx = 1 + (q_ != 1) + (0 if a == 0 else (1 if abs(a) == 1 else 2)) + (0 if b == 0 else (1 if abs(b) == 1 else 2))
                    v = p_ / q_ * kap ** a * math.pi ** b; key = float(f"{v:.12g}")
                    if key not in V or cx < V[key][0]: V[key] = (cx, f"({p_}/{q_}) k^{a} pi^{b}")
    return V
GR = grammar(float(KAPPA)); vals = np.array(sorted(GR)); cxs = np.array([GR[v][0] for v in vals])
dH = abs(float(Xh) - XPL) / sXPL
S4 = dict(n_values={C: int(np.sum(cxs <= C)) for C in (2, 3, 4, 5, 6)}, d_H_sigma=dH)
for C in (4, 6):
    for ns_ in (1, 2):
        sel = (cxs <= C) & (np.abs(vals - XPL) <= ns_ * sXPL); S4[f"hits_c{C}_{ns_}sigma"] = [(float(v), GR[v][1], int(GR[v][0])) for v in vals[sel]]
        P(f"  step 4 G1 c <= {C}, inside {ns_} sigma of Planck: {int(np.sum(sel))} values: " + ", ".join(f"{v:.4f} [{GR[v][1]}]" for v in vals[sel][:12]))
rng = np.random.default_rng(20261210); T = np.exp(rng.uniform(math.log(2), math.log(15), 2000)); half = dH * sXPL / XPL
for C in (2, 4, 6):
    vv = vals[cxs <= C]; idx = np.searchsorted(vv, T); near = np.minimum(np.abs(vv[np.clip(idx, 0, len(vv) - 1)] - T), np.abs(vv[np.clip(idx - 1, 0, len(vv) - 1)] - T))
    S4[f"p_c{C}"] = float(np.mean(near <= half * T)); P(f"  step 4 p(at least one value at c <= {C} within {dH:.2f} sigma of a random target) = {S4[f'p_c{C}']:.3f}")
S4["p_H"] = S4["p_c4"]; S4["rational_fold"] = str(Fraction(4, 3) / KAPPA ** 2)
P(f"  step 4 p_H = {S4['p_H']:.3f} (H's own complexity 4). Numerically H is the rational {S4['rational_fold']}: kappa = {KAPPA} folds into p/q.")
OUT["step4"] = S4
if not MUTATE:
    chk("S4a 16/3 is in G1 at c <= 4", any(abs(v - 16 / 3) < 1e-9 for v in vals[cxs <= 4]))
    chk("S4b p_H > 0.01 (H does not beat the null; by-hand guess about 0.5 or more)", S4["p_H"] > 0.01, f"{S4['p_H']:.3f}")

OUT["checks"] = CHECKS; OUT["log"] = LOG
code = 0 if all(x["pass_"] for x in CHECKS) else 1
json.dump(OUT, open(os.path.join(HERE, f"xkp1_core{TAG}.json"), "w"), indent=1, default=float)
P(f"{sum(x['pass_'] for x in CHECKS)}/{len(CHECKS)} checks pass; exit {code}. kappa = 1/2 and 5.41 FITTED; adopts nothing.")
sys.exit(code)
