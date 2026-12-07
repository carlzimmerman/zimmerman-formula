#!/usr/bin/env python3
"""A0ZB4: is A0ZB3's level gap pressure support, baryon-mass calibration, or a0 itself?  Criteria: A0ZB4_CRITERIA.md (frozen,
committed alone before any number).  kappa = 1/2 FITTED.  Adopts nothing.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 a0zb4.py        (MUTATE=1: model B made degenerate with A; P2 must then fail)
"""
import os, sys, json, math, io, contextlib
sys.dont_write_bytecode = True
_mut = os.environ.pop("MUTATE", None)
import numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG236_musedark_referee"))
sys.path.insert(0, os.path.join(REPO, "sonnet55_push", "puzzle_32pi", "agents", "Z1_causal_horizon_a0z"))
with contextlib.redirect_stdout(io.StringIO()):
    import CFG236_common as c
    from zcommon import lcdm_native
MUT = (_mut or "").strip() == "1"
TAG = "a0zb4" + ("_MUTATE" if MUT else "")
LINES, CHECKS = [], []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LINES.append(s)


def check(name, detail, ok):
    CHECKS.append(dict(name=name, detail=detail, ok=bool(ok))); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")


NB = 10000; CONV = c.CONV
A0F = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nu_std = lambda y: 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(np.asarray(y, float), 1e-300))
c.KERN["STD"] = nu_std
OL = 0.6847; OMA = 1 - OL; W0, WA = -0.752, -0.86
E_ = lambda z: np.sqrt(OMA * (1 + np.asarray(z, float)) ** 3 + OL)
rde = lambda z: (1 + np.asarray(z, float)) ** (3 * (1 + W0 + WA)) * np.exp(-3 * WA * (1 - 1 / (1 + np.asarray(z, float))))
PRX = lambda z: np.array([lcdm_native(float(v)) for v in np.atleast_1d(z)])
BR = {}
for f, A in A0F.items():
    BR[f"F_{f}"] = (lambda A: lambda z: A * np.ones_like(np.asarray(z, float)))(A)
    BR[f"D_{f}"] = (lambda A: lambda z: A * np.sqrt(rde(z)))(A)
    BR[f"E_{f}"] = (lambda A: lambda z: A * E_(z))(A)
    BR[f"P_{f}"] = (lambda A: lambda z: A * PRX(z))(A)
BR["III"] = lambda z: 1e-10 * (1 + 1.59 * np.asarray(z, float))
ORDER = ["F_canonical", "F_alt", "D_canonical", "D_alt", "E_canonical", "E_alt", "III", "P_canonical", "P_alt"]


# ---------------------------------------------------------------- statistics
def ts(z, y): return c.theil_sen(np.asarray(z, float), np.asarray(y, float))


def boot_slope(xv, yv, seed, nb=NB):
    d = np.isfinite(yv) & np.isfinite(xv)
    B = np.random.default_rng(seed).integers(0, len(xv), size=(nb, len(xv)))
    bs = np.empty(nb)
    for k in range(nb):
        i = B[k]; i = i[d[i]]
        bs[k] = ts(xv[i], yv[i]) if len(i) > 2 else np.nan
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return ts(xv[d], yv[d]), float(lo), float(hi)


def boot_median(r, seed, nb=NB):
    d = np.isfinite(r)
    B = np.random.default_rng(seed).integers(0, len(r), size=(nb, len(r)))
    m = np.nanmedian(np.where(d[B], r[B], np.nan), axis=1)
    lo, hi = np.nanpercentile(m, [2.5, 97.5])
    return float(np.median(r[d])), float(lo), float(hi)


def resid_r(gobs, gb, a0i): return np.log10(gobs / (gb * nu_std(gb / a0i)))


def s_level(gobs, gb, a0i):
    f = lambda t: float(np.nanmedian(resid_r(gobs, gb, a0i * 10 ** t)))
    lo, hi = -4.0, 4.0
    if f(lo) < 0 or f(hi) > 0: return None
    for _ in range(70):
        m = 0.5 * (lo + hi); lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    return 0.5 * (lo + hi)


def modelB(x, d):
    if MUT:
        return -d * np.ones_like(x)                 # MUTATE: degenerate with A (constant)
    return np.log10((x - 1) / (x * 10 ** d - 1))


def shape_test(x, R):
    m = np.isfinite(R) & (x > 1.05); x, R = x[m], R[m]; n = len(R)
    if n < 5: return None
    cA = float(np.mean(R)); rssA = float(np.sum((R - cA) ** 2))
    dlo = -math.log10(x.min()) + 1e-9
    fB = lambda d: float(np.sum((R - modelB(x, d)) ** 2))
    rb = minimize_scalar(fB, bounds=(dlo, 3.0), method="bounded", options=dict(xatol=1e-10))
    fJ = lambda d: float(np.sum((R - modelB(x, d) - np.mean(R - modelB(x, d))) ** 2))
    rj = minimize_scalar(fJ, bounds=(dlo, 3.0), method="bounded", options=dict(xatol=1e-10))
    dAIC = n * math.log(rssA / rb.fun)
    word = "MASS CALIBRATION PREFERRED" if dAIC >= 4 else ("FLAT A0 OFFSET PREFERRED" if dAIC <= -4 else "NOT SEPARATED")
    aic = lambda rss, k: n * math.log(rss / n) + 2 * k
    return dict(n=n, c=cA, delta=float(rb.x), dAIC=dAIC, word=word, joint_delta=float(rj.x),
                joint_c=float(np.mean(R - modelB(x, rj.x))), AIC_A=aic(rssA, 1), AIC_B=aic(rb.fun, 1), AIC_AB=aic(rj.fun, 2))


# ---------------------------------------------------------------- data (A0ZB3 primary)
T = c.load_numeric(); idx, cnt = c.sample(T); C = c.get_cols(T, idx)
z = C["z"]; N = len(z)
dat = c.load_dat(T, idx)
vrot = dat["v1"] / np.sin(np.radians(C["incl"])); sig = dat["s1"]
kAD = 0.92 * 1.678 * sig ** 2 / vrot ** 2; fAD = 1 + kAD
G_bD = c.gperp_reading(dat["v1"], C["Re"], C["incl"], "b", sig1=sig, drift="D1")
o = c.routes(C, dict(mode="R199", gperp=G_bD, kernel="STD"))
gobs, gb = o["gobs"], o["gb_ii"]; q = gb / gobs; x = 1 / q
fH2 = o["mu"] / (1 + o["mu"])
P(__doc__.split("Run:")[0].strip())
P(f"S {N}; f_AD median {np.median(fAD):.3f} (16-84 {np.percentile(fAD, 16):.2f}-{np.percentile(fAD, 84):.2f}); v/sigma median "
  f"{np.median(vrot / sig):.2f}; x > 1.05 in {int((x > 1.05).sum())}, x < 1 in {int((x < 1).sum())}; f_H2 median {np.median(fH2):.3f}")
if MUT: P("MUTATE=1: model B replaced by a constant (degenerate with A); P2 must FAIL")

P("\nKNOWN-ANSWER CONTROLS")
J3 = json.load(open(os.path.join(REPO, "closure_2026_12_07", "A0ZB3_a0z_on_halo_free_baryons", "a0zb3.json")))["primary"]
la = np.log10(o["a0_ii"] * CONV); b3 = ts(z[np.isfinite(la)], la[np.isfinite(la)])
meds = {n: float(np.median(resid_r(gobs, gb, BR[n](z) / CONV))) for n in ORDER}
dev = max(abs(meds[n] - J3["br"][n]["level"]) for n in ORDER)
check("K1 A0ZB3 primary reproduced", f"b_ii {b3:+.6f} (rec {J3['b']:+.6f}); max |median r - rec| {dev:.1e}",
      abs(b3 - J3["b"]) < 1e-6 and dev < 1e-6)
a0e = gobs * (x - 1); m = x > 1.05
k2 = float(np.nanmax(np.abs(a0e[m] / o["a0_ii"][m] - 1)))
check("K2 a0_emp = g_obs (x - 1) equals A0ZB3's implied a0", f"max rel {k2:.1e} over {int(m.sum())}", k2 < 1e-9)
xs = np.array([1.1, 1.5, 3.0, 10.0]); g0 = xs.copy(); gb0 = np.ones(4); h = 1e-6
A0 = lambda g, b: g * (g / b - 1)
dv = (np.log(A0(g0 * math.exp(h), gb0)) - np.log(A0(g0 * math.exp(-h), gb0))) / (2 * h)
dm = (np.log(A0(g0, gb0 * math.exp(h))) - np.log(A0(g0, gb0 * math.exp(-h)))) / (2 * h)
q0 = 1 / xs; dr = (np.log(A0(g0 * math.exp(h), q0 * g0 * math.exp(h))) - np.log(A0(g0 * math.exp(-h), q0 * g0 * math.exp(-h)))) / (2 * h)
e1 = np.max(np.abs(dv / (2 + 1 / (xs - 1)) - 1)); e2 = np.max(np.abs(dm / -(1 + 1 / (xs - 1)) - 1)); e3 = np.max(np.abs(dr - 1))
check("K3 levers: fixed g_b 2 + 1/(x-1) and -(1 + 1/(x-1)); R199 velocity lever 1", f"rel errs {e1:.1e}, {e2:.1e}, {e3:.1e}",
      max(e1, e2, e3) < 1e-5)
ctl_ok = all(ch["ok"] for ch in CHECKS)


# ---------------------------------------------------------------- planted worlds (F_can, primary geometry)
P("\nPLANTED WORLDS (F_canonical, 200 noisy realisations each; seed 47)")
okq = q < 1
a0c = A0F["canonical"] / CONV


def world(kind, sq, sg, rng):
    a0t = a0c * (0.70 if kind == "P3" else 1.0)
    qt = q[okq]
    yst = c.invert(1 / qt, nu_std); gbt = a0t * yst; got = gbt / qt
    qa = qt * 10 ** (rng.normal(0, sq, qt.size)) * (10 ** 0.08 if kind == "P2" else 1.0)
    ga = got * 10 ** rng.normal(0, sg, qt.size)
    if kind == "P1":
        ka = kAD[okq]; ga = ga * (1 + ka) / (1 + 1.3 * ka)
    gba = qa * ga
    return ga, gba, fAD[okq]


def s1b_word(r, f, seed, nb=NB):
    b, lo, hi = boot_slope(np.log10(f), r, seed, nb)
    return ("PRESSURE-DEPENDENT (-)" if hi < 0 else "PRESSURE-DEPENDENT (+)" if lo > 0 else "NO PRESSURE TREND"), b, lo, hi


PL = {}
for sq, sg, lab, nb in ((0.10, 0.10, "sigma 0.10 (gating)", NB), (0.20, 0.20, "sigma 0.20 (stress)", NB)):
    rng = np.random.default_rng(47)
    cntw = {k: {} for k in ("P1", "P2", "P3", "P3_S1b")}
    scat = []
    for it in range(200):
        for kind in ("P1", "P2", "P3"):
            ga, gba, ff = world(kind, sq, sg, rng)
            if kind == "P1":
                w = s1b_word(resid_r(ga, gba, a0c), ff, 1000 + it, nb)[0]
                cntw["P1"][w] = cntw["P1"].get(w, 0) + 1
            else:
                xa = ga / gba; R = np.log10(np.where(xa > 1, ga * (xa - 1), np.nan) / a0c)
                st = shape_test(xa, R)
                cntw[kind][st["word"]] = cntw[kind].get(st["word"], 0) + 1
                if kind == "P3":
                    if it < 50:
                        w = s1b_word(resid_r(ga, gba, a0c), ff, 2000 + it, nb)[0]
                        cntw["P3_S1b"][w] = cntw["P3_S1b"].get(w, 0) + 1
                    Rm = R[np.isfinite(R) & (xa > 1.05)]
                    scat.append(1.4826 * np.median(np.abs(Rm - np.median(Rm))))
    PL[lab] = dict(counts=cntw, planted_R_robust_scatter_median=float(np.median(scat)))
    P(f"  [{lab}] P1 S1b {cntw['P1']}; P2 shape {cntw['P2']}; P3 shape {cntw['P3']}; P3 S1b false-positive check (50) "
      f"{cntw['P3_S1b']}; planted robust scatter of R {np.median(scat):.3f}")
g = PL["sigma 0.10 (gating)"]["counts"]
p1 = g["P1"].get("PRESSURE-DEPENDENT (-)", 0) >= 140 and g["P1"].get("PRESSURE-DEPENDENT (+)", 0) <= 20
p2 = g["P2"].get("MASS CALIBRATION PREFERRED", 0) >= 140 and g["P2"].get("FLAT A0 OFFSET PREFERRED", 0) <= 20
p3 = g["P3"].get("FLAT A0 OFFSET PREFERRED", 0) >= 140 and g["P3"].get("MASS CALIBRATION PREFERRED", 0) <= 20
check("P1 planted AD +30 %: S1b negative in >= 70 %, positive in <= 10 %", str(g["P1"]), p1)
check("P2 planted mass +0.08 dex: MASS CALIBRATION in >= 70 %, FLAT A0 in <= 10 %", str(g["P2"]), p2)
check("P3 planted a0 x 0.70: FLAT A0 in >= 70 %, MASS CALIBRATION in <= 10 %", str(g["P3"]), p3)
S1_T = "" if p1 else " NOT TRUSTED"
S2_T = "" if (p2 and p3) else " NOT TRUSTED"
Rreal = np.log10(np.where(x > 1, a0e, np.nan) / a0c); Rm = Rreal[np.isfinite(Rreal) & (x > 1.05)]
P(f"  real data robust scatter of R (F_can, x > 1.05): {1.4826 * np.median(np.abs(Rm - np.median(Rm))):.3f}")

RES = dict(mutate=MUT, checks=CHECKS, planted=PL, gating=dict(P1=p1, P2=p2, P3=p3))
if not ctl_ok:
    P("\nCONTROLS FAILED: no word is read"); RES["verdict"] = "CONTROLS FAILED"
else:
    thirdsAD = np.array_split(np.argsort(fAD, kind="stable"), 3)
    thirdsH2 = np.array_split(np.argsort(fH2, kind="stable"), 3)
    o2 = c.routes(C, dict(mode="R198", kernel="STD", gobs_fixed=G_bD))
    gT, gbT = o2["gobs"], o2["gb_ii"]; xT = gT / gbT
    out = {}
    P("\nPER BRANCH (primary: reading bD, R199 SED + H2 baryons, nu_std)")
    for j, n in enumerate(ORDER):
        a0i = BR[n](z) / CONV
        r = resid_r(gobs, gb, a0i)
        R = np.log10(np.where(x > 1, a0e, np.nan) / a0i)
        ter = []
        for t in thirdsAD:
            mm, lo, hi = boot_median(r[t], 41)
            ter.append(dict(fAD_median=float(np.median(fAD[t])), vsig_median=float(np.median((vrot / sig)[t])), median_r=mm,
                            ci=[lo, hi], log10_sL=s_level(gobs[t], gb[t], a0i[t])))
        w1, b1, l1, h1 = s1b_word(r, fAD, 42)
        rot_gap = "PRESENT" if (ter[0]["ci"][1] < 0 or ter[0]["ci"][0] > 0) else "ABSENT"
        st = shape_test(x, R); st15 = shape_test(np.where(x > 1.5, x, np.nan), np.where(x > 1.5, R, np.nan))
        RT = np.log10(np.where(xT > 1, gT * (xT - 1), np.nan) / a0i); stT = shape_test(xT, RT)
        yb = gb / a0i; thirdsY = np.array_split(np.argsort(yb, kind="stable"), 3)
        tY = [dict(y_median=float(np.median(yb[t])), median_R=boot_median(R[t], 43), median_r=boot_median(r[t], 43)) for t in thirdsY]
        tH = [dict(fH2_median=float(np.median(fH2[t])), median_r=boot_median(r[t], 44)) for t in thirdsH2]
        sY = boot_slope(np.log10(yb), R, 45); sH = boot_slope(fH2, r, 46)
        press = (w1 != "NO PRESSURE TREND") and rot_gap == "ABSENT" and not S1_T
        mass = st["word"] == "MASS CALIBRATION PREFERRED" and not S2_T
        offs = st["word"] == "FLAT A0 OFFSET PREFERRED" and not S2_T and not press
        ind = [k for k, v in (("PRESSURE", press), ("MASS CALIBRATION", mass), ("A0 OFFSET", offs)) if v]
        overall = "UNDECIDED" if not ind else (ind[0] if len(ind) == 1 else "MIXED: " + " + ".join(ind))
        out[n] = dict(S1a=ter, S1b=dict(word=w1 + S1_T, b=b1, ci=[l1, h1]), rotation_tercile_gap=rot_gap,
                      S2=dict(st, word=st["word"] + S2_T), S2_X15=st15, S2_T=stT, S2b_y=tY, S2b_H2=tH,
                      slope_R_logy=list(sY), slope_r_fH2=list(sH), overall=overall)
        P(f"\n  {n}")
        P("    S1a r by f_AD tercile: " + " | ".join(f"f_AD {t['fAD_median']:.2f} (v/sig {t['vsig_median']:.1f}): {t['median_r']:+.3f} "
          f"[{t['ci'][0]:+.3f}, {t['ci'][1]:+.3f}] s_L {'NR' if t['log10_sL'] is None else format(t['log10_sL'], '+.3f')}" for t in ter))
        P(f"    S1b slope of r on log10 f_AD {b1:+.3f} [{l1:+.3f}, {h1:+.3f}] -> {w1 + S1_T}; rotation-tercile gap {rot_gap}")
        P(f"    S2 shape (x > 1.05, n {st['n']}): c {st['c']:+.3f}, delta {st['delta']:+.3f}, dAIC {st['dAIC']:+.2f} -> {st['word'] + S2_T}; "
          f"joint c {st['joint_c']:+.3f} delta {st['joint_delta']:+.3f} (AIC A {st['AIC_A']:.1f} B {st['AIC_B']:.1f} A+B {st['AIC_AB']:.1f})")
        P(f"    S2 rows: X15 (n {st15['n']}) dAIC {st15['dAIC']:+.2f} {st15['word']}; T thin disc (n {stT['n']}) dAIC {stT['dAIC']:+.2f} {stT['word']}")
        P("    S2b R by y tercile: " + " | ".join(f"y {t['y_median']:.2f}: R {t['median_R'][0]:+.3f} [{t['median_R'][1]:+.3f}, {t['median_R'][2]:+.3f}]" for t in tY)
          + f"; slope R on log y {sY[0]:+.3f} [{sY[1]:+.3f}, {sY[2]:+.3f}]")
        P("    S2b r by f_H2 tercile: " + " | ".join(f"f_H2 {t['fH2_median']:.2f}: {t['median_r'][0]:+.3f} [{t['median_r'][1]:+.3f}, {t['median_r'][2]:+.3f}]" for t in tH)
          + f"; slope r on f_H2 {sH[0]:+.3f} [{sH[1]:+.3f}, {sH[2]:+.3f}]")
        P(f"    OVERALL: {overall}")
    RES["branches"] = out
    P("\nVERDICT TABLE")
    for n in ORDER:
        P(f"  {n:12s} S1b {out[n]['S1b']['word']:26s} rot gap {out[n]['rotation_tercile_gap']:8s} S2 {out[n]['S2']['word']:28s} -> {out[n]['overall']}")
    P("\nStanding grade beside: MUSE-DARK III NON-DIAGNOSTIC (record). Face-value words on one model output per galaxy plus an SED "
      "mass. Adopts nothing.")


def jc(v):
    if isinstance(v, dict): return {str(k): jc(w) for k, w in v.items()}
    if isinstance(v, (list, tuple)): return [jc(w) for w in v]
    if isinstance(v, (float, np.floating)): return None if not np.isfinite(v) else round(float(v), 6)
    if isinstance(v, np.integer): return int(v)
    if isinstance(v, np.bool_): return bool(v)
    return v


open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LINES) + "\n")
json.dump(jc(RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
