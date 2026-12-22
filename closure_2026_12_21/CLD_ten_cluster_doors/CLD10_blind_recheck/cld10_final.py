#!/usr/bin/env python3
"""CLD10 last step: corrections put into JCF1's own build one at a time and together, both models; patterns; the single change that would pass every row; shifts.json.   python3 -I -B cld10_final.py -> final.json, final.out, shifts.json"""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]; import numpy as np, warnings; warnings.filterwarnings("ignore")
import cld_joint as CJ, cld10_joint as Q; from scipy.stats import chi2; LN = math.log(10); OUT = []; RES = {}; H = (.672, .686); W = Q.word
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
NM = CJ.NAME; I = {k: next(i for i, n in enumerate(NM) if k in n) for k in ("HSC outer", "HSC 0.5", "XXL", "CCCP", "X-COP")}
STAT = np.array([.034 / .0567, 1, 1, 1, .217 / .400, .147 / .236, .093 / .101])      # statistical over used error of the KiDS rows: record's own s_STAT / s_CAL for the outer rows, this lane's bootstrap for the inner one
def jx(h, model="formb", stat=False, inner=0.0, row=None, extra=None, zero=False, **t):
    if model == "formb": r, S, q, st = CJ.rows("canonical", h); T = CJ.terms(q, st, **t)
    else: r, S, T, u = CJ.rival(h, "own"); T = CJ.terms(np.zeros(17), T[10][1], resp=T[7][1], dep=u, **t)
    r, S = r.copy(), S.copy()
    if stat: S[:7, :7] *= np.outer(STAT, STAT)
    S[0, 0] += inner ** 2
    for k, d in (row or {}).items(): r[I[k]] += d[model][H.index(h)]
    for k, e in (extra or {}).items(): S[I[k], I[k]] += e ** 2
    return CJ.evaluate(r, S, T)
XX = {"XXL": dict(formb=(.064, .065), lcdm=(.055, .055))}; XC = {"X-COP": dict(formb=(-.047, -.033), lcdm=(-.027, -.013))}; X5 = {"X-COP": dict(formb=(-.075, -.062), lcdm=(-.073, -.060))}; EX = {"HSC outer": .024, "HSC 0.5": .018, "CCCP": .0275}
CASE = [("JCF1 as it stands", {}), ("KiDS own errors: statistical only", dict(stat=True)), ("  and 0.02 dex for centring and dilution on the inner row", dict(stat=True, inner=.02)), ("low-count eRASS1 gas high by 0.048, eFEDS right (not adopted)", dict(ge=(-.053, .033), de=(.053, .020))), ("GS4's gas scale (45 clusters), eFEDS +0.048", dict(ge=(0., .017))),
        ("XXL's stars from HSC-calibrated masses", dict(row=XX)), ("X-COP with the h scaling every other row has (0.1 to 0.7 R500)", dict(row=XC)), ("X-COP at R500 instead, all 12 clusters (not adopted)", dict(row=X5)), ("HSC scatter and structure, CCCP 0.030", dict(extra=EX)), ("shear size 0.02 (what the surveys state)", dict(tau=(.02, .02))), ("shear size 0.055", dict(tau=(.055, .055)))]
ALL = dict(stat=True, inner=.02, row={**XX, **XC}, extra=EX, tau=(.055, .055)); CASE += [("all supported together", ALL), ("  without the XXL change", dict(ALL, row=XC)), ("  without the X-COP change", dict(ALL, row=XX)), ("  with nothing added to the inner KiDS row", dict(ALL, inner=0.)), ("  with KiDS errors left as they were", dict(ALL, stat=False, inner=0.)), ("  with low-count eRASS1 gas high by 0.048, eFEDS right", dict(ALL, ge=(-.053, .033), de=(.053, .020))), ("  with shear size 0.02", dict(ALL, tau=(.02, .02))), ("  with shear size 0.10", dict(ALL, tau=(.10, .10)))]
P("put into JCF1's own build: form B chi-square h 0.672 / 0.686 (change), p, word | standard cosmology the same"); b = {}
for t, k in CASE:
    s = f"{t:62s}"
    for m in ("formb", "lcdm"):
        a = [jx(h, m, **k) for h in H]; x = [v[0] for v in a]; b.setdefault(m, x); RES[t + "|" + m] = [(v[0], v[2]) for v in a]; s += f" {x[0]:5.2f} / {x[1]:5.2f} ({x[0] - b[m][0]:+.2f} / {x[1] - b[m][1]:+.2f}) p {a[0][2]:.3f} / {a[1][2]:.3f} {W(a[0][2])[:5]}/{W(a[1][2])[:5]} |"
    P(s)
# patterns: one extra free slope in this lane's corrected fit (XXL linear, KiDS statistical + 0.02 inner); columns in dex per unit
A = json.load(open(os.path.join(HERE, "after.json"))); x0 = {n: v for n, v in zip(["KiDS IN-Mall", "KiDS MID-T1", "KiDS MID-T2", "KiDS MID-T3", "KiDS OUT-M1", "KiDS OUT-M2", "KiDS OUT-M3", "HSC outer", "HSC inner", "eFEDS 2e14", "eFEDS 5e13", "XXL", "LoCuSS", "CCCP", "CLASH", "SPT", "X-COP"], CJ.x0)}
z = dict(HSC=.3, KiDS=.22, eFEDS=.35, XXL=.30, LoCuSS=.23, CCCP=.25, CLASH=.38, SPT=.85, **{"X-COP": .065}); xr = {"HSC outer": 2.8, "HSC inner": 1.0, "KiDS IN-Mall": .33, "KiDS MID-T1": .9, "KiDS MID-T2": .9, "KiDS MID-T3": .85, "KiDS OUT-M1": 3.0, "KiDS OUT-M2": 2.5, "KiDS OUT-M3": 2.0, "eFEDS 2e14": 1.6, "eFEDS 5e13": 2.4, "CLASH": .45, "X-COP": .3}
COL = {"survey against pointed": [1. if n.split()[0] in ("HSC", "KiDS", "eFEDS", "XXL") else 0. for n in Q.ROWS], "mass (dex per dex)": [x0[n] for n in Q.ROWS], "redshift (dex per unit z)": [z[n.split()[0]] for n in Q.ROWS], "radius r / R500 (dex per dex)": [math.log10(xr.get(n, 1.0)) for n in Q.ROWS]}
import cld10_bridge as BR; pm = BR.pm; FB = (Q.RG.copy(), Q.RS.copy(), Q.RC.copy())
def cfit(h, model="B", col=None, nocorr=False, new=False, oldresp=False):
    v, C = Q.rows(h, model); ex = Q.ROWS.index("X-COP"); C[ex, ex] = .028 ** 2; Q.RG, Q.RS, Q.RC = FB
    if model == "L" and not oldresp:
        _, SL, TL, _ = CJ.rival(h, "own"); g_, s_ = np.zeros(17), np.zeros(17); g_[pm] = TL[7][1]; s_[pm] = TL[10][1]; Q.RG, Q.RS, Q.RC = g_, s_, 0 * g_
        for q in ("eFEDS 2e14", "eFEDS 5e13"): e = Q.ROWS.index(q); C[e, e] = SL[BR.ORD.index(q), BR.ORD.index(q)]
    if new:
        j = H.index(h); v[ex] += XC["X-COP"]["lcdm" if model == "L" else "formb"][j]; v[Q.ROWS.index("XXL")] = {"B": (.031, .043), "L": v[Q.ROWS.index("XXL")] * np.ones(2)}[model][j]
    elif model == "L": v[Q.ROWS.index("XXL")] -= .055
    k = np.where(Q.K)[0]; d = np.array([1, 1.1, 1.05, 1.2, 1, 1, 1]) ; C[np.ix_(k, k)] *= np.outer(d, d); C[2, 2] += (.02 * LN * v[2]) ** 2
    if nocorr: C[np.ix_(k, k)] = np.diag(np.diag(C[np.ix_(k, k)]))
    C, J, cen, _ = Q.setup(C, dict(Q.DEF, xxl=1.0), model)
    if col is None: return float(Q.fit(v, C, J, cen)[0][0]), 0, 0
    c = np.array(col, float); c = c - c.mean(); q, _, _, th = Q.fit(v, C, np.c_[J, 10 * c, 10 * np.ones(17)], cen); e = []; q0 = float(Q.fit(v, C, np.c_[J, 10 * np.ones(17)], cen)[0][0])
    return float(q[0]), float(10 * th[0, -2]), q0 - float(q[0])
b0 = {(m, h): cfit(h, m)[0] for m in "BL" for h in H}; P(f"this lane's own fit with 0.02 on the inner KiDS row: form B {b0['B', .672]:.2f} / {b0['B', .686]:.2f} (p {chi2.sf(b0['B', .672], 17):.3f} / {chi2.sf(b0['B', .686], 17):.3f}), standard cosmology {b0['L', .672]:.2f} / {b0['L', .686]:.2f} (p {chi2.sf(b0['L', .672], 17):.3f} / {chi2.sf(b0['L', .686], 17):.3f}); KiDS rows' correlations set to zero: {cfit(.672, nocorr=True)[0] - b0['B', .672]:+.2f}"); RES["own"] = {f"{k[0]}|{k[1]}": v for k, v in b0.items()}
for t, k in (("standard cosmology with form B's responses, as in the first number (wrong)", dict(oldresp=True)), ("with XXL's stars and X-COP's h scaling corrected", dict(new=True))): a = {m: [cfit(h, m, **k)[0] for h in H] for m in "BL"}; RES["own, " + t] = a; P(f"   {t}: " + "; ".join(f"{l} {a[m][0]:.2f} / {a[m][1]:.2f}, p {chi2.sf(a[m][0], 17):.3f} / {chi2.sf(a[m][1], 17):.3f}" for m, l in (("B", "form B"), ("L", "standard cosmology"))))
for t, c in COL.items():
    s = f"pattern, {t:30s}"
    for m, l in (("B", "form B"), ("L", "standard cosmology")): a = [cfit(h, m, c) for h in H]; RES[f"pattern {t}|{m}"] = a; s += f" {l}: {a[0][1]:+.2f} / {a[1][1]:+.2f}, chi-square falls by {a[0][2]:.1f} / {a[1][2]:.1f} |"
    P(s)
Q.RG, Q.RS, Q.RC = FB      # form B's own responses again (the last fit above used the rival's)
# one input moved, no offsets fitted: rows outside 2 on their own lensing error
sv = lambda *p: np.array([any(n.startswith(q) for q in p) for n in Q.ROWS], float); GR = {"KiDS shear": -sv("KiDS"), "HSC shear (HSC, eFEDS, XXL)": -sv("HSC", "eFEDS", "XXL"), "both survey shears": -sv("KiDS", "HSC", "eFEDS", "XXL"), "eRASS1 and eFEDS gas": Q.RG * sv("KiDS", "HSC", "eFEDS"), "eFEDS gas": Q.RG * sv("eFEDS"), "all gas": Q.RG, "all stars": Q.RS, "cold share (all rows)": -np.ones(17)}
v, C = Q.rows(.672); own = np.sqrt(np.diag(C)); sc = lambda d, x: np.where(Q.K, (v * 10 ** (d * x) - 1) / own, (v + d * x) / own); g = np.arange(-.6, .6001, .005); P(f"rows outside 2 on their own lensing error with nothing moved (h 0.672): {int((abs(sc(0 * g[0], GR['all gas'])) > 2).sum())}")
for t, x in GR.items(): n = [int((abs(sc(d, x)) > 2).sum()) for d in g]; j = int(np.argmin(np.array(n) + 1e-3 * abs(g))); w = [Q.ROWS[i] for i in np.where(abs(sc(g[j], x)) > 2)[0]]; RES["single " + t] = (float(g[j]), n[j], w); P(f"   {t:30s} raised by {g[j]:+.3f} dex: {n[j]} left outside: {', '.join(w)}")
json.dump({"formb": {NM[I[k]]: {"0.672": [d["formb"][0], EX.get(k, 0.)], "0.686": [d["formb"][1], EX.get(k, 0.)]} for k, d in {**XX, **XC}.items()} | {NM[I[k]]: {"0.672": [0., e], "0.686": [0., e]} for k, e in EX.items()},
           "lcdm": {NM[I[k]]: {"0.672": [d["lcdm"][0], 0.], "0.686": [d["lcdm"][1], 0.]} for k, d in {**XX, **XC}.items()} | {NM[I[k]]: {"0.672": [0., e], "0.686": [0., e]} for k, e in EX.items()}, "terms": {"tau": [.055, .055]}}, open(os.path.join(HERE, "shifts.json"), "w"), indent=1)
json.dump(RES, open(os.path.join(HERE, "final.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "final.out"), "w").write("\n".join(OUT) + "\n")
