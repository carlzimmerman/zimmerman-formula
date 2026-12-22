#!/usr/bin/env python3
"""CLD10 after opening JCF1: KiDS error anatomy, corrected joint number, what each correction moves, p against the shear size, patterns, the single change that would pass every row.
    python3 -I cld10_after.py -> after.json, after.out"""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]; import numpy as np, warnings; warnings.filterwarnings("ignore")
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): import cld10_read as RD
import cld10_joint as Q, cld10_bridge as BR, cld_joint as CJ; from scipy.stats import chi2; LN = math.log(10); OUT = []; RES = {}
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
p17 = lambda x, n=17: float(chi2.sf(x, n)); H = (.672, .686)
# ---- 1. KiDS own errors: bootstrap, jackknife, pure shape noise, and what JCF1 used, all as sigma(data / prediction) / ln 10
cov = {}; tab = {}
for h, kk in ((.672, RD.K6), (.686, RD.K8)):
    pr = kk["base|m"]; C = np.array(RD.R[h]["kids_cov"]); b = np.sqrt(np.diag(C)); jk = []
    for s, bd in RD.KR.values():
        i = np.where(s & (RD.W[:, 7] > 0))[0]; i = i[np.argsort(RD.z["ra"][i])]; g = np.array_split(i, 30); w = RD.W[:, bd]; n = (w * RD.D[:, bd] * RD.B[bd]).sum(1); d = (w * pr[:, bd] * RD.Kf).sum(1); v = np.array([(n[i].sum() - n[a].sum()) / (d[i].sum() - d[a].sum()) for a in g]); jk.append(math.sqrt(29 / 30 * ((v - v.mean()) ** 2).sum()))
    f = np.maximum(b, jk) / b; cov[h] = C * np.outer(f, f); sh = np.array([math.sqrt((RD.W[:, bd] * s[:, None] * RD.B[bd] ** 2).sum()) / (RD.W[:, bd] * pr[:, bd] * RD.Kf * s[:, None]).sum() for s, bd in RD.KR.values()]); r, S, q, st = CJ.rows("canonical", h); tab[h] = (sh / LN, b / LN, np.array(jk) / LN, np.sqrt(np.diag(S))[:7])
P("KiDS own errors in dex at h 0.672: shape noise / cluster bootstrap / jackknife / used by JCF1"); [P(f"   {n:13s} {tab[.672][0][i]:.3f} / {tab[.672][1][i]:.3f} / {tab[.672][2][i]:.3f} / {tab[.672][3][i]:.3f}   JCF1 over the larger measured one: {tab[.672][3][i] / max(tab[.672][1][i], tab[.672][2][i]):.2f}") for i, n in enumerate(RD.KR)]
X7 = json.load(open(os.path.join(RD.REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY", "x7_analysis_results.json")))["bins"]["terciles|canonical|h0672"]
for t in range(3): o = X7[t]["OUTER"]; P(f"   OUT-M{t+1} in the record (amplitude units): statistical {o['s_STAT']:.3f}; random-half difference {o['A_RR']:+.3f} with noise {o['s_n_RR']:.3f}, adds {o['s_RR_exc']:.3f}; cross shear adds {o['s_x_exc']:.3f}; total {o['s_CAL']:.3f}")
g = np.random.default_rng(3).standard_normal((400000, 2)); P(f"   the recipe on pure noise: adding max(0, x^2 - s^2) raises the variance by {np.maximum(g ** 2 - 1, 0).mean(0)[0]:.2f} s^2 on average for each such term, and never lowers it")
# ---- 2. corrected number: this lane's error model with XXL linear and the larger KiDS error
for h in H: Q.A["R"][str(h)]["kids_cov"] = cov[h].tolist()
FIN = dict(xxl=1.0); r0 = {}
def both(o=None, **k): return [Q.run(h, k.get("model", "B"), dict(FIN, **(o or {})), sims=k.get("sims", 0), use=k.get("use")) for h in H]
def line(t, a, ref=None): d = "" if ref is None else f"  ({a[0]['chi2'] - ref[0]['chi2']:+.2f} / {a[1]['chi2'] - ref[1]['chi2']:+.2f})"; n = a[0]["n"]; P(f"{t:66s} {a[0]['chi2']:6.2f} / {a[1]['chi2']:6.2f} for {n}, p {a[0]['p']:.3f} / {a[1]['p']:.3f}{d}  {Q.word(min(a[0]['p'], a[1]['p']))}"); RES[t] = [dict(chi2=x["chi2"], p=x["p"], n=x["n"], mu=x["mu"], smu=x["smu"]) for x in a]; return a
B0 = line("form B, corrected (own errors measured, XXL linear)", both(sims=20000)); P(f"   simulated p {B0[0]['p_sim']:.3f} / {B0[1]['p_sim']:.3f}; common offset {B0[0]['mu']:+.3f} / {B0[1]['mu']:+.3f} +- {B0[0]['smu']:.3f}"); L0 = line("standard cosmology, same", both(model="L"))
kid = [str(h) for h in H]; sav = {h: Q.A["R"][h]["kids_cov"] for h in kid}
def with_cov(fn):
    for h in H: Q.A["R"][str(h)]["kids_cov"] = fn(h).tolist()
def jc(h): c = np.array(cov[h]); d = np.sqrt(np.diag(c)); f = tab[h][3] * LN / d; return c * np.outer(f, f)
def half(h):   # record's random-half term at half size (the mean of six randoms errs by half the difference of the two halves), outer rows only
    c = np.array(cov[h]).copy(); r = np.array(RD.R[h]["kids"])
    for t in range(3): o = X7[t]["OUTER"]; c[4 + t, 4 + t] += (o["s_RR_exc"] / 2 / o["A"] * r[4 + t]) ** 2
    return c
with_cov(jc); line("  with JCF1's KiDS errors", both(), B0); line("  with JCF1's KiDS errors, standard cosmology", both(model="L"), L0); with_cov(half); BH = line("  KiDS outer rows with half the random-half term", both(), B0); with_cov(lambda h: np.array(cov[h]))
G1 = dict(lowfix=((.017, -.031), (0, 0)));   # centres of JCF1; sizes put in below
line("  JCF1's gas centres (eFEDS +0.031, eRASS1 -0.022), this lane's sizes", both(dict(lowfix=((.017, -.031), (.029, .029)))), B0); line("  low-count eRASS1 gas is the one that is off (-0.048), eFEDS right", both(dict(lowfix=((.048, 0.), (.033, .020)))), B0); line("  GS4's gas scale for every eRASS1 row (0 +- 0.017), eFEDS +0.048 +- 0.033", both(dict(lowfix=((0., -.048), (.017, .033)))), B0)
def row(n, val, o=None, model="B"):   # replace one aperture row
    s = {str(h): dict(Q.T[n][str(h)]) for h in H}
    for j, h in enumerate(H): Q.T[n][str(h)]["L" if model == "B" else "Lc"] = val[j]
    a = both(o, model=model); [Q.T[n].__setitem__(k, v) for k, v in s.items()]; return a
line("  XXL's stars from HSC masses (+0.031 / +0.043)", row("XXL", (.031, .043)), B0); line("  X-COP read at R500 (-0.093 / -0.080)", row("X-COP", (-.093, -.080)), B0); line("  no HSC scatter / structure term", both(dict(extra=(1e-6, 1e-6, 0))), B0); line("  CCCP 0.012, no shared clusters", both(dict(own=dict(LoCuSS=.017, CCCP=.012, CLASH=.034, SPT=.031), shared=0.)), B0); line("  all input errors halved", both(dict(half=.5, sK=.0275, sH=.0275, star=.10)), B0)
line("  gas beyond R500 as in P24", both(dict(coutsk=0.)), None) if False else None
for t, o in (("HSC's scale right (KiDS -0.0835 +- 0.029)", dict(cK=-.0835, sK=.029, sH=.01)), ("KiDS's scale right (HSC +0.0835 +- 0.029)", dict(cH=.0835, sH=.029, sK=.01))): line("  " + t, both(o), B0); line("     standard cosmology", both(o, model="L"), L0)
for s, d in (("HSC", ["HSC"]), ("eFEDS", ["eFEDS"]), ("XXL", ["XXL"]), ("KiDS", ["KiDS"]), ("KiDS inner", ["KiDS IN"]), ("pointed (4)", ["LoCuSS", "CCCP", "CLASH", "SPT"]), ("X-COP", ["X-COP"])): u = np.array([not any(n.startswith(k) for k in d) for n in Q.ROWS]); line(f"  without {s}", both(use=u), None)
# ---- 3. p against the size of the shear terms, JCF1's own build and this lane's
P("p against the size of each survey's shear-scale error (dex), h 0.672 / 0.686: JCF1 as built | this lane corrected | standard cosmology, this lane"); RES["psize"] = {}
for t in (.005, .01, .02, .03, .04, .055, .059, .07, .08, .10): a = [CJ.joint([dict(terms=dict(tau=(t, t)))], h=h) for h in H]; b = both(dict(sK=t, sH=t)); c = both(dict(sK=t, sH=t), model="L"); RES["psize"][t] = [x["p"] for x in a + b + c]; P(f"   {t:.3f}: {a[0]['p']:.4f} / {a[1]['p']:.4f} | {b[0]['p']:.4f} / {b[1]['p']:.4f} | {c[0]['p']:.4f} / {c[1]['p']:.4f}")
json.dump(RES, open(os.path.join(HERE, "after.json"), "w"), indent=1); open(os.path.join(HERE, "after.out"), "w").write("\n".join(OUT) + "\n")
