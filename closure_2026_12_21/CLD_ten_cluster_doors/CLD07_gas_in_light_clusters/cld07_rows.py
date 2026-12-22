#!/usr/bin/env python3
"""CLD07 rows (PLAN.md): gas centre and size of every eROSITA row, the eFEDS gas scale, the emissivity closure and the light itself.
    python3 -I -B cld07_rows.py -> cld07_rows.out, cld07_rows.json       (about 15 s; cld07_joint.py then writes shifts.json)
Sign: lg(true / catalogue), positive = catalogue too low. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cld07_lib as K, cld07_scale as S
import numpy as np
E, lg, LINE, med, HERE = K.E, np.log10, K.LINE, K.med, K.HERE; OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
def lad(Xm, v, it=60):
    b = np.linalg.lstsq(Xm, v, rcond=None)[0]
    for _ in range(it): w = 1 / np.sqrt(np.abs(v - Xm @ b) + 1e-4); b = np.linalg.lstsq(Xm * w[:, None], v * w, rcond=None)[0]
    return b
y = K.gas_from_light(); R = [r for r in S.pointed() if np.isfinite(y[r["j"]])]; J, p = K.uniq(R, "lgG"); A = p - y[J]; cx = lambda i: lg(np.clip(E["cts"][i], 10, None)) - 2; des = lambda i: np.c_[np.ones(len(i)), y[i] - LINE, cx(i)]
b0 = lad(des(J), A); rng = np.random.default_rng(7); BS = np.array([lad(des(J[i]), A[i], 25) for i in (rng.integers(0, len(J), len(J)) for _ in range(400))]); sA = float(np.std(A - des(J) @ b0))
P("CLD07 rows: gas centre of every eROSITA row; lg(true / catalogue), positive = catalogue too low; kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
P(f"\nA = lg(pointed gas / gas from eRASS1's light), {len(J)} clusters: {b0[0]:+.3f} +- {BS[:, 0].std():.3f}  {b0[1]:+.3f} +- {BS[:, 1].std():.3f} per dex of gas  {b0[2]:+.3f} +- {BS[:, 2].std():.3f} per dex of counts; scatter {sA:.3f}")
# ---------------- rows of KiDS and HSC
k = S._k; ik = S.LEN["KiDS"]; mg = E["G"][ik]; t3 = np.digitize(mg, np.quantile(mg, [1 / 3, 2 / 3])); KT = E["kT"][ik]; okT = np.isfinite(KT) & (KT > 0); xk = lg(np.where(okT, KT, 1)); Tt = np.where(okT, np.digitize(xk, np.quantile(xk[okT], [1 / 3, 2 / 3])), -1); den = np.asarray(k["den"], float).sum(1)
ROW = {"KiDS inner, all": (ik, np.ones(len(ik), bool), den[:, :3].sum(1)), **{f"KiDS middle band, {n}": (ik, Tt == t, den[:, 3:6].sum(1)) for t, n in enumerate(("cool", "mid", "hot"))}, **{f"KiDS outer, {n}": (ik, t3 == t, den[:, 6:8].sum(1)) for t, n in enumerate(("light", "middle", "heavy"))}}
ih = S.LEN["HSC"]; ROW.update({n: (ih, np.ones(len(ih), bool), np.ones(len(ih))) for n in ("HSC outer", "HSC 0.5-1.4 Mpc")}); CEN = {}; AS = {}
P("\nrow                       n   lg gas  counts   A(row)    lg(sum light gas / sum MGAS500)  centre             equal weights  without < 20 counts   median B")
for n, (i, m, w) in ROW.items():
    i, w = i[m], w[m]; ok = np.isfinite(y[i]) & (E["G"][i] > 0); i, w = i[ok], w[ok]; ML, MC = 10 ** y[i], E["G"][i]; ww = w * ML / (w * ML).sum(); Ai = float(ww @ (des(i) @ b0)); As = np.array([ww @ (des(i) @ b) for b in BS]); AS[n] = As; sAi = float(As.std()); B = lg((w * ML).sum() / (w * MC).sum()); neff = 1 / (ww ** 2).sum(); sB = sA / math.sqrt(neff); eq = lg(ML.sum() / MC.sum()); g = E["cts"][i] >= 20; hi = lg((w * ML)[g].sum() / (w * MC)[g].sum())
    CEN[n] = dict(c=Ai + B, s=math.sqrt(sAi ** 2 + sB ** 2 + .015 ** 2), A=Ai, sA=sAi, B=B, sB=sB, n=len(i), lost=int((~ok).sum())); P(f"{n:26s}{len(i):4d}  {lg((w * MC).sum() / w.sum()):.2f}  {np.median(E['cts'][i]):6.0f}  {Ai:+.3f} +- {sAi:.3f}   {B:+.3f} +- {sB:.3f}              {Ai + B:+.3f} +- {CEN[n]['s']:.3f}      {eq:+.3f}         {hi:+.3f}               {np.median(y[i] - lg(MC)):+.3f}")
_c = np.cov(np.array([AS[n] for n in list(ROW)[:8]])); shared = math.sqrt(max(0., (_c.sum() - np.trace(_c)) / (8 * 7))); P(f"part of the error of A that all rows share: {shared:.3f}")
# ---------------- eFEDS against eRASS1's light
def ef_rows(own): return [r for r in K.match(K.efeds(own_frame=own), 1.5, .03) if np.isfinite(y[r["j"]])]
Q = ef_rows(False); q = np.array([r["lgG"] for r in Q]); j = np.array([r["j"] for r in Q]); c = E["cts"][j]; ul = K.match(K.efeds(limits=True), 1.5, .03); P(f"\neFEDS against eRASS1 on the same clusters (eFEDS moved to h 0.70; radius moved by {np.median([r['lgR'] for r in Q]):+.3f} dex in the median; {len(ul) - len(Q)} upper limits left out)")
for lab, v in (("eFEDS gas / MGAS500", q - lg(E["G"][j])), ("eFEDS gas / gas from eRASS1's light", q - y[j])):
    a = med(v); lo, hi = med(v[q < LINE]), med(v[q >= LINE]); f, g = med(v[c < 35]), med(v[c >= 35]); P(f"  {lab:38s} {a[0]:+.3f} +- {a[1]:.3f} (n {len(v)}, rms {np.std(v):.3f}); eFEDS gas below / above the line {lo[0]:+.3f} +- {lo[1]:.3f} / {hi[0]:+.3f} +- {hi[1]:.3f}; below / above 35 counts {f[0]:+.3f} +- {f[1]:.3f} / {g[0]:+.3f} +- {g[1]:.3f}")
lL = np.array([r["lgL"] for r in Q]) - lg(E["L"][j]); fl = np.isfinite(lL); a = med(lL[fl]); f, g = med(lL[fl & (c < 35)]), med(lL[fl & (c >= 35)]); P(f"  {'eFEDS light / eRASS1 light':38s} {a[0]:+.3f} +- {a[1]:.3f} (n {fl.sum()}, rms {np.std(lL[fl]):.3f}); below / above 35 counts {f[0]:+.3f} +- {f[1]:.3f} / {g[0]:+.3f} +- {g[1]:.3f}")
vL = q - y[j]; tr = vL - des(j) @ b0; tb = lambda i, b: lad(np.c_[np.ones(len(i)), q[i] - 13.16], (vL - des(j) @ b)[i], 25); t0 = tb(np.arange(len(q)), b0); TB = np.array([tb(rng.integers(0, len(q), len(q)), b) for b in BS]); EFC = {}
for n, x in (("eFEDS 2e14", 13.08), ("eFEDS 5e13", 12.36)): v = -(t0[0] + t0[1] * (x - 13.16)); s = float(np.std(-(TB[:, 0] + TB[:, 1] * (x - 13.16)))); EFC[n] = [v, s]; P(f"  true / eFEDS table gas at lg gas {x}: {v:+.3f} +- {s:.3f} (transfer through eRASS1's light)")
alt = [float(-np.median(tr)), med(tr)[1]]; w_ = lad(np.c_[np.ones(len(q)), .5 * (q + y[j]) - 13.16], tr); P(f"  the same without a slope: {alt[0]:+.3f} +- {alt[1]:.3f}; line against the mean of the two gas masses (no shared noise): {-(w_[0] - .08 * w_[1]):+.3f} at 13.08, {-(w_[0] - .80 * w_[1]):+.3f} at 12.36")
P("  eFEDS as the judge of the ladder: common clusters sorted by the CATALOGUE gas at the KiDS edges, lg(sum / sum)"); ed = np.quantile(mg, [1 / 3, 2 / 3]); tt = np.digitize(E["G"][j], ed); g_ = lg(E["G"][j]); JU = []
for t, n in enumerate(("light", "middle", "heavy")): i = np.where(tt == t)[0]; f = lambda i: np.array([lg((10 ** q[i]).sum() / (10 ** g_[i]).sum()), lg((10 ** y[j[i]]).sum() / (10 ** g_[i]).sum()), lg((10 ** q[i]).sum() / (10 ** y[j[i]]).sum())]); r_ = np.random.default_rng(7); bs = np.array([f(i[r_.integers(0, len(i), len(i))]) for _ in range(3000)]).std(0); v = f(i); JU.append([v.tolist(), bs.tolist(), len(i)]); P(f"    {n:7s} n {len(i):2d}, counts {np.median(c[i]):3.0f}: eFEDS / catalogue {v[0]:+.3f} +- {bs[0]:.3f}   ladder / catalogue {v[1]:+.3f} +- {bs[1]:.3f}   eFEDS / ladder {v[2]:+.3f} +- {bs[2]:.3f}")
# table to relation (N3): Chiu et al. 2022's relation at each cluster's own published mass
Mg = lambda M, z: 1.08e13 * (M / 2e14) ** 1.19 * np.exp((.32 + .40 * np.log(M / 2e14)) * np.log((1 + z) / 1.35)); T1 = {("%.1f%+.1f" % (K.F(r["_RA"]) * 10, K.F(r["_DE"]) * 10)): r for r in K.tsv(os.path.join(K.X, "gpc1", "chiu22_tablec1.tsv"))}; CH = list(T1.values()); ra, de = np.array([K.F(r["_RA"]) for r in CH]), np.array([K.F(r["_DE"]) for r in CH]); u = []
for r in K.efeds():
    s_ = np.hypot((ra - r["ra"]) * math.cos(math.radians(r["dec"])), de - r["dec"]) * 60; i = int(np.argmin(s_))
    if s_[i] < .3 and CH[i]["logM500R0.2B"] != "": M = 10 ** K.F(CH[i]["logM500R0.2B"]) / .7; qd = K.DA(r["z"]) / K.DA(r["z"], r["h"], r["Om"]); u.append((lg(M), lg(r["G"] * qd ** 2.5) - lg(Mg(M, r["z"])), r["eG"], lg(r["R"] * qd / K.r500(M, r["z"])), r["z"]))
u = np.array(u); P(f"\neFEDS table gas (h 0.70) against the relation its rows use, at the clusters' own masses ({len(u)}; published radius / radius of that mass {np.median(u[:, 3]):+.3f} dex)")
for a_, b_ in ((13.4, 14.), (14., 14.3), (14.3, 14.6), (14.6, 15.2)): m = (u[:, 0] >= a_) & (u[:, 0] < b_); x = med(u[m, 1]); g = m & (u[:, 2] < .06); z_ = med(u[g, 1]); P(f"  lg M500 {a_}-{b_}: {x[0]:+.3f} +- {x[1]:.3f} (n {m.sum()}); gas error below 0.06 dex: {z_[0]:+.3f} +- {z_[1]:.3f} (n {g.sum()})")
REL = {}
for n, m0 in (("eFEDS 2e14", 14.301), ("eFEDS 5e13", 13.699)): REL[n] = med(u[np.abs(u[:, 0] - m0) < .15, 1])
P("  table / relation within 0.15 dex of the two row masses: " + ", ".join(f"{n[6:]} {v[0]:+.3f} +- {v[1]:.3f}" for n, v in REL.items()))
# the rows' own frame: gas at fixed lensing mass
P("\nthe eFEDS rows use the relation itself, lg gas 13.03 (2e14) and 12.32 (5e13) inside R500 at redshift 0.35. eRASS1 at the same lensing-calibrated mass and redshift (30 counts or more), lg(eRASS1 / relation)"); FM = {}
for n, a_, b_, z0, z1 in (("eFEDS 2e14", 1.6e14, 2.5e14, .25, .45), ("eFEDS 5e13", 4e13, 6.3e13, .05, .35)): m = (E["G"] > 0) & (E["M"] >= a_) & (E["M"] < b_) & (E["pc"] < .5) & np.isfinite(y) & (E["cts"] >= 30) & (E["z"] >= z0) & (E["z"] < z1); r0 = lg(Mg(E["M"][m], E["z"][m])); FM[n] = [med(lg(E["G"][m]) - r0, 1000), med(y[m] - r0, 1000), int(m.sum())]; P(f"  {n}: catalogue gas {FM[n][0][0]:+.3f} +- {FM[n][0][1]:.3f}, gas from light {FM[n][1][0]:+.3f} +- {FM[n][1][1]:.3f} (n {FM[n][2]}, z {z0}-{z1})")
mr = []
for r in Q: i = int(np.argmin(np.hypot((ra - E["ra"][r["j"]]) * math.cos(math.radians(E["dec"][r["j"]])), de - E["dec"][r["j"]]))); mr.append((K.F(CH[i]["logM500R0.2B"]) - lg(.7), lg(E["M"][r["j"]])))
mr = np.array(mr); mr = mr[np.isfinite(mr).all(1) & (np.abs(mr[:, 1] - mr[:, 0]) < 1)]; mm = mr.mean(1); lo, hi = med((mr[:, 1] - mr[:, 0])[mm < 14.3]), med((mr[:, 1] - mr[:, 0])[mm >= 14.3]); P(f"  eRASS1 mass / Chiu et al. mass on the matched clusters: mean lg mass below 14.3 {lo[0]:+.3f} +- {lo[1]:.3f} (n {(mm < 14.3).sum()}), above {hi[0]:+.3f} +- {hi[1]:.3f} (n {(mm >= 14.3).sum()})")
# ---------------- closure
P("\nemissivity closure: lg M_gas - lg(uniform sphere of the same light and radius), median by gas mass")
al = (E["G"] > 0) & (E["L"] > 0) & (E["R"] > 0) & (E["R"] < 3200) & (E["pc"] < .5); qe = lg(np.where(al, E["G"], 1)) - K.lgQ0(np.where(al, E["L"], 1e43), np.where(al, E["R"], 700), K.lam("soft", K.T_of_L(np.where(al, E["L"], 1e43), E["z"]), K.ZASP)); ge = lg(np.where(al, E["G"], 1)); EB = ((12., 12.6), (12.6, 13.0), (13.0, LINE), (LINE, 13.6), (13.6, 14.)); sets = {f"eRASS1, counts {a}-{b}": (ge[m], qe[m]) for a, b in ((0, 20), (20, 50), (50, 100), (100, 1000000)) for m in [al & (E["cts"] >= a) & (E["cts"] < b)]}
ee = [r for r in K.efeds() if r["L"] > 0]; qd = np.array([K.DA(r["z"]) / K.DA(r["z"], r["h"], r["Om"]) for r in ee]); G_, L_, R_ = (np.array([r[x] for r in ee]) for x in ("G", "L", "R")); T_ = K.T_of_L(L_, np.array([r["z"] for r in ee])); sets["eFEDS"] = (lg(G_ * qd ** 2.5), lg(G_) - K.lgQ0(L_, R_, K.lam("soft", T_, K.ZASP)))
for lab, cat in (("REXCESS (XMM)", "C08"), ("L20 (XMM)", "L20"), ("M08 (Chandra)", "M08")): o = [(c_, K.light(c_)) for c_ in K.cats() if c_["cat"] == cat]; o = [(c_, l_) for c_, l_ in o if l_ and l_["L"] > 0]; G_ = np.array([c_["G"] for c_, _ in o]); sets[lab] = (lg(G_), lg(G_) - K.lgQ0(np.array([l_["L"] for _, l_ in o]), np.array([c_["R"] for c_, _ in o]), K.lam("soft", np.array([l_["T"] for _, l_ in o]), .3)))
P("  " + " " * 26 + "".join(f"{f'{a:.2f}-{b:.2f}':>24s}" for a, b in EB)); CL = {}
for lab, (g, v) in sets.items(): o = [med(v[(g >= a) & (g < b)], 1000) + (int(((g >= a) & (g < b)).sum()),) for a, b in EB]; CL[lab] = o; P(f"  {lab:26s}" + "".join(f"{x:+.3f} +- {s:.3f} ({n})".rjust(24) if n > 2 else f"{'(' + str(n) + ')':>24s}" for x, s, n in o))
P("\nthe same with the core (inside 0.15 R500) taken out of the light: eFEDS against pointed sets, by gas mass"); cxs = {}
for lab, cat in (("REXCESS (XMM)", "C08"), ("L20 (XMM)", "L20"), ("M08 (Chandra)", "M08")): o = [(c_, K.light(c_)) for c_ in K.cats() if c_["cat"] == cat]; o = [(c_, l_) for c_, l_ in o if l_ and l_["L2"] > 0]; cxs[lab] = np.array([(lg(c_["G"]), lg(c_["G"]) - K.lgQ0(l_["L2"], c_["R"], K.lam("soft", l_["T"], .3))) for c_, l_ in o])
o = [r for r in K.tsv(os.path.join(K.X, "gpc1", "bahar22_table2.tsv")) if "<" not in (r["l_Mgas500"], r["l_Lx500"], r["l_Lxcex500"]) and "" not in (r["Mgas500"], r["Lx500"], r["Lxcex500"])]; v = []
for r in o: z = K.F(r["z"]); Lx, G1 = K.F(r["Lx500"]) * 1e42, K.F(r["Mgas500"]) * 1e12; v.append((lg(G1 * (K.DA(z) / K.DA(z, .6774, .3089)) ** 2.5), lg(G1) - K.lgQ0(K.F(r["Lxcex500"]) * 1e42, K.F(r["R500"]) / 60 * math.pi / 180 * K.DA(z, .6774, .3089) * 1e3, K.lam("soft", float(K.T_of_L(Lx, z)), K.ZASP)), .5 * (K.F(r["e_Mgas500"]) + K.F(r["E_Mgas500"])) / K.F(r["Mgas500"]) / math.log(10)))
v = np.array(v); cxs["eFEDS, gas error < 0.08"] = v[v[:, 2] < .08][:, :2]; CX = {}
for lab, t in cxs.items(): o = [med(t[(t[:, 0] >= a) & (t[:, 0] < b), 1], 1000) + (int(((t[:, 0] >= a) & (t[:, 0] < b)).sum()),) for a, b in ((12.3, LINE), (LINE, 13.6), (13.6, 14.))]; CX[lab] = o; P(f"  {lab:26s}" + "".join(f"{x:+.3f} +- {s:.3f} ({n})".rjust(24) if n > 2 else f"{'(' + str(n) + ')':>24s}" for x, s, n in o))
P("\nthe light itself on matched clusters, 0.5-2 keV: l = lg(other light / eRASS1 light); d = l / 2 + c"); LT = [r for r in R if np.isfinite(r["lgL"])]
for lab, f in (("REXCESS", lambda r: r["cat"] == "C08"), ("L20", lambda r: r["cat"] == "L20"), ("M08", lambda r: r["cat"] == "M08"), ("XMM, gas below the line", lambda r: r["inst"] == "XMM" and r["lgG"] < LINE), ("all, below 100 counts", lambda r: E["cts"][r["j"]] < 100), ("all, above 100 counts", lambda r: E["cts"][r["j"]] >= 100)):
    t = [r for r in LT if f(r)]; l = np.array([r["lgL"] - lg(E["L"][r["j"]]) for r in t]); d = np.array([r["lgG"] - lg(E["G"][r["j"]]) for r in t])
    if len(t) > 2: a, b_, c_ = med(l), med(d), med(d - .5 * l); P(f"  {lab:26s} n {len(t):3d}: light {a[0]:+.3f} +- {a[1]:.3f}  gas {b_[0]:+.3f} +- {b_[1]:.3f}  conversion {c_[0]:+.3f} +- {c_[1]:.3f}")
x3 = [];
for i, v in K.XXL.items():
    if not v["L300"] > 0: continue
    s_ = K.sep(v["ra"], v["dec"]); o = (s_ < 3) & (np.abs(E["z"] - v["z"]) < .02) & (E["L300"] > 0)
    if o.any(): jj = int(np.where(o)[0][np.argmin(s_[o])]); x3.append((lg(v["L300"] * (K.DA(v["z"]) / K.DA(v["z"], .7, .28)) ** 2 / E["L300"][jj]), E["cts"][jj]))
x3 = np.array(x3); a = med(x3[:, 0]); P(f"  {'XXL (XMM), 300 kpc':26s} n {len(x3):3d}: light {a[0]:+.3f} +- {a[1]:.3f}  (median counts {np.median(x3[:, 1]):.0f})")
RES.update(fixed_mass=FM, shared=shared, slope_err=float(TB[:, 1].std()), efeds_flat=alt, relation=REL, judge=JU, closure_core_out=CX, A=[b0.tolist(), BS.std(0).tolist(), sA], rows=CEN, efeds_table=EFC, closure=CL, n_efeds=len(q), upper_limits=len(ul) - len(q)); json.dump(RES, open(os.path.join(HERE, "cld07_rows.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld07_rows.out"), "w").write("\n".join(OUT) + "\n")
