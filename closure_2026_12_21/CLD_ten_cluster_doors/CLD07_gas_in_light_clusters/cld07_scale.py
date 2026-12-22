#!/usr/bin/env python3
"""CLD07 graded number (PLAN.md): is eRASS1's gas scale the same in light and heavy clusters?
    python3 -I -B cld07_scale.py  -> cld07_scale.out, cld07_scale.json         (about 40 s; python3 -I -B cld07_lib.py lam once before)
d = lg(true / catalogue gas) at the catalogue's R500; d = A + B, A = lg(pointed gas / gas from eRASS1's light), B = lg(gas from light / MGAS500).
kappa = 1/2, 5.41 and L* FITTED; adopts nothing; X-ray data only, so no footing enters."""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cld07_lib as K
import numpy as np
from scipy.optimize import minimize
E, lg, LINE, med, HERE = K.E, np.log10, K.LINE, K.med, K.HERE; OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
LEN = {}
_k = np.load(os.path.join(K.REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY", "x7_measure_percluster.npz"), allow_pickle=True); LEN["KiDS"] = np.array([K.IX[str(n).strip()] for n in _k["name"]])
_h = [c for c in json.load(open(os.path.join(K.REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"] if c["flag"] == "assoc" and c["MGAS500"] > 0]; LEN["HSC"] = np.array([K.IX["1eRASS " + c["name"]] for c in _h]); LENS = np.unique(np.concatenate([LEN["KiDS"], LEN["HSC"]]))
NOTG = ("V09", "EF")
def pointed(**k): return K.match([c for c in K.cats() if c["cat"] not in NOTG], **k) + K.match(K.chiu(), rmax=2., dz=.02, **k)
def D_of(rows, y, G=None, group="p", cap=14., drop=(), mincts=0, quiet=True, ladder=True):
    """D (route 1 if ladder, else route 2), its bootstrap error, and the four medians. y = lg gas from light; G = catalogue gas"""
    G = E["G"] if G is None else G; r = [q for q in rows if q["cat"] not in drop and np.isfinite(y[q["j"]]) and E["cts"][q["j"]] >= mincts]; j, p = K.uniq(r, "lgG"); x = dict(p=p, L=y[j], cat=lg(G[j]), mean=.5 * (p + y[j]))[group]; lo, hi = (x >= 12.3) & (x < LINE), (x >= LINE) & (x < cap); ref = y[j] if ladder else lg(G[j])
    a = [med((p - ref)[m]) for m in (lo, hi)]; n = [int(lo.sum()), int(hi.sum())]; yl = y[LENS]; b0 = yl - lg(G[LENS]); ok = np.isfinite(b0); gl, gh = ok & (yl >= 12.3) & (yl < LINE), ok & (yl >= LINE) & (yl < cap); b = [med(b0[m]) for m in (gl, gh)] if ladder else [(0., 0.)] * 2
    D = a[0][0] + b[0][0] - a[1][0] - b[1][0]; s = math.sqrt(sum(v[1] ** 2 for v in a + b)); return dict(D=D, stat=s, err=math.hypot(s, .015), A=a, B=b, n=n, nB=[int(gl.sum()), int(gh.sum())])
def word(D, e): return "SCALE HOLDS" if abs(D) <= .03 and e <= .03 else ("LIGHT CLUSTERS' GAS IS LOW" if D > 0 else "LIGHT CLUSTERS' GAS IS HIGH") if abs(D) >= .05 and abs(D) >= 2 * e else "NO POWER"
def show(lab, o): P(f"  {lab:44s} D {o['D']:+.3f} +- {o['err']:.3f} ({o['stat']:.3f} counting)  A {o['A'][0][0]:+.3f} / {o['A'][1][0]:+.3f} (n {o['n'][0]}, {o['n'][1]})  B {o['B'][0][0]:+.3f} / {o['B'][1][0]:+.3f}  {word(o['D'], o['err'])}")
def eiv(x, sx, y, sy):
    """y = a + b x, errors in both, intrinsic scatter, x drawn from a normal: maximum likelihood; returns b, error of b (bootstrap of clusters)"""
    def nll(t, x, sx, y, sy): a, b, ls, m, lt = t; s2, t2 = math.exp(2 * ls), math.exp(2 * lt); A, B, C = t2 + sx ** 2, b * t2, b * b * t2 + s2 + sy ** 2; d = A * C - B * B; u, v = x - m, y - a - b * m; return float(np.sum(.5 * np.log(d) + .5 * (C * u * u - 2 * B * u * v + A * v * v) / d))
    f = lambda i, t0: minimize(nll, t0, args=(x[i], sx[i], y[i], sy[i]), method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-4, fatol=1e-4)).x; t = f(np.arange(len(x)), [0, 1, math.log(.1), np.mean(x), math.log(np.std(x))]); r = np.random.default_rng(7); return t[1], float(np.std([f(r.integers(0, len(x), len(x)), t)[1] for _ in range(60)])), t
def dl(d, e):
    """GDC1's inverse-variance mean with a DerSimonian-Laird scatter term"""
    d, e = np.asarray(d, float), np.asarray(e, float); w = 1 / e ** 2; m = (w * d).sum() / w.sum(); q = (w * (d - m) ** 2).sum(); c = w.sum() - (w ** 2).sum() / w.sum(); w = 1 / (e ** 2 + max(0., (q - len(d) + 1) / c)); return float((w * d).sum() / w.sum())
def checks():
    d = lambda r: r["lgG"] - lg(E["G"][r["j"]]); R = K.match(K.cats(gs4_radii=True)); [r.update(d=d(r)) for r in R]; j, v = K.uniq([r for r in R if r["cat"] != "V09" and 4.4e13 <= E["M"][r["j"]] <= 5.6e14], "d"); a = med(v, 10000, 0); k1 = len(j) == 45 and abs(a[0] - .0053) <= .001
    P(f"KA1 GS4 with its own radii: {a[0]:+.4f} +- {a[1]:.4f} on {len(j)} clusters (GS4 +0.0053 +- 0.0170 on 45): {'PASS' if k1 else 'FAIL'}"); R = K.match(K.cats()); [r.update(d=d(r)) for r in R]; b = med(K.uniq([r for r in R if r["cat"] != "V09" and 4.4e13 <= E["M"][r["j"]] <= 5.6e14], "d")[1], 10000, 0); P(f"    with the L20 and M13 radii corrected (GS4 used a Hubble rate 2.3 % too high there): {b[0]:+.4f} +- {b[1]:.4f}")
    G = json.load(open(os.path.join(K.D21, "GDC1_cluster_gas_decider", "gdc1.json")))["fit"]; N9 = ["A1835", "RXCJ0225.1-2928", "A2717", "RXCJ0049.4-2931", "G313.36+61.11", "RXCJ0006.0-3443", "CL J1213+0253", "MACS J1311.0-0310", "A1692"]; Q = K.match([c for c in K.cats() if c["cat"] != "V09"]); m = []
    for n in N9: i = [r["j"] for r in Q if r["name"].strip() == n][0]; m.append(-np.mean([d(r) for r in Q if r["j"] == i]))
    e = [math.hypot(G[n]["sweep"]["central"]["e"], G[n]["cat"]["e"]) for n in N9]; g = dl([G[n]["C"] for n in N9], e); b = dl(m, e); k2 = abs(b - .017) <= .015; P(f"KA2 GDC1 catalogue / published on its 9 clusters: {b:+.4f} (stored numbers with the same weights {g:+.4f}; GDC1 +0.0170): {'PASS' if k2 else 'FAIL'}")
    r = K.match(K.efeds(own_frame=True), 1.5, .03, one=False); c = med([d(x) - .005 for x in r]); k3 = abs(c[0] + .048) <= .010; P(f"KA3 eFEDS / eRASS1 in GPC1's frame and rule: {c[0]:+.4f} +- {c[1]:.4f} on {len(r)} (GPC1 -0.048 +- 0.033 on 58): {'PASS' if k3 else 'FAIL'}"); c = med([d(x) - .005 for x in K.match(K.efeds(), 1.5, .03, one=False)]); P(f"    the same with eFEDS moved from its H0 67.74 to 70: {c[0]:+.4f} +- {c[1]:.4f}"); return k1, k2, k3
if __name__ == "__main__":
    P("CLD07: eRASS1's gas scale in light against heavy clusters; d = lg(true / catalogue), positive = catalogue too low; kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
    KA = checks(); y = K.gas_from_light(); R = pointed(); M = D_of(R, y); W = word(M["D"], M["err"]); P(f"\nlight: gas 2e12 to 1.73e13; heavy: 1.73e13 to 1e14. A on clusters with pointed gas, B on the {len(LENS)} lensing clusters"); show("ROUTE 1, ladder (graded)", M); D2 = D_of(R, y, ladder=False); show("ROUTE 2, direct", D2)
    dif = (M["D"] - D2["D"]) / math.hypot(M["stat"], D2["stat"]); P(f"  routes differ by {dif:+.1f} sigma"); AB = [(M["A"][i][0] + M["B"][i][0], math.hypot(M["A"][i][1], M["B"][i][1])) for i in (0, 1)]; P(f"  the scale itself, A + B: light {AB[0][0]:+.3f} +- {AB[0][1]:.3f}, heavy {AB[1][0]:+.3f} +- {AB[1][1]:.3f} (counting only; the joint fit asks for +0.057 in every eROSITA row)"); P("\nsweeps (route 1)"); S = {}
    for lab, k in {"radius slope 1.0": dict(s=1.), "radius slope 1.4": dict(s=1.4), "radius slope 1.3 for light": dict(slight=1.3)}.items(): S[lab] = D_of(pointed(**k), y)
    for lab, k in {"grouped by gas from light": dict(group="L"), "grouped by catalogue gas": dict(group="cat"), "grouped by the mean": dict(group="mean"), "no upper mass edge": dict(cap=16.), "above 20 counts only": dict(mincts=20), **{f"without {c}": dict(drop=(c,)) for c in ("CH", "L20", "L15", "C08", "E16", "M08", "L13", "S09", "M13", "XC")}}.items(): S[lab] = D_of(R, y, **k)
    S["light in 0.2-2.3 keV"] = D_of(R, K.gas_from_light("ero")); S["metals 0.3 AG89"] = D_of(R, K.gas_from_light("soft", .3))
    for a, b in S.items(): show(a, b)
    fr = [a for a, b in S.items() if word(b["D"], b["err"]) != W] + (["route 2"] if word(D2["D"], D2["err"]) != W else []); W = "NO POWER" if abs(dif) > 2 or not KA[0] else W
    # mutations
    G2 = np.where(y < LINE, E["G"] * 10 ** -.06, E["G"]); m1 = D_of(R, y, G=G2); rng = np.random.default_rng(3); pm = rng.permutation(len(R)); Rm = [dict(r, lgG=R[i]["lgG"]) for r, i in zip(R, pm)]; rm = lambda q: float(np.std([r["lgG"] - y[r["j"]] for r in q if np.isfinite(y[r["j"]])])); a, b = rm(R), rm(Rm)
    ok1 = abs(m1["D"] - M["D"] - .06) <= .01 and m1["D"] / m1["err"] >= 2 and word(m1["D"], m1["err"]) != "SCALE HOLDS"; P(); show("MUTATE catalogue gas x 10^-0.06 below the line", m1); P(f"  first mutation {'BITES' if ok1 else 'DOES NOT BITE'} (rise {m1['D'] - M['D']:+.3f}, {m1['D'] / m1['err']:+.1f} sigma); pointed gas permuted: rms of A {a:.3f} -> {b:.3f}: {'BITES' if b >= 2 * a else 'DOES NOT BITE'}")
    W = W if ok1 else "NO POWER"
    P(f"\nWORD: {W}{' [FRAGILE: ' + ', '.join(fr) + ']' if fr else ''}"); RES.update(checks=[bool(k) for k in KA], scale=AB, D=M, D2=D2, sweeps={k: dict(D=v["D"], err=v["err"], word=word(v["D"], v["err"])) for k, v in S.items()}, word=W, fragile=fr, mutate=[m1["D"], m1["err"], a, b])
    # trends
    j, p = K.uniq([r for r in R if np.isfinite(y[r["j"]])], "lgG"); A = p - y[j]; d = p - lg(E["G"][j]); sL = np.clip(.25 * (lg(E["Lh"][j]) - lg(np.clip(E["Ll"][j], 1e38, None))), .01, .5); sG = np.clip(.5 * (lg(E["Gh"][j]) - lg(np.clip(E["Gl"][j], 1e9, None))), .01, 1.); sp = np.full(len(j), .03)
    P(f"\ntrends on {len(j)} clusters with pointed gas (rms of d {np.std(d):.3f}, of A {np.std(A):.3f}); permutation p of 5000")
    for lab, v in (("lg pointed gas", p), ("lg counts", lg(np.clip(E["cts"][j], 1, None))), ("lg flux", lg(E["F"][j])), ("redshift", E["z"][j])):
        s_ = []
        for q in (d, A): b = np.polyfit(v, q, 1)[0]; r = np.random.default_rng(5); n0 = [np.polyfit(v, q[r.permutation(len(q))], 1)[0] for _ in range(5000)]; bs = [np.polyfit(v[i], q[i], 1)[0] for i in (r.integers(0, len(q), len(q)) for _ in range(1000))]; s_.append(f"{b:+.3f} +- {np.std(bs):.3f} (p {np.mean(np.abs(n0) >= abs(b)):.3f})")
        P(f"  against {lab:15s} d {s_[0]}   A {s_[1]}")
    for lab, q, s in (("catalogue gas", lg(E["G"][j]), sG), ("gas from light", y[j], sL)): b, e, _ = eiv(p - 13.4, sp, q - 13.4, s); P(f"  errors in both variables, lg {lab} against lg pointed gas: slope {b:.3f} +- {e:.3f}; light minus heavy over 0.70 dex: {-(1 - b) * .7:+.3f} +- {.7 * e:.3f}"); RES["eiv " + lab] = [b, e]
    h = (p >= LINE) & (p < 14); 
    for lab, q in (("d", d), ("A", A)): f, g = med(q[h & (E["cts"][j] < 100)]), med(q[h & (E["cts"][j] >= 100)]); P(f"  heavy clusters below / above 100 counts, {lab}: {f[0]:+.3f} +- {f[1]:.3f} (n {int((h & (E['cts'][j] < 100)).sum())}) / {g[0]:+.3f} +- {g[1]:.3f} (n {int((h & (E['cts'][j] >= 100)).sum())})")
    json.dump(RES, open(os.path.join(HERE, "cld07_scale.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld07_scale.out"), "w").write("\n".join(OUT) + "\n")
