#!/usr/bin/env python3
"""CLD08: parts (a) count, (b) scale, (c) light between galaxies put into the 17 rows of JCF1, both models, both h, and into KiDS's own 15 keys on LSC1's calibrated shear. Rules: PLAN.md.
    python3 -I cld08_rows.py -> cld08_rows.out, cld08_rows.json, shifts.json     (about 15 s; after cld08_scale.py, cld08_count.py, cld08_known.py)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); UPD = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(UPD)); C19 = os.path.join(REPO, "closure_2026_11_19"); D21 = os.path.join(REPO, "closure_2026_12_21"); sys.path.insert(0, UPD); import cld_joint as CJ
sys.path.insert(0, os.path.join(D21, "MIC1_measured_inputs_clusters")); import mic1_inputs as I
J = lambda *p: json.load(open(os.path.join(*p))); OUT = []; RES = {}; NAME = CJ.NAME; HS = (.672, .686)
def P(s=""): print(s, flush=True); OUT.append(s)
CT = J(HERE, "cld08_count.json"); a0, ea = CT["a"], CT["ea"]; sl, es, xm = CT["slope"]; useslope = abs(sl) >= 2 * es; alt_ = CT["variations"]["the table's own redshifts for galaxies without spectra"][0]; half = abs(alt_ - a0) / 2
B, EB, CI, EC = .18, .08, math.log10(1.18 / 1.07), .037; SYS = dict(burst=.06, band=.02, sphere=.02, faint=.03, spectra=half); ESA = math.sqrt(ea ** 2 + sum(v * v for v in SYS.values())); ESUM = math.sqrt(ea ** 2 + sum(v * v for k, v in SYS.items() if k != "burst") + EB ** 2 + EC ** 2)
word = lambda c, e: "NO POWER" if e >= .10 else "STARS UNDERCOUNTED" if c >= .05 and c >= 2 * e else "STARS OVERCOUNTED" if c <= -.05 and -c >= 2 * e else "HOLDS"
P("CLD08: star mass in the clusters against the record's share S1, dex (positive = more stars than S1)"); W = {}
for n, c, e in (("(a) count, same Chabrier scale", a0, ESA), ("(b) scale, fixed in PLAN.md", B, EB), ("(c) light between galaxies, fixed in PLAN.md", CI, EC), ("sum", a0 + B + CI, ESUM)): W[n] = word(c, e); P(f"  {n:45s} {c:+.3f} +- {e:.3f}   {W[n]}")
RES.update(words=W, sum=[a0 + B + CI, ESUM]); aof = lambda x: a0 + (sl * (min(max(x, 12.5), 13.6) - xm) if useslope else 0.); P(f"  slope of (a) with lg M_gas {sl:+.3f} +- {es:.3f}: {'used for the rows, clamped to 12.5-13.6' if useslope else 'not used'}")
# ---------------- known answer 1: SBC1's shares through this path
X7 = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"), allow_pickle=True); MG, M5, ZC = np.asarray(X7["Mgas500"], float), np.asarray(X7["M500"], float) * 1e13, np.asarray(X7["z"], float); T3 = np.digitize(MG, np.quantile(MG, [1 / 3, 2 / 3])); f0 = np.array([I.fstar(m, M, z, "S1", 0.) for m, M, z in zip(MG, M5, ZC)])
md = [float(np.median(f0))] + [float(np.median(f0[T3 == t])) for t in range(3)]; hs = [c for c in J(C19, "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")["clusters"] if c.get("flag") == "assoc" and c["MGAS500"] > 0]; fh = float(np.median([I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, c.get("cat_z", c["z"]), "S1", .005) for c in hs])); ka1 = max(abs(p - q) for p, q in zip(md, (.323, .577, .318, .222))); P(f"\nKA1 SBC1's median star shares returned: KiDS {md[0]:.3f} ({md[1]:.3f} / {md[2]:.3f} / {md[3]:.3f}) against 0.323 (0.577 / 0.318 / 0.222); HSC {fh:.3f} against 0.231: {'PASS' if ka1 <= .002 and abs(fh - .231) <= .003 else 'FAIL'}")
# ---------------- the rows
RK = J(D21, "JCF1_joint_cluster_fit", "cache", "rival_kids_0.672_own.json"); KK = CJ._n["KK"]; G3 = J(C19, "GLC3_where_the_gas_went", "glc3_results.json"); FG = ("0.10", "0.15", "0.20", "0.30", "0.45", "0.60", "0.80"); GR = {f: J(C19, "SBC1_cluster_stellar_budget", "cache_jobs", f"BASE_{f}.json") for f in FG}
def kpred(foot, hk, key, f): return float(np.interp(math.log(f), np.log([float(x) for x in FG]), [math.log10(GR[x]["cells"][foot][hk][key]["pred"]) for x in FG]))
def xc(f): return float(np.interp(math.log(f), np.log([float(x) for x in FG]), [GR[x]["xcop"]["canonical"]["mean"] for x in FG]))
SRC = {"HSC outer": (G3["H"], "L"), "HSC 0.5-1.4 Mpc": (G3["H"], "Lanc"), "eFEDS 2e14": (G3["efeds"]["2e+14|0.35"], "L"), "eFEDS 5e13": (G3["efeds"]["5e+13|0.35"], "L"), "XXL": (G3["cag2"]["S4"], "L"), "LoCuSS": (G3["cag2"]["S1"], "L"), "CCCP": (G3["cag2"]["S2"], "L"), "CLASH": (G3["cag2"]["S3"], "L"), "SPT": (G3["spt"], "L")}
FS = {**{n: RK["fstar"][k] for n, k in zip(NAME, KK)}, "HSC outer": .2308, "HSC 0.5-1.4 Mpc": .2308, "eFEDS 2e14": .3716, "eFEDS 5e13": .5953, "XXL": .380, "LoCuSS": .1283, "CCCP": .1375, "CLASH": .1424, "SPT": .0895, "X-COP": .1211}
LGG = {n: float(x + 14.2 - math.log10(1 + FS[n])) for n, x in zip(NAME, CJ.x0)}; LGG.update({n: RK["lgMgas"][k] for n, k in zip(NAME, KK)}); g = lambda f, D: math.log10((1 + f * 10 ** D) / (1 + f))
def parts(n, a=True, b=True, c=True, only=None):
    """the change of lg star mass of one row"""
    aa = aof(LGG[n]) if a else 0.; w = 0. if n in ("LoCuSS", "SPT") else 8 / 12 if n == "X-COP" else 1.
    if only is not None and n not in only: w = 0.
    return w * aa + (B if b else 0.) + ((8 / 12 if n == "X-COP" else 1.) * CI if c else 0.)
def dform(n, D, h):
    """change of lg(data / form B): KiDS on the stored grid; the others through the stored cells at stars x 1 and x 1.5, checked at x 1.78"""
    if n in NAME[:7]: k = KK[NAME.index(n)]; hk = f"h0{int(round(h * 1000))}"; return kpred("canonical", hk, k, FS[n]) - kpred("canonical", hk, k, min(FS[n] * 10 ** D, .8))
    if n == "X-COP": return xc(FS[n] * 10 ** D) - xc(FS[n])
    d, a = SRC[n]; L = lambda s: d[f"R2M1|{s}|canonical|{h}"][a]; return (L("imf1.5") - L("primary")) * g(FS[n], D) / g(FS[n], math.log10(1.5))
chk = max(abs(dform(n, .25, h) - (SRC[n][0][f"R2M1|imf1.78|canonical|{h}"][SRC[n][1]] - SRC[n][0][f"R2M1|primary|canonical|{h}"][SRC[n][1]])) for n in SRC for h in HS); P(f"curve through the stored cells, checked at stars x 1.78: off by at most {chk:.4f} dex")
RV = {h: CJ.rival(h, "own")[2][10][1] for h in HS}
def dlcdm(n, D, h): i = NAME.index(n); return float(RV[h][i]) * .10 * g(FS[n], D) / g(FS[n], .10)
def shifts(e=ESUM, **kw): return {"formb": {n: {str(h): [dform(n, parts(n, **kw), h), 0.] for h in HS} for n in NAME}, "lcdm": {n: {str(h): [dlcdm(n, parts(n, **kw), h), 0.] for h in HS} for n in NAME}, "terms": {"sx": e}}
S = shifts(); json.dump({**S, "note": "CLD08 stars: count + scale + light between galaxies; d = change of lg(data / prediction); sx = error of lg star mass"}, open(os.path.join(HERE, "shifts.json"), "w"), indent=1)
P("\nrow                        change of lg star mass   lg star share before   change of lg(data / prediction), h 0.672 / 0.686: form B            standard cosmology")
for n in NAME: P(f"  {n:26s} {parts(n):+.3f}                  {math.log10(FS[n]):+.2f}                  {S['formb'][n]['0.672'][0]:+.4f} / {S['formb'][n]['0.686'][0]:+.4f}                           {S['lcdm'][n]['0.672'][0]:+.4f} / {S['lcdm'][n]['0.686'][0]:+.4f}")
P("\njoint fit (cld_joint.py): chi-square (p) at h 0.672 / 0.686; largest score on lensing error alone"); own = ("KiDS", "HSC")
def run(lab, F):
    t = []; 
    for m in ("formb", "lcdm"): o = [CJ.joint(F, m, h=h) for h in HS]; z = o[0]["raw"] / o[0]["own"]; k = int(np.argmax(abs(z))); t.append(f"{o[0]['chi2']:.2f} ({o[0]['p']:.3f}) / {o[1]['chi2']:.2f} ({o[1]['p']:.3f})"); RES.setdefault("joint", {})[f"{lab}|{m}"] = [[x["chi2"], x["p"], x["word"]] for x in o] + [[NAME[k], float(z[k])]]
    P(f"  {lab:66s} form B {t[0]}   standard cosmology {t[1]}")
run("before", []); run("THE LANE: (a) + (b) + (c)", [S]); run("(a) count alone", [shifts(b=False, c=False)]); run("(b) scale alone", [shifts(a=False, c=False)]); run("(c) light between galaxies alone", [shifts(a=False, b=False)]); run("(b) + (c), no count", [shifts(a=False)]); run("(a) on eRASS1 rows only", [shifts(only=NAME[:9])]); run("the lane, star error left at JCF1's 0.10", [shifts(e=.10)])
k2 = J(HERE, "cld08_known.json"); miss = (3 * k2["K18"][0] + 8 * k2["LoCuSS"][0]) / 11; P(f"  after the numbers (DEPARTURES.md): the known answer's miss, mean of 11 clusters, {miss:+.3f} dex"); keep = aof; run("the lane, star error with that miss added", [shifts(e=math.hypot(ESUM, miss))]); aof = lambda x: keep(x) - miss; run("count raised by that miss, then (a) + (b) + (c)", [shifts()]); aof = keep; S2 = shifts(a=False); json.dump({**S2, "note": "CLD08 stars: (b) + (c) only, the count (a) left out because its known answer failed"}, open(os.path.join(HERE, "shifts_without_count.json"), "w"), indent=1)
for lab, F in (("before", []), ("THE LANE", [S]), ("(b) + (c)", [S2])): P(f"  form B by footing, {lab:10s}: " + "; ".join(f"{ft} " + " / ".join(f"{x['chi2']:.2f} ({x['p']:.3f})" for x in (CJ.joint(F, "formb", foot=ft, h=h) for h in HS)) for ft in ("canonical", "alt")))
P("  (b) + (c) alone, change of each row, form B h 0.672: " + ", ".join(f"{n} {S2['formb'][n]['0.672'][0]:+.3f}" for n in NAME))
o = CJ.joint([S], "formb", h=.672); z0 = CJ.joint([], "formb", h=.672); P("  pointed rows, data / form B on lensing error alone, before -> after: " + ", ".join(f"{n} {a / s:+.1f} -> {b / t:+.1f}" for n, a, s, b, t in zip(NAME, z0["raw"], z0["own"], o["raw"], o["own"]) if n in NAME[11:]))
P("  survey rows, dex, before -> after: " + ", ".join(f"{n} {a:+.3f} -> {b:+.3f}" for n, a, b in zip(NAME, z0["raw"], o["raw"]) if n in NAME[:11])); P("  shares asked for: before {:.2f}, after {:.2f}; pulls after: ".format(z0["share"][0], o["share"][0]) + ", ".join(f"{k} {v:+.1f}" for k, v in o["pulls"].items() if abs(v) >= .5))
# ---------------- KiDS's own fifteen keys on LSC1's calibrated shear
E_ = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(q).strip(): j for j, q in enumerate(E_["NAME"])}; KT = np.asarray(E_["KT"], float)[np.array([ix[str(q).strip()] for q in X7["name"]])]; tt = np.isfinite(KT) & (KT > 0); Tt = np.where(tt, np.digitize(KT, np.quantile(KT[tt], [1 / 3, 2 / 3])), -1); LG0 = J(D21, "LSC1_one_lensing_scale", "cache", "LEG_bin_G0.json")["cells"]; f5 = f0 / 10 ** .005; gl = np.log10(MG * 10 ** .005)
def sel(k): t = k.split("-")[-1]; return Tt == int(t[1]) - 1 if t[0] == "T" else T3 == int(t[1]) - 1 if t[0] == "M" and t[1:].isdigit() else np.ones(len(MG), bool) if t == "Mall" else tt
KEYS = list(LG0["canonical"]["h0672"]); n_b = {}; P("\nKiDS keys, LSC1's calibrated shear, score of data minus form B (h 0.672 / 0.686); footings agree to " + f"{max(abs(LG0['alt'][hk][k]['Z'] - LG0['canonical'][hk][k]['Z']) for hk in ('h0672', 'h0686') for k in KEYS):.3f}")
P("  key           share    as stored        the lane         scale alone (+0.18)   x 1.5            x 1.78"); 
for k in KEYS:
    f = float(np.median(f5[sel(k)])); x = float(np.median(gl[sel(k)])); r = []
    for lab, D in (("stored", 0.), ("lane", aof(x) + B + CI), ("scale", B), ("x1.5", math.log10(1.5)), ("x1.78", .25)):
        for hk in ("h0672", "h0686"): c = LG0["canonical"][hk][k]; z = (c["meas"] - c["pred"] * 10 ** (kpred("canonical", hk, k, min(f * 10 ** D, .8)) - kpred("canonical", hk, k, f))) / c["s"]; r.append(z); n_b.setdefault(lab, []).append((k, hk, z, abs(z) > 2 and abs(c["Z"]) <= 2))
    P(f"  {k:12s} {f:.3f}   " + "     ".join(f"{r[2 * i]:+.2f} / {r[2 * i + 1]:+.2f}" for i in range(5)))
P("  new breaks (over 2 now, not before): " + "; ".join(f"{lab}: {', '.join(k + ' ' + hk + f' {z:+.2f}' for k, hk, z, b in v if b) or 'none'}" for lab, v in n_b.items() if lab != "stored")); P("  keys over 2: " + "; ".join(f"{lab}: {', '.join(sorted({k for k, hk, z, b in v if abs(z) > 2})) or 'none'}" for lab, v in n_b.items())); RES["breaks"] = {lab: [[k, hk, z] for k, hk, z, b in v if b] for lab, v in n_b.items()}
json.dump(RES, open(os.path.join(HERE, "cld08_rows.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld08_rows.out"), "w").write("\n".join(OUT) + "\n")
