#!/usr/bin/env python3
"""CAG4 grade (FROZEN_CRITERIA.md, sha256 in FROZEN_CRITERIA.sha256). Writes cag4_results[_MUTATE].json, cag4[_MUTATE].out.
    python3 -I cag4_grade.py [--mutate]
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, math, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cag4_models as M
from scipy.optimize import least_squares
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
LOG = []; CHK = {}; RES = dict(mutate=MUT)
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
BINS = ["z_0.1_0.2", "z_0.2_0.4", "z_gt_0.4"]
DATA = {}
for b in BINS:
    a = np.loadtxt(os.path.join(HERE, f"data_fig6_{b}.csv"), delimiter=",", ndmin=2)
    s = np.where(a[:, 5] > 0, a[:, 3], 0.5 * (a[:, 2] + a[:, 3])); DATA[b] = (a[:, 0], a[:, 1], s)
if MUT:   # cyclic permutation of the data profiles among the z bins (radii kept per bin)
    d0 = {b: DATA[b] for b in BINS}; DATA = {BINS[i]: (d0[BINS[i]][0], d0[BINS[(i + 1) % 3]][1], d0[BINS[(i + 1) % 3]][2]) for i in range(3)}
CL = [r for r in csv.DictReader(open(os.path.join(HERE, "clusters.csv"))) if r["flag"] == "other"]
for c in CL:
    for k in ("z", "M500WL", "M200WL", "c200WL"): c[k] = float(c[k])
    mg = float(c["MGAS500"]) if c["MGAS500"] else -1
    c["mg"] = mg if mg > 0 else None; c["m500cat"] = float(c["M500cat"]) if c["M500cat"] and float(c["M500cat"]) > 0 else None
    c["r500"] = float(c["R500cat_kpc"]) / 1e3 if c["R500cat_kpc"] and float(c["R500cat_kpc"]) > 0 else None
ratio = np.median([c["mg"] / (c["M500WL"] * 1e14) for c in CL if c["mg"]])
IMPUTED = []
for c in CL:
    if c["mg"] is None:
        z = c["z"]; rhoc = 2.775e11 * 0.7 ** 2 * (0.3 * (1 + z) ** 3 + 0.7); m5 = c["M500WL"] * 1e14
        c["mg"] = ratio * m5; c["r500"] = (3 * m5 / (4 * math.pi * 500 * rhoc)) ** (1 / 3); c["m500cat"] = m5; IMPUTED.append(c["name"])
P(f"CAG4 {'MUTATE (data profiles cyclically permuted among z bins)' if MUT else 'grade'}; 63 clusters; imputed gas {IMPUTED} (ratio MGAS500/M500WL median {ratio:.4f})")
DROP = set(IMPUTED) | {"J094844.3+020019"}
W = {c["name"]: M.src_weights([c["z"]])[0] for c in CL}
# ---------------------------------------------------------------- checks K2, K4 (model side)
ex = json.load(open(os.path.join(HERE, "extract.json")))["fig12"]["curves"]
def fitcurve(cv, cfix=None):
    r, y = np.array(cv).T; m = (r >= 0.1) & (r <= 3.0); r, y = r[m], y[m]
    f = (lambda p: np.log10(M.nfw_ds(r, 10 ** p[0], cfix, 0.19)) - np.log10(y)) if cfix else (lambda p: np.log10(M.nfw_ds(r, 10 ** p[0], 10 ** p[1], 0.19)) - np.log10(y))
    s = least_squares(f, [13.5] if cfix else [13.5, 0.6]); return s.x, float(np.max(np.abs(s.fun)))
pm, rm = fitcurve(ex["magenta_NFW_component"]); pg, rg = fitcurve(ex["green_single_NFW"], cfix=1.16)
check("K2", rm < 0.02 and abs(10 ** pm[0] / 0.31e14 - 1) < 0.20 and rg < 0.02,
      f"Fig. 12 magenta NFW: fit M200 {10 ** pm[0]:.3e} (quoted 0.31e14), c200 {10 ** pm[1]:.2f}, max res {rm:.4f} dex; green single NFW c 1.16 fixed: M200 {10 ** pg[0]:.3e}, max res {rg:.4f} dex")
from colossus.halo import concentration, mass_defs, profile_nfw
Mh = 10 ** 14.44 * 0.7; c_ = concentration.concentration(Mh, "200c", 0.30, model="duffy08")
from colossus.lss import bias as hb
bb = hb.haloBias(mass_defs.changeMassDefinition(Mh, c_, 0.30, "200c", "200m")[0], 0.30, "200m", model="tinker10")
d2 = bb * M.ds_lin(np.array([1.42, 2.0, 3.0]), 0.30); rr = d2 / np.array([1.29, 1.44, 1.60])
pn = profile_nfw.NFWProfile(M=4e14 * 0.7, c=4, z=0.3, mdef="200c"); Rk = np.array([0.3, 1, 2.5]); dn = float(np.max(np.abs(pn.deltaSigma(Rk * 1e3 * 0.7) * 0.7e-6 / M.nfw_ds(Rk, 4e14, 4, 0.3) - 1)))
check("K4", np.all((rr > 1 / 1.5) & (rr < 1.5)) and dn < 1e-4, f"two-halo {np.round(d2, 2).tolist()} vs DR6 1.29/1.44/1.60; NFW closed form vs colossus max rel diff {dn:.1e}")
# ---------------------------------------------------------------- per-cluster model profiles at each bin's data radii
FS = (0.034, 0.0615); FOOT = ("canonical", "alt")
def models_for(c, R):
    z = c["z"]; out = {}
    for mode in ("ZN4", "OTA1", "NEWTON"):
        for fs in FS:
            for ft in (FOOT if mode != "NEWTON" else ("canonical",)):
                for un in ("h0672", "h070"):
                    if un == "h070" and not (mode == "ZN4" and ft == "canonical"): continue
                    out[f"{mode}|{fs}|{ft}|{un}"] = M.formb_h70(R, z, c["mg"], c["r500"], fs, mode, ft, un)
    out["LCDM_a_WL"] = M.lcdm_m500(R, c["M500WL"] * 1e14, z)
    out["LCDM_b_cat"] = M.lcdm_m500(R, c["m500cat"], z)
    out["K3_WLfit_1h"] = M.lcdm_m200c(R, c["M200WL"] * 1e14, c["c200WL"], z)
    return out
PER = {}
for b in BINS:
    R = DATA[b][0]; mem = [c for c in CL if c["bin"] == b]
    PER[b] = [(c, models_for(c, R)) for c in mem]
def stacked(b, key, wmode="lens", drop=False):
    rows = [(c, m) for c, m in PER[b] if not (drop and c["name"] in DROP)]
    w = np.array([W[c["name"]][1] if wmode == "lens" else 1.0 for c, _ in rows]); return sum(wi * m[key] for wi, (_, m) in zip(w, rows)) / w.sum()
def band(b, p, lo, hi):
    R, d, s = DATA[b]; m = (R >= lo) & (R <= hi)
    if not m.any(): return None
    w = 1 / s[m] ** 2; dm = (w * d[m]).sum() / w.sum(); pm_ = (w * p[m]).sum() / w.sum()
    return dict(L=math.log10(dm / pm_), sL=math.sqrt(1 / w.sum()) / dm / math.log(10), d=dm, p=pm_, n=int(m.sum()))
BANDS = {"IN": (0.5, 1.4), "OUT": (2.0, 3.0), "OUTW": (1.7, 3.0)}
def grade_key(key, wmode="lens", drop=False, outband="OUT"):
    per = {}
    for b in BINS:
        p = stacked(b, key, wmode, drop); i = band(b, p, *BANDS["IN"]); o = band(b, p, *BANDS[outband])
        per[b] = dict(IN=i, OUT=o, A=dict(L=o["L"] - i["L"], sL=math.hypot(o["sL"], i["sL"])))
    comb = {}
    for k in ("IN", "OUT", "A"):
        w = np.array([1 / per[b][k]["sL"] ** 2 for b in BINS]); L = float((w * np.array([per[b][k]["L"] for b in BINS])).sum() / w.sum()); sL = float(1 / math.sqrt(w.sum()))
        comb[k] = dict(L=L, sL=sL, Z=L / sL)
    return dict(per=per, comb=comb)
def word1(x):
    if x["sL"] > 0.12: return "NO VERDICT"
    if x["Z"] >= 2 and x["L"] >= 0.12: return "STILL FAILS"
    if abs(x["Z"]) <= 2: return "PASSES"
    if x["Z"] <= -2: return "FAILS LOW"
    return "NO VERDICT"
def word(keys, k, **kw):
    ws = {kk: word1(grade_key(kk, **kw)["comb"][k]) for kk in keys}
    v = set(ws.values()); return (v.pop() if len(v) == 1 else "NO VERDICT"), ws
# ---------------------------------------------------------------- K3 known-answer
k3 = grade_key("K3_WLfit_1h")
check("K3", abs(k3["comb"]["IN"]["L"]) <= 0.10, f"paper's own per-cluster NFW fits stacked: L_IN {k3['comb']['IN']['L']:+.3f} +- {k3['comb']['IN']['sL']:.3f} dex (per bin " +
      ", ".join(f"{b} {k3['per'][b]['IN']['L']:+.3f}" for b in BINS) + f"); L_OUT {k3['comb']['OUT']['L']:+.3f}")
# ---------------------------------------------------------------- table
KEYS = [k for k in PER[BINS[0]][0][1] if k != "K3_WLfit_1h"] + ["K3_WLfit_1h"]
TAB = {k: grade_key(k) for k in KEYS}
P("\nmodel                          | IN 0.5-1.4 Mpc L +- s (Z)   | OUT 2.26-3 Mpc L +- s (Z)   | anchored A = OUT - IN (Z)   [log10 data/model, dex]")
for k, g in TAB.items():
    c = g["comb"]; P(f"{k:30s} | {c['IN']['L']:+.3f} +- {c['IN']['sL']:.3f} ({c['IN']['Z']:+5.1f}) | {c['OUT']['L']:+.3f} +- {c['OUT']['sL']:.3f} ({c['OUT']['Z']:+5.1f}) | {c['A']['L']:+.3f} +- {c['A']['sL']:.3f} ({c['A']['Z']:+5.1f})")
P("\nper z bin (ZN4 f* 0.034 canonical; LCDM a): data / model at the band's weighted mean, M_sun pc^-2")
for b in BINS:
    for k in ("ZN4|0.034|canonical|h0672", "LCDM_a_WL", "LCDM_b_cat", "NEWTON|0.034|canonical|h0672"):
        g = TAB[k]["per"][b]; P(f"  {b:10s} {k:28s} IN d {g['IN']['d']:6.1f} p {g['IN']['p']:6.1f} L {g['IN']['L']:+.3f}+-{g['IN']['sL']:.3f} | OUT d {g['OUT']['d']:6.1f} p {g['OUT']['p']:6.1f} L {g['OUT']['L']:+.3f}+-{g['OUT']['sL']:.3f} | A {g['A']['L']:+.3f}")
# ---------------------------------------------------------------- words
HEAD = [f"ZN4|{fs}|{ft}|h0672" for fs in FS for ft in FOOT]
WORDS = {}
for k in ("OUT", "IN", "A"):
    w0, ws = word(HEAD, k)
    br = {"weights equal": word(HEAD, k, wmode="equal")[0], "units h0.70 native": word([f"ZN4|{fs}|canonical|h070" for fs in FS], k)[0],
          "drop 2 clusters": word(HEAD, k, drop=True)[0], "OTA1 rule": word([f"OTA1|{fs}|{ft}|h0672" for fs in FS for ft in FOOT], k)[0]}
    if k != "IN": br["OUT-WIDE 1.7-3"] = word(HEAD, k, outband="OUTW")[0]
    WORDS[k] = dict(word=w0, cells=ws, brackets=br, fragile=any(v != w0 for v in br.values()))
    P(f"WORD {k}: {w0}{'  [FRAGILE]' if WORDS[k]['fragile'] else ''}; cells {ws}; brackets {br}")
foot_same = all(np.allclose(TAB[f"ZN4|{fs}|canonical|h0672"]["comb"]["OUT"]["L"], TAB[f"ZN4|{fs}|alt|h0672"]["comb"]["OUT"]["L"]) for fs in FS)
P(f"footings canonical / alt identical on the cluster path: {foot_same}")
for k in ("LCDM_a_WL", "LCDM_b_cat", "NEWTON|0.034|canonical|h0672", "NEWTON|0.0615|canonical|h0672"):
    P(f"same words for {k}: " + ", ".join(f"{b} {word1(TAB[k]['comb'][b])}" for b in ("OUT", "IN", "A")))
# bracket numbers for the headline cell
BR = {}
for lab, kw in (("weights equal", dict(wmode="equal")), ("drop 2 clusters", dict(drop=True)), ("OUT-WIDE", dict(outband="OUTW"))):
    for k in ("ZN4|0.034|canonical|h0672", "LCDM_a_WL"):
        c = grade_key(k, **kw)["comb"]; BR[f"{lab}|{k}"] = c; P(f"  bracket {lab:16s} {k:26s}: IN {c['IN']['L']:+.3f} OUT {c['OUT']['L']:+.3f} A {c['A']['L']:+.3f}")
for k in ("ZN4|0.034|canonical|h070",):
    c = TAB[k]["comb"]; P(f"  bracket units h0.70 native {k}: IN {c['IN']['L']:+.3f} OUT {c['OUT']['L']:+.3f} A {c['A']['L']:+.3f}")
nb = np.array([W[c['name']][0] for c in CL]) / max(W[c['name']][0] for c in CL) * 12
P(f"\nweights: n_bg proxy spans {nb.min():.1f}-{nb.max():.1f} arcmin^-2 (scaled to 12 at the lowest z; the paper: about 2-12)")
NOT_EVAL = not all(CHK.values())
P(f"checks {CHK}; NOT EVALUABLE: {NOT_EVAL}")
RES.update(checks=CHK, words=WORDS, table={k: v["comb"] for k, v in TAB.items()}, per_bin={k: v["per"] for k, v in TAB.items()}, brackets=BR, imputed=IMPUTED,
           K2=dict(magenta=pm.tolist(), magenta_res=rm, green=pg.tolist(), green_res=rg), footings_identical=foot_same)
json.dump(RES, open(os.path.join(HERE, f"cag4_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"cag4{TAG}.out"), "w").write("\n".join(LOG) + "\n")
