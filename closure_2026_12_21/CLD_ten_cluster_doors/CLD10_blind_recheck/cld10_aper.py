#!/usr/bin/env python3
"""CLD10 aperture rows: GLC3's stored M1 rows and star variants, an own per-cluster check for LoCuSS, CCCP, XXL and X-COP, the correlation of clusters shared by LoCuSS and CCCP,
and standard cosmology's row for every aperture sample and eFEDS.   python3 -I cld10_aper.py -> rows_aper.json, rows_aper.out"""
import os, sys, json, math, re; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np, cld10_model as M
from colossus.halo import profile_nfw, concentration
NOV = M.NOV; OUT = []; J = lambda *p: json.load(open(os.path.join(NOV, *p))); G = J("GLC3_where_the_gas_went", "glc3_results.json"); S = J("CAG2_per_cluster_lensing_amplitude", "cag2_samples.json"); X = J("SBC1_cluster_stellar_budget", "sbc1_stars.json")["xcop"]["per"]; E = M.E
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
FB = 0.157; T = {}; key = {"LoCuSS": "S1", "CCCP": "S2", "CLASH": "S3", "XXL": "S4"}
rc = lambda z: 3 * (70e3 / 3.0857e22) ** 2 * E["cosmo"].Ez(z) ** 2 / (8 * math.pi * 6.674e-11) * 3.0857e22 ** 3 / 1.989e30; r500 = lambda m, z: (m / (500 * rc(z) * 4 / 3 * math.pi)) ** (1 / 3)
def stored(d, h, v="R2M1|primary"): return d[f"{v}|canonical|{h}"]
for n in ("LoCuSS", "CCCP", "CLASH", "XXL", "SPT", "eFEDS 2e14", "eFEDS 5e13"):
    d = G["cag2"][key[n]] if n in key else G["spt"] if n == "SPT" else G["efeds"]["2e+14|0.35" if "2e14" in n else "5e+13|0.35"]
    T[n] = {str(h): dict(L=stored(d, h)["L"], s=stored(d, h)["sL"]) for h in (.672, .686)}; b = stored(d, .672)["L"]
    T[n]["resp"] = dict(star=(stored(d, .672, "R2M1|imf1.5")["L"] - b) / .17609, rec=b - stored(d, .672, "base|primary")["L"], p24=(stored(d, .672, "R2P24|primary")["L"] - b) if "R2P24|primary|canonical|0.672" in d else None)
r = G["record"]["REC"]; T["X-COP"] = {str(h): dict(L=r["R2M1|primary"]["xcop"]["canonical"]["mean"], s=r["R2M1|primary"]["xcop"]["canonical"]["rms"] / 12 ** .5) for h in (.672, .686)}
T["X-COP"]["resp"] = dict(star=(r["R2M1|imf1.5"]["xcop"]["canonical"]["mean"] - T["X-COP"]["0.672"]["L"]) / .17609, rec=T["X-COP"]["0.672"]["L"] - r["base|primary"]["xcop"]["canonical"]["mean"], p24=r["R2P24|primary"]["xcop"]["canonical"]["mean"] - T["X-COP"]["0.672"]["L"])
# own per-cluster masses inside the sample's aperture (form B, M1 gas) and the same for standard cosmology
lk = np.median([c["LK"] * .75 / 100 / c["Mgas"] for c in S["S1"] if c["LK"]]); own = {}; per = {}
def nm(c): return re.sub(r"^A0*", "A", c["name"].replace("Abell", "A").replace(" ", "").upper())
def sample(n):
    out = []
    for c in ([dict(name=k, **v) for k, v in X.items()] if n == "X-COP" else S[key[n]]):
        z = c["z"]
        if n == "X-COP": rap = r500(c["M500"], z); mg, ml, fs, yb, r5 = c["Mgas500"], c["M500"], c["fs_primary"], .9, rap
        elif n in ("LoCuSS", "CCCP"): ml = c["M_lens"] * 1e14; rap = c.get("r500") or r500(ml, z); r5 = rap; mg = c["Mgas"] * 1e14; yb = .9; fs = (c["LK"] * .75e12 / mg if c["LK"] else lk) if n == "LoCuSS" else M.mstar(ml, z) / mg
        elif n == "XXL": rap = r5 = c["r500MT"]; mg = c["Mgas"] * 1e14; yb = .9; ml = NM(c["M200c"] * 1e14, c["c200c"], z, rap); fs = M.mstar(max(c["M500_HSC"], .05) * 1e14, z) / mg
        elif n == "CLASH":
            if c["dropped"]: continue
            rap = c["r2500X"]; mg = c["Mgas2500"] * 1e14; ml = NM(c["M200c"] * 1e14, c["c200c"], z, rap); fs = .12; yb = .85; r5 = c["r500X"]
        out.append((nm(c), z, mg, ml, fs, rap, r5, yb))
    return out
def NM(m200, c200, z, rr): return float(profile_nfw.NFWProfile(M=m200 * .7, c=c200, z=z, mdef="200c").enclosedMass(rr * 700.)) / .7
rng = np.random.default_rng(10)
for n in ("LoCuSS", "CCCP", "XXL", "X-COP", "CLASH"):
    s = sample(n); T[n]["n"] = len(s); T[n]["z"] = float(np.median([a[1] for a in s])); T[n]["Mg"] = float(np.median([a[2] for a in s]))
    for h in (.672, .686):
        q = np.array([M.F.qd(a[1], h) for a in s]); ml = np.array([a[3] for a in s]); lc = np.array([a[2] * (1 + a[4]) / (a[7] * FB) for a in s]) * q ** 1.5; i = rng.integers(0, len(s), (2000, len(s)))
        T[n][str(h)].update(Lc=float(np.mean(np.log10(ml / lc))) if n == "X-COP" else math.log10(ml.sum() / lc.sum()), Lc_s=float(np.std(np.log10(ml / lc)) / len(s) ** .5) if n == "X-COP" else float(np.std(np.log10(ml[i].sum(1) / lc[i].sum(1)))))
        if n != "CLASH" and h == .672:
            pb = np.array([M.aperture(a[2], a[6], a[1], a[4], h, a[5]) for a in s]); pg = np.array([M.aperture(a[2] * 10 ** .04, a[6], a[1], a[4], h, a[5]) for a in s])
            f = (lambda p: float(np.mean(np.log10(ml / p)))) if n == "X-COP" else (lambda p: math.log10(ml.sum() / p.sum())); own[n] = f(pb); T[n]["resp"]["gas"] = (f(pg) - f(pb)) / .04; per[n] = {a[0]: math.log10(a[3] / b) for a, b in zip(s, pb)}
            P(f"{n:7s} n {len(s):2d} own per-cluster row {own[n]:+.3f} against stored {T[n]['0.672']['L']:+.3f} +- {T[n]['0.672']['s']:.3f}; response to gas {T[n]['resp']['gas']:+.2f}")
sh = sorted(set(per["LoCuSS"]) & set(per["CCCP"])); a = np.array([per["LoCuSS"][k] for k in sh]); b = np.array([per["CCCP"][k] for k in sh]); P(f"LoCuSS and CCCP share {len(sh)} clusters: correlation of the two log ratios {np.corrcoef(a, b)[0, 1]:+.2f}, mean difference {np.mean(a - b):+.3f} +- {np.std(a - b, ddof=1) / len(sh) ** .5:.3f}")
T["shared_corr"] = float(np.corrcoef(a, b)[0, 1]); T["CLASH"]["resp"]["gas"] = -1.05; T["SPT"]["resp"]["gas"] = -1.1 - 0.0; c5 = J("CAG5_efeds_spt_lensing_amplitude", "cag5_results.json"); T["eFEDS 2e14"]["resp"]["gas"] = -1.25; T["eFEDS 5e13"]["resp"]["gas"] = -1.25
# eFEDS and SPT for standard cosmology, with the same distance scaling as the other rows
rb = np.logspace(math.log10(.5 / .7), math.log10(3.05), 40)
def band(m, z): return float(np.mean(profile_nfw.NFWProfile(M=m * .7, c=concentration.concentration(m * .7, "500c", z, model="diemer15"), z=z, mdef="500c").deltaSigma(rb * 700.)))
for n, m in (("eFEDS 2e14", 2e14), ("eFEDS 5e13", 5e13)):
    z = .35; mg = 1.08e13 * math.exp(1.19 * math.log(m / 2e14)); fs = M.mstar(m, z) / mg; mw = .903 * math.exp(-.057 * math.log(m / (2e14 / .7)) - .474 * math.log(1.35 / 1.6)) * m; T[n].update(z=z, Mg=mg)
    for h in (.672, .686): T[n][str(h)]["Lc"] = math.log10(band(mw, z) / band(mg * (1 + fs) * M.F.qd(z, h) ** 1.5 / (.9 * FB), z))
sp = J("SBC1_cluster_stellar_budget", "sbc1_results.json")["cag5"]["SPT"]["lcdm"]["0.672"]["L"]; T["SPT"].update(z=.85, Mg=6e13)
for h in (.672, .686): T["SPT"][str(h)]["Lc"] = sp - 1.5 * math.log10(M.F.qd(.85, h))
for n in T:
    if n != "shared_corr": P(f"{n:10s} form B {T[n]['0.672']['L']:+.3f} / {T[n]['0.686']['L']:+.3f} +- {T[n]['0.672']['s']:.3f}; standard cosmology {T[n]['0.672']['Lc']:+.3f} / {T[n]['0.686']['Lc']:+.3f}; responses", {k: (None if v is None else round(v, 3)) for k, v in T[n]["resp"].items()})
json.dump(T, open(os.path.join(HERE, "rows_aper.json"), "w"), indent=1); open(os.path.join(HERE, "rows_aper.out"), "w").write("\n".join(OUT) + "\n")
