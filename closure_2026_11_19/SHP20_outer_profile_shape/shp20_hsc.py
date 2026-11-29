#!/usr/bin/env python3
"""SHP20 amendment A1: the HSC key. OCS1's frozen chain (ocs1_formb.py imported read-only from its folder; nothing written there),
its cold-mass function wrapped by this lane's shp20_rules.py; OCS1's band statistics, data conversion, masses and samples copied verbatim
from ocs1_grade.py. Writes shp20_hsc.out / shp20_hsc.json here only.
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OCS = os.path.join(os.path.dirname(HERE), "OCS1_independent_outer_cluster_shear")
sys.path.insert(0, OCS); sys.dont_write_bytecode = True
import ocs1_formb as F
H = 0.70; LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
RULES = open(os.path.join(HERE, "shp20_rules.py")).read(); CUR = {"cfg": None}; _orig_cold = F.cold_fn
def cold_fn(pp, z, rule):
    if CUR["cfg"] is None: return _orig_cold(pp, z, False)
    W = dict(F.NZ); W.update(SHP_CFG=CUR["cfg"], NX={"MPC": F.MPC}); exec(RULES, W)
    return W["zn1_fn"]("canonical", "A_c2b_refit", pp, z)
F.cold_fn = cold_fn
# ---- verbatim from ocs1_grade.py (form B part)
def rho_c_cat(z): return 2.775e11 * H ** 2 * (0.3 * (1 + z) ** 3 + 0.7)
def r500_cat(M, z): return (3 * M / (4 * math.pi * 500 * rho_c_cat(z))) ** (1 / 3)
def formb(M500_sz, z, fgas, fs, rule, R):
    q = F.qd(z, 0.672); mg = fgas * M500_sz * q ** 2.5; r5 = r500_cat(M500_sz, z) * q
    Rp, ds, _ = F.formb_profile(mg, r5, z, fs, rule); return F.dsig_at(Rp, R, ds)
def stat(R, d, s, p, lo, hi, near=2.5):
    m = (R >= lo) & (R <= hi)
    if not m.any(): m = np.zeros_like(R, bool); m[np.argmin(abs(np.log(R / near)))] = True
    w = 1 / s[m] ** 2; L = math.log10((w * d[m]).sum() / (w * p[m]).sum()); Z = float((w * (d[m] - p[m])).sum() / math.sqrt(w.sum()))
    sL = float(math.sqrt(1 / w.sum()) / ((w * d[m]).sum() / w.sum()) / math.log(10)); Rw = float(math.exp((w * np.log(R[m])).sum() / w.sum()))
    return dict(L=L, Z=Z, sL=sL, n=int(m.sum()), R=Rw, d=float((w * d[m]).sum() / w.sum()), p=float((w * p[m]).sum() / w.sum()), pts=R[m].round(3).tolist())
def band_stats(R, d, s, p):
    o = stat(R, d, s, p, 1.9, 3.3); mid = stat(R, d, s, p, 0.8, 1.6, near=1.2); an = stat(R, d, s, p, 0.5, 1.4, near=0.9)
    sl_d = math.log(o["d"] / mid["d"]) / math.log(o["R"] / mid["R"]); sl_p = math.log(o["p"] / mid["p"]) / math.log(o["R"] / mid["R"])
    return dict(out=o, mid=mid, anchor=an, slope_data=sl_d, slope_pred=sl_p, anchored=o["L"] - an["L"])
def load(name, z):
    a = np.loadtxt(os.path.join(OCS, f"data_{name}.csv"), delimiter=",", ndmin=2)
    return a[:, 0] / ((1 + z) * H), a[:, 1] * H * (1 + z) ** 2, a[:, 2] * H * (1 + z) ** 2
D1 = [("D1_z1", 0.324, 2.41e14 / H, 1.3), ("D1_z2", 0.567, 2.39e14 / H, 1.6), ("D1_z3", 0.878, 2.09e14 / H, 1.6)]
PL = [(0.291, 5.87), (0.502, 5.23), (0.089, 2.07), (0.302, 4.92), (0.278, 7.33), (0.270, 5.18), (0.092, 2.24), (0.139, 4.31), (0.184, 3.96),
      (0.327, 5.27), (0.203, 4.60), (0.270, 5.78), (0.332, 4.87), (0.151, 3.43), (0.357, 5.48), (0.134, 5.54), (0.229, 4.10), (0.059, 1.93)]
PL = [(z, m * 1e14 / H) for z, m in PL]; ZEFF2 = 0.24
FG = (0.100, 0.120, 0.145); FS = (0.034, 0.0615)
def word1(o): return "STILL FAILS" if (o["Z"] > 2 and o["L"] >= 0.12) else "PASSES" if abs(o["Z"]) <= 2 else "FAILS LOW" if o["Z"] < -2 else "NO VERDICT (over 2, excess < 0.12 dex)"
# ---- run
CFG = json.load(open(os.path.join(HERE, "shp20_cfg.json"))); JOBS = ["REC"] + [k for k in ("C1", "C2", "C3", "C4") if k in CFG]
SETS = [(n, z, (lambda fg, fs, R, z=z, M=M: formb(M, z, fg, fs, False, R))) for n, z, M, B in D1]
SETS.append(("D2", ZEFF2, lambda fg, fs, R: sum(formb(M, z, fg, fs, False, R) for z, M in PL) / len(PL)))
DATA = {n: load(n, z) for n, z, _ in SETS}
RES = {}
for jb in JOBS:
    CUR["cfg"] = None if jb == "REC" else {k: v for k, v in CFG[jb].items() if k != "diag"}
    RES[jb] = {}
    for n, z, pf in SETS:
        R, d, s = DATA[n]
        for fs in FS:
            for fg in FG:
                b = band_stats(R, d, s, pf(fg, fs, R)); o = b["out"]
                RES[jb][f"{n}|{fs}|{fg}"] = dict(L=o["L"], sL=o["sL"], Z=o["Z"], anchored=b["anchored"], Z_anch=b["anchored"] / o["sL"], slope_data=b["slope_data"], slope_pred=b["slope_pred"], word=word1(o))
    # D1 combined (OCS1's inverse variance on L_out)
    for fs in FS:
        for fg in FG:
            o = [RES[jb][f"{n}|{fs}|{fg}"] for n, *_ in D1]; w = np.array([1 / x["sL"] ** 2 for x in o])
            L = float((w * np.array([x["L"] for x in o])).sum() / w.sum()); A = float((w * np.array([x["anchored"] for x in o])).sum() / w.sum()); sL = float(1 / math.sqrt(w.sum()))
            RES[jb][f"D1comb|{fs}|{fg}"] = dict(L=L, sL=sL, Z=L / sL, anchored=A, Z_anch=A / sL)
# ---- KA-H: REC against OCS1's stored ZN4 numbers
ST = json.load(open(os.path.join(OCS, "ocs1_results.json")))["sets"]; ka = 0.0
for n, *_ in SETS:
    c = ST[n]["cells"]["ZN4|0.034|0.12"]; r = RES["REC"][f"{n}|0.034|0.12"]; ka = max(ka, abs(c["out"]["L"] - r["L"]), abs(c["anchored"] - r["anchored"]))
KAH = ka <= 0.002
P(f"SHP20 HSC key (amendment A1), OCS1's chain; kappa = 1/2 and X FITTED; not theory closed. KA-H REC vs OCS1 stored ZN4 (f* 0.034, f_gas 0.12): max |d| {ka:.2e} dex: {'PASS' if KAH else 'FAIL'}")
BRK = {}
for jb in JOBS:
    P(f"\n{jb}:")
    br = []
    for n in [s[0] for s in SETS] + ["D1comb"]:
        for fs in FS:
            r = RES[jb][f"{n}|{fs}|0.12"]; r0 = RES["REC"][f"{n}|{fs}|0.12"]
            P(f"  {n:7s} f* {fs:<6}: L_out {r['L']:+.3f} +- {r['sL']:.3f} (Z {r['Z']:+.2f}) {r.get('word', ''):12s} anchored {r['anchored']:+.3f} (Z_anch {r['Z_anch']:+.2f})"
              + (f" slope data {r['slope_data']:+.2f} pred {r['slope_pred']:+.2f}" if 'slope_pred' in r else "") + f"  [frac bracket L {RES[jb][f'{n}|{fs}|0.1']['L']:+.3f} / {RES[jb][f'{n}|{fs}|0.145']['L']:+.3f}]")
            if n != "D1comb" and r["sL"] <= 0.12 and abs(r["Z_anch"]) > 2 and abs(r0["Z_anch"]) <= 2: br.append(f"SHAPE {n} f* {fs}" + (" [D2, K3-fails]" if n == "D2" else ""))
            if n != "D1comb" and r0.get("word") == "PASSES" and r.get("word") != "PASSES": br.append(f"LEVEL {n} f* {fs} ({r['word']})" + (" [D2, K3-fails]" if n == "D2" else ""))
    BRK[jb] = sorted(set(br)); P(f"  HSC breaks: {BRK[jb] or 'none'}; HSC SHAPE BREAK (D1, blocks the label): {any(b.startswith('SHAPE D1') for b in BRK[jb])}")
json.dump(dict(KAH=KAH, ka=ka, res=RES, breaks=BRK), open(os.path.join(HERE, "shp20_hsc.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "shp20_hsc.out"), "w").write("\n".join(LOG) + "\n")
