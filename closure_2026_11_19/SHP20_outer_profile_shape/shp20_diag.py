#!/usr/bin/env python3
"""SHP20 diagnosis read-out: why form B's outer DeltaSigma is steep (record's chain, f* 0.034, canonical, gas +0.005).
Reads cache_jobs/DIAG_0.034.json (this lane) and X7's per-cluster npz (read only); LCDM NFW from catalogue M500 as RT20. Writes shp20_diag.out/.json."""
import json, os, numpy as np
from colossus.cosmology import cosmology
from colossus.halo import mass_adv, profile_nfw
HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.join(os.path.dirname(os.path.dirname(HERE)), "rebuild_2026_10_22")
O = json.load(open(os.path.join(HERE, "cache_jobs", "DIAG_0.034.json"))); X = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"))
Mg = np.asarray(X["Mgas500"], float); T3 = np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3])); zc = np.asarray(X["z"], float); M500 = np.asarray(X["M500"], float) * 1e13
RD = np.array([0.30, 0.46, 0.67, 0.98, 1.42, 2.06, 3.0, 4.5, 6.0]); MS = 1.98847e30
OUT = []; RES = {}
def P(s=""): print(s); OUT.append(s)
cosmo = cosmology.setCosmology("planck18"); H = cosmo.h
P("SHP20 diagnosis (record chain, f* 0.034, canonical, gas +0.005); kappa = 1/2 FITTED; not theory closed")
for hk in ("h0672", "h0686"):
    R = [r for r in O["shp20"] if r["hk"] == hk and r["foot"] == "canonical" and "v_b" in r]
    idx = np.array([r["i"] for r in R]); sel = T3[idx] == 2
    for lab, s_ in (("M3", sel), ("M2", T3[idx] == 1), ("Mall", np.ones(len(R), bool))):
        Rs = [r for r, k in zip(R, s_) if k]
        vb, vi, vr = (np.array([r[k] for r in Rs]).sum(0) for k in ("v_b", "v_in", "v_rec"))
        P(f"\n{hk} {lab} (N {len(Rs)}): stacked W-weighted DeltaSigma per bin (bins 0-7, 0.15-3 Mpc), share of the record's total:")
        P("  baryons            " + " ".join(f"{x:6.3f}" for x in vb / vr))
        P("  cold inside R2     " + " ".join(f"{x:6.3f}" for x in (vi - vb) / vr))
        P("  cold beyond R2     " + " ".join(f"{x:6.3f}" for x in (vr - vi) / vr))
        P("  log-slope of total ΔΣ between bins: " + " ".join(f"{x:+.2f}" for x in np.diff(np.log(vr)) / np.diff(np.log(np.sqrt(np.logspace(np.log10(0.15), np.log10(3), 9)[:-1] * np.logspace(np.log10(0.15), np.log10(3), 9)[1:])))))
        RES[f"{hk}|{lab}|share"] = dict(b=(vb / vr).tolist(), cin=((vi - vb) / vr).tolist(), cout=((vr - vi) / vr).tolist())
    # mass profiles, M3 medians
    Rs = [r for r, k in zip(R, sel) if k]; i3 = np.array([r["i"] for r in Rs])
    Mb = np.array([r["Mb_r"] for r in Rs]) / MS; Mc = np.array([r["Mc_rec"] for r in Rs]) / MS; R2 = np.array([r["R2_mpc"] for r in Rs]); rta = np.array([r["rta_mpc"] for r in Rs]); R5 = np.array([r["R500_mpc"] for r in Rs])
    Ml = []
    for i in i3:
        M200h, r200, c = mass_adv.changeMassDefinitionCModel(M500[i] * H, zc[i], "500c", "200c", c_model="duffy08"); p = profile_nfw.NFWProfile(M=M200h, c=c, z=zc[i], mdef="200c")
        Ml.append([p.enclosedMass(r * 1e3 * H) / H for r in RD])                    # colossus: physical kpc/h
    Ml = np.array(Ml)
    P(f"\n{hk} M3 medians: R500 {np.median(R5):.2f}, fair-share R2 {np.median(R2):.2f}, r_ta {np.median(rta):.2f} Mpc; record M2 (fair share) {np.median([r['M2'] for r in Rs]) / MS:.3e}, LCDM M200c (cat. M500, Duffy08) {np.median(Ml[:, 0] * 0 + [mass_adv.changeMassDefinitionCModel(M500[i] * H, zc[i], '500c', '200c', c_model='duffy08')[0] / H for i in i3]):.3e}")
    P("  r [Mpc]                 " + " ".join(f"{x:8.2f}" for x in RD))
    P("  form B M_b      [Msun]  " + " ".join(f"{x:8.2e}" for x in np.median(Mb, 0)))
    P("  form B M_cold   [Msun]  " + " ".join(f"{x:8.2e}" for x in np.median(Mc, 0)))
    P("  form B total    [Msun]  " + " ".join(f"{x:8.2e}" for x in np.median(Mb + Mc, 0)))
    P("  LCDM NFW total  [Msun]  " + " ".join(f"{x:8.2e}" for x in np.median(Ml, 0)))
    P("  ratio formB/LCDM median " + " ".join(f"{x:8.2f}" for x in np.median((Mb + Mc) / Ml, 0)))
    dlb = np.diff(np.log(np.median(Mb + Mc, 0))) / np.diff(np.log(RD)); dll = np.diff(np.log(np.median(Ml, 0))) / np.diff(np.log(RD))
    P("  dlnM/dlnr formB (mid)   " + " ".join(f"{x:8.2f}" for x in dlb)); P("  dlnM/dlnr LCDM  (mid)   " + " ".join(f"{x:8.2f}" for x in dll))
    sh = (Mb + Mc)[:, 5:7] - (Mb + Mc)[:, 4:5]; shl = Ml[:, 5:7] - Ml[:, 4:5]
    P(f"  shell mass 1.42-2.06 / 1.42-3.0 Mpc: form B {np.median(sh[:, 0]):.2e} / {np.median(sh[:, 1]):.2e}; LCDM 1-halo {np.median(shl[:, 0]):.2e} / {np.median(shl[:, 1]):.2e}; ratio {np.median(sh[:, 0]) / np.median(shl[:, 0]):.2f} / {np.median(sh[:, 1]) / np.median(shl[:, 1]):.2f}")
    P(f"  inside 1.42 Mpc: form B {np.median((Mb + Mc)[:, 4]):.2e}, LCDM {np.median(Ml[:, 4]):.2e}, ratio {np.median((Mb + Mc)[:, 4] / Ml[:, 4]):.2f}")
    P(f"  cold share of the record at R2 / r_ta: M_c(R2)/X M_b(R2) {np.median([r['Mc_rec'][0] * 0 + 1 for r in Rs]):.2f} (by construction); M_c(6 Mpc)/Mfair {np.median(Mc[:, -1] * MS / np.array([r['Mfair'] for r in Rs])):.2f}")
    P(f"  cold density just inside R2 / mean rho inside R2 (median): {np.median([r['rhoR2'] / (r['M2'] / (4 / 3 * np.pi * (r['R2_mpc'] * 3.0857e22) ** 3)) for r in Rs]):.3f}")
    RES[f"{hk}|M3|mass"] = dict(r=RD.tolist(), Mb=np.median(Mb, 0).tolist(), Mc=np.median(Mc, 0).tolist(), lcdm=np.median(Ml, 0).tolist())
json.dump(RES, open(os.path.join(HERE, "shp20_diag.json"), "w"), indent=1); open(os.path.join(HERE, "shp20_diag.out"), "w").write("\n".join(OUT) + "\n")
