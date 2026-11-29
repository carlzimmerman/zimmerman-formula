#!/usr/bin/env python3
"""OCS1 K1: the portable predictor (ocs1_formb.py) against the record's M3 (top MGAS500 tercile) 2.06-3 Mpc bin.
Record (M3A1, h 0.672, f* 0.034, gas +0.005): A 1.61 data, pred 0.93 -> pred / data 0.578; data 37.4 Msun/pc^2 (RT20's disclosed stack).
Stack here: per-cluster W = 1/E^2 (X7 npz, h 0.672) at the bin's geometric centre, no reduced shear, no miscentring (M3A1: < 0.04 in Z)."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ocs1_formb as F
M = np.load(os.path.join(F.RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"))
E = fits = F.fits.open(os.path.join(F.REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data
idx = {str(s).strip(): k for k, s in enumerate(E["NAME"])}
names = [str(x).strip() for x in M["name"]]; R500 = np.array([float(E["R500"][idx[n]]) / 1e3 for n in names])
Mg = np.asarray(M["Mgas500"], float); T3M = np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3])); h = 0.672; hi = 1
EDGES = np.logspace(np.log10(0.15), np.log10(3.0), 9); RC = np.sqrt(EDGES[1:] * EDGES[:-1])
out = {}
for rule in (False, True):
    for fs in (0.034, 0.0615):
        P = np.zeros((len(names), 8)); ok = np.zeros(len(names), bool)
        for i, n in enumerate(names):
            if T3M[i] != 2: continue
            z = float(M["z"][i]); q = F.qd(z, h); mg = float(E["MGAS500"][idx[n]]) * 1e11 * 10 ** 0.005 * q ** 2.5
            try:
                R, ds, _ = F.formb_profile(mg, R500[i] * q, z, fs, rule); P[i] = F.dsig_at(R, RC, ds); ok[i] = True
            except RuntimeError: pass
        W = np.where(M["E"][:, hi] < 1e8, 1 / M["E"][:, hi] ** 2, 0) * ok[:, None]
        pred = (W * P).sum(0) / W.sum(0); data = (W * M["D"][:, hi]).sum(0) / W.sum(0)
        out[f"{'OTA1' if rule else 'ZN4'}|{fs}"] = dict(pred=pred.tolist(), data_raw=data.tolist(), n=int(ok.sum()))
        print(("OTA1 rule" if rule else "ZN4 base "), fs, "N", int(ok.sum()), "pred bins 6,7:", pred[6:].round(2), "raw data:", data[6:].round(2),
              "pred7/37.4 =", round(pred[7] / 37.4, 3), "(record 0.578 base)", flush=True)
json.dump(out, open(os.path.join(F.HERE, "ocs1_k1.json"), "w"), indent=1)
