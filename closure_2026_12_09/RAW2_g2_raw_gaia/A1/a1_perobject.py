#!/usr/bin/env python3
"""RAW2 A1: (A1-P) per-pair re-derivation of the registered catalogue from raw rows with the frozen builder's own
formulas; (KMS1) the motion screen per pair, information only.  python3 -B a1_perobject.py"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
REL = os.path.join(REPO, "dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02")
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(REPO, "prep_2026", "gaia_dr4_prep", "catalog_builder"))
import build_catalog as BC  # noqa: E402  (read-only import of the frozen builder)

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
ANCHOR = {"canonical": 1.1614, "alt": 1.1917}
VSUN = np.array([11.1, 245.6, 7.8])     # km/s, Sun in the Galaxy's non-rotating frame (EXTERNAL, stated)
G, MSUN, AU = 6.674e-11, 1.989e30, 1.496e11


def main():
    rows = list(csv.DictReader(open(os.path.join(REL, "wide_binaries_dr4.csv"))))
    cat = {k: np.array([float(r[k]) for r in rows]) for k in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc",
                                                            "R_chance")}
    s1 = np.array([int(r["source_id1"]) for r in rows])
    s2 = np.array([int(r["source_id2"]) for r in rows])
    Z = np.load(os.path.join(REL, "stage_A_nss0.npz"))
    S = {k: Z[k] for k in Z.files}
    o = np.argsort(S["source_id"])
    a = o[np.searchsorted(S["source_id"], s1, sorter=o)]
    b = o[np.searchsorted(S["source_id"], s2, sorter=o)]
    found = (S["source_id"][a] == s1) & (S["source_id"][b] == s2)
    keep, flow, tab = BC.frozen_cuts(S, a, b, cat["R_chance"], {"third": np.zeros(len(a), bool)})
    out = {"pairs": len(rows), "both_stars_in_R0": int(found.sum())}
    worst = {}
    for k in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc"):
        rel = np.abs(tab[k] - cat[k]) / np.maximum(np.abs(cat[k]), 1e-30)
        worst[k] = float(np.max(rel[found]))
    out["worst_rel_difference"] = worst
    out["A1_P"] = "REPRODUCED" if found.all() and max(worst.values()) <= 1e-9 else "NOT REPRODUCED"
    # the frozen cut flow re-applied (cuts that need only raw columns; triple flag taken as passed: all 7,416 passed it)
    out["frozen_cuts_pass_on_raw"] = int(keep.sum())
    out["flow"] = flow

    # KMS1 beside: speed relative to the non-rotating frame
    ra, dec = np.radians(S["ra"][a]), np.radians(S["dec"][a])
    n = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)
    ea = np.stack([-np.sin(ra), np.cos(ra), 0 * ra], -1)
    ed = np.stack([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)], -1)
    d = cat["d_pc"]
    pma = 0.5 * (S["pmra"][a] + S["pmra"][b])
    pmd = 0.5 * (S["pmdec"][a] + S["pmdec"][b])
    vt = 4.74047e-3 * d[:, None] * (pma[:, None] * ea + pmd[:, None] * ed)          # equatorial, km/s
    # equatorial -> galactic rotation (IAU, J2000)
    Rg = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                   [0.4941094279, -0.4448296300, 0.7469822445],
                   [-0.8676661490, -0.1980763734, 0.4559837762]])
    rv1, rv2 = S["radial_velocity"][a].astype(float), S["radial_velocity"][b].astype(float)
    rv = np.where(np.isfinite(rv1) & np.isfinite(rv2), 0.5 * (rv1 + rv2), np.where(np.isfinite(rv1), rv1, rv2))
    has = np.isfinite(rv)
    vg_t = vt @ Rg.T + VSUN
    ng = n @ Rg.T
    v_full = np.linalg.norm(vg_t + np.nan_to_num(rv)[:, None] * ng, axis=1)
    v_min = np.linalg.norm(vg_t - np.sum(vg_t * ng, 1)[:, None] * ng, axis=1)
    v = np.where(has, v_full, v_min)
    Mt = cat["M1_msun"] + cat["M2_msun"]
    r = cat["sep_kAU"] * 1e3 * AU
    ks = {}
    for fo in ("canonical", "alt"):
        tauD = (G * Mt * MSUN / A0[fo] ** 3) ** 0.25
        vstar = {"TD": r / tauD / 1e3, "TC": r / (2.998e8 / A0[fo]) / 1e3, "TH": r / (1 / (67.4e3 / 3.0857e22)) / 1e3}
        res = {}
        for key, vs in vstar.items():
            Sg = 1.0 / (1.0 + (v / vs) ** 2)
            res[key] = dict(vstar_median_kms=float(np.median(vs)), S_max=float(Sg.max()), S_mean=float(Sg.mean()),
                            pooled_gamma_pred=float(1 + (ANCHOR[fo] - 1) * Sg.mean()))
        ks[fo] = res
    out["KMS1"] = dict(v_kms_percentiles={p: float(np.percentile(v, p)) for p in (0, 1, 5, 50, 95)},
                       pairs_with_rv=int(has.sum()), pairs_v_below_5kms=int((v < 5).sum()), readings=ks)
    json.dump(out, open(os.path.join(HERE, "a1_perobject.json"), "w"), indent=1, default=float)
    print(json.dumps({k: out[k] for k in ("pairs", "both_stars_in_R0", "worst_rel_difference", "A1_P",
                                          "frozen_cuts_pass_on_raw")}, indent=1))
    print(json.dumps(out["KMS1"], indent=1))


if __name__ == "__main__":
    main()
