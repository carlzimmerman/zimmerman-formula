#!/usr/bin/env python3
"""QSG2 summary (reads the stage outputs; computes nothing graded): latest seed redshift per channel and target, and
the mu_K lines in one table. kappa = 1/2 FITTED; not theory closed. Adopts nothing.  Usage: python3 qsg2_report.py"""
import json, math
import numpy as np
from scipy.optimize import brentq
import qsg2_lib as L

log = L.Log(L.HERE / "qsg2_report.out"); log(f"QSG2 summary. {L.NOTE}")
r = json.load(open(L.HERE / "qsg2_results.json")); m = json.load(open(L.HERE / "qsg2_results_MUTATE.json"))
log(f"KA gates all pass: {r['all_KA_pass']}; MUTATE pass: {m['MUTATE_pass']} (flips {m['mutate_flips']})")
out = {"note": L.NOTE, "latest_seed_z": {}}
for name in ("canonical", "alt", "lcdm"):
    s = L.camb_spectra(name); t_obs = float(s["t_obs"])
    for Ms, ch in ((1e2, "LIGHT"), (1e4, "HEAVY-4"), (1e5, "HEAVY-5")):
        for D in L.DUTIES:
            for tg in L.TARGETS:
                ts = t_obs - L.T_E * math.log(10 ** tg / Ms) / D
                zs = None if ts <= float(L.t_of_z(s, 80.0)) else brentq(lambda z: float(L.t_of_z(s, z)) - ts, 5.0, 80.0)
                out["latest_seed_z"][f"{name}|{ch}|D{D}|{tg}"] = zs
    log(f"{name}: latest seed z for 10^7.3 at D 1: " + ", ".join(
        f"{ch} {out['latest_seed_z'][f'{name}|{ch}|D1.0|7.3']:.2f}" for ch in ("LIGHT", "HEAVY-4", "HEAVY-5")))
for foot in ("canonical", "alt"):
    log(f"-- {foot}")
    for ch, lab in r["labels"][foot].items():
        t = r["cold"][foot]["timing"]
        log(f"  {ch}: TIMING {lab['TIMING']}, vs LCDM {lab['vs_LCDM']}; z_first {t[f'{ch}|1e-05']['z_first']} / {t[f'{ch}|0.0001']['z_first']} "
            f"(LCDM {r['lcdm']['timing'][f'{ch}|1e-05']['z_first']} / {r['lcdm']['timing'][f'{ch}|0.0001']['z_first']})")
        for br in ("poly", "tpa1", "tpa1all"):
            mm = [r["scan"][foot]["mu_min"][f"{br}|{ch}|{nl:g}"] for nl in L.NLRD]
            log(f"     {br:8s} mu_K,min {mm[0]['mu_min']:.3g} / {mm[1]['mu_min']:.3g} -> {mm[0]['word']} / {mm[1]['word']}; "
                f"tie at >= {r['scan'][foot]['mu_tie'][f'{br}|{ch}|1e-05']} / {r['scan'][foot]['mu_tie'][f'{br}|{ch}|0.0001']}")
    for br in ("poly", "tpa1"):
        for mu in (2.512e4, 8.9e6):
            j = int(np.argmin(np.abs(np.log(np.array(L.MU_GRID)) - math.log(mu))))
            c = r["scan"][foot]["cells"][f"{br}|{L.MU_GRID[j]:.6e}"]
            log(f"  {br} at grid mu {L.MU_GRID[j]:.3g} (nearest the {mu:.3g} line), n 1e-4: " + "; ".join(
                f"{ch} z {c[f'{ch}|0.0001']['z_first']} logM {c[f'{ch}|0.0001']['logM_D1'] and round(c[f'{ch}|0.0001']['logM_D1'], 2)}" for ch in ("LIGHT", "HEAVY-4", "HEAVY-5")))
json.dump(out, open(L.HERE / "qsg2_report.json", "w"), indent=1)
log.close()
