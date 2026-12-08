#!/usr/bin/env python3
"""DLC1 departure D7 (post hoc, after K2 failed by kappa absorption): shaped plant. D1 with v_perp x 1.10 only for
pairs with g_N < a0_canonical (deep pairs); bite line: gamma-hat rises by > 2 sigma_fit(D1) on both footings.
DLC1_K2B_MUTATE=1 plants x 1.00 (must NOT bite). python3 -I -B dlc1_k2b.py"""
import sys; sys.dont_write_bytecode = True
import csv, json, os
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import dlc1
P = dlc1.pipe()
fac = 1.00 if os.environ.get("DLC1_K2B_MUTATE") == "1" else 1.10
name = "K2b_MUTATE_x1p00" if fac == 1.00 else "K2b_D1_deep_x1p10"
rows = list(csv.DictReader(open(dlc1.ROWS / "D1.csv")))
n_deep = 0
with open(dlc1.ROWS / f"{name}.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n"); w.writerow(dlc1.COLS)
    for r in rows:
        s = float(r["sep_kAU"]) * dlc1.KAU; mt = float(r["M1_msun"]) + float(r["M2_msun"])
        gN = dlc1.G_SI * mt * dlc1.MSUN / s**2
        deep = gN < P.A0_CAN; n_deep += deep
        w.writerow([r["sep_kAU"], repr(float(r["v_perp_kms"]) * (fac if deep else 1.0)), r["M1_msun"], r["M2_msun"], r["d_pc"]])
dlc1.fit_one(name)
k = dlc1.read_fit(name); d1 = dlc1.read_fit("D1")
out = {"name": name, "factor": fac, "deep_pairs": int(n_deep), "fit": k, "D1": d1,
       "bite": {f: ("BITES" if k[f][0] - d1[f][0] > 2 * d1[f][1] else "DOES NOT BITE") for f in ("canonical", "alt")}}
json.dump(out, open(HERE / f"dlc1_{name}.json", "w"), indent=1); print(json.dumps(out, indent=1))
