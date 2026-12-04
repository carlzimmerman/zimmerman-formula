#!/usr/bin/env python3
"""MWK1 D1 calibration: KZD1's own main re-run with nu_mono (kzd1_rerun_mono/) against KZD1's stored kzd1_dr4.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mwk1_core as C
a = json.load(open(os.path.join(HERE, "kzd1_rerun_mono", "kzd1_dr4.json")))
b = json.load(open(os.path.join(C.ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json")))
lines, ok = [], True
for k in ("labels", "primary_detail", "headline", "Kz_grid", "Kz_grid_total", "scalars", "systematics"):
    d = C.compare(a[k], b[k]); same = (a[k] == b[k]) if k == "labels" else True
    good = d < 1e-4 and same; ok &= good
    lines.append(f"  [{'PASS' if good else 'FAIL'}] R-KZD1 (D1) {k}: max rel dev {d:.2e}" + (f"; labels identical {same}" if k == "labels" else ""))
lines.append(f"R-KZD1 (D1) calibration: {'PASS' if ok else 'FAIL'}")
print("\n".join(lines)); open(os.path.join(HERE, "mwk1_calib_kzd1.out"), "w").write("\n".join(lines) + "\n")
