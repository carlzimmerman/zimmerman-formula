#!/usr/bin/env python3
"""OORT1E (DRAFT, NOT FILED): values COMPUTED FOR THIS ERRATUM FROM THE LANE'S ROUTINE, NOT LANE NUMBERS (departure D12).

Imports OORT1's `oort1_common.py` read-only (its bytes are checked equal to the blob on origin/main at the pin first) and
calls its own functions, unchanged:
  tensor(footing)                -> x_ext, y_extN, r_M, r_eq (the radius where the internal Newtonian field equals the
                                    external one, the start of the zone where the external field dominates), r_eq / r_M
  model_params('unscreened', ft) -> the shift of original 1/a, -2 (kbar - 1) W(0), kbar = K/GM * arcsin(sqrt d)/sqrt d
                                    (the lane's isotropic far-field depth; W(0) from the lane's Wfun at r -> 0)
  accel_pert(x, p, tide=False)   -> the tangential force at theta = 45 deg relative to GM / r^2, at 20,000 and 60,000 AU
Each canonical figure is first checked against the lane's own printed canonical figure (delta 0.2687, -9.6e-5 AU^-1,
0.20-0.21; version 1's ~7,000 AU); the run stops if any differs. Output: OORT1E_lane_routine_values.json / .out.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_lane_routine_values.py

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = "f7df5862b4"
LANE = "closure_2026_12_03/OORT1_oort_cloud_efe_test/oort1_common.py"
disk = open(os.path.join(ROOT, LANE), "rb").read()
pinb = subprocess.run(["git", "-C", ROOT, "show", f"{PIN}:{LANE}"], capture_output=True).stdout
if disk != pinb: sys.exit("STOP: the lane's oort1_common.py differs from origin/main at the pin")
spec = importlib.util.spec_from_file_location("oort1_common_ro", os.path.join(ROOT, LANE))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
import numpy as np

out = {"lane_routine": LANE, "lane_routine_sha256": hashlib.sha256(disk).hexdigest(), "pin": PIN,
       "label": "computed for this erratum from the lane's routine, not a lane number"}
for ft in ("canonical", "alt"):
    t = C.tensor(ft)
    p = C.model_params("unscreened", ft)
    kb = p["K_m"] / C.GM * C._kbar(p["delta_m"])
    W0 = float(C.Wfun(np.array([1e-9]), p["rc"])[0])
    tang = []
    for r in (20000.0, 60000.0):
        th = np.deg2rad(45.0)
        x = np.array([[r * np.cos(th), r * np.sin(th), 0.0]])
        a = C.accel_pert(x, p, tide=False)[0]
        rh = x[0] / r
        at = a - np.dot(a, rh) * rh
        tang.append(float(np.linalg.norm(at) / (C.GM / r ** 2)))
    out[ft] = dict(a0=float(C.A0[ft]), gext=float(C.GEXT_PHYS), x_ext=float(t["x_ext"]), y_extN=float(t["y_extN"]), r_M=float(t["r_M"]), r_eq=float(t["r_eq"]),
                   r_eq_over_r_M=float(t["r_eq"] / t["r_M"]), delta=float(t["delta"]), rc=float(p["rc"]),
                   kbar=float(kb), W0=W0, dinva=float(-2.0 * (kb - 1.0) * W0), tang_20k=tang[0], tang_60k=tang[1])
c = out["canonical"]
checks = [("delta canonical rounds to the lane's 0.2687", f"{c['delta']:.4f}" == "0.2687"),
          ("1/a shift canonical rounds to the lane's -9.6e-5", f"{c['dinva']:.1e}" == "-9.6e-05"),
          ("tangential force canonical rounds to the lane's 0.20-0.21", f"{c['tang_20k']:.2f}" == "0.20" and f"{c['tang_60k']:.2f}" == "0.21"),
          ("r_eq canonical rounds to version 1's ~7,000 AU", round(c["r_eq"], -3) == 7000.0)]
out["reproduces_lane_canonical"] = {k: bool(v) for k, v in checks}
lines = [f"{k}: {'yes' if v else 'NO'}" for k, v in checks]
for ft in ("canonical", "alt"):
    d = out[ft]
    lines.append(f"{ft}: x_ext {d['x_ext']:.4f}  y_extN {d['y_extN']:.4f}  r_M {d['r_M']:.1f} AU  r_eq {d['r_eq']:.1f} AU  r_eq/r_M {d['r_eq_over_r_M']:.4f}  "
                 f"rc {d['rc']:.1f} AU  kbar {d['kbar']:.5f}  d(1/a) {d['dinva']:.4e} AU^-1  tangential 45 deg {d['tang_20k']:.4f} (20 kAU) {d['tang_60k']:.4f} (60 kAU)")
lines.append("label: " + out["label"])
json.dump(out, open(os.path.join(HERE, "OORT1E_lane_routine_values.json"), "w"), indent=1, sort_keys=True)
open(os.path.join(HERE, "OORT1E_lane_routine_values.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
sys.exit(0 if all(v for _, v in checks) else 1)
