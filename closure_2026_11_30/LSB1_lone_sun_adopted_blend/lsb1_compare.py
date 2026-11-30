"""LSB1 C5: M2 (mpmath shooting) against M1 (relaxation, s_out 1e6 pc, npd 2000) at every T1 radius M2 reaches, and the
largest difference over M2's whole agreed profile. Also KA1 for M2 (raw shooting vs QX17C).
Criteria FROZEN_CRITERIA.md (a61670c4bb). kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
Usage: nice -n 10 python3 -I -B lsb1_compare.py <shoot json dir> -> lsb1_compare_<dir>.json/.out"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lsb1_core import *                                                     # noqa
from lsb1_run_helpers import continuation_solve

d = sys.argv[1]
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
QX = json.load(open(os.path.join(os.path.dirname(os.path.dirname(HERE)), "closure_2026_11_06", "QX17C_fd_spherical_solver",
                                 "qx17c.json")))
P(f"LSB1 C5 compare (shooting dir {d})")
for f in sorted(os.listdir(os.path.join(HERE, d))):
    if not f.startswith("lsb1_shoot_"): continue
    J = json.load(open(os.path.join(HERE, d, f)))
    foot, theta = J["foot"], float(J["theta"])
    a0, Lpc = FOOT[foot]
    S = LoneSun(foot, npd=2000, s_out_pc=1e6); continuation_solve(S, theta)
    prof = np.array([(p[0], p[1], p[2]) for p in J["profile"] if p[0] <= J["s_reach_agree_1e7"] and p[0] > 1e-6])
    m1 = S.ratio(prof[:, 0])
    dd = np.abs(prof[:, 1] - m1)
    pts = {"10 L*": 10.0, "100 L*": 100.0, "1000 L*": 1000.0, "1 kpc": 1e3 / Lpc, "3 kpc": 3e3 / Lpc, "10 kpc": 1e4 / Lpc}
    at = {}
    for k, x in pts.items():
        if x <= J["s_reach_agree_1e7"]:
            r2 = float(np.interp(np.log(x), np.log(prof[:, 0]), prof[:, 1])); r1 = float(S.ratio(np.array([x]))[0])
            at[k] = dict(M2=r2, M1=r1, diff=abs(r2 - r1))
        else:
            at[k] = None
    dmax = float(dd[prof[:, 0] > 1].max())
    key = f"{foot}|theta {J['theta']}"
    RES[key] = dict(s_reach=J["s_reach_agree_1e7"], dps=J["dps"], at=at, max_diff_profile=dmax,
                    C5_PASS=bool(all(v["diff"] <= 1e-4 for v in at.values() if v) and dmax <= 1e-4))
    P(f"[{key}] dps {J['dps']}: M2 reaches {J['s_reach_agree_1e7']:.1f} L*; max |M2 - M1| over its profile (s > 1) {dmax:.1e}; "
      + "; ".join(f"{k}: {v['M2']:.6f} vs {v['M1']:.6f}" if v else f"{k}: not reached" for k, v in at.items())
      + f" -> C5 {'PASS' if RES[key]['C5_PASS'] else 'FAIL'}")
    if theta == 0:
        qx = QX[foot]["base"]["sun_g_over_gS_1_3_10_30_100_1000_Lstar"][-1]
        r2 = float(np.interp(np.log(1000.0), np.log(prof[:, 0]), prof[:, 1]))
        RES[key]["KA1_M2"] = dict(M2_1000=r2, qx17c=qx, PASS=bool(abs(r2 - qx) <= 1e-3))
        P(f"   KA1 for M2: raw shooting at 1e3 L* {r2:.4f} vs QX17C {qx:.4f} -> {'PASS' if abs(r2 - qx) <= 1e-3 else 'FAIL'}")
json.dump(RES, open(os.path.join(HERE, f"lsb1_compare_{d}.json"), "w"), indent=1)
open(os.path.join(HERE, f"lsb1_compare_{d}.out"), "w").write("\n".join(OUT) + "\n")
