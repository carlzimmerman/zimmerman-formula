#!/usr/bin/env python3
"""SHK3 diagnostic (POST HOC, AMENDMENTS A1; reported, never graded): why the MAIN runs stop. From each saved state
(the last good state before the zone inversion): t / t0, the held zones (index, radius, s = S/r^2 at their nodes),
and on the outermost held node the inward acceleration from the hot envelope's pressure 4 pi r^2 P_hot / dm, the push
and gravity; the hot envelope's charge above the held core. Usage: python3 -I -B shk3_diag.py RUNDIR ARM [NZ]."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk3_fluid as F                                                    # noqa: E402
rundir, arm = sys.argv[1], sys.argv[2]; NZ = int(sys.argv[3]) if len(sys.argv) > 3 else 400
out = {}; L = []
for fo in ("canonical", "alt"):
    for lM in (9.4, 10.45, 11.5):
        fn = os.path.join(rundir, f"{arm}_{fo}_{lM:g}_N{NZ}.npz")
        if not os.path.exists(fn):
            continue
        z = np.load(fn); j = json.load(open(fn[:-4] + ".json"))
        r = z["r"]; dM = z["dM"]; dm = z["dm"]; e = z["e"]; H = z["H"] > 0.5; Qc = float(z["Qc"])
        rl = np.concatenate([[0.0], r[:-1]]); V = (4 * math.pi / 3) * (r**3 - rl**3); rho = dM / V
        dmh = F.held_masses(H.astype(float), dM); Sa = np.cumsum(dmh); s = Sa / r**2
        hi = np.where(H)[0]
        if hi.size == 0:
            continue
        jo = int(hi.max())                                   # outer node of the outermost held zone
        Pn = (F.GAM - 1) * rho * e
        a_pres = 4 * math.pi * r[jo]**2 * Pn[jo + 1] / dm[jo] if jo + 1 < r.size else 0.0
        a_push = float(F.push_acc(r, dmh, dm)[jo])
        C = np.cumsum(dm) - dm
        a_grav = (F.Mb(r[jo]) + Qc * r[jo]**3 / (r[jo]**2 + F.B**2)**1.5 + C[jo] + 0.5 * dm[jo]) / r[jo]**2
        first = float(np.nanmin(z["t_switch"]))
        row = dict(status=j["status"], t_over_t0=float(z["t"] / z["t0"]), t_first_switch_over_t0=first / float(z["t0"]),
                   held_idx=hi.tolist(), r_held_outer=[float(x) for x in r[hi]], s_held_nodes=[float(x) for x in s[hi]],
                   width_held=[float(x) for x in (r[hi] - rl[hi])], a_pres_in_outer=float(a_pres), a_push_outer=a_push, a_grav_outer=float(a_grav),
                   charge_above=float(np.sum(dM[jo + 1:])), clip_frac=j["clip_frac"])
        out[f"{fo}|{lM:g}"] = row
        L.append(f"[{arm} {fo} {lM} N{NZ}] {j['status']} at t/t0 {row['t_over_t0']:.3f} (first switch at {row['t_first_switch_over_t0']:.3f}); held zones {hi.tolist()}; "
                 f"s at their nodes {np.round(s[hi], 6).tolist()}; held widths {np.array(row['width_held']).round(8).tolist()}; outer held node r {r[jo]:.4f}: "
                 f"hot pressure (inward) {a_pres:.3g}, push (outward) {a_push:.3g}, gravity (inward) {a_grav:.3g}; unheld charge above {row['charge_above']:.1f}; clip {j['clip_frac']:.3f}")
L.append("POST HOC diagnostic (AMENDMENTS A1); reported only. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(L))
tag = os.path.basename(rundir.rstrip("/")) + f"_{arm}_N{NZ}"
json.dump(out, open(os.path.join(HERE, f"shk3_diag_{tag}.json"), "w"), indent=1)
open(os.path.join(HERE, f"shk3_diag_{tag}.out"), "w").write("\n".join(L) + "\n")
