#!/usr/bin/env python3
"""SHK1 diagnostics of the MAIN / DG runs (reported, not graded): for held zones, the residual heat right after the switch
vs at t0, and the force budget (push, pressure, gravity) at t0; for keyed-but-unswitched zones inside R_2, the heat at t0 vs
the exact cost of switching each one now; the switch front radius. Usage: python3 -I -B shk1_diag.py RUNDIR TAG.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk1_fluid as F                                                    # noqa: E402
rundir, tag = sys.argv[1], sys.argv[2]
L = []; R = {}
for arm in ("main", "dg"):
    for fo in ("canonical", "alt"):
        for lM in (9.4, 10.45):
            p = os.path.join(rundir, f"{arm}_{fo}_{lM:g}_N400.npz")
            if not os.path.exists(p):
                continue
            z = np.load(p); j = json.load(open(p.replace(".npz", ".json")))
            r = z["r"]; rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl); dM = z["dM"]; e = z["e"]; H = z["H"] > 0.5
            Rk = j["cell"]["x_k2"]
            held = H & (rc >= 0.1 * Rk) & (rc <= Rk)
            e_after = z["e_before"] - z["cost_sw"]
            gn = np.abs(z["gnode"]); push = z["apush"]; pres = z["apres"]
            front = float(rc[H].max()) if H.any() else 0.0
            # exact cost now for keyed, unswitched zones inside R_k
            wait = z["keyed"] & (~H) & (rc <= Rk)
            Hf = z["H"].astype(float); ratios = []
            EW0 = F.E_W(r, F.held_masses(Hf, dM))
            for i in np.where(wait)[0]:
                Hn = Hf.copy(); Hn[i] = 1.0; c = F.E_W(r, F.held_masses(Hn, dM)) - EW0
                ratios.append(dM[i] * e[i] / c)
            ratios = np.array(ratios)
            o = dict(front_over_Rk=front / Rk, n_held=int(H.sum()),
                     median_e_after_switch=float(np.median(e_after[H])) if H.any() else None,
                     median_e_t0_held=float(np.median(e[held])) if held.any() else None,
                     median_push_over_g=float(np.median(push[held] / gn[held])) if held.any() else None,
                     median_pres_over_g=float(np.median(pres[held] / gn[held])) if held.any() else None,
                     n_wait_inside_Rk=int(wait.sum()), max_heat_over_cost_waiting=float(ratios.max()) if ratios.size else None,
                     median_heat_over_cost_waiting=float(np.median(ratios)) if ratios.size else None,
                     median_cost_per_charge_at_switch=float(np.nanmedian(z["cost_sw"])), median_e_before_switch=float(np.nanmedian(z["e_before"])))
            R[f"{arm}|{fo}|{lM}"] = o
            L.append(f"[{arm} {fo} {lM}] switch front {o['front_over_Rk']:.3f} R_2 ({o['n_held']} held zones); held zones in [0.1,1] R_2: e right after switch "
                     f"{o['median_e_after_switch']:.3f}, e at t0 {o['median_e_t0_held']:.3f}; push/g {o['median_push_over_g']:.3f}, pressure/g {o['median_pres_over_g']:.3f}; "
                     f"at switch: e {o['median_e_before_switch']:.3f}, cost {o['median_cost_per_charge_at_switch']:.3f} per unit charge; keyed unswitched inside R_2: {o['n_wait_inside_Rk']}, "
                     f"heat/exact cost now median {o['median_heat_over_cost_waiting'] if o['median_heat_over_cost_waiting'] is None else round(o['median_heat_over_cost_waiting'],3)} "
                     f"max {o['max_heat_over_cost_waiting'] if o['max_heat_over_cost_waiting'] is None else round(o['max_heat_over_cost_waiting'],3)}")
L.append("Reported, not graded. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(L))
json.dump(R, open(os.path.join(HERE, f"shk1_diag_{tag}.json"), "w"), indent=1)
open(os.path.join(HERE, f"shk1_diag_{tag}.out"), "w").write("\n".join(L) + "\n")
