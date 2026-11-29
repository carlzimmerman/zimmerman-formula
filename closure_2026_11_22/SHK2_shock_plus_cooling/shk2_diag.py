#!/usr/bin/env python3
"""SHK2 diagnostics (reported, not graded; copy of SHK1's shk1_diag.py adapted): per MAIN run (each cooling point and
no cooling), at the run's end (t0 or the stop): keyed charge, held charge, keyed-but-unswitched zones inside R_2 and
their heat / exact switch cost now, held zones' heat right after the switch and now, push/g and pressure/g of held
zones in [0.1, 1] R_2, E_rad vs switch work. Usage: python3 -I -B shk2_diag.py [RUNDIR] [SUFFIX] -> shk2_diag<SUFFIX>.out/.json.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk2_fluid as F                                                    # noqa: E402
rundir = os.path.join(HERE, sys.argv[1] if len(sys.argv) > 1 else "runs"); suf = sys.argv[2] if len(sys.argv) > 2 else ""
L = []; R = {}
for p in sorted(glob.glob(os.path.join(rundir, "main_*_N400_*.npz"))):
    tag = os.path.basename(p)[:-4]
    if tag.endswith("_mc") or "c1e+06" in tag or tag.endswith("_ckpt"):
        continue
    z = np.load(p); j = json.load(open(p[:-4] + ".json"))
    r = z["r"]; rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl); dM = z["dM"]; e = z["e"]; H = z["H"] > 0.5; keyed = z["keyed"]
    Rk = j["cell"]["x_k2"]; ins = rc <= Rk
    held = H & (rc >= 0.1 * Rk) & (rc <= Rk)
    gn = np.abs(z["gnode"]); push = z["apush"]; pres = z["apres"]
    wait = keyed & (~H) & ins
    Hf = z["H"].astype(float); EW0 = F.E_W(r, F.held_masses(Hf, dM)); ratios = []
    for i in np.where(wait)[0]:
        Hn = Hf.copy(); Hn[i] = 1.0; c = F.E_W(r, F.held_masses(Hn, dM)) - EW0
        ratios.append(dM[i] * e[i] / c if c > 0 else np.inf)
    ratios = np.array(ratios)
    tot = float(z["Qc"]) + float(dM[ins].sum())
    e_after = z["e_before"] - z["cost_sw"]
    o = dict(status=j["status"], t_over_t0=j["t"] / j["t0"], keyed_frac_inside=float(dM[ins & keyed].sum() / tot),
             held_frac_inside=float(dM[ins & H].sum() / tot), unkeyed_frac_inside=float(dM[ins & ~keyed].sum() / tot),
             n_wait=int(wait.sum()), heat_over_cost_wait_median=float(np.median(ratios)) if ratios.size else None,
             heat_over_cost_wait_max=float(ratios.max()) if ratios.size else None,
             e_after_switch_median=float(np.nanmedian(e_after[H])) if H.any() else None,
             e_now_held_median=float(np.median(e[held])) if held.any() else None,
             push_over_g=float(np.median(push[held] / gn[held])) if held.any() else None,
             pres_over_g=float(np.median(pres[held] / gn[held])) if held.any() else None,
             E_rad=j.get("E_rad", 0.0), W_switch=j["W_switch"], U=j["U"])
    R[tag] = o
    f = lambda x: "-" if x is None else f"{x:.3f}"
    L.append(f"[{tag}] {o['status']} t/t0 {o['t_over_t0']:.3f}: inside R_2 keyed {o['keyed_frac_inside']:.2f}, held {o['held_frac_inside']:.2f}, never keyed {o['unkeyed_frac_inside']:.2f}; "
             f"keyed-unswitched zones {o['n_wait']} heat/cost now median {f(o['heat_over_cost_wait_median'])} max {f(o['heat_over_cost_wait_max'])}; "
             f"held e after switch {f(o['e_after_switch_median'])} now {f(o['e_now_held_median'])}; held push/g {f(o['push_over_g'])} pressure/g {f(o['pres_over_g'])}; "
             f"E_rad {o['E_rad']:.2f} W_sw {o['W_switch']:.2f} U {o['U']:.2f}")
L.append("Reported, not graded. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(L))
json.dump(R, open(os.path.join(HERE, f"shk2_diag{suf}.json"), "w"), indent=1)
open(os.path.join(HERE, f"shk2_diag{suf}.out"), "w").write("\n".join(L) + "\n")
