#!/usr/bin/env python3
"""SHK4 AMENDMENTS A1 (POST HOC diagnostic, reported only): where do held shells meet the solvability edge?
For each saved run: per held shell, s_b and s_a (held charge below / incl. itself over r^2), the continuum equilibrium
gap 1 - s_eq = 1/(1 + g) with g = (M_b + all charge below)/r^2 (held balance s/(1-s) = g), and the shell's own jump
m/r^2. If m/r^2 >> 1 - s_eq, one shell cannot sit at its equilibrium without its s_a passing 1: a discreteness limit.
    python3 -I -B shk4_diag.py RUNDIR ARM NZ   -> shk4_diag_<RUNDIR>_<ARM>_N<NZ>.out / .json
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk4_fluid as F                                                                  # noqa: E402
rundir, arm, NZ = sys.argv[1], sys.argv[2], int(sys.argv[3])
out = {}; L = []
for fn in sorted(glob.glob(os.path.join(HERE, rundir, f"{arm}_*_N{NZ}.npz"))):
    z = np.load(fn); j = json.load(open(fn[:-4] + ".json")); tag = os.path.basename(fn)[:-4]
    rh, mh = z["rh"], z["mh"]
    if rh.size == 0:
        L.append(f"[{tag}] {j['status']}: no held shells"); continue
    o = np.argsort(rh); rs, ms = rh[o], mh[o]
    Sb = np.cumsum(ms) - ms; sb = Sb / rs**2; sa = (Sb + ms) / rs**2
    g = (F.Mb(rs) + F.enclosed_total(z["r"], z["dM"], float(z["Qc"]), rh, mh, rs)) / rs**2
    gap = 1.0 / (1.0 + g); jump = ms / rs**2
    Qhot_core = float(F.enclosed(z["r"], z["dM"], float(z["Qc"]), rs[-1]))
    d = dict(status=j["status"], t_over_t0=j["t"] / j["t0"], steps=j["steps"], n_held=int(rh.size), held_charge=float(ms.sum()),
             clip_frac_run=j["clip_frac"], frac_sa_over_edge_now=float(np.mean(sa > F.SCLIP)), r_held_min=float(rs[0]), r_held_max=float(rs[-1]),
             median_gap_1_minus_seq=float(np.median(gap)), median_jump_m_over_r2=float(np.median(jump)), median_jump_over_gap=float(np.median(jump / gap)),
             median_sb=float(np.median(sb)), inner3_r=[float(x) for x in rs[:3]], inner3_sa=[float(x) for x in sa[:3]],
             n_inside_sqrt_m=int(np.sum(rs < np.sqrt(ms))), inner_shell_mass=float(ms[0]), hot_charge_inside_outer_held=Qhot_core, R_k2=j["cell"]["x_k2"], hot_zones=j["n_hot_zones"])
    out[tag] = d
    L.append(f"[{tag}] {d['status']} t/t0 {d['t_over_t0']:.3f}: {d['n_held']} held shells ({d['held_charge']:.2f} M_b) on r {d['r_held_min']:.3f}-{d['r_held_max']:.3f} "
             f"(R_2 {d['R_k2']:.2f}); hot charge inside the outermost held shell {Qhot_core:.1f}; continuum gap 1 - s_eq median {d['median_gap_1_minus_seq']:.2e}; "
             f"own jump m/r^2 median {d['median_jump_m_over_r2']:.2e} (jump/gap {d['median_jump_over_gap']:.1f}); s_a > edge now {d['frac_sa_over_edge_now']:.2f}; "
             f"run clip fraction {d['clip_frac_run']:.2e}; innermost 3 shells r {np.round(rs[:3], 3).tolist()} s_a {np.round(sa[:3], 3).tolist()}; shells inside their own edge sqrt(m) {d['n_inside_sqrt_m']}")
L.append("POST HOC (AMENDMENTS A1), reported only. kappa = 1/2 FITTED; not theory closed.")
print("\n".join(L))
json.dump(out, open(os.path.join(HERE, f"shk4_diag_{rundir}_{arm}_N{NZ}.json"), "w"), indent=1)
open(os.path.join(HERE, f"shk4_diag_{rundir}_{arm}_N{NZ}.out"), "w").write("\n".join(L) + "\n")
