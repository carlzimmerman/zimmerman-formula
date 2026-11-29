#!/usr/bin/env python3
"""QSG2 stage A: CAMB linear spectra (cold reference canonical / alt, Planck 2018 LCDM) and the cut-ratio tables
R^2(k, z; mu_K) for POLY, TPA1 and TPA1-all on each footing's own background. KA1 (ratio part) and the reported
ODE-vs-CAMB shape check. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage: nice -n 15 python3 qsg2_stageA.py"""
import json, math, time
import numpy as np
import qsg2_lib as L

log = L.Log(L.HERE / "qsg2_stageA.out")
log(f"QSG2 stage A. {L.NOTE}")
out = {"note": L.NOTE, "camb": {}, "KA1_ratio": {}, "ode_shape_vs_camb": {}}
ZN_ODE = [z for z in L.Z_NODES if z >= 6]
for name in ("canonical", "alt", "lcdm"):
    t0 = time.time(); s = L.camb_spectra(name)
    out["camb"][name] = dict(sigma8=float(s["sigma8"]), t_obs_Myr=float(s["t_obs"]), omega_cb=float(s["omega_cb"]),
                             k_max=float(s["k"].max()), n_z=int(len(s["z"])), seconds=time.time() - t0)
    log(f"CAMB {name}: sigma8 {float(s['sigma8']):.4f}, t(z_obs {L.Z_OBS}) {float(s['t_obs']):.1f} Myr, k_max {s['k'].max():.0f}/Mpc ({time.time() - t0:.1f} s)")

for foot in ("canonical", "alt"):
    t0 = time.time()
    ref, tab = L.ratio_table(foot, ("poly", "tpa1", "tpa1all"), L.MU_GRID, ZN_ODE, log=None)
    log(f"ratio tables {foot}: {len(tab)} (bracket, mu) cells, {time.time() - t0:.1f} s")
    # KA1: mu -> infinity
    _, tinf = L.ratio_table(foot, ("poly", "tpa1", "tpa1all"), [1e14], ZN_ODE)
    dev = {br: float(np.max(np.abs(tinf[(br, 1e14)] - 1))) for br in ("poly", "tpa1", "tpa1all")}
    out["KA1_ratio"][foot] = dict(max_abs_R2_minus_1=dev, pass_=all(v <= 1e-3 for v in dev.values()))
    log(f"KA1 ratio {foot}: max |R^2 - 1| at mu 1e14 = {dev} -> {'PASS' if out['KA1_ratio'][foot]['pass_'] else 'FAIL'}")
    arrs = {"ref": ref, "z": np.array(ZN_ODE), "k": L.K_ODE, "mu": np.array(L.MU_GRID)}
    for (br, mu), r2 in tab.items(): arrs[f"{br}|{mu:.6e}"] = r2
    for br in ("poly", "tpa1", "tpa1all"): arrs[f"{br}|inf"] = tinf[(br, 1e14)]
    np.savez(L.PARTS / f"ratio_{foot}.npz", **arrs)
    # summary: R^2 at k 10, 100 and z 20 for a few mu
    iz = ZN_ODE.index(20.0)
    for br in ("poly", "tpa1"):
        row = []
        for mu in L.MU_GRID[::4]:
            r2 = tab[(br, mu)][iz]
            row.append(f"mu {mu:.0e}: k10 {np.interp(math.log(10), np.log(L.K_ODE), r2):.3f} k100 {np.interp(math.log(100), np.log(L.K_ODE), r2):.3f}")
        log(f"  {foot} {br} R^2 at z 20 | " + " | ".join(row))
    # reported: ODE reference shape vs CAMB's at z 20 (both normalised at k = 1/Mpc)
    s = L.camb_spectra(foot); jz = int(np.argmin(np.abs(s["z"] - 20.0)))
    Pc = np.exp(np.interp(np.log(L.K_ODE), np.log(s["k"]), np.log(s["P"][jz])))
    Prim = L.cosmo(foot)["As"] * (L.K_ODE / 0.05) ** (L.cosmo(foot)["ns"] - 1) / L.K_ODE ** 3
    Tc2 = Pc / Prim; To2 = ref[iz] ** 2
    m = (L.K_ODE >= 1) & (L.K_ODE <= 300)
    rr = (To2[m] / To2[m][0]) / (Tc2[m] / Tc2[m][0])
    out["ode_shape_vs_camb"][foot] = dict(k=L.K_ODE[m].tolist(), ratio=rr.tolist(), min=float(rr.min()), max=float(rr.max()))
    log(f"reported: ODE/CAMB shape ratio (k 1-300/Mpc, z 20, norm at k 1): min {rr.min():.3f}, max {rr.max():.3f}")

json.dump(out, open(L.HERE / "qsg2_stageA.json", "w"), indent=1)
log.close()
