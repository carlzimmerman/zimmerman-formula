#!/usr/bin/env python3
"""MWD1: why T3 misses its limit on design B's positions (INFORMATION ONLY, written after the twins read T3 FAIL with
largest |dV| 0.2009 km/s against 0.2; changes no gate and no word). Reads no DR4 velocity: the velocities are the
twin's own mock (form B truth, realisation 0, as twins_run builds it).

Two readings:
  1. Does the injected bin enter repair 1's h fit? Refit h on the injected run's moments with the injected bin removed.
  2. The noise floor: the same no-injection run with only the Monte Carlo seed changed (SEED + 1 .. + 3). mc_cov draws
     (nmc, n) arrays from one generator, so adding 5 stars redraws every star's Monte Carlo errors.
"""
import importlib.util, os, sys, types
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mwd1_run", os.path.join(HERE, "mwd1_run.py"))
M = importlib.util.module_from_spec(spec); argv = sys.argv; sys.argv = [argv[0]]; spec.loader.exec_module(M); sys.argv = argv


def main():
    P = M.Log("t3_info"); M.header(P, "T3 diagnosis (INFORMATION ONLY, after T3 read FAIL on design B's positions; no word changes)")
    a = types.SimpleNamespace(work_dir=os.path.join(M.EXT, "mwd1_work"))
    Tpos = M.real_positions(a, P)
    truths, S, H, L1 = M.truth_curves(); names = list(truths)
    Tm = M.mock_table(Tpos, truths[names[0]], M.mock_seed(0, 0))
    Pm = M.run_pipeline(Tm, M.CFG, boot=False)
    # the injection exactly as t3_run builds it
    import math
    from astropy.coordinates import SkyCoord, ICRS
    import astropy.units as u
    fr = M.frame()
    phi = math.pi + np.radians(np.array([-4.0, -2.0, 0.0, 2.0, 4.0])); Rinj = 60.0
    x, y, z = Rinj * np.cos(phi), Rinj * np.sin(phi), np.full(5, 0.1)
    vR = np.array([250.0, -250.0, 220.0, -220.0, 240.0]); vphi = np.full(5, 200.0); vz = np.zeros(5)
    cs, sn = np.cos(phi), np.sin(phi); vx, vy = cs * vR + sn * vphi, sn * vR - cs * vphi
    o = SkyCoord(x=x * u.kpc, y=y * u.kpc, z=z * u.kpc, v_x=vx * u.km / u.s, v_y=vy * u.km / u.s, v_z=vz * u.km / u.s, frame=fr).transform_to(ICRS())
    inj = dict(ra=o.ra.deg, dec=o.dec.deg, plx=1.0 / o.distance.to_value(u.kpc), pmra=o.pm_ra_cosdec.to_value(u.mas / u.yr), pmdec=o.pm_dec.to_value(u.mas / u.yr),
               rv=o.radial_velocity.to_value(u.km / u.s))
    inj["eplx"] = 0.02 * inj["plx"]; inj["epmra"] = np.full(5, 0.005); inj["epmdec"] = np.full(5, 0.005); inj["rho"] = np.zeros(5); inj["erv"] = np.full(5, 0.5)
    inj["chem"] = np.ones(5, bool)
    keys = ("ra", "dec", "plx", "eplx", "pmra", "pmdec", "epmra", "epmdec", "rho", "rv", "erv", "chem")
    Ti = {k: np.concatenate([Tm[k], inj[k]]) for k in keys}; Tb = {k: Tm[k] for k in keys}
    E1 = Pm["edges"] + [(59.75, 60.25)]
    c = dict(M.CFG, repair1=True)
    A = M.run_pipeline(Tb, c, edges=E1, boot=False); B = M.run_pipeline(Ti, c, edges=E1, boot=False)
    sc = np.array([e[1] <= M.RSCORE + 1e-9 for e in E1]) & np.isfinite(A["V"]) & (A["R"] <= M.RSCORE)
    dv = np.abs(B["V"] - A["V"]); dv[~sc] = np.nan; i = int(np.nanargmax(dv))
    P(f"T3 reproduced: h {A['h']:.4f} -> {B['h']:.4f} kpc; largest |dV| at R <= 27.5 = {dv[i]:.4f} km/s at R {A['R'][i]:.2f} kpc (N {int(A['N'][i])})")
    Mb = {k: (v[:-1] if hasattr(v, '__len__') and len(v) == len(E1) else v) for k, v in B["M"].items()}
    h_wo = M.fit_h(Mb, c)
    P(f"1. h refitted on the injected run's moments WITHOUT the injected bin: {h_wo:.6f} kpc vs {B['h']:.6f} with it -> "
      + ("identical: the injected bin does not enter repair 1's h fit" if abs(h_wo - B["h"]) < 1e-12 else "DIFFERENT"))
    dvR2 = np.abs(B["M"]["vR2"] - A["M"]["vR2"])[sc]
    P(f"   the scored bins' <v_R^2> differ between the two runs anyway (Monte Carlo redraw): median {np.nanmedian(dvR2):.3f}, max {np.nanmax(dvR2):.3f} (km/s)^2")
    floor = []
    for ds in (1, 2, 3):
        Cn = M.run_pipeline(Tb, dict(c, seed=M.SEED + ds), edges=E1, boot=False)
        d2 = np.abs(Cn["V"] - A["V"]); d2[~sc] = np.nan; j = int(np.nanargmax(d2))
        floor.append(dict(seed_offset=ds, max_dV=float(d2[j]), R=float(A["R"][j]), N=int(A["N"][j]), h=float(Cn["h"])))
        P(f"2. noise floor, no injection, seed SEED + {ds}: h {Cn['h']:.4f} kpc; largest |dV| at R <= 27.5 = {d2[j]:.4f} km/s at R {A['R'][j]:.2f} kpc (N {int(A['N'][j])})")
    P("Reading: if the seed-only change moves a scored bin by about 0.2 km/s or more, T3's 0.2 km/s limit sits at the Monte"
      " Carlo noise floor of this sample, and T3's miss measures the redraw, not leakage through h. INFORMATION ONLY: T3's"
      " frozen reading (FAIL) stands.")
    P.write(dict(h_without=A["h"], h_with=B["h"], h_refit_without_injected_bin=h_wo, max_dV=float(dv[i]), max_dV_R=float(A["R"][i]), max_dV_N=int(A["N"][i]),
                 noise_floor=floor))
    return 0


if __name__ == "__main__":
    sys.exit(main())
