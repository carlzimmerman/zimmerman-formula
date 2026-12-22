#!/usr/bin/env python3
"""NWT20 test 1, the argument: damping length / sound horizon at recombination against the share f of cold energy. No force enters this
calculation. Unpatched classy, background and recombination only."""
import os, json, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
from classy import Class
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../../.."))
F = json.load(open(os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json")))["pars"]
def q(f, ob=F["ob"], nur=3.046, h=F["h"]):
    M = Class(); M.set({"output": "", "h": h, "omega_b": ob, "omega_cdm": f * F["oc"], "tau_reio": F["tau"], "N_ur": nur, "T_cmb": 2.7255, "YHe": 0.2454})
    M.compute(["thermodynamics"]); zr = M.get_current_derived_parameters(["z_rec"])["z_rec"]; rs = M.get_current_derived_parameters(["rs_rec"])["rs_rec"]
    T = M.get_thermodynamics(); z, eta, kp = T["z"], T["conf. time [Mpc]"], T["kappa' [Mpc^-1]"]; H = M.Hubble(zr); M.struct_cleanup()
    o = np.argsort(eta); z, eta, kp = z[o], eta[o], kp[o]; k = z >= zr; z, eta, kp = z[k], eta[k], kp[k]
    R = 3 * ob / (4 * 2.4728e-5 * (1 + z))                                             # baryon loading 3 rho_b / 4 rho_gamma
    y = (R ** 2 + 16 / 15 * (1 + R)) / (1 + R) ** 2 / (6 * kp)                          # photon diffusion (Kaiser 1983 form)
    rd = 2 * np.pi * np.sqrt(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(eta)) + y[0] * eta[0] / 3); return rd / rs, H, rs
r0, H0, s0 = q(1.0); out = {"f": {}}
print("  f     H(rec)/full  sound horizon/full  damping/sound horizon, change")
for f in (1.0, 0.95, 0.9, 0.8, 0.5, 0.185):
    r, H, s = q(f); out["f"][f] = [H / H0, s / s0, r / r0 - 1]; print(f"  {f:5.3f} {H/H0:10.4f} {s/s0:14.4f} {100*(r/r0-1):+20.2f} %")
rh = q(0.5, h=0.9)[0] / q(0.5)[0] - 1; print(f"  today's expansion rate h 0.674 -> 0.9 at f = 0.5 changes the ratio by {100*rh:+.4f} %")
e = 0.01; db = (np.log(q(1, ob=F['ob'] * (1 + e))[0]) - np.log(r0)) / e; dc = (np.log(q(1 + e)[0]) - np.log(r0)) / e; dn = (np.log(q(1, nur=3.046 + .1)[0]) - np.log(r0)) / 0.1
print(f"  slopes at f = 1: d ln ratio / d ln omega_c {dc:+.3f}, / d ln omega_b {db:+.3f}, / d N_eff {dn:+.4f}")
out.update(h_effect=rh, slopes=dict(oc=dc, ob=db, nur=dn))
from scipy.optimize import brentq
for f in (0.5, 0.185):
    g = lambda x: q(f, ob=F["ob"] * x)[0] - r0
    try: x = brentq(g, 0.3, 1.8, xtol=1e-3); print(f"  f = {f}: the ratio alone is restored by baryons x {x:.3f}"); out[f"ob_fix_{f}"] = x
    except ValueError: print(f"  f = {f}: no baryon density from 0.3 to 1.8 of the fit restores the ratio"); out[f"ob_fix_{f}"] = None
    try: x = brentq(lambda n: q(f, nur=n)[0] - r0, 1, 15, xtol=1e-2); print(f"  f = {f}: the ratio alone is restored by N_eff = {x:.2f}"); out[f"nur_fix_{f}"] = x
    except ValueError: out[f"nur_fix_{f}"] = None
json.dump(out, open(os.path.join(HERE, "nwt20_background.json"), "w"), indent=1)
