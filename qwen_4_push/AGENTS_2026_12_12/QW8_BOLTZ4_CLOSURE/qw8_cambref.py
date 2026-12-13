#!/usr/bin/env python3
"""QW8 CAMB 1.6.6 reference at the record's B2 fit -> camb_ref.json (repo-relative, no network).

TT/EE/TE/BB lensed and unlensed, the lensing potential C_l^phiphi, the linear matter power
spectrum P(k,z=0), r_drag, z_star, r_star, sigma8.  Also the Weyl transfer on this lane's own
(k, eta) grid, used by control C-PP.  Column order of `lensed_scalar`/`unlensed_scalar` is
[TT, EE, BB, TE] (CAMB 1.6.6), which is why qw8_cambref reads EE from column 1 and TE from 3.

kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import json
import os

import numpy as np
import camb

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PAR = os.path.join(REPO, "closure_2026_11_07", "F1A_primary_cmb_audit", "parts",
                   "fit_B2_canonical_cold.json")
pr = json.load(open(PAR))["pars"]
As = float(np.exp(pr["lnA"]) * 1e-10)
p = camb.CAMBparams()
p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"], mnu=0.0, omk=0,
                TCMB=2.7255, nnu=3.046, standard_neutrino_neff=3.046)
p.InitPower.set_params(As=As, ns=pr["ns"], r=0, pivot_scalar=0.05)
p.set_for_lmax(2600, lens_potential_accuracy=2)
p.WantTransfer = True
res = camb.get_results(p)
d = res.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=True)
l = np.arange(d["lensed_scalar"].shape[0])
D = lambda cl: l * (l + 1) * cl / (2 * np.pi)
ul = d["unlensed_scalar"]
out = dict(
    l=l.tolist(),
    DlT=D(d["lensed_scalar"][:, 0]), DlE=D(d["lensed_scalar"][:, 1]),
    DlB=D(d["lensed_scalar"][:, 2]), DlTE=D(d["lensed_scalar"][:, 3]),
    ulDlT=D(ul[:, 0]), ulDlE=D(ul[:, 1]), ulDlTE=D(ul[:, 3]),
    ClP=d["lens_potential"][:, 0], DlP=D(d["lens_potential"][:, 0]),
    zstar=res.get_derived_params()["zstar"], rstar=res.get_derived_params()["rstar"],
    rdrag=res.get_derived_params()["rdrag"], thetastar=res.get_derived_params()["thetastar"],
    sigma8_0=res.get_sigma8_0(), As=As, pars=pr, omega_m=(pr["ob"] + pr["oc"]) / pr["h"] ** 2)
for q in ("DlT", "DlE", "DlB", "DlTE", "ulDlT", "ulDlE", "ulDlTE", "ClP", "DlP"):
    out[q] = np.asarray(out[q]).tolist()
kh, z, pk = res.get_linear_matter_power_spectrum(hubble_units=False, k_hunit=False)
out["pk_k"] = kh.tolist()
out["pk_P"] = pk[0].tolist()
# Weyl transfer on this lane's (k, eta) grid, for control C-PP
ks = np.exp(np.linspace(np.log(3e-5), np.log(0.22), 60))
eta = np.concatenate([np.arange(1.0, 280.0, 4.0), [280.21157093152806],
                      np.arange(300.0, 14200.0, 100.0)])
ev = res.get_time_evolution(ks, eta, vars=["Weyl", "a"])
ev = np.asarray(ev)
out["pp_ks"] = ks.tolist()
out["pp_eta"] = eta.tolist()
out["pp_weyl"] = ev[:, :, 0].tolist() if ev.shape[0] == len(eta) else np.transpose(ev[:, :, 0]).tolist()
out["pp_shape"] = list(ev.shape)
with open(os.path.join(HERE, "camb_ref.json"), "w") as f:
    json.dump(out, f)
print("CAMB 1.6.6 reference at the record's B2 fit:")
print(f"  zstar = {out['zstar']:.7f}  rstar = {out['rstar']:.7f}  rdrag = {out['rdrag']:.7f}"
      f"  thetastar = {out['thetastar']:.9f}  sigma8 = {out['sigma8_0']:.7f}")
print(f"  Omega_m = {out['omega_m']:.10f}")
for L in (2, 10, 30, 60, 100, 150, 200, 221, 260, 300, 500, 700, 1000, 1500, 2000):
    print(f"  l = {L:5d}  D_TT = {np.asarray(out['DlT'])[L]:10.3f}  D_EE = {np.asarray(out['DlE'])[L]:9.4f}"
          f"  D_TE = {np.asarray(out['DlTE'])[L]:9.3f}  D_pp = {np.asarray(out['DlP'])[L]:9.4g}")
print(f"  P(k): {len(out['pk_k'])} k points, {out['pk_k'][0]:.3e} .. {out['pk_k'][-1]:.3e} 1/Mpc")
print(f"  Weyl transfer grid shape {out['pp_shape']} (eta x k x var)")
print("")
print("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
print("footings never pooled; adopts nothing; changes no gate word.")
