#!/usr/bin/env python3
"""POST-HOC diagnostic (after R3n2 FAILED at 2.0e-2): where in eta does the Euler residual of R3n2 sit (k = 0.05)?
Not pre-registered; changes no word.   python3 drv1_a9_camb_posthoc.py (writes drv1_a9_camb_posthoc.out)"""
import os, json, math
import numpy as np, camb
from camb import symbolic as cs
HERE = os.path.dirname(os.path.abspath(__file__))
pr = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_11_07", "F1A_primary_cmb_audit", "parts", "fit_B2_canonical_cold.json")))["pars"]
p = camb.CAMBparams(); p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"], mnu=0.0,
                                       num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"]); p.set_for_lmax(7000, lens_potential_accuracy=1)
res = camb.get_results(p)
eta = np.linspace(200.0, 12000.0, 4001); h = eta[1] - eta[0]
d4 = lambda y: (-y[4:] + 8 * y[3:-1] - 8 * y[1:-3] + y[:-4]) / (12 * h)
out = []
for k in (0.01, 0.05, 0.2):
    ev = res.get_time_evolution(k, eta, [cs.make_frame_invariant(cs.v_c, "Newtonian"), cs.Psi_N, cs.H])
    th = k * ev[:, 0]; psi = ev[:, 1]; H = ev[:, 2]; s = slice(2, -2)
    E2 = d4(th) + H[s] * th[s] - k ** 2 * psi[s]
    sc = max(np.max(np.abs(d4(th))), np.max(np.abs(H[s] * th[s])), np.max(np.abs(k ** 2 * psi[s])))
    i = int(np.argmax(np.abs(E2)))
    tail = {lo: float(np.max(np.abs(E2[eta[s] >= lo])) / sc) for lo in (1000, 2000, 4000)}
    out.append(f"k = {k}: max scaled Euler residual {abs(E2[i]) / sc:.2e} at eta = {eta[s][i]:.1f} Mpc (k eta = {k * eta[s][i]:.1f}); "
               f"eta >= 1000: {tail[1000]:.1e}, >= 2000: {tail[2000]:.1e}, >= 4000: {tail[4000]:.1e}")
    print(out[-1], flush=True)
open(os.path.join(HERE, "drv1_a9_camb_posthoc.out"), "w").write("\n".join(out) + "\n")
