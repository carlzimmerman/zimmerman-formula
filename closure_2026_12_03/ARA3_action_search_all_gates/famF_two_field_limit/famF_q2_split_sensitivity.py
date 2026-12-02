#!/usr/bin/env python3
"""ARA3 family F -- information only: how much does G1's Q2 move if the Galactic field is split between Phi_hat and the
scalar differently from the algebraic (spherical) split?  Mistele 2024 (arXiv:2305.07742, eqs. 55-56) finds the scalar's
share of the Milky Way field at the Sun is f = 0.963 of the algebraic value in an axisymmetric Galaxy model.

Rows: the scalar's external gradient u_e scaled by f = 0.963 (Mistele) and, as a bracket, f = 0.90 and f = 1.05.
Uses famF_q2_two_field.py's solver (imported; path A). The Gaia DR4 wide-binary fit carried NO registered label.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Usage: python3 famF_q2_split_sensitivity.py
"""
import importlib.util
import json
import os
import sys
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]
spec = importlib.util.spec_from_file_location("fq", os.path.join(HERE, "famF_q2_two_field.py"))
fq = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fq)

Gd = fq.Grid()
rows = []
print("ARA3 famF_q2_split_sensitivity.py -- information only (not a gate input); DR4 wide-binary fit: no registered label")
print(f"{'f_G':>5s} {'footing':10s} {'split f':>8s} {'u_e':>7s} {'|q_zz|':>8s} {'/Park2s':>8s}")
for fG in (0.5, 0.9):
    for foot, a0 in fq.A0.items():
        eta = 1.778e-10 / a0
        yE = fq.y_ext_newton(eta)
        for fs in (1.0, 0.963, 0.90, 1.05):
            uE = fs * float(fq.z_of_y(yE, fG))
            u, it, du, mu_e, L_e = fq.solve(Gd, fq.make_m_psi(fG), uE / (1.0 - fG))
            q, sp = fq.quadrupole(Gd, u)
            qt = (1.0 - fG) * abs(q)
            ratio = fq.q2_si(qt, a0) / fq.PARK_2S
            rows.append(dict(fG=fG, footing=foot, split=fs, uE=uE, qzz=qt, over_park=ratio, iterations=it, change=du))
            print(f"{fG:5.2f} {foot:10s} {fs:8.3f} {uE:7.4f} {qt:8.4f} {ratio:8.2f}   ({it} it, change {du:.0e})", flush=True)
json.dump(rows, open(os.path.join(HERE, "famF_q2_split_sensitivity.json"), "w"), indent=1)
lo = min(r["over_park"] for r in rows)
print(f"\nsmallest ratio to the Park bound over every split tried: {lo:.2f}x  -> the G1 word does not depend on the split")
sys.exit(0 if lo > 1 else 1)
