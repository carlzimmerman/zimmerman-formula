#!/usr/bin/env python3
"""TCM1 POST HOC A1 (AMENDMENTS.md; reported only, changes no frozen word). Does the key (L - N)_+ fire on the linear web
at z = 0 if L is read as the law's phantom of the local baryon field, without the standing-clock gate?
Spherical baryon excess delta of comoving radius R in the mean; deep-law exterior g = sqrt(G dM a0)/r; phantom density at r = R
rho_L = sqrt(G dM a0) / (4 pi G R^2); compared with the mean charge N = 5.41 rho_b (form B rule 2). SI throughout.
  nice -n 19 python3 -I -B tcm1_posthoc_A1.py OUT.json
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 FITTED; not theory closed."""
import sys, json, math
G = 6.67430e-11; MPC = 3.0856776e22; H0 = 70e3 / MPC; Ob = 0.049; X = 5.41
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G); rho_b = Ob * rho_crit
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; out = {}
for f, a0 in A0.items():
    for R_mpc in (1.0, 5.0, 10.0):
        for d in (0.1, 1.0):
            R = R_mpc * MPC; dM = 4 * math.pi / 3 * rho_b * d * R ** 3; gN = G * dM / R ** 2
            rhoL = math.sqrt(G * dM * a0) / (4 * math.pi * G * R ** 2)
            out[f"{f}|R{R_mpc}|d{d}"] = dict(gN_over_a0=gN / a0, L_over_rho_b=rhoL / rho_b, N_over_rho_b=X, fires=bool(rhoL > X * rho_b))
            print(f"[{f}] R {R_mpc:4.1f} Mpc delta {d:3.1f}: g_N/a0 {gN / a0:.2e}; L / rho_b {rhoL / rho_b:6.2f} vs N / rho_b {X}; (L-N)_+ {'FIRES' if rhoL > X * rho_b else 'off'}")
json.dump(out, open(sys.argv[1], "w"), indent=1)
