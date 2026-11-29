#!/usr/bin/env python3
"""SHK2 KA-COOL (a) (FROZEN_CRITERIA.md section 2): the cooling update of shk2_fluid.cool_step for one zone at fixed
T_dyn = 1, sigma0 = c_psi, n in {3, 5}, one step dt in {1e-3, 0.1, 10}, against RK4 of de/dt = -e / t_cool with 1e5
substeps; relative difference <= 1e-8, and U + E_rad constant to 1e-14 relative. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import shk2_fluid as F                                                     # noqa: E402

GAM = F.GAM
# a one-zone "sphere": choose r, dM, Qc so that T_dyn = sqrt(rc^3 / (Mb(rc) + Q(<rc))) = 1 exactly is awkward; instead
# compute the zone's T_dyn from the same function and integrate the ODE with that T_dyn.
def rk4(e0, dt, cpsi, n, Td, N=100000):
    f = lambda e: -e / (Td * (cpsi**2 / ((GAM - 1) * e)) ** (n / 2)) if e > 0 else 0.0
    h = dt / N; e = e0
    for _ in range(N):
        k1 = f(e); k2 = f(e + 0.5 * h * k1); k3 = f(e + 0.5 * h * k2); k4 = f(e + h * k3)
        e += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return e
rows = []; ok = True
r = np.array([1.0]); dM = np.array([1.0]); Qc = 0.0; H = np.zeros(1)
rc = 0.5 * r; Td = float(np.sqrt(rc**3 / (F.Mb(rc) + F.enclosed(r, dM, Qc, rc)))[0])
for cpsi in (0.3, 1.0, 3.0, 10.0):
    for n in (3.0, 5.0):
        for dtT in (1e-3, 0.1, 10.0):
            e0 = cpsi**2 / (GAM - 1)                                     # sigma0 = c_psi
            dt = dtT * Td
            en, dEr = F.cool_step(r, np.array([e0]), dM, Qc, H, dt, cpsi=cpsi, ncool=n, mask="all")
            ex = rk4(e0, dt, cpsi, n, Td)
            rel = abs(en[0] / ex - 1); led = abs((en[0] * dM[0] + dEr) - e0 * dM[0]) / (e0 * dM[0])
            good = rel <= 1e-8 and led <= 1e-14
            ok &= good
            rows.append(dict(c_psi=cpsi, n=n, dt_over_Tdyn=dtT, e0=e0, e_update=float(en[0]), e_rk4=ex, rel=rel, ledger_rel=led, pass_=bool(good)))
lines = [f"KA-COOL (a): one zone, T_dyn {Td:.6f}, sigma0 = c_psi; {len(rows)} cases (c_psi 0.3/1/3/10, n 3/5, dt/T_dyn 1e-3/0.1/10)",
         f"  max |update/RK4 - 1| = {max(o['rel'] for o in rows):.2e} (line 1e-8); max ledger |U + E_rad - U0|/U0 = {max(o['ledger_rel'] for o in rows):.2e} (line 1e-14)",
         f"  e/e0 after dt = 10 T_dyn: " + ", ".join(f"c{o['c_psi']:g} n{o['n']:g}: {o['e_update']/o['e0']:.4f}" for o in rows if o['dt_over_Tdyn'] == 10.0),
         f"KA-COOL (a) -> {'PASS' if ok else 'FAIL'}. kappa = 1/2 FITTED; not theory closed."]
print("\n".join(lines))
json.dump(dict(rows=rows, pass_=bool(ok), T_dyn=Td), open(os.path.join(HERE, "shk2_kacool.json"), "w"), indent=1)
open(os.path.join(HERE, "shk2_kacool.out"), "w").write("\n".join(lines) + "\n")
