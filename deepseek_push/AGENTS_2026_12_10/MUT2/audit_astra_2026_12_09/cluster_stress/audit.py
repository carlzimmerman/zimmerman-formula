import json
from pathlib import Path

import numpy as np

import mut2_core as M
from mut2_charge import _load13, grade_yukawa_g13, yukawa_g13

profile = json.loads((Path(M.HERE)/"member_chameleon_best.json").read_text())["charge"]
beta2 = profile["beta"]**2
mass = profile["m"]
m13 = _load13()
print("winning parameters", profile)
zero = yukawa_g13(0, mass, 1)
worst = yukawa_g13(beta2, mass, 1)
print("base ratios and template shifts", worst)
print("without and with template", grade_yukawa_g13(zero), grade_yukawa_g13(worst))
names = {"outer":"G-OUT-M3", "mid":"G-MID-T3"}
band_indices = {"outer": [6,7], "mid":[3,4,5]}
kpc = m13.MPC
c = 299792458.0
nt = len(m13.IDS)
for hk in m13.HK:
    g = m13.GLOB[hk]
    m = np.asarray(g["MB3"])
    dm = np.maximum(np.diff(m, axis=1, prepend=0), 0)
    u_bound = 2 * beta2 * m13.G / c**2 * np.sum(dm/(m13.RG[None,:]*kpc), axis=1)
    # Exact for spherical canonical-only stress: integrate (dχ/dz)^2, at most 1/3 of integrated |grad χ|².
    light_mass_max = u_bound * m[:, -1] / 3
    edge = m13.NS["EDGES"]
    den = m13.KG_PC2 * np.pi * (edge[None,:-1] * m13.MPC)**2
    esd_ceiling = light_mass_max[:,None] / den
    print(hk, "clusters", nt, "max u", np.max(u_bound),
          "median |u|_bound", np.median(u_bound), "max scalar light mass [Msun]", np.max(light_mass_max)/m13.MSUN)
    for band, js in band_indices.items():
        base, extra = worst[hk][band]
        cell = m13.ZN4[hk][names[band]]
        z0 = (cell["meas"]-cell["pred"])/cell["s"]
        implied_dz = extra*cell["pred"]/(base*cell["s"])
        scale_needed = (z0-2)/implied_dz
        maximum = np.sum(g["Wm"][:,js]*esd_ceiling[:,js])/np.sum(g["Wm"][:,js]*g["Pz"][:,js])
        print(band, "baseline Z", z0, "unscreened fake dZ", implied_dz, "min surviving fraction", scale_needed,
              "Z if direct S1 + template anchored", (cell["meas"]-cell["pred"]*(base+extra))/cell["s"],
              "physical scalar stress max ratio shift", maximum,
              "max shift relative S1 Z", maximum/base*cell["pred"]/cell["s"],
              "fractional shift needed", (cell["meas"]-2*cell["s"])/cell["pred"]-1)
print("point force weight at [1,2,3,10] Mpc", [(1+mass*r)*np.exp(-mass*r) for r in (1,2,3,10)])
