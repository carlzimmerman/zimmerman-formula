#!/usr/bin/env python3
"""SNL1 independent check (SI units, own integrals; does not import snl1.py).

One lens (SNL-0), one footing (canonical): g_N/a0 of the reference stars at the aperture radius, and the law's added
projected mass fraction inside the aperture at snl1.py's alpha_B, computed by a different route (line-of-sight
integral of the added density, then a surface integral), compared with snl1.json. Also g_N/a0 for every primary lens.
Writes snl1_check.out. Information only.
"""
import os, csv, json, math
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98847e30
Mpc = 3.0856775814913673e22; kpc = Mpc / 1e3
H0 = 70.4e3 / Mpc; Om, OL = 0.272, 0.728
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
n = 4.0; b = 2 * n - 1 / 3 + 4 / (405 * n) + 46 / (25515 * n ** 2); p = 1 - 0.6097 / n + 0.05463 / n ** 2
out = []
def P(s): out.append(s); print(s)

def DA(z): return c / H0 * quad(lambda x: 1 / math.sqrt(Om * (1 + x) ** 3 + OL), 0, z)[0] / (1 + z)
# projected Sersic fraction and Prugniel-Simien 3-D fraction by direct quadrature (x = r/R_e)
I2tot = quad(lambda x: math.exp(-b * x ** 0.25) * x, 0, np.inf, limit=200)[0]
def f2(x): return quad(lambda t: math.exp(-b * t ** 0.25) * t, 0, x, limit=200)[0] / I2tot
I3tot = quad(lambda x: x ** (2 - p) * math.exp(-b * x ** 0.25), 0, np.inf, limit=200)[0]
def f3(x): return quad(lambda t: t ** (2 - p) * math.exp(-b * t ** 0.25), 0, x, limit=200)[0] / I3tot

rows = [r for r in csv.DictReader(open(os.path.join(HERE, "snl1_inputs.csv"))) if r["set"] == "primary"]
J = json.load(open(os.path.join(HERE, "snl1.json")))
def lens(r):
    da = DA(float(r["z_lens"])); arc = math.pi / 180 / 3600
    Rap = float(r["R_ap_arcsec"]) * arc * da; Re = float(r["Re_arcsec"]) * arc * da
    Mref = float(r["Yref"]) * float(r["L_ap_1e10Lsun"]) * 1e10 * Msun
    Mtot = Mref / f2(Rap / Re)
    return Rap, Re, Mref, Mtot

P("g_N/a0 of the reference stars (alpha = 1) at the aperture radius, own quadrature vs snl1.json:")
for r in rows:
    Rap, Re, Mref, Mtot = lens(r)
    gN = G * Mtot * f3(Rap / Re) / Rap ** 2
    k = "primary:" + r["lens"]
    P(f"  {r['lens']:6} R_ap {Rap/kpc:.3f} kpc R_e {Re/kpc:.3f} kpc  g_N = {gN:.4e} m/s^2  "
      + "  ".join(f"{f}: {gN/A0[f]:.2f} (snl1 {J['results']['primary'][f]['lens'][k]['gN_over_a0_ref']:.2f})" for f in A0))

# added projected fraction, SNL-0, canonical
r = rows[0]; f = "canonical"; a0 = A0[f]; k = "primary:" + r["lens"]
aB = J["results"]["primary"][f]["lens"][k]["alpha_B"]; ref = J["results"]["primary"][f]["lens"][k]["added_frac"]
Rap, Re, Mref, Mtot = lens(r); M = aB * Mtot
rg = np.geomspace(1e-4 * Re, 3000 * kpc, 4000)
m3 = np.array([0.0] + [quad(lambda t: t ** (2 - p) * math.exp(-b * t ** 0.25), a / Re, bb / Re, limit=100)[0]
                       for a, bb in zip(rg[:-1], rg[1:])]).cumsum() / I3tot
m3 += f3(rg[0] / Re)
Mb = M * m3; y = G * Mb / rg ** 2 / a0
Mph = (0.5 + np.sqrt(0.25 + 1 / y) - 1) * Mb                    # added enclosed mass (nu - 1) M_b
rho = np.gradient(Mph, rg) / (4 * math.pi * rg ** 2)
lr, lrho = np.log(rg), np.log(np.maximum(rho, 1e-300))
rho_at = lambda s: math.exp(np.interp(math.log(s), lr, lrho)) if s <= rg[-1] else 0.0
zmax = 3000 * kpc
def Sigma(R): return 2 * quad(lambda z: rho_at(math.hypot(R, z)), 0, math.sqrt(max(zmax ** 2 - R ** 2, 0)), limit=400, points=[R, 10 * R])[0]
Mcyl = quad(lambda R: 2 * math.pi * R * Sigma(R), 1e-4 * Re, Rap, limit=200)[0]
Mstar2 = aB * Mref
frac = Mcyl / (Mcyl + Mstar2)
P(f"\nSNL-0, canonical, alpha_B = {aB:.4f} (from snl1.json): reference g_N/a0 at R_ap = {G*Mtot*f3(Rap/Re)/Rap**2/a0:.2f}")
P(f"  added projected mass inside R_ap: {Mcyl/Msun:.4e} Msun; stars inside R_ap {Mstar2/Msun:.4e} Msun")
P(f"  law's added fraction of the aperture mass: check {frac:.4f} vs snl1.py {ref:.4f} (ratio {frac/ref:.4f})")
P(f"  total model aperture mass {(Mcyl+Mstar2)/Msun/1e10:.3f}e10 vs M_ap {float(r['M_ap_1e10Msun'])}e10")
open(os.path.join(HERE, "snl1_check.out"), "w").write("\n".join(out) + "\n")
