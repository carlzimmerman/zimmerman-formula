#!/usr/bin/env python3
"""STF1 POST HOC (written after stf1_grade.out existed; NOT in the frozen criteria; information, never a word).

P1  BBN stiff ratio at higher temperature (n/p freeze-out about 0.8 MeV), two methods:
    (a) the record's convention (a = T0/T, no g_s change; Omega_r with N_eff 3.046), as KD1 / stf1_grade.py;
    (b) SI with entropy conservation, a = (g_s0/g_s(T))^(1/3) T0/T, rho_rad = (pi^2/30) g*(T) T^4, g* = g_s = 10.75
        above the e+e- annihilation.
P2  Action-only Solar System: equilibrium standing-clock density rho = mu^2 M_sun / (4 pi r) (1/r profile), its mean
    inside Saturn's orbit (analytic 1.5 rho(R) and numeric quadrature) against Pitjev & Pitjeva 2013,
    rho_DM(<Saturn) < 1.1e-20 g/cm^3 (as quoted in prep_2026/planetary_doors/laneR_bounds_compute.py:50, 229).
P3  Action-only wide binaries: gathered mass fraction M_d(<r)/M = (mu r)^2 / 2 at 20 kAU (analytic and quadrature).
Equilibrium values only: the supply of charge is not checked. Rule 6 overrides P2 and P3 in the adopted form.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import json, math

G = 6.67430e-11; c = 2.99792458e8; kB = 1.380649e-23; hbar = 1.054571817e-34; eV = 1.602176634e-19
Mpc = 3.0856775814913673e22; Msun = 1.98847e30; AU = 1.495978707e11
TCMB = 2.7255
FOOT = {"canonical": (0.12094000633665247, 0.6740779913310114), "alt": (0.12092857774222121, 0.6739978899187015)}
MUS = [1e7, 1e8, 1e9]
TS = [0.1, 0.8, 1.0, 3.0]  # MeV
lines = []; P = lambda s: (print(s), lines.append(s))
res = {}
P("STF1 POST HOC (not frozen; information only). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.")
for f, (od, h) in FOOT.items():
    C_KMS = c / 1e3
    Om_d = od / h ** 2; I0 = 3 * (100 * h / C_KMS) ** 2 * Om_d
    Om_r = 2.47e-5 * (1 + 0.2271 * 3.046) / h ** 2
    rho_d0 = od * 3 * (100e3 / Mpc) ** 2 / (8 * math.pi * G)
    res[f] = {}
    for mu in MUS:
        w0 = I0 / (4 * mu ** 2); musi = mu / Mpc
        ra, rb = [], []
        for T in TS:
            a = 1 / (1 + T * 1e6 / (8.617333262e-5 * TCMB))
            ra.append(Om_d * w0 / (Om_r * a ** 2))
            ab = (3.909 / 10.75) ** (1 / 3) * (kB * TCMB) / (T * 1e6 * eV)
            rho_d = rho_d0 / ab ** 3
            u = 2 * math.pi * G * rho_d ** 2 / musi ** 2 / c ** 2  # stiff energy, mass units
            rho_rad = (math.pi ** 2 / 30) * 10.75 * (T * 1e6 * eV) ** 4 / (hbar ** 3 * c ** 5)
            rb.append(u / rho_rad)
        # P2 Solar System
        rhoR = musi ** 2 * Msun / (4 * math.pi * 9.537 * AU)
        mean_an = 1.5 * rhoR
        R = 9.537 * AU; n = 20000
        mass = sum(4 * math.pi * ((i + 0.5) * R / n) ** 2 * musi ** 2 * Msun / (4 * math.pi * (i + 0.5) * R / n) * R / n
                   for i in range(n))
        mean_num = mass / (4 / 3 * math.pi * R ** 3)
        bound = 1.1e-20 * 1e3  # kg/m^3
        # P3 wide binaries at 20 kAU, M = 1 Msun-normalised (fraction independent of M)
        r = 2e4 * AU
        frac_an = (musi * r) ** 2 / 2
        frac_num = sum(4 * math.pi * ((i + 0.5) * r / n) ** 2 * musi ** 2 / (4 * math.pi * (i + 0.5) * r / n) * r / n
                       for i in range(n))
        res[f][f"{mu:g}"] = dict(bbn_ratio_record=dict(zip(map(str, TS), ra)), bbn_ratio_gstar=dict(zip(map(str, TS), rb)),
                                 solar_mean_inside_saturn=[mean_an, mean_num], solar_over_bound=mean_an / bound,
                                 wb_frac_20kAU=[frac_an, frac_num])
        P(f"[{f}] mu_K {mu:.0e}: P1 stiff/rad at T " + ", ".join(f"{T} MeV {x:.3e} / {y:.3e}" for T, x, y in zip(TS, ra, rb))
          + "  (record convention / g* = 10.75)")
        P(f"[{f}] mu_K {mu:.0e}: P2 mean rho inside Saturn {mean_an:.3e} (quadrature {mean_num:.3e}) kg/m^3 = "
          f"{mean_an / bound:.2e} x the Pitjev-Pitjeva bound; P3 gathered fraction at 20 kAU {frac_an:.3e} (quadrature {frac_num:.3e})")
json.dump(res, open("stf1_posthoc.json", "w"), indent=1)
open("stf1_posthoc.out", "w").write("\n".join(lines) + "\n")
