#!/usr/bin/env python3
"""EQN1 reader check: the numbers of "One Postulate for the Galaxy Acceleration Scale" from c, G and two densities.
Any reader can run it (Python 3, standard library only): python3 EQN1_reader.py
A postulate and its consequences, not a derivation; the one half was first found by fitting and stays FITTED.
Inputs (as the record uses them): c, G (CODATA 2018), H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847 (Planck 2018).
Canonical footing: rho = rho_Lambda = Omega_Lambda rho_crit. Alt footing: rho = rho_crit, and there Lam stands for
8 pi G rho_crit / c^2 = 3 H0^2 / c^2, not the cosmological constant. The two footings are never pooled."""
import math
c, G = 299792458.0, 6.67430e-11                  # m/s, m^3 kg^-1 s^-2
Mpc = 3.0856775814913673e22                      # m
H0 = 67400.0 / Mpc                               # 67.4 km/s/Mpc in s^-1
ly = c * 365.25 * 86400.0                        # light-year (Julian year), m
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G)       # kg/m^3
for name, rho in (("canonical (rho_Lambda)", 0.6847 * rho_crit), ("alt (rho_crit)", rho_crit)):
    L = c / math.sqrt(G * rho)                   # (i) the vacuum length: G rho L^2 = c^2
    a0 = c ** 2 / (2 * L)                        # (iii) POSTULATE: the horizon c^2/a0 lies at 2L
    Lam = 8 * math.pi * G * rho / c ** 2         # Einstein: rho = Lambda c^2 / (8 pi G)
    print(f"{name}: rho = {rho:.4e} kg/m^3, L = {L:.4e} m = {L / ly / 1e9:.2f} billion light-years")
    print(f"  a0 = c^2/(2L)               = {a0:.4e} m/s^2")
    print(f"  a0 = (1/2) c sqrt(G rho)    = {0.5 * c * math.sqrt(G * rho):.4e} m/s^2")
    print(f"  a0 = c^2 sqrt(Lam/(32 pi))  = {c ** 2 * math.sqrt(Lam / (32 * math.pi)):.4e} m/s^2  (Lam = {Lam:.4e} m^-2)")
    print(f"  L^2 Lam / (8 pi)            = {L ** 2 * Lam / (8 * math.pi):.12f}  (the chain: L^2 = 8 pi / Lam)")
    print(f"  32 pi a0^2 / c^4 / Lam      = {32 * math.pi * a0 ** 2 / c ** 4 / Lam:.12f}  (Lam = 32 pi a0^2 / c^4)")
    print(f"  c H / a0, H^2 = 8 pi G rho/3 = {c * math.sqrt(8 * math.pi * G * rho / 3) / a0:.4f}  (= 2 sqrt(8 pi / 3))")
a_c = 0.5 * c * math.sqrt(G * 0.6847 * rho_crit); a_a = 0.5 * c * math.sqrt(G * rho_crit)
print(f"alt / canonical a0 = {a_a / a_c:.4f} ({math.log10(a_a / a_c):.4f} dex); 32 pi = 2^2 x 8 pi: {32 * math.pi == 4 * 8 * math.pi}")
print(f"special relativity, constant proper acceleration c^2/(2L) over L from rest: v = {math.sqrt(1 - 1 / 1.5 ** 2):.4f} c")
