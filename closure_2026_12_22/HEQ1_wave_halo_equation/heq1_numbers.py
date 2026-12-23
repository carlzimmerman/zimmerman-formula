#!/usr/bin/env python3
"""HEQ1: the numbers of the wave field (FROZEN_CRITERIA.md section 3): the only pull the equation itself has, and how small the field's own smoothing is. Information only; kappa = 1/2 FITTED; footings never pooled.
    python3 -B heq1_numbers.py -> heq1_numbers.out"""
import math, os
hb, c, G, eV, KPC = 1.054571817e-34, 2.99792458e8, 6.6743e-11, 1.602176634e-19, 3.0856775814913673e19; M = 2e-20; OUT = []
def P(s): OUT.append(s); print(s)
hm = lambda m: hb * c * c / (m * eV)                                            # hbar/m, m in eV
P("HEQ1 numbers. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P(f"hbar/m at m = {M:.0e} eV (least mass allowed, CFG288): {hm(M):.3e} m^2/s")
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    Gr = (a0 / (0.5 * c)) ** 2; own = math.sqrt(hm(M)) * Gr ** 0.75; need = M * (own / a0) ** 2
    P(f"[{f}] G rho_DE {Gr:.3e} s^-2 (from a0 with kappa 1/2); the equation's own pull (hbar/m)^(1/2) (G rho_DE)^(3/4) = {own:.2e} m/s^2, {a0 / own:.1e} times below a0; m that would make it a0: {need:.1e} eV, {M / need:.0e} times lighter than allowed, with hbar H-like mass hbar sqrt(G rho_DE)/c^2 = {hb * math.sqrt(Gr) / eV:.1e} eV")
    assert abs(math.sqrt(hm(need)) * Gr ** 0.75 / a0 - 1) < 1e-9
for Mh in (1e9, 1e11, 1e12): P(f"resting core of a halo of {Mh:.0e} Msun at that mass (RVL1's relation, 1.6 kpc at 1e-22 eV and 1e9 Msun): {1600 / (M / 1e-22) * (Mh / 1e9) ** (-1 / 3):.2f} pc")
P("so in every row of the card the field behaves as cold matter with crossing streams"); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heq1_numbers.out"), "w").write("\n".join(OUT) + "\n")
