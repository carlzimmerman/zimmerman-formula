"""BHS1 numbers in SI: a0 on both footings, r_M, held-clock sizes at the photon sphere and the horizon, EHT comparison."""
import json, math
G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98841e30; Mpc = 3.0856775814913673e22; kpc = Mpc/1e3; pc = kpc/1e3
H0 = 67.40e3/Mpc; OmL = 0.6847; kappa = 0.5
rho_crit = 3*H0**2/(8*math.pi*G)
a0 = {'canonical (rho = Omega_L rho_crit)': kappa*c*math.sqrt(G*OmL*rho_crit), 'alt (rho = rho_crit)': kappa*c*math.sqrt(G*rho_crit)}
holes = {'M87*': 6.5e9, 'Sgr A*': 4.0e6}
# EHT shadow-size deviation bounds (stated from memory, no network; PROVISIONAL)
eht = {'M87*': {'delta': 0.0, 'sigma': 0.17, 'source': 'EHT 2019 Paper VI / Psaltis et al. 2020: |delta| <~ 0.17 (68 %)'},
       'Sgr A*': {'delta': -0.08, 'sigma': 0.09, 'source': 'EHT 2022 Paper VI: -0.08 +0.09/-0.09 (VLTI), -0.04 +0.09/-0.10 (Keck)'}}
out = {'a0': a0, 'holes': {}}
for name, m in holes.items():
    GM = G*m*Msun; rg = GM/c**2
    row = {'M_sun': m, 'r_g = GM/c^2 [m]': rg}
    for fl, a in a0.items():
        rM = math.sqrt(GM/a)
        eps = a*rg/c**2                   # a0 G M / c^4 = (r_g/r_M)^2
        row[fl] = {
            'a0 [m/s^2]': a, 'r_M [kpc]': rM/kpc, 'r_M [pc]': rM/pc, 'r_g/r_M': rg/rM,
            'a0 GM/c^4 = (r_g/r_M)^2': eps,
            # held clock, x >> 1: g - g_N -> a0 -> metric shift delta f = 2 a0 r / c^2 (up to a constant absorbed in t);
            # first-order shift of b_c = r/sqrt(f) at r = 3M, f = 1/3: delta b/b = -delta f/(2 f) = -9 a0 GM/c^4
            'held: |delta b/b| ~ 9 a0 GM/c^4': 9*eps,
            # held clock at the Killing horizon: J stress ~ (a0^2 / K) ln(r - 2M); curvature coefficient (a0 r_g / c^2)^2
            'held: log-divergence coefficient (a0 r_g/c^2)^2': eps**2,
            'r_M / L* (L* = 25 pc)': rM/(25*pc)}
    row['stealth: delta b/b'] = 0.0
    e = eht[name]
    row['EHT'] = e
    row['EHT word (stealth)'] = 'CONSISTENT' if abs(0.0 - e['delta']) <= e['sigma'] else 'TENSION'
    row['EHT word (held, worst footing)'] = 'CONSISTENT' if max(9*a*rg/c**2 for a in a0.values()) + abs(e['delta']) <= e['sigma'] + abs(e['delta']) else 'TENSION'
    out['holes'][name] = row
# Lambda: SdS horizon structure needs 9 Lambda M^2 < 1 (G = c = 1): max mass
Lam = 3*OmL*H0**2/c**2
out['SdS: M_max = c^2/(3 G sqrt(Lambda)) [Msun]'] = c**2/(3*G*math.sqrt(Lam))/Msun
out['SdS: Lambda r_g^2 (M87*)'] = Lam*(G*6.5e9*Msun/c**2)**2
print(json.dumps(out, indent=1))
json.dump(out, open('bhs1_numbers.json', 'w'), indent=1)
