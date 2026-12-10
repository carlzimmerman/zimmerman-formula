"""BHS1 A2 numbers: GM/v^2 (v = CMB-frame speed), r_0 = (GM/q_c)^(1/3) (Lambda alone: q_c = Omega_L H0^2; today:
q_c = H0^2 (Omega_L - Omega_m/2)), r_pk = 0.4^(1/3) r_0, r_M on both footings; against L* = 25 pc, 0.06 pc, 100 AU."""
import json, math
G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98841e30; pc = 3.0856775814913673e16; AU = 1.495978707e11
H0 = 67.40e3/(1e6*pc); OmL = 0.6847; Omm = 1 - OmL; kappa = 0.5
rho_c = 3*H0**2/(8*math.pi*G)
a0 = {'canonical': kappa*c*math.sqrt(G*OmL*rho_c), 'alt': kappa*c*math.sqrt(G*rho_c)}
q = {'Lambda alone': OmL*H0**2, 'today (Lambda + matter)': H0**2*(OmL - Omm/2)}
systems = {'Sun (1 Msun, 370 km/s)': (1.0, 370e3), 'wide binary (2 Msun, 370 km/s)': (2.0, 370e3),
           'dwarf satellite (1e7 Msun, 552 km/s)': (1e7, 552e3), 'Milky-Way-like galaxy (6e10 Msun, 552 km/s)': (6e10, 552e3),
           'Sgr A* (4e6 Msun, 552 km/s)': (4e6, 552e3)}
out = {'a0': a0, 'q_c [s^-2]': q, 'comparators': {'L* [pc]': 25.0, 'MUT1 edge [pc]': 0.06, 'solar-system screen [pc]': 100*AU/pc},
       'systems': {}}
for k, (m, v) in systems.items():
    GM = G*m*Msun
    rec = {'GM/v^2 [AU]': GM/v**2/AU, 'GM/v^2 [pc]': GM/v**2/pc}
    for fl, a in a0.items():
        rec[f'r_M [pc] ({fl})'] = math.sqrt(GM/a)/pc
    for ql, qq in q.items():
        r0 = (GM/qq)**(1/3)
        rec[f'r_0 [pc] ({ql})'] = r0/pc; rec[f'r_pk [pc] ({ql})'] = 0.4**(1/3)*r0/pc
        rec[f'r_0 / L* ({ql})'] = r0/pc/25.0
    out['systems'][k] = rec
    print(k, {kk: (round(vv, 4) if vv > 1e-3 else f'{vv:.3g}') for kk, vv in rec.items()})
out['c/H0 [Mpc]'] = c/H0/pc/1e6
json.dump(out, open('bhs1_a2_numbers.json', 'w'), indent=1)
