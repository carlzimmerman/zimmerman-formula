"""BHS1 A1 numbers: r_M = sqrt(GM/a0) on both footings for the systems the brief names, against L* (25 pc) and the
0.06 pc edge; and the C = 0 bound for a hole (the P flux a falling zone can swallow at the horizon)."""
import json, math
G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98841e30; pc = 3.0856775814913673e16
H0 = 67.40e3/(1e6*pc); OmL = 0.6847; kappa = 0.5
rho_c = 3*H0**2/(8*math.pi*G)
a0 = {'canonical': kappa*c*math.sqrt(G*OmL*rho_c), 'alt': kappa*c*math.sqrt(G*rho_c)}
systems = {'Sun (1 Msun)': 1.0, 'wide binary (2 Msun)': 2.0, 'dwarf satellite (1e7 Msun baryons)': 1e7,
           'Milky-Way-like galaxy (6e10 Msun baryons)': 6e10, 'Sgr A* (4e6 Msun)': 4e6}
out = {'a0': a0, 'systems': {}}
for k, m in systems.items():
    out['systems'][k] = {fl: {'r_M [pc]': math.sqrt(G*m*Msun/a)/pc, 'r_M / L*': math.sqrt(G*m*Msun/a)/pc/25.0,
                              'r_M / 0.06 pc': math.sqrt(G*m*Msun/a)/pc/0.06} for fl, a in a0.items()}
# hole, C = 0: free zone r_h < r < r_t carries r^2 P = D <= a0 r_h^2/K (P saturates); the held side needs
# D = (M/4 pi) a0/g_t, so G M a0/g_t <= a0 r_h^2 -> g_t >= G M / r_h^2 = c^4/(4 G M): the junction sits at the horizon scale
for k, m in {'Sgr A*': 4e6, 'M87*': 6.5e9}.items():
    GM = G*m*Msun; rh = 2*GM/c**2
    out['hole_' + k] = {'r_h [m]': rh, 'g_t >= GM/r_h^2 [m/s^2]': GM/rh**2, 'Newtonian radius where g = GM/r_h^2 [r_h]': 1.0}
print(json.dumps(out, indent=1))
json.dump(out, open('bhs1_a1_numbers.json', 'w'), indent=1)
