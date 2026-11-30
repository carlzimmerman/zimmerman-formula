#!/usr/bin/env python3
"""XFI1 cells (FROZEN_CRITERIA.md): the isolated Hernquist bodies, speeds, readouts and the dimensionless scales of the
moving isolated galaxy, per footing.  python3 xfi1_cells.py -> xfi1_cells.json (+ table)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
G, MSUN, PC = 6.67430e-11, 1.989e30, 3.0856775814913673e16; KPC = 1e3 * PC; GYR = 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; LFLOOR = {"canonical": 21.68, "alt": 22.85}
LOGM = [8.5, 9.0, 9.5, 10.8]; RD_KPC = {8.5: 1.0, 9.0: 1.4, 9.5: 2.0, 10.8: 3.0}; A_OVER_RD = 0.695
VS = [50.0, 150.0, 300.0, 600.0]; RREAD_RD = [2.0, 4.0, 6.0]
OMEGA_B = 0.0224; RHOCRIT100 = 2.775e11 / 1e18                      # Msun pc^-3 for h = 1
Q_INF = 5.41 * OMEGA_B * RHOCRIT100                                  # Msun pc^-3
H0_KMSMPC = {"canonical": 67.4, "alt": 67.4}; T_H = {f: 977.8 / H0_KMSMPC[f] for f in A0}   # 1/H0 in Gyr
def law(gN, a0): return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
out = dict(lane="XFI1", a0=A0, L_floor_pc=LFLOOR, q_inf_Msun_pc3=Q_INF, q_inf_note="5.41 x omega_b rho_crit,100, omega_b 0.0224",
           t_H_Gyr=T_H, cells={})
rows = []
for f in A0:
    out["cells"][f] = []
    for lm in LOGM:
        M = 10 ** lm * MSUN; a = A_OVER_RD * RD_KPC[lm] * KPC; Vf = (G * M * A0[f]) ** 0.25
        for V in VS:
            v = V * 1e3; qinf = Q_INF * MSUN / PC ** 3
            cs = math.sqrt(2 * math.pi * G * (LFLOOR[f] * PC) ** 2 * qinf)
            c = dict(logM=lm, M_Msun=10 ** lm, R_d_kpc=RD_KPC[lm], a_pc=a / PC, V_kms=V, V_f_kms=Vf / 1e3,
                     gpar=G * M / (a * v * v), kappa_q=4 * math.pi * G * qinf * a * a / v ** 2, a0_code=A0[f] * a / v ** 2,
                     M_inf=v / cs, c_s_kms=cs / 1e3, Vf2_over_V2=(Vf / v) ** 2, readouts=[])
            for x in RREAD_RD:
                r = x * RD_KPC[lm] * KPC; gN = G * M / (r + a) ** 2; g = law(gN, A0[f]); gq = g * A0[f] / (A0[f] + g)
                rho_ph = (1 / (4 * math.pi * G * r * r)) * ((r * 1.0001) ** 2 * (lambda rr: law(G * M / (rr + a) ** 2, A0[f]) * A0[f] / (A0[f] + law(G * M / (rr + a) ** 2, A0[f])))(r * 1.0001)
                                                            - (r * 0.9999) ** 2 * (lambda rr: law(G * M / (rr + a) ** 2, A0[f]) * A0[f] / (A0[f] + law(G * M / (rr + a) ** 2, A0[f])))(r * 0.9999)) / (2e-4 * r)
                c["readouts"].append(dict(r_over_Rd=x, r_kpc=r / KPC, r_code=r / a, gN=gN, g_law=g, D_newton=math.log10(gN / g),
                                          deflection_gN_r_over_V2=gN * r / v ** 2, deflection_g_r_over_V2=g * r / v ** 2,
                                          displaced_pull_over_inertia=gN * r / v ** 2,
                                          supply_ratio_rho_ph_over_q_inf=rho_ph / qinf, t_cross_Myr=r / v / GYR * 1e3,
                                          V_keep_kms=r / (T_H[f] * GYR) / 1e3))
            out["cells"][f].append(c)
            r0 = c["readouts"][1]
            rows.append(f"[{f}] logM {lm} V {V:4.0f}: a {a/PC:6.0f} pc V_f {Vf/1e3:5.1f} gpar {c['gpar']:.3g} kq {c['kappa_q']:.2e} a0c {c['a0_code']:.3g} "
                        f"| at 4 R_d: D_Newton {r0['D_newton']:+.3f} gN r/V2 {r0['deflection_gN_r_over_V2']:.3g} g r/V2 {r0['deflection_g_r_over_V2']:.3g} "
                        f"supply {r0['supply_ratio_rho_ph_over_q_inf']:.2e} t_cross {r0['t_cross_Myr']:.0f} Myr V_keep {r0['V_keep_kms']:.2f} km/s")
json.dump(out, open(os.path.join(HERE, "xfi1_cells.json"), "w"), indent=1)
open(os.path.join(HERE, "xfi1_cells.out"), "w").write("\n".join(rows) + "\n"); print("\n".join(rows))
