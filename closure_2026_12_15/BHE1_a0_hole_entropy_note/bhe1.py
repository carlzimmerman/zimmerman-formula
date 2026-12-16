#!/usr/bin/env python3
"""BHE1: entropy of the black hole whose surface gravity is a0 (criteria e59ee3619c).

Algebra in G = c = hbar = k_B = 1; numbers in SI. Both footings, never pooled. Writes bhe1_results.json and prints a
report ending in the lane word. Run: python3 -I -B bhe1.py
Information only. kappa = 1/2 FITTED. Adopts nothing; changes no gate word.
"""
import json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
G, c, hbar = 6.67430e-11, 2.99792458e8, 1.054571817e-34
Mpc, ly, Msun = 3.0856775814913673e22, 9.4607304725808e15, 1.98892e30
H0 = 67.4e3 / Mpc
OL = 0.6847

rho_crit = 3 * H0**2 / (8 * math.pi * G)
rho_L = OL * rho_crit                                   # kg/m^3
Lam = 8 * math.pi * G * rho_L / c**2                    # 1/m^2
a0 = {"canonical": 0.5 * c * math.sqrt(G * rho_L),
      "alt": c * H0 / math.sqrt(32 * math.pi / 3)}

L_dS = math.sqrt(3 / Lam)
r_N = 1 / math.sqrt(Lam)
S_dS = math.pi * L_dS**2 * c**3 / (G * hbar)            # A/4 in units of k_B, A = 4 pi L^2
lines, out, ok = [], {"inputs": dict(H0_kms_Mpc=67.4, Omega_Lambda=OL, G=G, c=c, hbar=hbar),
                      "Lambda_m2": Lam, "rho_Lambda": rho_L, "L_dS_m": L_dS, "r_Nariai_m": r_N, "S_dS_kB": S_dS}, True
P = lambda s="": (print(s), lines.append(s))
P("BHE1: the a0 black hole's entropy (criteria e59ee3619c)")
P(f"Lambda = {Lam:.6e} m^-2; rho_Lambda = {rho_L:.6e} kg/m^3")
P(f"de Sitter radius L = {L_dS:.6e} m = {L_dS/ly/1e9:.4f} Gly; Nariai radius 1/sqrt(Lambda) = {r_N/ly/1e9:.4f} Gly")
P(f"S_dS = {S_dS:.6e} k_B")

for foot, a in a0.items():
    r_s = c**2 / (2 * a)                                 # Schwarzschild surface gravity c^2/(2 r_s) = a
    M = r_s * c**2 / (2 * G)
    A = 4 * math.pi * r_s**2
    S = A * c**3 / (4 * G * hbar)
    ALam = A * Lam
    ratio = S / S_dS
    k = a / (c**2 * math.sqrt(Lam))                      # kappa/sqrt(Lambda) in geometric units
    x = -k + math.sqrt(k * k + 1)                        # SdS black-hole root with surface gravity a
    MoverMN = 1.5 * x * (1 - x * x / 3)
    ALam_b = 4 * math.pi * x * x
    Sb_over = x * x / 3
    expect_ALam = 32 * math.pi**2 * (a0["canonical"] / a)**2
    expect_ratio = (8 * math.pi / 3) * (a0["canonical"] / a)**2
    e1 = abs(ALam / expect_ALam - 1) < 1e-9 and abs(ratio / expect_ratio - 1) < 1e-9
    e2 = r_s > L_dS > r_N
    e3 = ALam > 12 * math.pi and ALam_b <= 4 * math.pi
    out[foot] = dict(a0=a, r_s_m=r_s, r_s_Gly=r_s / ly / 1e9, M_kg=M, M_Msun=M / Msun, S_kB=S, A_Lambda=ALam,
                     S_over_SdS=ratio, r_s_over_L=r_s / L_dS, r_s_over_rN=r_s / r_N, k=k, sds_x=x, sds_M_over_MN=MoverMN,
                     sds_A_Lambda=ALam_b, sds_S_over_SdS=Sb_over, E1=e1, E2=e2, E3=e3)
    P(f"\n[{foot}] a0 = {a:.6e} m/s^2")
    P(f"  Schwarzschild hole with surface gravity a0: r_s = {r_s:.6e} m = {r_s/ly/1e9:.4f} Gly; M = {M:.4e} kg = {M/Msun:.4e} Msun")
    P(f"  A Lambda = {ALam:.6f} (32 pi^2 = {32*math.pi**2:.6f}); S = {S:.4e} k_B; S/S_dS = {ratio:.6f} (8 pi/3 = {8*math.pi/3:.6f})")
    P(f"  r_s/L = {r_s/L_dS:.6f} (sqrt(8 pi/3) = {math.sqrt(8*math.pi/3):.6f}); r_s/r_N = {r_s/r_N:.6f} (sqrt(8 pi) = {math.sqrt(8*math.pi):.6f})")
    P(f"  SdS hole with surface gravity a0: k = {k:.7f}, x = {x:.7f}, M/M_N = {MoverMN:.7f}, A Lambda = {ALam_b:.6f}, S_b/S_dS = {Sb_over:.6f}")
    P(f"  E1 {'PASS' if e1 else 'FAIL'}  E2 {'PASS' if e2 else 'FAIL'}  E3 {'PASS' if e3 else 'FAIL'}")
    ok &= e1 and e2 and e3

cx = out["canonical"]
e4 = abs(cx["sds_x"] - 0.9052257146978391) < 1e-6 and abs(cx["sds_M_over_MN"] - 0.9869523914096905) < 1e-6 \
    and abs(cx["sds_A_Lambda"] - 10.297306242974512) < 1e-6
P(f"\nE4 (reproduce QW5 canonical near-Nariai numbers to 1e-6): {'PASS' if e4 else 'FAIL -> VOID'}")
out["E4"] = e4
word = "VOID" if not e4 else ("NUMBERS-PASS" if ok else "FAILED")
out["word_numbers"] = word
P(f"NUMBERS WORD: {word} (CERTIFIED also needs the Lean certificate and its failing twin; see the build)")
json.dump(out, open(os.path.join(HERE, "bhe1_results.json"), "w"), indent=1, sort_keys=True)
open(os.path.join(HERE, "bhe1.out"), "w").write("\n".join(lines) + "\n")
