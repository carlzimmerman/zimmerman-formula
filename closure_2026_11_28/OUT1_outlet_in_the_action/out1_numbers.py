#!/usr/bin/env python3
"""OUT1 per-cell numbers and grade (FROZEN_CRITERIA.md sections 1-4). Independent SI computation.
Usage: nice -n 19 python3 -I -B out1_numbers.py OUT.json [--mutate MT1|MT3] > OUT.out
Inputs read (read-only): MSE1 mse1_numbers.json (x_k, x_ta and the numbers KA1 compares to), MDF1 mdf1_numbers.json (KA2).
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
from scipy.integrate import quad

MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
# SI constants (CODATA / IAU); cosmology as MSE1 (H0 67.4, Om 0.31, OL 0.69)
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
GYR = 3.15576e16; H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LSTAR = {"canonical": 21.7 * PC, "alt": 22.9 * PC}              # QX17B FROZEN_CRITERIA.md:5
B = 0.3                                                         # Plummer scale in r_M (MSE1)
LAM_SPIN = 0.05; VT_OVER_VK = 0.1                               # generous spin inputs (criteria b2)
CS_H7 = 13e3; Z_H7 = 2.5; CS_H6 = 330e3                         # SLR1 H7 upper end, H6 upper end (generous)
H8 = {"canonical": 0.33, "alt": 0.19}
GAMMA_MULT = 1e16 if MUT == "MT3" else 1.0
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def w(s):
    return 0.5 * s * s if MUT == "MT1" else -s - math.log1p(-s)
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=0, epsrel=1e-11)[0]
rho_crit = 3 * H0**2 / (8 * math.pi * G); rho_m0 = OMM * rho_crit
t0 = qd(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1.0)

mse = json.load(open(os.path.join(REPO, "closure_2026_11_24", "MSE1_multistream_held_edge", "mse1_numbers.json")))["rows"]
mdf = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
sha = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
P(f"OUT1 numbers; criteria {sha[:12]}; mutate {MUT}; t0 = {t0/GYR:.4f} Gyr; SI throughout, then ratios.")

rows = []
for m in mse:
    fo, k, lM = m["footing"], m["k"], m["logMb"]
    a0 = FOOT[fo]; M = 10**lM * MSUN
    rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25; tu = rM / vf
    Rk = m["x_k"] * rM; Rta = m["x_ta"] * rM
    Mb = lambda r: M * r**3 / (r * r + (B * rM)**2) ** 1.5
    def g(r):
        gN = G * Mb(r) / r**2; return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    Qph = lambda r: g(r) * r * r / G - Mb(r)                  # phantom (held) charge inside r, kg
    s = G * Qph(Rk) / (a0 * Rk**2)
    FT = Rk**2 * a0**2 * w(s) / G                             # N; = 4 pi R^2 W_SI, W_SI = a0^2 w / (4 pi G)
    T = FT / (4 * math.pi * Rk**2)                            # Pa
    vk = math.sqrt(2 * qd(g, Rk, Rta))
    hR = 1e-5 * Rk; Qp = (Qph(Rk + hR) - Qph(Rk - hR)) / (2 * hR)
    V = (8 / 9) * Rk / t0                                     # front speed (MDF1 / MSE1)
    Qdot = Qp * V
    Lam = FT / (vk * Qdot); sig = 1 / Lam
    Pout = FT * vk / 2
    Mneed = (1 - sig) * FT
    # ---- KA1 / KA2
    ka1 = max(abs(FT / (M * a0) / m["F_T"] - 1), abs(Lam / m["Lambda"] - 1), abs(Pout / m["P_out_W"] - 1))
    md = [x for x in mdf if x["footing"] == fo and x["z"] == 0.0 and x["k"] == k and abs(x["logMb"] - lM) < 1e-9][0]
    ka2 = abs((V / c) / md["V_over_c"] - 1)
    # ---- (a) gamma_L sector
    gamL = 2 * math.pi * G * LSTAR[fo]**2 * GAMMA_MULT         # gamma_L = K Lstar^2 / 2, K = 4 pi G (QX17B:32)
    rhoDE = 4 * a0**2 / (c * c * G)                           # b = rho_DE from a0 = (1/2) c sqrt(G rho_DE)
    Pi = lambda r: (Qph(r * (1 + 1e-6)) - Qph(r * (1 - 1e-6))) / (2e-6 * r) / (4 * math.pi * r * r)
    PiR = Pi(Rk); q = PiR / rhoDE
    dPi = (Pi(Rk * (1 + 1e-4)) - Pi(Rk * (1 - 1e-4))) / (2e-4 * Rk)
    Pmag = a0 * s / (4 * math.pi * G)                          # K|P| = a0 s
    # with q >= 1: F = Pi^2/2, F' = Pi, F'' = 1 (checked below)
    Fv = 0.5 * PiR**2; Fpv = PiR
    dl_r = -g(Rk) / c**2                                       # d_r ln Q = -d_r ln N ~ -g/c^2
    calD = dPi - Fpv * dl_r
    Trr_g = gamL * (-Fv + PiR * Fpv - Pmag * calD)             # gamma part of T^P_rr (P radial: h P.D - 2 P_r D_r = -P D)
    W_SI = a0**2 * w(s) / (4 * math.pi * G)
    Rp_a = abs(Trr_g) * 4 * math.pi * Rk**2 / Mneed            # skin side: F' = 0 exactly (Pi < 0); this is the law face
    RE_a = abs(Trr_g) * V * 4 * math.pi * Rk**2 / Pout         # generous: all its work at the moving edge counted as removed
    gPi = gamL * PiR / c**2                                    # dimensionless (1 + gamma Pi/c^2)
    eF_over_W = gamL * Fv / W_SI
    J2_ratio = gPi * Qph(Rk) / (t0 * Qdot)                     # second flux, projected lambda, d_t Pi <= Pi/t0
    JN_ratio = (g(Rk) * V / c**2) * Qph(Rk) / Qdot             # form-dependent piece n.d ln N <= g V / c^2 at the skin
    # ---- (b) non-spherical
    eps2 = 5 * (B / m["x_k"])**2
    Rp_b1 = eps2 * 2.11 * FT / Mneed                           # l = 2 share of the skin's gravity (HRE1 F2 <= 2.11 T)
    Rp_b2 = -(0.5 * VT_OVER_VK**2) * sig * FT / Mneed          # spin lowers the radial ram supply (sign: worse)
    tang_extra = VT_OVER_VK * sig                              # tangential momentum to dispose, / F_T
    dM_b3 = Mneed / (M * a0)                                   # equivalent extra mass at r_M if handed to baryons (M_b)
    Mtot = M + Qph(Rk)
    PGW = (G / c**5) * eps2**2 * Mtot**2 * vk**6 / Rk**2
    RE_b4 = PGW / Pout; Rp_b4 = (PGW / c) / Mneed
    # ---- (c) clock modes
    cL = LSTAR[fo] * math.sqrt(GAMMA_MULT) * math.sqrt(2 * math.pi * G * PiR)
    om0 = math.sqrt(4 * math.pi * G * PiR)
    tcross_L = Rk / cL / GYR
    cs_need = vk * math.sqrt(2 * (1 - sig) / sig)
    Q1_need = (cs_need / c)**2
    rho_d = 2 * k * Qdot / (4 * math.pi * Rk**2 * vk)          # generous stream density at R_k (k passes, in and out)
    rho_f = rho_m0 * (1 + Z_H7)**3
    cs_H7_at_Rk = CS_H7 * math.sqrt(rho_d / rho_f)              # one constant mu_K: n = 1 polytrope c_s ~ rho^(1/2)
    cs_H6_at_Rk = CS_H6 * math.sqrt(rho_d / rho_m0)
    row = dict(footing=fo, k=k, logMb=lM, x_k=m["x_k"], R_k_kpc=Rk / KPC, v_f_kms=vf / 1e3, F_T_Mba0=FT / (M * a0), T_Pa=T,
               v_k_kms=vk / 1e3, V_kms=V / 1e3, V_over_c=V / c, Lambda=Lam, sigma=sig, M_need_N=Mneed, P_out_W=Pout,
               KA1_rel=ka1, KA2_rel=ka2,
               a=dict(q=q, gammaPi_over_c2=gPi, Trr_gamma_over_T=Trr_g / T, Rp=Rp_a, RE=RE_a, eF_over_W=eF_over_W,
                      J2_over_Qdot=J2_ratio, JN_over_Qdot=JN_ratio, skin_Rp=0.0, skin_RE=0.0, clockframe_energy_flux=0.0),
               b=dict(eps2=eps2, Rp_b1=Rp_b1, RE_b1=0.0, Rp_b2=Rp_b2, tang_extra_over_FT=tang_extra, dM_b3_Mb=dM_b3,
                      H8_line=H8[fo], b3_health="FAILS H8" if dM_b3 > H8[fo] else "ok", P_GW_W=PGW, RE_b4=RE_b4, Rp_b4=Rp_b4),
               c=dict(c_L_kms=cL / 1e3, omega0_per_Gyr=om0 * GYR, t_cross_leaf_Gyr=tcross_L, RE_c2=0.0, Rp_c2_out=0.0,
                      cs_need_kms=cs_need / 1e3, Mach_infall_needed=vk / cs_need, Q1_need=Q1_need,
                      rho_d_over_rho_m0=rho_d / rho_m0, cs_allowed_H7_kms=cs_H7_at_Rk / 1e3, cs_allowed_H6_kms=cs_H6_at_Rk / 1e3,
                      c3_health=("FAILS H7" if cs_need > cs_H7_at_Rk else "ok") + ("; FAILS H6" if cs_need > cs_H6_at_Rk else ""),
                      Rp_c3_record=0.0, RE_c3_record=0.0))
    rows.append(row)
    P(f"{fo[:5]} k{k} {lM:>5} | R_k {Rk/KPC:6.1f} kpc v_k {vk/1e3:6.1f} V {V/1e3:5.2f} km/s V/c {V/c:.2e} | F_T {FT/(M*a0):.4f} M_b a0 "
      f"Lam {Lam:.2f} M_need {Mneed:.3e} N P_out {Pout:.3e} W | KA1 {ka1:.1e} KA2 {ka2:.1e}")
    P(f"     (a) q {q:.1f} gamma Pi/c^2 {gPi:.2e} T_rr^gamma/T {Trr_g/T:.2e} R_p {Rp_a:.2e} R_E {RE_a:.2e} | gamma F/W {eF_over_W:.2e} "
      f"J2/Qdot {J2_ratio:.2e} JN/Qdot {JN_ratio:.2e} | skin: F' = 0 -> 0, 0")
    P(f"     (b) eps2 {eps2:.2e} R_p(b1) {Rp_b1:.2e} R_p(b2) {Rp_b2:.2e} tang {tang_extra:.3f} F_T | b3 extra mass {dM_b3:.2f} M_b vs H8 {H8[fo]} "
      f"| P_GW {PGW:.2e} W R_E(b4) {RE_b4:.2e} R_p(b4) {Rp_b4:.2e}")
    P(f"     (c) leaf c_L {cL/1e3:.2e} km/s omega0 {om0*GYR:.1f}/Gyr cross {tcross_L:.2e} Gyr | dust c_s,need {cs_need/1e3:.0f} km/s "
      f"(Mach {vk/cs_need:.2f}, Q-1 {Q1_need:.1e}); allowed at R_k: H7 {cs_H7_at_Rk/1e3:.0f}, H6 {cs_H6_at_Rk/1e3:.0f} km/s "
      f"(rho_d {rho_d/rho_m0:.0f} rho_m0)")
    if q < 1: P("     WARNING q < 1: F = Pi^2/2 not exact here")

# ---- grade
def grade(fo):
    rr = [r for r in rows if r["footing"] == fo]
    cons = {
        "(a) gamma_L F(Pi) + lambda": [(r["a"]["Rp"], r["a"]["RE"], "ok") for r in rr],
        "(b) non-spherical (b1 quadrupole, b2 spin, b4 GW)": [(max(r["b"]["Rp_b1"], r["b"]["Rp_b2"], r["b"]["Rp_b4"]),
                                                            max(r["b"]["RE_b1"], r["b"]["RE_b4"]), "ok") for r in rr],
        "(b3) momentum handed to baryons": [(1.0, 0.0, r["b"]["b3_health"]) for r in rr],
        "(c1) tensor modes": [(r["b"]["Rp_b4"], r["b"]["RE_b4"], "ok") for r in rr],
        "(c2) leaf modes": [(r["c"]["Rp_c2_out"], r["c"]["RE_c2"], "ok") for r in rr],
        "(c3) dust acoustic, record's mu_K = 0": [(r["c"]["Rp_c3_record"], r["c"]["RE_c3_record"], "ok") for r in rr],
        "(c3') dust pressure at the needed c_s": [(1.0, 0.0, r["c"]["c3_health"]) for r in rr],
    }
    words = {}
    for name, v in cons.items():
        sup = all(p >= 1 and e >= 1 and h == "ok" for p, e, h in v)
        bad = [h for _, _, h in v if h != "ok"]
        words[name] = ("SUPPLIES" if sup else ("FAILS HEALTH" if bad else "SHORT"),
                       max(p for p, _, _ in v), max(e for _, e, _ in v))
    lane = "OUTLET FOUND (CANDIDATE)" if any(w_[0] == "SUPPLIES" for w_ in words.values()) else "NO OUTLET IN THE ACTION AS WRITTEN"
    return words, lane
res = {}
for fo in ("canonical", "alt"):
    words, lane = grade(fo); res[fo] = dict(words=words, lane=lane)
    P(f"\n{fo}: lane word {lane}")
    for n_, (wd, mp, me) in words.items():
        P(f"   {n_}: {wd}; max R_p {mp:.2e}, max R_E {me:.2e}")
ka1 = max(r["KA1_rel"] for r in rows); ka2 = max(r["KA2_rel"] for r in rows)
P(f"\nKA1 max rel {ka1:.2e} (line 2e-3): {'PASS' if ka1 <= 2e-3 else 'FAIL'}; KA2 max rel {ka2:.2e} (line 2e-3): {'PASS' if ka2 <= 2e-3 else 'FAIL'}")
if MUT == "MT1": P("MT1 (w = s^2/2):", "BITES (KA1 fails)" if ka1 > 2e-3 else "DOES NOT BITE")
if MUT == "MT3":
    yes = any(r["a"]["Rp"] >= 1 for r in rows)
    P("MT3 (gamma_L x 1e16):", "BITES (grader returns R_p >= 1 for (a))" if yes else "DOES NOT BITE")
json.dump(dict(lane="OUT1", mutate=MUT, criteria_sha256=sha, t0_Gyr=t0 / GYR, rows=rows, grade=res, KA1=ka1, KA2=ka2, log=LOG),
          open(sys.argv[1], "w"), indent=1)
