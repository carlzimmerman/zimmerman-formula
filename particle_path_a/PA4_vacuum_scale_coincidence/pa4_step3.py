# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA4 step 3: predictions with nothing left to adjust (alpha, Lambda_s, m fixed by steps 1-2).
(a) transition dispersion vs v*; (b) breakdown radius vs L*; (c) c_s and TF radius (K-ONLY); (d) comoving Jeans
length vs 0.646 Mpc (K-ONLY). Each number by a natural-unit route and an independent SI route.
--mutate: r_b with m^3 in place of m^2, and the TF radius with n = 1 (xi1 = pi); detected; exit 1.
kappa = 1/2 and 5.41 FITTED. POST HOC. Adopts nothing."""
import sys, math
import numpy as np
from scipy.integrate import solve_ivp
from pa4_common import *

MUT = "--mutate" in sys.argv
OUT = []; FAIL = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok: FAIL.append(name)
def word(ratio):
    if 0.5 <= ratio <= 2: return "MATCHES"
    return f"OFF BY {max(ratio, 1/ratio):.3g} ({'above' if ratio > 1 else 'below'})"
S1 = json.load(open(os.path.join(HERE, "pa4_step1.json")))["results"]
S2 = json.load(open(os.path.join(HERE, "pa4_step2.json")))["results"]
P(BANNER); P("PA4 step 3" + (" (MUTATE)" if MUT else ""))

GK = G * MSUN / KPC / 1e6                       # kpc (km/s)^2 / Msun
P(f"G = {GK:.6e} kpc (km/s)^2 / Msun")

# Lane-Emden n = 1/2 (known answer: QX28 KA1, qx28.out line 6: xi1 2.75270, omega1 3.78865; my recalled 3.7871 was wrong)
def lane_emden(n):
    def f(x, y): return [y[1], -max(y[0], 0.0) ** n - 2 * y[1] / x]
    ev = lambda x, y: y[0]; ev.terminal = True; ev.direction = -1
    x0 = 1e-6; s = solve_ivp(f, [x0, 20], [1 - x0 ** 2 / 6, -x0 / 3], events=ev, rtol=1e-11, atol=1e-13)
    xi1 = float(s.t_events[0][0]); return xi1, float(-xi1 ** 2 * s.y_events[0][0][1])
xi1, om = lane_emden(1.0 if MUT else 0.5)
check(f"KA Lane-Emden n = 1/2: xi1 {xi1:.5f} (QX28 2.75270), omega {om:.5f} (QX28 3.78865)", abs(xi1 - 2.75270) < 1e-4 and abs(om - 3.78865) < 1e-4)

# PA2's cosmic corner (pa2.py lines 218-222)
OD, H0C = 0.1196, 65.0; hh = H0C / 100; OMD0 = OD / hh ** 2; RHOD0 = OD * 277.5
def lamJ(z, K):
    cs = math.sqrt(3 * K) * RHOD0 * (1 + z) ** 3; a = 1 / (1 + z)
    kJ = math.sqrt(1.5 * OMD0 * a ** -3) * H0C / cs; return 2 * math.pi * (1 + z) / kJ
def lamJ_SI(z, K):                              # independent: k_J^2 = 4 pi G rho / c_s^2 in SI, comoving
    rho = RHOD0 * MSUN_KPC3 * (1 + z) ** 3; cs = math.sqrt(3 * K_to_SI(K)) * rho
    kphys = math.sqrt(4 * math.pi * G * rho) / cs; return 2 * math.pi / kphys * (1 + z) / MPC

res = {}
for f in FEET:
    P(f"\n===== [{f}] =====")
    L = S1[f]["Lambda_s_eV"]; al = S1[f]["alpha"]; m = S2[f]["m_eV"]; mkg = m * EV / C ** 2
    a0 = S1[f]["a0_SI"]; r = {}
    # ---------------- (a) transition dispersion
    def sigc(rho_kg):                            # SI
        return ((2 * math.pi) ** 1.5 * HBAR ** 3 * rho_kg / (ZETA32 * mkg ** 4)) ** (1 / 3)
    def sigc_nat(rho_kg):
        return ((2 * math.pi) ** 1.5 * rho_to_nat(rho_kg) / (ZETA32 * m ** 4)) ** (1 / 3) * C
    dens = {"primary (5.41/6.41) x 200 rho_crit": 5.41 / 6.41 * 200 * RHO_CRIT,
            "QX28 rhoX 184.19 Msun/kpc^3": 184.19369889550617 * MSUN_KPC3, "1e7 Msun/kpc^3": 1e7 * MSUN_KPC3}
    ra = {}
    for k, rk in dens.items():
        s1, s2 = sigc(rk), sigc_nat(rk)
        check(f"(a) sigma_c two routes ({s1/1e3:.6g} vs {s2/1e3:.6g} km/s)", abs(s1 / s2 - 1) < 1e-6)
        Vc = math.sqrt(2) * s1 / 1e3; ra[k] = dict(rho_kg_m3=rk, rho_Msun_kpc3=rk / MSUN_KPC3, sigma_c_kms=s1 / 1e3, Vc_kms=Vc,
                                                   ratio=Vc / VSTAR[f], word=word(Vc / VSTAR[f]))
        P(f"(a) {k} ({rk/MSUN_KPC3:.4g} Msun/kpc^3): sigma_c {s1/1e3:.4g} km/s, V_c = sqrt2 sigma_c {Vc:.4g} km/s vs v* {VSTAR[f]} -> ratio {Vc/VSTAR[f]:.3g}, {word(Vc/VSTAR[f])}")
    r["a"] = ra
    # ---------------- (b) breakdown radius
    def rb_nat(Msun, rho_kg):
        Mev = kg_to_eV(Msun * MSUN); rhon = rho_to_nat(rho_kg)
        x = math.sqrt(al * Mev / (8 * math.pi * MPL_RED_EV)) * 2 * L * m ** (3 if MUT else 2) / rhon   # eV^-1
        return eVinv_to_m(x)
    def rb_SI(Msun, rho_kg):                     # v_s(r) = M_Pl sqrt(a0 G M) hbar / (alpha Lambda m r c eV) = c_s/c
        cs = math.sqrt(3 * K_to_SI(KMIN[f])) * rho_kg
        return MPL_RED_EV / (al * L * m) * math.sqrt(a0 * G * Msun * MSUN) * HBAR / (C * EV) / (cs / C)
    rbr = {}
    for (Mm, rk, lab) in ((1.0, 1e7, "1 Msun at 1e7 Msun/kpc^3 (primary)"), (1e6, 1e7, "1e6 Msun at 1e7 Msun/kpc^3"),
                          (1e11, 1e7, "POST HOC 1e11 Msun at 1e7 Msun/kpc^3"), (1e11, 1e5, "POST HOC 1e11 Msun at 1e5 Msun/kpc^3")):
        x1, x2 = rb_nat(Mm, rk * MSUN_KPC3), rb_SI(Mm, rk * MSUN_KPC3)
        check(f"(b) r_b two routes ({x1/PC:.6g} vs {x2/PC:.6g} pc)", abs(x1 / x2 - 1) < 1e-5)
        rM = math.sqrt(G * Mm * MSUN / a0)
        e = dict(r_b_pc=x1 / PC, r_b_AU=x1 / AU, r_M_pc=rM / PC)
        if Mm == 1.0: e.update(ratio=x1 / PC / LSTAR_PC, word=word(x1 / PC / LSTAR_PC))
        else: e.update(word="NOT COMPARABLE (no record number for this mass)" if Mm == 1e6 else "POST HOC, reported")
        rbr[lab] = e
        P(f"(b) {lab}: r_b = {x1/PC:.4g} pc ({x1/AU:.4g} AU); context sqrt(GM/a0) = {rM/PC:.4g} pc; {e['word']}"
          + (f" vs L* {LSTAR_PC} pc, ratio {e['ratio']:.3g}" if 'ratio' in e else ""))
    r["b"] = rbr
    # ---------------- (c) c_s and TF radius (K-ONLY)
    cs7 = math.sqrt(3 * KMIN[f]) * 1e7
    Mx = R_SHARE * 1e11
    a5 = 1.5 * KMIN[f] * Mx / (16 * math.pi ** 2 * GK * om); Rtf = xi1 * a5 ** 0.2
    a5SI = 1.5 * K_to_SI(KMIN[f]) * Mx * MSUN / (16 * math.pi ** 2 * G * om); RtfSI = xi1 * a5SI ** 0.2 / KPC
    check(f"(c) R_TF two unit systems ({Rtf:.6g} vs {RtfSI:.6g} kpc)", abs(Rtf / RtfSI - 1) < 1e-5)
    rhoc = Mx / (4 * math.pi * (a5 ** 0.2) ** 3 * om); csc = math.sqrt(3 * KMIN[f]) * rhoc
    r["c"] = dict(cs_1e7_kms=cs7, R_TF_kpc=Rtf, rho_c_Msun_kpc3=rhoc, cs_centre_kms=csc, record_R_TF_kpc=QX28_RTF_1E11[f],
                  ratio=Rtf / QX28_RTF_1E11[f], word="K-ONLY; " + word(Rtf / QX28_RTF_1E11[f]))
    P(f"(c) c_s at 1e7 Msun/kpc^3 {cs7:.4g} km/s; self-gravitating TF (n = 1/2) radius of {Mx:.3g} Msun: {Rtf:.4g} kpc "
      f"(central rho {rhoc:.3g} Msun/kpc^3, c_s there {csc:.3g} km/s) vs QX28 {QX28_RTF_1E11[f]} kpc (with baryons): {r['c']['word']}")
    # ---------------- (d) comoving Jeans length (K-ONLY)
    rd = {}
    for z in (10, 100, 1089):
        l1, l2 = lamJ(z, KMIN[f]), lamJ_SI(z, KMIN[f])
        check(f"(d) z {z}: lambda_J two routes ({l1:.6g} vs {l2:.6g} Mpc; 1e-3) and PA2's {PA2_LAMJ[f][z]} (3 %)",
              abs(l1 / l2 - 1) < 1e-3 and abs(l1 / PA2_LAMJ[f][z] - 1) < 0.03)
        rd[z] = dict(lambda_J_Mpc=l1, ratio=l1 / JLINE_MPC, word="K-ONLY; " + word(l1 / JLINE_MPC))
        P(f"(d) z {z}: lambda_J {l1:.4g} Mpc vs line {JLINE_MPC}: {rd[z]['word']}")
    r["d"] = rd
    r["abundance"] = "NOT COMPARABLE (the 5.41 is set by initial conditions in this model, not by Lambda_s, alpha or m)"
    r["third_caustic"] = "NOT COMPARABLE (an equilibrium condensate has no infall caustic; R_3 = 0.535 R_fold has no single record number)"
    P(f"abundance: {r['abundance']}\nthird caustic: {r['third_caustic']}")
    res[f] = r

if MUT: P(f"MUTATE: {len(FAIL)} checks failed -> {'BITES, exit 1' if FAIL else 'DOES NOT BITE'}")
dump("pa4_step3_MUTATE.json" if MUT else "pa4_step3.json", dict(results=res, fails=FAIL))
open(os.path.join(HERE, "pa4_step3_MUTATE.out" if MUT else "pa4_step3.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAIL else 0)
