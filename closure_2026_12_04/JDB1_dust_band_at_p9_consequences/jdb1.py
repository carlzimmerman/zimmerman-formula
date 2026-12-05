"""JDB1: form B's dust band at P9 -- the prediction (linear) and the measurements that could see it.

Criteria: FROZEN_CRITERIA.md (committed alone first). Departure D1 (DEPARTURES.md): rho_gal,Sun printed beside.
Run:   caffeinate -i nice -n 17 python3 -I -B jdb1.py            -> jdb1.out / jdb1.json
Twins: ... jdb1.py --twin T1 (mu_K 1e5) | T2 (mu_K 100) | T3 (rho~_min x 100)  -> jdb1_T*.out / .json
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os, sys
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
TAG = f"_{TWIN}" if TWIN else ""
lines = []
def P(s=""):
    print(s); lines.append(s)

# ---------------- constants (SI)
G = 6.67430e-11; c = 2.99792458e8; GM = 1.32712440018e20; Msun = 1.98847e30; Mearth = 5.9722e24
AU = 1.495978707e11; pc = 3.0856775814913673e16; Mpc = 1e6 * pc; kpc = 1e3 * pc
Myr = 3.15576e13; Gyr = 1e3 * Myr; K = 4 * math.pi * G
MSUN_PC3 = Msun / pc ** 3
FOOT = {  # a0, rho~_min (V3X README:105), M_theta range (V3X), rho_gal,Sun Msun/pc^3 (V3X FROZEN:79), (omega_d, h) STF1:19
    "canonical": dict(a0=9.3603e-11, rt=3.98e-6, M=(3.20, 10.24), rho_sun=0.0447, od=0.12094000633665247, h=0.6740779913310114),
    "alt": dict(a0=1.1312e-10, rt=3.36e-6, M=(2.82, 7.95), rho_sun=0.0514, od=0.12092857774222121, h=0.6739978899187015),
}
GAMMA_L = 1.934e5           # FBR1 D2 (from V3X)
MU_REC = 1e9                # per Mpc, P9 (the record's input; KA1 always uses it)
MU = {"T1": 1e5, "T2": 100.0}.get(TWIN, 1e9)
RT_PLANT = 100.0 if TWIN == "T3" else 1.0
R_MARS, R_SAT = 1.524 * AU, 9.537 * AU
B_MARS, B_SAT = 1.4e-15, 7.0e-15            # ARA2 FROZEN_CRITERIA:51
B_RHO = 1.1e-20 * 1e3                       # STF1 RESULT:121, kg/m^3
MU_LINE = 631.0                             # STF1 RESULT:53 (S5)
T_LIST = [("0.1 Gyr", 0.1 * Gyr), ("0.23 Gyr (one Galactic orbit, stated)", 0.23 * Gyr),
          ("4.57 Gyr (Solar System age)", 4.57 * Gyr), ("13.8 Gyr", 13.8 * Gyr)]
REACH = 1e-3                                # 'NOT REACHED' margin (criteria section 6)
RES = dict(lane="JDB1", twin=TWIN, mu_K_per_Mpc=MU, rho_plant=RT_PLANT)

P("JDB1 dust band at P9. Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.")
if TWIN: P(f"*** TWIN {TWIN}: mu_K = {MU:g} per Mpc, rho~_min x {RT_PLANT:g} ***")

def disp(k, rt, M, mut):
    chi = k ** 2 / (M + GAMMA_L * k ** 2) + mut ** 2
    return rt * (k ** 2 / chi - 1.0)

def kc_num(M, mut):
    return brentq(lambda k: k ** 2 - (k ** 2 / (M + GAMMA_L * k ** 2) + mut ** 2), 1e-12, 1e6, xtol=1e-14, rtol=1e-14)

# ---------------- second route: sympy closed forms
ks, Ms, gs, ms, rs = sp.symbols("k M gamma mu rho", positive=True)
chis = ks ** 2 / (Ms + gs * ks ** 2) + ms ** 2
w2s = rs * (ks ** 2 / chis - 1)
x = sp.symbols("x", positive=True)
quad_eq = sp.expand((x - (x / (Ms + gs * x) + ms ** 2)) * (Ms + gs * x))
xroots = sp.solve(sp.Eq(quad_eq, 0), x)
lim_ir = sp.limit(w2s, ks, 0)
lim_uv = sp.limit(w2s / (rs * ks ** 2), ks, sp.oo)
P(f"sympy: omega^2(k->0) = {lim_ir};  omega^2/(rho k^2)(k->oo) = {sp.simplify(lim_uv)};  k_c^2 roots of {sp.factor(quad_eq)} = 0")
RES["sympy"] = dict(ir=str(lim_ir), uv=str(sp.simplify(lim_uv)), quad=str(quad_eq))

ka_ok = True
for f, F in FOOT.items():
    a0 = F["a0"]; rM = math.sqrt(GM / a0); rt = F["rt"] * RT_PLANT
    R = RES[f] = {}
    P(f"\n================ [{f}] a0 = {a0:.4e} m/s^2, r_M = {rM:.4e} m = {rM / AU:.1f} AU")
    # ---------- KA1 (record inputs: mu 1e9)
    mutR = MU_REC / Mpc * rM
    kcs = [kc_num(M, mutR) for M in F["M"]]
    kc_sym = [float(max(r.subs({Ms: M, gs: GAMMA_L, ms: mutR}) for r in xroots if r.subs({Ms: M, gs: GAMMA_L, ms: mutR}).is_real and r.subs({Ms: M, gs: GAMMA_L, ms: mutR}) > 0)) ** 0.5 for M in F["M"]]
    lam = [2 * math.pi * rM / k / AU for k in kcs]
    tau_ir = 1 / math.sqrt(rt * a0 / rM) / Myr
    tau_ir_si = 1 / math.sqrt(K * (rt * a0 / (K * rM))) / Myr
    uv = 1 / (1 / GAMMA_L + mutR ** 2)
    want = dict(canonical=(38.59, 57, 6.7e-4), alt=(35.10, 53, 8.1e-4))[f]
    c1 = all(abs(k / want[0] - 1) < 1e-3 for k in kcs)
    c2 = all(abs(l / 1300 - 1) < 0.05 for l in lam)
    c3 = abs(tau_ir - want[1]) <= 1.0
    c4 = abs(float(f"{uv:.1e}") - want[2]) < 1e-12 * 0 + 0.051 * want[2]
    c5 = all(abs(a / b - 1) < 1e-9 for a, b in zip(kcs, kc_sym))
    ok = c1 and c2 and c3 and c4 and c5; ka_ok &= ok
    P(f"KA1 k_c r_M = {kcs[0]:.4f} / {kcs[1]:.4f} (M_theta {F['M'][0]} / {F['M'][1]}; record {want[0]}); sympy root {kc_sym[0]:.4f} / {kc_sym[1]:.4f}; mu r_M {mutR:.4f}")
    P(f"KA1 lambda_c = {lam[0]:.1f} / {lam[1]:.1f} AU (record about 1,300); long-wave e-fold {tau_ir:.2f} Myr (SI route {tau_ir_si:.2f}; record {want[1]}); "
      f"UV omega^2/(rho~ k^2) {uv:.3e} (record {want[2]:.1e}) -> {'PASS' if ok else 'FAIL'} [{c1},{c2},{c3},{c4},{c5}]")
    R["KA1"] = dict(kc_rM=kcs, kc_sym=kc_sym, lambda_c_AU=lam, efold_Myr=tau_ir, uv=uv, pass_=ok)

if not ka_ok:
    P("\nA known answer failed: NO VERDICT. No prediction and no word is computed.")
    RES["words"] = "NO VERDICT"
    open(os.path.join(HERE, f"jdb1{TAG}.out"), "w").write("\n".join(lines) + "\n")
    json.dump(RES, open(os.path.join(HERE, f"jdb1{TAG}.json"), "w"), indent=1, default=float)
    sys.exit(0 if TWIN else 1)

# ---------------- KA2: STF1 P2 / P3 (mu 1e9, the 1/r form)
mus_rec = MU_REC / Mpc
p2 = 1.5 * mus_rec ** 2 * Msun / (4 * math.pi * R_SAT)
p3 = (mus_rec * 2e4 * AU) ** 2 / 2
ka2 = abs(p2 / 1.747e-10 - 1) < 1e-3 and abs(p2 / B_RHO / 1.59e7 - 1) < 5e-3 and abs(p3 / 4.701e3 - 1) < 1e-3
P(f"\nKA2 STF1 P2 mean inside Saturn (1/r form) {p2:.4e} kg/m^3 = {p2 / B_RHO:.3e} x bound; P3 (mu r)^2/2 at 20 kAU {p3:.4e} -> {'PASS' if ka2 else 'FAIL'}")
RES["KA2"] = dict(p2=p2, p2_over=p2 / B_RHO, p3=p3, pass_=ka2)
if not ka2:
    P("KA2 failed: NO VERDICT."); RES["words"] = "NO VERDICT"
    open(os.path.join(HERE, f"jdb1{TAG}.out"), "w").write("\n".join(lines) + "\n")
    json.dump(RES, open(os.path.join(HERE, f"jdb1{TAG}.json"), "w"), indent=1, default=float); sys.exit(0 if TWIN else 1)

# ---------------- R_3 grid (RGK1, variant c, z = 0)
L = np.load(os.path.join(ROOT, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"), allow_pickle=True)
LMG = L["LMG"]; assert float(L["ZG"][0]) == 0.0 and str(L["variants"][0]) == "c"

mus = MU / Mpc
WORDS = {}
for f, F in FOOT.items():
    a0 = F["a0"]; rM = math.sqrt(GM / a0); rt = F["rt"] * RT_PLANT; mut = mus * rM
    R = RES[f]
    P(f"\n================ [{f}] prediction at mu_K = {MU:g} per Mpc")
    # ---------- Q1 / Q2
    kc = [kc_num(M, mut) for M in F["M"]]
    lamc = 2 * math.pi * rM / kc[0]           # m (M_theta lower end; the upper end differs by < 1e-3)
    P(f"Q2 smallest unstable wavelength lambda_c = {lamc / AU:.1f} AU (M_theta upper end {2 * math.pi * rM / kc[1] / AU:.1f}); 1/mu_K = {1 / mus / AU:.1f} AU")
    rho0 = rt * a0 / (K * rM)
    tab = []
    P("Q1 growth: lambda / lambda_c | Gamma^2 / Gamma^2_max | e-fold (Myr) at rho~_min | at rho_gal,Sun (D1)")
    rsun_ratio = F["rho_sun"] * MSUN_PC3 / rho0
    for m in [1.1, 1.5, 2, 5, 10, 100, 1e4, float("inf")]:
        k = 0.0 if m == float("inf") else kc[0] / m
        w2 = disp(k, rt, F["M"][0], mut) if k > 0 else -rt
        g2 = -w2
        tau = 1 / math.sqrt(g2 * a0 / rM) / Myr
        tab.append(dict(lam_over=m, g2_rel=g2 / rt, efold_Myr=tau, efold_sun_Myr=tau / math.sqrt(rsun_ratio)))
        P(f"   {m:>8g} | {g2 / rt:.6f} | {tau:9.2f} | {tau / math.sqrt(rsun_ratio):8.2f}")
    R["Q1"] = tab; R["Q2_lambda_c_AU"] = lamc / AU
    tau0 = tab[-1]["efold_Myr"] * Myr
    # ---------- Q3 / Q4 / Q5
    rho_c = F["od"] * 3 * (100e3 / Mpc) ** 2 / (8 * math.pi * G); rho_b = rho_c / 5.41
    P(f"Q3 rho_0 (rho~_min, the phantom's box minimum) = {rho0:.4e} kg/m^3 = {rho0 / MSUN_PC3:.4e} Msun/pc^3 (record: 0.0055 / 0.0062); "
      f"rho_gal,Sun = {F['rho_sun']} Msun/pc^3 = {rsun_ratio:.2f} x rho_0; cosmic mean cold density {rho_c:.4e} kg/m^3 = {rho_c / MSUN_PC3:.4e} Msun/pc^3")
    Mlam = rho0 * lamc ** 3; Msph = math.pi / 6 * Mlam
    Mlam_sun = Mlam * rsun_ratio; Mlam_cos = rho_c * lamc ** 3
    P(f"Q4 clump one lambda_c across: rho_0 lambda_c^3 = {Mlam / Msun:.3e} Msun = {Mlam / Mearth:.3e} M_earth (sphere {Msph / Msun:.3e} Msun); "
      f"at rho_gal,Sun {Mlam_sun / Msun:.3e} Msun; at the cosmic mean cold density {Mlam_cos / Msun:.3e} Msun")
    ef = {lab: t / tau0 for lab, t in T_LIST}
    P("Q5 e-folds at rho_0 (uniform static background, the Jeans swindle): " + "; ".join(f"{lab}: {n:.1f}" for lab, n in ef.items())
      + f"  [at rho_gal,Sun x {math.sqrt(rsun_ratio):.2f}]")
    P(f"   cosmic mean: 1/sqrt(K rho_c) = {1 / math.sqrt(K * rho_c) / Gyr:.2f} Gyr (in an expanding background growth is a power of a, not exponential)")
    R.update(Q3=dict(rho0=rho0, rho0_msunpc3=rho0 / MSUN_PC3, rho_sun_ratio=rsun_ratio, rho_c=rho_c, rho_b=rho_b),
             Q4=dict(M_cube_Msun=Mlam / Msun, M_cube_Mearth=Mlam / Mearth, M_sphere_Msun=Msph / Msun, M_at_rho_sun=Mlam_sun / Msun, M_cosmic=Mlam_cos / Msun),
             Q5=ef)

    # ---------- Case A: standing-clock branch (Helmholtz, C = 0)
    def g_extra(r): return GM * (math.cos(mus * r) / r ** 2 + mus * math.sin(mus * r) / r) - GM / r ** 2
    def Md(r): return Msun * (mus * r * math.sin(mus * r) + math.cos(mus * r) - 1)
    mean_sat = Md(R_SAT) / (4 / 3 * math.pi * R_SAT ** 3)
    qn = quad(lambda r: mus ** 2 * Msun * math.cos(mus * r) / (4 * math.pi * r) * 4 * math.pi * r ** 2, 0, R_SAT, epsabs=0, epsrel=1e-12)[0]
    gM, gS = g_extra(R_MARS), g_extra(R_SAT)
    # minimax over C (uniform density -mu^2 C / K adds B r to the inward acceleration)
    cands = [-gM / R_MARS, -gS / R_SAT]
    for s in (1, -1):  # (gM + B rM)/bM = s (gS + B rS)/bS
        den = R_MARS / B_MARS - s * R_SAT / B_SAT
        if den != 0: cands.append((s * gS / B_SAT - gM / B_MARS) / den)
    best = min(max(abs(gM + B * R_MARS) / B_MARS, abs(gS + B * R_SAT) / B_SAT) for B in cands)
    r_static = math.pi / (2 * mus)
    rM_A = max(gM / B_MARS, gS / B_SAT, mean_sat / B_RHO)
    P(f"Case A (action alone), standing-clock branch, Helmholtz, C = 0: mean rho_d inside Saturn {mean_sat:.4e} kg/m^3 (quad {qn / (4 / 3 * math.pi * R_SAT ** 3):.4e}) "
      f"= {mean_sat / B_RHO:.3e} x Pitjev-Pitjeva; extra inward acceleration Mars {gM:.4e} m/s^2 = {gM / B_MARS:.3e} x bound, Saturn {gS:.4e} = {gS / B_SAT:.3e} x bound "
      f"(small-r limit G M mu^2 / 2 = {GM * mus ** 2 / 2:.4e})")
    P(f"   C-robustness: min over C of max(Mars, Saturn) ratio = {best:.3e}  (the mean density alone can be cancelled by C; the two-planet acceleration cannot)")
    P(f"   static non-negative branch exists only for r <= pi/(2 mu_K) = {r_static / AU:.1f} AU; at 20 kAU the Helmholtz g/g_N = {math.cos(mus * 2e4 * AU) + mus * 2e4 * AU * math.sin(mus * 2e4 * AU):+.2f} (sign-changing; no non-negative dust state there)")
    # supply
    Rsup = (3 * Md(R_SAT) / (4 * math.pi * rho0)) ** (1 / 3)
    tff = math.pi / 2 * math.sqrt(Rsup ** 3 / (2 * GM)) / Myr
    Om = 229.8e3 / (8.2 * kpc); rJ = (GM / (2 * Om ** 2)) ** (1 / 3)
    P(f"   supply: charge inside Saturn {Md(R_SAT) / Msun:.3e} Msun = {Md(R_SAT) / Mearth:.1f} M_earth; ambient sphere holding it R = {Rsup / AU:.3e} AU = {Rsup / pc:.3f} pc, "
      f"free fall {tff:.2f} Myr; Sun's Jacobi radius {rJ / pc:.2f} pc = {rJ / AU:.3e} AU -> {'supply available inside r_J' if Rsup < rJ else 'supply NOT available inside r_J'}")
    # free-fall branch (beside)
    ff = {v: rho0 * (1 + 2 * GM / (R_MARS * (v * 1e3) ** 2)) for v in (1, 20)}
    need = B_RHO / rho0
    P(f"   beside, free-falling-clock branch: focused density at Mars {ff[1]:.3e} (v 1 km/s) / {ff[20]:.3e} (v 20 km/s) kg/m^3 against {B_RHO:.1e}; "
      f"contrast the band would need at the Sun to reach the density bound: {need:.3e}")
    wA_M1 = "BOUNDED: OUTSIDE" if rM_A > 1 else "BOUNDED: INSIDE"
    wA_M1_ff = "BOUNDED: INSIDE" if max(ff.values()) < B_RHO else "BOUNDED: OUTSIDE"
    R["caseA"] = dict(mean_sat=mean_sat, quad_mean=qn / (4 / 3 * math.pi * R_SAT ** 3), gM=gM, gS=gS, ratio_M=gM / B_MARS, ratio_S=gS / B_SAT,
                      ratio_rho=mean_sat / B_RHO, minimax_C=best, r_static_AU=r_static / AU, Md_sat_Msun=Md(R_SAT) / Msun,
                      R_supply_pc=Rsup / pc, tff_Myr=tff, rJ_pc=rJ / pc, freefall=ff, contrast_needed=need)

    # ---------- clumps against field stars (M2 / M3b), microlensing (M4)
    rho_star, m_star = 0.04 * MSUN_PC3, 0.5 * Msun   # stated, not from the record
    heat = {lab: (rr * Mm) / (rho_star * m_star) for lab, rr, Mm in (("rho_0", rho0, Mlam), ("rho_gal,Sun", rho0 * rsun_ratio, Mlam_sun))}
    Ds, Dl = 8 * kpc, 4 * kpc
    Scrit = c ** 2 * Ds / (4 * math.pi * G * Dl * (Ds - Dl))
    Scl = 2 * rho0 * rsun_ratio * lamc   # delta = 1 (end of linear), at the larger density
    RE = math.sqrt(4 * GM / c ** 2 * Mlam_sun / Msun * Dl * (Ds - Dl) / Ds)
    P(f"Clumps vs field stars (impulsive heating ~ rho M): {heat['rho_0']:.2e} (rho_0) / {heat['rho_gal,Sun']:.2e} (rho_gal,Sun) of the stars' "
      f"(0.04 Msun/pc^3, 0.5 Msun stated)")
    P(f"Microlensing: clump Sigma (delta 1, rho_gal,Sun) {Scl:.3e} kg/m^2 against Sigma_crit {Scrit:.3e} -> {Scl / Scrit:.2e}; "
      f"clump size {lamc / AU:.0f} AU against its Einstein radius {RE / AU:.2e} AU")
    R["clumps"] = dict(heat=heat, Sigma=Scl, Sigma_crit=Scrit, ratio=Scl / Scrit, RE_AU=RE / AU)

    # ---------- Case B: R_3
    fi = list(map(str, L["foots"])).index(f)
    R3 = L["R3_kpc"][fi, 0, :, 0]
    b, a = np.polyfit(LMG, np.log10(R3), 1)
    R3_mw = 10 ** float(np.interp(10.825, LMG, np.log10(R3)))
    R3_star = 10 ** (a + b * 0.0)
    Mb_mw = 10 ** 10.825
    vol_per_mass = (4 / 3 * math.pi * (R3 * kpc) ** 3) / (10 ** LMG * Msun)   # m^3 / kg across the grid
    fV = vol_per_mass * rho_b
    P(f"Case B: R_3(z 0, variant c) Milky Way (log M_b 10.825) = {R3_mw:.2f} kpc; fit log R_3 = {a:.3f} + {b:.4f} log M_b over log M_b {LMG[0]:.0f}-{LMG[-1]:.0f} "
      f"(max fit residual {np.max(np.abs(np.log10(R3) - (a + b * LMG))):.3f} dex); EXTRAPOLATED to 1 Msun: R_3 = {R3_star * 1e3:.2f} pc "
      f"(Sun's Jacobi radius {rJ / pc:.2f} pc)")
    P(f"   the Sun (R_0 8.2 kpc) lies inside the Milky Way's R_3: local volume fraction inside R_3 = 1. "
      f"Cosmic upper bound (every baryon in a slow system): f_V <= {fV.min():.2e} to {fV.max():.2e} over the grid (Milky Way {float(np.interp(10.825, LMG, fV)):.2e})")
    R["caseB"] = dict(R3_mw_kpc=R3_mw, slope=b, R3_1Msun_pc=R3_star * 1e3, fV_min=float(fV.min()), fV_max=float(fV.max()),
                      fV_mw=float(np.interp(10.825, LMG, fV)))

    # ---------- words
    w = {}
    m0 = "BOUNDED: INSIDE" if MU >= MU_LINE else "BOUNDED: OUTSIDE"
    reach_clump = max(heat.values()) < REACH
    reach_lens = Scl / Scrit < REACH
    w["A"] = {
        "M0 CMB-lensing Jeans line": m0,
        "M1 ephemerides": wA_M1,
        "M2 Oort cloud": "NOT EVALUABLE (no non-negative static state beyond %.0f AU; the outcome there is the band's nonlinear one; clump heating alone %s)"
                         % (r_static / AU, "NOT REACHED" if reach_clump else "reached"),
        "M3 wide binaries": "NOT EVALUABLE (no non-negative static state at 2-20 kAU; STF1 P3's 4,701 uses the 1/r form outside its domain; clump heating alone %s)"
                            % ("NOT REACHED" if reach_clump else "reached"),
        "M4 microlensing": "NOT REACHED BY THE DATA" if reach_lens else "NOT EVALUABLE (Sigma within 1e3 of critical)",
        "M5 pulsar timing / substructure": "NOT EVALUABLE (no bound in the record; published bounds assume a clump profile the linear band does not give)",
        "M6 forest / small-scale power": "BOUNDED: INSIDE" if MU >= 1e7 else "NOT EVALUABLE (S3 recorded only at the candidates)",
    }
    w["B"] = {
        "M0 CMB-lensing Jeans line": m0,
        "M1 ephemerides": "BOUNDED: INSIDE (inside the Milky Way's R_3 the cold component is the law's halo; G3 PASSES, CERTIFIED)",
        "M2 Oort cloud": "NOT REACHED BY THE DATA (no band inside R_3; OORT1 NO POWER)",
        "M3 wide binaries": "NOT REACHED BY THE DATA (no band inside R_3; clump heating outside R_3 %s)" % ("far below reach" if reach_clump else "reached"),
        "M4 microlensing": "NOT REACHED BY THE DATA" if reach_lens else "NOT EVALUABLE",
        "M5 pulsar timing / substructure": "NOT EVALUABLE (no bound in the record; the band is absent near the Sun under rule 6)",
        "M6 forest / small-scale power": "BOUNDED: INSIDE" if MU >= 1e7 else "NOT EVALUABLE",
    }
    def lane(ws):
        v = list(ws.values())
        if any(s.startswith("BOUNDED: OUTSIDE") for s in v): return "BOUNDED: OUTSIDE"
        if any(s.startswith("BOUNDED: INSIDE") for s in v): return "BOUNDED: INSIDE"
        if any(s.startswith("NOT REACHED") for s in v): return "NOT REACHED BY THE DATA"
        return "NOT EVALUABLE"
    for case in ("A", "B"):
        P(f"WORDS [{f}] Case {case} ({'action alone' if case == 'A' else 'action with rule 6'}): LANE WORD {lane(w[case])}")
        for kname, s in w[case].items(): P(f"   {kname}: {s}")
    P(f"   beside (never the word): Case A M1 on the free-falling-clock branch: {wA_M1_ff}")
    WORDS[f] = dict(A=w["A"], B=w["B"], laneA=lane(w["A"]), laneB=lane(w["B"]), A_M1_freefall=wA_M1_ff)

RES["words"] = WORDS
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, f"jdb1{TAG}.out"), "w").write("\n".join(lines) + "\n")
json.dump(RES, open(os.path.join(HERE, f"jdb1{TAG}.json"), "w"), indent=1, default=float)
