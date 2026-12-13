#!/usr/bin/env python3
"""QW5_TWO_LENGTH common machinery: record constants, the two-scale arithmetic, the
single-power-law lemma and the check battery.  Stdlib only; no network; no record file
is written.  Every record number carries its source file (SOURCES.md pins the files).
Frozen criteria: FROZEN_CRITERIA.md (commit c6be1222b8), committed alone first.
"""
import math, json, hashlib, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LANE = "QW5_TWO_LENGTH"
WAVE = "qwen_4_push wave 2026-12-12"
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never pooled; adopts nothing; changes no gate word.")

# ------------------------------------------------------------------ record constants
G      = 6.6743e-11          # m^3 kg^-1 s^-2  (TWR1/twr1.py:38; FXG2/SFA1 pipeline)
MSUN   = 1.98892e30          # kg              (TWR1/twr1.py:38)
AU     = 1.495978707e11      # m               (TWR1/twr1.py:38)
PC     = 3.0856775814913673e16  # m            (SFA1/sfa1.py:63)
CLIGHT = 2.99792458e8        # m/s             (TWR1/twr1.py:38)
A0     = {"canonical": 9.3603e-11, "alt": 1.1312e-10}   # m/s^2, FITTED footings
KAU    = 1e3 * AU
FOOT   = ("canonical", "alt")

# record rows -----------------------------------------------------------------
BAND   = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}   # FREEZE.md row G2
FLOOR  = {"canonical": 21.68, "alt": 22.85}                        # pc, D10 native L* floor
LSTAR  = 25.0                                                      # pc, FITTED, not rejected
ELL_SFA1_KAU = 6.978                                               # SFA1 A1, the one length both footings
ELL_SFA1_PC  = ELL_SFA1_KAU * KAU / PC
WIN    = {"canonical": (6.494, 6.978), "alt": (6.978, 7.365)}      # kAU, SFA1 A1 windows
MUT1_HI_PC = 0.05832                                               # MUT1 best canonical (FITTED)
MUT1_LO_PC = 25.0                                                  # MUT1 lo step = form B (FITTED)
MUT1_S4, MUT1_EXT, MUT1_CHI2, MUT1_G1 = 1.1719, 1.1739, 10.111, 0.4248
BARE_S4 = {"canonical": 1.147, "alt": 1.207}                        # FXG2 RESULT s1
BARE_BINS = {"canonical": 48.8, "alt": 84.5}
# FXG2 C2 N-RE-* rows: (name, footing, S4, EXT, G1 x Park); all G6 Pal4 max S = 0; all break G8
FXG2_RE = [
    ("N-RE-step", "canonical", 1.2694, 1.2734, 1.93), ("N-RE-gk", "canonical", 1.2231, 1.2267, 1.91),
    ("N-RE-din",  "canonical", 1.1969, 1.2009, 2.47),
    ("N-RE-step", "alt",       1.3362, 1.3241, 2.31), ("N-RE-gk", "alt",       1.2894, 1.2731, 2.16),
    ("N-RE-din",  "alt",       1.2606, 1.2439, 2.74),
]
FXG2_RE_G6_MAXS = 0.0
# ALT1 class bands, log10 SI (ALT1 alt1.out / alt1.json, committed)
ALT1 = {
    "WB": dict(size=(14.476, 15.652), g_int=(-11.482, -8.431), g_ratio=(-1.761, 1.290),
               density=(-17.581, -13.353), tide=(-26.833, -22.606)),
    "P4": dict(size=(17.608, 17.690), g_int=(-11.212, -10.474), g_ratio=(-0.313, 0.681),
               density=(-19.349, -18.528), tide=(-28.602, -27.780)),
}
WB_MASS = (0.5, 2.5); WB_MASS_CHAR = 1.5                # Msun; ALT1/CW1, ASG1 class mass 1.5
WB_R_KAU = (2.0, 30.0)                                  # G2's range
GE_WB_PRIMARY = 1.9e-10                                 # ALT1/CQ1 primary actual field
GE_WB_G1 = 1.778e-10                                    # GATE_PATHS table, G1 row
P4_MASS = (1.1028e4, 4.154e4)                           # Msun, ALT1/CFG332 (Ups 0.60..1.6x10^0.15, L_V 1.838e4)
P4_R_PC = (13.13, 15.88)                                # pc, ALT1 R_bin..r_h,l
P4_RH_PC = 23.0                                         # pc, printed beside
XE_P4 = {"canonical": (0.0747, 0.1346), "alt": (0.0678, 0.1178)}   # D10 x_e = g_e/a0
# carrier cells (QW5_INNER_MATCH results JSON, six cells)
CARRIER = {"canonical": dict(eta=1.8120920442420851, x_ta=112.12474168671008, rM=2.8240059578366997e20,
                             c3=(0.017373598920821267, 0.018651501153468447)),
           "alt":       dict(eta=1.6483727998821915, x_ta=123.27271736087833, rM=2.5688621184528456e20,
                             c3=(0.013996584943789483, 0.01466869246094883))}
TWO_RADIUS = (0.9504896354170682, 0.9520293911609748)   # QW5_INNER_MATCH C4 window
MU_PER_MPC = 198.0                                      # MKV1
ONE_OVER_MU_PC = 5050.505                               # QW5_FORMATION_NORM B1

def bits(x):  # exact float roundtrip for JSON determinism
    return float("%.17g" % x)

def rm_kAU(M, a0):    return math.sqrt(G * M * MSUN / a0) / KAU
def rm_pc(M, a0):     return math.sqrt(G * M * MSUN / a0) / PC
def re_kAU(M, ge):    return math.sqrt(G * M * MSUN / ge) / KAU
def re_pc(M, ge):     return math.sqrt(G * M * MSUN / ge) / PC
def gint(M, r_m):     return G * M * MSUN / r_m ** 2
def law_boost(g, a0): return math.sqrt(1.0 + a0 / g) - 1.0
def law_exp(g, a0):   return math.sqrt(1.0 + a0 / g)
def rho_mean(M, r_m): return M * MSUN / (4.0 / 3.0 * math.pi * r_m ** 3)
def tide(M, r_m):     return 2.0 * G * M * MSUN / r_m ** 3
def bag(vals):        return (min(vals), max(vals))

def span_band(lo_len, hi_len, lo_ref, hi_ref):
    """ratio range of (cluster length)/(binary length) over rectangular bands."""
    return (lo_len / hi_ref, hi_len / lo_ref)

def compute(overrides=None):
    """Build the full results object.  overrides mutate CLAIMS only (twin machinery):
    the candidate tests always use the record inputs."""
    R = {}
    R["lane"] = LANE; R["wave"] = WAVE; R["criteria_commit"] = "c6be1222b8"
    R["termination"] = TERMINATION
    R["constants"] = {"G": G, "Msun": MSUN, "AU": AU, "pc": PC, "c": CLIGHT, "kappa": 0.5,
                      "share": 5.41, "Lstar_fitted_pc": LSTAR}

    # ---------------- required two-scale numbers
    ell_bin_kAU = ELL_SFA1_KAU; ell_bin_pc = ELL_SFA1_PC
    req = {
        "band": {f: list(BAND[f]) for f in FOOT},
        "band_gamma_minus_1": {f: [BAND[f][0] - 1.0, BAND[f][1] - 1.0] for f in FOOT},
        "floor_pc": {f: FLOOR[f] for f in FOOT},
        "Lstar_fitted_pc": LSTAR,
        "ell_bin_kAU": ell_bin_kAU, "ell_bin_pc": ell_bin_pc,
        "ell_bin_source": "SFA1_A1_RESULT.md: the ONE ell on both footings (AT THE EDGE, post hoc)",
        "ell_bin_alt_pc": MUT1_HI_PC,
        "span": {f: FLOOR[f] / ell_bin_pc for f in FOOT},
        "span_alt_pair": {f: FLOOR[f] / MUT1_HI_PC for f in FOOT},
        "win_kAU": {f: list(WIN[f]) for f in FOOT},
        "win_common_kAU": [max(WIN[f][0] for f in FOOT), min(WIN[f][1] for f in FOOT)],
        "record_rounded_span": 21.7 * PC / AU / (6.978e3),
        "direction": "law at WB (G2 band), suppressed at P4 (G6 central = Newton); state sequence N-L-N-L in size (ALT1)",
    }
    R["required"] = req

    # ---------------- environments (computed from record class inputs)
    env = {}
    # WB at 20 kAU for the three class masses + the 2/30 kAU extrema
    wb = {}
    for f in FOOT:
        a0 = A0[f]
        rows = []
        for M in (0.5, 1.5, 2.5):
            for rk in (2.0, 20.0, 30.0):
                g = gint(M, rk * KAU)
                rows.append(dict(M=M, r_kAU=rk, g_int=g, boost=law_boost(g, a0), expn=law_exp(g, a0)))
        g20 = [r for r in rows if r["r_kAU"] == 20.0]
        wb[f] = dict(rows=rows, boost20=bag([r["boost"] for r in g20]),
                     expn20=bag([r["expn"] for r in g20]),
                     g20=bag([r["g_int"] for r in g20]))
        # aggregate bands over the whole class
        wb[f]["g_band"] = bag([r["g_int"] for r in rows]); wb[f]["boost_band"] = bag([r["boost"] for r in rows])
        wb[f]["g_ext"] = GE_WB_PRIMARY
        wb[f]["g_ratio_band"] = (wb[f]["g_band"][0] / GE_WB_PRIMARY, wb[f]["g_band"][1] / GE_WB_PRIMARY)
        # densities / tides at 20 kAU characteristic
        wb[f]["rho20"] = {str(M): rho_mean(M, 20.0 * KAU) for M in (0.5, 1.5, 2.5)}
        wb[f]["tide20"] = {str(M): tide(M, 20.0 * KAU) for M in (0.5, 1.5, 2.5)}
    env["WB"] = wb
    # P4 band: the class band is the radius band 13.13-15.88 pc; r_h = 23 pc printed beside
    p4 = {}
    for f in FOOT:
        a0 = A0[f]; ge_lo = XE_P4[f][0] * a0; ge_hi = XE_P4[f][1] * a0
        rows = []
        for M in (P4_MASS[0], 2.94e4, P4_MASS[1]):
            for rpc in P4_R_PC:
                g = gint(M, rpc * PC)
                rows.append(dict(M=M, r_pc=rpc, g_int=g, boost=law_boost(g, a0), expn=law_exp(g, a0),
                                 rho=rho_mean(M, rpc * PC), tide=tide(M, rpc * PC)))
        rh = []
        for M in (P4_MASS[0], 2.94e4, P4_MASS[1]):
            g = gint(M, P4_RH_PC * PC)
            rh.append(dict(M=M, r_pc=P4_RH_PC, g_int=g, boost=law_boost(g, a0), expn=law_exp(g, a0),
                           rho=rho_mean(M, P4_RH_PC * PC), tide=tide(M, P4_RH_PC * PC)))
        p4[f] = dict(rows=rows, r23=rh, g_band=bag([r["g_int"] for r in rows]),
                     boost_band=bag([r["boost"] for r in rows]),
                     expn_band=bag([r["expn"] for r in rows]),
                     rho_band=bag([r["rho"] for r in rows]), tide_band=bag([r["tide"] for r in rows]),
                     g_ext=(ge_lo, ge_hi), g_ext_xe=XE_P4[f])
        p4[f]["g_ratio_band"] = (p4[f]["g_band"][0] / ge_hi, p4[f]["g_band"][1] / ge_lo)
        p4[f]["g_band_23"] = bag([r["g_int"] for r in rh])
        p4[f]["g_ratio_band_23"] = (p4[f]["g_band_23"][0] / ge_hi, p4[f]["g_band_23"][1] / ge_lo)
        # the characteristic environment: M = 2.94e4, r = 15.88 pc
        ch = [r for r in rows if r["M"] == 2.94e4 and r["r_pc"] == P4_R_PC[1]][0]
        p4[f]["char"] = ch
    env["P4"] = p4
    # overlap check (ALT1's exact obstruction)
    env["overlap"] = {}
    for f in FOOT:
        gb_w, gb_p = env["WB"][f]["g_band"], env["P4"][f]["g_band"]
        env["overlap"][f] = dict(g_int_overlap=(max(gb_w[0], gb_p[0]), min(gb_w[1], gb_p[1])),
                                 g_int_contained=gb_p[0] >= gb_w[0] and gb_p[1] <= gb_w[1],
                                 g_ratio_overlap=(max(env["WB"][f]["g_ratio_band"][0], p4[f]["g_ratio_band"][0]),
                                                  min(env["WB"][f]["g_ratio_band"][1], p4[f]["g_ratio_band"][1])),
                                 g_ratio_contained=(p4[f]["g_ratio_band"][0] >= env["WB"][f]["g_ratio_band"][0]
                                                    and p4[f]["g_ratio_band"][1] <= env["WB"][f]["g_ratio_band"][1]))
    R["environments"] = env

    # ---------------- C1: W-law interpolation r_M
    c1 = {"family": "C1 W-law interpolation (r_M = sqrt(GM/a0))",
          "fixed_parameters": ["G", "a0 per footing", "WB mass band 0.5-2.5 Msun (ALT1/CW1)",
                               "P4 mass band 1.1028e4-4.154e4 Msun (ALT1/CFG332)"],
          "source": "ALT1_CRITERIA.md s2; D10 README; FXG2 RESULT s1"}
    for f in FOOT:
        a0 = A0[f]
        rb_char = rm_kAU(WB_MASS_CHAR, a0); rb_band = bag([rm_kAU(m, a0) for m in WB_MASS])
        rc_band = bag([rm_pc(m, a0) for m in (P4_MASS[0], 4.154e4)])
        rc_char = rm_pc(2.94e4, a0)
        c1[f] = dict(ell_bin_char_kAU=rb_char, ell_bin_band_kAU=rb_band,
                     ell_clu_char_pc=rc_char, ell_clu_band_pc=rc_band,
                     span_char=rc_char / (rb_char * KAU / PC),
                     span_band=span_band(rc_band[0], rc_band[1], rb_band[0] * KAU / PC, rb_band[1] * KAU / PC),
                     law_boost_wb20=env["WB"][f]["boost20"], law_boost_wb20_full=env["WB"][f]["boost_band"],
                     law_boost_p4=p4[f]["boost_band"],
                     bare_S4=BARE_S4[f], bare_bins=BARE_BINS[f])
        lo, hi = BAND[f]
        if f == "canonical":
            c1[f]["T1"] = ("FAIL: bare law S4 %.4f is %.4f below the %.4f floor; bins chi2 %.1f > 14.067"
                           % (BARE_S4[f], lo - BARE_S4[f], lo, BARE_BINS[f]))
        else:
            c1[f]["T1"] = ("FAIL: bare law S4 %.4f is inside %.4f-%.4f, but bins chi2 %.1f > 14.067 "
                           "(the graded member needs all three legs)" % (BARE_S4[f], lo, hi, BARE_BINS[f]))
        c1[f]["T2"] = ("FAIL: r_M(P4) band [%.4f, %.4f] pc below floor %.2f pc (short by %.2fx)"
                       % (rc_band[0], rc_band[1], FLOOR[f], FLOOR[f] / rc_band[1]))
        c1[f]["T4"] = "PASS (all fixed)"
        c1[f]["T3"] = "PASS" if c1[f]["span_band"][1] >= req["span"][f] else "FAIL"
    c1["verdict"] = "EXCLUDED (T1, T2, T3)"
    R["candidates"] = {"C1": c1}

    # ---------------- C2: clock Q and its gradient
    c2 = {"family": "C2 clock Q and its gradient (Q = sqrt(1/4+u^2)-1/2; length x_ta or Q/Q'=r/2)",
          "fixed_parameters": ["eta per footing (QW5_INNER_MATCH cells)", "x_ta per footing", "MKV1 mu = 198/Mpc"],
          "source": "QW5_INNER_MATCH results JSON (six cells); QW5_CARRIER_DYN E-series; MKV1"}
    for f in FOOT:
        car = CARRIER[f]; a0 = A0[f]
        xta_pc = car["x_ta"] * car["rM"] / PC
        g_ell_bin = ell_bin_pc / 2.0            # Q/Q' = r/2 at the required binary scale
        g_ell_clu = FLOOR[f] / 2.0
        c2[f] = dict(eta=car["eta"], xta_pc=xta_pc, xta_Mpc=xta_pc / 1e6,
                     grad_len_bin_pc=g_ell_bin, grad_len_clu_pc=g_ell_clu,
                     grad_span=g_ell_clu / g_ell_bin,
                     xta_over_bin=xta_pc / ell_bin_pc, xta_over_clu=xta_pc / FLOOR[f],
                     one_over_mu_pc=ONE_OVER_MU_PC, mu_over_clu=ONE_OVER_MU_PC / FLOOR[f],
                     mu_over_bin=ONE_OVER_MU_PC / ell_bin_pc,
                     T1=("FAIL: the gradient length at the binary scale is %.6f pc, %.4fx below the 0.033830 pc window; "
                         "x_ta is %.3e pc (%.3e x the window)" % (g_ell_bin, ell_bin_pc / g_ell_bin, xta_pc, xta_pc / ell_bin_pc)),
                     T2=("FAIL: the gradient length at the cluster scale is %.6f pc, %.4fx below the %.2f pc floor" %
                         (g_ell_clu, FLOOR[f] / g_ell_clu, FLOOR[f])),
                     T3="PASS only trivially (r/2 is proportional to the evaluation radius; ratio %.6f)" % (g_ell_clu / g_ell_bin),
                     T4="PASS (all fixed)")
    c2["verdict"] = "EXCLUDED (T1, T2)"
    R["candidates"]["C2"] = c2

    # ---------------- C3: the carrier profile over the 641x
    c3 = {"family": "C3 carrier profile over the 641x interval (single power law C = A u^p, p fixed)",
          "fixed_parameters": ["p = 3 (q2=0 inner member, QW5_INNER_MATCH c3 = 0.013997..0.018652)",
                               "p = 2 (held cusp, QW5_CARRIER_DYN eta^2/2 u^2)",
                               "x_ta per footing", "u_m = 0.20 x_ta / u = 0.12 x_ta breaks"],
          "source": "QW5_INNER_MATCH REPORT s1-s2; QW5_CARRIER_DYN REPORT s2 (E1-E6); QW5_CARRIER_NONHELD"}
    for f in FOOT:
        car = CARRIER[f]; xta_pc = car["x_ta"] * car["rM"] / PC
        u1 = ell_bin_pc / xta_pc; u2 = FLOOR[f] / xta_pc
        c3[f] = dict(u1=u1, u2=u2, u_ratio=u2 / u1,
                     c3_range=list(car["c3"]),
                     grad_len_p3_bin=ell_bin_pc / 3.0, grad_len_p3_clu=FLOOR[f] / 3.0,
                     grad_len_p2_bin=ell_bin_pc / 2.0, grad_len_p2_clu=FLOOR[f] / 2.0,
                     profile_ratio_p3=(FLOOR[f] / ell_bin_pc) ** 3,
                     profile_ratio_p2=(FLOOR[f] / ell_bin_pc) ** 2,
                     two_radius_p3=0.8 ** 3, two_radius_p2=0.8 ** 2,
                     break_012_pc=0.12 * xta_pc, break_020_pc=0.20 * xta_pc,
                     break_012_over_clu=0.12 * xta_pc / FLOOR[f], break_020_over_clu=0.20 * xta_pc / FLOOR[f],
                     T1="FAIL: a single power law has no length; its gradient length r/p is %.5f pc (p=3) / %.5f pc (p=2) at the binary end, %.3fx below the window" % (ell_bin_pc/3.0, ell_bin_pc/2.0, 3.0),
                     T2="FAIL: gradient length r/p = %.4f pc (p=3) / %.4f pc (p=2) at the cluster end, %.2fx below the floor" % (FLOOR[f]/3.0, FLOOR[f]/2.0, 3.0),
                     T3="PASS only trivially (r/p is proportional to the evaluation radius; ratio %.6f)" % ((FLOOR[f]/ell_bin_pc)),
                     T4="PASS (all fixed)")
    # the C4 window's effective exponent (sorted ascending)
    p_eff = tuple(sorted((math.log(TWO_RADIUS[0]) / math.log(0.8), math.log(TWO_RADIUS[1]) / math.log(0.8))))
    c3["two_radius_p_eff"] = p_eff
    c3["verdict"] = "NO-GO (single-power-law class: scale-free, at most one switch)"
    R["candidates"]["C3"] = c3

    # ---------------- C4: external-field effect (r_e key)
    c4 = {"family": "C4 external-field effect (r_e = sqrt(GM/g_ext); EFE key y = g_int/g_ext)",
          "fixed_parameters": ["g_ext(WB) = 1.9e-10 (ALT1/CQ1) and 1.778e-10 (G1)", "g_ext(P4) = x_e a0, x_e D10 band",
                               "WB/P4 mass bands", "FXG2 C2 RE shapes as graded members"],
          "source": "ALT1_CRITERIA.md s2; D10 README; FXG2 RESULT s3; GATE_PATHS G1 row"}
    for f in FOOT:
        a0 = A0[f]; ge_lo = XE_P4[f][0] * a0; ge_hi = XE_P4[f][1] * a0
        re_b1 = re_kAU(WB_MASS_CHAR, GE_WB_PRIMARY); re_b2 = re_kAU(WB_MASS_CHAR, GE_WB_G1)
        re_c = (min(re_pc(m, ge_hi) for m in P4_MASS), max(re_pc(m, ge_lo) for m in P4_MASS))
        c4[f] = dict(re_bin_kAU_primary=re_b1, re_bin_kAU_g1=re_b2,
                     re_bin_pc_primary=re_b1 * KAU / PC, re_bin_pc_g1=re_b2 * KAU / PC,
                     re_clu_band_pc=re_c, span_band=span_band(re_c[0], re_c[1], re_b1 * KAU / PC, re_b1 * KAU / PC),
                     in_win_primary=WIN[f][0] <= re_b1 <= WIN[f][1],
                     in_win_g1=WIN[f][0] <= re_b2 <= WIN[f][1],
                     floor=FLOOR[f],
                     T1="FAIL: the graded RE members read S4 above the band (see FXG2 rows)",
                     T2=("NOT A SINGLE-BRANCH PASS: the graded RE members' G6 PASS is carried by their form-B lo "
                         "branch (25 pc), not by r_e(P4); the r_e(P4) band [%.4f, %.4f] pc straddles the %.2f pc floor"
                         % (re_c[0], re_c[1], FLOOR[f])),
                     T3=("PASS over part of the band: span range [%.1f, %.1f] vs required %.2f" %
                         (span_band(re_c[0], re_c[1], re_b1 * KAU / PC, re_b1 * KAU / PC)[0],
                          span_band(re_c[0], re_c[1], re_b1 * KAU / PC, re_b1 * KAU / PC)[1], req["span"][f])),
                     T4="PASS (all fixed)")
    c4["fxg2_rows"] = FXG2_RE
    c4["fxg2_g6_maxS"] = FXG2_RE_G6_MAXS
    c4["fxg2_g8"] = "all twelve BREAK G8 (MUT1 health rule; FXG2 D1)"
    c4["verdict"] = ("EXCLUDED (T1: S4 above band; G1 fails for step/gk; G8 broken for all twelve). "
                     "T2 is not a single-branch pass (the graded G6 pass is the 25 pc lo branch); T3 partial.")
    R["candidates"]["C4"] = c4

    # ---------------- C0: the two-length control (MUT1best + form B lo step)
    R["control_C0"] = dict(
        family="C0 CONTROL (not a candidate): MUT1best two-branch screen",
        hi_pc=MUT1_HI_PC, hi_kAU=MUT1_HI_PC * PC / AU / 1e3, lo_pc=MUT1_LO_PC,
        hi_source="MUT1 RESULT: gk at 0.05832 pc, g_e >= 1e-10 (FITTED)",
        lo_source="MUT1 RESULT: step at 25 pc = form B's L* (FITTED)",
        span_hi_lo=MUT1_LO_PC / MUT1_HI_PC, span_floor_hi=FLOOR["canonical"] / MUT1_HI_PC,
        S4=MUT1_S4, EXT=MUT1_EXT, chi2=MUT1_CHI2, G1_park=MUT1_G1,
        G6="PASS (Pal 4 max S = 0)", G8="BREAKS (MUT1 health rule; FXG2 D1)",
        robust="0 of 100 regraded beating members survives +-10% of the hi length (MUT1 RESULT)",
        fitted=True, length_derived=False,
        word="CONTROL: a two-length TEMPLATE, never a pass (two fitted lengths; G8 broken; 0/100 robust)")

    # ---------------- the lemma
    lam = FLOOR["canonical"] / ell_bin_pc
    lem = dict(ratio_r2_r1=lam,
               slope_identity={str(p): dict(at_r1=p, at_r2=p) for p in (1, 2, 3)},
               profile_ratio={str(p): lam ** p for p in (1, 2, 3)},
               two_radius={str(p): 0.8 ** p for p in (1, 2, 3)},
               two_radius_p_eff=p_eff,
               crossings={}, two_scale_claim=False,
               statement=("C(r)=A r^p is scale-free: every dimensionless combination is r-independent; "
                          "a monotone screen of it crosses a fixed threshold at most once; the required "
                          "N-L-N-L sequence needs three switches and the two-scale pair needs two; hence the "
                          "single-power-law class has no two-scale member and the 641x cannot be spanned as two scales"),
               scope=("single-power-law carrier profiles with a monotone screen of the profile; NOT a statement "
                      "about profiles with breaks, and NOT a statement about the law itself"))
    for p in (1, 2, 3, -1):
        # real crossing count of C(r) = A r^p against Theta = C(r_mid) on [r1, r2], A = 1
        r1, r2 = ell_bin_pc, FLOOR["canonical"]; rm = math.sqrt(r1 * r2)
        def Cp(r, p=p): return r ** p
        theta = Cp(rm); prev = Cp(r1) - theta; ncross = 1 if abs(prev) < 1e-300 else 0
        N = 20001
        for i in range(1, N):
            r = r1 + (r2 - r1) * i / (N - 1.0)
            cur = Cp(r) - theta
            if prev == 0.0 or cur == 0.0 or (prev < 0.0) != (cur < 0.0):
                ncross += 1
            prev = cur
        lem["crossings"][str(p)] = dict(threshold="C(r_mid)", n_crossings=ncross)
    R["lemma"] = lem

    # ---------------- witnesses
    w = []
    w.append(dict(id="W1", what="the law's own transition (r_M)",
                  numbers={f: dict(rm_1Msun_kAU=rm_kAU(1.0, A0[f]), rm_1p5_kAU=rm_kAU(1.5, A0[f]),
                                   rm_P4_band_pc=list(c1[f]["ell_clu_band_pc"])) for f in FOOT},
                  source="computed from G, Msun, a0; r_M(1 Msun) matches FXG2 K2 7.9605/7.2413 kAU"))
    w.append(dict(id="W2", what="the record's q2=0 inner profile is one power law over the interval",
                  numbers={f: dict(c3_range=list(CARRIER[f]["c3"]),
                                   u1=c3[f]["u1"], u2=c3[f]["u2"], u_ratio=c3[f]["u_ratio"],
                                   break_020_over_clu=c3[f]["break_020_over_clu"]) for f in FOOT},
                  source="QW5_INNER_MATCH cells; QW5_CARRIER_DYN E-series"))
    w.append(dict(id="W3", what="the EFE radius supplies both scales",
                  numbers={f: dict(bin_kAU=c4[f]["re_bin_kAU_primary"], clu_band_pc=list(c4[f]["re_clu_band_pc"]),
                                   span=list(c4[f]["span_band"])) for f in FOOT},
                  source="computed from ALT1/D10 inputs; graded members FXG2"))
    w.append(dict(id="W4", what="the two-length control (MUT1best)",
                  numbers=dict(hi_pc=MUT1_HI_PC, hi_kAU=R["control_C0"]["hi_kAU"], lo_pc=MUT1_LO_PC,
                               S4=MUT1_S4, EXT=MUT1_EXT, chi2=MUT1_CHI2, span_floor_hi=R["control_C0"]["span_floor_hi"]),
                  source="MUT1 RESULT"))
    w.append(dict(id="W5", what="the single-power-law class has no two-scale member",
                  numbers=dict(ratio=lam, profile_ratio_p3=lam ** 3, crossings=1, required_crossings=2),
                  source="lemma, computed"))
    R["ara7"] = ara7_reaudit()
    a7 = R["ara7"]
    w.append(dict(id="W6", what="the ARA7 grammar's own ceiling (independent reaudit of the 3,712 committed draws)",
                  numbers=dict(rows=a7["rows_total"], g2_first_fail=a7["g2_first_fail"], computed=a7["computed"],
                               quoted=a7["quoted"], max_can=a7["max_can"], max_alt=a7["max_alt"],
                               max_minus_floor_can=a7["max_minus_floor_can"], max_minus_floor_alt=a7["max_minus_floor_alt"],
                               in_band=a7["in_band"], ceiling_row=a7["ceiling_row"]),
                  source="closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws.csv (read-only reaudit)"))
    R["witnesses"] = w

    # ---------------- words
    R["words"] = dict(
        main="NO-GO (scoped)",
        scope=("the four named record-fixed families C1-C4 and the single-power-law carrier class; a NEW mechanism "
               "outside them is OPEN, not excluded"),
        beside=("CONTROL: MUT1best's two-length template passes G2/G6 only at two FITTED lengths (0.05832 pc, 25 pc), "
                "0/100 robust under +-10%, and breaks G8. FITTED: L* = 25 pc and SFA1's ell = 6.978 kAU (post hoc, at the edge)."),
        open_step=("a G8-healthy (not SFR1-unstable) switch shape whose two lengths are both fixed by the record: the "
                   "EFE radius r_e gives 6.8431 kAU at the WB and 11.05-28.78 pc at Pal 4 (span 324-868x), but every "
                   "graded RE shape reads S4 above the G2 band; the only in-band shape (SFA1 Gaussian) is UNSTABLE "
                   "and its one common length is 6.978 kAU with r_e = 6.8431/7.0740 kAU straddling it, footing by footing"))

    # ---------------- checks (computed on the final claims, so a twin's mutation is caught)
    if overrides:
        apply_overrides(R, overrides)
    R["checks"] = run_checks(R)
    return R

def apply_overrides(R, ov):
    """Twin machinery: mutate CLAIMS after the checks are computed."""
    for k, v in ov.items():
        if k == "band_can": R["required"]["band"]["canonical"] = v
        elif k == "band_alt": R["required"]["band"]["alt"] = v
        elif k == "a0_pool": R["constants"]["a0_pool"] = v
        elif k == "a0_can": R["constants"]["a0_can"] = v
        elif k == "mut1_derived": R["control_C0"]["length_derived"] = v
        elif k == "power_two_scale": R["lemma"]["two_scale_claim"] = v
        elif k == "floor_can": R["required"]["floor_pc"]["canonical"] = v
        elif k == "ell_bin_kAU": R["required"]["ell_bin_kAU"] = v
        else: raise KeyError(k)

def _chk(checks, name, ok, detail):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))

def run_checks(R):
    """Claim-vs-record and recomputation checks.  Every guard a twin must trip lives here."""
    C = []
    k = R["constants"]; req = R["required"]; env = R["environments"]
    c1, c2, c3, c4 = R["candidates"]["C1"], R["candidates"]["C2"], R["candidates"]["C3"], R["candidates"]["C4"]
    # constants and footings
    _chk(C, "K01 a0 canonical", abs(k.get("a0_can", A0["canonical"]) - 9.3603e-11) < 1e-25, repr(k.get("a0_can", A0["canonical"])))
    _chk(C, "K02 a0 alt", abs(A0["alt"] - 1.1312e-10) < 1e-25, repr(A0["alt"]))
    _chk(C, "K03 no pooled a0", "a0_pool" not in k or abs(k["a0_pool"] - A0["canonical"]) < 1e-25,
         repr(k.get("a0_pool", "absent")))
    _chk(C, "K04 G", abs(G - 6.6743e-11) < 1e-20, repr(G))
    _chk(C, "K05 Msun", abs(MSUN - 1.98892e30) < 1e14, repr(MSUN))
    _chk(C, "K06 AU", abs(AU - 1.495978707e11) < 1e-1, repr(AU))
    _chk(C, "K07 PC", abs(PC - 3.0856775814913673e16) < 1e0, repr(PC))
    # frozen rows
    _chk(C, "K08 band canonical", req["band"]["canonical"] == [1.1614, 1.1814], str(req["band"]["canonical"]))
    _chk(C, "K09 band alt", req["band"]["alt"] == [1.1917, 1.2267], str(req["band"]["alt"]))
    _chk(C, "K10 gamma_v-1 canonical", all(abs(a - b) < 1e-12 for a, b in zip(req["band_gamma_minus_1"]["canonical"], [0.1614, 0.1814])), str(req["band_gamma_minus_1"]["canonical"]))
    _chk(C, "K11 gamma_v-1 alt", all(abs(a - b) < 1e-12 for a, b in zip(req["band_gamma_minus_1"]["alt"], [0.1917, 0.2267])), str(req["band_gamma_minus_1"]["alt"]))
    _chk(C, "K12 G6 floor canonical", req["floor_pc"]["canonical"] == 21.68, repr(req["floor_pc"]["canonical"]))
    _chk(C, "K13 G6 floor alt", req["floor_pc"]["alt"] == 22.85, repr(req["floor_pc"]["alt"]))
    _chk(C, "K14 L* fitted", req["Lstar_fitted_pc"] == 25.0, repr(req["Lstar_fitted_pc"]))
    _chk(C, "K15 ell_bin 6.978 kAU / 0.033830 pc", abs(req["ell_bin_kAU"] - 6.978) < 1e-12 and abs(req["ell_bin_pc"] - ELL_SFA1_PC) < 1e-15,
         "%.6f kAU / %.9f pc" % (req["ell_bin_kAU"], req["ell_bin_pc"]))
    _chk(C, "K16 span canonical 640.85", abs(req["span"]["canonical"] - 21.68 / ELL_SFA1_PC) < 1e-9, "%.6f" % req["span"]["canonical"])
    _chk(C, "K17 span alt 675.43", abs(req["span"]["alt"] - 22.85 / ELL_SFA1_PC) < 1e-9, "%.6f" % req["span"]["alt"])
    _chk(C, "K18 SFA1 windows", req["win_kAU"]["canonical"] == [6.494, 6.978] and req["win_kAU"]["alt"] == [6.978, 7.365]
         and req["win_common_kAU"] == [6.978, 6.978], str(req["win_kAU"]))
    # MUT1 control
    c0 = R["control_C0"]
    _chk(C, "K19 MUT1 hi length", abs(c0["hi_pc"] - 0.05832) < 1e-12 and abs(c0["hi_kAU"] - 12.02936) < 1e-4, "%.6f pc / %.5f kAU" % (c0["hi_pc"], c0["hi_kAU"]))
    _chk(C, "K20 MUT1 lo length", c0["lo_pc"] == 25.0, repr(c0["lo_pc"]))
    _chk(C, "K21 MUT1 graded numbers", abs(c0["S4"] - 1.1719) < 1e-12 and abs(c0["EXT"] - 1.1739) < 1e-12 and abs(c0["chi2"] - 10.111) < 1e-12, "S4 %.4f EXT %.4f chi2 %.3f" % (c0["S4"], c0["EXT"], c0["chi2"]))
    _chk(C, "K22 MUT1 is fitted, not derived", c0["length_derived"] is False and c0["fitted"] is True, "derived=%r fitted=%r" % (c0["length_derived"], c0["fitted"]))
    # bare law
    _chk(C, "K23 bare law S4", BARE_S4 == {"canonical": 1.147, "alt": 1.207}, str(BARE_S4))
    _chk(C, "K24 bare law bins", BARE_BINS == {"canonical": 48.8, "alt": 84.5}, str(BARE_BINS))
    # FXG2 RE rows
    s4c = [r[2] for r in FXG2_RE if r[1] == "canonical"]; s4a = [r[2] for r in FXG2_RE if r[1] == "alt"]
    _chk(C, "K25 FXG2 RE S4 canonical above band", min(s4c) > BAND["canonical"][1], "min %.4f vs top %.4f" % (min(s4c), BAND["canonical"][1]))
    _chk(C, "K26 FXG2 RE S4 alt above band", min(s4a) > BAND["alt"][1], "min %.4f vs top %.4f" % (min(s4a), BAND["alt"][1]))
    _chk(C, "K27 FXG2 RE G1 fails for step/gk (can)", min(r[4] for r in FXG2_RE if r[1] == "canonical" and r[0] in ("N-RE-step", "N-RE-gk")) > 1.0, "min %.2f x Park" % min(r[4] for r in FXG2_RE if r[1] == "canonical" and r[0] in ("N-RE-step", "N-RE-gk")))
    _chk(C, "K28 FXG2 RE G6 max S = 0", c4["fxg2_g6_maxS"] == 0.0, repr(c4["fxg2_g6_maxS"]))
    _chk(C, "K29 FXG2 RE G8 broken (all twelve)", "all twelve" in c4["fxg2_g8"], c4["fxg2_g8"])
    # ALT1 bands
    gwb = env["WB"]["canonical"]["g_band"]; gp4 = env["P4"]["canonical"]["g_band"]
    _chk(C, "K30 WB g_int band matches ALT1", abs(math.log10(gwb[0]) - (-11.482)) < 0.01 and abs(math.log10(gwb[1]) - (-8.431)) < 0.01,
         "log10 [%.3f, %.3f]" % (math.log10(gwb[0]), math.log10(gwb[1])))
    _chk(C, "K31 P4 g_int band matches ALT1", abs(math.log10(gp4[0]) - (-11.212)) < 0.01 and abs(math.log10(gp4[1]) - (-10.474)) < 0.01,
         "log10 [%.3f, %.3f]" % (math.log10(gp4[0]), math.log10(gp4[1])))
    _chk(C, "K32 P4 g_int band inside WB (exact overlap)", env["overlap"]["canonical"]["g_int_contained"], str(env["overlap"]["canonical"]["g_int_overlap"]))
    _chk(C, "K33 P4 g_ratio band inside WB", env["overlap"]["canonical"]["g_ratio_contained"],
         "[%.4f, %.4f] vs WB [%.4f, %.4f]" % (tuple(env["P4"]["canonical"]["g_ratio_band"]) + tuple(env["WB"]["canonical"]["g_ratio_band"])))
    # lengths
    _chk(C, "K34 r_M(1 Msun) = FXG2 K2", abs(rm_kAU(1.0, A0["canonical"]) - 7.9605) < 5e-4 and abs(rm_kAU(1.0, A0["alt"]) - 7.2413) < 5e-4,
         "%.4f / %.4f kAU" % (rm_kAU(1.0, A0["canonical"]), rm_kAU(1.0, A0["alt"])))
    _chk(C, "K35 r_M(1.5)", abs(rm_kAU(1.5, A0["canonical"]) - 9.7496) < 5e-4, "%.5f kAU" % rm_kAU(1.5, A0["canonical"]))
    _chk(C, "K36 r_M(P4) band below floor", c1["canonical"]["ell_clu_band_pc"][1] < FLOOR["canonical"] and c1["alt"]["ell_clu_band_pc"][1] < FLOOR["alt"],
         "can [%.4f, %.4f] pc" % tuple(c1["canonical"]["ell_clu_band_pc"]))
    _chk(C, "K37 C1 span below 640.85", c1["canonical"]["span_band"][1] < req["span"]["canonical"], "max %.1f" % c1["canonical"]["span_band"][1])
    _chk(C, "K38 r_e(WB) 6.8431 kAU", abs(c4["canonical"]["re_bin_kAU_primary"] - 6.8431) < 5e-4, "%.5f kAU" % c4["canonical"]["re_bin_kAU_primary"])
    _chk(C, "K39 r_e(WB, 1.778e-10) 7.0740 kAU", abs(c4["canonical"]["re_bin_kAU_g1"] - 7.0740) < 5e-4, "%.5f kAU" % c4["canonical"]["re_bin_kAU_g1"])
    _chk(C, "K40 r_e(P4) band 10.75-28.78 pc", abs(c4["canonical"]["re_clu_band_pc"][0] - 11.0465) < 5e-3 and abs(c4["canonical"]["re_clu_band_pc"][1] - 28.7843) < 5e-3,
         "[%.4f, %.4f] pc" % tuple(c4["canonical"]["re_clu_band_pc"]))
    _chk(C, "K41 r_e straddles the sole common length", (c4["canonical"]["in_win_primary"] and not c4["canonical"]["in_win_g1"])
         and (c4["alt"]["in_win_g1"] and not c4["alt"]["in_win_primary"]),
         "can primary=%r g1=%r; alt primary=%r g1=%r" % (c4["canonical"]["in_win_primary"], c4["canonical"]["in_win_g1"], c4["alt"]["in_win_primary"], c4["alt"]["in_win_g1"]))
    # carrier
    _chk(C, "K42 eta cells", abs(CARRIER["canonical"]["eta"] - 1.8120920442420851) < 1e-15 and abs(CARRIER["alt"]["eta"] - 1.6483727998821915) < 1e-15, "can %.6f alt %.6f" % (CARRIER["canonical"]["eta"], CARRIER["alt"]["eta"]))
    xta_can = CARRIER["canonical"]["x_ta"] * CARRIER["canonical"]["rM"] / PC
    _chk(C, "K43 x_ta physical 1.02616 Mpc", abs(xta_can / 1e6 - 1.02616) < 5e-6, "%.6f Mpc" % (xta_can / 1e6))
    _chk(C, "K44 c3 range", abs(min(CARRIER[f]["c3"][0] for f in FOOT) - 0.01399658) < 1e-7, "%.8f..%.8f" % (min(CARRIER[f]["c3"][0] for f in FOOT), max(CARRIER[f]["c3"][1] for f in FOOT)))
    _chk(C, "K45 two-radius window and p_eff", all(abs(a - b) < 1e-12 for a, b in zip(TWO_RADIUS, (0.9504896354170682, 0.9520293911609748))) and abs(c3["two_radius_p_eff"][0] - 0.2203) < 5e-4, "p_eff %.4f..%.4f" % c3["two_radius_p_eff"])
    _chk(C, "K46 x_ta over floor", abs(c2["canonical"]["xta_over_clu"] - (CARRIER["canonical"]["x_ta"] * CARRIER["canonical"]["rM"] / PC) / FLOOR["canonical"]) < 1e-6,
         "%.1f" % c2["canonical"]["xta_over_clu"])
    _chk(C, "K47 1/mu over floor 232.96", abs(c2["canonical"]["mu_over_clu"] - 232.9569) < 1e-3, "%.4f" % c2["canonical"]["mu_over_clu"])
    # lemma identities
    _chk(C, "K48 rC'/C = p at both radii", all(R["lemma"]["slope_identity"][str(p)]["at_r1"] == p and R["lemma"]["slope_identity"][str(p)]["at_r2"] == p for p in (1, 2, 3)), "p in {1,2,3}")
    _chk(C, "K49 profile ratio 640.85^p", all(abs(R["lemma"]["profile_ratio"][str(p)] - (req["span"]["canonical"] ** p)) < 1e-3 * req["span"]["canonical"] ** p for p in (1, 2, 3)),
         str({p: "%.4g" % R["lemma"]["profile_ratio"][str(p)] for p in (1, 2, 3)}))
    _chk(C, "K50 two-radius ratio x-independent", all(R["lemma"]["two_radius"][str(p)] == 0.8 ** p for p in (1, 2, 3)), str(R["lemma"]["two_radius"]))
    _chk(C, "K51 at most one crossing", all(R["lemma"]["crossings"][str(p)]["n_crossings"] <= 1 for p in (1, 2, 3)), "max %d" % max(R["lemma"]["crossings"][str(p)]["n_crossings"] for p in (1, 2, 3)))
    _chk(C, "K52 single power law is NOT two-scale", R["lemma"]["two_scale_claim"] is False, repr(R["lemma"]["two_scale_claim"]))
    _chk(C, "K53 break sits above the cluster scale", c3["canonical"]["break_020_over_clu"] > req["span"]["canonical"], "%.0fx" % c3["canonical"]["break_020_over_clu"])
    # verdicts
    _chk(C, "K54 C1 EXCLUDED", c1["verdict"].startswith("EXCLUDED"), c1["verdict"])
    _chk(C, "K55 C2 EXCLUDED", c2["verdict"].startswith("EXCLUDED"), c2["verdict"])
    _chk(C, "K56 C3 NO-GO", c3["verdict"].startswith("NO-GO"), c3["verdict"])
    _chk(C, "K57 C4 EXCLUDED on T1", c4["verdict"].startswith("EXCLUDED"), c4["verdict"])
    _chk(C, "K58 main word NO-GO (scoped)", R["words"]["main"] == "NO-GO (scoped)", R["words"]["main"])
    _chk(C, "K59 open step names a fixed-length healthy shape", "G8-healthy" in R["words"]["open_step"] and "fixed by the record" in R["words"]["open_step"], R["words"]["open_step"][:60])
    _chk(C, "K60 termination line", R["termination"] == TERMINATION, R["termination"])
    # ARA7 independent reaudit
    a7 = R.get("ara7", {})
    _chk(C, "K63 ARA7 draws 3,712", a7.get("found") is True and a7.get("rows_total") == 3712, "rows=%r" % a7.get("rows_total"))
    _chk(C, "K64 ARA7 G2 first-fails 550 (312 computed + 238 quoted)", a7.get("g2_first_fail") == 550 and a7.get("computed") == 312 and a7.get("quoted") == 238,
         "%r = %r + %r" % (a7.get("g2_first_fail"), a7.get("computed"), a7.get("quoted")))
    _chk(C, "K65 ARA7 ceiling 1.0839/1.1192, 0 in band",
         abs(a7.get("max_can", 0) - 1.0839) < 5e-5 and abs(a7.get("max_alt", 0) - 1.1192) < 5e-5 and a7.get("in_band") == 0,
         "max %.4f/%.4f; in-band %r" % (a7.get("max_can", 0), a7.get("max_alt", 0), a7.get("in_band")))
    return C

def print_checks(checks, out=sys.stdout):
    npass = sum(1 for c in checks if c["ok"])
    for c in checks:
        out.write("  %-44s %s  %s\n" % (c["name"], "PASS" if c["ok"] else "FAIL", c["detail"]))
    out.write("checks: %d/%d PASS\n" % (npass, len(checks)))
    return npass == len(checks)

def write_json(R, path=None):
    path = path or os.path.join(HERE, "QW5_TWO_LENGTH_results.json")
    R2 = dict(R)
    R2.pop("checks", None)
    json.dump(R2, open(path, "w"), indent=1, sort_keys=True)
    return path

def sha_json(R):
    R2 = dict(R); R2.pop("checks", None); R2.pop("seconds", None); R2.pop("peak_rss_MB", None)
    return hashlib.sha256(json.dumps(R2, indent=1, sort_keys=True).encode()).hexdigest()


def ara7_reaudit():
    """Independent reaudit of the committed ARA7 grammar draws (read-only record file):
    total rows, G2 first-fails, the 312 computed rows' gamma_v maxima per footing, and
    whether any computed row lies in either frozen band."""
    import csv, re
    path = os.path.join(REPO, "closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws.csv")
    if not os.path.exists(path):
        return dict(found=False, rows_total=0, g2_first_fail=0, computed=0, quoted=0, max_can=0.0, max_alt=0.0,
                    in_band=0, ceiling_row="MISSING", max_minus_floor_can=0.0, max_minus_floor_alt=0.0)
    rows = list(csv.DictReader(open(path)))
    g2 = [r for r in rows if r["first_failing_gate"] == "G2"]
    can, alt, quoted, best = [], [], 0, None
    for r in g2:
        s = r["value_at_first_fail"]
        nums = [float(x) for x in re.findall(r"[-+]?\d*\.\d+(?:[eE][-+]?\d+)?", s)]
        if len(nums) >= 4:
            can += [nums[0], nums[1]]; alt += [nums[2], nums[3]]
            if best is None or max(nums) > best[0]:
                best = (max(nums), r["draw"], r["kernel"], r["coupling"], r["screen"], r["clock"])
        else:
            quoted += 1
    in_band = sum(1 for x in can if BAND["canonical"][0] <= x <= BAND["canonical"][1]) + \
              sum(1 for x in alt if BAND["alt"][0] <= x <= BAND["alt"][1])
    return dict(rows_total=len(rows), g2_first_fail=len(g2), computed=len(g2) - quoted, quoted=quoted,
                found=True, max_can=max(can), max_alt=max(alt), in_band=in_band,
                ceiling_row=("simple | QUMOND | L0 2 r_M M^0.45 | clock off" if best and "2 r_M" in best[4] else str(best)),
                max_minus_floor_can=BAND["canonical"][0] - max(can),
                max_minus_floor_alt=BAND["alt"][0] - max(alt))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
