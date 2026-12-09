#!/usr/bin/env python3
"""G2_FIRST, stage 1: the closed-form arithmetic.

Evidence, quotes and provenance only. Changes no gate word. Adopts nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled.

What this script computes, with every input pinned by SHA-256:

  A. the 20 kAU, 1.5 Msun wide binary's q = g_self/g_ext over the stated field bracket;
  B. the band-pass S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)], its peak, and its value at
     every q the record states;
  C. the S the DR4 velocity excess needs (8-16 %), in the record's own per-bin
     normalisation and in the per-pair normalisation, beside the brief's S ~ 0.14;
  D. Pal 4's q band recomputed from D10's row (the control is ALT1's committed band);
  E. Cassini / Mars / Saturn / Earth q and S;
  F. the structural tests: the peak and the monotone side, the brief's table against
     itself, Pal 4's q interval against the wide-binary class's, and the G6 allowance.

Run:  python3 g2_algebra.py            (writes numbers.json, prints every step)
"""

import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = []
RES = {"lane": "G2_FIRST", "stage": "algebra", "changes_no_gate_word": True, "adopts_nothing": True,
       "kappa_fitted": 0.5, "charge_541_fitted": True, "footings_pooled": False}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def sha(path):
    h = hashlib.sha256()
    with open(os.path.join(REPO, path), "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------
# 0. constants, both sets the record uses, and the pins
# ------------------------------------------------------------------------------------
PIPE = dict(G=6.6743e-11, MSUN=1.98892e30, AU=149597870700.0, PC=3.0857e16)   # twr1.py / wide_binary_pipeline
ALT1 = dict(G=6.674e-11, MS=1.989e30, PC=3.0857e16, KPC=3.0857e19)             # alt1.py (and ara6.py)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}                              # twr1.py A0
GPRI = 1.9e-10          # twr1.py GPRI (XR22 prereg_primary), the field the pipeline puts in every pair
GEXT_PHYS = 1.7784e-10   # wide_binary_pipeline GEXT_PHYS = 1.9 * a0_can, the physical MW field at the Sun
GEXT_BRACKET = (1.78e-10, 2.2e-10)   # the WAVE7 brief's bracket (line 69 of the lane brief)
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}   # Arm A, twr1.py BAND

PINS_EXPECT = {
    # from TSS1's committed pin list (tss1_bins.json "pins")
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py":
        "7227fcd889223b20c5ce0da30a4832ede0001a80ac34128cfca19b5739b02e2f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py":
        "3004660c6302fca2fd9af843a2f6ae8a6fbc66c38463b97b56867b506586926f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json":
        "2b2a0709dd346c4b2b841df25fe152c62cf34e9ef1c49316a591a6250a586efd",
    "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out":
        "e1cb17e7ffddf958c22d201c8e899b0755d40261d06bc55fd4b6f4a143f4a623",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py":
        "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json":
        "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
    "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_bins.json":
        None,   # this file, listed so its hash is printed; no prior value needed
}
PINS_INFO = [
    "closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.json",
    "closure_2026_12_08/P4R1_pal4_robustness/p4r1.json",
    "closure_2026_12_08/P4R1_pal4_robustness/RESULT.md",
    "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md",
    "closure_2026_12_08/TSS1_smooth_tidal_screen/RESULT.md",
    "closure_2026_12_08/TWR1_tidal_window_reopened/RESULT.md",
    "closure_2026_12_08/RGT1_form_bt_regrade/RESULT.md",
    "closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md",
    "doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar.out",
    "campaign_fresh_gravity/CFG332_globulars_three_routes/cfg332_globulars_results.json",
    "deepseek_push/AGENTS_2026_12_09_WAVE7/WAVE7_BRIEF.md",
]

P("\n== 0. pins (read only; nothing adopted)")
pins = {}
for p_, want in PINS_EXPECT.items():
    got = sha(p_)
    pins[p_] = got
    ok = (want is None or got == want)
    P(f"  {'OK ' if ok else 'MISMATCH'} {p_} {got[:16]}")
    if not ok:
        sys.exit(f"pin mismatch: {p_}")
for p_ in PINS_INFO:
    pins[p_] = sha(p_)
    P(f"  info {p_} {pins[p_][:16]}")
RES["pins"] = pins

P("\n== 1. constants (two sets, as the record itself uses them)")
P(f"  pipeline: G {PIPE['G']} Msun {PIPE['MSUN']} AU {PIPE['AU']} pc {PIPE['PC']}")
P(f"  ALT1    : G {ALT1['G']} Msun {ALT1['MS']} pc {ALT1['PC']} kpc {ALT1['KPC']}")
P(f"  a0      : {A0}  (m/s^2)")
P(f"  GPRI    : {GPRI}   GEXT_PHYS {GEXT_PHYS}   brief bracket {GEXT_BRACKET}")
P(f"  Arm A band (pooled gamma): {BAND}")

# ------------------------------------------------------------------------------------
# 2. the band-pass
# ------------------------------------------------------------------------------------
def Sbp(q1, q2, q, n):
    """S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)], evaluated in log space for range."""
    lq, l1, l2 = n * math.log(q), n * math.log(q1), n * math.log(q2)
    la = -math.log1p(math.exp(l1 - lq))      # log[q^n/(q1^n+q^n)]
    lb = -math.log1p(math.exp(lq - l2))      # log[q2^n/(q2^n+q^n)]
    return math.exp(la + lb)


def Speak(q1, q2, n):
    """S at the peak q* = sqrt(q1 q2), closed form: q2^n / (2 sqrt(q1^n q2^n) + q1^n + q2^n)."""
    a, b = q1 ** n, q2 ** n
    return b / (2.0 * math.sqrt(a * b) + a + b)


Q1B, Q2B, NB = 0.16, 4.0, 8          # the brief's stated values (WAVE7_BRIEF line 9)
P("\n== 2. the band-pass, the brief's stated (q1,q2,n) = (%g,%g,%g)" % (Q1B, Q2B, NB))
P("  S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)];  peak q* = sqrt(q1 q2) = %.6f" % math.sqrt(Q1B * Q2B))
P("  S(q*) = %.8f   (the window is fully open at its peak)" % Speak(Q1B, Q2B, NB))
# derivative sign, checked numerically at two points on either side (identity proved in Lean)
h = 1e-6
for q in (0.3, 0.5, 0.79, 0.81, 1.2):
    d = (Sbp(Q1B, Q2B, q * (1 + h), NB) - Sbp(Q1B, Q2B, q * (1 - h), NB)) / (2 * h)
    P(f"  dS/dq at q {q:<5}: {'+' if d > 0 else '-'} ({d:+.4f}); q < q*: {q < math.sqrt(Q1B*Q2B)}")
RES["bandpass"] = dict(q1=Q1B, q2=Q2B, n=NB, q_peak=math.sqrt(Q1B * Q2B), S_peak=Speak(Q1B, Q2B, NB))

# ------------------------------------------------------------------------------------
# A. the binary's q
# ------------------------------------------------------------------------------------
P("\n== A. the 20 kAU, 1.5 Msun pair")
G, MSUN, AU = PIPE["G"], PIPE["MSUN"], PIPE["AU"]
KAU = 1e3 * AU
r20 = 20 * KAU
g_self = G * 1.5 * MSUN / r20 ** 2
P(f"  g_self = G (1.5 Msun)/(20 kAU)^2 = {G}*1.5*{MSUN}/{r20:.6e}^2 = {g_self:.6e} m/s^2")
P(f"  the brief states 2.22e-11; this is {g_self:.3e}  (rel {g_self/2.22e-11-1:+.1e})")
rows = {}
for lab, ge in (("brief low 1.78e-10", GEXT_BRACKET[0]), ("GEXT_PHYS 1.7784e-10", GEXT_PHYS),
                ("GPRI 1.9e-10", GPRI), ("brief high 2.2e-10", GEXT_BRACKET[1])):
    q = g_self / ge
    rows[lab] = dict(g_ext=ge, q=q)
    P(f"  q = g_self/g_ext with g_ext {lab:<22} = {q:.6f}")
q_lo = min(v["q"] for v in rows.values())
q_hi = max(v["q"] for v in rows.values())
P(f"  q band = [{q_lo:.6f}, {q_hi:.6f}]  (the brief's 0.10-0.125; reproduced)")
RES["binary"] = dict(g_self=g_self, rows=rows, q_band=[q_lo, q_hi],
                     q_gpri=g_self / GPRI, q_gext_phys=g_self / GEXT_PHYS)

# q at the DR4 bin centres, 1.5 Msun, two fields (the convention: r = separation)
P("\n  q at the DR4 separation-bin centres (1.5 Msun; r = separation, as in the brief):")
BINC = [2.45, 3.87, 5.92, 8.37, 12.25, 17.32, 24.5]
binq = []
for rk in BINC:
    q1_ = G * 1.5 * MSUN / (rk * KAU) ** 2 / GPRI
    q2_ = G * 1.5 * MSUN / (rk * KAU) ** 2 / GEXT_BRACKET[1]
    binq.append(dict(r_kAU=rk, q_gpri=q1_, q_hi_field=q2_))
    P(f"    r {rk:5.2f} kAU: g_self {G*1.5*MSUN/(rk*KAU)**2:.3e}  q(GPRI) {q1_:7.4f}  q(2.2e-10) {q2_:7.4f}")
P("    note q(10 kAU, 1.5 Msun) = %.4f, the same number as Pal 4's low corner (0.46-0.49)"
  % (G * 1.5 * MSUN / (10 * KAU) ** 2 / GPRI))
RES["binary"]["bin_centres"] = binq

# ------------------------------------------------------------------------------------
# B. S at the binary's q, and what the brief's own parameters deliver
# ------------------------------------------------------------------------------------
P("\n== B. the band-pass at the binary's q, the brief's (0.16, 4, 8)")
sb = {}
for lab, v in rows.items():
    s = Sbp(Q1B, Q2B, v["q"], NB)
    sb[lab] = s
    P(f"  q {v['q']:.6f} -> S {s:.6f}")
P(f"  across the binary's own stated q band the brief's screen runs {min(sb.values()):.4f} to {max(sb.values()):.4f}")
P(f"  its maximum over the band is at q = q_hi: {Sbp(Q1B,Q2B,q_hi,NB):.6f}  (14 % needs 0.14)")
# the q at which this (q1,q2,n) would give S = 0.14
import scipy.optimize as so
q_at_014 = so.brentq(lambda q: Sbp(Q1B, Q2B, q, NB) - 0.14, 1e-3, 0.5)
P(f"  S = 0.14 needs q = {q_at_014:.6f} > q_band top {q_hi:.6f}: the brief's own parameters cannot")
P(f"  reach 14 % anywhere in the binary's stated band.")
RES["bandpass"]["S_at_binary"] = sb
RES["bandpass"]["q_for_S_014"] = q_at_014

# the brief's table's other row: the 105 outer HI, q 0.05-0.15
P("\n  the same screen on the brief's 105 row (q stated 0.05-0.15, S stated ~0):")
s105 = {}
for q in (0.05, 0.08, 0.10, 0.125, 0.15):
    s105[q] = Sbp(Q1B, Q2B, q, NB)
    P(f"    q {q:.3f} -> S {s105[q]:.5f}")
P("  the brief's own parameters give S(0.15) = %.4f, not ~0; and S(0.15) > S(0.125)." % s105[0.15])
RES["bandpass"]["S_105"] = {str(k): v for k, v in s105.items()}

# ------------------------------------------------------------------------------------
# C. the S the DR4 boost needs
# ------------------------------------------------------------------------------------
P("\n== C. the S the DR4 velocity excess needs (the brief's line: 14-16 %, corrected 8-10 %;")
P("     the lane brief, amended: use 8-16 % and report both ends)")
# committed bare-law per-bin templates, tss1_bins.json "templates_ctrl" (S=1), chi2 48.83 / 84.54
BARE = {"canonical": [0.0514041279619446, 0.09542937154920139, 0.14405220641170158, 0.16430720994495118,
                      0.16816843054726927, 0.16764338623153985, 0.16729801031230562],
        "alt": [0.06063419559682459, 0.1122424570148195, 0.1700091612048069, 0.19658486302270228,
                0.20213163304893778, 0.20091871511663761, 0.2015889103138666]}
RB = [0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035]
SB = [0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839]
TARGETS = [0.08, 0.10, 0.14, 0.16]
need = {}
for f in BARE:
    b = BARE[f]
    # 15-20 and 20-30 kAU are the bins that bracket 20 kAU; report both and use their mean
    b15, b20 = b[5], b[6]
    need[f] = {}
    P(f"  [{f}] bare-law template at 15-20 kAU {b15:.6f}, 20-30 kAU {b20:.6f}; the 20 kAU value is their mean {0.5*(b15+b20):.6f}")
    for t in TARGETS:
        s15, s20 = t / b15, t / b20
        need[f][str(t)] = dict(S_15_20=s15, S_20_30=s20)
        P(f"    target {t:.2f}: S = {s15:.4f} (15-20 kAU) / {s20:.4f} (20-30 kAU)")
P("  So the band-pass must be 0.48-0.96 open (canonical) / 0.40-0.79 (alt) at the binary,")
P("  NOT 0.14. The brief's S = 0.14 would give:")
for f in BARE:
    P(f"    [{f}] 0.14 x {BARE[f][6]:.6f} = {0.14*BARE[f][6]:.6f}  (2.3-2.8 %, below the smallest DR4 bin)")
RES["required_S"] = dict(targets=TARGETS, need=need,
                         brief_S014_gives={f: 0.14 * BARE[f][6] for f in BARE},
                         bare_templates=BARE, rb=RB, sb=SB)

# the per-pair normalisation (the pair's own bare boost, median over the 18-22 kAU 1.2-1.8 Msun slice)
GAM_PAIR_1822 = 0.3689988444191792     # from g2_bins.py's population, printed there too
P(f"\n  per-pair normalisation: a 1.5 Msun pair at 18-22 kAU has median (gamma_PQ - 1) = {GAM_PAIR_1822:.6f}")
P(f"    so 8-16 % needs S = {0.08/GAM_PAIR_1822:.4f}-{0.16/GAM_PAIR_1822:.4f} at the pair level;")
P(f"    the brief's S = 0.14 gives {0.14*GAM_PAIR_1822:.4f} (5.2 %), still not 14 %.")
RES["required_S"]["pair_gamma_minus_1"] = GAM_PAIR_1822
RES["required_S"]["S_need_pair"] = [0.08 / GAM_PAIR_1822, 0.16 / GAM_PAIR_1822]
RES["required_S"]["brief_S014_pair_excess"] = 0.14 * GAM_PAIR_1822

P("\n  the action's own number, for the record (FRZ1's G2 row, CQ2/C6): form B's EFE gives")
P("  gamma_v - 1 = 8.1e-6 at 20 kAU, Newtonian on both footings. The 0.14 exists only in the")
P("  screen template. Compatibility, not derivation.")

# ------------------------------------------------------------------------------------
# D. Pal 4: recompute the q band from D10's row (control: ALT1's committed band)
# ------------------------------------------------------------------------------------
P("\n== D. Pal 4's q = g_self/g_ext, recomputed from D10's row")
gA, msA, pcA, kpcA = ALT1["G"], ALT1["MS"], ALT1["PC"], ALT1["KPC"]
A_H = 3.0 * kpcA
GE2_8KPC = 2.0592e-10


def g_mw(R_kpc, Mb, a0):
    gN = gA * Mb * msA / (R_kpc * kpcA + A_H) ** 2
    return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))


def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0)
    return gN * (8 * kpcA + A_H) ** 2 / gA / msA


LV = 1.838e4          # D10 out, Pal 4 L_V
RGC = 104.05          # D10 out, kpc
RLO, RHI = 13.13 * pcA, 15.88 * pcA     # D10 out: min/max of R_bin 13.13 pc and r_h,l 15.88 pc
UPS_L = min(0.6035111924839195, 0.6687036531067593)   # CFG332 route2 ups_mf K,S for Pal 4
UPS_H = 1.6 * 10 ** 0.15
g_lo = gA * UPS_L * LV * msA / RHI ** 2
g_hi = gA * UPS_H * LV * msA / RLO ** 2
P(f"  D10 row: L_V {LV:.4e} Lsun, R_GC {RGC} kpc, core radius 13.13-15.88 pc")
P(f"  g_self = G M/r^2 with M in [Ups_L L_V, Ups_H L_V] = [{UPS_L:.4f}, {UPS_H:.4f}] L_V:")
P(f"    g_self in [{g_lo:.6e}, {g_hi:.6e}] m/s^2  (ALT1 committed: 6.1326e-12, 3.3593e-11)")
res_p4 = {}
for f, a0 in A0.items():
    E = [g_mw(RGC, mb, a0) for mb in (4.0e10, 6.0e10, Mb_hi(a0))]
    qlo, qhi = g_lo / max(E), g_hi / min(E)
    res_p4[f] = dict(E=E, q_band=[qlo, qhi])
    P(f"  [{f}] E(MW at Pal 4) = {E[0]:.4e}, {E[1]:.4e}, {E[2]:.4e} m/s^2")
    P(f"          q band = [{qlo:.8f}, {qhi:.8f}]")
alt1 = json.load(open(os.path.join(REPO, "closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.json")))
ctl = {}
for f in A0:
    got = alt1["footings"][f]["bands"]["P4"]["g_ratio"]
    mine = res_p4[f]["q_band"]
    d = max(abs(mine[0] - got[0]), abs(mine[1] - got[1]))
    ctl[f] = dict(alt1=got, mine=mine, max_abs_diff=d)
    P(f"  [{f}] control vs ALT1's committed band {got} : max |diff| {d:.2e}")
    assert d < 1e-9, "Pal 4 q band does not reproduce ALT1"
RES["pal4"] = dict(row=dict(LV=LV, RGC_kpc=RGC, r_pc=[13.13, 15.88], ups=[UPS_L, UPS_H]),
                   g_self=[g_lo, g_hi], by_footing=res_p4, control_alt1=ctl)
Q_P4_LO = min(res_p4[f]["q_band"][0] for f in res_p4)
Q_P4_HI = max(res_p4[f]["q_band"][1] for f in res_p4)
Q_P4_MED = math.sqrt(Q_P4_LO * Q_P4_HI)
P(f"  Pal 4's q over both footings: [{Q_P4_LO:.4f}, {Q_P4_HI:.4f}], geometric middle {Q_P4_MED:.4f}")
P("  The WAVE7 brief's Pal 4 row says 41-49 pc and q ~ 5-15. D10's row is 13.13-15.88 pc and the")
P("  committed ALT1 band is %.2f-%.2f. The brief's two numbers are not both reproducible from the" % (Q_P4_LO, Q_P4_HI))
P("  record: q ~ 5-15 needs a core radius near 5-7 pc (2-3x smaller than D10's), or an external")
P("  field 3-10x smaller. Neither is in the record. The record's value is used from here on.")
RES["pal4"]["q_overall"] = [Q_P4_LO, Q_P4_HI]
RES["pal4"]["q_median"] = Q_P4_MED

# S at Pal 4's corners, brief's screen
P("\n  S at Pal 4's q corners, the brief's (0.16, 4, 8):")
p4S = {}
for q in (Q_P4_LO, 1.0, Q_P4_MED, 4.0, Q_P4_HI):
    p4S[q] = Sbp(Q1B, Q2B, q, NB)
    P(f"    q {q:.4f} -> S {p4S[q]:.6f}")
P("  G6's pass is the S = 0 cell (P4R1: L* 25 pc, Delta +1.776/+1.819); the S = 1 cell is")
P("  Delta +15.09/+17.08, NEWTON PREFERRED. The band-pass's minimum over Pal 4 is %.3f." % min(p4S.values()))
RES["pal4"]["S_brief"] = {str(k): v for k, v in p4S.items()}

# the G6 allowance: S above which Delta chi2 crosses p = 0.05 (1 dof), linear between the two committed cells
from scipy.stats import chi2 as chi2d
LINE = float(chi2d.ppf(0.95, 1))
D0 = {"canonical": 1.776, "alt": 1.819}      # S ~ 0 (form B's L* 25 pc cell)
D1 = {"canonical": 15.092, "alt": 17.080}    # S = 1 (unscreened law)
SMAX = {f: (LINE - D0[f]) / (D1[f] - D0[f]) for f in D0}
P(f"\n  G6 allowance (indicative, linear in S between P4R1's two committed cells; chi2_1dof,p=.05 = {LINE:.4f}):")
for f in SMAX:
    P(f"    [{f}] Delta(S) ~ {D0[f]:.3f} + S ({D1[f]:.3f} - {D0[f]:.3f}); Delta <= {LINE:.3f} needs S <= {SMAX[f]:.4f}")
RES["pal4"]["G6_allowance"] = dict(chi2_line=LINE, D0=D0, D1=D1, S_max=SMAX)

# ------------------------------------------------------------------------------------
# E. Cassini and the planets
# ------------------------------------------------------------------------------------
P("\n== E. Cassini (1 AU) and the planets")
PLAN = {"Earth": 1.0, "Mars": 1.524, "Saturn": 9.58, "Cassini(1 AU)": 1.0}
pl = {}
for nm, rAU in PLAN.items():
    gs = G * MSUN / (rAU * AU) ** 2
    q_lo_, q_hi_ = gs / GEXT_BRACKET[1], gs / GEXT_BRACKET[0]
    s_lo_, s_hi_ = Sbp(Q1B, Q2B, q_lo_, NB), Sbp(Q1B, Q2B, q_hi_, NB)
    pl[nm] = dict(r_AU=rAU, g_self=gs, q=[q_lo_, q_hi_], S=[s_lo_, s_hi_])
    P(f"  {nm:<12} g_self {gs:.4e}  q {q_lo_:.4e}-{q_hi_:.4e}  S {s_lo_:.3e}-{s_hi_:.3e}")
# how far q2 would have to move for Cassini to feel anything (S = 0.02, the Newtonian threshold)
qC = G * MSUN / AU ** 2 / GPRI
for nn in (0.5, 1.0, 2.0, 8.0):
    q2_break = qC / 49.0 ** (1.0 / nn)
    P(f"  n {nn}: S(Cassini) reaches 0.02 only if q2 >= {q2_break:.3e}  (the brief's q2 is 4)")
P(f"  Cassini q = {qC:.4e}. The brief's q2 = 4 sits at least {math.log10(1.3e4/4):.1f}-{math.log10(qC/4):.1f} decades below")
P("  the q2 at which G1 would feel the band-pass. G1 is clean at every n in the record's graded set")
P("  (0.5 ... infinity). Cassini is NOT the squeeze; Pal 4 is.")
RES["planets"] = dict(rows=pl, q_cassini=qC)

# ------------------------------------------------------------------------------------
# F. the structural tests
# ------------------------------------------------------------------------------------
P("\n== F. the structural tests")
P("\n  F1. The brief's table against itself.")
P("    Row 105: q 0.05-0.15, S ~ 0.   Row WB: q 0.10-0.125, S ~ 0.14.")
P("    The bands overlap on [0.10, 0.125]: the same q must read 0 and 0.14. No function of q can.")
P("    Under the brief's own (0.16,4,8) the 105's TOP edge q=0.15 reads %.4f, not ~0," % s105[0.15])
P("    and reads MORE than the binary's q=0.125 (%.4f). The row as stated is unrealisable." % s105[0.125])

P("\n  F2. Pal 4's q interval is nested inside the wide-binary class's.")
wb = alt1["footings"]["canonical"]["bands"]["WB"]["g_ratio"]
P(f"    WB class q (ALT1): [{wb[0]:.4f}, {wb[1]:.4f}];  Pal 4 (ALT1): [{Q_P4_LO:.4f}, {Q_P4_HI:.4f}] -> nested.")
P("    A q-only band-pass that keeps Pal 4 Newtonian must put its upper edge below Pal 4's low")
P(f"    corner ({Q_P4_LO:.3f}). Then every WB member with q in [{Q_P4_LO:.2f}, {Q_P4_HI:.2f}] -- separations")
P("    from ~10 kAU down to ~2.7 kAU -- is Newtonian too. Only the > ~15-20 kAU tail can be boosted.")
bb = [(lo, hi) for lo, hi in zip([2, 3, 5, 7, 10, 15, 20], [3, 5, 7, 10, 15, 20, 30])]
P("    That tail's share of the DR4 sample is the last two bins: 41,348 + 46,051 of 716,117 pairs (12.2 %).")
P("    The G2 gate is the POOLED gamma (Arm A's band), which is dominated by the other 88 %. See g2_pool.py.")

P("\n  F3. The two requirements, side by side, at the brief's own parameters.")
P(f"    G2 needs S(q=0.117) in [0.48, 0.96] (bin normalisation); the brief's screen gives {Sbp(Q1B,Q2B,g_self/GPRI,NB):.4f}.")
P("    To reach 0.48-0.96 at q = 0.117 with q2 = 4 and n = 8, q1 must be:")
q1_need = {}
for t in (0.48, 0.96):
    q1n = so.brentq(lambda x: Sbp(x, Q2B, g_self / GPRI, NB) - t, 1e-4, 5.0)
    q1_need[t] = q1n
    P(f"      S = {t:.2f} -> q1 = {q1n:.6f}")
P("    At those q1 the Pal 4 corners read:")
for t, q1n in q1_need.items():
    P(f"      q1 {q1n:.4f}: S(q={Q_P4_LO:.3f}) = {Sbp(q1n,Q2B,Q_P4_LO,NB):.6f}, S(q={Q_P4_MED:.3f}) = {Sbp(q1n,Q2B,Q_P4_MED,NB):.6f}, "
      f"S(q={Q_P4_HI:.3f}) = {Sbp(q1n,Q2B,Q_P4_HI,NB):.6f}")
P("    So the stronger the G2 fit, the closer q1 moves to the binary -- and the more completely")
P("    Pal 4 sits inside the open window. G6's allowance is S <= %.3f/%0.3f (indicative)." % (SMAX["canonical"], SMAX["alt"]))
RES["structural"] = dict(F1=dict(S105=s105), F2=dict(wb_q=wb, tail_fraction=(41348 + 46051) / 716117),
                         F3=dict(q1_need={str(k): v for k, v in q1_need.items()},
                                 S_brief_at_gpri=Sbp(Q1B, Q2B, g_self / GPRI, NB)))

# ------------------------------------------------------------------------------------
# G. what would have to be true for the band-pass to keep Pal 4 out, and what that costs
# ------------------------------------------------------------------------------------
P("\n== G. the kill's exact form, and the only escape")
P("  With q2 = 4 and n = 8 the upper factor B(q) = 4^8/(4^8+q^8):")
for q in (0.46, 1.0, 1.5, 4.0, 4.8):
    b = 4 ** 8 / (4 ** 8 + q ** 8)
    P(f"    q {q:<5}: B = {b:.6f}")
P("  So for any q1 below the binary's q (q1 < 0.117, i.e. any screen that boosts it at all):")
q1max_for_boost = g_self / GPRI
for q1n in (0.05, 0.08, 0.118):
    P(f"    q1 {q1n:.3f}: S(Pal 4 low corner 0.460) = {Sbp(q1n, Q2B, Q_P4_LO, NB):.6f}, "
      f"S(0.117) = {Sbp(q1n, Q2B, q1max_for_boost, NB):.6f}")
P("  The Pal 4 low corner reads S > 0.999 for every such q1. The minimum over Pal 4's whole band")
P(f"  is at its top corner {Q_P4_HI:.3f}: S = {Sbp(Q1B,Q2B,Q_P4_HI,NB):.4f}. G6's allowance is 0.155/0.133.")
P("  The kill is independent of q1 and of the fit to the binary: q2 = 4 alone puts Pal 4 inside.")

P("\n  The only escape is to move the upper edge below Pal 4's low corner:")
for target in (0.155, 0.02):
    q2e = Q_P4_LO / (1.0 / target - 1.0) ** (1.0 / NB)
    P(f"    S(0.46) <= {target:.3f} needs q2 <= {q2e:.4f}")
P("  But q2 < 0.46 puts every SPARC/dwarf inner curve (brief: q 1-15) above the window: S ~ 0 there,")
P("  so the full boost they need (G10a) is gone. It also collides with the 105's stated top edge 0.15:")
P("  the 105 (0.15) and the binary (0.117) differ by only 1.28x, and n = 8 separates them by at most")
P("  1.28^8 = %.1f (0.5 -> %.3f), not the 25x (0.5 -> 0.02) the 105's row needs; n >= %.0f would."
  % (1.281 ** 8, 0.5 / 1.281 ** 8, math.log(25.0) / math.log(1.281)))
P("  The escape trades G6 for G10a (and still misses G10c at n = 8). It buys nothing for G2.")

P("\n  Beside: the q spread inside one separation bin.")
for M in (0.6, 1.5, 2.5):
    qq = G * M * MSUN / r20 ** 2 / GPRI
    P(f"    at 20 kAU, M {M} Msun: q = {qq:.4f}, S = {Sbp(Q1B,Q2B,qq,NB):.3e}")
P("  So 'the binary sits at the low edge' is not a statement about 20 kAU; it is a statement about")
P("  the mass. Across the DR4 mass range at fixed 20 kAU the brief's screen runs over 5 orders of")
P("  magnitude, and the population's q spans 0.017-19.5 (ALT1). A single S at q = 0.117 is a")
P("  property of one chosen mass, not a prediction of the class.")
RES["structural"]["G"] = dict(B4={str(q): 4 ** 8 / (4 ** 8 + q ** 8) for q in (0.46, 1.0, 1.5, 4.0, 4.8)},
                              S_pal4_for_q1={str(q1): Sbp(q1, Q2B, Q_P4_LO, NB) for q1 in (0.05, 0.08, 0.118)},
                              q2_escape={str(t): Q_P4_LO / (1.0 / t - 1.0) ** (1.0 / NB) for t in (0.155, 0.02)},
                              S_at_20kau_by_mass={str(M): Sbp(Q1B, Q2B, G * M * MSUN / r20 ** 2 / GPRI, NB)
                                                  for M in (0.6, 1.5, 2.5)})

# ------------------------------------------------------------------------------------
# write
# ------------------------------------------------------------------------------------
RES["S_at"] = {"brief": {"binary_gpri": Sbp(Q1B, Q2B, g_self / GPRI, NB),
                         "pal4_lo": Sbp(Q1B, Q2B, Q_P4_LO, NB),
                         "pal4_hi": Sbp(Q1B, Q2B, Q_P4_HI, NB),
                         "cassini": Sbp(Q1B, Q2B, qC, NB)}}
json.dump(RES, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
P("\nwrote numbers.json")
