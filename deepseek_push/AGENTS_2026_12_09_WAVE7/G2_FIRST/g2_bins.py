#!/usr/bin/env python3
"""G2_FIRST, stage 2: the seven DR4 bins through the band-pass, on the record's own population.

Reads the committed population machinery read-only (XR22_common.make_population_full, the same
call and seed ARA6 used) and the committed per-bin measurement (wb_score_dr4.out).  The per-pair
bare law is TWR1's SPQ (PQ with EFE at GPRI).  A band-pass S(q_i) is applied per pair as
gamma_i = 1 + S_i (gamma_PQ,i - 1) -- the same S-patching TSS1 verified to 1e-15 (its KL check).

Controls (full population):
  K_BARE  S = 1 reproduces the committed bare template and chi2 48.83 / 84.54
  K_NEWT  S = 0 reproduces the committed Newton template and chi2 27.67
  K_Q     the per-pair q = g_true/GPRI reproduces the binary's q at 20 kAU
  K_TMPL  the fast template equals ARA6's sepbins on the same B
The grid is evaluated on a deterministic 1-in-3 subsample (238,706 pairs); every point quoted in
the report is then recomputed on the full 716,117.  The subsample's own bare/Newton chi2 are
recorded so the offset is visible.

Writes numbers.json (merges).  Changes no gate word.  Adopts nothing.
"""

import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "real_research/cross_thread_review_2026_09_26"))
import XR22_common as C                                   # noqa: E402
sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp                        # noqa: E402
sys.path.pop(0)

from scipy.interpolate import CubicSpline                 # noqa: E402
from scipy.optimize import brentq                         # noqa: E402
from scipy.special import erf                             # noqa: E402

OUT = []
RES = json.load(open(os.path.join(HERE, "numbers.json")))
RES["stage"] = "algebra+bins"


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def sl(src, a, b):
    i = src.index(a)
    j = src.index(b, i)
    assert src.count(a) == 1, a
    return src[i:j]


PL = C.load_pipeline()
G, MSUN, KAU = PL["G"], PL["MSUN"], PL["KAU"]
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
T0 = time.time()
popF = C.make_population_full(PL, 1_500_000, np.random.default_rng(20261216),
                              rng_orient=np.random.default_rng(20261216 + 22))
P(f"population {len(popF['s_obs'])} pairs after selection ({time.time()-T0:.1f} s)")

# --- TWR1's solver for the bare per-pair law ----------------------------------------
TWR1_SRC = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
NS = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline,
          REPO=REPO, sys=sys, RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False,
          P=lambda *a: None, check=lambda *a: None)
exec(compile(sl(TWR1_SRC, "G, MS, AU, CL = 6.6743e-11", "PLAN = {"), "twr1:const", "exec"), NS)
exec(compile(sl(TWR1_SRC, 'SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04', "def qcurve(sv):"),
             "twr1:build", "exec"), NS)
GPRI = NS["GPRI"]
eta_newton = NS["eta_newton"]
NSS = NS["build"](NS["SOL_SRC"])


class SolverS(NSS["Solver"]):
    def __init__(s, eta, form="PQ", **k):
        super().__init__(eta, form, **k)


SPQ = {f: SolverS(eta_newton(GPRI, a0), "PQ") for f, a0 in A0.items()}
T0 = time.time()
GPQ = {f: SPQ[f].gamma_avg((popF["g_true"] / A0[f]) ** -0.5) for f in A0}
P(f"bare per-pair gamma_PQ built ({time.time()-T0:.1f} s); median {np.median(GPQ['canonical']):.4f} / {np.median(GPQ['alt']):.4f}")

# --- the committed 7 bins -----------------------------------------------------------
RB = np.array([0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035])
SB = np.array([0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839])
SEPBINS = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
VTCAP = PL["VTCAP"]


def mk(pop, stride=1):
    f = 4.74e3 * (pop["d_obs"] / 1000.) / pop["vc_obs"]
    return dict(sk=(pop["s_obs"] / KAU)[::stride], vt1=(np.hypot(pop["pmx"] + pop["npmx"],
                pop["pmy"] + pop["npmy"]) * f)[::stride],
                PX=(pop["pmx"] * f)[::stride], NX=(pop["npmx"] * f)[::stride],
                PY=(pop["pmy"] * f)[::stride], NY=(pop["npmy"] * f)[::stride])


DF = mk(popF)
D3 = mk(popF, 3)


def template(B, D):
    g_ = np.sqrt(np.maximum(B, 1e-6))
    vtg = np.hypot(g_ * D["PX"] + D["NX"], g_ * D["PY"] + D["NY"])
    out = []
    for lo_, hi_ in zip(SEPBINS[:-1], SEPBINS[1:]):
        m = (D["sk"] >= lo_) & (D["sk"] < hi_) & (vtg < VTCAP) & (D["vt1"] < VTCAP)
        out.append(np.median(vtg[m]) / np.median(D["vt1"][m]) - 1.0)
    return np.array(out)


def chi2(T):
    return float(np.sum(((RB - np.asarray(T)) / SB) ** 2))


P("\n== controls (full population)")
BARE = {}
for f in A0:
    tb = template(GPQ[f], DF)
    BARE[f] = tb.tolist()
    c = chi2(tb)
    P(f"  K_BARE [{f}] chi2 {c:.4f} (committed 48.83 canonical / 84.54 alt)")
    P(f"          template {np.round(tb,6).tolist()}")
    assert abs(c - {"canonical": 48.83, "alt": 84.54}[f]) < 0.01
tn = template(np.ones(len(DF["sk"])), DF)
P(f"  K_NEWT S = 0 -> chi2 {chi2(tn):.4f} (committed 27.67); all seven bins exactly 0: {bool(np.all(tn == 0))}")
assert abs(chi2(tn) - 27.67) < 0.01
q_20 = G * 1.5 * MSUN / (20 * KAU) ** 2 / GPRI
P(f"  K_Q  1.5 Msun at r3d = 20 kAU: g_true/GPRI = {q_20:.6f} (algebra 0.117071; the 3e-5 is")
P("       PL['MSUN'] 1.989e30 vs twr1's 1.98892e30)")
assert abs(q_20 / 0.117071 - 1) < 1e-3
# K_TMPL against ARA6's own sepbins
SRC_SB = sl(open(os.path.join(REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read(),
            "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):")
NS_A = dict(np=np, PL=PL, SEPBINS=SEPBINS, VTCAP=VTCAP)
exec(compile(SRC_SB, "ara6:sepbins", "exec"), NS_A)
EST = {"canonical": C.RegisteredEstimator(PL, PL["A0_CAN"])}
EST["canonical"].pop = popF
NS_A["EST"] = EST
sb_ref = [r["ratio"] for r in NS_A["sepbins"](GPQ["canonical"], "canonical", boot=2)]
dt = max(abs(a - b) for a, b in zip(sb_ref, template(GPQ["canonical"], DF)))
P(f"  K_TMPL fast template vs ARA6's sepbins on the same B: max |diff| {dt:.2e}")
assert dt < 1e-12
# the subsample's offset
t3n = template(np.ones(len(D3["sk"])), D3)
b3 = template(GPQ["canonical"][::3], D3)
P(f"  K_SUB 1-in-3 subsample: Newton chi2 {chi2(t3n):.4f}, bare chi2 {chi2(b3):.4f} "
  f"(full {chi2(tn):.4f} / {chi2(BARE['canonical']):.4f})")
assert abs(chi2(b3) - chi2(BARE["canonical"])) < 1.0

# --- the per-bin q (the population's own, GPRI) --------------------------------------
P("\n== the per-bin q (g_true/GPRI), the population's own separations")
qbins = []
for lo_, hi_ in zip(SEPBINS[:-1], SEPBINS[1:]):
    m = (DF["sk"] >= lo_) & (DF["sk"] < hi_)
    qv = popF["g_true"][m] / GPRI
    qbins.append(dict(lo=lo_, hi=hi_, n=int(m.sum()), q_med=float(np.median(qv)),
                      q_p10=float(np.percentile(qv, 10)), q_p90=float(np.percentile(qv, 90)),
                      r3d_over_s=float(np.median(popF["r3d"][m] / popF["s_obs"][m]))))
    P(f"  {lo_:>2.0f}-{hi_:<2.0f} kAU n {int(m.sum()):6d}: q med {np.median(qv):.4f} "
      f"[p10 {np.percentile(qv,10):.4f}, p90 {np.percentile(qv,90):.4f}]  r3d/s {np.median(popF['r3d'][m]/popF['s_obs'][m]):.3f}")
P("  The 20-30 kAU bin's median q is %.4f, not 0.117: a projected 25 kAU pair has r3d ~ %.0f kAU."
  % (qbins[-1]["q_med"], qbins[-1]["r3d_over_s"] * 25))
P("  q is convention-fragile at (r3d/s_proj)^2; with n = 8 that factor enters S^8 = %.0f."
  % (qbins[-1]["r3d_over_s"] ** 16))
RES["bins"] = dict(population=len(popF["s_obs"]), rb=RB.tolist(), sb=SB.tolist(),
                   templates_bare=BARE, chi2_bare={f: chi2(BARE[f]) for f in BARE},
                   chi2_newton=chi2(tn), q_bins=qbins, gpri=GPRI,
                   subsample_n=len(D3["sk"]), chi2_subsample=dict(newton=chi2(t3n), bare=chi2(b3)))


def Sbp(q1, q2, q, n):
    lq, l1, l2 = n * np.log(q), n * np.log(q1), n * np.log(q2)
    return np.exp(-np.log1p(np.exp(l1 - lq)) - np.log1p(np.exp(lq - l2)))


# --- the grid (1-in-3 subsample) ----------------------------------------------------
P("\n== the grid: chi2 of the seven bins under S(q), both footings (1-in-3 subsample)")
Q1G = [0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20]
Q2G = [0.2, 0.3, 0.4, 0.46, 0.6, 0.8, 1.2, 2.0, 3.0, 4.0, 6.0, 10.0]
NG = [2, 4, 8, 16]
Q_P4_LO, Q_P4_MED, Q_P4_HI = 0.46038174424603623, 1.4867, 4.801213022010676
q_bin_med = qbins[-1]["q_med"]
q_c = popF["g_true"][::3] / GPRI
T0 = time.time()
rows = []
for f in ("canonical", "alt"):
    gq = GPQ[f][::3]
    for q1 in Q1G:
        for q2 in Q2G:
            for n in NG:
                S_i = Sbp(q1, q2, q_c, n)
                t = template(1.0 + S_i * (gq - 1.0), D3)
                rows.append(dict(foot=f, q1=q1, q2=q2, n=n, chi2=chi2(t),
                                 S_bin=float(Sbp(q1, q2, q_bin_med, n)),
                                 S_q117=float(Sbp(q1, q2, q_20, n)),
                                 S_p4lo=float(Sbp(q1, q2, Q_P4_LO, n)),
                                 S_p4med=float(Sbp(q1, q2, Q_P4_MED, n)),
                                 S_p4hi=float(Sbp(q1, q2, Q_P4_HI, n)),
                                 pred_2030=float(t[6])))
P(f"  {len(rows)} templates in {time.time()-T0:.1f} s")


def fullpoint(r):
    """Recompute one grid point on the full population."""
    S_i = Sbp(r["q1"], r["q2"], popF["g_true"] / GPRI, r["n"])
    t = template(1.0 + S_i * (GPQ[r["foot"]] - 1.0), DF)
    r2 = dict(r)
    r2["chi2_full"] = chi2(t)
    r2["template_full"] = t.tolist()
    r2["pred_2030_full"] = float(t[6])
    return r2


def show(r, tag):
    P(f"  {tag}: q1 {r['q1']:.3f} q2 {r['q2']:.3f} n {r['n']:2d} | chi2 {r['chi2']:6.2f} | "
      f"S(0.117) {r['S_q117']:.4f} | S(20-30 q {q_bin_med:.4f}) {r['S_bin']:.2e} | "
      f"S(Pal4) {r['S_p4lo']:.3f}/{r['S_p4med']:.3f}/{r['S_p4hi']:.3f} | pred 20-30 {r['pred_2030']:.4f}")
    return r


P("\n  reference points (grid values; the selected ones are re-run on the full population):")
sel = {}
for f in ("canonical", "alt"):
    mine = [r for r in rows if r["foot"] == f]
    br = [r for r in mine if (r["q1"], r["q2"], r["n"]) == (0.16, 4.0, 8)][0]
    sel[f"{f}|brief"] = show(br, f"brief (0.16,4,8) [{f}]")
    SMAX_F = RES["pal4"]["G6_allowance"]["S_max"][f]
    s_lo, s_hi = (0.478, 0.956) if f == "canonical" else (0.397, 0.794)
    okG6 = [r for r in mine if max(r["S_p4lo"], r["S_p4med"], r["S_p4hi"]) <= SMAX_F]
    okG2 = [r for r in mine if s_lo <= r["S_bin"] <= s_hi]
    sel[f"{f}|best"] = show(min(mine, key=lambda r: r["chi2"]), f"best chi2 [{f}]")
    if okG6:
        sel[f"{f}|bestG6"] = show(min(okG6, key=lambda r: r["chi2"]), f"best with S(Pal4) <= {SMAX_F:.3f} [{f}]")
    else:
        P(f"  best with S(Pal4) <= {SMAX_F:.3f} [{f}]: NO GRID POINT")
    if okG2:
        sel[f"{f}|bestG2"] = show(min(okG2, key=lambda r: r["chi2"]), f"best with S(20-30) in [{s_lo},{s_hi}] [{f}]")
    else:
        P(f"  best with S(20-30) in [{s_lo},{s_hi}] [{f}]: NO GRID POINT")
    n14 = sum(1 for r in mine if r["chi2"] <= 14.07)
    n14g6 = sum(1 for r in mine if r["chi2"] <= 14.07 and max(r["S_p4lo"], r["S_p4med"], r["S_p4hi"]) <= SMAX_F)
    P(f"  [{f}] grid points with chi2 <= 14.07 (p = 0.05, 7 bins): {n14}; of those S(Pal4) <= {SMAX_F:.3f}: {n14g6}")
    RES["bins"][f"grid_summary_{f}"] = dict(best=min(mine, key=lambda r: r["chi2"]), n_chi2_le_14=n14,
                                            n_chi2_le_14_and_G6=n14g6, S_max_G6=SMAX_F,
                                            best_with_G6=(min(okG6, key=lambda r: r["chi2"]) if okG6 else None),
                                            best_with_S2030=(min(okG2, key=lambda r: r["chi2"]) if okG2 else None))
RES["bins"]["grid"] = rows

P("\n  full-population re-run of the selected points:")
for k, r in sel.items():
    r2 = fullpoint(r)
    P(f"    {k:<16} chi2 {r['chi2']:6.2f} -> {r2['chi2_full']:6.2f}; pred 20-30 {r['pred_2030']:.4f} -> {r2['pred_2030_full']:.4f}")
    RES["bins"].setdefault("selected_full", {})[k] = r2

# --- the brief's screen and the brief's S = 0.14, per bin ----------------------------
P("\n== the brief's screen and the brief's S = 0.14, per bin (canonical, full population)")
for lab, Sfun in (("brief_0_16_4_8", lambda q: Sbp(0.16, 4.0, q, 8)),
                  ("constant_S_0_14", lambda q: np.full_like(q, 0.14))):
    B = 1.0 + Sfun(popF["g_true"] / GPRI) * (GPQ["canonical"] - 1.0)
    t = template(B, DF)
    P(f"  {lab}: chi2 {chi2(t):.2f}")
    P(f"    predicted {np.round(t,4).tolist()}")
    P(f"    DR4       {RB.tolist()} +- {SB.tolist()}")
    RES["bins"][lab] = dict(template=t.tolist(), chi2=chi2(t))

json.dump(RES, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
P("\nwrote numbers.json")
