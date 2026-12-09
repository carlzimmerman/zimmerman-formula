#!/usr/bin/env python3
"""G2_FIRST, stage 3: the pooled gamma (G2's own gate quantity) under the band-pass.

G2 is graded on the pooled gamma_inf against Arm A's band, not on one bin.  This stage runs
CW1's registered estimator (wide_binary_pipeline.run_fit through TWR1's `fit` path) on four
30,000-pair realisations with common random numbers, for:

  N    the all-Newtonian control (S = 0)
  PQ   the bare law (S = 1)
  c14  a constant S = 0.14 (what the brief's number means if read literally)
  B    the brief's (q1,q2,n) = (0.16, 4, 8)
  G2   the grid's best point that puts S(20-30 kAU) in [0.478, 0.956]
  G6   the grid's best point that keeps S(Pal 4) <= the G6 allowance
  X    the grid's best chi2 point

The absolute estimator has a draw-dependent offset: this run's N is not exactly CW1's 1.0019.
Every reading is therefore reported raw AND calibrated to CW1's committed N (the same offset
applied to every row).  The control that matters is PQ: calibrated, it must return CW1's
1.1494 / 1.2081.

Writes numbers.json (merges).  Changes no gate word.  Adopts nothing.
"""

import contextlib
import inspect
import io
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
RES["stage"] = "algebra+bins+pool"
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
CW1N = {"canonical": 1.0019, "alt": 1.0100}        # TWR1's committed N replay (K2)
CW1PQ = {"canonical": 1.1494, "alt": 1.2081}       # TWR1's committed PQ replay (K0b)


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def sl(src, a, b):
    i = src.index(a)
    j = src.index(b, i)
    assert src.count(a) == 1, a
    return src[i:j]


PL = C.load_pipeline()
G, MSUN = PL["G"], PL["MSUN"]
TWR1_SRC = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
NS = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline,
          REPO=REPO, sys=sys, RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False,
          P=lambda *a: None, check=lambda *a: None)
exec(compile(sl(TWR1_SRC, "G, MS, AU, CL = 6.6743e-11", "PLAN = {"), "twr1:const", "exec"), NS)
exec(compile(sl(TWR1_SRC, 'SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04', "def qcurve(sv):"),
             "twr1:build", "exec"), NS)
A0 = NS["A0"]
GPRI = NS["GPRI"]
eta_newton = NS["eta_newton"]
NSS = NS["build"](NS["SOL_SRC"])


class SolverS(NSS["Solver"]):
    def __init__(s, eta, form="PQ", **k):
        super().__init__(eta, form, **k)


SPQ = {f: SolverS(eta_newton(GPRI, a0), "PQ") for f, a0 in A0.items()}

# patched make_population (adds Mt / M1 / r3d)
MP = inspect.getsource(wbp.make_population)
OLDL = "                g_true=g_true[sel],\n"
NEWL = "                g_true=g_true[sel], Mt=Mt[sel], M1=M1[sel], r3d=r3d[sel],\n"
GNS = dict(wbp.__dict__)
exec(compile(MP.replace(OLDL, NEWL), "wide_binary_pipeline.py:make_population(+masses)", "exec"), GNS)
make_pop = GNS["make_population"]

PA0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
ND = 30000
VARIANTS = [("N", ("N",)), ("PQ", ("PQ",)), ("c14", ("C", 0.14)),
            ("B_brief", ("S", 0.16, 4.0, 8)), ("G2_2030", ("S", 0.05, 0.60, 2)),
            ("G6_safe", ("S", 0.08, 0.20, 2)), ("X_best", ("S", 0.20, 0.80, 2))]


def Sbp(q1, q2, q, n):
    lq, l1, l2 = n * np.log(q), n * np.log(q1), n * np.log(q2)
    return np.exp(-np.log1p(np.exp(l1 - lq)) - np.log1p(np.exp(lq - l2)))


def gamma_of(pop, f, spec):
    """Per-pair gamma under a screen spec, with TWR1's S-patching at the per-pair level."""
    a0 = A0[f]
    x = (pop["g_true"] / a0) ** -0.5
    gpq = SPQ[f].gamma_avg(x)
    if spec[0] == "N":
        return np.ones_like(gpq)
    if spec[0] == "PQ":
        return gpq
    if spec[0] == "C":
        S = np.full_like(gpq, spec[1])
    else:
        S = Sbp(spec[1], spec[2], pop["g_true"] / GPRI, int(spec[3]))
    return 1.0 + S * (gpq - 1.0)


def vt_custom(pop, gv):
    vX = (gv * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vY = (gv * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


P("building the model-median tables (as TWR1 did) ...")
T0 = time.time()
rng = np.random.default_rng(20261216)
popm = make_pop(1_000_000, rng, dr4=True)
with contextlib.redirect_stdout(io.StringIO()):
    MOD = {f: wbp.model_medians(popm, PA0[f], wbp.GRID, rng) for f in A0}
del popm
P(f"  MOD built {time.time()-T0:.1f} s")


def draw(r):
    pop = make_pop(int(ND * 2.7), r, dr4=True)
    keep = r.permutation(len(pop['s_obs']))[:ND]
    return {k: v[keep] for k, v in pop.items()}


def fit(f, vt_d, pop, r):
    with contextlib.redirect_stdout(io.StringIO()):
        g, sg, med, sgm, cnt = wbp.run_fit(np.log10(pop['g_proj'] / PA0[f]), vt_d, MOD[f], r, "g2first")
    return g


P("\n== the pooled gamma (4 realisations of 30,000 pairs, common random numbers)")
RAW = {}
for f in ("canonical", "alt"):
    rngf = np.random.default_rng(20261218 if f == "canonical" else 20261219)
    pops = [draw(rngf) for _ in range(4)]
    RAW[f] = {}
    for lab, spec in VARIANTS:
        gs = []
        for k, pop in enumerate(pops):
            gv = np.sqrt(np.maximum(gamma_of(pop, f, spec), 0))
            gs.append(fit(f, vt_custom(pop, gv), pop, np.random.default_rng([777, 0 if f == "canonical" else 1, k])))
        RAW[f][lab] = dict(mean=float(np.mean(gs)), each=[float(x) for x in gs],
                           spread=float(np.std(gs, ddof=1)))

P("\n  raw (this run's draws):")
for f in RAW:
    P(f"  [{f}] band {BAND[f]}")
    for lab, _ in VARIANTS:
        P(f"    {lab:<9} {RAW[f][lab]['mean']:.4f} +- {RAW[f][lab]['spread']:.4f}   each {np.round(RAW[f][lab]['each'],4).tolist()}")
# calibration to CW1's committed N and the PQ control
CAL = {}
P("\n  calibrated to CW1's committed controls (offset = CW1_N - this N, applied to every row):")
for f in RAW:
    off = CW1N[f] - RAW[f]["N"]["mean"]
    CAL[f] = dict(offset=off)
    pq = RAW[f]["PQ"]["mean"] + off
    P(f"  [{f}] offset {off:+.4f}; PQ control {pq:.4f} (CW1 {CW1PQ[f]:.4f}, |diff| {abs(pq-CW1PQ[f]):.4f})")
    lo, hi = BAND[f]
    for lab, _ in VARIANTS:
        v = RAW[f][lab]["mean"] + off
        CAL[f][lab] = dict(gamma=v, in_band=bool(lo <= v <= hi))
        P(f"    {lab:<9} {v:.4f}  {'IN BAND' if lo <= v <= hi else ('below' if v < lo else 'above')}")
    RES.setdefault("pool", {})[f] = dict(raw=RAW[f], calibrated=CAL[f], band=BAND[f],
                                         cw1_N=CW1N[f], cw1_PQ=CW1PQ[f])

json.dump(RES, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
P("\nwrote numbers.json")
