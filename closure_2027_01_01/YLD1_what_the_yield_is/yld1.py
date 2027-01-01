#!/usr/bin/env python3
"""YLD1 (FROZEN_CRITERIA.md): which side of MGO1's pivot y* = 1.175 does the metal yield lie on?
y = mass of metals made per mass of stars formed, over the Sun's share (MTL1's unit). MGO1's census is called read only.
python3 -I -B yld1.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); MGO = os.path.join(HERE, "..", "MGO1_milky_way_gas_outside")
src = open(os.path.join(MGO, "mgo1.py")).read().split('P("MGO1: the census')[0]       # MGO1's inputs and census, text unchanged; nothing of it is printed or written
M = {"__file__": os.path.join(MGO, "mgo1.py"), "__name__": "mgo1_lib"}; exec(compile(src, M["__file__"], "exec"), M)
census, YIELD, HOT, D = M["census"], M["YIELD"], M["HOT"], M["D"]
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
NAT = 5.41; W, Mg, ZH = M["COOL_MAIN"], {"gas": M["MAG"]["gas"][0], "stars": M["MAG"]["stars"][0]}, M["ZH_MAIN"]
NEED, TOP = 11.9 / NAT * D, 23.2 / NAT * D
def C_at(y, H=HOT["MB15"][0]):
    YIELD["tmp"] = y; c, _ = census(H, W, Mg, "tmp", ZH); return c
def pivot(H=HOT["MB15"][0], need=NEED):
    lo, hi = 0.3, 5.0
    for _ in range(200):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if C_at(mid, H) < need else (lo, mid)
    return (lo + hi) / 2
YSTAR = pivot(); YLO, YHI = pivot(HOT["F20"][0]), pivot(HOT["N16A"][0]); YCAN = pivot(need=16 / NAT * D)

# ---- the routes: (central, low, high, source, how read) in MTL1's unit ----
dex = lambda c, s: (c, c * 10**-s, c * 10**s)
ASP = 10**0.08                                  # Magg 2022 oxygen over Asplund 2009 oxygen (8.77 against 8.69): 0.08 dex
R1 = dex(0.973, 0.10)                           # Weinberg, Griffith, Johnson, Thompson 2024, arXiv:2309.05719: eq. 10 prefactor 0.973; eq. 27 log y/Z = -0.01 +- 0.1
R1_ASP = tuple(v * ASP for v in R1)
ZO_ASP, ZO_MAGG = 5.8e-3, 7.33e-3
R2 = tuple(v / ZO_ASP for v in (0.00313, 0.00313 / 1.17, 0.00313 * 1.17))   # Kudritzki et al. 2015, arXiv:1503.01503, sec. 6: y_O = 0.00313, +-17 %; B stars' oxygen (8.76) near Magg's, Asplund's taken (kinder)
YFE_TOT_R1 = (4.73e-4 + 7.7e-4) / 13.7e-4      # R1's iron, core collapse + Ia, in solar iron: 0.907
A_OVER_FE = 0.973 / YFE_TOT_R1                  # R1's total yield of alpha over iron, solar units
R4 = tuple(v * A_OVER_FE for v in (6.58, 6.58 - 0.40, 6.58 + 0.40))          # Ghizzardi et al. 2021, arXiv:2007.01084, sec. 5.2: iron 6.58 +- 0.40 solar per mass formed
SHOWN = [   # (label, central, low, high)
    ("R2 Zahid et al. 2014 (net yield only, KK04 scale: a lower bound)", 1.8, 1.8, float("inf")),
    ("R3 Sukhbold 2016 'N20', Griffith et al. 2021 Table 2, over Magg oxygen", 7.29e-3 / ZO_MAGG, None, None),
    ("R3 Sukhbold 2016 'W18'", 5.75e-3 / ZO_MAGG, None, None),
    ("R3 Sukhbold 2016 'explode to 40'", 1.31e-2 / ZO_MAGG, None, None),
    ("R3 Sukhbold 2016 'all explode'", 1.81e-2 / ZO_MAGG, None, None),
    ("R3 Vincenzo et al. 2016, Kroupa 2001 IMF, metals per formed", 2.05, 1.7, 2.4),
    ("R3 old Chieffi-Limongi tables (y_O = 0.015, R1's paper: 2.1 solar)", 2.1, None, None),
    ("R4 Renzini and Andreon 2014, apparent iron 1 to 2 (3 in the heaviest), times alpha over iron", 1.5 * A_OVER_FE, 1 * A_OVER_FE, 3 * A_OVER_FE),
    ("R5 Peeples et al. 2014, core collapse only, adopted", 2.1, 1.5, 2.9),
    ("R5 Madau and Dickinson 2014, adopted (Salpeter)", 1.15, None, None),
]

def word(rng, ystar):
    c, lo, hi = rng
    if hi < ystar: return "THE YIELD IS LOW"
    if lo > ystar: return "THE YIELD IS HIGH"
    return "CANNOT TELL"
fmt = lambda r: "%.3f (%.3f to %.3f)" % r
xcap = lambda y: NAT * C_at(y) / D

P("YLD1: the metal yield against MGO1's pivot")
P("  pivot y* = %.3f (main corona); %.3f to %.3f over the coronae fitted to emission or drag; canonical %.3f" % (YSTAR, YLO, YHI, YCAN))
P("\nknown answers")
check("MGO1's census at y = 0.97: %.1fe9 (126.7e9)" % (C_at(0.97) / 1e9), abs(C_at(0.97) - 126.7e9) < 0.1e9)
check("MGO1's census at y = 2.05: %.1fe9 (223.9e9)" % (C_at(2.05) / 1e9), abs(C_at(2.05) - 223.9e9) < 0.1e9)
check("census at y* = %.1fe9 (need %.1fe9)" % (C_at(YSTAR) / 1e9, NEED / 1e9), abs(C_at(YSTAR) - NEED) < 0.1e9)
P("  R1's unit, line by line: y_O = 71.3e-4 per mass formed (eq. 11); Z_O,sun = 73.3e-4 on Magg's scale (eq. 2); 71.3/73.3 = %.3f; the paper's eq. 10 prefactor 0.973; +-0.1 dex (eq. 27)" % (71.3 / 73.3))
check("R1 by hand, 71.3/73.3 = %.3f, within 0.01 of the prefactor 0.973" % (71.3 / 73.3), abs(71.3 / 73.3 - 0.973) < 0.01)
P("  the Galaxy's own metals, stars and gas at the Sun's share, ask at least y = 66/(54/0.6) = %.3f (nothing lost)" % (D * 0.6 / 54e9))

P("\nthe vote (alt)")
WORD = word(R1, YSTAR); P("  R1 %s against y* %.3f: %s;  X by capture at least %.1f (%.1f to %.1f)" % (fmt(R1), YSTAR, WORD, xcap(R1[0]), xcap(R1[1]), xcap(R1[2])))
P("\nrows that can add FRAGILE"); fr = []
for lab, rng, ys in (("y* at the low end of the band", R1, YLO), ("y* at the high end of the band", R1, YHI),
                     ("R2 in place of R1: Kudritzki et al. 2015, Milky Way calibrated", R2, YSTAR), ("R4 in place of R1: clusters' iron (Ghizzardi et al. 2021)", R4, YSTAR),
                     ("R1 on Asplund's scale (0.08 dex more oxygen in the unit)", R1_ASP, YSTAR)):
    w = word(rng, ys); fr += [lab] * (w != WORD); P("  %-66s %s against %.3f: %s" % (lab, fmt(rng), ys, w))
P("\nsabotage")
s1 = word((2.05, 2.05, 2.05), YSTAR); check("S1: R1 replaced by 2.05 reads %s (must be HIGH)" % s1, s1 == "THE YIELD IS HIGH")
c6 = C_at(6.6); check("S2: clusters' iron for the Milky Way (y = 6.6): census %.1fe9, above the top %.1fe9" % (c6 / 1e9, TOP / 1e9), c6 > TOP)

P("\nshown, no vote")
P("  canonical: R1 against y* %.3f: %s" % (YCAN, word(R1, YCAN)))
P("  R2 Kudritzki: y %.2f is below the Galaxy's own floor %.2f: the Milky Way's present metals could not have been made" % (R2[0], D * 0.6 / 54e9))
for lab, c, lo, hi in [("R1 Weinberg et al. 2024", *R1), ("R2 Kudritzki et al. 2015", *R2), ("R4 Ghizzardi et al. 2021", *R4)] + SHOWN:
    r = "" if lo is None else " (%.2f to %s)" % (lo, "up" if hi == float("inf") else "%.2f" % hi)
    P("  %-92s y %5.2f%s   MGO1's X at least %5.1f%s" % (lab, c, r, xcap(c), "   over the top" if C_at(c) > TOP else ""))
ok = all(OK)
P("\nWORD: %s%s" % (WORD, (", FRAGILE (" + "; ".join(fr) + ")") if fr else "") if ok else "\nWORD: NOT EVALUABLE")
P("checks: %d of %d pass" % (sum(OK), len(OK)))
P("YLD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "yld1.out"), "w").write("\n".join(LOG) + "\n")
