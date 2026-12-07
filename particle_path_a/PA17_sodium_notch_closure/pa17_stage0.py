#!/usr/bin/env python3
# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA17 Stage 0: grade PA16's sodium notch with the published bound found by the record check (criteria a7048364da).
Bound: DESI, Wang, Eisenstein et al. 2024 (arXiv:2311.05476, PRD 110, 103007), as tabulated in the AxionLimits file
limit_data/AxionPhoton/DESI.txt ("5 sigma detection limit"): 4.035 eV 3.00e-12, 4.129 2.96e-12, 4.224 2.88e-12,
4.318 2.79e-12 GeV^-1. PA16's pipeline (pa16.py) imported read-only; only g in 4.12-4.27 eV is replaced.
--mutate: DESI values x 100 (a bound weaker than the globular clusters): the word must NOT be CLOSED. Adopts nothing."""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "PA16_visible_glow_of_a_dark_medium"))
import pa16

MUT = "--mutate" in sys.argv
TAG = "pa17_stage0_MUTATE" if MUT else "pa17_stage0"
DESI = [(4.035, 3.00e-12), (4.129, 2.96e-12), (4.224, 2.88e-12), (4.318, 2.79e-12)]
if MUT: DESI = [(m, g * 100) for m, g in DESI]
NOTCH = (4.12, 4.27)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def g_new(m):
    g0 = pa16.g_bound(m)
    if NOTCH[0] <= m <= NOTCH[1]:
        return min(g0, pa16.loginterp(DESI, m))
    return g0

cols = {}
for prof in ("iso", "nfw"):
    for d in ("anticentre", "pole"):
        for rho0 in pa16.RHO:
            cols[(prof, d, rho0)] = pa16.column(prof, d, rho0)[0]
# notch on the criteria's 0.002 eV grid
mn = np.arange(NOTCH[0], NOTCH[1] + 1e-9, 0.002)
J = {"mutate": MUT, "notch": []}
maxR_notch = 0.0; worst = None
for m in mn:
    g = g_new(m); t = pa16.tau(g, m)
    for key, col in cols.items():
        L, lam = pa16.luminance(col, m, t); R = L / pa16.E1
        if R > maxR_notch: maxR_notch, worst = R, (float(m), g, lam, key)
    J["notch"].append({"m": float(m), "g_old": pa16.g_bound(m), "g_new": g})
P(f"PA17 Stage 0 {'MUTATE ' if MUT else ''}grade of PA16's notch with DESI (arXiv:2311.05476 via AxionLimits DESI.txt)")
for m in (4.12, 4.16, 4.20, 4.24, 4.27):
    P(f"  m {m:.2f} eV: g old {pa16.g_bound(m):.2e} -> new {g_new(m):.2e} GeV^-1")
P(f"max R(E1) in the notch: {maxR_notch:.3e} at m {worst[0]:.3f} eV ({worst[2]:.0f} nm), {worst[3]} (PA16 had 0.2008)")
if maxR_notch <= 0.01: word = "CLOSED"
elif maxR_notch < 0.20: word = "NARROWED"
else: word = "NOT CLOSED"
P(f"WORD: {word}")
# PA16 re-read with the notch closed (PA16's own 50-point grid plus the notch grid)
ms = np.concatenate([np.linspace(3.30, 6.52, 50), mn])
best = (0, None)
for m in ms:
    g = g_new(m); t = pa16.tau(g, m)
    for key, col in cols.items():
        L, lam = pa16.luminance(col, m, t); R = L / pa16.E1
        if R > best[0]: best = (R, (float(m), g, lam, key, t))
F = 1 / best[0]
P(f"PA16 re-read: max R(E1) over the band = {best[0]:.3e} at m {best[1][0]:.3f} eV ({best[1][2]:.0f} nm, g {best[1][1]:.2e}), {best[1][3]}")
P(f"  -> NOT VISIBLE, SHORT BY A FACTOR F = {F:.3g} (PA16 frozen: 4.98)")
J.update({"maxR_notch": maxR_notch, "worst": worst, "word": word, "pa16_reread_maxR": best[0], "pa16_reread_F": F, "pa16_reread_at": best[1]})
json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if word == "CLOSED" else 1)
