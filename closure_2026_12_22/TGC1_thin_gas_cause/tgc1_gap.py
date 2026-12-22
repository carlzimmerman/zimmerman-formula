#!/usr/bin/env python3
"""TGC1 D4: the gap every density key leaves, against gas that is measured.     python3 -B tgc1_gap.py -> tgc1_gap.out
Settled gas (coupling 1) has the pressure c^2 n - (n - C) D, D = depth, and n - C >= n_t (all gas below n_t is thin). At rest it needs n >= n_t D / c^2 (Lean `dense_floor`). So measured gas near 1e4 K must lie below n_t or above n_t D / c^2.
Asked of a galaxy like the Milky Way (6e10 Msun, depth at 20 kpc) and of 1e10 Msun: which n_t leave the web thin (n_t >= n1 of A1), the cool gas round such galaxies thin, and the outer HI disc settled? Information only; footings never pooled."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(os.path.join(HERE, "tgc1_depth.json"))); n1 = json.load(open(os.path.join(HERE, "tgc1_growth.json")))["n1"]; OUT = []
def P(s=""): print(s); OUT.append(str(s))
KT = 1.380649e-23 / (0.6 * 1.67262192e-27); CGM = {q: 10 ** -4.2 * q ** -0.8 for q in (1.0, 0.5, 0.3, 0.1)}
P("TGC1, the gap of a density key against measured gas. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("Measured: cool gas round L* galaxies 10^-4.2 (R / R_vir)^-0.8 per cm^3 (Werk et al. 2014, abstract; +-0.25 dex, model-dependent) = " + ", ".join(f"{v:.1e} at {q} R_vir" for q, v in CGM.items()))
P("          warm clouds of the Milky Way 0.34 per cm^3 at mid-plane (Gaensler et al. 2008, abstract), about 0.022 at 1.4 kpc (same paper, read in summary); outer HI disc 0.02 (criteria, by hand)")
for f in ("canonical", "alt"):
    for M in ("6e+10", "1e+10"):
        for k in ("0.016", "0.008", "range"):
            d = D[f"{f}|{M}"]["depth"][k][2]; o = []
            for T in (1e4, 2e4):
                x = d / (KT * T); hi = 0.02 / x; lo = max(n1[f], CGM[0.1]); o.append(f"T {T:.0e}: factor {x:.0f}; settled gas needs n >= {n1[f] * x:.1e} even for the lowest n_t; outer HI settled needs n_t <= {hi:.1e}; web and cool gas thin needs n_t >= {lo:.1e}: " + (f"window {lo:.1e} to {hi:.1e}" if hi > lo else f"NO n_t (web alone: {'window' if hi > n1[f] else 'none'})"))
            P(f"[{f}] {M} Msun, depth at 20 kpc ({math.sqrt(d) / 1e3:.0f} km/s)^2, {'range term only' if k == 'range' else 'e ' + k}: " + "; ".join(o))
open(os.path.join(HERE, "tgc1_gap.out"), "w").write("\n".join(OUT) + "\n")
