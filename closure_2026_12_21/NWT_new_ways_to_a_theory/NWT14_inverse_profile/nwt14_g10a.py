#!/usr/bin/env python3
"""NWT14 G10a: SPARC (the QX8 / PD1 grader exactly as DCS1's dcs1_gal.py loads it, line 0.0660) for a cold profile M_c/M_b = f(r/r_ta, lg M_b).
rms(q, reading, frac): frac(R_kpc, Mb) = M_c(<R)/M_b. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SRC = os.path.join(REPO, "closure_2026_12_10", "DCS1_decoupled_cold_sector", "dcs1_gal.py"); s = open(SRC).read()
NG = {"__file__": SRC, "__name__": "dcs1_gal_exec"}; exec(compile(s[:s.index('P("G10a: PD1 / QX8 SPARC grader')], SRC, "exec"), NG)
np = NG["np"]; GALS = NG["GALS"]; A0 = NG["A0"]; f_law = NG["f_law"]; lg = NG["lg"]
RMAX_KPC = max(float(np.max(q["R"])) for q in GALS)
def rms(foot, reading, frac):
    a0 = A0[foot]
    def g(i, q):
        Mb = NG["Mb_nodes"](q)[None, :]; Rk = q["R"][:, None]; gc = NG["G"] * frac(Rk * np.ones_like(Mb), Mb * np.ones_like(Rk)) * Mb * NG["MSUN"] / q["Rm"][:, None] ** 2
        return lg(f_law(np.maximum(q["GB"], 0) + gc, a0)) if reading == "A" else lg(f_law(q["GB"], a0) + gc)
    return NG["pooled"](g)["rms"]
