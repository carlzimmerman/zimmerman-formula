#!/usr/bin/env python3
"""BHZ1 D2 diagnostic (POST_HOC, information): how KRR1's frozen LCDM lens term (M3_lcdm) grows with lens mass, and what
share of H11's mock LCDM stack at 0.5-1.1 Mpc comes from the top of the mass range, where mh_of_mstar clamps at 10^16.5.
    nice -n 17 python3 -I -B diag_lcdm_top.py -> diag_lcdm_top.out.  kappa = 1/2, 5.41, L* FITTED; footings never pooled."""
import contextlib, io, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py"); SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join("); G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], ISO, "exec"), G)
sys.argv = _a; HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
with contextlib.redirect_stdout(io.StringIO()): NS = G["build"](SLSNB, HF)
R = np.array([0.56, 0.71, 0.89]); OUT = []
def P(s): OUT.append(s); print(s, flush=True)
def lE(lg, z=0.2): M3 = NS["M3_lcdm"](NS["mstar_of_mgal"](10 ** lg), z); e = NS["esd_from_M2"](NS["cyl_from_M3"](M3)); return np.interp(np.log(R), np.log(NS["RO"]), e).mean()
def bE(lg): M3 = NS["M3_formB"]("canonical", 10 ** lg, 0.3, 3, "R6cX"); e = NS["esd_from_M2"](NS["cyl_from_M3"](M3)); return np.interp(np.log(R), np.log(NS["RO"]), e).mean()
P("log Mgal(shifted) | log M* for the SHMR | log Mh (z 0.2) | LCDM ESD 0.5-1.1 Mpc | form B canonical ESD (Msun/pc^2)")
for lg in np.arange(10.0, 12.41, 0.2):
    ms = NS["mstar_of_mgal"](10 ** lg); P(f"  {lg:5.2f} | {math.log10(ms):5.2f} | {NS['mh_of_mstar'](ms, 0.2):6.2f} | {lE(lg):9.2f} | {bE(lg):6.2f}")
g = np.random.default_rng(11); lm = g.normal(10.75, 0.35, 60000); lm = lm[(lm >= 9.0) & (lm <= 11.8)][:20000]; q = g.random(len(lm)) < 1 / (1 + np.exp(-(lm - 10.6) / 0.2))
lmG = np.log10(10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63))) + 0.095 + np.where(q, 0.15, 0.0); u, inv = np.unique(np.round(lmG, 2), return_inverse=True); W = np.bincount(inv) / len(lmG)
e = np.array([lE(x) for x in u]); tot = float(W @ e)
for cut_ in (11.5, 11.8, 12.0):
    P(f"  H11 mock stack: share of the LCDM signal at 0.5-1.1 Mpc from lenses with log Mgal(shifted) > {cut_}: {float(W[u > cut_] @ e[u > cut_]) / tot:.3f} (those lenses: {W[u > cut_].sum():.4f} of the count)")
open(os.path.join(HERE, "diag_lcdm_top.out"), "w").write("\n".join(OUT) + "\n")
