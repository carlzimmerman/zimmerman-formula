"""RHC1 K2 diagnostic (DEPARTURES D2, D4 a-e): one SPARC control at a time. Usage: python3 -I -B k2_diag.py <lane dir> <SPARC name> <cube> <i|-> <PA|->
(RF env = node spacing in beams). As last edited it runs FM v4 (fit_cube_v4); the D4 (a)-(d) variants were run with
fit_cube(..., fix_i, fix_pa, local_norm, ring_frac) and their printed numbers are quoted in DEPARTURES D4. Information only."""
import os, sys, time, io, contextlib, json
H = sys.argv[1]; sys.path.insert(0, H); os.chdir(H); sys.argv = [sys.argv[0]] + sys.argv[2:]
import numpy as np, rhc1_run as RR, fm
with contextlib.redirect_stdout(io.StringIO()):
    sys.path.insert(0, os.path.join(RR.REPO, "closure_2026_12_09", "LAW2_first_principles_search")); import law2_core as C
DATA = C.LC["DATA"]; SP = C.LC["SP"]
nm, cub, ii, pa = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
s = SP[nm]; D = s["D"]; a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
t = time.time(); c = RR.prep_lt(fm.load_cube(cub), D, float(a[-1, 0])); print("prep", time.time() - t, flush=True)
kw = {"local_norm": True, "ring_frac": float(os.environ.get("RF", "0.5"))}
if ii != "-": kw["fix_i"] = float(ii)
if pa != "-": kw["fix_pa"] = float(pa)
t = time.time(); fit = fm.fit_cube_v4(c, D); print("fit", time.time() - t, fit["nfev"], fit["ok"], flush=True)
an = RR.analyse(fit, 0.5 * s["L36"] * 1e9, max(s["Reff"], 0.05) / 1.678)
ins = a[:, 0] <= an["R"][-1]; lr = np.log10(np.interp(a[ins, 0], an["R"], an["Vc"]) / a[ins, 1])
print(nm, "i", round(fit["inc"], 1), "pa", round(fit["pa"], 1), "n nodes", len(an["R"]), "R_last", round(an["R"][-1], 1), "med|lr|", round(float(np.median(np.abs(lr))), 3), "signed", round(float(np.median(lr)), 3))
print("V", np.round(an["Vc"], 1)); print("R", np.round(an["R"], 2))
