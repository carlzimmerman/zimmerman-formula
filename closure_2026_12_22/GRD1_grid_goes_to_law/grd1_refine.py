#!/usr/bin/env python3
"""GRD1: how far are the graded solves from the limit of the theorem? A few graded galaxies solved again with cells half as wide and half the stretch (growth 1.05 -> 1.05^(1/2)), which is the refinement the theorem asks
for (cells to 0 and neighbours to equal width). Graded number: S_A = log10 (AQUAL / law with the Newtonian field) at the graded radius. Solver, densities, wall values and settings are HLZ1's and DRV1 A10's own.
A sample, not the whole table.    python3 grd1_refine.py canonical|alt"""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); D10 = os.path.join(REPO, "closure_2026_12_10")
HLZ, DRV = os.path.join(D10, "HLZ1_helmholtz_curl_term"), os.path.join(D10, "DRV1_derivation_spine"); sys.path[:0] = [HLZ, DRV]
import hlz1_core as C, drv1_a10_var as V  # noqa: E402
FOOT = sys.argv[1]; C.solve_aqual = V.solve_aqual_var
src = open(os.path.join(HLZ, "hlz1_run.py")).read(); head = src.split("# ===================================================================== SPARC K3")[0]
old = 'HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))'; assert old in head
ns = {"__name__": "hlz1_settings", "__file__": os.path.join(HLZ, "hlz1_run.py")}; av, sys.argv = sys.argv, ["hlz1_run.py"]
exec(compile("\n".join(l for l in head.replace(old, f"HERE = {HLZ!r}; REPO = {REPO!r}").splitlines() if "os.makedirs(" not in l), "hlz1_run.py (settings only)", "exec"), ns); sys.argv = av
ns["ck"] = lambda key, fn: fn(); a0 = C.A0[FOOT]; wang = ns["R_HI_wang"]


def finer(F):
    ns["disc_grid_for"] = lambda Lmin, hmin, Rg, f=1.0, bfac=1.0: C.Grid(dR=Lmin / 25 * F, R_u=1.5 * Rg, dz0=hmin / 6 * F, fmax=300 * Rg, growth=1.05 ** F)


def line(name, args, Rr, graded):
    out = []
    for F in (1.0, 0.5):
        finer(F); r = ns["galaxy_solve"]("x", *args, a0, Rr); out.append((r["cells"], np.array(r["SA"])))
    d = out[1][1] - out[0][1]
    print(f"{FOOT} {name}: cells {out[0][0]} -> {out[1][0]}; S_A graded {np.round(graded, 5).tolist()}, again {np.round(out[0][1], 5).tolist()}, finer {np.round(out[1][1], 5).tolist()}; "
          f"change {np.round(d, 5).tolist()} dex; carried on to the limit (order 1) {np.round(out[1][1] + d, 5).tolist()}", flush=True)
    return float(np.max(np.abs(d)))


rows = ns["hud_rows"](); w = []; qz, rgm = ns["VARIANTS"]["primary"]
for i in (0, 45, 90):
    o = rows[i]; Rg = rgm * wang(o["Mg"] / 1.33) / 3
    g = json.load(open(os.path.join(DRV, "a10_rerun", "work", f"hud_{FOOT}_primary_{i:03d}.json")))["SA"]
    w.append(line(f"hud {i:03d}", (o["Ms"], o["ah"] / 1.678, o["Mg"], Rg, qz, o["R"]), o["R"], g))
Mg = 21.4 ** 2 * 9.9 / C.G - 1.4e8; g = json.load(open(os.path.join(DRV, "a10_rerun", "work", f"agc_{FOOT}_primary.json")))["SA"]
w.append(line("agc 114905", (1.4e8, 1.79, Mg, rgm * wang(Mg / 1.33) / 3, qz, 12.0), np.array([4, 6, 8, 9.9, 12.0]), g))
print(f"{FOOT}: largest change {max(w):.1e} dex", flush=True)
