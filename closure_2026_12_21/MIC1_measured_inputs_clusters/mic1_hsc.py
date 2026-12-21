#!/usr/bin/env python3
"""MIC1 HSC grades (FROZEN_CRITERIA.md, commit b832a2fdfc): ESH1's grader exec'd read only, with measured stars per cluster and the gas
factor of each cluster's catalogue tercile; LCDM from the same baryons beside it (CAG1's rule: halo mass = baryons / (0.90 x 0.157)).
    python3 -I mic1_hsc.py       -> mic1_hsc.json           kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True
sys.path.insert(0, HERE); import mic1_inputs as I; sys.path.pop(0)
def ro_exec(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; argv = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = argv; return ns
E = ro_exec(os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro"); NS = E["NS"]; SREC = NS["GC2_SLOPE"]
from colossus.halo import concentration
BINS = ("H_z1", "H_z2", "H_z3"); word = E["word"]; OUT = {}
def shape_M(x, slope):
    r = np.logspace(-3, np.log10(max(3.0, 2 * x)), 4000); sh = (1 + (r / 0.15) ** 2) ** -1.0; sm = (1 + (1 / 0.15) ** 2) ** -1.0
    sh = np.where(r > 1, sm * r ** -slope, sh); dm = r ** 2 * sh; M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]; return float(np.interp(x, r, M) / np.interp(1.0, r, M))
def fs_of(star, lgF): return lambda c: I.FS0 if c["MGAS500"] <= 0 else I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, c["cat_z"], star, lgF[c["tercile_like"]])
def lcdm(star, lgF, slope, fg=0.90 * 0.157):
    fs = fs_of(star, lgF)
    def fn(c, r):
        z = c["cat_z"]; mg = c["MGAS500"] * 1e11 * 10 ** lgF[c["tercile_like"]]; ms = mg * fs(c); R5 = c["R500_kpc"] / 1e3; rho = E["cosmo"].rho_c(z) * 0.49 * 1e9; M = (mg + ms) / fg
        for _ in range(200):
            Rn = (3 * M / (4 * math.pi * 500 * rho)) ** (1 / 3); Mn = (mg * shape_M(Rn / R5, slope) + ms) / fg
            if abs(Mn / M - 1) < 1e-8: break
            M = Mn
        cc = concentration.concentration(M * E["cosmo"].h, "500c", z, model="diemer19"); return E["nfw_model"](M, cc, z, "500c", r, True, c["Lz"])
    return fn
def comb(gs):
    o = {}
    for lab, pick in (("out", lambda g: (g["out"]["L"], g["out"]["sL"])), ("anc", lambda g: (g["anc"]["L"], g["anc"]["sL"])), ("shape", lambda g: (g["A"], g["sA"]))):
        v, s = map(np.array, zip(*[pick(g) for g in gs])); w = 1 / s ** 2; m = float((w * v).sum() / w.sum()); sm = float(1 / math.sqrt(w.sum())); o[lab] = dict(v=m, s=sm, Z=m / sm, word=word(m, m / sm, sm))
    return o
def cell(tag, star, gas, h, foot="canonical"):
    lgF, slope = I.GAS[gas]; NS["GC2_SLOPE"] = slope; E["_FB"].clear()
    for t in range(3): E["GASD"][f"T{t}"] = lgF[t] - 0.005
    fs = fs_of(star, lgF); gs = []
    for b in BINS:
        R, d, s = E["dset"](b); gs.append(E["grade"](R, d, s, E["stack"](E["ZB"][b], R, lambda c, r: E["model_formb"](c, r, fs(c), h, "B", foot=foot, gas=f"T{c['tercile_like']}"))))
    NS["GC2_SLOPE"] = SREC; return comb(gs)
def cell_l(star, gas):
    lgF, slope = I.GAS[gas]; gs = []
    for b in BINS:
        R, d, s = E["dset"](b); gs.append(E["grade"](R, d, s, E["stack"](E["ZB"][b], R, lcdm(star, lgF, slope))))
    return comb(gs)
use = [c for c in E["A63"] if c["MGAS500"] > 0]; print("HSC clusters", len(use), "terciles heavy/middle/light", [sum(c["tercile_like"] == t for c in use) for t in (2, 1, 0)])
for tag, (star, gas, _) in I.CELLS.items():
    for h in (0.672, 0.686): OUT[f"{tag}|canonical|{h}"] = cell(tag, star, gas, h)
    o = OUT[f"{tag}|canonical|0.672"]; f = fs_of(star, I.GAS[gas][0]); OUT[f"{tag}|fs"] = float(np.median([f(c) for c in use]))
    print(f"{tag:10s} f* {OUT[f'{tag}|fs']:.3f}  outer {o['out']['v']:+.4f} +- {o['out']['s']:.4f} (Z {o['out']['Z']:+.2f}) {o['out']['word']}; 0.5-1.4 {o['anc']['v']:+.4f} (Z {o['anc']['Z']:+.2f}) {o['anc']['word']}; shape {o['shape']['v']:+.4f} (Z {o['shape']['Z']:+.2f}) {o['shape']['word']}", flush=True)
for h in (0.672, 0.686): OUT[f"MAIN|alt|{h}"] = cell("MAIN", "S1", "Gcal", h, "alt")
print("footings: max |outer alt - canonical|", max(abs(OUT[f"MAIN|alt|{h}"]["out"]["v"] - OUT[f"MAIN|canonical|{h}"]["out"]["v"]) for h in (0.672, 0.686)))
for tag in ("MAIN", "S1_G0", "S1_G1", "S0_G0"):
    st, g, _ = I.CELLS[tag]; o = OUT[f"LCDM|{tag}"] = cell_l(st, g); print(f"LCDM from the same baryons, {tag:6s}: outer {o['out']['v']:+.4f} (Z {o['out']['Z']:+.2f}) {o['out']['word']}; 0.5-1.4 {o['anc']['v']:+.4f} (Z {o['anc']['Z']:+.2f}) {o['anc']['word']}", flush=True)
json.dump(OUT, open(os.path.join(HERE, "mic1_hsc.json"), "w"), indent=1)
