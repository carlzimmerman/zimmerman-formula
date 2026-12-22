#!/usr/bin/env python3
"""TGC1 D6, post hoc: a key on the depth lights all gas inside the lit region, halo gas too. What do the isolated lenses say?     nice -n 10 python3 -W ignore -B tgc1_lit.py -> tgc1_lit.out, .json
Pull on light max(law(stars + g x halo gas), stars + cold), halo gas = cosmic share following the cold part less the stars, out to R_end = 450 kpc (gas mass held beyond) or everywhere. Lens code and set-ups: OVL1's ovl1_lens.py, library part executed read-only. g = 0 must return its first equation. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); OVL = os.path.join(HERE, "..", "OVL1_count_once"); sys.argv = [sys.argv[0]]; sys.dont_write_bytecode = True; sys.path.insert(0, OVL)
import numpy as np
s = open(os.path.join(OVL, "ovl1_lens.py")).read(); G = {"__file__": os.path.join(OVL, "ovl1_lens.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 lenses')], "ovl1_lens.py", "exec"), G)
L, OUT, RES = G["L"], [], {}; SET = (("cut", None, False, 0.), ("long", None, False, 0.), ("soft", None, False, 0.), ("soft", "mock", False, 0.), ("soft", "mock", True, 0.), ("soft", "mock", True, -.1))
def P(s=""): print(s, flush=True); OUT.append(str(s))
def fun(f, edge, scat, g, Re, z=L.ZL):
    def F(Mb, r):
        r = np.maximum(np.asarray(r, float), 1e-6); lg = math.log10(Mb); sg = L.SG(lg) if scat else 0.; T = 0.
        for x, w in (zip(L.GN, L.GW) if scat else ((0., 1.),)):
            M = float(L.m200(Mb)) * 10 ** (sg * x); cold = lambda q: L.soft(M, q, z, 1., 1.)[0] if edge == "soft" else L.lump(M, q, z, 1., 1., 4. if edge == "long" else None); C = L.contract(cold(r), Mb, "C20"); gas = g * np.maximum(cold(np.minimum(r, Re)) / 5.41 - Mb, 0); T = T + w * np.maximum(L.law(Mb + gas, r, f), Mb + C)
        return T
    return F
P("TGC1 D6, lit halo gas on the isolated lenses, post hoc. Line 30.58; set-ups as in ovl1_where.out. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); J = json.load(open(os.path.join(OVL, "ovl1_lens.json"))); bad = []
NM = ("cut at R200, nothing round it (the rows)", "carried on to 4 R200", "soft edge, nothing round it", "soft edge + simulated surroundings", "the same + scatter (most realistic)", "the same, lenses 0.1 dex lighter")
for f in L.FEET:
    for Re in (450., 1e6):
        n = {}
        for g in (0., 0.1, 0.25, 0.5, 1.):
            v = []
            for e, env, sc, d in SET: a, b = L.L.parts(fun(f, e, sc, g, Re), dlg=d); v.append(float(L.L.chi2(a + b + (L.SLI[env] if env else 0.))))
            n[g] = sum(q <= 30.58 for q in v); RES[f"{f}|{Re:g}|{g}"] = v; P(f"[{f}] lit out to {'450 kpc' if Re < 1e5 else 'any radius'}, halo gas {g:4.2f} of the cosmic share: " + ", ".join(f"{q:.1f}" for q in v) + f" ({n[g]} of 6 pass)")
            if g == 0:
                w = max(abs(q - J[f"{m}|{f}|first equation"][0]) for q, m in zip(v, NM)); P(f"   {'PASS' if w < 0.01 else 'FAIL'} known answer: g = 0 returns the first equation of ovl1_lens.out, largest difference {w:.4f}"); bad += [] if w < 0.01 else [f]
        w = "LIT GAS SPOILS THE LENSES" if n[0.25] < 3 else "TOLERATED" if n[0.5] >= 3 else "BETWEEN"; RES[f"word|{f}|{Re:g}"] = w; P(f"   -> {w}")
P(f"\nknown answers failed: {bad}"); json.dump(RES, open(os.path.join(HERE, "tgc1_lit.json"), "w"), indent=0); open(os.path.join(HERE, "tgc1_lit.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
