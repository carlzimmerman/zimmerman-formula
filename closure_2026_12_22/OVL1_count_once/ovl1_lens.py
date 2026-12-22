#!/usr/bin/env python3
"""OVL1, lenses with realistic edges and surroundings (information, no word, not in the frozen list; asked for by NWT31R: the counted halo cut off at R200 with nothing round it is the unusual case).
nice -n 5 python3 -W ignore -B ovl1_lens.py -> ovl1_lens.out, ovl1_lens.json
Counted halos, normal concentration, nothing tuned. Edge, simulated surroundings, scatter and lens matrices are NWT31R's (step3lib.py, executed read-only, credit there): its rules for the surroundings are kept, so nothing is counted twice.
Four models: second equation (threshold s), first equation (s = 0), the same halos without the law, the law alone. Lines: Li et al. 30.58 (15 numbers), KRR 73.68. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; sys.argv = [sys.argv[0], "threshold"]; from ovl1_s import S as THR
NW = os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT31R_blind_review"); sys.path.insert(0, NW)
with contextlib.redirect_stdout(io.StringIO()): import step3lib as L
import numpy as np
OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
ARMS = {"second equation": "thr", "first equation": "max", "no law": "bc", "law alone": "law"}
def pull(arm, f, Mb, r, C):
    """enclosed mass that gives the pull on light"""
    if arm == "bc": return Mb + C
    if arm == "law": return L.law(Mb * np.ones_like(r), r, f)
    m = np.maximum(Mb - (THR * L.QK[f] * r * r if arm == "thr" else 0), 0) * np.ones_like(r); return np.maximum(L.law(m, r, f), Mb + C)
def fun(arm, f, edge, scat, z=L.ZL):
    def F(Mb, r):
        r = np.maximum(np.asarray(r, float), 1e-6); lg = math.log10(Mb); sg = L.SG(lg) if scat else 0.; T = 0.
        for x, w in (zip(L.GN, L.GW) if scat and arm != "law" else ((0., 1.),)):
            M = float(L.m200(Mb)) * 10 ** (sg * x); C = L.soft(M, r, z, 1., 1.)[0] if edge == "soft" else L.lump(M, r, z, 1., 1., 4. if edge == "long" else None); T = T + w * pull(arm, f, Mb, r, L.contract(C, Mb, "C20"))
        return T
    return F
def rows(arm, f, edge, env, scat, dlg):
    F = fun(arm, f, edge, scat); a, b = L.L.parts(F, dlg=dlg); m = a + b + (L.SLI[env] if env else 0.); li = L.L.chi2(m), L.L.level(m)
    q = L.FEET.index(f); Lz, Nn, Ho, Pt = L.K.parts(q, F, dlg=dlg, funh=F, funn=F)
    if not env: k = Lz + Nn + Ho + Pt
    else: k = Lz + Ho + L.SKI[env] + ((L.nbf(F, dlg) - L.nbf(fun("bc", f, edge, scat), dlg)) if arm in ("max", "thr") else 0.)
    return li[0], li[1][0], li[1][1], L.K.chi2(k)
P(f"OVL1 lenses with realistic edges and surroundings, counted halos, nothing tuned. Information only; no word; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\nLines: Li et al. 30.58, KRR 73.68. 'level' = measured over predicted, one number for all radii\n")
x = L.li("max", "canonical", "soft", "mock", 1., .8, scat=True), L.krr("max", "canonical", "soft", "mock", 1., .8, scat=True); old = fun
P(f"Control: NWT31R's own functions at its setting (canonical, s 1, concentration 0.8, soft edge, surroundings, scatter): Li et al. {x[0]:.1f}, KRR {x[1]:.0f}")
y = L.li("max", "canonical", "soft", "mock", 1., 1., scat=True), L.krr("max", "canonical", "soft", "mock", 1., 1., scat=True); t = rows("max", "canonical", "soft", "mock", True, 0.); ok = abs(y[0] - t[0]) < 1e-6 and abs(y[1] - t[3]) < 1e-6; P(f"{'PASS' if ok else 'FAIL'} same_functions: at concentration 1 its functions give {y[0]:.3f}, {y[1]:.3f}, this script {t[0]:.3f}, {t[3]:.3f}\n")
for name, edge, env, scat, dlg in (("cut at R200, nothing round it (the rows)", "cut", None, False, 0.), ("carried on to 4 R200", "long", None, False, 0.), ("soft edge, nothing round it", "soft", None, False, 0.), ("soft edge + simulated surroundings", "soft", "mock", False, 0.), ("the same + scatter (most realistic)", "soft", "mock", True, 0.), ("the same, lenses 0.1 dex lighter", "soft", "mock", True, -.1)):
    for f in L.FEET:
        o = []
        for nm, arm in ARMS.items():
            if arm == "law" and env: continue
            v = rows(arm, f, edge, env, scat, dlg); RES[f"{name}|{f}|{nm}"] = v; o.append(f"{nm} {v[0]:.1f} (level {v[1]:.2f}), KRR {v[3]:.0f}")
        P(f"[{f}] {name}: " + "; ".join(o))
json.dump(RES, open(os.path.join(HERE, "ovl1_lens.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "ovl1_lens.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
